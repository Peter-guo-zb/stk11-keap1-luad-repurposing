# -*- coding: utf-8 -*-
"""
S1 队列构建脚本 —— 课题A STK11/KEAP1 共突变 LUAD 免疫荒漠重定位

职责（一次性把原始材料整理成 S2 可直接读的标准输入）：
  1. 经 GDC API 拉取 TCGA-LUAD 的 open Masked Somatic Mutation (MAF) 文件清单；
  2. 逐样本下载 gzip MAF，提取关键基因的体细胞非同义突变状态；
  3. 汇总本机已下载的 STAR-Counts 原始计数（unstranded）为 counts.csv（基因 x 样本）；
  4. 生成符号级表达矩阵 expression_symbol.csv（按基因名聚合取均值/最大计数）；
  5. 合并历史临床表（OS_time/OS_event/age/sex/stage/histology）与突变分型，
     输出 metadata.csv（样本 x 分组与协变量）。

设计要点 / 质控：
  - DE 输入必须是原始计数（unstranded），脚本不喂 TPM/FPKM。
  - 突变分型在 DE 前固定：区分 DoubleMut(STK11&KEAP1) / STK11only / KEAP1only /
    OtherMut / WT；DE 主对照为 突变型 vs 野生型，避免把泛抗肿瘤活性误判为亚型特异。
  - 只统计 Protein-coding 意义上的体细胞改变；Silent/Intron/UTR/RNA 不记为功能突变。
  - 所有外部数据库记录版本与检索日期（见 RESULTS/cohort_provenance.csv）。

依赖：pandas numpy requests（标准库 urllib 兜底，不强制 requests）。
本机表达原始目录与历史临床表路径在下方 CONFIG 中配置；若路径不存在，脚本会明确报错并
提示应先完成 STAR 计数下载，而不是伪造矩阵。
"""

from pathlib import Path
import gzip
import io
import json
import logging
import os
import re
import sys
import time
import urllib.parse
import urllib.request
from collections import defaultdict

import numpy as np
import pandas as pd

# ---------------------------------------------------------------------------
# CONFIG
# ---------------------------------------------------------------------------
BASE = Path(__file__).resolve().parent.parent
DATA = BASE / "data"
RAW = DATA / "raw"
RESULTS = BASE / "results"
for d in (DATA, RAW, RESULTS):
    d.mkdir(parents=True, exist_ok=True)

# 文件日志（避免后台管道 tee 阻塞）；控制台同时输出
logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s %(message)s",
    handlers=[logging.FileHandler(RESULTS / "s1_build.log", mode="w", encoding="utf-8"),
              logging.StreamHandler(sys.stdout)],
)
log = logging.getLogger("S1")

# 本机已有 STAR-Counts 原始 TSV（GENCODE v36，augmented_star_gene_counts.tsv）。
# 路径通过环境变量覆盖；缺省指向项目内 data/raw 子目录。更换机器时设置
# TCGA_RAW_DIR / TCGA_FILE2PATIENT / TCGA_CLINICAL_CSV 指向本机原始下载即可。
LOCAL_EXPR_RAW = Path(os.environ.get("TCGA_RAW_DIR", str(RAW / "tcga_counts")))
LOCAL_FILE2PATIENT = Path(os.environ.get("TCGA_FILE2PATIENT", str(RAW / "file2patient.json")))
# 历史临床表（OS_time/OS_event/age/sex/stage/histology），样本 id 为 TCGA-xx-xxxx-01
LOCAL_CLINICAL = Path(
    os.environ.get("TCGA_CLINICAL_CSV", str(RAW / "TCGA_LUAD_clin_clean.csv"))
)

GDC_FILES = "https://api.gdc.cancer.gov/files"
GDC_DATA = "https://api.gdc.cancer.gov/data/"

# 重点基因：抑癌/驱动 + 本课题锚点
KEY_GENES = ["STK11", "KEAP1", "NFE2L2", "KRAS", "TP53"]
# 记为“功能突变”的 Variant_Classification（排除沉默/非编码）
FUNCTIONAL_CLASS = {
    "Missense_Mutation", "Nonsense_Mutation", "Frame_Shift_Del", "Frame_Shift_Ins",
    "In_Frame_Del", "In_Frame_Ins", "Splice_Site", "Translation_Start_Site",
    "Nonstop_Mutation",
}

# 检索日期（写入来源记录）
RETRIEVAL_DATE = time.strftime("%Y-%m-%d")

# 禁代理直连，避免企业代理导致 API 400/超时
_OPENER = urllib.request.build_opener(urllib.request.ProxyHandler({}))


def _api_json(url: str, timeout: int = 40, retries: int = 4) -> dict:
    last_err = None
    for attempt in range(retries):
        try:
            req = urllib.request.Request(url, headers={"Accept": "application/json"})
            with _OPENER.open(req, timeout=timeout) as r:
                return json.loads(r.read())
        except Exception as e:  # noqa: BLE001
            last_err = e
            time.sleep(1.5 * (attempt + 1))
    raise last_err


# ---------------------------------------------------------------------------
# 1) GDC MAF 清单
# ---------------------------------------------------------------------------
def list_luad_maf_files() -> pd.DataFrame:
    """返回 TCGA-LUAD open Masked Somatic Mutation 文件的 file_id / file_name / size。"""
    filt = {
        "op": "and",
        "content": [
            {"op": "in", "content": {"field": "cases.project.project_id", "value": ["TCGA-LUAD"]}},
            {"op": "in", "content": {"field": "files.data_type", "value": ["Masked Somatic Mutation"]}},
            {"op": "in", "content": {"field": "files.access", "value": ["open"]}},
        ],
    }
    pairs = []
    offset = 0
    size = 500
    while True:
        q = urllib.parse.quote(json.dumps(filt))
        url = (f"{GDC_FILES}?size={size}&from={offset}"
               f"&fields=file_id,file_name,file_size&filters={q}")
        d = _api_json(url)
        hits = d["data"]["hits"]
        if not hits:
            break
        for h in hits:
            pairs.append((h["file_id"], h["file_name"], h.get("file_size", 0)))
        total = d["data"]["pagination"]["total"]
        offset += size
        if offset >= total:
            break
    df = pd.DataFrame(pairs, columns=["file_id", "file_name", "file_size"])
    df.to_csv(RAW / "gdc_luad_maf_filelist.csv", index=False)
    print(f"[S1] GDC LUAD MAF 文件数: {len(df)}")
    return df


# ---------------------------------------------------------------------------
# 2) 单样本 MAF 解析 -> 关键基因功能突变状态
# ---------------------------------------------------------------------------
def _parse_maf_bytes(buf: bytes) -> dict:
    """解析一个 gzip MAF，返回 {tumor_sample_barcode: {gene: 1}}（仅功能突变）。"""
    txt = gzip.decompress(buf).decode("utf-8", "ignore")
    lines = [ln for ln in txt.splitlines() if ln and not ln.startswith("#")]
    if len(lines) < 2:
        return {}
    header = lines[0].split("\t")
    idx = {name: i for i, name in enumerate(header)}
    g_i = idx.get("Hugo_Symbol")
    vc_i = idx.get("Variant_Classification")
    tb_i = idx.get("Tumor_Sample_Barcode")
    out = defaultdict(set)
    for ln in lines[1:]:
        cols = ln.split("\t")
        if len(cols) <= max(g_i, vc_i, tb_i):
            continue
        gene, vc, tb = cols[g_i], cols[vc_i], cols[tb_i]
        if gene in KEY_GENES and vc in FUNCTIONAL_CLASS:
            out[tb].add(gene)
    return {tb: {g: 1 for g in genes} for tb, genes in out.items()}


def download_and_extract_mutations(maf_df: pd.DataFrame, retry: int = 1) -> pd.DataFrame:
    """下载全部 MAF，增量落盘并支持断点续传，汇总成患者 x 关键基因 突变指示表。

    落盘文件：
      raw/mutation_rows.csv         逐样本逐基因明细（已成功解析的 file_id 不再重下）
      raw/mutation_failed.csv       本轮下载/解析失败的 file_id（供网络恢复后补跑）
    """
    rows_path = RAW / "mutation_rows.csv"
    fail_path = RAW / "mutation_failed.csv"

    # 续传：读入已成功的 file_id 与明细
    done_ids: set[str] = set()
    mut_rows: list[dict] = []
    if rows_path.exists():
        old = pd.read_csv(rows_path)
        mut_rows = old.to_dict("records")
        done_ids = set(old["file_id"].astype(str).unique()) if "file_id" in old.columns else set()
        print(f"[S1] 续传：已解析 {len(done_ids)} 个 MAF")

    failed: list[dict] = []
    n = len(maf_df)
    for k, (_, row) in enumerate(maf_df.iterrows(), 1):
        fid, fname = row["file_id"], row["file_name"]
        if fid in done_ids:
            continue
        buf = None
        last_err = None
        for attempt in range(retry + 1):
            try:
                with _OPENER.open(GDC_DATA + fid, timeout=20) as r:
                    buf = r.read()
                break
            except Exception as e:  # noqa: BLE001
                last_err = e
                time.sleep(0.5)
        if buf is None:
            failed.append({"file_id": fid, "file_name": fname, "error": str(last_err)[:120]})
            continue
        try:
            parsed = _parse_maf_bytes(buf)
        except Exception as e:  # noqa: BLE001
            failed.append({"file_id": fid, "file_name": fname, "error": f"parse: {e}"[:120]})
            continue
        for tb, genes in parsed.items():
            rec = {"file_id": fid, "sample_barcode": tb, "patient": tb[:12]}
            for g in KEY_GENES:
                rec[g] = genes.get(g, 0)
            mut_rows.append(rec)
        # 每 50 个增量落盘一次
        if k % 50 == 0:
            pd.DataFrame(mut_rows).to_csv(rows_path, index=False)
            pd.DataFrame(failed).to_csv(fail_path, index=False)
            print(f"[S1] 突变解析进度 {k}/{n}；累计成功记录 {len(mut_rows)}；失败 {len(failed)}")

    pd.DataFrame(mut_rows).to_csv(rows_path, index=False)
    pd.DataFrame(failed).to_csv(fail_path, index=False)

    mut = pd.DataFrame(mut_rows)
    if mut.empty:
        raise RuntimeError("未从任何 MAF 解析到关键基因突变记录，检查 GDC 连通性/字段。")
    # 同一患者若有多样本，任一为突变即记为突变（患者层面合并）
    agg = {g: "max" for g in KEY_GENES}
    mut = mut.groupby("patient", as_index=False).agg(agg)
    mut.to_csv(RAW / "mutation_status_by_patient.csv", index=False)
    print(f"[S1] 突变分型覆盖患者数: {len(mut)}；本轮失败 MAF: {len(failed)}")
    return mut


# ---------------------------------------------------------------------------
# 3) 本机 STAR 计数汇总
# ---------------------------------------------------------------------------
def _read_star_counts(path: Path) -> pd.Series:
    """读取单个 STAR tsv，返回 gene_name -> unstranded 原始计数（丢弃 N_* 汇总行）。"""
    df = pd.read_csv(path, sep="\t", skiprows=1, dtype=str)
    df.columns = [c.strip() for c in df.columns]
    # 列：gene_id, gene_name, gene_type, unstranded, stranded_first, ...
    df = df[df["gene_name"].notna() & (df["gene_name"] != "")]
    df["unstranded"] = pd.to_numeric(df["unstranded"], errors="coerce").fillna(0)
    # 同一基因名若多条（少见），求和
    return df.groupby("gene_name")["unstranded"].sum()


def build_count_matrix() -> tuple[pd.DataFrame, dict]:
    """汇总本机 raw 目录全部 STAR tsv -> counts (gene x sample)；返回矩阵与患者映射。"""
    if not LOCAL_EXPR_RAW.exists():
        raise FileNotFoundError(f"本机表达原始目录不存在: {LOCAL_EXPR_RAW}")
    files = sorted(LOCAL_EXPR_RAW.glob("*.tsv"))
    if not files:
        raise FileNotFoundError(f"目录下无 STAR tsv: {LOCAL_EXPR_RAW}")

    file2patient = {}
    if LOCAL_FILE2PATIENT.exists():
        file2patient = json.load(open(LOCAL_FILE2PATIENT, encoding="utf-8"))

    sample_series = {}
    for f in files:
        try:
            s = _read_star_counts(f)
        except Exception as e:  # noqa: BLE001
            print(f"[WARN] 跳过 {f.name}: {e}")
            continue
        patient = file2patient.get(f.name) or file2patient.get(f.stem)
        if not patient:
            # 文件名不含条码，用 file_id 占位；患者映射由后续临床/突变表对齐
            patient = f.stem.split(".")[0]
        sample_series[patient] = s

    counts = pd.DataFrame(sample_series).fillna(0).astype(int)
    counts.index.name = "gene"
    print(f"[S1] 计数矩阵: {counts.shape[0]} 基因 x {counts.shape[1]} 样本")
    return counts, file2patient


# ---------------------------------------------------------------------------
# 4) 临床表合并 + 分组标签
# ---------------------------------------------------------------------------
def assign_group(row: pd.Series) -> str:
    stk, kep = int(row.get("STK11", 0)), int(row.get("KEAP1", 0))
    if stk and kep:
        return "DoubleMut"
    if stk:
        return "STK11only"
    if kep:
        return "KEAP1only"
    return "WT"


def build_metadata(mut: pd.DataFrame, counts: pd.DataFrame) -> pd.DataFrame:
    # 临床表（按患者去重）
    clin = pd.read_csv(LOCAL_CLINICAL)
    clin["patient"] = clin["sample_id"].str[:12]
    clin = clin.drop_duplicates("patient")

    meta = clin.merge(mut, on="patient", how="left")

    # 突变覆盖标志（修复 C-2）：mut 表中存在的患者为 MAF 已覆盖；
    # 不在 mut 表中的样本（下载失败/未记录）突变列置 0 仅为占位，
    # 必须经 maf_covered=False 显式标注为“假定野生型”，不得静默并入 WT 结论。
    covered_patients = set(mut["patient"].astype(str))
    meta["maf_covered"] = meta["patient"].astype(str).isin(covered_patients)
    for g in KEY_GENES:
        meta[g] = meta[g].fillna(0).astype(int)

    # 分组：已覆盖样本按突变分型；未覆盖样本 group 标 WT_uncovered（假定野生型），
    # condition 仍归 WT 以便主对照，但下游分析/报告需按 maf_covered 分层做敏感性复核。
    def _assign(row: pd.Series) -> str:
        if not row["maf_covered"]:
            return "WT_uncovered"
        return assign_group(row)

    meta["group"] = meta.apply(_assign, axis=1)
    meta["condition"] = np.where(meta["group"] == "WT_uncovered", "WT",
                                 np.where(meta["group"] == "WT", "WT", "Mut"))

    # 与表达样本对齐：只保留表达矩阵中存在的患者
    keep = [p for p in meta["patient"] if p in counts.columns]
    meta = meta[meta["patient"].isin(keep)].reset_index(drop=True)
    # sample_id 统一为 12 位患者 ID（表达矩阵列名、突变表均按此对齐）；
    # 原始 16 位条码另存 barcode 列备查
    meta = meta.rename(columns={"sample_id": "barcode", "patient": "sample_id"})
    # 清理可能重复/冗余的列
    meta = meta.loc[:, ~meta.columns.duplicated()]
    meta.to_csv(DATA / "metadata.csv", index=False)

    grp_counts = meta["group"].value_counts().to_dict()
    n_cov = int(meta["maf_covered"].sum())
    print(f"[S1] 入组样本: {len(meta)}; MAF 覆盖 {n_cov} / 假定野生型 {len(meta)-n_cov}")
    print(f"[S1] 分组: {grp_counts}")
    return meta


# ---------------------------------------------------------------------------
# 5) 写出标准输入
# ---------------------------------------------------------------------------
def write_outputs(counts: pd.DataFrame, meta: pd.DataFrame):
    # 计数矩阵：列对齐 metadata
    sample_cols = [p for p in meta["sample_id"] if p in counts.columns]
    counts = counts[sample_cols]
    counts.to_csv(DATA / "counts.csv")

    # 同源基因名原始计数（DE 之外的评分/相关用；评分脚本内部按需 log/标准化，非 TPM）
    expr = counts.copy()
    expr.to_csv(DATA / "counts_symbol.csv")      # C-3 新名
    expr.to_csv(DATA / "expression_symbol.csv")  # 旧名兼容副本

    # 来源记录
    prov = pd.DataFrame([
        {"item": "expression", "source": "TCGA-LUAD STAR-Counts (GENCODE v36, unstranded)",
         "retrieved_date": RETRIEVAL_DATE, "note": "本机 raw 目录汇总，原始计数"},
        {"item": "mutation", "source": "GDC API, TCGA-LUAD Masked Somatic Mutation (open)",
         "retrieved_date": RETRIEVAL_DATE, "note": "功能突变：Missense/Nonsense/Indel/Splice/Start/Nonstop"},
        {"item": "clinical", "source": "历史本地 TCGA_LUAD_clin_clean.csv",
         "retrieved_date": RETRIEVAL_DATE, "note": "OS_time/OS_event/age/sex/stage/histology"},
    ])
    prov.to_csv(RESULTS / "cohort_provenance.csv", index=False)


def main():
    print("=== S1 队列构建开始 ===")
    # 1-2 突变
    maf_df = list_luad_maf_files()
    mut = download_and_extract_mutations(maf_df)
    # 3 计数
    counts, _ = build_count_matrix()
    # 4 元数据
    meta = build_metadata(mut, counts)
    # 5 输出
    write_outputs(counts, meta)
    print("=== S1 完成：data/metadata.csv, counts.csv, expression_symbol.csv ===")


if __name__ == "__main__":
    sys.exit(main())
