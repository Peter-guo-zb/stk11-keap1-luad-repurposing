# -*- coding: utf-8 -*-
"""
02 外部 LUAD 队列签名–OS 复现（口径对齐 TCGA 主分析）。

输入:
  data/<GSE>/<GSE>_series_matrix.txt.gz
  data/platforms/probe_map_<GPL>.csv
输出 (results/):
  <GSE>_metadata_parsed.csv
  <GSE>_signature_scores.csv
  <GSE>_gene_coverage.csv
  <GSE>_cox_univariate.csv
  <GSE>_cox_multivariable.csv
  <GSE>_stk11_compare.csv   (仅 GSE72094 有 STK11 注释)
"""
import re
import gzip
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")

BASE = Path(__file__).resolve().parent.parent
DATA = BASE / "data"
RES = BASE / "results"
RES.mkdir(parents=True, exist_ok=True)

# ---- 与 TCGA 主分析完全一致的签名成员 ----
SIGNATURES = {
    "cd8_t": ["CD8A", "CD8B", "GZMB", "PRF1", "IFNG"],
    "cd4_eff": ["CD4", "TBX21", "IL2", "CD40LG"],
    "treg": ["FOXP3", "IL2RA", "CTLA4", "TIGIT"],
    "myeloid_macro": ["CD68", "CD163", "MSR1", "S100A8", "S100A9"],
    "interferon": ["STAT1", "IRF7", "IFIT1", "IFIT3", "MX1"],
    "nrf2_redox": ["NFE2L2", "NQO1", "HMOX1", "GCLC", "GCLM", "SLC7A11"],
    "glutamine": ["GLS", "GLUD1", "SLC1A5", "SLC7A5"],
}
ANCHORS = ["GLS", "NFE2L2", "NQO1"]
CLUSTER = {"t_cell_lymphoid": ["cd8_t", "cd4_eff", "treg"]}

COHORTS = {
    "GSE68465": {"gpl": "GPL96"},
    "GSE72094": {"gpl": "GPL15048"},
}


# --------------------------------------------------------------------------
# 1. series matrix 解析
# --------------------------------------------------------------------------
def read_series_matrix(path: Path):
    """返回: meta(DataFrame index=GSM), expr(DataFrame index=probe, cols=GSM)。"""
    with gzip.open(path, "rt", errors="replace") as f:
        lines = f.read().splitlines()

    # 表头元数据
    sample_meta: dict[str, dict] = {}
    char_rows: list[list[str]] = []
    gsm_order: list[str] = []
    for line in lines:
        if line.startswith("!series_matrix_table_begin"):
            break
        if line.startswith("!Sample_geo_accession"):
            gsm_order = [x.strip().strip('"') for x in line.split("\t")[1:]]
        elif line.startswith("!Sample_characteristics_ch1"):
            char_rows.append([x.strip().strip('"') for x in line.split("\t")[1:]])
    # 解析 characteristics（多行同标签，值形如 "key: value"）
    for row in char_rows:
        for gsm, val in zip(gsm_order, row):
            if ":" in val:
                k, v = val.split(":", 1)
                sample_meta.setdefault(gsm, {})[k.strip().lower()] = v.strip()

    meta = pd.DataFrame(sample_meta).T
    meta.index.name = "gsm"

    # 表达矩阵
    tb = next(i for i, l in enumerate(lines) if l.startswith("!series_matrix_table_begin"))
    te = next(i for i, l in enumerate(lines) if l.startswith("!series_matrix_table_end"))
    header = lines[tb + 1].split("\t")
    gsm_cols = header[1:]
    rows = []
    probes = []
    for l in lines[tb + 2:te]:
        f = l.split("\t")
        probes.append(f[0].strip().strip('"'))
        rows.append([float(x) for x in f[1:]])
    expr = pd.DataFrame(rows, index=probes, columns=gsm_cols)
    return meta, expr


def load_probe_map(gpl: str) -> dict[str, str]:
    df = pd.read_csv(DATA / "platforms" / f"probe_map_{gpl}.csv")
    return dict(zip(df["probe_id"], df["gene_symbol"]))


# --------------------------------------------------------------------------
# 2. 临床字段解析
# --------------------------------------------------------------------------
def _num(x):
    try:
        return float(str(x).replace(",", ""))
    except Exception:
        return np.nan


def parse_stage_proxy(stage: str) -> str:
    """pN0pT1 形式 -> I/II/III 代理分期；无法解析返回 NA。"""
    if pd.isna(stage):
        return np.nan
    m = re.search(r"pT(\d)", stage)
    n = re.search(r"pN(\d)", stage)
    if not m:
        return np.nan
    t = int(m.group(1)); n = int(n.group(1)) if n else 0
    if n >= 2:
        return "III"
    if t >= 3 or n == 1:
        return "II"
    return "I"


def parse_stage_text(stage: str) -> str:
    """文本分期（'2B'/'4'/'III' 等）-> I/II/III/IV；无法解析返回 NA。"""
    if pd.isna(stage):
        return np.nan
    t = str(stage).strip().upper()
    m = re.search(r"(\d)", t)
    if m:
        return {1: "I", 2: "II", 3: "III", 4: "IV"}.get(int(m.group(1)))
    roman = {"I": "I", "II": "II", "III": "III", "IV": "IV"}
    for k in roman:
        if t.startswith(k):
            return roman[k]
    return np.nan


def clinical(meta: pd.DataFrame) -> pd.DataFrame:
    df = meta.copy()
    out = pd.DataFrame(index=df.index)

    def pick(keys):
        for k in keys:
            if k in df.columns:
                return df[k]
        return pd.Series([np.nan] * len(df), index=df.index)

    sex = pick(["sex", "gender"])
    out["sex_male"] = sex.astype(str).str.lower().isin(["male", "m"]).astype("Int64")
    out["age"] = pick(["age", "age_at_diagnosis"]).map(_num)

    vital = pick(["vital_status"]).astype(str).str.lower()
    out["OS_event"] = vital.isin(["dead", "deceased", "1"]).astype("Int64")
    # Alive 记 0；Unknown 置 NA
    out.loc[vital.isin(["nan", "unknown", "na"]), "OS_event"] = pd.NA

    # 生存时间（月）：字段名兼容；days 字段按 30.4375 天/月折算
    time_col = None
    for c in ["months_to_last_contact_or_death", "os_months", "months_to_last_contact",
              "time", "os_time", "survival_time_in_days", "os_days"]:
        if c in df.columns:
            time_col = c
            break
    if time_col:
        raw = pick([time_col]).map(_num)
        if "day" in time_col:
            raw = raw / 30.4375
        out["OS_time"] = raw
    else:
        out["OS_time"] = np.nan

    stage_raw = pick(["disease_stage", "stage", "stage_text", "stage_tnm"])
    # pT/pN 代理分期（68465）；文本分期（72094）
    if stage_raw.astype(str).str.contains("pT", regex=False).any():
        out["stage"] = stage_raw.map(lambda s: parse_stage_proxy(s) if pd.notna(s) else np.nan)
    else:
        out["stage"] = stage_raw.map(lambda s: parse_stage_text(s) if pd.notna(s) else np.nan)

    # 突变字段（若有）：兼容裸列名与 <MUT>_status 列
    for mut in ["KRAS", "STK11", "EGFR", "TP53", "KEAP1", "NFE2L2"]:
        col = None
        for c in df.columns:
            cu = c.upper()
            if cu == mut or cu == f"{mut}_STATUS":
                col = c
                break
        if col is not None:
            v = df[col].astype(str).str.lower()
            out[mut] = v.isin(["mutant", "mut", "1", "yes"]).astype("Int64")
        else:
            out[mut] = pd.NA
    return out


# --------------------------------------------------------------------------
# 3. 基因级表达与签名评分
# --------------------------------------------------------------------------
def probe_to_gene(expr: pd.DataFrame, pmap: dict[str, str]) -> pd.DataFrame:
    gene_map = expr.index.map(lambda p: pmap.get(p))
    gexpr = expr.groupby(gene_map).mean()
    gexpr = gexpr.drop(index=[np.nan], errors="ignore")
    return gexpr


def score_signatures(gexpr: pd.DataFrame):
    log_expr = np.log1p(gexpr)
    z = log_expr.sub(log_expr.mean(axis=1), axis=0).div(
        log_expr.std(axis=1).replace(0, np.nan), axis=0)
    scores, cov_rows = {}, []
    for name, genes in SIGNATURES.items():
        present = [g for g in genes if g in z.index]
        missing = [g for g in genes if g not in z.index]
        scores[name] = z.loc[present].mean(axis=0) if present else np.nan
        cov_rows.append({"signature": name, "n_total": len(genes),
                         "n_present": len(present), "n_missing": len(missing),
                         "present_genes": ";".join(present),
                         "missing_genes": ";".join(missing)})
    score_df = pd.DataFrame(scores)
    # T 细胞簇合并综合评分（与 TCGA B-2 一致：簇内 z 后均值）
    for new, members in CLUSTER.items():
        members = [m for m in members if m in score_df.columns]
        zc = score_df[members].sub(score_df[members].mean()).div(
            score_df[members].std().replace(0, np.nan))
        score_df[new] = zc.mean(axis=1)
    cov_df = pd.DataFrame(cov_rows)
    return score_df, cov_df, z


# --------------------------------------------------------------------------
# 4. Cox 回归
# --------------------------------------------------------------------------
def cox_fit(df: pd.DataFrame, predictors: list[str], covars: list[str],
            duration="OS_time", event="OS_event") -> pd.DataFrame:
    from lifelines import CoxPHFitter
    rows = []
    cols = [duration, event] + covars + predictors
    d = df[cols].dropna().copy()
    d[event] = d[event].astype(int)
    for pred in predictors:
        cph = CoxPHFitter()
        cph.fit(d[[duration, event] + covars + [pred]], duration_col=duration, event_col=event)
        s = cph.summary.loc[pred]
        rows.append({
            "predictor": pred, "n": len(d), "events": int(d[event].sum()),
            "HR": s["exp(coef)"], "HR_lo": s["exp(coef) lower 95%"],
            "HR_hi": s["exp(coef) upper 95%"], "p": s["p"],
            "coef": s["coef"], "se": s["se(coef)"],
        })
    return pd.DataFrame(rows)


def run_cohort(gse: str, cfg: dict):
    print(f"\n===== {gse} =====")
    meta, expr = read_series_matrix(DATA / gse / f"{gse}_series_matrix.txt.gz")
    print(f"  样本 {meta.shape[0]}, 探针 {expr.shape[0]}")
    pmap = load_probe_map(cfg["gpl"])
    gexpr = probe_to_gene(expr, pmap)
    print(f"  基因级矩阵 {gexpr.shape}")

    score_df, cov_df, zgene = score_signatures(gexpr)
    clin = clinical(meta)
    clin.index = score_df.index  # 对齐

    # 锚点基因个体评分（z 表达），加 anchor_ 前缀避免与签名列冲突
    for g in ANCHORS:
        if g in zgene.index:
            score_df[f"anchor_{g}"] = zgene.loc[g]

    df = clin.join(score_df, how="inner")

    # 样本人流记录
    flow = {
        "samples_total": len(df),
        "complete_os": int(df["OS_event"].notna().sum()),
        "complete_age": int(df["age"].notna().sum()),
        "events": int(df.loc[df["OS_event"] == 1].shape[0]),
    }
    print(f"  样本流: {flow}")

    # 协变量：KRAS 有注释才纳入
    covars = ["age", "sex_male"]
    if "KRAS" in df.columns and df["KRAS"].notna().any():
        df["kras_mut"] = df["KRAS"].astype("Int64")
        covars.append("kras_mut")
    # 分期哑变量
    stage_dum = pd.get_dummies(df["stage"], prefix="stage", drop_first=True, dtype=int)
    df = pd.concat([df, stage_dum], axis=1)
    covars += list(stage_dum.columns)

    sig_cols = [c for c in score_df.columns if not c.startswith("anchor_")]
    anchor_cols = [c for c in score_df.columns if c.startswith("anchor_")]
    all_preds = sig_cols + anchor_cols
    # 合并模型与 TCGA B-2 一致：T 细胞簇成员签名不重复入模，保留综合评分
    cluster_members = [mm for members in CLUSTER.values() for mm in members]
    combined_preds = [c for c in sig_cols if c not in cluster_members]

    # 单因素 Cox（无协变量）
    uni = cox_fit(df, all_preds, [])
    uni["model"] = "univariate"
    # 多因素 Cox（逐预测子 + 临床协变量）
    multi = cox_fit(df, all_preds, covars)
    multi["model"] = "multivariable"

    # TCGA 式合并模型：全部签名同时入模
    from lifelines import CoxPHFitter
    d = df[[ "OS_time", "OS_event"] + covars + combined_preds].dropna()
    d["OS_event"] = d["OS_event"].astype(int)
    cph = CoxPHFitter()
    cph.fit(d, duration_col="OS_time", event_col="OS_event")
    comb = cph.summary.loc[combined_preds].reset_index().rename(columns={"covariate": "predictor"})
    comb_rows = []
    for _, r in comb.iterrows():
        comb_rows.append({
            "predictor": r["predictor"], "n": len(d), "events": int(d["OS_event"].sum()),
            "HR": r["exp(coef)"], "HR_lo": r["exp(coef) lower 95%"],
            "HR_hi": r["exp(coef) upper 95%"], "p": r["p"],
            "coef": r["coef"], "se": r["se(coef)"],
        })
    comb_df = pd.DataFrame(comb_rows); comb_df["model"] = "combined_multivariable"

    uni.to_csv(RES / f"{gse}_cox_univariate.csv", index=False)
    multi.to_csv(RES / f"{gse}_cox_multivariable.csv", index=False)
    comb_df.to_csv(RES / f"{gse}_cox_combined.csv", index=False)
    score_df.to_csv(RES / f"{gse}_signature_scores.csv")
    cov_df.to_csv(RES / f"{gse}_gene_coverage.csv", index=False)
    clin.to_csv(RES / f"{gse}_metadata_parsed.csv")

    # STK11 mut vs WT 评分对照（GSE72094）
    if "STK11" in df.columns and df["STK11"].notna().any():
        from scipy.stats import mannwhitneyu
        rows = []
        for c in sig_cols:
            mut = df.loc[df["STK11"] == 1, c].dropna()
            wt = df.loc[df["STK11"] == 0, c].dropna()
            if len(mut) and len(wt):
                u, p = mannwhitneyu(mut, wt, alternative="two-sided")
                rows.append({"predictor": c, "n_mut": len(mut), "n_wt": len(wt),
                             "median_mut": mut.median(), "median_wt": wt.median(),
                             "median_diff": mut.median() - wt.median(), "p_mwu": p})
        pd.DataFrame(rows).to_csv(RES / f"{gse}_stk11_compare.csv", index=False)

    # 汇总打印
    print("  单因素 Cox:")
    for _, r in uni.iterrows():
        print(f"    {r.predictor:18s} HR {r.HR:.2f} ({r.HR_lo:.2f}-{r.HR_hi:.2f}) p={r.p:.3f}")
    return {"flow": flow, "n": len(df)}


if __name__ == "__main__":
    for gse, cfg in COHORTS.items():
        run_cohort(gse, cfg)
