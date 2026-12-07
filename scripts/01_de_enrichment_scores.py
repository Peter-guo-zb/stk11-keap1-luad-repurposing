# -*- coding: utf-8 -*-
"""
课题 A：STK11/KEAP1 共突变 NSCLC 免疫荒漠重定位 —— S2 差异 / 富集 / 评分 / 预后

输入（data/）：
  counts.csv             基因 x 样本 原始整数计数（unstranded）
  counts_symbol.csv      同源基因名计数（评分用，内部再 log/标准化；非 TPM）
  metadata.csv           sample_id/condition/group/协变量/OS

输出（results/）：
  de_mut_vs_wt.csv      Mut vs WT 差异表达（log2FC, stat, pvalue, padj）
  gsea_results.csv      Hallmark GSEA 全基因排名
  ora_results.csv       ORA 命中基因（KEGG + GO BP）
  signature_scores.csv  样本 x 免疫/代谢签名评分
  cox_scores.csv        签名 + 突变状态 Cox 预后（校正 age/sex/stage/KRAS）
  s2_qc.csv             样本文库量/检出基因/分组质控

设计原则（依 bulk-rnaseq 规范）：
  - DE 用原始计数，不喂 TPM/FPKM；FDR（BH）校正贯穿。
  - 预过滤：每组至少 3 样本计数 >= 10；剔除全零/低表达基因。
  - 主对照 Mut(STK11/KEAP1 任一) vs WT；分组标签在 DE 前固定。
  - 设计矩阵仅纳入实际存在且非缺失主导的协变量；stage/age 缺失样本在相应模型中剔除。
  - 网络不可达时富集降级跳过并记录，不伪造通路结果。

依赖：pandas numpy pydeseq2 gseapy lifelines scikit-learn statsmodels matplotlib seaborn
"""

from pathlib import Path
import sys
import time
import warnings

import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")

BASE = Path(__file__).resolve().parent.parent
DATA = BASE / "data"
RESULTS = BASE / "results"
FIGURES = BASE / "figures"
for d in (DATA, RESULTS, FIGURES):
    d.mkdir(parents=True, exist_ok=True)

# ---------------------------------------------------------------------------
# 签名定义（锚点基因；与 02 清单一致）
# ---------------------------------------------------------------------------
SIGNATURES = {
    "cd8_t": ["CD8A", "CD8B", "GZMB", "PRF1", "IFNG"],
    "cd4_eff": ["CD4", "TBX21", "IL2", "CD40LG"],
    "treg": ["FOXP3", "IL2RA", "CTLA4", "TIGIT"],
    "myeloid_macro": ["CD68", "CD163", "MSR1", "S100A8", "S100A9"],
    "interferon": ["STAT1", "IRF7", "IFIT1", "IFIT3", "MX1"],
    "nrf2_redox": ["NFE2L2", "NQO1", "HMOX1", "GCLC", "GCLM", "SLC7A11"],
    "glutamine": ["GLS", "GLUD1", "SLC1A5", "SLC7A5"],
}

# B-2 共线性处理：高相关（|r|>0.75）的 T 细胞签名簇在 Cox 中合并为单一综合评分，
# 避免 treg 与 cd8_t/cd4_eff 高度相关导致系数与 p 值不稳。簇内取 z-score 后均值。
CORRELATED_CLUSTERS = {
    "t_cell_lymphoid": ["cd8_t", "cd4_eff", "treg"],
}


# ---------------------------------------------------------------------------
# 1. 载入与质控
# ---------------------------------------------------------------------------
def _load_expr():
    """C-3：优先 counts_symbol.csv（同源原始计数），回退旧名 expression_symbol.csv。"""
    for name in ("counts_symbol.csv", "expression_symbol.csv"):
        p = DATA / name
        if p.exists():
            return pd.read_csv(p, index_col=0)
    raise FileNotFoundError("缺少表达/计数矩阵（counts_symbol.csv 或 expression_symbol.csv）")


def load_inputs():
    meta = pd.read_csv(DATA / "metadata.csv")
    counts = pd.read_csv(DATA / "counts.csv", index_col=0)
    expr = _load_expr()

    # 列对齐：counts/expr 只保留 metadata 中的样本
    sample_ids = meta["sample_id"].tolist()
    keep = [s for s in sample_ids if s in counts.columns]
    meta = meta[meta["sample_id"].isin(keep)].reset_index(drop=True)
    counts = counts[meta["sample_id"]]
    expr = expr[meta["sample_id"]]
    print(f"[S2] 载入: counts {counts.shape}, metadata {meta.shape}")
    return counts, expr, meta


def qc_samples(counts: pd.DataFrame, meta: pd.DataFrame) -> pd.DataFrame:
    lib = counts.sum(axis=0)
    det = (counts > 0).sum(axis=0)
    qc = pd.DataFrame({"library_size": lib, "detected_genes": det})
    qc = qc.merge(meta.set_index("sample_id")[["condition", "group"]],
                  left_index=True, right_index=True)
    qc.to_csv(RESULTS / "s2_qc.csv")
    print(f"[S2] 文库量中位 {int(lib.median())}；检出基因中位 {int(det.median())}")
    return qc


def prefilter(counts: pd.DataFrame, meta: pd.DataFrame, min_count: int = 10,
              min_samples_per_group: int = 3) -> pd.DataFrame:
    """每组至少 min_samples_per_group 样本计数 >= min_count。"""
    mut = meta.loc[meta.condition == "Mut", "sample_id"]
    wt = meta.loc[meta.condition == "WT", "sample_id"]
    keep_mut = (counts[mut] >= min_count).sum(axis=1) >= min_samples_per_group
    keep_wt = (counts[wt] >= min_count).sum(axis=1) >= min_samples_per_group
    keep = keep_mut & keep_wt
    print(f"[S2] 预过滤: {counts.shape[0]} -> {int(keep.sum())} 基因")
    return counts.loc[keep]


# ---------------------------------------------------------------------------
# 2. 差异表达（PyDESeq2 0.7）
# ---------------------------------------------------------------------------
def _check_design(design_meta: pd.DataFrame, factors: list[str]) -> pd.DataFrame:
    """B-1 设计矩阵质控：因子水平样本量、满秩校验、残差自由度；落 de_design_qc.csv。

    返回水平样本量表；若矩阵不满秩或存在空/单样本水平，打印显式告警（不静默继续）。
    """
    import numpy as np
    rows = []
    for f in factors:
        vc = design_meta[f].value_counts()
        for level, n in vc.items():
            rows.append({"factor": f, "level": str(level), "n": int(n)})
        low = vc[vc < 2]
        if len(low):
            print(f"[WARN][B-1] 因子 {f} 存在 <2 样本水平: {low.to_dict()}")
    level_df = pd.DataFrame(rows)

    dum = pd.get_dummies(design_meta[factors], columns=factors, drop_first=True, dtype=float)
    X = np.column_stack([np.ones(len(design_meta)), dum.values])
    rank = int(np.linalg.matrix_rank(X))
    full_rank = rank == X.shape[1]
    resid_df = len(design_meta) - rank
    print(f"[S2][B-1] 设计矩阵 {X.shape[0]} 样本 × {X.shape[1]} 列；秩={rank}；"
          f"满秩={full_rank}；残差自由度={resid_df}")
    if not full_rank:
        print("[WARN][B-1] 设计矩阵不满秩！存在共线/冗余因子，需合并或剔除水平后再建模。")

    qc = level_df.copy()
    qc.attrs["rank"] = rank
    qc.attrs["n_cols"] = X.shape[1]
    qc.attrs["full_rank"] = full_rank
    qc.attrs["resid_df"] = resid_df
    qc.to_csv(RESULTS / "de_design_qc.csv", index=False)
    return level_df


def run_deseq2(counts: pd.DataFrame, meta: pd.DataFrame):
    from pydeseq2.dds import DeseqDataSet
    from pydeseq2.ds import DeseqStats

    design_factors = ["condition", "sex", "KRAS", "stage"]
    # 口径说明（B-1）：DE 设计未纳入 age 连续协变量——age 缺失 10 例，纳入会缩减样本；
    # age 仅在 Cox 预后模型中作为协变量并剔除缺失。若后续要在 DE 校正年龄，需先补全 age。
    # 分类因子统一为字符串；stage 8 例缺失 -> 'Unknown' 占位保持样本
    design_meta = meta.set_index("sample_id").copy()
    design_meta["stage"] = design_meta["stage"].fillna("Unknown").astype(str)
    design_meta["KRAS"] = design_meta["KRAS"].astype(str)
    design_meta["sex"] = design_meta["sex"].astype(str)
    design_meta["condition"] = design_meta["condition"].astype(str)

    # B-1：建模前全秩/水平/自由度校验
    _check_design(design_meta, design_factors)

    dds = DeseqDataSet(
        counts=counts.T,
        metadata=design_meta,
        design_factors=design_factors,
        refit_cooks=True,
        quiet=False,
    )
    dds.deseq2()
    stat = DeseqStats(dds, contrast=("condition", "Mut", "WT"), alpha=0.05)
    stat.summary()
    de = stat.results_df.copy()
    de.index.name = "gene"
    # 规范列名
    rename = {}
    if "log2FoldChange" in de.columns:
        rename["log2FoldChange"] = "log2FC"
    de = de.rename(columns=rename)
    de.to_csv(RESULTS / "de_mut_vs_wt.csv")
    n_sig = int(((de["padj"] < 0.05) & (de["log2FC"].abs() > 1)).sum())
    print(f"[S2] DE 完成；padj<0.05 & |log2FC|>1: {n_sig} 基因")
    return de


# ---------------------------------------------------------------------------
# 3. 通路富集：GSEA（全排名）+ ORA（命中基因）
# ---------------------------------------------------------------------------
def run_gsea(de: pd.DataFrame):
    import gseapy as gp

    if "stat" not in de.columns:
        print("[S2][WARN] DE 无 stat 列，跳过 GSEA")
        return pd.DataFrame()
    rank = de["stat"].dropna().sort_values(ascending=False)
    try:
        pre = gp.prerank(
            rnk=rank,
            gene_sets="MSigDB_Hallmark_2020",
            organism="human",
            outdir=str(RESULTS / "gsea"),
            seed=42,
            verbose=False,
            no_plot=True,
        )
        res = pre.res2d.copy()
        res.to_csv(RESULTS / "gsea_results.csv", index=False)
        print(f"[S2] GSEA Hallmark: {len(res)} 条通路")
        return res
    except Exception as e:  # noqa: BLE001
        print(f"[S2][WARN] GSEA 失败/网络不可达: {e}")
        return pd.DataFrame()


def run_ora(de: pd.DataFrame):
    import gseapy as gp

    hits = de[(de["padj"] < 0.05) & (de["log2FC"].abs() > 1)].index.tolist()
    if len(hits) < 10:
        print(f"[S2] ORA 命中基因不足（{len(hits)}），跳过")
        return pd.DataFrame()
    try:
        ora = gp.enrichr(
            gene_list=hits,
            gene_sets=["KEGG_2021_Human", "GO_Biological_Process_2023"],
            organism="human",
            outdir=str(RESULTS / "ora"),
        )
        res = ora.results.copy()
        res.to_csv(RESULTS / "ora_results.csv", index=False)
        print(f"[S2] ORA: {len(res)} 条富集项；命中 {len(hits)} 基因")
        return res
    except Exception as e:  # noqa: BLE001
        print(f"[S2][WARN] ORA 失败/网络不可达: {e}")
        return pd.DataFrame()


# ---------------------------------------------------------------------------
# 4. 免疫/代谢签名评分（log1p 后 z-score 平均；样本 x 评分）
# ---------------------------------------------------------------------------
def signature_scores(expr: pd.DataFrame) -> pd.DataFrame:
    log_expr = np.log1p(expr)
    z = log_expr.sub(log_expr.mean(axis=1), axis=0).div(log_expr.std(axis=1).replace(0, np.nan), axis=0)
    scores = {}
    coverage_rows = []
    for name, genes in SIGNATURES.items():
        present = [g for g in genes if g in z.index]
        missing = [g for g in genes if g not in z.index]
        if present:
            scores[name] = z.loc[present].mean(axis=0)
        else:
            scores[name] = np.nan
        # C-7：留痕每个签名的 present/missing 基因，避免缺失基因被静默排除
        coverage_rows.append({
            "signature": name,
            "n_total": len(genes),
            "n_present": len(present),
            "n_missing": len(missing),
            "present_genes": ";".join(present),
            "missing_genes": ";".join(missing),
        })
    score_df = pd.DataFrame(scores)
    score_df.index.name = "sample_id"
    score_df.to_csv(RESULTS / "signature_scores.csv")
    cov_df = pd.DataFrame(coverage_rows)
    cov_df.to_csv(RESULTS / "signature_gene_coverage.csv", index=False)
    n_missing_total = int(cov_df["n_missing"].sum())
    print(f"[S2] 签名评分: {score_df.shape[1]} 个签名 x {score_df.shape[0]} 样本；"
          f"缺失基因 {n_missing_total} 个（见 signature_gene_coverage.csv）")
    return score_df


# ---------------------------------------------------------------------------
# 5. 预后关联（Cox 回归，校正协变量）
# ---------------------------------------------------------------------------
def _vif_table(X: pd.DataFrame) -> pd.DataFrame:
    """对数值协变量表计算 VIF；返回每个变量的 VIF 与是否 >5（共线提示）。"""
    from statsmodels.stats.outliers_influence import variance_inflation_factor
    import statsmodels.api as sm
    Xc = sm.add_constant(X, has_constant="add")
    rows = []
    for i, c in enumerate(X.columns):
        vif = variance_inflation_factor(Xc.values, i + 1)
        rows.append({"variable": c, "vif": round(float(vif), 3), "collinear": bool(vif > 5)})
    return pd.DataFrame(rows)


def survival_association(score_df: pd.DataFrame, meta: pd.DataFrame):
    from lifelines import CoxPHFitter

    clin = meta[["sample_id", "OS_time", "OS_event", "age", "sex", "stage",
                 "KRAS", "condition"]].copy()
    clin = clin.merge(score_df, left_on="sample_id", right_index=True, how="inner")
    # 协变量编码
    clin["sex_male"] = (clin["sex"] == "male").astype(int)
    # C-8：KRAS 应为 0/1 二值编码；先转数值并校验取值集合，非法值显式告警而非静默报错
    clin["KRAS"] = pd.to_numeric(clin["KRAS"], errors="coerce")
    kras_vals = set(clin["KRAS"].dropna().unique().tolist())
    illegal = kras_vals - {0, 1}
    if illegal:
        print(f"[WARN][C-8] KRAS 存在非 0/1 取值 {sorted(illegal)}，请核对临床表编码")
    clin["kras_mut"] = clin["KRAS"].astype(int)
    clin["cond_mut"] = (clin["condition"] == "Mut").astype(int)
    clin["age"] = clin["age"].astype(float)
    # 剔除 age 缺失；stage 做哑变量
    clin = clin.dropna(subset=["age"]).reset_index(drop=True)
    clin = pd.get_dummies(clin, columns=["stage"], drop_first=True, dtype=int)

    # B-2：高相关签名簇合并为综合评分（簇内 z-score 后取均值），原簇成员不再单独入模
    cluster_members = {m for members in CORRELATED_CLUSTERS.values() for m in members}
    model_scores = [c for c in score_df.columns if c not in cluster_members]
    for new_name, members in CORRELATED_CLUSTERS.items():
        members = [m for m in members if m in clin.columns]
        if members:
            z = clin[members].sub(clin[members].mean()).div(clin[members].std().replace(0, np.nan))
            clin[new_name] = z.mean(axis=1)
            model_scores.append(new_name)

    covars = ["age", "sex_male", "kras_mut"] + [c for c in clin.columns if c.startswith("stage_")]
    model_cols = ["OS_time", "OS_event", "cond_mut"] + covars + model_scores
    model_cols = [c for c in model_cols if c in clin.columns]
    df = clin[model_cols].dropna()

    # VIF 诊断（仅数值型模型变量；分类哑变量不纳入）
    vif_num = ["age", "cond_mut", "kras_mut", "sex_male"] + model_scores
    vif_num = [c for c in vif_num if c in df.columns]
    vif_df = _vif_table(df[vif_num].astype(float))
    vif_df.to_csv(RESULTS / "cox_vif.csv", index=False)
    n_high = int(vif_df["collinear"].sum())

    cph = CoxPHFitter()
    cph.fit(df, duration_col="OS_time", event_col="OS_event")
    summary = cph.summary.copy()
    summary.to_csv(RESULTS / "cox_scores.csv")
    print(f"[S2] Cox 拟合: n={len(df)}, 事件={int(df['OS_event'].sum())}; "
          f"模型签名 {len(model_scores)} 个; VIF>5 变量 {n_high} 个（见 cox_vif.csv）")
    return summary


def main():
    t0 = time.time()
    counts, expr, meta = load_inputs()
    qc_samples(counts, meta)
    counts_f = prefilter(counts, meta)
    de = run_deseq2(counts_f, meta)
    run_gsea(de)
    run_ora(de)
    scores = signature_scores(expr)
    survival_association(scores, meta)
    print(f"[S2] 全部完成，耗时 {time.time() - t0:.0f}s；结果见 results/")


if __name__ == "__main__":
    main()
