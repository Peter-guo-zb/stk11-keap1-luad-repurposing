# -*- coding: utf-8 -*-
"""
课题 A：S3-S4 药物-靶点-疾病交集与网络加权排序。

输入：
  data/drug_targets.csv    drug, drugbank_id, indication, target_symbol, action_type,
                           smiles, drug_class, stage, evidence_note
  data/disease_targets.csv target_symbol, source, evidence_score, category,
                           de_log2FC, de_padj, evidence_tier
  results/de_mut_vs_wt.csv 索引为基因 symbol
  results/network_topology.csv  target_symbol, degree, betweenness, closeness, kcore
  results/gsea_results.csv / ora_results.csv  通路富集（可选）
  data/expression_symbol.csv, results/signature_scores.csv  基因-签名相关（可选）

输出：
  results/intersection_targets.csv  交集靶点与对应药物（含各维度分）
  results/drug_priority.csv         候选药物加权排序与 Tier 分层

评分维度（权重预先固定，见方案 6.3）：
  topology 0.25  网络拓扑（度/介数/kcore 百分位）
  de       0.25  亚型差异显著性（-log10 padj 归一化）
  enrich   0.15  通路富集命中（GSEA 显著通路 lead 基因 / ORA 命中）
  immune_metabolic 0.15  与免疫/代谢签名的 |Spearman| 相关均值
  druggability 0.10  可成药性（已知配体/上市或临床阶段）
  safety   0.10  安全性（当前无 FAERS 数据，置中性 0.5，留接口）

【占位分口径声明（C-5）】以下分值为数据缺口下的中性/保守占位，非实测成药性或毒性，
后续接入 FAERS/定量 ADMET 后应替换；成文方法部分须同步说明：
  - enrich_score：未命中富集基因集时记 0.5（中性），命中记 1.0；非富集显著性打分。
  - corr_val：矩阵中无签名相关系数（缺失）时填 0.3（保守偏低），有值则用 |Spearman| 均值。
  - drug_score：有可解析 SMILES 即记 1.0；注意 SMILES 可解析 ≠ 真实成药性，仅表示可做结构计算；
    无 SMILES 时按上市/临床阶段记 0.7，否则中性 0.5。
  - safety_score：全部置 0.5（中性）；FAERS 严重不良反应频次与定量毒性模型尚未接入。
  - Tier 阈值 0.45 / 0.6 为固定可复现切分；当前主排序样本仅 3 条，分层区分度有限，
    结果应结合 DE 方向、对接与机制证据综合判断，阈值可在结果表附敏感性说明。
"""

from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import spearmanr

BASE = Path(__file__).resolve().parent.parent
DATA = BASE / "data"
RESULTS = BASE / "results"

WEIGHTS = {
    "topology": 0.25,
    "de": 0.25,
    "enrichment": 0.15,
    "immune_metabolic": 0.15,
    "druggability": 0.10,
    "safety": 0.10,
}

# 交集/排序的 DE 显著性口径（修复 C-1：旧版仅判断“在 DE 表索引中”，未要求显著）
DE_PADJ_CUTOFF = 0.05
DE_LFC_CUTOFF = 0.0  # 0.0 = 仅要求 FDR 显著；设为 1.0 可叠加 |log2FC|>1

# 与本课题机制最相关的 Hallmark 通路（上调/下调方向均纳入）
FOCUS_PATHWAYS = {
    "INTERFERON_GAMMA_RESPONSE", "INTERFERON_ALPHA_RESPONSE", "INFLAMMATORY_RESPONSE",
    "REACTIVE_OXYGEN_SPECIES_PATHWAY", "GLYCOLYSIS", "MTORC1_SIGNALING",
    "EPITHELIAL_MESENCHYMAL_TRANSITION", "FATTY_ACID_METABOLISM", "MYC_TARGETS_V1",
}


def load_inputs():
    drug = pd.read_csv(DATA / "drug_targets.csv")
    dis = pd.read_csv(DATA / "disease_targets.csv")
    de = pd.read_csv(RESULTS / "de_mut_vs_wt.csv", index_col=0)
    return drug, dis, de


# ---------------------------------------------------------------------------
# 富集命中基因集
# ---------------------------------------------------------------------------
def _enrich_gene_set() -> set:
    genes = set()
    gsea_path = RESULTS / "gsea_results.csv"
    if gsea_path.exists():
        g = pd.read_csv(gsea_path)
        g = g[g["FDR q-val"] < 0.05]
        # 聚焦通路 + 全部显著通路的 lead 基因都计入
        for lead in g["Lead_genes"].dropna():
            for gname in str(lead).split(";"):
                gname = gname.strip()
                if gname:
                    genes.add(gname)
    ora_path = RESULTS / "ora_results.csv"
    if ora_path.exists():
        o = pd.read_csv(ora_path)
        o = o[o["Adjusted P-value"] < 0.05]
        for glist in o["Genes"].dropna():
            for gname in str(glist).split(";"):
                gname = gname.strip()
                if gname:
                    genes.add(gname)
    return genes


# ---------------------------------------------------------------------------
# 基因-签名相关（免疫/代谢维度）
# ---------------------------------------------------------------------------
def _gene_signature_corr(genes: list[str]) -> pd.Series:
    expr_path = next((DATA / n for n in ("counts_symbol.csv", "expression_symbol.csv")
                      if (DATA / n).exists()), None)
    score_path = RESULTS / "signature_scores.csv"
    if expr_path is None or not score_path.exists():
        return pd.Series(dtype=float)
    expr = pd.read_csv(expr_path, index_col=0)
    scores = pd.read_csv(score_path, index_col=0)
    out = {}
    for g in genes:
        if g not in expr.index:
            continue
        row = expr.loc[g]
        cors = []
        for s in scores.columns:
            r, _ = spearmanr(row, scores[s])
            cors.append(abs(r) if pd.notna(r) else 0.0)
        out[g] = float(np.mean(cors))
    return pd.Series(out, name="sig_corr")


def intersect_targets(drug: pd.DataFrame, dis: pd.DataFrame, de: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    """疾病靶点 ∩ 药物靶点；再按 DE 显著性拆为两组。

    - 显著交集（进入加权排序）：靶点在疾病集内，且 padj<DE_PADJ_CUTOFF（可选叠加 |log2FC|）。
    - 机制先验未显著（单列备查，不与显著靶点同池排序）：在疾病集内但 DE 不显著/缺失。
    """
    disease_set = set(dis["target_symbol"])
    drug["in_disease"] = drug["target_symbol"].isin(disease_set)
    cand = drug[drug["in_disease"]].copy()
    cand["de_padj"] = cand["target_symbol"].map(de["padj"])
    cand["de_log2FC"] = cand["target_symbol"].map(de["log2FC"])

    sig_mask = (
        cand["de_padj"].notna()
        & (cand["de_padj"] < DE_PADJ_CUTOFF)
        & (cand["de_log2FC"].abs() > DE_LFC_CUTOFF)
    )
    inter = cand[sig_mask].copy()
    prior = cand[~sig_mask].copy()
    prior["note"] = "机制先验，本队列 DE 不显著；不进入主排序"

    inter.to_csv(RESULTS / "intersection_targets.csv", index=False)
    prior.to_csv(RESULTS / "intersection_prior_nonsig.csv", index=False)
    print(f"[S4] DE 显著交集 {len(inter)} 条；机制先验未显著 {len(prior)} 条（单列备查）")
    return inter, prior


def score_candidates(inter: pd.DataFrame, topo: pd.DataFrame | None = None) -> pd.DataFrame:
    df = inter.copy()

    # 1) DE 显著性分：-log10(padj) 归一化到 0–1
    df["de_score"] = -np.log10(df["de_padj"].clip(lower=1e-10))
    lo, hi = df["de_score"].min(), df["de_score"].max()
    df["de_score"] = (df["de_score"] - lo) / (hi - lo + 1e-9)

    # 2) 拓扑分
    if topo is not None and not topo.empty:
        df = df.merge(topo, on="target_symbol", how="left")
        for c in ("degree", "betweenness", "kcore"):
            if c in df.columns:
                df[c] = pd.to_numeric(df[c], errors="coerce").fillna(0)
        df["topo_score"] = (
            df["degree"].rank(pct=True) * 0.5
            + df["betweenness"].rank(pct=True) * 0.3
            + df["kcore"].rank(pct=True) * 0.2
        )
    else:
        df["topo_score"] = 0.5

    # 3) 富集命中：命中富集基因集记 1，否则 0.5（中性占位，非富集显著性打分）
    enrich_genes = _enrich_gene_set()
    df["enrich_score"] = np.where(df["target_symbol"].isin(enrich_genes), 1.0, 0.5)

    # 4) 免疫/代谢签名相关（|Spearman| 均值，归一化）；缺失填 0.3（保守偏低占位）
    corr = _gene_signature_corr(df["target_symbol"].unique().tolist())
    df["corr_val"] = df["target_symbol"].map(corr).fillna(0.3)
    df["immune_metabolic_score"] = (df["corr_val"] - df["corr_val"].min()) / (
        df["corr_val"].max() - df["corr_val"].min() + 1e-9
    )

    # 5) 可成药性：有可解析 SMILES 记 1（注意：可解析 ≠ 真实成药性，仅表示可做结构计算）；
    #    无 SMILES 时上市/临床阶段记 0.7，天然/工具药中性 0.5
    def druggable(row):
        if pd.notna(row.get("smiles")) and str(row["smiles"]).strip():
            return 1.0
        stage = str(row.get("stage", ""))
        if stage in ("approved", "clinical_trial", "phase1"):
            return 0.7
        return 0.5
    df["drug_score"] = df.apply(druggable, axis=1)

    # 6) 安全性：无 FAERS 数据，中性 0.5（留接口，后续接 FAERS 严重不良反应）
    df["safety_score"] = 0.5

    # 综合加权
    df["priority_score"] = (
        WEIGHTS["topology"] * df["topo_score"]
        + WEIGHTS["de"] * df["de_score"]
        + WEIGHTS["enrichment"] * df["enrich_score"]
        + WEIGHTS["immune_metabolic"] * df["immune_metabolic_score"]
        + WEIGHTS["druggability"] * df["drug_score"]
        + WEIGHTS["safety"] * df["safety_score"]
    )
    df = df.sort_values("priority_score", ascending=False).reset_index(drop=True)

    # 分层：固定阈值 0.45 / 0.6，可复现；小样本下分层区分度有限，需结合其他证据综合判断
    df["tier"] = pd.cut(
        df["priority_score"], bins=[-1, 0.45, 0.6, 2], labels=["Tier 3", "Tier 2", "Tier 1"]
    )
    df.to_csv(RESULTS / "drug_priority.csv", index=False)
    return df


def main():
    drug, dis, de = load_inputs()
    inter, prior = intersect_targets(drug, dis, de)
    topo_path = RESULTS / "network_topology.csv"
    topo = pd.read_csv(topo_path) if topo_path.exists() else None
    ranked = score_candidates(inter, topo)
    print(f"交集靶点药物记录: {len(ranked)}；Top 候选:")
    cols = ["drug", "target_symbol", "de_score", "topo_score", "enrich_score",
            "immune_metabolic_score", "priority_score", "tier"]
    print(ranked[cols].round(3).to_string(index=False))
    if len(prior):
        print("\n机制先验未显著（未进入主排序）:")
        print(prior[["drug", "target_symbol", "de_log2FC", "de_padj"]].to_string(index=False))


if __name__ == "__main__":
    main()
