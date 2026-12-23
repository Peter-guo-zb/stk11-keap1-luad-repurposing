# -*- coding: utf-8 -*-
"""
03 汇总外部 GEO 队列复现结果，与 TCGA 主分析基线方向对照，写 External_Validation_Summary.md。
TCGA 基线取自主项目 results/cox_scores.csv（校正 age/sex/KRAS/stage 的多因素合并模型）。
"""
from pathlib import Path
import pandas as pd
import numpy as np

BASE = Path(__file__).resolve().parent.parent
RES = BASE / "results"
TCGA_COX = BASE.parent / "results" / "cox_scores.csv"

COHORTS = ["GSE68465", "GSE72094"]
# TCGA 基线（主项目 cox_scores.csv 中签名/簇行）
BASELINE = {
    "t_cell_lymphoid": {"label": "T-cell lymphoid (CD8/CD4/Treg cluster)"},
    "interferon": {"label": "Interferon response"},
    "nrf2_redox": {"label": "NRF2/redox"},
    "glutamine": {"label": "Glutamine metabolism"},
    "myeloid_macro": {"label": "Myeloid/macrophage"},
}
ORDER = ["t_cell_lymphoid", "interferon", "nrf2_redox", "glutamine", "myeloid_macro"]
ANCHORS = ["anchor_GLS", "anchor_NFE2L2", "anchor_NQO1"]


def load_tcga_baseline():
    if not TCGA_COX.exists():
        return {}
    df = pd.read_csv(TCGA_COX)
    out = {}
    for _, r in df.iterrows():
        out[r["covariate"]] = {
            "HR": r["exp(coef)"], "lo": r["exp(coef) lower 95%"],
            "hi": r["exp(coef) upper 95%"], "p": r["p"]}
    return out


def fmt(hr, lo, hi, p):
    if pd.isna(hr):
        return "—"
    return f"{hr:.3f} ({lo:.3f}–{hi:.3f}), p={p:.3f}"


def direction(hr):
    if pd.isna(hr):
        return "NA"
    return "保护(HR<1)" if hr < 1 else "不良(HR>1)"


def main():
    tcga = load_tcga_baseline()
    lines = []
    lines.append("# 外部 GEO 队列签名–OS 复现汇总\n")
    lines.append("## 1. 样本流与平台\n")
    lines.append("| 队列 | 平台 | 样本总数 | 完整 OS | 事件数 | 完整年龄 | 备注 |")
    lines.append("|---|---|---:|---:|---:|---:|---|")
    cohort_notes = {
        "GSE68465": "Affy HG-U133A (GPL96)；分期为 pT/pN 代理分期；无 KRAS/突变注释；无 KEAP1/NFE2L2 突变调用",
        "GSE72094": "Agilent GPL15048；含 STK11/KRAS/EGFR/TP53 突变注释；无 KEAP1/NFE2L2 突变调用",
    }
    for gse in COHORTS:
        meta_p = RES / f"{gse}_metadata_parsed.csv"
        if not meta_p.exists():
            lines.append(f"| {gse} | — | — | 未下载/未分析 | — | — | — |")
            continue
        m = pd.read_csv(meta_p)
        n_total = len(m)
        n_os = int(m["OS_event"].notna().sum())
        n_ev = int((m["OS_event"] == 1).sum())
        n_age = int(m["age"].notna().sum())
        gpl = "GPL96" if gse == "GSE68465" else "GPL15048"
        lines.append(f"| {gse} | {gpl} | {n_total} | {n_os} | {n_ev} | {n_age} | {cohort_notes[gse]} |")

    # 签名 Cox 对照（以校正协变量的多因素逐预测子模型为主；合并模型见结果 CSV）
    lines.append("\n## 2. 签名–OS 多因素 Cox 对照（校正 age/sex/分期；有 KRAS 注释时纳入 KRAS）\n")
    lines.append("| 签名 | TCGA-LUAD 基线 HR (95% CI), p | GSE68465 HR (95% CI), p | GSE72094 HR (95% CI), p | 方向一致性 |")
    lines.append("|---|---|---|---|---|")

    ext = {}
    for gse in COHORTS:
        p = RES / f"{gse}_cox_multivariable.csv"
        ext[gse] = pd.read_csv(p).set_index("predictor") if p.exists() else None

    for sig in ORDER:
        b = tcga.get(sig)
        btxt = fmt(b["HR"], b["lo"], b["hi"], b["p"]) if b else "—"
        bdir = direction(b["HR"]) if b else "NA"
        cells = {}
        agree = []
        for gse in COHORTS:
            e = ext[gse]
            if e is not None and sig in e.index:
                r = e.loc[sig]
                cells[gse] = fmt(r["HR"], r["HR_lo"], r["HR_hi"], r["p"])
                if b:
                    agree.append(np.sign(r["HR"] - 1) == np.sign(b["HR"] - 1))
            else:
                cells[gse] = "—"
        if agree:
            cons = "一致" if all(agree) else ("部分一致" if any(agree) else "不一致")
        else:
            cons = "—"
        lines.append(f"| {BASELINE[sig]['label']} | {btxt} | {cells['GSE68465']} | {cells['GSE72094']} | {cons} |")

    # 合并模型对照
    lines.append("\n## 3. TCGA 式合并模型（全部签名同时入模，簇成员不重复）\n")
    comb = {g: pd.read_csv(RES / f"{g}_cox_combined.csv").set_index("predictor")
            if (RES / f"{g}_cox_combined.csv").exists() else None for g in COHORTS}
    lines.append("| 签名 | TCGA-LUAD 基线 | GSE68465 合并模型 | GSE72094 合并模型 |")
    lines.append("|---|---|---|---|")
    for sig in ORDER:
        b = tcga.get(sig)
        btxt = fmt(b["HR"], b["lo"], b["hi"], b["p"]) if b else "—"
        c68465 = comb["GSE68465"]; c72094 = comb["GSE72094"]
        t684 = fmt(c68465.loc[sig, "HR"], c68465.loc[sig, "HR_lo"], c68465.loc[sig, "HR_hi"], c68465.loc[sig, "p"]) if c68465 is not None and sig in c68465.index else "—"
        t720 = fmt(c72094.loc[sig, "HR"], c72094.loc[sig, "HR_lo"], c72094.loc[sig, "HR_hi"], c72094.loc[sig, "p"]) if c72094 is not None and sig in c72094.index else "—"
        lines.append(f"| {BASELINE[sig]['label']} | {btxt} | {t684} | {t720} |")

    # 锚点基因（外部队列个体 z 表达 Cox；TCGA 主分析未做锚点个体 Cox，仅作方向参考）
    lines.append("\n## 4. 锚点基因个体 z 表达–OS（外部队列；TCGA 未做锚点个体 Cox，无基线对照）\n")
    lines.append("| 锚点基因 | GSE68465 多因素 HR (95% CI), p | GSE72094 多因素 HR (95% CI), p |")
    lines.append("|---|---|---|")
    for a in ANCHORS:
        gname = a.replace("anchor_", "")
        cells = []
        for gse in COHORTS:
            e = ext[gse]
            if e is not None and a in e.index:
                r = e.loc[a]
                cells.append(fmt(r["HR"], r["HR_lo"], r["HR_hi"], r["p"]))
            else:
                cells.append("—")
        lines.append(f"| {gname} | {cells[0]} | {cells[1]} |")

    # 基因覆盖
    lines.append("\n## 5. 签名基因覆盖（阵列探针→基因映射）\n")
    for gse in COHORTS:
        cov_p = RES / f"{gse}_gene_coverage.csv"
        if not cov_p.exists():
            continue
        cov = pd.read_csv(cov_p)
        lines.append(f"### {gse}\n")
        lines.append("| 签名 | 现存/总数 | 缺失基因 |")
        lines.append("|---|---:|---|")
        for _, r in cov.iterrows():
            mg = r["missing_genes"] if pd.notna(r["missing_genes"]) and str(r["missing_genes"]).strip() else "—"
            lines.append(f"| {r['signature']} | {r['n_present']}/{r['n_total']} | {mg} |")

    # STK11 对照
    stk_p = RES / "GSE72094_stk11_compare.csv"
    if stk_p.exists():
        stk = pd.read_csv(stk_p)
        lines.append("\n## 6. GSE72094 STK11 mut vs WT 评分对照（Mann–Whitney U）\n")
        lines.append("| 预测子 | n_mut | n_wt | 中位 mut | 中位 WT | 差值 | p |")
        lines.append("|---|---:|---:|---:|---:|---:|---:|")
        for _, r in stk.iterrows():
            lines.append(f"| {r['predictor']} | {r['n_mut']} | {r['n_wt']} | {r['median_mut']:.3f} | {r['median_wt']:.3f} | {r['median_diff']:.3f} | {r['p_mwu']:.3f} |")

    lines.append("""
## 7. 限制与口径说明

- **突变亚组无法完整复现**：两 GEO 队列均无 KEAP1/NFE2L2 突变调用；原主分析的 STK11/KEAP1/NFE2L2 共突变 vs WT 亚组对照不能在外部队列完整复现。GSE72094 仅可做 STK11 单基因方向对照。
- **阵列信号口径**：外部队列为芯片表达（MAS5/Agilent 信号），与 TCGA 测序计数不同；仅做队列内 log1p + 跨样本 z 评分与秩/比例风险关联，不与 TCGA 绝对表达水平比较高低。
- **分期代理**：GSE68465 无 TNM 分期文本，按 pT/pN 代理为 I/II/III；GSE72094 以矩阵特征字段为准。
- **队列独立**：两个外部队列独立分析，未与 TCGA 合并；Cox 均为队列内校正模型。
- **锚点基因**：GLS/NFE2L2/NQO1 在 TCGA 主分析中作为差异靶点/网络节点，未单独做个体 Cox 预后检验，故外部锚点 Cox 仅作方向参考，不构成基线复现对照。
""")

    out = RES / "External_Validation_Summary.md"
    out.write_text("\n".join(lines), encoding="utf-8")
    print(f"[OK] 写入 {out}")


if __name__ == "__main__":
    main()
