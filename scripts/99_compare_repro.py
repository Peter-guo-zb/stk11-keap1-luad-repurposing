# -*- coding: utf-8 -*-
"""比较重跑后 results/ 与基线 review_audit/baseline_results/ 的关键数值一致性。"""
import json
from pathlib import Path
import numpy as np
import pandas as pd

BASE = Path(__file__).resolve().parent.parent
NEW = BASE / "results"
OLD = BASE / "review_audit" / "baseline_results"

report = {"de": {}, "cox": {}, "gsea": {}, "signatures": {}, "flags": []}


def load(d, f):
    p = d / f
    return pd.read_csv(p) if p.exists() else None


# ---- DE ----
new_de, old_de = load(NEW, "de_mut_vs_wt.csv"), load(OLD, "de_mut_vs_wt.csv")
if new_de is not None and old_de is not None:
    report["de"]["genes_new"] = int(len(new_de))
    report["de"]["genes_old"] = int(len(old_de))
    sig_new = new_de[(new_de.padj < 0.05) & (new_de.log2FC.abs() > 1)]
    sig_old = old_de[(old_de.padj < 0.05) & (old_de.log2FC.abs() > 1)]
    report["de"]["sig_new"] = int(len(sig_new))
    report["de"]["sig_old"] = int(len(sig_old))
    report["de"]["up_new"] = int((sig_new.log2FC > 0).sum())
    report["de"]["down_new"] = int((sig_new.log2FC < 0).sum())
    # 三靶点比对
    merged = new_de[["log2FC", "padj"]].join(
        old_de[["log2FC", "padj"]], lsuffix="_new", rsuffix="_old", how="inner"
    )
    merged["lfc_diff"] = (merged.log2FC_new - merged.log2FC_old).abs()
    report["de"]["max_abs_lfc_diff_all"] = float(merged.lfc_diff.max())
    for g in ["GLS", "NFE2L2", "NQO1"]:
        if g in new_de.index and g in old_de.index:
            report["de"][g] = {
                "lfc_new": round(float(new_de.loc[g, "log2FC"]), 4),
                "lfc_old": round(float(old_de.loc[g, "log2FC"]), 4),
                "padj_new": float(new_de.loc[g, "padj"]),
                "padj_old": float(old_de.loc[g, "padj"]),
            }

# ---- Cox ----
new_cox, old_cox = load(NEW, "cox_scores.csv"), load(OLD, "cox_scores.csv")
if new_cox is not None and old_cox is not None:
    n = new_cox.set_index("covariate")
    o = old_cox.set_index("covariate")
    rows = {}
    for cov in n.index:
        if cov in o.index:
            hr_d = abs(n.loc[cov, "exp(coef)"] - o.loc[cov, "exp(coef)"])
            p_d = abs(n.loc[cov, "p"] - o.loc[cov, "p"])
            rows[cov] = {
                "hr_new": round(float(n.loc[cov, "exp(coef)"]), 3),
                "hr_old": round(float(o.loc[cov, "exp(coef)"]), 3),
                "p_new": round(float(n.loc[cov, "p"]), 4),
                "p_old": round(float(o.loc[cov, "p"]), 4),
                "hr_diff": round(float(hr_d), 4),
                "p_diff": round(float(p_d), 5),
            }
    report["cox"]["rows"] = rows
    report["cox"]["max_hr_diff"] = round(max(r["hr_diff"] for r in rows.values()), 4)
    report["cox"]["max_p_diff"] = round(max(r["p_diff"] for r in rows.values()), 5)

# ---- GSEA ----
new_g, old_g = load(NEW, "gsea_results.csv"), load(OLD, "gsea_results.csv")
if new_g is not None and old_g is not None:
    report["gsea"]["pathways_new"] = int(len(new_g))
    report["gsea"]["pathways_old"] = int(len(old_g))
    on = new_g.set_index("Term")
    oo = old_g.set_index("Term")
    nes = {}
    for t in on.index:
        if t in oo.index:
            nes[t] = {
                "nes_new": round(float(on.loc[t, "NES"]), 3),
                "nes_old": round(float(oo.loc[t, "NES"]), 3),
                "diff": round(float(on.loc[t, "NES"] - oo.loc[t, "NES"]), 4),
            }
    report["gsea"]["terms"] = nes
    diffs = [v["diff"] for v in nes.values()]
    report["gsea"]["max_nes_diff"] = round(max(diffs), 4) if diffs else None

# ---- Signatures ----
new_s, old_s = load(NEW, "signature_scores.csv"), load(OLD, "signature_scores.csv")
if new_s is not None and old_s is not None:
    report["signatures"]["shape_new"] = list(new_s.shape)
    report["signatures"]["shape_old"] = list(old_s.shape)

out = BASE / "review_audit" / "repro_compare.json"
out.write_text(json.dumps(report, ensure_ascii=False, indent=2), encoding="utf-8")
print(json.dumps(report, ensure_ascii=False, indent=2))
