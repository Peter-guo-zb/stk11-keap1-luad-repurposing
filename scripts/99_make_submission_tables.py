# -*- coding: utf-8 -*-
"""Generate submission Tables 1-5 (Markdown + CSV) from archived results."""
import pandas as pd
from pathlib import Path

ROOT = Path(r"C:\Users\Admin\Doubao\chats\2026-12-05\new-chat\课题A_STK11_KEAP1免疫荒漠重定位")
RES = ROOT / "results"
OUT = ROOT / "submission" / "Tables"
OUT.mkdir(parents=True, exist_ok=True)


def fmt(x, nd=3):
    if pd.isna(x):
        return "—"
    return f"{float(x):.{nd}f}"


# ---------- Table 2: intersecting targets / Tier 1 priority ----------
prio = pd.read_csv(RES / "drug_priority.csv")
t2_cols = ["drug", "target_symbol", "action_type", "drugbank_id", "molecule_chembl_id",
           "drug_class", "indication_grade", "de_padj", "de_log2FC", "priority_score", "tier"]
t2 = prio[t2_cols].copy()
t2["drugbank_id"] = t2["drugbank_id"].fillna("").replace("", "—")
t2["de_padj"] = t2["de_padj"].map(lambda v: f"{v:.3e}")
t2["de_log2FC"] = t2["de_log2FC"].map(lambda v: f"{v:.3f}")
t2["priority_score"] = t2["priority_score"].map(lambda v: f"{v:.4f}")
t2 = t2.rename(columns={
    "drug": "Drug", "target_symbol": "Target", "action_type": "Action",
    "drugbank_id": "DrugBank ID", "molecule_chembl_id": "ChEMBL molecule",
    "drug_class": "Class", "indication_grade": "Indication grade",
    "de_padj": "DE padj", "de_log2FC": "DE log2FC", "priority_score": "Priority score",
    "tier": "Tier"})
t2.to_csv(OUT / "Table2_priority_targets.csv", index=False, encoding="utf-8-sig")

# ---------- Table 3: docking ----------
dock = pd.read_csv(RES / "docking_summary.csv")
t3 = dock[["drug", "target_symbol", "receptor", "binding_kcal_mol", "box"]].copy()
t3["binding_kcal_mol"] = t3["binding_kcal_mol"].map(lambda v: f"{v:.3f}")
t3 = t3.rename(columns={
    "drug": "Drug", "target_symbol": "Target", "receptor": "Receptor (PDB)",
    "binding_kcal_mol": "Binding estimate (kcal/mol)", "box": "Docking box (Å)"})
t3.to_csv(OUT / "Table3_docking.csv", index=False, encoding="utf-8-sig")

# ---------- Table 4: ADMET + FAERS ----------
safe = pd.read_csv(RES / "admet_safety_summary.csv")
prob_cols = ["hERG", "DILI", "AMES", "Carcinogens_Lagunin", "Pgp_Broccatelli",
             "BBB_Martins", "Bioavailability_Ma", "QED"]
t4 = safe[["drug"] + prob_cols + ["safety_score", "risk_flags",
                                  "faers_total", "serious_ae_count", "death_count", "faers_status"]].copy()
for c in prob_cols + ["safety_score"]:
    t4[c] = t4[c].map(lambda v: fmt(v))
for c in ["faers_total", "serious_ae_count", "death_count"]:
    t4[c] = t4[c].map(lambda v: "—" if pd.isna(v) else str(int(v)))
t4["risk_flags"] = t4["risk_flags"].fillna("—").replace("", "—")

def faers_status(v):
    if pd.isna(v):
        return "—"
    if "有公开报告" in str(v):
        return "Public FAERS reports"
    if "无 FAERS" in str(v):
        return "No public FAERS report (investigational/natural product)"
    return str(v)

t4["faers_status"] = t4["faers_status"].map(faers_status)
t4 = t4.rename(columns={
    "drug": "Drug", "hERG": "hERG", "DILI": "DILI", "AMES": "AMES",
    "Carcinogens_Lagunin": "Carcinogenicity", "Pgp_Broccatelli": "P-gp substrate",
    "BBB_Martins": "BBB", "Bioavailability_Ma": "Bioavailability", "QED": "QED",
    "safety_score": "Safety score", "risk_flags": "Model risk flags",
    "faers_total": "FAERS total", "serious_ae_count": "Serious reports",
    "death_count": "Death reports", "faers_status": "FAERS status"})
t4.to_csv(OUT / "Table4_admet_faers.csv", index=False, encoding="utf-8-sig")

# ---------- Markdown writers ----------
def md_table(df):
    head = "| " + " | ".join(df.columns) + " |"
    sep = "| " + " | ".join(["---"] * len(df.columns)) + " |"
    rows = ["| " + " | ".join(str(x) for x in r) + " |" for r in df.itertuples(index=False)]
    return "\n".join([head, sep] + rows)


# Table 1 markdown (hand-summarized from cohort provenance / design QC)
t1_md = """### Table 1. Cohort characteristics (n = 501 TCGA-LUAD samples)

| Characteristic | Value |
| --- | --- |
| Mutant (Mut) / Wild-type (WT) | 130 / 371 |
| Mut composition: double-mutant / KEAP1-only / STK11-only | 20 / 67 / 43 |
| Sex: female / male | 271 / 230 |
| KRAS mutation: no / yes | 366 / 135 |
| Stage: I / II / III / IV / unknown | 268 / 120 / 80 / 25 / 8 |
| Overall survival: events / censored | 182 / 319 |
| Cox model: included patients / events | 491 / 179 |
| MAF covered / uncovered (presumed wild-type) | 376 / 125 |

*Notes:* The primary contrast is STK11/KEAP1/NFE2L2 functional-mutant versus wild-type. Samples without a retrieved MAF were flagged as uncovered and treated as presumed wild-type, distinct from sequence-confirmed WT. Covariate distributions above are cohort-wide; group-stratified cross-tabulations are available in the repository metadata (`data/metadata.csv`). The Cox model excluded 10 patients with missing age; VIF for retained covariates was ≤5."""

(OUT / "Table1_cohort.md").write_text(t1_md, encoding="utf-8")

# Table 2 markdown
t2_header = """### Table 2. Intersecting differentially expressed targets and Tier 1 prioritized drug–target pairs

"""
t2_note = """

*Notes:* Only targets with FDR-significant differential expression (padj <0.05, |log2FC| >1) entered primary ranking. Four additional mechanism-prioritized pairs—metformin–PRKAA1, metformin–MTOR, canagliflozin–AKT1 and sapanisertib–MTOR—were retained as prior hypotheses but excluded from primary ranking because their targets were not differentially expressed in this cohort (see `results/intersection_prior_nonsig.csv`). DrugBank/ChEMBL identifiers were verified by generic-name and structure matching as described in Methods 2.6."""
(OUT / "Table2_priority_targets.md").write_text(t2_header + md_table(t2) + t2_note, encoding="utf-8")

# Table 3 markdown
t3_header = """### Table 3. Molecular docking estimates for leading drug–target combinations

"""
t3_note = """

*Notes:* Binding estimates are AutoDock Vina 1.2.7 conformational pre-screening scores (kcal/mol) and do not constitute measured experimental affinities. Receptor structures were retrieved from the RCSB PDB; docking provenance is recorded in `results/docking_provenance.md`."""
(OUT / "Table3_docking.md").write_text(t3_header + md_table(t3) + t3_note, encoding="utf-8")

# Table 4 markdown
t4_header = """### Table 4. ADMET-AI model predictions and openFDA FAERS spontaneous-report counts

"""
t4_note = """

*Notes:* Probabilities are ADMET-AI model-derived predictions (0–1), not experimentally measured toxicities; higher values indicate greater predicted risk where the endpoint is adverse. FAERS counts are openFDA spontaneous reports, subject to reporting bias, under-reporting and confounding by indication; absence of a FAERS record for investigational/natural-product candidates does not imply greater safety. Approved comparators are listed for context. Source: `results/admet_safety_summary.csv`, `results/faers_event_safety.csv`."""
(OUT / "Table4_admet_faers.md").write_text(t4_header + md_table(t4) + t4_note, encoding="utf-8")

# Table 5 markdown (verified trial records)
t5_md = """### Table 5. Key clinical-trial evidence for telaglenastat-related agents

| Drug | NCT | Phase | Design / condition | Status | Evidence note |
| --- | --- | --- | --- | --- | --- |
| Telaglenastat + pembrolizumab + chemotherapy | NCT04265534 (KEAPSAKE) | Phase 2 | Randomized, double-blind, placebo-controlled; first-line metastatic KEAP1/NRF2-mutant non-squamous NSCLC | Discontinued November 2021 after interim analysis showed lack of clinical benefit | No clinical benefit demonstrated in this population |
| Telaglenastat + nivolumab | NCT02771626 | Phase 1/2 | Open-label; metastatic melanoma, renal cell carcinoma and NSCLC | Terminated (lack of efficacy) | No responses among previously treated NSCLC patients |
| Telaglenastat (BeGIN basket) | NCT03872427 | Phase 2 | Basket trial; NF1 / KEAP1-NRF2 / STK11-LKB1 mutant solid tumors | Active, not recruiting; no results posted | Mechanism-relevant basket enrollment; efficacy not reported |
| Telaglenastat + sapanisertib | NCT04250545 | Phase 1 | Open-label; advanced NSCLC, brain and leptomeningeal metastases | Active, not recruiting; no results posted | Combination exploration in advanced NSCLC; efficacy not reported |

*Notes:* Trial status and design were checked against the ClinicalTrials.gov registry and public sponsor records on 2026-12-07. These records bound the clinical-evidence interpretation in Discussion 4.4; none of the Tier 1 pairs has demonstrated clinical efficacy in STK11/KEAP1-mutant NSCLC."""
(OUT / "Table5_clinical_trials.md").write_text(t5_md, encoding="utf-8")

print("Tables written to", OUT)
for f in sorted(OUT.iterdir()):
    print(" -", f.name)
