#!/usr/bin/env python3
"""Assemble a clean, push-ready repository distribution under public_repo/repo_dist/.

Rules follow MANIFEST.md and .gitignore:
- All analysis scripts (scripts/*.py) are committed.
- Only small curated tables and summary result tables are committed.
- Large expression matrices, backups (.bak*, bak_pre_refill*), receptor PDBs,
  docking poses / pdbqt and other regenerable intermediates are excluded.

Run from the project root:
    python scripts/99_prepare_repo_dist.py
"""
from __future__ import annotations

import shutil
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
PUBLIC = ROOT / "public_repo"
DIST = PUBLIC / "repo_dist"

# --- Whitelisted data tables (small, curated) ---
DATA_FILES = [
    "metadata.csv",
    "disease_targets.csv",
    "drug_targets.csv",
    "raw/gdc_luad_maf_filelist.csv",
    "raw/mutation_failed.csv",
    "raw/mutation_rows.csv",
    "raw/mutation_status_by_patient.csv",
]

# --- Whitelisted result tables / provenance / logs ---
RESULTS_FILES = [
    # DE / enrichment / survival
    "de_mut_vs_wt.csv", "gsea_results.csv", "ora_results.csv",
    "signature_scores.csv", "cox_scores.csv", "cox_vif.csv",
    "de_design_qc.csv", "signature_gene_coverage.csv", "s2_qc.csv",
    # Network and ranking
    "intersection_targets.csv", "intersection_prior_nonsig.csv",
    "ppi_nodes.csv", "ppi_edges.csv", "network_topology.csv", "drug_priority.csv",
    # Docking summary
    "docking_summary.csv", "receptor_candidates.csv", "docking_provenance.md",
    # Safety / ADMET
    "admetai_predictions.csv", "admet_safety_summary.csv", "admet_priority.csv",
    "faers_event_safety.csv", "fda_label_safety.csv", "clinical_trials_evidence.csv",
    # Identifier curation
    "chembl_targets_check.csv", "chembl_target_mechanism.csv",
    # Provenance / audit trail
    "cohort_provenance.csv", "smiles_provenance.csv", "network_provenance.csv",
    "s3_provenance.csv", "source_reachability.md",
    # Run logs
    "s1_build.log", "s2_run.log", "s2_rerun.log",
]

# --- External GEO validation: scripts + small derived tables only; raw arrays excluded ---
EXTERNAL_SCRIPTS = [
    "00_download_platforms.py", "01_download_matrix.py",
    "02_reproduce.py", "03_summary.py",
]
EXTERNAL_RESULTS = [
    "GSE68465_cox_univariate.csv", "GSE68465_cox_multivariable.csv", "GSE68465_cox_combined.csv",
    "GSE68465_gene_coverage.csv", "GSE68465_metadata_parsed.csv", "GSE68465_signature_scores.csv",
    "GSE72094_cox_univariate.csv", "GSE72094_cox_multivariable.csv", "GSE72094_cox_combined.csv",
    "GSE72094_gene_coverage.csv", "GSE72094_metadata_parsed.csv", "GSE72094_signature_scores.csv",
    "GSE72094_stk11_compare.csv", "External_Validation_Summary.md",
]

# --- Repository metadata copied to the dist root ---
META_FILES = [
    "README.md", "DATA_AVAILABILITY.md", "MANIFEST.md", "requirements.txt",
    ".gitignore", "CITATION.cff", "LICENSE",
]


def _copy(src: Path, dst: Path) -> None:
    dst.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(src, dst)


def main() -> None:
    if DIST.exists():
        shutil.rmtree(DIST)
    DIST.mkdir(parents=True)

    included: list[str] = []
    excluded: list[str] = []

    # Scripts: commit every .py
    scripts_dir = ROOT / "scripts"
    for py in sorted(scripts_dir.glob("*.py")):
        _copy(py, DIST / "scripts" / py.name)
        included.append(f"scripts/{py.name}")

    # Data whitelist
    for rel in DATA_FILES:
        src = ROOT / "data" / rel
        if src.exists():
            _copy(src, DIST / "data" / rel)
            included.append(f"data/{rel}")
        else:
            excluded.append(f"data/{rel} (missing)")

    # Results whitelist
    for rel in RESULTS_FILES:
        src = ROOT / "results" / rel
        if src.exists():
            _copy(src, DIST / "results" / rel)
            included.append(f"results/{rel}")
        else:
            excluded.append(f"results/{rel} (missing)")

    # External validation scripts + derived tables
    ext_src = ROOT / "external_validation"
    for name in EXTERNAL_SCRIPTS:
        src = ext_src / "scripts" / name
        if src.exists():
            _copy(src, DIST / "external_validation" / "scripts" / name)
            included.append(f"external_validation/scripts/{name}")
        else:
            excluded.append(f"external_validation/scripts/{name} (missing)")
    for rel in EXTERNAL_RESULTS:
        src = ext_src / "results" / rel
        if src.exists():
            _copy(src, DIST / "external_validation" / "results" / rel)
            included.append(f"external_validation/results/{rel}")
        else:
            excluded.append(f"external_validation/results/{rel} (missing)")

    # Metadata to dist root
    for name in META_FILES:
        src = PUBLIC / name
        if src.exists():
            text = src.read_text(encoding="utf-8")
            # In the pushed repository the requirements file sits at the root.
            text = text.replace("public_repo/requirements.txt", "requirements.txt")
            (DIST / name).write_text(text, encoding="utf-8")
            included.append(name)
        else:
            excluded.append(f"public_repo/{name} (missing)")

    # Report excluded regenerable / large / backup artifacts for the record.
    for big in ["data/counts.csv", "data/counts_symbol.csv", "data/expression_symbol.csv"]:
        excluded.append(big + " (large matrix, regenerable from GDC)")
    excluded.append("data/structures/*.pdb (re-fetchable from RCSB PDB)")
    excluded.append("results/docking/ (poses, pdbqt, intermediate receptor/ligand files)")
    excluded.append("results/bak_pre_refill_s2/ (backup snapshot)")
    excluded.append("results/gsea/, results/ora/ (intermediate enrichment outputs)")
    excluded.append("*.bak*, **/bak_pre_refill/ (curation backups)")
    excluded.append("external_validation/data/ (GEO series matrices, platform soft/annot, probe maps; regenerable from GEO)")

    total = sum(f.stat().st_size for f in DIST.rglob("*") if f.is_file())
    print(f"repo_dist assembled at: {DIST}")
    print(f"  included files: {len(included)}")
    print(f"  total size: {total/1024:.1f} KB")
    print("\nIncluded:")
    for item in included:
        print(f"  + {item}")
    print("\nExcluded / not committed:")
    for item in excluded:
        print(f"  - {item}")


if __name__ == "__main__":
    main()
