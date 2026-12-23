# Repository Manifest — What Goes Into the Public Repository

This manifest lists the files to be committed to the public code/minimal-data repository
(GitHub repository, archived on Zenodo for a permanent DOI). Paths are relative to the
project root `课题A_STK11_KEAP1免疫荒漠重定位/`.

## 1. Source scripts (`scripts/`) — commit all

| Script | Stage |
|---|---|
| `00_build_cohort.py` | Cohort build: mutation MAF parsing, count matrix, metadata merge |
| `00a_extract_mutations.py` | Incremental MAF-to-patient mutation calls |
| `00b_build_matrix_metadata.py` | Rebuild expression matrix alignment and metadata |
| `01_de_enrichment_scores.py` | DESeq2 DE, GSEA/ORA, immune/metabolic signatures, Cox model |
| `02_intersection_network_ranking.py` | Drug–target ∩ disease–gene intersection and weighted ranking |
| `03_build_s3_target_tables.py` | Drug–target and disease–target input table construction |
| `03_docking_batch.py` | Docking batch skeleton (historical) |
| `03a_docking_vina.py` | Vina docking: receptor/ligand preparation and binding scoring |
| `04_admet_safety.py` | RDKit physicochemical / Lipinski assessment |
| `04a_fetch_drug_smiles.py` | PubChem PUG-REST SMILES retrieval |
| `04b_admetai_predict.py` | ADMET-AI 27-endpoint prediction and safety summary |
| `04c_faers_event.py` | openFDA FAERS spontaneous-report counts |
| `04d_molecule_chembl_id.py` | Drug ChEMBL ID by SMILES exact match |
| `04e_inchikey_chembl_match.py` | InChIKey cross-check to remaining ChEMBL records |
| `05_string_network_topology.py` | STRING PPI edges and network topology metrics |
| `06_fetch_receptor_structures.py` | RCSB receptor structure retrieval by UniProt accession |
| `06a_indication_evidence.py` | Indication grading from openFDA labels and ClinicalTrials.gov |
| `06b_drugbank_id_backfill.py` | DrugBank ID backfill and verification |
| `06c_priority_admet_merge.py` | Merge model safety scores and DB IDs into priority table |

### `external_validation/scripts/` — independent GEO LUAD cohort reproduction

| Script | Stage |
|---|---|
| `00_download_platforms.py` | Fetch GEO platform annotation files (GPL96, GPL15048) |
| `01_download_matrix.py` | Resumable chunked download of GSE68465 / GSE72094 series matrices |
| `02_reproduce.py` | Probe-to-gene mapping, signature scoring, univariate/multivariable/combined Cox, STK11 MWU comparison |
| `03_summary.py` | Direction-consistency summary against the TCGA Cox baseline |

## 2. Minimal dataset — commit (small tables only)

### `data/`
- `metadata.csv` — 501 samples × covariates, mutation group and `maf_covered` flag.
- `disease_targets.csv` — 45 prior anchor genes with DE-derived evidence scores.
- `drug_targets.csv` — 12 drug–target records; ChEMBL/DrugBank IDs and indication grade.
- `data/raw/mutation_rows.csv` — parsed per-gene mutation calls.
- `data/raw/mutation_status_by_patient.csv` — patient-level mutation status.
- `data/raw/gdc_luad_maf_filelist.csv` — GDC MAF file manifest.
- `data/raw/mutation_failed.csv` — failed MAF list (header only after backfill).

### `results/` — key reproducible outputs
- Differential expression / enrichment / survival:
  `de_mut_vs_wt.csv`, `gsea_results.csv`, `ora_results.csv`, `signature_scores.csv`,
  `cox_scores.csv`, `cox_vif.csv`, `de_design_qc.csv`, `signature_gene_coverage.csv`, `s2_qc.csv`.
- Network and ranking:
  `intersection_targets.csv`, `intersection_prior_nonsig.csv`, `ppi_nodes.csv`,
  `ppi_edges.csv`, `network_topology.csv`, `drug_priority.csv`.
- Docking: `docking_summary.csv`, `receptor_candidates.csv`, `docking_provenance.md`.
- Safety / ADMET: `admetai_predictions.csv`, `admet_safety_summary.csv`, `admet_priority.csv`,
  `faers_event_safety.csv`, `fda_label_safety.csv`, `clinical_trials_evidence.csv`.
- Identifier curation: `chembl_targets_check.csv`, `chembl_target_mechanism.csv`.
- Provenance / audit trail: `cohort_provenance.csv`, `smiles_provenance.csv`,
  `network_provenance.csv`, `s3_provenance.csv`, `source_reachability.md`.
- Run logs: `results/s1_build.log`, `results/s2_run.log`, `results/s2_rerun.log`.

### `external_validation/results/` — external cohort reproduction outputs
- Per-cohort Cox models: `GSE68465_cox_univariate.csv`, `GSE68465_cox_multivariable.csv`,
  `GSE68465_cox_combined.csv`, `GSE72094_cox_univariate.csv`, `GSE72094_cox_multivariable.csv`,
  `GSE72094_cox_combined.csv`.
- Coverage and clinical parse: `GSE68465_gene_coverage.csv`, `GSE72094_gene_coverage.csv`,
  `GSE68465_metadata_parsed.csv`, `GSE72094_metadata_parsed.csv`.
- Derived scores and STK11 comparison: `GSE68465_signature_scores.csv`,
  `GSE72094_signature_scores.csv`, `GSE72094_stk11_compare.csv`.
- Direction-consistency summary: `External_Validation_Summary.md`.

## 3. Excluded from the repository (see `.gitignore`)

- **Expression matrices** `data/counts.csv`, `data/counts_symbol.csv`,
  `data/expression_symbol.csv` (~80 MB each): regenerable from TCGA-LUAD STAR-Counts
  downloaded from the GDC; scripts 00a/00b rebuild the aligned matrix and metadata.
- **Backup files** (`*.bak*`, `bak_pre_refill/`, `bak_pre_refill_s2/`): local curation snapshots.
- **Receptor PDBs** `data/structures/*.pdb`: re-fetchable from RCSB PDB by accession via
  `06_fetch_receptor_structures.py`.
- **Docking poses** (`results/docking/poses/`, exported `*.pdbqt`): regenerable from `03a`.
- **External GEO raw arrays** (`external_validation/data/`): GSE68465/GSE72094 series matrices,
  platform soft/annot files and probe maps; regenerable from GEO via the
  `external_validation/scripts/` download scripts.

## 4. External source attribution

- TCGA-LUAD STAR-Counts and open MAF files: NCI Genomic Data Commons, https://portal.gdc.cancer.gov (retrieved 2026-12-06).
- External validation cohorts: NCBI Gene Expression Omnibus, GSE68465 (GPL96) and GSE72094 (GPL15048), https://www.ncbi.nlm.nih.gov/geo.
- STRING, ChEMBL, PubChem, MSigDB, openFDA FAERS, ClinicalTrials.gov, ADMET-AI service: see `07_References.md` and per-file provenance CSVs.
- Receptor structures: RCSB Protein Data Bank, https://www.rcsb.org.
