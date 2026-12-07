# Data Availability Statement — Draft for Frontiers Submission

> Fill the two bracketed placeholders after pushing the repository and archiving it on Zenodo.
> Do not invent a DOI before the Zenodo deposit is created.

## Public datasets

Publicly available datasets analyzed in this study were obtained from the NCI Genomic Data
Commons (GDC; https://portal.gdc.cancer.gov), specifically the TCGA-LUAD STAR-Counts gene-level
raw counts and open Masked Somatic Mutation (MAF) files. Clinical and survival variables were
derived from the curated TCGA-LUAD clinical table. No protected or identifiable individual data
are redistributed in the accompanying repository.

## Code and minimal derived dataset

All analysis scripts, curated drug–target and disease–gene tables, and the summary result tables
underlying the reported figures and statistics are deposited in a public repository:

- GitHub repository: https://github.com/Peter-guo-zb/stk11-keap1-luad-repurposing
- Zenodo archive (permanent DOI): `[INSERT Zenodo DOI, e.g. 10.5281/zenodo.XXXXXXX]`
- Repository contents and committed/excluded file list: see `MANIFEST.md`.
- The large expression count matrix is not redistributed; it is regenerable from the GDC raw
  counts using scripts `00_build_cohort.py`, `00a_extract_mutations.py` and
  `00b_build_matrix_metadata.py`.

## Third-party databases and services

Target and compound identifiers were obtained from STRING, ChEMBL, PubChem, MSigDB, openFDA
FAERS, ClinicalTrials.gov and the ADMET-AI public service; receptor structures were retrieved
from the RCSB PDB. Database versions and retrieval dates are recorded in the per-file provenance
CSVs under `results/` and in `07_References.md`.

---

### Short version for the submission system (if a single text box is required)

> The TCGA-LUAD raw counts and MAF files are available from the NCI Genomic Data Commons
> (https://portal.gdc.cancer.gov). The analysis code and minimal derived dataset are available at
> https://github.com/Peter-guo-zb/stk11-keap1-luad-repurposing, archived at Zenodo with DOI `[Zenodo DOI]`.
