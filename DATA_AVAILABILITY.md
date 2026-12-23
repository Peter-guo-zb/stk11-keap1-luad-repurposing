# Data Availability Statement — Draft for Frontiers Submission

> Repository pushed to GitHub and archived on Zenodo; the permanent DOI is 10.5281/zenodo.25562453 (record v1.1.0).

## Public datasets

Publicly available datasets analyzed in this study were obtained from the NCI Genomic Data
Commons (GDC; https://portal.gdc.cancer.gov), specifically the TCGA-LUAD STAR-Counts gene-level
raw counts and open Masked Somatic Mutation (MAF) files. The two external validation cohorts
were obtained from the NCBI Gene Expression Omnibus (GEO; https://www.ncbi.nlm.nih.gov/geo)
under accessions GSE68465 (GPL96) and GSE72094 (GPL15048). Clinical and survival variables were
derived from the curated TCGA-LUAD clinical table and the GEO sample annotations. No protected
or identifiable individual data are redistributed in the accompanying repository.

## Code and minimal derived dataset

All analysis scripts, curated drug–target and disease–gene tables, and the summary result tables
underlying the reported figures and statistics are deposited in a public repository:

- GitHub repository: https://github.com/Peter-guo-zb/stk11-keap1-luad-repurposing
- Zenodo archive (permanent DOI): `10.5281/zenodo.25562453`
- Repository contents and committed/excluded file list: see `MANIFEST.md`.
- The large expression count matrix is not redistributed; it is regenerable from the GDC raw
  counts using scripts `00_build_cohort.py`, `00a_extract_mutations.py` and
  `00b_build_matrix_metadata.py`.
- External cohort reproduction scripts and derived Cox/coverage/STK11-comparison tables are
  committed under `external_validation/`; the GEO series matrices, platform annotation files and
  probe maps under `external_validation/data/` are regenerable from GEO via the download scripts.

## Third-party databases and services

Target and compound identifiers were obtained from STRING, ChEMBL, PubChem, MSigDB, openFDA
FAERS, ClinicalTrials.gov and the ADMET-AI public service; receptor structures were retrieved
from the RCSB PDB. Database versions and retrieval dates are recorded in the per-file provenance
CSVs under `results/` and in `07_References.md`.

---

### Short version for the submission system (if a single text box is required)

> The TCGA-LUAD raw counts and MAF files are available from the NCI Genomic Data Commons
> (https://portal.gdc.cancer.gov). The analysis code and minimal derived dataset are available at
> https://github.com/Peter-guo-zb/stk11-keap1-luad-repurposing, archived at Zenodo under DOI 10.5281/zenodo.25562453.
