# Network Pharmacology and Computational Repurposing Identify Metabolic and Redox Targets for Immunosensitization of STK11/KEAP1 Co-mutant Non-small Cell Lung Cancer

Reproducible code and minimal dataset for the in silico network-pharmacology / drug-repurposing
analysis reported in the accompanying Frontiers in Oncology manuscript. This repository contains
analysis scripts, curated target tables, and summary result tables. The large expression count
matrix is not committed; it is regenerated from public TCGA-LUAD data as described below.

> **Scope.** All results are computational hypotheses generated from public, de-identified TCGA
> data. No in vitro or in vivo experiments were performed; target engagement, drug sensitivity
> and ICI sensitization require biomarker-stratified preclinical validation before clinical
> translation.

## Cohort and analysis at a glance

- Cohort: 501 TCGA-LUAD samples with raw counts, clinical annotations and overall survival.
- Groups: functional-mutant (Mut, n=130; STK11/KEAP1/NFE2L2 alterations) vs wild-type (WT, n=371).
- Differential expression: PyDESeq2, Wald test, Benjamini–Hochberg FDR; threshold padj<0.05 and |log2FC|>1.
- Enrichment: GSEA prerank against MSigDB Hallmark; ORA against KEGG / GO BP.
- Network: STRING PPI (combined score ≥400), topology + DE + enrichment + signature correlation + safety weighted ranking.
- External reproduction: two independent GEO LUAD microarray cohorts (GSE68465, GSE72094) reproduce the signature–OS associations under the same scoring and Cox specifications.
- Validation: AutoDock Vina docking of leading pairs; 27 ADMET-AI endpoints plus openFDA FAERS counts.

## Repository layout

```
scripts/              # numbered analysis scripts (see MANIFEST.md for stage mapping)
data/                 # minimal curated tables; large matrices excluded (regenerable from GDC)
results/              # summary result tables, provenance CSVs and run logs
external_validation/  # independent GEO cohort reproduction: scripts and derived Cox tables
MANIFEST.md           # committed / excluded file list
requirements.txt      # pinned Python dependencies
.gitignore
CITATION.cff         # citation metadata read by Zenodo
LICENSE               # MIT license
DATA_AVAILABILITY.md  # draft data-availability statement for the manuscript
```

## Reproduction

1. Create an environment (Python 3.13.18) and install dependencies:
   ```bash
   pip install -r requirements.txt
   ```
   Install AutoDock Vina 1.2.7 separately. The docking scripts read the executable path from
   the `VINA_BIN` environment variable, or look up `vina` on the PATH.

   Before running the cohort build, point the script at your local TCGA downloads via
   environment variables (defaults live under `data/raw/`):
   - `TCGA_RAW_DIR` — directory of downloaded STAR-Counts `.tsv` files
   - `TCGA_FILE2PATIENT` — optional `file2patient.json` mapping
   - `TCGA_CLINICAL_CSV` — curated TCGA-LUAD clinical table

2. Download TCGA-LUAD STAR-Counts and open MAF files from the GDC
   (https://portal.gdc.cancer.gov), then rebuild the aligned count matrix and metadata:
   ```bash
   python scripts/00_build_cohort.py
   python scripts/00a_extract_mutations.py
   python scripts/00b_build_matrix_metadata.py
   ```

3. Differential expression, enrichment, signatures and survival:
   ```bash
   python scripts/01_de_enrichment_scores.py
   ```

4. Target tables, intersection and network ranking:
   ```bash
   python scripts/03_build_s3_target_tables.py
   python scripts/02_intersection_network_ranking.py
   python scripts/05_string_network_topology.py
   ```

5. Drug curation, ADMET and safety:
   ```bash
   python scripts/04a_fetch_drug_smiles.py
   python scripts/04b_admetai_predict.py
   python scripts/04c_faers_event.py
   python scripts/04d_molecule_chembl_id.py
   python scripts/04e_inchikey_chembl_match.py
   python scripts/06a_indication_evidence.py
   python scripts/06b_drugbank_id_backfill.py
   python scripts/06c_priority_admet_merge.py
   ```

6. Docking:
   ```bash
   python scripts/06_fetch_receptor_structures.py
   python scripts/03a_docking_vina.py
   ```

7. External GEO cohort reproduction (GSE68465, GSE72094):
   ```bash
   python external_validation/scripts/00_download_platforms.py
   python external_validation/scripts/01_download_matrix.py
   python external_validation/scripts/02_reproduce.py
   python external_validation/scripts/03_summary.py
   ```
   The GEO series matrices and platform annotation files are downloaded under
   `external_validation/data/` and are not committed to the repository.

> Some scripts reference local paths (e.g., the Vina executable, cached downloads). Adjust these
> paths to your environment before running. External database versions and retrieval dates are
> recorded in the per-file provenance CSVs under `results/`.

## Data sources

- NCI Genomic Data Commons (GDC), TCGA-LUAD STAR-Counts and open MAF files: https://portal.gdc.cancer.gov
- NCBI Gene Expression Omnibus (GEO): GSE68465 (GPL96) and GSE72094 (GPL15048) external validation cohorts: https://www.ncbi.nlm.nih.gov/geo
- STRING: https://string-db.org · ChEMBL: https://www.ebi.ac.uk/chembl · PubChem: https://pubchem.ncbi.nlm.nih.gov
- MSigDB Hallmark: https://www.gsea-msigdb.org/gsea/msigdb · openFDA FAERS: https://open.fda.gov
- ClinicalTrials.gov: https://clinicaltrials.gov · RCSB PDB: https://www.rcsb.org
- ADMET-AI: https://admet-ai.serve.scilifelab.se

## License

Code: MIT License. Public datasets remain under their respective
original terms; this repository redistributes only derived summary tables, not raw protected data.

## Citation

- Repository: https://github.com/Peter-guo-zb/stk11-keap1-luad-repurposing
- Zenodo archive (v1.1.0, permanent DOI): 10.5281/zenodo.25562453 (https://doi.org/10.5281/zenodo.25562453)
- The accompanying Frontiers in Oncology manuscript citation will be added after acceptance.
