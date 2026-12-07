# Pneumococcal Genomics and Antimicrobial Resistance

## Overview

This repository contains reproducible bioinformatics workflows for investigating antimicrobial non-susceptibility in *Streptococcus pneumoniae* using population genomics, genome-wide association studies (GWAS), machine learning, and integrative feature analysis.

The project aims to identify genomic features associated with antimicrobial non-susceptibility, evaluate their predictive importance, and investigate shared and antimicrobial-specific genomic associations.

Four antimicrobial classes are included:

- Penicillin (PEN)
- Erythromycin (ERY)
- Chloramphenicol (CHL)
- Cotrimoxazole (COT)

## Repository Structure

```text
pneumococcal-genomics-and-amr/
│
├── README.md
│
├── docs/
│   └── README.md
│
└── scripts/
    ├── README.md
    ├── run_poppunk_distance_gwas.sh
    ├── run_ml_all_drugs.py
    ├── overlap_ml_gwas_top500.py
    └── cross_drug_overlap_top500.py
```

## Analysis Workflows

### 1. Genome-wide Association Study

**Script:** `run_poppunk_distance_gwas.sh`

Gene-based GWAS is performed using PySEER with the Panaroo gene presence/absence matrix and a Mash distance matrix.

The workflow includes:

- Preparation of phenotype and lineage metadata.
- Matching isolate identifiers with the gene presence/absence matrix.
- PySEER association analysis for four antimicrobial classes.
- Multiple-testing correction using the Benjamini–Hochberg false discovery rate (FDR) procedure.
- Identification of significant associations using an FDR-adjusted q-value threshold of 0.05.

The script also exports lineage metadata for traceability. The PySEER command uses the Mash distance matrix through the `--distances` argument.

### 2. Machine Learning Analysis

**Script:** `run_ml_all_drugs.py`

Machine-learning models are developed using gene presence/absence features from Panaroo.

The workflow uses:

- ExtraTreesClassifier.
- 500 decision trees.
- Five random seeds: 11, 22, 33, 44 and 55.
- Stratified 80:20 training and testing split.
- Balanced class weighting and sample weighting.
- Removal of invariant gene features.

Model performance is evaluated using:

- Area under the ROC curve (AUROC).
- Area under the precision–recall curve (AUPRC).
- Accuracy.
- Balanced accuracy.
- F1-score.

Feature importance is assessed across the five random seeds. The resulting feature stability tables are used to identify the top 20, 50, 100, 200 and 500 features for each antimicrobial class.

### 3. ML–GWAS Feature Integration

**Script:** `overlap_ml_gwas_top500.py`

This workflow integrates machine-learning and GWAS results to identify genomic features supported by both analytical approaches.

For each antimicrobial class, the script:

- Retrieves the top 500 machine-learning features.
- Retrieves significant GWAS-associated features.
- Identifies overlapping genomic features.
- Retains machine-learning feature importance values.
- Generates overlapping, ML-specific and GWAS-specific feature tables.

### 4. Cross-Drug Feature Analysis

**Script:** `cross_drug_overlap_top500.py`

This analysis investigates the distribution of overlapping ML–GWAS features across the four antimicrobial classes.

Genomic features are categorised into:

- Shared across all four antimicrobial classes.
- Shared across two or three antimicrobial classes.
- Antimicrobial-specific features.

The workflow generates gene-presence matrices and summary tables describing shared and drug-specific associations.

## Input Data

The analysis scripts require the following input files:

| Input                                                | Description                                           |
| ---------------------------------------------------- | ----------------------------------------------------- |
| `gene_presence_absence.Rtab`                         | Panaroo gene presence/absence matrix                  |
| `master_metadata_for_epidemiology.csv`               | Isolate metadata and binary phenotype information     |
| `metadata_poppunk.csv`                               | Metadata containing phenotype and lineage information |
| `mash.tsv`                                           | Mash distance matrix used by PySEER                   |

The machine-learning script expects the phenotype columns:

`PEN_binary`, `ERY_binary`, `CHL_binary` and `COT_binary`.

These columns must contain binary values, with 0 representing susceptible and 1 representing non-susceptible isolates.

The scripts do not automatically convert raw S/I/R classifications into binary phenotypes.

## Software Requirements

The workflows use the following software and Python packages:

- Python 3
- pandas
- NumPy
- scikit-learn
- statsmodels
- PySEER
- Bash

Additional tools used to generate upstream inputs, including Panaroo and PopPUNK/Mash, should be installed separately.

## Running the Analysis

Run the scripts in the following order:

**Step 1: GWAS**

```bash
bash scripts/run_poppunk_distance_gwas.sh
```

Set the required input paths using the environment variables described in the script's execution instructions.

**Step 2: Machine Learning**

```bash
python scripts/run_ml_all_drugs.py \
  --rtab /path/to/gene_presence_absence.Rtab \
  --metadata /path/to/master_metadata_for_epidemiology.csv \
  --output-dir results/FINAL_ML_v3
```

**Step 3: ML–GWAS Integration**

```bash
python scripts/overlap_ml_gwas_top500.py \
  --ml-dir results/FINAL_ML_v3 \
  --gwas-dir results/FINAL_GWAS_POPPUNK_DISTANCE \
  --output-dir results/FINAL_STRICT_ML_GWAS_OVERLAP_TOP500
```

**Step 4: Cross-Drug Analysis**

```bash
python scripts/cross_drug_overlap_top500.py \
  --input-dir results/FINAL_STRICT_ML_GWAS_OVERLAP_TOP500 \
  --output-dir results/FINAL_STRICT_CROSS_DRUG_OVERLAP_TOP500
```

The input and output paths should be adjusted to match the local analysis directory.

## Reproducibility

The scripts are provided to support reproducibility of the GWAS, machine-learning, feature integration and cross-drug analyses.

Input genomic datasets are not included in this repository. Users should obtain the required data independently and configure the corresponding input paths before running the workflows.

## Data Availability

Genome data and associated metadata are derived from the Global Pneumococcal Sequencing (GPS) project.

The accession-level dataset and supplementary metadata should be referenced alongside the associated research publication.

## Citation

If you use these scripts or adapt the workflows in your research, please cite the associated publication once available.

## Authors and Contributions

**Avani Panickar (A.P.):** Literature search, Data curation, Writing – Original draft, Visualization.

**Sudha Ramaiah (S.R.):** Conceptualization, Funding acquisition, Supervision, Writing – Review & Editing.

**Anand Anbarasu (A.A.):** Conceptualization, Supervision, Writing – Review & Editing.

All authors read and approved the final manuscript.

## Corresponding Author

**Prof. (Dr) Sudha Ramaiah**

Bioinformatics | Genomics | Computational Biology | Antimicrobial Resistance Research

GitHub: [https://github.com/AvaniPanickar](https://github.com/AvaniPanickar)
