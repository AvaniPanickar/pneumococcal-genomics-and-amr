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
├── docs/
│   └── README.md
├── scripts/
│   ├── README.md
│   ├── run_poppunk_distance_gwas.sh
│   ├── run_ml_all_drugs.py
│   ├── overlap_ml_gwas_top500.py
│   └── cross_drug_overlap_top500.py
├── .gitignore
├── environment.yml
└── requirements.txt
```

The `scripts/` directory contains the analysis scripts for GWAS, machine learning, ML–GWAS feature overlap, and cross-antimicrobial comparison.

## Analysis Workflows

### 1. Genome-Wide Association Study (GWAS)

**Script:** `run_poppunk_distance_gwas.sh`

Gene-based GWAS analyses are performed using PySEER with the Panaroo gene presence/absence matrix and a Mash distance matrix.

The workflow includes:

- Preparation of binary antimicrobial phenotype files from the metadata.
- Matching isolate identifiers between the metadata and Panaroo gene presence/absence matrix.
- Export of lineage information for metadata documentation.
- Execution of PySEER using the Mash distance matrix.
- Multiple-testing correction using the Benjamini–Hochberg false discovery rate (FDR) procedure.
- Identification of statistically significant genes using an FDR-adjusted q-value threshold of 0.05.

The analysis is performed separately for four antimicrobial classes: penicillin (PEN), erythromycin (ERY), chloramphenicol (CHL), and co-trimoxazole (COT).

**Note:** The script exports lineage metadata separately. The PySEER command uses the Mash distance matrix through the `--distances` argument; lineage is not supplied as a separate covariate in this command.
### 2. Machine Learning Analysis

**Script:** `run_ml_all_drugs.py`

Extra Trees classification models are trained using the Panaroo gene presence/absence matrix to investigate the predictive importance of genomic features associated with antimicrobial non-susceptibility.

The workflow includes:

- Integration of the Panaroo gene presence/absence matrix with antimicrobial phenotype metadata.
- Separate model development for PEN, ERY, CHL, and COT.
- Binary phenotype encoding, with 0 representing susceptible and 1 representing non-susceptible.
- Removal of invariant gene features.
- Stratified 80:20 training and testing splits using five random seeds (11, 22, 33, 44, and 55).
- Training of Extra Trees classifiers with 500 estimators and balanced class weighting.
- Evaluation using ROC-AUC, area under the precision–recall curve (AUPRC), accuracy, balanced accuracy, and F1-score.
- Calculation of feature importance across the five random seeds.
- Generation of ranked feature lists containing the top 20, 50, 100, 200, and 500 features.

Feature importance stability is summarised using the mean, standard deviation, and maximum importance across the five model runs.

**Note:** The current implementation uses stratified random train/test splits. It does not implement phylogenetically grouped cross-validation or independent external validation. Therefore, predictive performance should be interpreted in the context of this validation strategy.

### 3. Integration of Machine Learning and GWAS Results

**Script:** `overlap_ml_gwas_top500.py`

This script identifies genomic features shared between the top 500 machine-learning features and genes identified as statistically significant in the corresponding GWAS analysis.

The workflow includes:

- Loading the top 500 ML features for each antimicrobial class.
- Loading the corresponding significant GWAS gene lists.
- Identifying shared genomic features.
- Separating ML-only, GWAS-only, and overlapping features.
- Calculating the overlap fraction relative to the ML and GWAS feature sets.
- Generating antimicrobial-specific overlap tables and a summary table.

This integration helps prioritise genomic features supported by both machine-learning feature importance and GWAS association results.

### 4. Cross-Antimicrobial Feature Comparison

**Script:** `cross_drug_overlap_top500.py`

This script compares the ML–GWAS overlapping genomic features across PEN, ERY, CHL, and COT.

The workflow includes:

- Loading the ML–GWAS overlap results for each antimicrobial class.
- Identifying features shared across all four antimicrobial classes.
- Identifying features shared between two or three antimicrobial classes.
- Identifying antimicrobial-specific features.
- Generating gene-presence tables and a cross-antimicrobial summary.

The resulting tables provide an overview of shared and antimicrobial-specific genomic features identified through the integrated analysis.

## Software Requirements

The Python scripts are intended for Python 3.12. The workflows also require external bioinformatics tools, which must be installed and configured separately.

### Python packages

- pandas
- NumPy
- scikit-learn
- statsmodels

### External bioinformatics tools

- PySEER
- PopPUNK
- Mash
- Panaroo

These tools should be installed and configured separately where required.

## Installation

Clone the repository:

```bash
git clone https://github.com/AvaniPanickar/pneumococcal-genomics-and-amr.git
cd pneumococcal-genomics-and-amr
```

Install the Python dependencies:

```bash
python3 -m pip install -r requirements.txt
```

Verify the Python version:

```bash
python3 --version
```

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

## Running the Analysis

The analysis scripts should be executed in the following order:

### Step 1. GWAS Analysis

Script: `scripts/run_poppunk_distance_gwas.sh`

```bash
bash scripts/run_poppunk_distance_gwas.sh
```

### Step 2. Machine Learning Analysis

Script: `scripts/run_ml_all_drugs.py`

```bash
python3 scripts/run_ml_all_drugs.py \
    --rtab /path/to/gene_presence_absence.Rtab \
    --metadata /path/to/metadata.csv \
    --output-dir /path/to/ML_results
```

### Step 3. ML–GWAS Feature Integration

Script: `scripts/overlap_ml_gwas_top500.py`

```bash
python3 scripts/overlap_ml_gwas_top500.py \
    --ml-dir /path/to/ML_results \
    --gwas-dir /path/to/FINAL_GWAS_POPPUNK_DISTANCE \
    --output-dir /path/to/ML_GWAS_overlap
```

### Step 4. Cross-Drug Feature Analysis

Script: `scripts/cross_drug_overlap_top500.py`

```bash
python3 scripts/cross_drug_overlap_top500.py \
    --input-dir /path/to/ML_GWAS_overlap \
    --output-dir /path/to/cross_drug_overlap
```

**Note:** Replace the example input and output paths with the actual locations of your files and directories. The required input files and directory structures must be available before running each script.

## Reproducibility and Scope

The repository provides the analysis scripts used for the GWAS, machine-learning, ML–GWAS integration, and cross-antimicrobial feature comparison workflows described above.

The scripts require the corresponding input datasets, including the Panaroo gene presence/absence matrix, isolate metadata, binary antimicrobial phenotype information, and Mash distance matrix.

The repository does not include the complete genomic dataset or all intermediate analysis outputs. Preprocessing, population-genomic analyses, network analysis, and other upstream or downstream procedures are not fully represented by the four scripts currently provided.

The computational environment is specified in `environment.yml` and `requirements.txt`. Users should verify software compatibility and input file formats in their execution environment before running the workflows.

## Data Availability

Genome data and associated metadata were obtained from the Global Pneumococcal Sequencing (GPS) project.

The genome accession numbers, antimicrobial phenotype information, and lineage metadata are provided in the supplementary data associated with the manuscript.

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
