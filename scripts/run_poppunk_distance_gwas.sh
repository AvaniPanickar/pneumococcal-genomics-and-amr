#!/usr/bin/env bash
# Run PySEER gene-based GWAS using a Mash distance matrix.
# Required inputs can be supplied through environment variables or edited below.

set -euo pipefail

PROJECT_DIR="${PROJECT_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}"
GENE_RTAB="${GENE_RTAB:-${PROJECT_DIR}/01_panaroo/gene_presence_absence.Rtab}"
METADATA="${METADATA:-${PROJECT_DIR}/00_metadata/metadata_poppunk.csv}"
MASH_DISTANCES="${MASH_DISTANCES:-${PROJECT_DIR}/Popunk_1/input/mash.tsv}"
OUTPUT_DIR="${OUTPUT_DIR:-${PROJECT_DIR}/02_population_genomics/FINAL_GWAS_POPPUNK_DISTANCE}"
PYTHON="${PYTHON:-python3}"
PYSEER="${PYSEER:-pyseer}"
CPUS="${CPUS:-4}"

for input_file in "$GENE_RTAB" "$METADATA" "$MASH_DISTANCES"; do
    if [[ ! -f "$input_file" ]]; then
        echo "ERROR: Required input file not found: $input_file" >&2
        echo "Set GENE_RTAB, METADATA and MASH_DISTANCES to the correct paths." >&2
        exit 1
    fi
done

if ! command -v "$PYTHON" >/dev/null 2>&1; then
    echo "ERROR: Python executable not found: $PYTHON" >&2
    exit 1
fi
if ! command -v "$PYSEER" >/dev/null 2>&1; then
    echo "ERROR: PySEER executable not found: $PYSEER" >&2
    exit 1
fi

mkdir -p "$OUTPUT_DIR"

run_drug() {
    local drug="$1"
    local pheno_col="$2"
    local drug_lower="${drug,,}"
    local out="${OUTPUT_DIR}/${drug}_GWAS"

    mkdir -p "$out"
    echo "===================================================="
    echo "Running ${drug} gene-based PySEER GWAS"
    echo "===================================================="

    "$PYTHON" - "$METADATA" "$GENE_RTAB" "$drug" "$pheno_col" "$out" <<'PY'
import sys
import pandas as pd

metadata_path, rtab_path, drug, phenotype_col, output_dir = sys.argv[1:]

meta = pd.read_csv(metadata_path, low_memory=False)
rtab_header = pd.read_csv(rtab_path, sep="\t", nrows=0)

required = ["isolate_id", phenotype_col, "lineage"]
missing = [column for column in required if column not in meta.columns]
if missing:
    raise ValueError(f"Missing required metadata columns: {missing}")

rtab_samples = set(rtab_header.columns[1:])
df = meta[["isolate_id", phenotype_col, "lineage"]].copy()
df.columns = ["sample", "phenotype", "lineage"]

df["sample"] = df["sample"].astype(str)
df["lineage"] = df["lineage"].astype(str)
df["phenotype"] = pd.to_numeric(df["phenotype"], errors="coerce")
df = df.dropna(subset=["sample", "phenotype", "lineage"])
df["phenotype"] = df["phenotype"].astype(int)

unexpected = sorted(set(df["phenotype"].unique()) - {0, 1})
if unexpected:
    raise ValueError(
        f"{drug}: {phenotype_col} must be binary (0/1); "
        f"unexpected values: {unexpected}"
    )

df = df[df["sample"].isin(rtab_samples)].drop_duplicates("sample")
df = df.sort_values("sample")

phenotypes = df[["sample", "phenotype"]]
lineages = df[["sample", "lineage"]]

phenotype_file = f"{output_dir}/{drug.lower()}_pheno.tsv"
lineage_file = f"{output_dir}/{drug.lower()}_lineage_metadata.tsv"

phenotypes.to_csv(phenotype_file, sep="\t", index=False)
lineages.to_csv(lineage_file, sep="\t", index=False)

print("Phenotype counts:")
print(phenotypes["phenotype"].value_counts().sort_index())
print("Samples:", phenotypes.shape[0])
print("Lineages represented in metadata:", lineages["lineage"].nunique())
print("Top lineages:")
print(lineages["lineage"].value_counts().head(10))
print("Note: the lineage table is exported as metadata; the PySEER command below uses --distances.")
PY

    echo "Running PySEER for ${drug}..."
    "$PYSEER" \
        --phenotypes "${out}/${drug_lower}_pheno.tsv" \
        --pres "$GENE_RTAB" \
        --distances "$MASH_DISTANCES" \
        --cpu "$CPUS" \
        > "${out}/${drug_lower}_gene_poppunk_results.tsv"

    local result_file="${out}/${drug_lower}_gene_poppunk_results.tsv"
    if [[ ! -s "$result_file" ]]; then
        echo "ERROR: PySEER output is empty for ${drug}" >&2
        exit 1
    fi

    echo "Adding Benjamini-Hochberg FDR q-values for ${drug}..."
    "$PYTHON" - "$result_file" "$out" "$drug_lower" <<'PY'
import sys
import pandas as pd
from statsmodels.stats.multitest import multipletests

result_file, output_dir, drug_lower = sys.argv[1:]
df = pd.read_csv(result_file, sep="\t")

preferred = ["lrt-pvalue", "pvalue", "filter-pvalue"]
pvalue_column = next((c for c in preferred if c in df.columns), None)
if pvalue_column is None:
    possible = [
        c for c in df.columns
        if "pvalue" in c.lower() or "p-value" in c.lower()
    ]
    if not possible:
        raise ValueError(
            "No p-value column found in PySEER output. "
            f"Available columns: {df.columns.tolist()}"
        )
    pvalue_column = possible[0]

df[pvalue_column] = pd.to_numeric(df[pvalue_column], errors="coerce")
df = df[df[pvalue_column].notna()].copy()
df["qvalue"] = multipletests(df[pvalue_column], method="fdr_bh")[1]

qvalue_file = f"{output_dir}/{drug_lower}_gene_poppunk.with_qvals.tsv"
significant_file = f"{output_dir}/{drug_lower}_significant_genes.tsv"

df.to_csv(qvalue_file, sep="\t", index=False)
significant = df[df["qvalue"] < 0.05].copy()
significant.to_csv(significant_file, sep="\t", index=False)

print("Saved:", qvalue_file)
print("Total tested:", df.shape[0])
print("Significant genes (FDR q < 0.05):", significant.shape[0])
PY

    echo "${drug} complete."
}

run_drug PEN PEN_binary
run_drug ERY ERY_binary
run_drug CHL CHL_binary
run_drug COT COT_binary

echo "All four PySEER GWAS analyses completed."
echo "Results saved under: ${OUTPUT_DIR}"
