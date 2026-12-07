#!/usr/bin/env python3
"""Intersect per-drug top-500 ML features with significant PySEER GWAS features."""

import argparse
from pathlib import Path

import pandas as pd


DRUGS = ["PEN", "ERY", "CHL", "COT"]


def parse_args():
    parser = argparse.ArgumentParser(
        description="Compare top-500 ML features with significant GWAS features."
    )
    parser.add_argument(
        "--ml-dir", type=Path, required=True,
        help="ML output directory containing PEN/, ERY/, CHL/ and COT/ folders"
    )
    parser.add_argument(
        "--gwas-dir", type=Path, required=True,
        help="GWAS output directory containing PEN_GWAS/, ERY_GWAS/, etc."
    )
    parser.add_argument(
        "--output-dir", type=Path, required=True,
        help="Directory for overlap results"
    )
    return parser.parse_args()


def find_gene_column(frame, preferred):
    if preferred in frame.columns:
        return preferred
    if len(frame.columns):
        return frame.columns[0]
    raise ValueError("Input table has no columns.")


def main():
    args = parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    summary = []

    for drug in DRUGS:
        print(f"\nProcessing {drug}...")

        ml_file = args.ml_dir / drug / f"{drug}_ML_top500_features.csv"
        # This path matches the output naming of run_poppunk_distance_gwas.sh.
        gwas_file = (
            args.gwas_dir / f"{drug}_GWAS" /
            f"{drug.lower()}_significant_genes.tsv"
        )

        for path in [ml_file, gwas_file]:
            if not path.is_file():
                raise FileNotFoundError(
                    f"Required input for {drug} not found: {path}"
                )

        ml = pd.read_csv(ml_file)
        gwas = pd.read_csv(gwas_file, sep="\t")

        ml_gene_col = find_gene_column(ml, "feature")
        gwas_gene_col = find_gene_column(gwas, "variant")

        if "mean_importance" not in ml.columns:
            raise ValueError(
                f"'mean_importance' column is missing from {ml_file}"
            )

        ml_gene_values = ml[ml_gene_col].dropna().astype(str)
        gwas_gene_values = gwas[gwas_gene_col].dropna().astype(str)

        ml_set = set(ml_gene_values)
        # Preserve the original strict no-group filtering intent.
        gwas_set = {
            gene for gene in gwas_gene_values
            if not gene.startswith("group_")
        }

        overlap = sorted(ml_set & gwas_set)
        ml_only = sorted(ml_set - gwas_set)
        gwas_only = sorted(gwas_set - ml_set)

        drug_out = args.output_dir / drug
        drug_out.mkdir(parents=True, exist_ok=True)

        overlap_df = gwas[
            gwas[gwas_gene_col].astype(str).isin(overlap)
        ].copy()
        importance = ml[[ml_gene_col, "mean_importance"]].drop_duplicates(
            subset=[ml_gene_col]
        )
        overlap_df = overlap_df.merge(
            importance,
            left_on=gwas_gene_col,
            right_on=ml_gene_col,
            how="left",
        )

        overlap_df.to_csv(
            drug_out / f"{drug}_ML_GWAS_overlap_top500.csv", index=False
        )
        pd.DataFrame({"gene": ml_only}).to_csv(
            drug_out / f"{drug}_ML_only_top500.csv", index=False
        )
        pd.DataFrame({"gene": gwas_only}).to_csv(
            drug_out / f"{drug}_GWAS_only_strict.csv", index=False
        )

        summary.append(
            {
                "drug": drug,
                "ML_top500": len(ml_set),
                "GWAS_strict_no_groups": len(gwas_set),
                "overlap": len(overlap),
                "overlap_fraction_ML": (
                    round(len(overlap) / len(ml_set), 4) if ml_set else 0
                ),
                "overlap_fraction_GWAS": (
                    round(len(overlap) / len(gwas_set), 4) if gwas_set else 0
                ),
            }
        )

        print("ML top500:", len(ml_set))
        print("GWAS strict no-group:", len(gwas_set))
        print("Overlap:", len(overlap))

    summary_df = pd.DataFrame(summary)
    summary_df.to_csv(
        args.output_dir / "ML_GWAS_overlap_top500_summary.csv", index=False
    )
    print("\nSummary:")
    print(summary_df)
    print("\nSaved to:", args.output_dir)


if __name__ == "__main__":
    main()
