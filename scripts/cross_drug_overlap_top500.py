#!/usr/bin/env python3
"""Summarise shared and drug-specific genes across per-drug ML-GWAS overlaps."""

import argparse
from pathlib import Path

import pandas as pd


DRUGS = ["PEN", "ERY", "CHL", "COT"]


def parse_args():
    parser = argparse.ArgumentParser(
        description="Compare ML-GWAS overlap genes across four antimicrobial classes."
    )
    parser.add_argument(
        "--input-dir", type=Path, required=True,
        help="Output directory produced by overlap_ml_gwas_top500.py"
    )
    parser.add_argument(
        "--output-dir", type=Path, required=True,
        help="Directory for cross-drug overlap tables"
    )
    return parser.parse_args()


def main():
    args = parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    gene_sets = {}

    for drug in DRUGS:
        input_file = (
            args.input_dir / drug / f"{drug}_ML_GWAS_overlap_top500.csv"
        )
        if not input_file.is_file():
            raise FileNotFoundError(f"Required overlap file not found: {input_file}")

        df = pd.read_csv(input_file)
        gene_col = "variant" if "variant" in df.columns else (
            "gene" if "gene" in df.columns else None
        )
        if gene_col is None:
            raise ValueError(
                f"No 'variant' or 'gene' column found in {input_file}"
            )

        genes = set(df[gene_col].dropna().astype(str))
        # Exclude Panaroo group labels, as in the original script.
        genes = {gene for gene in genes if not gene.startswith("group_")}
        gene_sets[drug] = genes
        print(f"{drug}: {len(genes)} overlap genes")

    all_genes = sorted(set().union(*gene_sets.values()))
    rows = []

    for gene in all_genes:
        row = {"gene": gene}
        for drug in DRUGS:
            row[drug] = int(gene in gene_sets[drug])
        row["shared_count"] = sum(row[drug] for drug in DRUGS)

        if row["shared_count"] == 4:
            row["category"] = "shared_all_four"
        elif row["shared_count"] >= 2:
            row["category"] = "shared_two_or_three"
        else:
            row["category"] = "drug_specific"
        rows.append(row)

    columns = ["gene", *DRUGS, "shared_count", "category"]
    presence = pd.DataFrame(rows, columns=columns)
    if not presence.empty:
        presence = presence.sort_values(
            ["shared_count", "gene"], ascending=[False, True]
        )

    presence.to_csv(
        args.output_dir / "cross_drug_gene_presence_top500.csv", index=False
    )
    presence[presence["shared_count"] == 4].to_csv(
        args.output_dir / "genes_shared_all_four_top500.csv", index=False
    )
    presence[presence["shared_count"] >= 2].to_csv(
        args.output_dir / "final_core_genes_shared_ge2_top500.csv", index=False
    )
    presence[presence["shared_count"] == 1].to_csv(
        args.output_dir / "drug_specific_genes_top500.csv", index=False
    )

    summary = pd.DataFrame(
        [
            {
                "category": "shared_all_four",
                "count": int((presence["shared_count"] == 4).sum()),
            },
            {
                "category": "shared_two_or_three",
                "count": int(
                    (
                        (presence["shared_count"] >= 2)
                        & (presence["shared_count"] < 4)
                    ).sum()
                ),
            },
            *[
                {
                    "category": f"{drug}_specific",
                    "count": int(
                        (
                            (presence[drug] == 1)
                            & (presence["shared_count"] == 1)
                        ).sum()
                    ),
                }
                for drug in DRUGS
            ],
        ]
    )
    summary.to_csv(
        args.output_dir / "cross_drug_overlap_summary_top500.csv", index=False
    )

    print("\nSummary:")
    print(summary)
    print("\nGenes shared in all four:")
    print(presence.loc[presence["shared_count"] == 4, "gene"].to_list())
    print(
        "\nGenes shared in at least two drugs:",
        int((presence["shared_count"] >= 2).sum()),
    )
    print("\nSaved to:", args.output_dir)


if __name__ == "__main__":
    main()
