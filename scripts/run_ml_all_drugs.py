#!/usr/bin/env python3
"""Train ExtraTrees models for PEN, ERY, CHL and COT using Panaroo gene presence/absence."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.ensemble import ExtraTreesClassifier
from sklearn.metrics import (
    accuracy_score,
    average_precision_score,
    balanced_accuracy_score,
    f1_score,
    roc_auc_score,
)
from sklearn.model_selection import train_test_split
from sklearn.utils.class_weight import compute_sample_weight


DRUGS = {
    "PEN": "PEN_binary",
    "ERY": "ERY_binary",
    "CHL": "CHL_binary",
    "COT": "COT_binary",
}
SEEDS = [11, 22, 33, 44, 55]
TOP_N = [20, 50, 100, 200, 500]


def parse_args():
    parser = argparse.ArgumentParser(
        description="Train ExtraTrees models using Panaroo gene presence/absence data."
    )
    parser.add_argument("--rtab", type=Path, required=True,
                        help="Path to Panaroo gene_presence_absence.Rtab")
    parser.add_argument("--metadata", type=Path, required=True,
                        help="Metadata CSV containing isolate_id and binary phenotype columns")
    parser.add_argument("--output-dir", type=Path, required=True,
                        help="Directory in which model outputs will be written")
    return parser.parse_args()


def main():
    args = parse_args()
    for path, label in [(args.rtab, "Panaroo Rtab"), (args.metadata, "Metadata")]:
        if not path.is_file():
            raise FileNotFoundError(f"{label} file not found: {path}")

    args.output_dir.mkdir(parents=True, exist_ok=True)

    print("Loading metadata...")
    meta = pd.read_csv(args.metadata, low_memory=False)
    if "isolate_id" not in meta.columns:
        raise ValueError("Metadata must contain an 'isolate_id' column.")

    print("Loading gene presence/absence matrix...")
    rtab = pd.read_csv(args.rtab, sep="\t")
    if rtab.empty or len(rtab.columns) < 2:
        raise ValueError("The Panaroo Rtab appears to be empty or malformed.")

    gene_col = rtab.columns[0]
    rtab = rtab.set_index(gene_col)

    # Transpose: rows = isolates, columns = gene features.
    X_all = rtab.T
    X_all.index = X_all.index.astype(str)
    X_all = X_all.apply(pd.to_numeric, errors="coerce").fillna(0).astype(np.int8)

    print("Feature matrix:", X_all.shape)
    all_summary = []

    for drug, phenotype_col in DRUGS.items():
        print("\n" + "=" * 70)
        print(f"Running ML for {drug}")
        print("=" * 70)

        if phenotype_col not in meta.columns:
            print(f"Missing column: {phenotype_col}. Skipping {drug}.")
            continue

        pheno = meta[["isolate_id", phenotype_col]].copy()
        pheno["sample"] = pheno["isolate_id"].astype(str)
        pheno["phenotype"] = pd.to_numeric(pheno[phenotype_col], errors="coerce")
        pheno = pheno[["sample", "phenotype"]].dropna()
        pheno["phenotype"] = pheno["phenotype"].astype(int)

        unexpected = sorted(set(pheno["phenotype"].unique()) - {0, 1})
        if unexpected:
            raise ValueError(
                f"{drug}: {phenotype_col} must be binary (0/1); "
                f"unexpected values found: {unexpected}"
            )

        # Harmonise metadata isolate IDs with Panaroo Rtab sample columns.
        common = sorted(set(pheno["sample"]).intersection(X_all.index))
        pheno = pheno[pheno["sample"].isin(common)].drop_duplicates("sample")
        pheno = pheno.set_index("sample").loc[common]

        X = X_all.loc[common]
        y = pheno["phenotype"]

        print("Samples:", len(y))
        print("Class counts:")
        print(y.value_counts().sort_index())

        if y.nunique() < 2:
            print(f"Only one class for {drug}. Skipping.")
            continue

        # Remove invariant gene features.
        variable_cols = X.columns[X.nunique() > 1]
        X = X[variable_cols]
        print("Variable genes:", X.shape[1])

        if X.shape[1] == 0:
            print(f"No variable gene features for {drug}. Skipping.")
            continue

        drug_out = args.output_dir / drug
        drug_out.mkdir(parents=True, exist_ok=True)
        pheno.reset_index().to_csv(
            drug_out / f"{drug}_final_ML_pheno.tsv", sep="\t", index=False
        )

        seed_results = []
        feature_importance_all = []

        for seed in SEEDS:
            print(f"  Seed {seed}")
            X_train, X_test, y_train, y_test = train_test_split(
                X,
                y,
                test_size=0.2,
                random_state=seed,
                stratify=y,
            )

            sample_weight = compute_sample_weight(
                class_weight="balanced", y=y_train
            )

            model = ExtraTreesClassifier(
                n_estimators=500,
                random_state=seed,
                n_jobs=-1,
                class_weight="balanced",
                max_features="sqrt",
                min_samples_leaf=2,
            )
            model.fit(X_train, y_train, sample_weight=sample_weight)

            pred = model.predict(X_test)
            prob = model.predict_proba(X_test)[:, 1]

            metrics = {
                "drug": drug,
                "seed": seed,
                "n_samples": len(y),
                "n_features": X.shape[1],
                "non_susceptible_n": int((y == 1).sum()),
                "susceptible_n": int((y == 0).sum()),
                "auc": roc_auc_score(y_test, prob),
                "auprc": average_precision_score(y_test, prob),
                "accuracy": accuracy_score(y_test, pred),
                "balanced_accuracy": balanced_accuracy_score(y_test, pred),
                "f1": f1_score(y_test, pred),
            }
            seed_results.append(metrics)

            feature_importance_all.append(
                pd.DataFrame(
                    {
                        "feature": X.columns,
                        "importance": model.feature_importances_,
                        "seed": seed,
                        "drug": drug,
                    }
                )
            )

        metrics_df = pd.DataFrame(seed_results)
        metrics_df.to_csv(
            drug_out / f"{drug}_ML_metrics_by_seed.csv", index=False
        )

        imp_all = pd.concat(feature_importance_all, ignore_index=True)
        stability = (
            imp_all.groupby("feature")
            .agg(
                mean_importance=("importance", "mean"),
                sd_importance=("importance", "std"),
                max_importance=("importance", "max"),
                n_seeds=("seed", "nunique"),
            )
            .reset_index()
            .sort_values("mean_importance", ascending=False)
        )
        stability.to_csv(
            drug_out / f"{drug}_ML_feature_stability.csv", index=False
        )

        for n in TOP_N:
            stability.head(n).to_csv(
                drug_out / f"{drug}_ML_top{n}_features.csv", index=False
            )

        summary = metrics_df.drop(columns=["seed"]).mean(
            numeric_only=True
        ).to_dict()
        summary["drug"] = drug
        summary["auc_sd"] = metrics_df["auc"].std()
        summary["auprc_sd"] = metrics_df["auprc"].std()
        all_summary.append(summary)

        print(metrics_df[["seed", "auc", "auprc", "balanced_accuracy", "f1"]])
        print("\nTop 20 ML features:")
        print(
            stability.head(20)[["feature", "mean_importance"]]
            .to_string(index=False)
        )

    summary_df = pd.DataFrame(all_summary)
    summary_df.to_csv(
        args.output_dir / "FINAL_ML_all_drugs_summary.csv", index=False
    )
    print("\nDone.")
    print("Saved all ML outputs to:", args.output_dir)


if __name__ == "__main__":
    main()
