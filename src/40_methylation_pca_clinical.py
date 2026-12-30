
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from scipy.stats import kruskal, spearmanr, mannwhitneyu
from statsmodels.stats.multitest import multipletests


ROOT = Path(__file__).resolve().parents[1]

PCA_FILE = ROOT / "results" / "tables" / "methylation_pca_scores.csv"
RISK_FILE = ROOT / "results" / "tables" / "cytogenetic_risk_patient_data.csv"
SURVIVAL_FILE = ROOT / "results" / "tables" / "survival_endpoint_final.csv"

TABLE_DIR = ROOT / "results" / "tables"
FIGURE_DIR = ROOT / "results" / "figures"
REPORT_DIR = ROOT / "reports"

for folder in [TABLE_DIR, FIGURE_DIR, REPORT_DIR]:
    folder.mkdir(parents=True, exist_ok=True)


RISK_COLUMN = "acute_myeloid_leukemia_calgb_cytogenetics_risk_category"

RISK_ORDER = [
    "Favorable",
    "Intermediate/Normal",
    "Poor"
]

RISK_COLORS = {
    "Favorable": "#2E8B57",
    "Intermediate/Normal": "#4169E1",
    "Poor": "#DC143C"
}


def bh_adjust(results):

    if len(results) == 0:
        return results

    results = results.copy()

    valid = results["p_value"].notna()

    results["FDR_BH"] = np.nan

    if valid.sum() > 0:
        results.loc[valid, "FDR_BH"] = multipletests(
            results.loc[valid, "p_value"].values,
            method="fdr_bh"
        )[1]

    return results


def main():

    print("Loading PCA and clinical data...")

    pca = pd.read_csv(PCA_FILE)
    risk = pd.read_csv(RISK_FILE)
    survival = pd.read_csv(SURVIVAL_FILE)

    # --------------------------------------------------
    # 1. Validate identifiers
    # --------------------------------------------------

    for df, name in [
        (pca, "PCA"),
        (risk, "Risk"),
        (survival, "Survival")
    ]:
        if "patient_id" in df.columns:
            id_col = "patient_id"
        elif "bcr_patient_barcode" in df.columns:
            id_col = "bcr_patient_barcode"
        else:
            raise ValueError(f"No patient identifier in {name}.")

        if df[id_col].duplicated().any():
            raise ValueError(f"Duplicate patient IDs in {name}.")

    pca = pca.rename(columns={"patient_id": "bcr_patient_barcode"})

    # --------------------------------------------------
    # 2. Merge clinical information
    # --------------------------------------------------

    clinical = risk[
        ["bcr_patient_barcode", RISK_COLUMN]
    ].merge(
        survival[
            [
                "bcr_patient_barcode",
                "age_at_initial_pathologic_diagnosis",
                "OS_time_days",
                "OS_event"
            ]
        ],
        on="bcr_patient_barcode",
        how="outer",
        validate="one_to_one"
    )

    merged = pca.merge(
        clinical,
        on="bcr_patient_barcode",
        how="left",
        validate="one_to_one",
        indicator=True
    )

    matched_count = int((merged["_merge"] == "both").sum())

    if matched_count != len(pca):
        raise ValueError(
            "Some PCA patients could not be matched to clinical records."
        )

    merged = merged.drop(columns="_merge")

    pc_columns = [
        f"PC{i}" for i in range(1, 11)
    ]

    for col in pc_columns:
        if col not in merged.columns:
            raise ValueError(f"Missing PCA column: {col}")

    merged[RISK_COLUMN] = (
        merged[RISK_COLUMN].astype("string").str.strip()
    )

    merged["age_at_initial_pathologic_diagnosis"] = pd.to_numeric(
        merged["age_at_initial_pathologic_diagnosis"],
        errors="coerce"
    )

    merged["OS_time_days"] = pd.to_numeric(
        merged["OS_time_days"],
        errors="coerce"
    )

    merged["OS_event"] = pd.to_numeric(
        merged["OS_event"],
        errors="coerce"
    )

    merged_path = TABLE_DIR / "methylation_pca_clinical_matched.csv"

    merged.to_csv(merged_path, index=False)

    print(f"PCA samples: {len(pca)}")
    print(f"Matched clinical records: {matched_count}")

    # --------------------------------------------------
    # 3. Risk group counts
    # --------------------------------------------------

    risk_data = merged[
        merged[RISK_COLUMN].isin(RISK_ORDER)
    ].copy()

    risk_summary = (
        risk_data.groupby(RISK_COLUMN, observed=False)
        .agg(
            n_patients=("bcr_patient_barcode", "count"),
            mean_PC1=("PC1", "mean"),
            sd_PC1=("PC1", "std"),
            mean_PC2=("PC2", "mean"),
            sd_PC2=("PC2", "std")
        )
        .reindex(RISK_ORDER)
        .reset_index()
    )

    risk_summary_path = (
        REPORT_DIR / "methylation_pca_risk_group_summary.csv"
    )

    risk_summary.to_csv(risk_summary_path, index=False)

    print("\nRisk group counts:")
    print(
        risk_data[RISK_COLUMN]
        .value_counts()
        .reindex(RISK_ORDER)
        .to_string()
    )

    # --------------------------------------------------
    # 4. PCA scatter plot colored by cytogenetic risk
    # --------------------------------------------------

    plt.figure(figsize=(10, 8))

    for group in RISK_ORDER:

        subset = risk_data[
            risk_data[RISK_COLUMN] == group
        ]

        if len(subset) == 0:
            continue

        plt.scatter(
            subset["PC1"],
            subset["PC2"],
            label=f"{group} (n={len(subset)})",
            color=RISK_COLORS[group],
            alpha=0.8,
            edgecolors="white",
            linewidths=0.4,
            s=55
        )

    plt.xlabel("PC1 (16.39% variance)")
    plt.ylabel("PC2 (9.15% variance)")
    plt.title("Methylation PCA by Cytogenetic Risk")
    plt.legend(title="Cytogenetic risk")
    plt.grid(alpha=0.2)
    plt.tight_layout()

    risk_plot = FIGURE_DIR / "methylation_pca_by_risk.png"

    plt.savefig(risk_plot, dpi=300)
    plt.close()

    # --------------------------------------------------
    # 5. Kruskal-Wallis tests across risk groups
    # --------------------------------------------------

    risk_test_rows = []

    for pc in ["PC1", "PC2"]:

        groups = []

        for group in RISK_ORDER:

            values = risk_data.loc[
                risk_data[RISK_COLUMN] == group,
                pc
            ].dropna().values

            if len(values) > 0:
                groups.append(values)

        if len(groups) < 2:
            continue

        statistic, p_value = kruskal(*groups)

        risk_test_rows.append({
            "PC": pc,
            "test": "Kruskal-Wallis",
            "n_patients": len(risk_data),
            "n_groups": len(groups),
            "statistic": statistic,
            "p_value": p_value
        })

    risk_tests = bh_adjust(pd.DataFrame(risk_test_rows))

    risk_test_path = (
        REPORT_DIR / "methylation_pca_risk_tests.csv"
    )

    risk_tests.to_csv(risk_test_path, index=False)

    # --------------------------------------------------
    # 6. Spearman correlations with age and OS time
    # --------------------------------------------------

    correlation_rows = []

    variables = {
        "age": "age_at_initial_pathologic_diagnosis",
        "OS_time_days": "OS_time_days"
    }

    for pc in ["PC1", "PC2"]:

        for label, column in variables.items():

            subset = merged[[pc, column]].dropna()

            if len(subset) < 5:
                continue

            rho, p_value = spearmanr(
                subset[pc],
                subset[column]
            )

            correlation_rows.append({
                "PC": pc,
                "variable": label,
                "n_patients": len(subset),
                "spearman_rho": rho,
                "p_value": p_value
            })

    correlation_results = bh_adjust(
        pd.DataFrame(correlation_rows)
    )

    correlation_path = (
        REPORT_DIR / "methylation_pca_clinical_correlations.csv"
    )

    correlation_results.to_csv(
        correlation_path,
        index=False
    )

    # --------------------------------------------------
    # 7. PC differences by survival event
    # --------------------------------------------------

    event_rows = []

    for pc in ["PC1", "PC2"]:

        subset = merged[
            merged["OS_event"].isin([0, 1])
        ][[pc, "OS_event"]].dropna()

        alive = subset.loc[
            subset["OS_event"] == 0, pc
        ].values

        dead = subset.loc[
            subset["OS_event"] == 1, pc
        ].values

        if len(alive) < 2 or len(dead) < 2:
            continue

        statistic, p_value = mannwhitneyu(
            alive,
            dead,
            alternative="two-sided"
        )

        event_rows.append({
            "PC": pc,
            "test": "Mann-Whitney U",
            "n_censored": len(alive),
            "n_deaths": len(dead),
            "median_censored": np.median(alive),
            "median_deaths": np.median(dead),
            "statistic": statistic,
            "p_value": p_value
        })

    event_results = bh_adjust(
        pd.DataFrame(event_rows)
    )

    event_path = (
        REPORT_DIR / "methylation_pca_survival_event_tests.csv"
    )

    event_results.to_csv(event_path, index=False)

    # --------------------------------------------------
    # 8. PC1 vs age plot
    # --------------------------------------------------

    age_data = merged.dropna(
        subset=["PC1", "age_at_initial_pathologic_diagnosis"]
    )

    plt.figure(figsize=(9, 7))

    plt.scatter(
        age_data["age_at_initial_pathologic_diagnosis"],
        age_data["PC1"],
        alpha=0.75
    )

    plt.xlabel("Age at Initial Pathologic Diagnosis (years)")
    plt.ylabel("PC1")
    plt.title("Methylation PC1 vs Age")
    plt.grid(alpha=0.2)
    plt.tight_layout()

    age_plot = FIGURE_DIR / "methylation_pc1_vs_age.png"

    plt.savefig(age_plot, dpi=300)
    plt.close()

    # --------------------------------------------------
    # 9. Save cohort summary
    # --------------------------------------------------

    summary = pd.DataFrame([{
        "n_pca_samples": len(pca),
        "n_clinically_matched": matched_count,
        "n_with_known_risk": len(risk_data),
        "n_with_age": int(merged["age_at_initial_pathologic_diagnosis"].notna().sum()),
        "n_with_OS_time": int(merged["OS_time_days"].notna().sum()),
        "n_with_OS_event": int(merged["OS_event"].notna().sum()),
        "n_favorable": int((risk_data[RISK_COLUMN] == "Favorable").sum()),
        "n_intermediate": int((risk_data[RISK_COLUMN] == "Intermediate/Normal").sum()),
        "n_poor": int((risk_data[RISK_COLUMN] == "Poor").sum())
    }])

    summary_path = REPORT_DIR / "methylation_pca_clinical_summary.csv"

    summary.to_csv(summary_path, index=False)

    # --------------------------------------------------
    # 10. Console summary
    # --------------------------------------------------

    print("\n========== PCA CLINICAL ANALYSIS ==========")

    print(summary.to_string(index=False))

    print("\nRisk group tests:")
    print(risk_tests.to_string(index=False))

    print("\nClinical correlations:")
    print(correlation_results.to_string(index=False))

    print("\nSurvival event comparisons:")
    print(event_results.to_string(index=False))

    print("\nSaved outputs:")
    for path in [
        merged_path,
        risk_summary_path,
        risk_test_path,
        correlation_path,
        event_path,
        summary_path,
        risk_plot,
        age_plot
    ]:
        print(path)


if __name__ == "__main__":
    main()
