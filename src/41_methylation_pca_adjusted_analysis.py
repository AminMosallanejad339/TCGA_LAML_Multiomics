
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import statsmodels.formula.api as smf
from statsmodels.stats.anova import anova_lm


ROOT = Path(__file__).resolve().parents[1]

INPUT_FILE = (
    ROOT / "results" / "tables" /
    "methylation_pca_clinical_matched.csv"
)

TABLE_DIR = ROOT / "results" / "tables"
REPORT_DIR = ROOT / "reports"
FIGURE_DIR = ROOT / "results" / "figures"

for folder in [TABLE_DIR, REPORT_DIR, FIGURE_DIR]:
    folder.mkdir(parents=True, exist_ok=True)


RISK_ORDER = [
    "Favorable",
    "Intermediate/Normal",
    "Poor"
]


def main():

    print("Loading matched PCA-clinical data...")

    df = pd.read_csv(INPUT_FILE)

    required = [
        "bcr_patient_barcode",
        "PC1",
        "PC2",
        "age_at_initial_pathologic_diagnosis",
        "acute_myeloid_leukemia_calgb_cytogenetics_risk_category"
    ]

    missing_columns = [
        col for col in required if col not in df.columns
    ]

    if missing_columns:
        raise ValueError(
            f"Missing required columns: {missing_columns}"
        )

    # --------------------------------------------------
    # 1. Prepare analysis data
    # --------------------------------------------------

    df = df.rename(columns={
        "age_at_initial_pathologic_diagnosis": "age",
        "acute_myeloid_leukemia_calgb_cytogenetics_risk_category": "risk_group"
    })

    df["age"] = pd.to_numeric(
        df["age"], errors="coerce"
    )

    for pc in ["PC1", "PC2"]:
        df[pc] = pd.to_numeric(
            df[pc], errors="coerce"
        )

    df["risk_group"] = (
        df["risk_group"]
        .astype("string")
        .str.strip()
    )

    df = df[
        df["risk_group"].isin(RISK_ORDER)
    ].copy()

    df["risk_group"] = pd.Categorical(
        df["risk_group"],
        categories=RISK_ORDER,
        ordered=True
    )

    print(f"Patients with known risk: {len(df)}")

    print("\nRisk group counts:")
    print(df["risk_group"].value_counts().reindex(RISK_ORDER))

    # --------------------------------------------------
    # 2. Fit adjusted models
    # --------------------------------------------------

    coefficient_rows = []
    anova_rows = []
    model_summary_rows = []

    for pc in ["PC1", "PC2"]:

        print(f"\n========== {pc} MODEL ==========")

        model_data = df[
            [pc, "age", "risk_group"]
        ].dropna().copy()

        if len(model_data) < 20:
            raise ValueError(
                f"Insufficient complete cases for {pc}."
            )

        if model_data["risk_group"].nunique() < 2:
            raise ValueError(
                f"Insufficient risk groups for {pc}."
            )

        formula = (
            f"{pc} ~ age + "
            "C(risk_group, Treatment(reference='Favorable'))"
        )

        model = smf.ols(
            formula=formula,
            data=model_data
        ).fit(cov_type="HC3")

        print(model.summary())

        # --------------------------------------------------
        # 3. Extract robust coefficients and confidence intervals
        # --------------------------------------------------

        conf_int = model.conf_int()

        for term in model.params.index:

            coefficient_rows.append({
                "PC": pc,
                "term": term,
                "coefficient": model.params[term],
                "robust_SE_HC3": model.bse[term],
                "t_value": model.tvalues[term],
                "p_value": model.pvalues[term],
                "CI_lower": conf_int.loc[term, 0],
                "CI_upper": conf_int.loc[term, 1],
                "n_patients": int(model.nobs)
            })

        # --------------------------------------------------
        # 4. Robust Type II ANOVA
        # --------------------------------------------------

        anova_result = anova_lm(
            model,
            typ=2,
            robust="hc3"
        )

        for term, row in anova_result.iterrows():

            if term == "Residual":
                continue

            anova_rows.append({
                "PC": pc,
                "effect": term,
                "sum_sq": row.get("sum_sq", np.nan),
                "df": row.get("df", np.nan),
                "F_statistic": row.get("F", np.nan),
                "p_value": row.get("PR(>F)", np.nan),
                "n_patients": int(model.nobs)
            })

        model_summary_rows.append({
            "PC": pc,
            "n_patients": int(model.nobs),
            "r_squared": model.rsquared,
            "adjusted_r_squared": model.rsquared_adj,
            "residual_SD": np.sqrt(model.mse_resid),
            "reference_risk_group": "Favorable",
            "covariance_type": "HC3"
        })

    # --------------------------------------------------
    # 5. Save model outputs
    # --------------------------------------------------

    coefficients = pd.DataFrame(coefficient_rows)

    anova_results = pd.DataFrame(anova_rows)

    model_summaries = pd.DataFrame(model_summary_rows)

    coefficient_path = (
        REPORT_DIR / "methylation_pca_adjusted_coefficients.csv"
    )

    anova_path = (
        REPORT_DIR / "methylation_pca_adjusted_anova.csv"
    )

    summary_path = (
        REPORT_DIR / "methylation_pca_adjusted_model_summary.csv"
    )

    coefficients.to_csv(
        coefficient_path,
        index=False
    )

    anova_results.to_csv(
        anova_path,
        index=False
    )

    model_summaries.to_csv(
        summary_path,
        index=False
    )

    # --------------------------------------------------
    # 6. Save adjusted analysis cohort
    # --------------------------------------------------

    complete_cases = df.dropna(
        subset=["PC1", "PC2", "age", "risk_group"]
    ).copy()

    complete_cases_path = (
        TABLE_DIR / "methylation_pca_adjusted_cohort.csv"
    )

    complete_cases.to_csv(
        complete_cases_path,
        index=False
    )

    # --------------------------------------------------
    # 7. Plot PC2 by risk group
    # --------------------------------------------------

    plt.figure(figsize=(9, 7))

    values = [
        complete_cases.loc[
            complete_cases["risk_group"] == group,
            "PC2"
        ].values
        for group in RISK_ORDER
    ]

    plt.boxplot(
        values,
        tick_labels=RISK_ORDER,
        showfliers=False
    )

    # Add individual observations
    rng = np.random.default_rng(42)

    for i, group in enumerate(RISK_ORDER, start=1):

        group_values = complete_cases.loc[
            complete_cases["risk_group"] == group,
            "PC2"
        ].values

        jitter = rng.normal(
            loc=i,
            scale=0.055,
            size=len(group_values)
        )

        plt.scatter(
            jitter,
            group_values,
            alpha=0.55,
            s=24
        )

    plt.xlabel("Cytogenetic Risk Group")
    plt.ylabel("Methylation PC2")
    plt.title("PC2 Distribution by Cytogenetic Risk")
    plt.grid(axis="y", alpha=0.2)
    plt.tight_layout()

    pc2_plot = (
        FIGURE_DIR / "methylation_pc2_adjusted_risk.png"
    )

    plt.savefig(pc2_plot, dpi=300)
    plt.close()

    # --------------------------------------------------
    # 8. Plot PC2 against age
    # --------------------------------------------------

    plt.figure(figsize=(9, 7))

    for group in RISK_ORDER:

        subset = complete_cases[
            complete_cases["risk_group"] == group
        ]

        plt.scatter(
            subset["age"],
            subset["PC2"],
            label=group,
            alpha=0.7,
            s=35
        )

    plt.xlabel("Age at Initial Pathologic Diagnosis (years)")
    plt.ylabel("Methylation PC2")
    plt.title("Methylation PC2 vs Age by Cytogenetic Risk")
    plt.legend(title="Risk group")
    plt.grid(alpha=0.2)
    plt.tight_layout()

    age_plot = (
        FIGURE_DIR / "methylation_pc2_vs_age_by_risk.png"
    )

    plt.savefig(age_plot, dpi=300)
    plt.close()

    # --------------------------------------------------
    # 9. Console summary
    # --------------------------------------------------

    print("\n========== ADJUSTED PCA ANALYSIS ==========")

    print("\nModel summaries:")
    print(model_summaries.to_string(index=False))

    print("\nRobust Type II ANOVA:")
    print(anova_results.to_string(index=False))

    print("\nAdjusted coefficients:")
    print(coefficients.to_string(index=False))

    print("\nSaved outputs:")

    for path in [
        coefficient_path,
        anova_path,
        summary_path,
        complete_cases_path,
        pc2_plot,
        age_plot
    ]:
        print(path)


if __name__ == "__main__":
    main()
