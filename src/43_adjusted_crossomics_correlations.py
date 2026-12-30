
from pathlib import Path

import numpy as np
import pandas as pd

from scipy.stats import pearsonr, t
from statsmodels.stats.multitest import multipletests


ROOT = Path(__file__).resolve().parents[1]

INTEGRATED_FILE = (
    ROOT / "results" / "tables" /
    "integrated_rna_methylation_pca_scores.csv"
)

CLINICAL_FILE = (
    ROOT / "results" / "tables" /
    "methylation_pca_clinical_matched.csv"
)

RNA_VARIANCE_FILE = (
    ROOT / "reports" /
    "rna_pca_common_cohort_variance.csv"
)

METH_VARIANCE_FILE = (
    ROOT / "reports" / "methylation_pca_variance.csv"
)

REPORT_DIR = ROOT / "reports"
TABLE_DIR = ROOT / "results" / "tables"

N_COMPONENTS = 10

AGE_COL = "age_at_initial_pathologic_diagnosis"

RISK_COL = (
    "acute_myeloid_leukemia_calgb_cytogenetics_risk_category"
)

REPORT_DIR.mkdir(parents=True, exist_ok=True)
TABLE_DIR.mkdir(parents=True, exist_ok=True)


def load_variance(path, label):

    if not path.exists():
        raise FileNotFoundError(path)

    df = pd.read_csv(path)

    required = ["PC", "explained_variance_percent"]

    for col in required:
        if col not in df.columns:
            raise ValueError(
                f"{col} missing from {label} variance file."
            )

    df["PC"] = df["PC"].astype(str)

    return df.set_index("PC")["explained_variance_percent"]


def residualize(values, design):

    coefficients = np.linalg.lstsq(
        design,
        values,
        rcond=None
    )[0]

    return values - design @ coefficients


def partial_correlation(x, y, design):

    x_resid = residualize(x, design)
    y_resid = residualize(y, design)

    if (
        np.std(x_resid) < 1e-12
        or np.std(y_resid) < 1e-12
    ):
        return np.nan, np.nan

    r, _ = pearsonr(x_resid, y_resid)

    n = len(x)

    # Design contains intercept, age and risk indicators.
    n_covariates = design.shape[1] - 1

    df = n - n_covariates - 2

    if df <= 0:
        raise ValueError("Insufficient degrees of freedom.")

    r = np.clip(r, -0.999999999, 0.999999999)

    statistic = r * np.sqrt(
        df / (1 - r ** 2)
    )

    p_value = 2 * t.sf(abs(statistic), df)

    return r, p_value


def apply_fdr(df, p_column, output_column):

    df = df.copy()

    valid = df[p_column].notna()

    df[output_column] = np.nan

    if valid.any():

        df.loc[valid, output_column] = multipletests(
            df.loc[valid, p_column],
            method="fdr_bh"
        )[1]

    return df


def main():

    # --------------------------------------------------
    # 1. Load files
    # --------------------------------------------------

    print("Loading integrated PCA scores and clinical data...")

    integrated = pd.read_csv(INTEGRATED_FILE)
    clinical = pd.read_csv(CLINICAL_FILE)

    # --------------------------------------------------
    # 2. Standardize patient ID column
    # --------------------------------------------------

    if "patient_id" not in integrated.columns:
        raise ValueError(
            "patient_id missing from integrated PCA file."
        )

    if "bcr_patient_barcode" not in clinical.columns:
        raise ValueError(
            "bcr_patient_barcode missing from clinical file."
        )

    integrated["patient_id"] = (
        integrated["patient_id"].astype(str).str.strip()
    )

    clinical["patient_id"] = (
        clinical["bcr_patient_barcode"].astype(str).str.strip()
    )

    if integrated["patient_id"].duplicated().any():
        raise ValueError("Duplicate integrated patient IDs.")

    if clinical["patient_id"].duplicated().any():
        raise ValueError("Duplicate clinical patient IDs.")

    # --------------------------------------------------
    # 3. Validate clinical variables
    # --------------------------------------------------

    for col in [AGE_COL, RISK_COL]:

        if col not in clinical.columns:
            raise ValueError(
                f"Required clinical column missing: {col}"
            )

    clinical_subset = clinical[
        ["patient_id", AGE_COL, RISK_COL]
    ].copy()

    clinical_subset[AGE_COL] = pd.to_numeric(
        clinical_subset[AGE_COL],
        errors="coerce"
    )

    # --------------------------------------------------
    # 4. Match cohorts
    # --------------------------------------------------

    merged = integrated.merge(
        clinical_subset,
        on="patient_id",
        how="inner",
        validate="one_to_one"
    )

    print(f"Integrated patients: {len(integrated)}")
    print(f"Clinical patients: {len(clinical)}")
    print(f"Matched patients before filtering: {len(merged)}")

    merged = merged.dropna(
        subset=[AGE_COL, RISK_COL]
    ).copy()

    merged[RISK_COL] = (
        merged[RISK_COL].astype(str).str.strip()
    )

    allowed_risks = [
        "Favorable",
        "Intermediate/Normal",
        "Poor"
    ]

    merged = merged[
        merged[RISK_COL].isin(allowed_risks)
    ].copy()

    merged = merged.sort_values(
        "patient_id"
    ).reset_index(drop=True)

    n = len(merged)

    if n < 30:
        raise ValueError(
            f"Too few complete-case patients: {n}"
        )

    print(f"\nComplete-case patients: {n}")

    print("\nRisk group counts:")
    print(
        merged[RISK_COL]
        .value_counts()
        .to_string()
    )

    # --------------------------------------------------
    # 5. Build adjustment design
    # --------------------------------------------------

    age = merged[AGE_COL].to_numpy(dtype=float)

    age_sd = age.std(ddof=0)

    if age_sd == 0:
        raise ValueError("Age has zero variance.")

    age_standardized = (
        age - age.mean()
    ) / age_sd

    risk_dummies = pd.get_dummies(
        merged[RISK_COL],
        drop_first=True,
        dtype=float
    )

    design = np.column_stack([
        np.ones(n),
        age_standardized,
        risk_dummies.to_numpy(dtype=float)
    ])

    print("\nAdjustment variables:")
    print("- Age (standardized)")
    print("- Cytogenetic risk group")
    print(f"Design matrix shape: {design.shape}")

    # --------------------------------------------------
    # 6. Load explained variance
    # --------------------------------------------------

    rna_variance = load_variance(
        RNA_VARIANCE_FILE,
        "RNA"
    )

    meth_variance = load_variance(
        METH_VARIANCE_FILE,
        "Methylation"
    )

    # --------------------------------------------------
    # 7. Cross-omics correlations
    # --------------------------------------------------

    print("\nCalculating 100 raw and adjusted correlations...")

    rows = []

    for i in range(1, N_COMPONENTS + 1):

        rna_col = f"PC{i}_RNA"

        for j in range(1, N_COMPONENTS + 1):

            meth_col = f"PC{j}_Methylation"

            x = merged[rna_col].to_numpy(dtype=float)
            y = merged[meth_col].to_numpy(dtype=float)

            raw_r, raw_p = pearsonr(x, y)

            adjusted_r, adjusted_p = partial_correlation(
                x,
                y,
                design
            )

            rows.append({

                "RNA_PC": f"PC{i}",

                "Methylation_PC": f"PC{j}",

                "RNA_PC_variance_percent": (
                    rna_variance.get(f"PC{i}", np.nan)
                ),

                "Methylation_PC_variance_percent": (
                    meth_variance.get(f"PC{j}", np.nan)
                ),

                "n_patients": n,

                "raw_pearson_r": raw_r,

                "raw_p_value": raw_p,

                "adjusted_partial_r": adjusted_r,

                "adjusted_p_value": adjusted_p
            })

    results = pd.DataFrame(rows)

    # --------------------------------------------------
    # 8. Multiple-testing correction
    # --------------------------------------------------

    results = apply_fdr(
        results,
        "raw_p_value",
        "raw_FDR_BH"
    )

    results = apply_fdr(
        results,
        "adjusted_p_value",
        "adjusted_FDR_BH"
    )

    results["absolute_raw_r"] = (
        results["raw_pearson_r"].abs()
    )

    results["absolute_adjusted_r"] = (
        results["adjusted_partial_r"].abs()
    )

    results["absolute_r_change"] = (
        results["absolute_adjusted_r"]
        - results["absolute_raw_r"]
    )

    # --------------------------------------------------
    # 9. Save results
    # --------------------------------------------------

    results_path = (
        REPORT_DIR /
        "integrated_adjusted_crossomics_correlations.csv"
    )

    results.to_csv(results_path, index=False)

    ranked = results.sort_values(
        ["adjusted_FDR_BH", "absolute_adjusted_r"],
        ascending=[True, False],
        na_position="last"
    )

    ranked_path = (
        REPORT_DIR /
        "integrated_adjusted_crossomics_ranked.csv"
    )

    ranked.to_csv(ranked_path, index=False)

    merged_path = (
        TABLE_DIR /
        "integrated_crossomics_clinical_matched.csv"
    )

    merged.to_csv(merged_path, index=False)

    # --------------------------------------------------
    # 10. Summary
    # --------------------------------------------------

    raw_significant = int(
        (results["raw_FDR_BH"] < 0.05).sum()
    )

    adjusted_significant = int(
        (results["adjusted_FDR_BH"] < 0.05).sum()
    )

    if adjusted_significant > 0:

        strongest = ranked[
            ranked["adjusted_FDR_BH"] < 0.05
        ].iloc[0]

        strongest_rna = strongest["RNA_PC"]
        strongest_meth = strongest["Methylation_PC"]
        strongest_r = strongest["adjusted_partial_r"]
        strongest_fdr = strongest["adjusted_FDR_BH"]

    else:

        strongest_rna = None
        strongest_meth = None
        strongest_r = np.nan
        strongest_fdr = np.nan

    summary = pd.DataFrame([{

        "n_patients": n,

        "age_variable": AGE_COL,

        "risk_variable": RISK_COL,

        "adjustment": "age + cytogenetic risk group",

        "n_correlations": len(results),

        "raw_significant_FDR05": raw_significant,

        "adjusted_significant_FDR05": adjusted_significant,

        "strongest_adjusted_RNA_PC": strongest_rna,

        "strongest_adjusted_methylation_PC": strongest_meth,

        "strongest_adjusted_partial_r": strongest_r,

        "strongest_adjusted_FDR": strongest_fdr

    }])

    summary_path = (
        REPORT_DIR /
        "integrated_adjusted_crossomics_summary.csv"
    )

    summary.to_csv(summary_path, index=False)

    # --------------------------------------------------
    # 11. Console results
    # --------------------------------------------------

    print("\n========== ADJUSTED CROSS-OMICS SUMMARY ==========")

    print(summary.to_string(index=False))

    print("\nTop adjusted associations:")

    display_columns = [
        "RNA_PC",
        "Methylation_PC",
        "RNA_PC_variance_percent",
        "Methylation_PC_variance_percent",
        "raw_pearson_r",
        "raw_FDR_BH",
        "adjusted_partial_r",
        "adjusted_p_value",
        "adjusted_FDR_BH"
    ]

    print(
        ranked[display_columns]
        .head(15)
        .to_string(index=False)
    )

    print("\nSaved outputs:")

    for path in [
        results_path,
        ranked_path,
        summary_path,
        merged_path
    ]:
        print(path)


if __name__ == "__main__":
    main()
