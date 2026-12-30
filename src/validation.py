
"""Reusable validation functions for TCGA-LAML analysis outputs."""

import pandas as pd


RISK_COL = (
    "acute_myeloid_leukemia_calgb_cytogenetics_risk_category"
)


def validate_survival_dataframe(df):
    """Validate the structure and values of a survival dataset."""

    required = {"OS_time_days", "OS_event"}

    missing = required - set(df.columns)
    if missing:
        raise ValueError(f"Missing survival columns: {sorted(missing)}")

    if df.empty:
        raise ValueError("Survival dataset is empty.")

    if df["OS_time_days"].isna().any():
        raise ValueError("Survival times contain missing values.")

    if not pd.to_numeric(df["OS_time_days"], errors="coerce").notna().all():
        raise ValueError("Survival times must be numeric.")

    if (df["OS_time_days"] < 0).any():
        raise ValueError("Survival times cannot be negative.")

    if not df["OS_event"].isin([0, 1]).all():
        raise ValueError("OS_event must contain only 0 or 1.")

    return True


def validate_risk_groups(df):
    """Check that all expected cytogenetic risk groups are represented."""

    if RISK_COL not in df.columns:
        raise ValueError(f"Missing risk column: {RISK_COL}")

    expected = {"Favorable", "Intermediate/Normal", "Poor"}
    observed = set(df[RISK_COL].dropna().unique())

    missing = expected - observed
    if missing:
        raise ValueError(f"Missing risk groups: {sorted(missing)}")

    return True


def validate_gene_cox_results(df):
    """Validate adjusted gene-level Cox result structure."""

    required = {
        "gene_id",
        "gene_HR_per_1SD",
        "gene_FDR_BH",
    }

    missing = required - set(df.columns)
    if missing:
        raise ValueError(f"Missing Cox result columns: {sorted(missing)}")

    if df.empty:
        raise ValueError("Gene Cox result table is empty.")

    if df["gene_id"].isna().any():
        raise ValueError("Gene identifiers contain missing values.")

    if not pd.to_numeric(
        df["gene_HR_per_1SD"], errors="coerce"
    ).gt(0).all():
        raise ValueError("Hazard ratios must be positive numeric values.")

    fdr = pd.to_numeric(df["gene_FDR_BH"], errors="coerce")

    if fdr.isna().any() or not fdr.between(0, 1).all():
        raise ValueError("Gene FDR values must be between 0 and 1.")

    return True


def validate_gene_km_results(df):
    """Validate gene-level Kaplan-Meier results."""

    required = {"gene_symbol", "logrank_p_value", "logrank_FDR_BH"}

    missing = required - set(df.columns)
    if missing:
        raise ValueError(f"Missing KM result columns: {sorted(missing)}")

    if df.empty:
        raise ValueError("Gene KM result table is empty.")

    if df["gene_symbol"].isna().any():
        raise ValueError("Gene symbols contain missing values.")

    for column in ["logrank_p_value", "logrank_FDR_BH"]:
        values = pd.to_numeric(df[column], errors="coerce")
        if values.isna().any() or not values.between(0, 1).all():
            raise ValueError(f"{column} must contain values between 0 and 1.")

    return True


def validate_pca_alignment(rna, methylation):
    """Validate patient alignment and PCA score columns."""

    if "patient_id" not in rna.columns:
        raise ValueError("RNA PCA table is missing patient_id.")

    if "patient_id" not in methylation.columns:
        raise ValueError("Methylation PCA table is missing patient_id.")

    if rna["patient_id"].isna().any() or methylation["patient_id"].isna().any():
        raise ValueError("Patient identifiers contain missing values.")

    if not rna["patient_id"].is_unique:
        raise ValueError("RNA PCA patient identifiers are not unique.")

    if not methylation["patient_id"].is_unique:
        raise ValueError("Methylation PCA patient identifiers are not unique.")

    if set(rna["patient_id"]) != set(methylation["patient_id"]):
        raise ValueError("RNA and methylation patient cohorts do not match.")

    pc_columns = [f"PC{i}" for i in range(1, 11)]

    for name, df in [("RNA", rna), ("Methylation", methylation)]:
        missing = set(pc_columns) - set(df.columns)
        if missing:
            raise ValueError(f"{name} PCA is missing columns: {sorted(missing)}")

        if df[pc_columns].isna().any().any():
            raise ValueError(f"{name} PCA scores contain missing values.")

    return True


def validate_crossomics_correlations(df):
    """Validate adjusted cross-omics correlation results."""

    required = {"adjusted_partial_r", "adjusted_FDR_BH"}

    missing = required - set(df.columns)
    if missing:
        raise ValueError(
            f"Missing cross-omics columns: {sorted(missing)}"
        )

    if len(df) != 100:
        raise ValueError("Expected 100 RNA-methylation PC pairs.")

    correlations = pd.to_numeric(
        df["adjusted_partial_r"], errors="coerce"
    )
    fdr = pd.to_numeric(df["adjusted_FDR_BH"], errors="coerce")

    if correlations.isna().any() or not correlations.between(-1, 1).all():
        raise ValueError("Partial correlations must be between -1 and 1.")

    if fdr.isna().any() or not fdr.between(0, 1).all():
        raise ValueError("Adjusted FDR values must be between 0 and 1.")

    return True


def validate_bootstrap_results(df):
    """Validate bootstrap robustness results."""

    required = {
        "original_FDR_significant",
        "bootstrap_CI_excludes_zero",
        "sign_consistency_percent",
    }

    missing = required - set(df.columns)
    if missing:
        raise ValueError(
            f"Missing bootstrap columns: {sorted(missing)}"
        )

    if df.empty:
        raise ValueError("Bootstrap result table is empty.")

    significant = df[
        df["original_FDR_significant"].astype(str).str.lower() == "true"
    ]

    if significant.empty:
        raise ValueError("No significant original associations found.")

    ci_valid = (
        significant["bootstrap_CI_excludes_zero"]
        .astype(str)
        .str.lower()
        == "true"
    )

    if not ci_valid.all():
        raise ValueError("Some significant associations have CIs including zero.")

    consistency = pd.to_numeric(
        significant["sign_consistency_percent"], errors="coerce"
    )

    if consistency.isna().any() or not consistency.between(95, 100).all():
        raise ValueError("Bootstrap sign consistency must be between 95 and 100.")

    return True
