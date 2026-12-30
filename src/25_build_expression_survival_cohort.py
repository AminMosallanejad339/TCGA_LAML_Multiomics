
from pathlib import Path

import numpy as np
import pandas as pd


# ============================================================
# CONFIGURATION
# ============================================================

ROOT = Path(__file__).resolve().parents[1]

TABLE_DIR = ROOT / "results" / "tables"

EXPRESSION_FILE = (
    TABLE_DIR / "rna_tpm_patient_ids.csv"
)

SURVIVAL_FILE = (
    TABLE_DIR / "survival_endpoint_final.csv"
)

OUTPUT_EXPRESSION = (
    TABLE_DIR / "rna_tpm_survival_matched.csv"
)

OUTPUT_SURVIVAL = (
    TABLE_DIR / "survival_expression_matched.csv"
)

OUTPUT_QC = (
    TABLE_DIR / "expression_survival_cohort_qc.csv"
)

OUTPUT_GENES = (
    TABLE_DIR / "expression_survival_gene_qc.csv"
)


# ============================================================
# IDENTIFIER NORMALIZATION
# ============================================================

def normalize_patient_id(value):

    if pd.isna(value):
        return None

    value = str(value).strip().upper()

    # Remove sample-level suffix if present.
    # TCGA patient barcode consists of the first 12 characters.
    if value.startswith("TCGA-"):
        return value[:12]

    return value


# ============================================================
# LOAD EXPRESSION MATRIX
# ============================================================

def load_expression():

    if not EXPRESSION_FILE.exists():
        raise FileNotFoundError(EXPRESSION_FILE)

    expression = pd.read_csv(
        EXPRESSION_FILE,
        index_col=0,
    )

    expression.index = expression.index.astype(str)

    expression.columns = [
        normalize_patient_id(c)
        for c in expression.columns
    ]

    if expression.columns.isna().any():
        raise ValueError(
            "Missing patient identifiers in expression matrix."
        )

    if expression.columns.duplicated().any():
        duplicates = expression.columns[
            expression.columns.duplicated()
        ].tolist()

        raise ValueError(
            f"Duplicate patient IDs in expression matrix: {duplicates[:10]}"
        )

    expression = expression.apply(
        pd.to_numeric,
        errors="coerce",
    )

    if expression.isna().any().any():
        raise ValueError(
            "Missing or non-numeric expression values detected."
        )

    if not np.isfinite(expression.to_numpy()).all():
        raise ValueError(
            "Non-finite expression values detected."
        )

    if (expression < 0).any().any():
        raise ValueError(
            "Negative TPM values detected."
        )

    return expression


# ============================================================
# LOAD SURVIVAL DATA
# ============================================================

def load_survival():

    if not SURVIVAL_FILE.exists():
        raise FileNotFoundError(SURVIVAL_FILE)

    survival = pd.read_csv(SURVIVAL_FILE)

    possible_id_columns = [
        "bcr_patient_barcode",
        "patient_id",
        "submitter_id",
    ]

    id_column = next(
        (
            col for col in possible_id_columns
            if col in survival.columns
        ),
        None,
    )

    if id_column is None:
        raise ValueError(
            "No recognized patient identifier column found "
            "in survival file."
        )

    required = [
        "OS_time_days",
        "OS_event",
    ]

    missing = [
        col for col in required
        if col not in survival.columns
    ]

    if missing:
        raise ValueError(
            f"Missing survival columns: {missing}"
        )

    survival["patient_id"] = (
        survival[id_column].apply(normalize_patient_id)
    )

    survival["OS_time_days"] = pd.to_numeric(
        survival["OS_time_days"],
        errors="coerce",
    )

    survival["OS_event"] = pd.to_numeric(
        survival["OS_event"],
        errors="coerce",
    )

    survival = survival.dropna(
        subset=[
            "patient_id",
            "OS_time_days",
            "OS_event",
        ]
    ).copy()

    if survival["patient_id"].duplicated().any():
        raise ValueError(
            "Duplicate patient IDs in survival data."
        )

    if (survival["OS_time_days"] < 0).any():
        raise ValueError(
            "Negative survival times detected."
        )

    if not survival["OS_event"].isin([0, 1]).all():
        raise ValueError(
            "OS_event must be binary."
        )

    survival["OS_event"] = (
        survival["OS_event"].astype(int)
    )

    return survival


# ============================================================
# MATCH COHORTS
# ============================================================

def match_cohorts(expression, survival):

    expression_patients = set(expression.columns)

    survival_patients = set(
        survival["patient_id"]
    )

    common_patients = sorted(
        expression_patients.intersection(
            survival_patients
        )
    )

    if len(common_patients) == 0:
        raise ValueError(
            "No overlapping patients found."
        )

    matched_expression = expression[
        common_patients
    ].copy()

    matched_survival = (
        survival
        .set_index("patient_id")
        .loc[common_patients]
        .reset_index()
    )

    return (
        common_patients,
        matched_expression,
        matched_survival,
    )


# ============================================================
# GENE-LEVEL QC
# ============================================================

def gene_qc(expression):

    gene_qc = pd.DataFrame(index=expression.index)

    gene_qc["mean_TPM"] = expression.mean(axis=1)

    gene_qc["median_TPM"] = expression.median(axis=1)

    gene_qc["variance_TPM"] = expression.var(axis=1)

    gene_qc["detected_samples_TPM_ge_1"] = (
        expression >= 1
    ).sum(axis=1)

    gene_qc["detected_samples_TPM_ge_1_percent"] = (
        gene_qc["detected_samples_TPM_ge_1"]
        / expression.shape[1]
        * 100
    )

    return gene_qc


# ============================================================
# MAIN
# ============================================================

def main():

    print(
        "\n========== EXPRESSION-SURVIVAL COHORT =========="
    )

    expression = load_expression()

    survival = load_survival()

    print(
        f"Expression genes: {expression.shape[0]}"
    )

    print(
        f"Expression patients: {expression.shape[1]}"
    )

    print(
        f"Survival patients: {len(survival)}"
    )

    (
        common_patients,
        matched_expression,
        matched_survival,
    ) = match_cohorts(
        expression,
        survival,
    )

    # --------------------------------------------------------
    # VALIDATION
    # --------------------------------------------------------

    if list(matched_expression.columns) != list(
        matched_survival["patient_id"]
    ):
        raise ValueError(
            "Expression and survival patient order mismatch."
        )

    if matched_expression.shape[1] != len(matched_survival):
        raise ValueError(
            "Expression and survival cohort sizes differ."
        )

    if matched_expression.isna().any().any():
        raise ValueError(
            "Missing expression values after matching."
        )

    # --------------------------------------------------------
    # GENE QC
    # --------------------------------------------------------

    gene_summary = gene_qc(
        matched_expression
    )

    # --------------------------------------------------------
    # COHORT SUMMARY
    # --------------------------------------------------------

    qc = pd.DataFrame([
        {
            "expression_patients": expression.shape[1],
            "survival_patients": len(survival),
            "matched_patients": len(common_patients),
            "expression_only_patients": len(
                set(expression.columns)
                - set(survival["patient_id"])
            ),
            "survival_only_patients": len(
                set(survival["patient_id"])
                - set(expression.columns)
            ),
            "genes": matched_expression.shape[0],
            "deaths": int(
                matched_survival["OS_event"].sum()
            ),
            "censored": int(
                (matched_survival["OS_event"] == 0).sum()
            ),
            "zero_day_records": int(
                (matched_survival["OS_time_days"] == 0).sum()
            ),
            "missing_expression_values": int(
                matched_expression.isna().sum().sum()
            ),
        }
    ])

    # --------------------------------------------------------
    # SAVE OUTPUTS
    # --------------------------------------------------------

    matched_expression.to_csv(
        OUTPUT_EXPRESSION,
        index_label="gene_id",
    )

    matched_survival.to_csv(
        OUTPUT_SURVIVAL,
        index=False,
    )

    qc.to_csv(
        OUTPUT_QC,
        index=False,
    )

    gene_summary.to_csv(
        OUTPUT_GENES,
        index_label="gene_id",
    )

    # --------------------------------------------------------
    # DISPLAY
    # --------------------------------------------------------

    print(
        "\n========== MATCHING RESULTS =========="
    )

    print(qc.to_string(index=False))

    print(
        "\nSurvival event distribution:"
    )

    print(
        matched_survival["OS_event"].value_counts().sort_index()
    )

    print(
        "\nExpression matrix shape:",
        matched_expression.shape,
    )

    print(
        "\nGene QC summary:"
    )

    print(
        gene_summary[
            [
                "mean_TPM",
                "median_TPM",
                "variance_TPM",
                "detected_samples_TPM_ge_1",
            ]
        ].describe().to_string()
    )

    print(
        "\nSaved files:"
    )

    print(OUTPUT_EXPRESSION)
    print(OUTPUT_SURVIVAL)
    print(OUTPUT_QC)
    print(OUTPUT_GENES)

    print(
        "\nSTATUS: SUCCESS"
    )

    print(
        "=============================================="
    )


if __name__ == "__main__":
    main()
