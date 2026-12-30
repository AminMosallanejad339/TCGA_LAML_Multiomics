
from pathlib import Path
import math

import numpy as np
import pandas as pd


# ============================================================
# CONFIGURATION
# ============================================================

ROOT = Path(__file__).resolve().parents[1]

TABLE_DIR = ROOT / "results" / "tables"

INPUT_FILE = (
    TABLE_DIR / "rna_tpm_survival_matched.csv"
)

OUTPUT_FILTERED = (
    TABLE_DIR / "rna_tpm_survival_filtered.csv"
)

OUTPUT_LOG2 = (
    TABLE_DIR / "rna_log2_tpm_survival_filtered.csv"
)

OUTPUT_QC = (
    TABLE_DIR / "survival_gene_filtering_qc.csv"
)

OUTPUT_SUMMARY = (
    TABLE_DIR / "survival_gene_filtering_summary.csv"
)

MIN_TPM = 1.0
MIN_SAMPLE_PERCENT = 10.0


# ============================================================
# LOAD DATA
# ============================================================

def load_expression():

    if not INPUT_FILE.exists():
        raise FileNotFoundError(INPUT_FILE)

    expression = pd.read_csv(
        INPUT_FILE,
        index_col=0,
    )

    expression.index = expression.index.astype(str)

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
            "Non-finite values detected."
        )

    if (expression < 0).any().any():
        raise ValueError(
            "Negative TPM values detected."
        )

    if expression.index.duplicated().any():
        raise ValueError(
            "Duplicate gene identifiers detected."
        )

    if expression.columns.duplicated().any():
        raise ValueError(
            "Duplicate patient identifiers detected."
        )

    return expression


# ============================================================
# FILTER GENES
# ============================================================

def filter_genes(expression):

    n_samples = expression.shape[1]

    min_samples = math.ceil(
        n_samples * MIN_SAMPLE_PERCENT / 100
    )

    detected_samples = (
        expression >= MIN_TPM
    ).sum(axis=1)

    gene_variance = expression.var(
        axis=1,
        ddof=1,
    )

    detected_mask = (
        detected_samples >= min_samples
    )

    variance_mask = (
        gene_variance > 0
    )

    keep_mask = (
        detected_mask & variance_mask
    )

    filtered = expression.loc[
        keep_mask
    ].copy()

    qc = pd.DataFrame({
        "gene_id": expression.index,
        "mean_TPM": expression.mean(axis=1).values,
        "median_TPM": expression.median(axis=1).values,
        "variance_TPM": gene_variance.values,
        "detected_samples_TPM_ge_1": detected_samples.values,
        "detected_percent": (
            detected_samples.values / n_samples * 100
        ),
        "passed_expression_filter": detected_mask.values,
        "passed_variance_filter": variance_mask.values,
        "retained": keep_mask.values,
    })

    return filtered, qc, min_samples


# ============================================================
# TRANSFORM EXPRESSION
# ============================================================

def transform_expression(filtered):

    log2_expression = np.log2(
        filtered + 1
    )

    if not np.isfinite(
        log2_expression.to_numpy()
    ).all():
        raise ValueError(
            "Non-finite values after log2 transformation."
        )

    return log2_expression


# ============================================================
# MAIN
# ============================================================

def main():

    print(
        "\n========== SURVIVAL GENE FILTERING =========="
    )

    expression = load_expression()

    print(
        f"Original genes: {expression.shape[0]}"
    )

    print(
        f"Patients: {expression.shape[1]}"
    )

    filtered, qc, min_samples = filter_genes(
        expression
    )

    log2_expression = transform_expression(
        filtered
    )

    # --------------------------------------------------------
    # VALIDATION
    # --------------------------------------------------------

    if filtered.shape[0] == 0:
        raise ValueError(
            "No genes passed the filtering criteria."
        )

    if list(filtered.columns) != list(expression.columns):
        raise ValueError(
            "Patient order changed during filtering."
        )

    if not np.isfinite(
        filtered.to_numpy()
    ).all():
        raise ValueError(
            "Invalid values in filtered matrix."
        )

    # --------------------------------------------------------
    # SUMMARY
    # --------------------------------------------------------

    summary = pd.DataFrame([
        {
            "original_genes": expression.shape[0],
            "patients": expression.shape[1],
            "minimum_TPM": MIN_TPM,
            "minimum_sample_percent": MIN_SAMPLE_PERCENT,
            "minimum_samples_required": min_samples,
            "genes_passing_expression_filter": int(
                qc["passed_expression_filter"].sum()
            ),
            "genes_passing_variance_filter": int(
                qc["passed_variance_filter"].sum()
            ),
            "retained_genes": filtered.shape[0],
            "removed_genes": (
                expression.shape[0] - filtered.shape[0]
            ),
            "retained_percent": (
                filtered.shape[0] / expression.shape[0] * 100
            ),
        }
    ])

    # --------------------------------------------------------
    # SAVE
    # --------------------------------------------------------

    filtered.to_csv(
        OUTPUT_FILTERED,
        index_label="gene_id",
    )

    log2_expression.to_csv(
        OUTPUT_LOG2,
        index_label="gene_id",
    )

    qc.to_csv(
        OUTPUT_QC,
        index=False,
    )

    summary.to_csv(
        OUTPUT_SUMMARY,
        index=False,
    )

    # --------------------------------------------------------
    # DISPLAY
    # --------------------------------------------------------

    print(
        "\nFiltering criteria:"
    )

    print(
        f"TPM >= {MIN_TPM}"
    )

    print(
        f"At least {MIN_SAMPLE_PERCENT}% of patients"
    )

    print(
        f"Minimum samples required: {min_samples}"
    )

    print(
        "\nFiltering summary:"
    )

    print(
        summary.to_string(index=False)
    )

    print(
        "\nFiltered expression shape:",
        filtered.shape,
    )

    print(
        "\nLog2 expression shape:",
        log2_expression.shape,
    )

    print(
        "\nSaved files:"
    )

    print(OUTPUT_FILTERED)
    print(OUTPUT_LOG2)
    print(OUTPUT_QC)
    print(OUTPUT_SUMMARY)

    print(
        "\nSTATUS: SUCCESS"
    )

    print(
        "=============================================="
    )


if __name__ == "__main__":
    main()
