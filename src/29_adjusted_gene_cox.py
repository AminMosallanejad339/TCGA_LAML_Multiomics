
from pathlib import Path
import warnings

import numpy as np
import pandas as pd

from lifelines import CoxPHFitter
from lifelines.exceptions import ConvergenceError
from statsmodels.stats.multitest import multipletests


# ============================================================
# CONFIGURATION
# ============================================================

ROOT = Path(__file__).resolve().parents[1]
TABLE_DIR = ROOT / "results" / "tables"

EXPRESSION_FILE = TABLE_DIR / "rna_log2_tpm_survival_filtered.csv"
CLINICAL_FILE = TABLE_DIR / "survival_expression_matched.csv"
RISK_FILE = TABLE_DIR / "cytogenetic_risk_patient_data.csv"
TOP_GENES_FILE = TABLE_DIR / "top50_gene_cox_results.csv"

OUTPUT_FILE = TABLE_DIR / "adjusted_gene_cox_results.csv"
SUMMARY_FILE = TABLE_DIR / "adjusted_gene_cox_summary.csv"

TOP_N = 50
PENALIZER = 1e-5

RISK_COLUMN = (
    "acute_myeloid_leukemia_calgb_cytogenetics_risk_category"
)

RISK_LEVELS = [
    "Favorable",
    "Intermediate/Normal",
    "Poor"
]


# ============================================================
# LOAD AND VALIDATE INPUTS
# ============================================================

def load_inputs():

    print("\nLoading input files...")

    expression = pd.read_csv(
        EXPRESSION_FILE,
        index_col=0
    )

    clinical = pd.read_csv(CLINICAL_FILE)
    risk_reference = pd.read_csv(RISK_FILE)
    top_genes = pd.read_csv(TOP_GENES_FILE)

    # --------------------------------------------------------
    # Required columns
    # --------------------------------------------------------

    required_columns = [
        "patient_id",
        "bcr_patient_barcode",
        "age_at_initial_pathologic_diagnosis",
        "OS_time_days",
        "OS_event",
        RISK_COLUMN
    ]

    missing = [
        col for col in required_columns
        if col not in clinical.columns
    ]

    if missing:
        raise ValueError(
            f"Missing clinical columns: {missing}"
        )

    risk_required = [
        "bcr_patient_barcode",
        RISK_COLUMN
    ]

    missing_risk = [
        col for col in risk_required
        if col not in risk_reference.columns
    ]

    if missing_risk:
        raise ValueError(
            f"Missing risk reference columns: {missing_risk}"
        )

    gene_required = [
        "gene_id",
        "screening_rank",
        "screening_FDR",
        "status"
    ]

    missing_genes = [
        col for col in gene_required
        if col not in top_genes.columns
    ]

    if missing_genes:
        raise ValueError(
            f"Missing top-gene columns: {missing_genes}"
        )

    # --------------------------------------------------------
    # Normalize identifiers
    # --------------------------------------------------------

    expression.columns = (
        expression.columns.astype(str).str.strip()
    )

    expression.index = (
        expression.index.astype(str).str.strip()
    )

    clinical["patient_id"] = (
        clinical["patient_id"].astype(str).str.strip()
    )

    clinical["bcr_patient_barcode"] = (
        clinical["bcr_patient_barcode"]
        .astype(str)
        .str.strip()
    )

    risk_reference["bcr_patient_barcode"] = (
        risk_reference["bcr_patient_barcode"]
        .astype(str)
        .str.strip()
    )

    # --------------------------------------------------------
    # Duplicate checks
    # --------------------------------------------------------

    if expression.index.duplicated().any():
        raise ValueError("Duplicate gene IDs in expression matrix.")

    if expression.columns.duplicated().any():
        raise ValueError("Duplicate patient IDs in expression matrix.")

    if clinical["patient_id"].duplicated().any():
        raise ValueError("Duplicate patient_id values in clinical data.")

    # --------------------------------------------------------
    # Match expression and clinical patients
    # --------------------------------------------------------

    expression_patients = set(expression.columns)
    clinical_patients = set(clinical["patient_id"])

    if expression_patients != clinical_patients:

        expression_only = expression_patients - clinical_patients
        clinical_only = clinical_patients - expression_patients

        raise ValueError(
            "Expression and clinical patient sets differ.\n"
            f"Expression-only: {len(expression_only)}\n"
            f"Clinical-only: {len(clinical_only)}"
        )

    # Reorder rows without losing patient_id.
    clinical = (
        clinical.set_index("patient_id", drop=False)
        .loc[expression.columns]
        .copy()
    )

    # Restore a clean integer index.
    clinical["patient_id"] = clinical.index.astype(str)
    clinical = clinical.reset_index(drop=True)

    # Explicit final validation.
    if "patient_id" not in clinical.columns:
        raise ValueError(
            "patient_id column is missing after patient alignment."
        )

    # --------------------------------------------------------
    # Validate risk reference
    # --------------------------------------------------------

    risk_reference = risk_reference.drop_duplicates(
        subset=["bcr_patient_barcode"]
    )

    risk_map = risk_reference.set_index(
        "bcr_patient_barcode"
    )[RISK_COLUMN]

    reference_risk = clinical[
        "bcr_patient_barcode"
    ].map(risk_map)

    both_present = (
        clinical[RISK_COLUMN].notna()
        & reference_risk.notna()
    )

    source_values = (
        clinical.loc[both_present, RISK_COLUMN]
        .astype(str)
        .to_numpy()
    )

    reference_values = (
        reference_risk.loc[both_present]
        .astype(str)
        .to_numpy()
    )

    if not np.array_equal(source_values, reference_values):
        raise ValueError(
            "Cytogenetic risk categories disagree between clinical files."
        )

    # --------------------------------------------------------
    # Numeric validation
    # --------------------------------------------------------

    numeric_columns = [
        "age_at_initial_pathologic_diagnosis",
        "OS_time_days",
        "OS_event"
    ]

    for col in numeric_columns:
        clinical[col] = pd.to_numeric(
            clinical[col],
            errors="coerce"
        )

    if not clinical["OS_event"].dropna().isin([0, 1]).all():
        raise ValueError("OS_event must contain only 0 and 1.")

    if (clinical["OS_time_days"].dropna() < 0).any():
        raise ValueError("Negative OS times detected.")

    expression_values = expression.to_numpy(dtype=float)

    if not np.isfinite(expression_values).all():
        raise ValueError("Expression matrix contains invalid values.")

    # --------------------------------------------------------
    # Select top genes
    # --------------------------------------------------------

    top_genes["screening_rank"] = pd.to_numeric(
        top_genes["screening_rank"],
        errors="coerce"
    )

    top_genes["screening_FDR"] = pd.to_numeric(
        top_genes["screening_FDR"],
        errors="coerce"
    )

    top_genes = top_genes[
        (top_genes["status"] == "success")
        & top_genes["gene_id"].isin(expression.index)
    ].copy()

    top_genes = top_genes.sort_values(
        ["screening_rank", "screening_FDR"]
    ).head(TOP_N)

    if top_genes.empty:
        raise ValueError("No eligible genes found.")

    print(f"Expression matrix: {expression.shape}")
    print(f"Clinical records: {len(clinical)}")
    print(f"Selected genes: {len(top_genes)}")

    return expression, clinical, top_genes


# ============================================================
# BUILD COMPLETE-CASE COHORT
# ============================================================

def build_cohort(clinical):

    data = clinical.copy()

    if "patient_id" not in data.columns:
        raise ValueError(
            "patient_id is missing from clinical dataframe."
        )

    data["patient_id"] = (
        data["patient_id"].astype(str).str.strip()
    )

    data["risk_group"] = (
        data[RISK_COLUMN]
        .astype("string")
        .str.strip()
    )

    data.loc[
        ~data["risk_group"].isin(RISK_LEVELS),
        "risk_group"
    ] = pd.NA

    required = [
        "patient_id",
        "age_at_initial_pathologic_diagnosis",
        "OS_time_days",
        "OS_event",
        "risk_group"
    ]

    data = data.dropna(
        subset=required
    ).copy()

    data["age_per_10_years"] = (
        data["age_at_initial_pathologic_diagnosis"] / 10.0
    )

    data["risk_group"] = pd.Categorical(
        data["risk_group"],
        categories=RISK_LEVELS
    )

    if data["patient_id"].duplicated().any():
        raise ValueError(
            "Duplicate patient IDs in complete-case cohort."
        )

    if len(data) == 0:
        raise ValueError("Complete-case cohort is empty.")

    return data


# ============================================================
# FIT ONE ADJUSTED COX MODEL
# ============================================================

def fit_one_gene(
    expression,
    cohort,
    gene,
    rank,
    analysis_name
):

    patient_ids = (
        cohort["patient_id"].astype(str).tolist()
    )

    values = expression.loc[
        gene,
        patient_ids
    ].to_numpy(dtype=float)

    mean_expression = float(np.mean(values))
    sd_expression = float(np.std(values, ddof=1))

    if not np.isfinite(sd_expression) or sd_expression <= 0:
        raise ValueError(
            f"Invalid expression SD for {gene}"
        )

    gene_z = (
        values - mean_expression
    ) / sd_expression

    risk_group = (
        cohort["risk_group"].astype(str)
    )

    model_data = pd.DataFrame({

        "OS_time_days": (
            cohort["OS_time_days"].to_numpy(dtype=float)
        ),

        "OS_event": (
            cohort["OS_event"].to_numpy(dtype=int)
        ),

        "gene_z": gene_z,

        "age_per_10_years": (
            cohort["age_per_10_years"].to_numpy(dtype=float)
        ),

        "risk_Intermediate_Normal": (
            (risk_group == "Intermediate/Normal")
            .astype(int).to_numpy()
        ),

        "risk_Poor": (
            (risk_group == "Poor")
            .astype(int).to_numpy()
        )
    })

    if model_data.isna().any().any():
        raise ValueError("Missing values in Cox model data.")

    cph = CoxPHFitter(
        penalizer=PENALIZER
    )

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")

        cph.fit(
            model_data,
            duration_col="OS_time_days",
            event_col="OS_event",
            show_progress=False
        )

    summary = cph.summary

    gene_row = summary.loc["gene_z"]
    age_row = summary.loc["age_per_10_years"]
    intermediate_row = summary.loc[
        "risk_Intermediate_Normal"
    ]
    poor_row = summary.loc["risk_Poor"]

    return {

        "analysis": analysis_name,
        "screening_rank": rank,
        "gene_id": gene,

        "n_patients": len(model_data),
        "n_events": int(model_data["OS_event"].sum()),
        "n_censored": int(
            (model_data["OS_event"] == 0).sum()
        ),

        "zero_day_records": int(
            (model_data["OS_time_days"] == 0).sum()
        ),

        "gene_HR_per_1SD": gene_row["exp(coef)"],
        "gene_CI_lower": gene_row["exp(coef) lower 95%"],
        "gene_CI_upper": gene_row["exp(coef) upper 95%"],
        "gene_p_value": gene_row["p"],

        "age_HR_per_10_years": age_row["exp(coef)"],
        "age_CI_lower": age_row["exp(coef) lower 95%"],
        "age_CI_upper": age_row["exp(coef) upper 95%"],
        "age_p_value": age_row["p"],

        "intermediate_HR_vs_favorable": (
            intermediate_row["exp(coef)"]
        ),
        "intermediate_CI_lower": (
            intermediate_row["exp(coef) lower 95%"]
        ),
        "intermediate_CI_upper": (
            intermediate_row["exp(coef) upper 95%"]
        ),
        "intermediate_p_value": intermediate_row["p"],

        "poor_HR_vs_favorable": (
            poor_row["exp(coef)"]
        ),
        "poor_CI_lower": (
            poor_row["exp(coef) lower 95%"]
        ),
        "poor_CI_upper": (
            poor_row["exp(coef) upper 95%"]
        ),
        "poor_p_value": poor_row["p"],

        "concordance_index": cph.concordance_index_,
        "partial_AIC": cph.AIC_partial_,

        "status": "success"
    }


# ============================================================
# RUN MODELS FOR ONE COHORT
# ============================================================

def run_models(
    expression,
    cohort,
    top_genes,
    analysis_name
):

    records = []

    for _, row in top_genes.iterrows():

        gene = row["gene_id"]
        rank = int(row["screening_rank"])

        try:

            result = fit_one_gene(
                expression=expression,
                cohort=cohort,
                gene=gene,
                rank=rank,
                analysis_name=analysis_name
            )

        except (
            ConvergenceError,
            ValueError,
            ZeroDivisionError,
            np.linalg.LinAlgError
        ) as exc:

            result = {
                "analysis": analysis_name,
                "screening_rank": rank,
                "gene_id": gene,
                "status": f"failed: {str(exc)[:200]}"
            }

        records.append(result)

        print(
            f"[{analysis_name}] "
            f"{len(records)}/{len(top_genes)} "
            f"{gene}: {result['status']}"
        )

    results = pd.DataFrame(records)

    success = results["status"].eq("success")

    results["gene_FDR_BH"] = np.nan

    if success.any():

        adjusted = multipletests(
            results.loc[
                success,
                "gene_p_value"
            ],
            method="fdr_bh"
        )[1]

        results.loc[
            success,
            "gene_FDR_BH"
        ] = adjusted

    return results


# ============================================================
# BUILD SUMMARY
# ============================================================

def build_summary(results):

    summaries = []

    for analysis_name, group in results.groupby("analysis"):

        successful = group[
            group["status"] == "success"
        ]

        if len(successful) > 0:

            first = successful.iloc[0]

            significant = (
                successful["gene_FDR_BH"] < 0.05
            ).sum()

            summary = {
                "analysis": analysis_name,
                "selected_genes": len(group),
                "successful_models": len(successful),
                "failed_models": len(group) - len(successful),
                "patients": int(first["n_patients"]),
                "deaths": int(first["n_events"]),
                "censored": int(first["n_censored"]),
                "zero_day_records": int(
                    first["zero_day_records"]
                ),
                "genes_FDR_below_0_05": int(significant)
            }

        else:

            summary = {
                "analysis": analysis_name,
                "selected_genes": len(group),
                "successful_models": 0,
                "failed_models": len(group),
                "patients": 0,
                "deaths": 0,
                "censored": 0,
                "zero_day_records": 0,
                "genes_FDR_below_0_05": 0
            }

        summaries.append(summary)

    return pd.DataFrame(summaries)


# ============================================================
# MAIN
# ============================================================

def main():

    print("\n========== ADJUSTED GENE COX ANALYSIS ==========\n")

    expression, clinical, top_genes = load_inputs()

    cohort = build_cohort(clinical)

    print("\n========== MAIN COHORT ==========")

    print(f"Expression patients: {expression.shape[1]}")
    print(f"Selected genes: {len(top_genes)}")
    print(f"Complete-case patients: {len(cohort)}")
    print(f"Deaths: {int(cohort['OS_event'].sum())}")
    print(
        f"Censored: "
        f"{int((cohort['OS_event'] == 0).sum())}"
    )

    print("\nRisk group counts:")

    print(
        cohort["risk_group"]
        .value_counts()
        .reindex(RISK_LEVELS, fill_value=0)
        .to_string()
    )

    # --------------------------------------------------------
    # Main analysis
    # --------------------------------------------------------

    main_results = run_models(
        expression,
        cohort,
        top_genes,
        "all_records"
    )

    # --------------------------------------------------------
    # Sensitivity analysis: exclude zero-day records
    # --------------------------------------------------------

    no_zero_cohort = cohort[
        cohort["OS_time_days"] > 0
    ].copy()

    print("\n========== ZERO-DAY SENSITIVITY COHORT ==========")

    print(f"Patients: {len(no_zero_cohort)}")
    print(
        f"Deaths: {int(no_zero_cohort['OS_event'].sum())}"
    )
    print(
        f"Censored: "
        f"{int((no_zero_cohort['OS_event'] == 0).sum())}"
    )

    sensitivity_results = run_models(
        expression,
        no_zero_cohort,
        top_genes,
        "exclude_zero_day"
    )

    # --------------------------------------------------------
    # Combine and save
    # --------------------------------------------------------

    all_results = pd.concat(
        [
            main_results,
            sensitivity_results
        ],
        ignore_index=True
    )

    all_results.to_csv(
        OUTPUT_FILE,
        index=False
    )

    summary_df = build_summary(all_results)

    summary_df.to_csv(
        SUMMARY_FILE,
        index=False
    )

    # --------------------------------------------------------
    # Display results
    # --------------------------------------------------------

    print("\n========== ANALYSIS SUMMARY ==========")

    print(
        summary_df.to_string(index=False)
    )

    main_success = main_results[
        main_results["status"] == "success"
    ].copy()

    if not main_success.empty:

        main_success = main_success.sort_values(
            ["gene_FDR_BH", "gene_p_value"]
        )

        display_columns = [
            "screening_rank",
            "gene_id",
            "gene_HR_per_1SD",
            "gene_CI_lower",
            "gene_CI_upper",
            "gene_p_value",
            "gene_FDR_BH"
        ]

        print("\nTop adjusted genes - Main analysis:")

        print(
            main_success[display_columns]
            .head(20)
            .to_string(index=False)
        )

    print("\nSaved output files:")
    print(OUTPUT_FILE)
    print(SUMMARY_FILE)

    print("\nSTATUS: SUCCESS")
    print("================================================")


if __name__ == "__main__":
    main()
