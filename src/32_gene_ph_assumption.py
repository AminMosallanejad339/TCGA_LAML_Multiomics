
from pathlib import Path
import warnings

import numpy as np
import pandas as pd

from lifelines import CoxPHFitter
from lifelines.statistics import proportional_hazard_test


# ============================================================
# CONFIGURATION
# ============================================================

ROOT = Path(__file__).resolve().parents[1]
TABLE_DIR = ROOT / "results" / "tables"

EXPRESSION_FILE = (
    TABLE_DIR / "rna_log2_tpm_survival_filtered.csv"
)

CLINICAL_FILE = (
    TABLE_DIR / "survival_expression_matched.csv"
)

ROBUST_FILE = (
    TABLE_DIR / "robust_candidate_genes.csv"
)

OUTPUT_FILE = (
    TABLE_DIR / "gene_ph_test_results.csv"
)

SUMMARY_FILE = (
    TABLE_DIR / "gene_ph_test_summary.csv"
)

TOP_N = 10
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
# LOAD DATA
# ============================================================

def load_inputs():

    expression = pd.read_csv(
        EXPRESSION_FILE,
        index_col=0
    )

    clinical = pd.read_csv(CLINICAL_FILE)
    robust = pd.read_csv(ROBUST_FILE)

    expression.columns = expression.columns.astype(str)
    clinical["patient_id"] = (
        clinical["patient_id"].astype(str)
    )

    required = [
        "patient_id",
        "age_at_initial_pathologic_diagnosis",
        "OS_time_days",
        "OS_event",
        RISK_COLUMN
    ]

    missing = [
        col for col in required
        if col not in clinical.columns
    ]

    if missing:
        raise ValueError(
            f"Missing clinical columns: {missing}"
        )

    if "gene_id" not in robust.columns:
        raise ValueError("gene_id missing from robust gene file.")

    if "FDR_sensitivity" not in robust.columns:
        raise ValueError(
            "FDR_sensitivity missing from robust gene file."
        )

    clinical = (
        clinical.set_index("patient_id", drop=False)
        .loc[expression.columns]
        .copy()
        .reset_index(drop=True)
    )

    for col in [
        "age_at_initial_pathologic_diagnosis",
        "OS_time_days",
        "OS_event"
    ]:
        clinical[col] = pd.to_numeric(
            clinical[col],
            errors="coerce"
        )

    clinical["risk_group"] = (
        clinical[RISK_COLUMN]
        .astype("string")
        .str.strip()
    )

    clinical.loc[
        ~clinical["risk_group"].isin(RISK_LEVELS),
        "risk_group"
    ] = pd.NA

    clinical = clinical.dropna(
        subset=[
            "patient_id",
            "age_at_initial_pathologic_diagnosis",
            "OS_time_days",
            "OS_event",
            "risk_group"
        ]
    ).copy()

    clinical["age_per_10_years"] = (
        clinical["age_at_initial_pathologic_diagnosis"] / 10
    )

    robust = robust.sort_values(
        ["FDR_sensitivity", "FDR_main"]
    ).head(TOP_N).copy()

    missing_genes = [
        gene for gene in robust["gene_id"]
        if gene not in expression.index
    ]

    if missing_genes:
        raise ValueError(
            f"Genes missing from expression matrix: {missing_genes}"
        )

    return expression, clinical, robust


# ============================================================
# PREPARE COX DATA
# ============================================================

def prepare_model_data(expression, cohort, gene):

    patient_ids = cohort["patient_id"].astype(str).tolist()

    values = expression.loc[
        gene,
        patient_ids
    ].to_numpy(dtype=float)

    sd = np.std(values, ddof=1)

    if not np.isfinite(sd) or sd <= 0:
        raise ValueError("Invalid gene expression SD.")

    gene_z = (values - np.mean(values)) / sd

    risk = cohort["risk_group"].astype(str)

    data = pd.DataFrame({
        "OS_time_days": cohort[
            "OS_time_days"
        ].to_numpy(dtype=float),

        "OS_event": cohort[
            "OS_event"
        ].to_numpy(dtype=int),

        "gene_z": gene_z,

        "age_per_10_years": cohort[
            "age_per_10_years"
        ].to_numpy(dtype=float),

        "risk_Intermediate_Normal": (
            (risk == "Intermediate/Normal")
            .astype(int).to_numpy()
        ),

        "risk_Poor": (
            (risk == "Poor")
            .astype(int).to_numpy()
        )
    })

    return data


# ============================================================
# FIT MODEL AND TEST PH ASSUMPTION
# ============================================================

def analyze_gene(
    expression,
    cohort,
    gene,
    symbol,
    analysis_name
):

    data = prepare_model_data(
        expression,
        cohort,
        gene
    )

    cph = CoxPHFitter(
        penalizer=PENALIZER
    )

    with warnings.catch_warnings():
        warnings.simplefilter("ignore")

        cph.fit(
            data,
            duration_col="OS_time_days",
            event_col="OS_event"
        )

        rank_test = proportional_hazard_test(
            cph,
            data,
            time_transform="rank"
        )

        km_test = proportional_hazard_test(
            cph,
            data,
            time_transform="km"
        )

    gene_row = cph.summary.loc["gene_z"]

    return {
        "analysis": analysis_name,
        "gene_id": gene,
        "gene_symbol": symbol,

        "n_patients": len(data),
        "n_events": int(data["OS_event"].sum()),

        "gene_HR": gene_row["exp(coef)"],
        "gene_CI_lower": gene_row["exp(coef) lower 95%"],
        "gene_CI_upper": gene_row["exp(coef) upper 95%"],

        "gene_p_value": gene_row["p"],

        "gene_PH_rank_statistic": (
            rank_test.summary.loc["gene_z", "test_statistic"]
        ),

        "gene_PH_rank_p": (
            rank_test.summary.loc["gene_z", "p"]
        ),

        "gene_PH_km_statistic": (
            km_test.summary.loc["gene_z", "test_statistic"]
        ),

        "gene_PH_km_p": (
            km_test.summary.loc["gene_z", "p"]
        ),

        "model_concordance": cph.concordance_index_,
        "status": "success"
    }


# ============================================================
# MAIN
# ============================================================

def main():

    print("\n========== GENE PH ASSUMPTION ANALYSIS ==========\n")

    expression, clinical, robust = load_inputs()

    main_cohort = clinical.copy()

    sensitivity_cohort = clinical[
        clinical["OS_time_days"] > 0
    ].copy()

    print(f"Selected robust genes: {len(robust)}")
    print(f"Main cohort: {len(main_cohort)}")
    print(f"Sensitivity cohort: {len(sensitivity_cohort)}")

    records = []

    for _, row in robust.iterrows():

        gene = row["gene_id"]
        symbol = row.get("gene_symbol", gene)

        for name, cohort in [
            ("all_records", main_cohort),
            ("exclude_zero_day", sensitivity_cohort)
        ]:

            try:

                result = analyze_gene(
                    expression,
                    cohort,
                    gene,
                    symbol,
                    name
                )

            except Exception as exc:

                result = {
                    "analysis": name,
                    "gene_id": gene,
                    "gene_symbol": symbol,
                    "status": f"failed: {str(exc)[:200]}"
                }

            records.append(result)

            print(
                f"{name}: {symbol} - {result['status']}"
            )

    results = pd.DataFrame(records)

    # BH correction across the 10 gene-specific PH tests
    # separately for each analysis and time transformation.
    for p_col, fdr_col in [
        ("gene_PH_rank_p", "gene_PH_rank_FDR"),
        ("gene_PH_km_p", "gene_PH_km_FDR")
    ]:

        results[fdr_col] = np.nan

        for analysis_name in results["analysis"].dropna().unique():

            mask = (
                results["analysis"].eq(analysis_name)
                & results["status"].eq("success")
                & results[p_col].notna()
            )

            if mask.any():
                from statsmodels.stats.multitest import multipletests

                results.loc[mask, fdr_col] = (
                    multipletests(
                        results.loc[mask, p_col],
                        method="fdr_bh"
                    )[1]
                )

    results.to_csv(
        OUTPUT_FILE,
        index=False
    )

    successful = results[
        results["status"] == "success"
    ].copy()

    summary_rows = []

    for analysis_name, group in successful.groupby("analysis"):

        rank_violations = (
            group["gene_PH_rank_FDR"] < 0.05
        ).sum()

        km_violations = (
            group["gene_PH_km_FDR"] < 0.05
        ).sum()

        summary_rows.append({
            "analysis": analysis_name,
            "genes_tested": len(group),
            "rank_PH_violations_FDR_lt_0_05": int(
                rank_violations
            ),
            "km_PH_violations_FDR_lt_0_05": int(
                km_violations
            )
        })

    summary = pd.DataFrame(summary_rows)

    summary.to_csv(
        SUMMARY_FILE,
        index=False
    )

    print("\n========== PH TEST SUMMARY ==========")
    print(summary.to_string(index=False))

    print("\nGene-specific PH tests:")
    print(
        successful[
            [
                "analysis",
                "gene_symbol",
                "gene_PH_rank_p",
                "gene_PH_rank_FDR",
                "gene_PH_km_p",
                "gene_PH_km_FDR"
            ]
        ].to_string(index=False)
    )

    print("\nSaved:")
    print(OUTPUT_FILE)
    print(SUMMARY_FILE)

    print("\nSTATUS: SUCCESS")
    print("============================================")


if __name__ == "__main__":
    main()
