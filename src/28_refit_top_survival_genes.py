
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

EXPRESSION_FILE = (
    TABLE_DIR / "rna_log2_tpm_survival_filtered.csv"
)

SURVIVAL_FILE = (
    TABLE_DIR / "survival_expression_matched.csv"
)

SCREENING_FILE = (
    TABLE_DIR / "cox_gene_screening_results.csv"
)

OUTPUT_FILE = (
    TABLE_DIR / "top50_gene_cox_results.csv"
)

SUMMARY_FILE = (
    TABLE_DIR / "top50_gene_cox_summary.csv"
)

TOP_N = 50
PENALIZER = 1e-5


# ============================================================
# LOAD DATA
# ============================================================

def load_data():

    expression = pd.read_csv(
        EXPRESSION_FILE,
        index_col=0
    )

    survival = pd.read_csv(
        SURVIVAL_FILE
    )

    screening = pd.read_csv(
        SCREENING_FILE
    )

    required_survival = [
        "patient_id",
        "OS_time_days",
        "OS_event"
    ]

    for col in required_survival:
        if col not in survival.columns:
            raise ValueError(
                f"Missing survival column: {col}"
            )

    if expression.index.duplicated().any():
        raise ValueError("Duplicate gene IDs.")

    if expression.columns.duplicated().any():
        raise ValueError("Duplicate patient IDs.")

    survival["patient_id"] = (
        survival["patient_id"].astype(str)
    )

    expression.columns = (
        expression.columns.astype(str)
    )

    if survival["patient_id"].duplicated().any():
        raise ValueError("Duplicate survival patient IDs.")

    if set(expression.columns) != set(
        survival["patient_id"]
    ):
        raise ValueError(
            "Expression and survival patient sets differ."
        )

    survival = (
        survival.set_index("patient_id")
        .loc[expression.columns]
        .reset_index()
    )

    survival["OS_time_days"] = pd.to_numeric(
        survival["OS_time_days"],
        errors="raise"
    )

    survival["OS_event"] = pd.to_numeric(
        survival["OS_event"],
        errors="raise"
    ).astype(int)

    if not np.isfinite(
        survival["OS_time_days"]
    ).all():
        raise ValueError("Invalid survival times.")

    if (survival["OS_time_days"] < 0).any():
        raise ValueError("Negative survival times.")

    if not survival["OS_event"].isin([0, 1]).all():
        raise ValueError("Invalid event indicators.")

    return expression, survival, screening


# ============================================================
# SELECT TOP GENES
# ============================================================

def select_top_genes(expression, screening):

    screening = screening.dropna(
        subset=["FDR_BH", "p_value"]
    ).copy()

    screening = screening.sort_values(
        ["FDR_BH", "p_value"]
    )

    available_genes = set(expression.index)

    screening = screening[
        screening["gene_id"].isin(available_genes)
    ]

    top = screening.head(TOP_N).copy()

    if len(top) == 0:
        raise ValueError("No eligible genes selected.")

    return top


# ============================================================
# FIT UNIVARIABLE COX MODELS
# ============================================================

def fit_gene_models(expression, survival, top_genes):

    results = []

    for rank, (_, row) in enumerate(
        top_genes.iterrows(),
        start=1
    ):

        gene = row["gene_id"]

        values = expression.loc[
            gene
        ].to_numpy(dtype=float)

        mean = values.mean()
        sd = values.std(ddof=1)

        if not np.isfinite(sd) or sd <= 0:
            continue

        # HR will represent a one-SD increase in expression.
        z_values = (values - mean) / sd

        model_data = pd.DataFrame({
            "OS_time_days": survival[
                "OS_time_days"
            ].to_numpy(dtype=float),

            "OS_event": survival[
                "OS_event"
            ].to_numpy(dtype=int),

            "gene_z": z_values
        })

        try:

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

            summary = cph.summary.loc["gene_z"]

            results.append({
                "screening_rank": rank,
                "gene_id": gene,
                "screening_p_value": row["p_value"],
                "screening_FDR": row["FDR_BH"],
                "n_patients": len(model_data),
                "n_events": int(
                    model_data["OS_event"].sum()
                ),
                "expression_mean_log2TPM": mean,
                "expression_SD_log2TPM": sd,
                "HR_per_1SD": summary["exp(coef)"],
                "HR_CI_lower": summary["exp(coef) lower 95%"],
                "HR_CI_upper": summary["exp(coef) upper 95%"],
                "cox_p_value": summary["p"],
                "concordance_index": cph.concordance_index_,
                "partial_AIC": cph.AIC_partial_,
                "status": "success"
            })

        except (
            ConvergenceError,
            ValueError,
            ZeroDivisionError,
            np.linalg.LinAlgError
        ) as exc:

            results.append({
                "screening_rank": rank,
                "gene_id": gene,
                "screening_p_value": row["p_value"],
                "screening_FDR": row["FDR_BH"],
                "n_patients": len(model_data),
                "n_events": int(
                    model_data["OS_event"].sum()
                ),
                "status": f"failed: {str(exc)[:150]}"
            })

        print(
            f"Processed {rank}/{len(top_genes)}: {gene}"
        )

    return pd.DataFrame(results)


# ============================================================
# MAIN
# ============================================================

def main():

    print("\n========== TOP GENE COX REFITTING ==========")

    expression, survival, screening = load_data()

    top_genes = select_top_genes(
        expression,
        screening
    )

    print(
        f"Selected genes: {len(top_genes)}"
    )

    print(
        f"Patients: {len(survival)}"
    )

    print(
        f"Deaths: {survival['OS_event'].sum()}"
    )

    results = fit_gene_models(
        expression,
        survival,
        top_genes
    )

    if results.empty:
        raise ValueError("No models were fitted.")

    successful = (
        results["status"] == "success"
    )

    results["cox_FDR_BH"] = np.nan

    if successful.any():

        results.loc[
            successful,
            "cox_FDR_BH"
        ] = multipletests(
            results.loc[
                successful,
                "cox_p_value"
            ],
            method="fdr_bh"
        )[1]

    results.to_csv(
        OUTPUT_FILE,
        index=False
    )

    summary = pd.DataFrame([{
        "selected_genes": len(top_genes),
        "successful_models": int(successful.sum()),
        "failed_models": int((~successful).sum()),
        "genes_cox_FDR_below_0_05": int(
            (
                results.loc[
                    successful,
                    "cox_FDR_BH"
                ] < 0.05
            ).sum()
        ),
        "patients": len(survival),
        "deaths": int(survival["OS_event"].sum()),
        "censored": int(
            (survival["OS_event"] == 0).sum()
        ),
        "zero_day_records": int(
            (survival["OS_time_days"] == 0).sum()
        )
    }])

    summary.to_csv(
        SUMMARY_FILE,
        index=False
    )

    print("\n========== MODEL SUMMARY ==========")

    print(
        summary.to_string(index=False)
    )

    print("\nTop fitted Cox results:")

    display_columns = [
        "screening_rank",
        "gene_id",
        "HR_per_1SD",
        "HR_CI_lower",
        "HR_CI_upper",
        "cox_p_value",
        "cox_FDR_BH",
        "status"
    ]

    print(
        results[
            display_columns
        ].head(20).to_string(index=False)
    )

    print("\nSaved:")
    print(OUTPUT_FILE)
    print(SUMMARY_FILE)

    print("\nSTATUS: SUCCESS")
    print("============================================")


if __name__ == "__main__":
    main()
