
from pathlib import Path
import warnings

import pandas as pd
from lifelines import CoxPHFitter
from lifelines.statistics import proportional_hazard_test


# ============================================================
# PATHS AND CONFIGURATION
# ============================================================

ROOT = Path(__file__).resolve().parents[1]
TABLE_DIR = ROOT / "results" / "tables"

INPUT_FILE = TABLE_DIR / "survival_endpoint_final.csv"

RISK_COLUMN = (
    "acute_myeloid_leukemia_calgb_cytogenetics_risk_category"
)

AGE_COLUMN = "age_at_initial_pathologic_diagnosis"

RESULT_FILE = TABLE_DIR / "adjusted_cox_sensitivity_results.csv"
PH_FILE = TABLE_DIR / "adjusted_cox_sensitivity_ph_test.csv"
MODEL_FILE = TABLE_DIR / "adjusted_cox_sensitivity_model_summary.csv"


# ============================================================
# DATA PREPARATION
# ============================================================

def prepare_data():

    if not INPUT_FILE.exists():
        raise FileNotFoundError(INPUT_FILE)

    df = pd.read_csv(INPUT_FILE)

    required = [
        "OS_time_days",
        "OS_event",
        RISK_COLUMN,
        AGE_COLUMN,
    ]

    missing = [c for c in required if c not in df.columns]

    if missing:
        raise ValueError(f"Missing columns: {missing}")

    for col in ["OS_time_days", "OS_event", AGE_COLUMN]:
        df[col] = pd.to_numeric(df[col], errors="coerce")

    df[RISK_COLUMN] = (
        df[RISK_COLUMN].astype("string").str.strip()
    )

    df = df.dropna(subset=required).copy()

    groups = [
        "Favorable",
        "Intermediate/Normal",
        "Poor",
    ]

    df = df[df[RISK_COLUMN].isin(groups)].copy()

    if (df["OS_time_days"] < 0).any():
        raise ValueError("Negative survival times detected.")

    if (df[AGE_COLUMN] <= 0).any():
        raise ValueError("Invalid age values detected.")

    if not df["OS_event"].isin([0, 1]).all():
        raise ValueError("OS_event must be binary.")

    if "Favorable" not in set(df[RISK_COLUMN]):
        raise ValueError("Favorable reference group is missing.")

    return df


# ============================================================
# MODEL DATA
# ============================================================

def build_model_data(df):

    model_df = pd.DataFrame({
        "OS_time_days": df["OS_time_days"].astype(float),
        "OS_event": df["OS_event"].astype(int),

        "Intermediate_Normal": (
            df[RISK_COLUMN] == "Intermediate/Normal"
        ).astype(int),

        "Poor": (
            df[RISK_COLUMN] == "Poor"
        ).astype(int),

        "Age_per_10_years": (
            df[AGE_COLUMN].astype(float) / 10.0
        ),
    })

    return model_df


# ============================================================
# COX MODEL
# ============================================================

def fit_cox_model(model_df, label):

    cph = CoxPHFitter()

    with warnings.catch_warnings(record=True) as caught:

        warnings.simplefilter("always")

        cph.fit(
            model_df,
            duration_col="OS_time_days",
            event_col="OS_event",
        )

    if caught:

        print("\nModel warnings:")

        for warning in caught:
            print("-", warning.message)

    # Extract model results.
    summary = cph.summary.reset_index()

    # Robustly rename the first column.
    summary = summary.rename(
        columns={summary.columns[0]: "variable"}
    )

    results = []

    for _, row in summary.iterrows():

        results.append({
            "analysis": label,
            "variable": row["variable"],
            "coef": row["coef"],
            "hazard_ratio": row["exp(coef)"],
            "HR_ci_lower_95": row["exp(coef) lower 95%"],
            "HR_ci_upper_95": row["exp(coef) upper 95%"],
            "standard_error": row["se(coef)"],
            "p_value": row["p"],
        })

    return cph, results


# ============================================================
# PROPORTIONAL HAZARDS TEST
# ============================================================

def run_ph_test(cph, model_df, label):

    ph_test = proportional_hazard_test(
        cph,
        model_df,
        time_transform="rank",
    )

    ph_summary = ph_test.summary.reset_index()

    # Robustly rename the first column.
    ph_summary = ph_summary.rename(
        columns={ph_summary.columns[0]: "variable"}
    )

    results = []

    for _, row in ph_summary.iterrows():

        results.append({
            "analysis": label,
            "variable": row["variable"],
            "test_statistic": row["test_statistic"],
            "p_value": row["p"],
        })

    return results


# ============================================================
# MAIN ANALYSIS
# ============================================================

def main():

    df = prepare_data()

    zero_count = int(
        (df["OS_time_days"] == 0).sum()
    )

    datasets = {
        "All records": df.copy(),

        "Excluding zero-day records": (
            df[df["OS_time_days"] > 0].copy()
        ),
    }

    all_cox_results = []
    all_ph_results = []
    all_model_results = []

    print("\n========== ADJUSTED COX SENSITIVITY ==========")

    print(f"Original risk-group cohort: {len(df)}")
    print(f"Zero-day records: {zero_count}")

    # --------------------------------------------------------
    # Run both models
    # --------------------------------------------------------

    for label, subset in datasets.items():

        model_df = build_model_data(subset)

        print(f"\n--- {label} ---")

        print(f"Patients: {len(model_df)}")

        print(
            f"Deaths: {int(model_df['OS_event'].sum())}"
        )

        print(
            "Censored:",
            int((model_df["OS_event"] == 0).sum())
        )

        print(
            "Zero-day records:",
            int((model_df["OS_time_days"] == 0).sum())
        )

        # Fit Cox model.
        cph, cox_results = fit_cox_model(
            model_df,
            label,
        )

        all_cox_results.extend(cox_results)

        # PH assumption test.
        ph_results = run_ph_test(
            cph,
            model_df,
            label,
        )

        all_ph_results.extend(ph_results)

        # Model performance summary.
        all_model_results.append({

            "analysis": label,

            "patients": len(model_df),

            "deaths": int(
                model_df["OS_event"].sum()
            ),

            "censored": int(
                (model_df["OS_event"] == 0).sum()
            ),

            "zero_day_records": int(
                (model_df["OS_time_days"] == 0).sum()
            ),

            "concordance_index": cph.concordance_index_,

            "partial_AIC": cph.AIC_partial_,

            "number_of_covariates": 3,
        })

    # --------------------------------------------------------
    # Save results
    # --------------------------------------------------------

    results_df = pd.DataFrame(all_cox_results)

    ph_df = pd.DataFrame(all_ph_results)

    model_df = pd.DataFrame(all_model_results)

    results_df.to_csv(
        RESULT_FILE,
        index=False,
    )

    ph_df.to_csv(
        PH_FILE,
        index=False,
    )

    model_df.to_csv(
        MODEL_FILE,
        index=False,
    )

    # --------------------------------------------------------
    # Display results
    # --------------------------------------------------------

    print("\n========== ADJUSTED HR COMPARISON ==========")

    print(
        results_df.to_string(index=False)
    )

    print("\n========== PH ASSUMPTION COMPARISON ==========")

    print(
        ph_df.to_string(index=False)
    )

    print("\n========== MODEL PERFORMANCE ==========")

    print(
        model_df.to_string(index=False)
    )

    print("\n========== SAVED FILES ==========")

    print(RESULT_FILE)
    print(PH_FILE)
    print(MODEL_FILE)

    print("\nSTATUS: SUCCESS")

    print("=============================================")


# ============================================================
# ENTRY POINT
# ============================================================

if __name__ == "__main__":
    main()
