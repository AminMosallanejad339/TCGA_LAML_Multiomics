
from pathlib import Path
import warnings

import pandas as pd
from lifelines import CoxPHFitter
from lifelines.statistics import proportional_hazard_test


ROOT = Path(__file__).resolve().parents[1]
TABLE_DIR = ROOT / "results" / "tables"

INPUT_FILE = TABLE_DIR / "survival_endpoint_final.csv"

RISK_COLUMN = (
    "acute_myeloid_leukemia_calgb_cytogenetics_risk_category"
)
AGE_COLUMN = "age_at_initial_pathologic_diagnosis"

RESULT_FILE = TABLE_DIR / "multivariable_cox_results.csv"
PH_FILE = TABLE_DIR / "multivariable_cox_ph_test.csv"
SUMMARY_FILE = TABLE_DIR / "multivariable_cox_model_summary.csv"


def main():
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

    df["OS_time_days"] = pd.to_numeric(
        df["OS_time_days"], errors="coerce"
    )
    df["OS_event"] = pd.to_numeric(
        df["OS_event"], errors="coerce"
    )
    df[AGE_COLUMN] = pd.to_numeric(
        df[AGE_COLUMN], errors="coerce"
    )
    df[RISK_COLUMN] = df[RISK_COLUMN].astype("string").str.strip()

    groups = ["Favorable", "Intermediate/Normal", "Poor"]

    df = df.dropna(subset=required).copy()
    df = df[df[RISK_COLUMN].isin(groups)].copy()

    if (df["OS_time_days"] < 0).any():
        raise ValueError("Negative survival times detected.")

    if not df["OS_event"].isin([0, 1]).all():
        raise ValueError("OS_event must be binary.")

    if (df[AGE_COLUMN] <= 0).any():
        raise ValueError("Invalid age values detected.")

    # Age effect is reported per 10-year increase.
    model_df = pd.DataFrame({
        "OS_time_days": df["OS_time_days"],
        "OS_event": df["OS_event"].astype(int),
        "Intermediate_Normal": (
            df[RISK_COLUMN] == "Intermediate/Normal"
        ).astype(int),
        "Poor": (
            df[RISK_COLUMN] == "Poor"
        ).astype(int),
        "Age_per_10_years": df[AGE_COLUMN] / 10.0,
    })

    print("\n========== MULTIVARIABLE COX MODEL ==========")
    print(f"Patients: {len(model_df)}")
    print(f"Deaths: {int(model_df['OS_event'].sum())}")
    print(f"Censored: {int((model_df['OS_event'] == 0).sum())}")
    print(
        "Zero-day records:",
        int((model_df["OS_time_days"] == 0).sum())
    )
    print("Reference risk group: Favorable")
    print("Age scale: Per 10-year increase")

    cph = CoxPHFitter()

    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        cph.fit(
            model_df,
            duration_col="OS_time_days",
            event_col="OS_event",
        )

    if caught:
        print("\nWarnings:")
        for warning in caught:
            print("-", warning.message)

    summary = cph.summary.reset_index()
    summary = summary.rename(columns={
        "covariate": "variable",
        "exp(coef)": "hazard_ratio",
        "exp(coef) lower 95%": "HR_ci_lower_95",
        "exp(coef) upper 95%": "HR_ci_upper_95",
        "p": "p_value",
    })

    columns = [
        "variable",
        "coef",
        "hazard_ratio",
        "HR_ci_lower_95",
        "HR_ci_upper_95",
        "se(coef)",
        "p_value",
    ]

    summary[columns].to_csv(RESULT_FILE, index=False)

    # Proportional hazards assumption test.
    ph_test = proportional_hazard_test(
        cph,
        model_df,
        time_transform="rank",
    )

    ph_summary = ph_test.summary.reset_index()
    ph_summary = ph_summary.rename(columns={
        "index": "variable",
        "p": "p_value",
    })
    ph_summary.to_csv(PH_FILE, index=False)

    model_summary = pd.DataFrame([{
        "patients": len(model_df),
        "deaths": int(model_df["OS_event"].sum()),
        "censored": int((model_df["OS_event"] == 0).sum()),
        "zero_day_records": int(
            (model_df["OS_time_days"] == 0).sum()
        ),
        "concordance_index": cph.concordance_index_,
        "partial_AIC": cph.AIC_partial_,
        "number_of_covariates": 3,
    }])

    model_summary.to_csv(SUMMARY_FILE, index=False)

    print("\nAdjusted hazard ratios:")
    print(summary[columns].to_string(index=False))

    print("\nProportional hazards test:")
    print(ph_summary.to_string(index=False))

    print("\nModel summary:")
    print(model_summary.to_string(index=False))

    print("\nSaved:")
    print(RESULT_FILE)
    print(PH_FILE)
    print(SUMMARY_FILE)
    print("=============================================")


if __name__ == "__main__":
    main()
