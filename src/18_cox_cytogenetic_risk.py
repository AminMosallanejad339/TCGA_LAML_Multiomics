
from pathlib import Path
import warnings

import pandas as pd
from lifelines import CoxPHFitter
from lifelines.statistics import proportional_hazard_test


ROOT = Path(__file__).resolve().parents[1]
TABLE_DIR = ROOT / "results" / "tables"

INPUT_FILE = TABLE_DIR / "survival_endpoint_final.csv"

COX_RESULTS_FILE = TABLE_DIR / "cox_cytogenetic_risk_results.csv"
PH_FILE = TABLE_DIR / "cox_cytogenetic_risk_ph_test.csv"
MODEL_SUMMARY_FILE = TABLE_DIR / "cox_cytogenetic_risk_model_summary.csv"


RISK_COLUMN = (
    "acute_myeloid_leukemia_calgb_cytogenetics_risk_category"
)


def prepare_data(df):
    required = [
        "bcr_patient_barcode",
        "OS_time_days",
        "OS_event",
        RISK_COLUMN,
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

    df[RISK_COLUMN] = (
        df[RISK_COLUMN].astype("string").str.strip()
    )

    df = df.dropna(
        subset=["OS_time_days", "OS_event", RISK_COLUMN]
    ).copy()

    groups = ["Favorable", "Intermediate/Normal", "Poor"]
    df = df[df[RISK_COLUMN].isin(groups)].copy()

    if not df["OS_event"].isin([0, 1]).all():
        raise ValueError("OS_event must contain only 0 and 1.")

    if (df["OS_time_days"] < 0).any():
        raise ValueError("Negative survival times detected.")

    if "Favorable" not in set(df[RISK_COLUMN]):
        raise ValueError("Reference group Favorable is missing.")

    if df[RISK_COLUMN].nunique() < 2:
        raise ValueError("At least two risk groups are required.")

    return df


def main():
    if not INPUT_FILE.exists():
        raise FileNotFoundError(INPUT_FILE)

    df = pd.read_csv(INPUT_FILE)
    df = prepare_data(df)

    # Favorable is the reference group.
    model_df = pd.DataFrame({
        "OS_time_days": df["OS_time_days"],
        "OS_event": df["OS_event"].astype(int),
        "Intermediate_Normal": (
            df[RISK_COLUMN] == "Intermediate/Normal"
        ).astype(int),
        "Poor": (
            df[RISK_COLUMN] == "Poor"
        ).astype(int),
    })

    print("\n========== COX PROPORTIONAL HAZARDS ==========")
    print(f"Patients: {len(model_df)}")
    print(f"Death events: {int(model_df['OS_event'].sum())}")
    print(
        "Zero-day records:",
        int((model_df["OS_time_days"] == 0).sum())
    )
    print("Reference group: Favorable")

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
            print(f"- {warning.message}")

    # Extract hazard ratios and confidence intervals.
    results = cph.summary.reset_index()
    results = results.rename(columns={
        "covariate": "risk_group_comparison",
        "exp(coef)": "hazard_ratio",
        "exp(coef) lower 95%": "HR_ci_lower_95",
        "exp(coef) upper 95%": "HR_ci_upper_95",
        "p": "p_value",
    })

    keep_columns = [
        "risk_group_comparison",
        "coef",
        "hazard_ratio",
        "HR_ci_lower_95",
        "HR_ci_upper_95",
        "se(coef)",
        "p_value",
    ]

    results[keep_columns].to_csv(
        COX_RESULTS_FILE, index=False
    )

    # Test proportional hazards assumption.
    ph_test = proportional_hazard_test(
        cph,
        model_df,
        time_transform="rank",
    )

    ph_results = ph_test.summary.reset_index()
    ph_results = ph_results.rename(columns={
        "index": "covariate",
        "p": "p_value",
    })
    ph_results.to_csv(PH_FILE, index=False)

    model_summary = pd.DataFrame([{
        "patients": len(model_df),
        "death_events": int(model_df["OS_event"].sum()),
        "censored": int((model_df["OS_event"] == 0).sum()),
        "zero_day_records": int(
            (model_df["OS_time_days"] == 0).sum()
        ),
        "concordance_index": cph.concordance_index_,
        "partial_AIC": cph.AIC_partial_,
        "reference_group": "Favorable",
    }])

    model_summary.to_csv(MODEL_SUMMARY_FILE, index=False)

    print("\nCox model results:")
    print(results[keep_columns].to_string(index=False))

    print("\nProportional hazards test:")
    print(ph_results.to_string(index=False))

    print("\nModel summary:")
    print(model_summary.to_string(index=False))

    print("\nSaved:")
    print(COX_RESULTS_FILE)
    print(PH_FILE)
    print(MODEL_SUMMARY_FILE)
    print("==============================================")


if __name__ == "__main__":
    main()
