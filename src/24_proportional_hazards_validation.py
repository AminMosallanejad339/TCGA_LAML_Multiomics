
from pathlib import Path
import warnings

import pandas as pd
import numpy as np

from lifelines import CoxPHFitter
from lifelines.statistics import proportional_hazard_test


# ============================================================
# CONFIGURATION
# ============================================================

ROOT = Path(__file__).resolve().parents[1]

TABLE_DIR = ROOT / "results" / "tables"

INPUT_FILE = TABLE_DIR / "survival_endpoint_final.csv"

RISK_COLUMN = (
    "acute_myeloid_leukemia_calgb_cytogenetics_risk_category"
)

AGE_COLUMN = "age_at_initial_pathologic_diagnosis"

TIME_COLUMN = "OS_time_days"
EVENT_COLUMN = "OS_event"

PH_OUTPUT = TABLE_DIR / "proportional_hazards_test_results.csv"
MODEL_OUTPUT = TABLE_DIR / "ph_validation_model_summary.csv"
COEF_OUTPUT = TABLE_DIR / "ph_validation_cox_coefficients.csv"


# ============================================================
# DATA PREPARATION
# ============================================================

def load_data():

    if not INPUT_FILE.exists():
        raise FileNotFoundError(INPUT_FILE)

    df = pd.read_csv(INPUT_FILE)

    required = [
        TIME_COLUMN,
        EVENT_COLUMN,
        RISK_COLUMN,
        AGE_COLUMN,
    ]

    missing = [
        col for col in required
        if col not in df.columns
    ]

    if missing:
        raise ValueError(
            f"Missing required columns: {missing}"
        )

    for col in [TIME_COLUMN, EVENT_COLUMN, AGE_COLUMN]:
        df[col] = pd.to_numeric(
            df[col],
            errors="coerce",
        )

    df[RISK_COLUMN] = (
        df[RISK_COLUMN]
        .astype("string")
        .str.strip()
    )

    df = df.dropna(subset=required).copy()

    allowed_groups = [
        "Favorable",
        "Intermediate/Normal",
        "Poor",
    ]

    df = df[
        df[RISK_COLUMN].isin(allowed_groups)
    ].copy()

    if len(df) == 0:
        raise ValueError("No eligible patients.")

    if (df[TIME_COLUMN] < 0).any():
        raise ValueError("Negative survival times detected.")

    if (df[AGE_COLUMN] <= 0).any():
        raise ValueError("Invalid age values detected.")

    if not df[EVENT_COLUMN].isin([0, 1]).all():
        raise ValueError("OS_event must be binary.")

    if df[RISK_COLUMN].nunique() != 3:
        raise ValueError("All three risk groups are required.")

    df[EVENT_COLUMN] = df[EVENT_COLUMN].astype(int)

    return df


# ============================================================
# COX MODEL DATA
# ============================================================

def build_model_data(df):

    model_df = pd.DataFrame(index=df.index)

    model_df[TIME_COLUMN] = (
        df[TIME_COLUMN].astype(float)
    )

    model_df[EVENT_COLUMN] = (
        df[EVENT_COLUMN].astype(int)
    )

    # Favorable is the reference category.
    model_df["Intermediate_Normal"] = (
        df[RISK_COLUMN] == "Intermediate/Normal"
    ).astype(int)

    model_df["Poor"] = (
        df[RISK_COLUMN] == "Poor"
    ).astype(int)

    model_df["Age_per_10_years"] = (
        df[AGE_COLUMN].astype(float) / 10.0
    )

    return model_df


# ============================================================
# FIT COX MODEL
# ============================================================

def fit_cox_model(model_df):

    cph = CoxPHFitter()

    with warnings.catch_warnings(record=True) as caught:

        warnings.simplefilter("always")

        cph.fit(
            model_df,
            duration_col=TIME_COLUMN,
            event_col=EVENT_COLUMN,
        )

    for warning in caught:
        print("Model warning:", warning.message)

    return cph


# ============================================================
# PROPORTIONAL HAZARDS TEST
# ============================================================

def run_ph_tests(cph, model_df, dataset_label):

    all_results = []

    # Use two transformations to check robustness.
    transformations = [
        "rank",
        "km",
    ]

    for transform in transformations:

        print(
            f"\nRunning PH test: "
            f"{dataset_label} | {transform}"
        )

        test_result = proportional_hazard_test(
            cph,
            model_df,
            time_transform=transform,
        )

        summary = test_result.summary.reset_index()

        summary = summary.rename(
            columns={
                summary.columns[0]: "variable"
            }
        )

        summary["dataset"] = dataset_label
        summary["time_transform"] = transform

        all_results.append(summary)

    return pd.concat(
        all_results,
        ignore_index=True,
    )


# ============================================================
# MODEL SUMMARY
# ============================================================

def summarize_model(cph, model_df, dataset_label):

    return {
        "dataset": dataset_label,
        "patients": len(model_df),
        "deaths": int(model_df[EVENT_COLUMN].sum()),
        "censored": int(
            (model_df[EVENT_COLUMN] == 0).sum()
        ),
        "zero_day_records": int(
            (model_df[TIME_COLUMN] == 0).sum()
        ),
        "log_likelihood": cph.log_likelihood_,
        "partial_AIC": cph.AIC_partial_,
        "concordance_index": cph.concordance_index_,
    }


# ============================================================
# MAIN ANALYSIS
# ============================================================

def main():

    df = load_data()

    print(
        "\n========== PROPORTIONAL HAZARDS VALIDATION =========="
    )

    print(f"Initial eligible patients: {len(df)}")

    print(
        f"Initial deaths: {int(df[EVENT_COLUMN].sum())}"
    )

    print(
        "Initial zero-day records:",
        int((df[TIME_COLUMN] == 0).sum()),
    )

    datasets = {
        "All_records": df.copy(),
        "Excluding_zero_day": df[
            df[TIME_COLUMN] > 0
        ].copy(),
    }

    ph_results = []
    model_summaries = []
    coefficient_results = []

    for dataset_label, dataset in datasets.items():

        print(
            f"\n========== {dataset_label} =========="
        )

        if len(dataset) == 0:
            print("No records available. Skipping.")
            continue

        model_df = build_model_data(dataset)

        print(
            f"Patients: {len(model_df)}"
        )

        print(
            f"Deaths: {int(model_df[EVENT_COLUMN].sum())}"
        )

        print(
            f"Censored: "
            f"{int((model_df[EVENT_COLUMN] == 0).sum())}"
        )

        # Fit adjusted Cox model.
        cph = fit_cox_model(model_df)

        # Save model summary.
        model_summaries.append(
            summarize_model(
                cph,
                model_df,
                dataset_label,
            )
        )

        # Save coefficients.
        coef = cph.summary.reset_index()

        coef = coef.rename(
            columns={
                coef.columns[0]: "variable"
            }
        )

        coef["dataset"] = dataset_label

        coefficient_results.append(coef)

        # Run PH tests.
        current_ph = run_ph_tests(
            cph,
            model_df,
            dataset_label,
        )

        ph_results.append(current_ph)

        print("\nCox model coefficients:")

        print(
            cph.summary[
                [
                    "coef",
                    "exp(coef)",
                    "exp(coef) lower 95%",
                    "exp(coef) upper 95%",
                    "p",
                ]
            ].to_string()
        )

        print("\nPH test results:")

        print(
            current_ph[
                [
                    "variable",
                    "time_transform",
                    "test_statistic",
                    "p",
                ]
            ].to_string(index=False)
        )

    # --------------------------------------------------------
    # COMBINE RESULTS
    # --------------------------------------------------------

    ph_df = pd.concat(
        ph_results,
        ignore_index=True,
    )

    model_df = pd.DataFrame(
        model_summaries
    )

    coef_df = pd.concat(
        coefficient_results,
        ignore_index=True,
    )

    # --------------------------------------------------------
    # INTERPRETATION LABELS
    # --------------------------------------------------------

    ph_df["interpretation_at_0.05"] = np.where(
        ph_df["p"] < 0.05,
        "Potential PH violation",
        "No significant evidence of PH violation",
    )

    # --------------------------------------------------------
    # SAVE RESULTS
    # --------------------------------------------------------

    ph_df.to_csv(
        PH_OUTPUT,
        index=False,
    )

    model_df.to_csv(
        MODEL_OUTPUT,
        index=False,
    )

    coef_df.to_csv(
        COEF_OUTPUT,
        index=False,
    )

    # --------------------------------------------------------
    # FINAL DISPLAY
    # --------------------------------------------------------

    print(
        "\n========== FINAL PH TEST RESULTS =========="
    )

    print(
        ph_df[
            [
                "dataset",
                "variable",
                "time_transform",
                "test_statistic",
                "p",
                "interpretation_at_0.05",
            ]
        ].to_string(index=False)
    )

    print(
        "\n========== MODEL SUMMARY =========="
    )

    print(
        model_df.to_string(index=False)
    )

    print(
        "\n========== OUTPUT FILES =========="
    )

    print(PH_OUTPUT)
    print(MODEL_OUTPUT)
    print(COEF_OUTPUT)

    print(
        "\nSTATUS: SUCCESS"
    )

    print(
        "======================================================"
    )


if __name__ == "__main__":
    main()
