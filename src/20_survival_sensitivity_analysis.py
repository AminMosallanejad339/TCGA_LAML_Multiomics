
from pathlib import Path

import pandas as pd
from lifelines import CoxPHFitter, KaplanMeierFitter
from lifelines.statistics import multivariate_logrank_test


ROOT = Path(__file__).resolve().parents[1]
TABLE_DIR = ROOT / "results" / "tables"

INPUT_FILE = TABLE_DIR / "survival_endpoint_final.csv"

RISK_COLUMN = (
    "acute_myeloid_leukemia_calgb_cytogenetics_risk_category"
)

OUTPUT_FILE = TABLE_DIR / "survival_sensitivity_comparison.csv"


def prepare_data():
    df = pd.read_csv(INPUT_FILE)

    required = [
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
    df[RISK_COLUMN] = df[RISK_COLUMN].astype("string").str.strip()

    df = df.dropna(subset=required).copy()

    groups = ["Favorable", "Intermediate/Normal", "Poor"]
    df = df[df[RISK_COLUMN].isin(groups)].copy()

    if (df["OS_time_days"] < 0).any():
        raise ValueError("Negative survival times detected.")

    return df


def analyze_cox(df, label):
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

    cph = CoxPHFitter()
    cph.fit(
        model_df,
        duration_col="OS_time_days",
        event_col="OS_event",
    )

    output = cph.summary.reset_index()

    for _, row in output.iterrows():
        yield {
            "analysis": label,
            "method": "Cox",
            "comparison": row["covariate"],
            "patients": len(model_df),
            "events": int(model_df["OS_event"].sum()),
            "hazard_ratio": row["exp(coef)"],
            "HR_ci_lower_95": row["exp(coef) lower 95%"],
            "HR_ci_upper_95": row["exp(coef) upper 95%"],
            "p_value": row["p"],
            "test_statistic": None,
        }


def analyze_logrank(df, label):
    result = multivariate_logrank_test(
        df["OS_time_days"],
        df[RISK_COLUMN],
        df["OS_event"],
    )

    yield {
        "analysis": label,
        "method": "Multivariate log-rank",
        "comparison": "All three risk groups",
        "patients": len(df),
        "events": int(df["OS_event"].sum()),
        "hazard_ratio": None,
        "HR_ci_lower_95": None,
        "HR_ci_upper_95": None,
        "p_value": result.p_value,
        "test_statistic": result.test_statistic,
    }


def main():
    df = prepare_data()

    zero_count = int((df["OS_time_days"] == 0).sum())

    datasets = {
        "All records": df.copy(),
        "Excluding zero-day records": (
            df[df["OS_time_days"] > 0].copy()
        ),
    }

    print("\n========== SURVIVAL SENSITIVITY ANALYSIS ==========")
    print(f"Original risk-group cohort: {len(df)}")
    print(f"Zero-day records: {zero_count}")

    results = []

    for label, subset in datasets.items():
        print(f"\n--- {label} ---")
        print(f"Patients: {len(subset)}")
        print(f"Deaths: {int(subset['OS_event'].sum())}")
        print(
            "Censored:",
            int((subset["OS_event"] == 0).sum())
        )

        for group, group_df in subset.groupby(RISK_COLUMN):
            print(
                f"{group}: n={len(group_df)}, "
                f"deaths={int(group_df['OS_event'].sum())}"
            )

        results.extend(analyze_cox(subset, label))
        results.extend(analyze_logrank(subset, label))

    result_df = pd.DataFrame(results)
    result_df.to_csv(OUTPUT_FILE, index=False)

    print("\n========== COMPARISON RESULTS ==========")
    print(result_df.to_string(index=False))

    print("\nSaved:")
    print(OUTPUT_FILE)
    print("==================================================")


if __name__ == "__main__":
    main()
