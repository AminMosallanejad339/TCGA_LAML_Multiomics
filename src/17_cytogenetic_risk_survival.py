
from pathlib import Path

import pandas as pd
import matplotlib.pyplot as plt

from lifelines import KaplanMeierFitter
from lifelines.statistics import multivariate_logrank_test


ROOT = Path(__file__).resolve().parents[1]
TABLE_DIR = ROOT / "results" / "tables"
FIGURE_DIR = ROOT / "results" / "figures"

INPUT_FILE = TABLE_DIR / "survival_endpoint_final.csv"

RISK_COLUMN = (
    "acute_myeloid_leukemia_calgb_cytogenetics_risk_category"
)

SUMMARY_FILE = TABLE_DIR / "cytogenetic_risk_km_summary.csv"
LOGRANK_FILE = TABLE_DIR / "cytogenetic_risk_logrank.csv"
RISK_TABLE_FILE = TABLE_DIR / "cytogenetic_risk_number_at_risk.csv"

FIGURE_FILE = FIGURE_DIR / "kaplan_meier_by_cytogenetic_risk.png"

FIGURE_DIR.mkdir(parents=True, exist_ok=True)


def main():
    if not INPUT_FILE.exists():
        raise FileNotFoundError(INPUT_FILE)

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

    df[RISK_COLUMN] = (
        df[RISK_COLUMN]
        .astype("string")
        .str.strip()
    )

    df = df.dropna(
        subset=["OS_time_days", "OS_event", RISK_COLUMN]
    ).copy()

    groups = [
        "Favorable",
        "Intermediate/Normal",
        "Poor",
    ]

    df = df[df[RISK_COLUMN].isin(groups)].copy()

    if df.empty:
        raise ValueError("No patients available for risk comparison.")

    if not df["OS_event"].isin([0, 1]).all():
        raise ValueError("OS_event must contain only 0 and 1.")

    if (df["OS_time_days"] < 0).any():
        raise ValueError("Negative survival times detected.")

    kmf = KaplanMeierFitter()

    summary_rows = []
    at_risk_rows = []

    plt.figure(figsize=(10, 7))

    for group in groups:
        group_df = df[df[RISK_COLUMN] == group]

        if group_df.empty:
            continue

        kmf.fit(
            durations=group_df["OS_time_days"],
            event_observed=group_df["OS_event"],
            label=group,
        )

        median_days = float(kmf.median_survival_time_)

        summary_rows.append({
            "risk_group": group,
            "patients": len(group_df),
            "death_events": int(group_df["OS_event"].sum()),
            "censored": int((group_df["OS_event"] == 0).sum()),
            "median_OS_days": median_days,
            "median_OS_months": median_days / 30.4375,
        })

        kmf.plot_survival_function(
            ci_show=True,
            show_censors=True,
        )

        for time_days in [0, 182.625, 365.25, 730.5]:
            at_risk = int(
                (group_df["OS_time_days"] >= time_days).sum()
            )

            at_risk_rows.append({
                "risk_group": group,
                "time_days": time_days,
                "patients_at_risk": at_risk,
            })

    plt.title("Overall Survival by Cytogenetic Risk")
    plt.xlabel("Time (days)")
    plt.ylabel("Estimated survival probability")
    plt.ylim(0, 1.02)
    plt.grid(alpha=0.25)
    plt.legend(title="Cytogenetic risk")
    plt.tight_layout()
    plt.savefig(FIGURE_FILE, dpi=300)
    plt.close()

    summary = pd.DataFrame(summary_rows)
    summary.to_csv(SUMMARY_FILE, index=False)

    at_risk_table = pd.DataFrame(at_risk_rows)
    at_risk_table.to_csv(RISK_TABLE_FILE, index=False)

    # Overall comparison across the three groups
    logrank_result = multivariate_logrank_test(
        event_durations=df["OS_time_days"],
        groups=df[RISK_COLUMN],
        event_observed=df["OS_event"],
    )

    logrank_df = pd.DataFrame([{
        "test": "Multivariate log-rank",
        "test_statistic": float(logrank_result.test_statistic),
        "degrees_of_freedom": len(groups) - 1,
        "p_value": float(logrank_result.p_value),
        "patients": len(df),
    }])

    logrank_df.to_csv(LOGRANK_FILE, index=False)

    print("\n========== CYTOGENETIC RISK SURVIVAL ==========")
    print(f"Patients analyzed: {len(df)}")

    print("\nGroup summary:")
    print(summary.to_string(index=False))

    print("\nOverall log-rank test:")
    print(logrank_df.to_string(index=False))

    print("\nNumber at risk (approximate from observed times):")
    print(at_risk_table.to_string(index=False))

    print("\nSaved:")
    print(SUMMARY_FILE)
    print(LOGRANK_FILE)
    print(RISK_TABLE_FILE)
    print(FIGURE_FILE)
    print("===============================================")


if __name__ == "__main__":
    main()
