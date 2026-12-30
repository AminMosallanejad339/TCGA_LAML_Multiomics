
from pathlib import Path

import pandas as pd
import matplotlib.pyplot as plt
from lifelines import KaplanMeierFitter


ROOT = Path(__file__).resolve().parents[1]
TABLE_DIR = ROOT / "results" / "tables"
FIGURE_DIR = ROOT / "results" / "figures"

INPUT_FILE = TABLE_DIR / "survival_endpoint_final.csv"

SURVIVAL_TABLE = TABLE_DIR / "kaplan_meier_survival_estimates.csv"
MEDIAN_FILE = TABLE_DIR / "kaplan_meier_median_survival.csv"
FIGURE_FILE = FIGURE_DIR / "kaplan_meier_overall_survival.png"

FIGURE_DIR.mkdir(parents=True, exist_ok=True)


def main():
    if not INPUT_FILE.exists():
        raise FileNotFoundError(INPUT_FILE)

    df = pd.read_csv(INPUT_FILE)

    required = ["OS_time_days", "OS_event"]
    missing = [c for c in required if c not in df.columns]

    if missing:
        raise ValueError(f"Missing columns: {missing}")

    df["OS_time_days"] = pd.to_numeric(
        df["OS_time_days"], errors="coerce"
    )
    df["OS_event"] = pd.to_numeric(
        df["OS_event"], errors="coerce"
    )

    df = df.dropna(subset=required).copy()

    if not df["OS_event"].isin([0, 1]).all():
        raise ValueError("OS_event must contain only 0 and 1.")

    if (df["OS_time_days"] < 0).any():
        raise ValueError("Negative survival times detected.")

    kmf = KaplanMeierFitter()

    kmf.fit(
        durations=df["OS_time_days"],
        event_observed=df["OS_event"],
        label="Overall cohort"
    )

    # Predict survival and obtain confidence intervals
    time_points = {
        "6_months": 182.625,
        "12_months": 365.25,
        "24_months": 730.5,
    }

    estimates = []

    for label, days in time_points.items():
        probability = float(kmf.predict(days))

        # lifelines stores confidence intervals at event times.
        # Use the last estimate at or before the requested time.
        ci = kmf.confidence_interval_
        available_times = ci.index[ci.index <= days]

        if len(available_times) == 0:
            ci_lower = 1.0
            ci_upper = 1.0
        else:
            last_time = available_times[-1]
            ci_lower = float(ci.iloc[
                ci.index.get_loc(last_time), 0
            ])
            ci_upper = float(ci.iloc[
                ci.index.get_loc(last_time), 1
            ])

        estimates.append({
            "time_point": label,
            "time_days": days,
            "survival_probability": probability,
            "ci_lower": ci_lower,
            "ci_upper": ci_upper,
        })

    survival_table = pd.DataFrame(estimates)
    survival_table.to_csv(SURVIVAL_TABLE, index=False)

    median_survival = float(kmf.median_survival_time_)

    median_df = pd.DataFrame([{
        "median_OS_days": median_survival,
        "median_OS_months": median_survival / 30.4375,
        "n_patients": len(df),
        "n_death_events": int(df["OS_event"].sum()),
        "n_censored": int((df["OS_event"] == 0).sum()),
    }])

    median_df.to_csv(MEDIAN_FILE, index=False)

    plt.figure(figsize=(9, 6))

    kmf.plot_survival_function(
        ci_show=True,
        show_censors=True
    )

    plt.title("Kaplan-Meier Overall Survival Curve")
    plt.xlabel("Time (days)")
    plt.ylabel("Estimated survival probability")
    plt.ylim(0, 1.02)
    plt.grid(alpha=0.25)
    plt.tight_layout()

    plt.savefig(FIGURE_FILE, dpi=300)
    plt.close()

    print("\n========== KAPLAN-MEIER ANALYSIS ==========")
    print(f"Patients: {len(df)}")
    print(f"Death events: {int(df['OS_event'].sum())}")
    print(f"Censored: {int((df['OS_event'] == 0).sum())}")

    print("\nMedian overall survival:")
    print(f"{median_survival:.2f} days")
    print(f"{median_survival / 30.4375:.2f} months")

    print("\nSurvival probability estimates:")
    print(survival_table.to_string(index=False))

    print("\nSaved:")
    print(SURVIVAL_TABLE)
    print(MEDIAN_FILE)
    print(FIGURE_FILE)
    print("===========================================")


if __name__ == "__main__":
    main()
