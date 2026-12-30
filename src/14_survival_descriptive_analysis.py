
from pathlib import Path

import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns


ROOT = Path(__file__).resolve().parents[1]
TABLE_DIR = ROOT / "results" / "tables"
FIGURE_DIR = ROOT / "results" / "figures"

INPUT_FILE = TABLE_DIR / "survival_endpoint_final.csv"

SUMMARY_FILE = TABLE_DIR / "survival_descriptive_summary.csv"
EVENT_FILE = TABLE_DIR / "survival_event_summary.csv"

FIGURE_DIR.mkdir(parents=True, exist_ok=True)


def main():
    if not INPUT_FILE.exists():
        raise FileNotFoundError(INPUT_FILE)

    df = pd.read_csv(INPUT_FILE)

    required = ["OS_time_days", "OS_event", "vital_status"]
    missing = [c for c in required if c not in df.columns]

    if missing:
        raise ValueError(f"Missing columns: {missing}")

    df["OS_time_days"] = pd.to_numeric(
        df["OS_time_days"], errors="coerce"
    )
    df["OS_event"] = pd.to_numeric(
        df["OS_event"], errors="coerce"
    )

    df = df.dropna(subset=["OS_time_days", "OS_event"]).copy()

    if not df["OS_event"].isin([0, 1]).all():
        raise ValueError("OS_event must contain only 0 and 1.")

    if (df["OS_time_days"] < 0).any():
        raise ValueError("Negative survival times detected.")

    # Overall descriptive statistics
    overall = df["OS_time_days"].describe()

    summary = pd.DataFrame({
        "metric": [
            "total_patients",
            "death_events",
            "censored_patients",
            "mean_OS_days",
            "std_OS_days",
            "median_OS_days",
            "minimum_OS_days",
            "q25_OS_days",
            "q75_OS_days",
            "maximum_OS_days",
            "zero_day_records",
        ],
        "value": [
            len(df),
            int(df["OS_event"].sum()),
            int((df["OS_event"] == 0).sum()),
            overall["mean"],
            overall["std"],
            overall["50%"],
            overall["min"],
            overall["25%"],
            overall["75%"],
            overall["max"],
            int((df["OS_time_days"] == 0).sum()),
        ],
    })

    summary.to_csv(SUMMARY_FILE, index=False)

    # Event-specific summary
    event_summary = (
        df.groupby("OS_event")["OS_time_days"]
        .agg(["count", "mean", "std", "median", "min", "max"])
        .reset_index()
    )

    event_summary["group"] = event_summary["OS_event"].map({
        0: "Censored / Alive",
        1: "Death event"
    })

    event_summary.to_csv(EVENT_FILE, index=False)

    # Figure 1: Overall survival time distribution
    plt.figure(figsize=(9, 5))
    sns.histplot(
        data=df,
        x="OS_time_days",
        bins=25,
        kde=True
    )
    plt.title("Distribution of Overall Survival Time")
    plt.xlabel("Overall survival time (days)")
    plt.ylabel("Number of patients")
    plt.tight_layout()
    plt.savefig(
        FIGURE_DIR / "survival_time_distribution.png",
        dpi=300
    )
    plt.close()

    # Figure 2: Survival time by event status
    plt.figure(figsize=(8, 5))
    sns.boxplot(
        data=df,
        x="OS_event",
        y="OS_time_days"
    )
    plt.xticks(
        [0, 1],
        ["Censored / Alive", "Death event"]
    )
    plt.title("Observed Survival Time by Event Status")
    plt.xlabel("Outcome group")
    plt.ylabel("Time (days)")
    plt.tight_layout()
    plt.savefig(
        FIGURE_DIR / "survival_time_by_event.png",
        dpi=300
    )
    plt.close()

    print("\n========== SURVIVAL DESCRIPTIVE ANALYSIS ==========")
    print(f"Patients: {len(df)}")
    print(f"Death events: {int(df['OS_event'].sum())}")
    print(f"Censored: {int((df['OS_event'] == 0).sum())}")
    print(f"Zero-day records: {int((df['OS_time_days'] == 0).sum())}")

    print("\nOverall OS time statistics:")
    print(overall)

    print("\nEvent-specific summary:")
    print(event_summary.to_string(index=False))

    print("\nSaved:")
    print(SUMMARY_FILE)
    print(EVENT_FILE)
    print(FIGURE_DIR / "survival_time_distribution.png")
    print(FIGURE_DIR / "survival_time_by_event.png")
    print("===================================================")


if __name__ == "__main__":
    main()
