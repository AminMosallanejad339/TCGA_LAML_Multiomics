
from pathlib import Path

import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
INPUT_FILE = (
    ROOT / "results" / "tables" / "survival_endpoint_final.csv"
)
OUTPUT_DIR = ROOT / "results" / "tables"

RISK_COLUMN = (
    "acute_myeloid_leukemia_calgb_cytogenetics_risk_category"
)

SUMMARY_FILE = OUTPUT_DIR / "cytogenetic_risk_summary.csv"
DETAIL_FILE = OUTPUT_DIR / "cytogenetic_risk_patient_data.csv"


def main():
    if not INPUT_FILE.exists():
        raise FileNotFoundError(INPUT_FILE)

    df = pd.read_csv(INPUT_FILE)

    required = [
        "bcr_patient_barcode",
        "vital_status",
        "OS_time_days",
        "OS_event",
        RISK_COLUMN,
    ]

    missing = [c for c in required if c not in df.columns]
    if missing:
        raise ValueError(
            f"Missing required columns: {missing}\n"
            f"Available columns: {df.columns.tolist()}"
        )

    df[RISK_COLUMN] = (
        df[RISK_COLUMN]
        .astype("string")
        .str.strip()
        .replace("", pd.NA)
    )

    df["OS_event"] = pd.to_numeric(
        df["OS_event"], errors="coerce"
    )

    df["OS_time_days"] = pd.to_numeric(
        df["OS_time_days"], errors="coerce"
    )

    # Keep a patient-level inspection table.
    detail = df[
        [
            "bcr_patient_barcode",
            "vital_status",
            RISK_COLUMN,
            "OS_time_days",
            "OS_event",
        ]
    ].copy()

    detail.to_csv(DETAIL_FILE, index=False)

    # Count patients and events in each recorded risk category.
    summary = (
        df.groupby(RISK_COLUMN, dropna=False)
        .agg(
            patients=("bcr_patient_barcode", "nunique"),
            death_events=("OS_event", "sum"),
            censored=("OS_event", lambda x: (x == 0).sum()),
            median_observed_time_days=("OS_time_days", "median"),
        )
        .reset_index()
    )

    summary["death_events"] = summary["death_events"].astype(int)
    summary["censored"] = summary["censored"].astype(int)

    summary["event_percent"] = (
        summary["death_events"] / summary["patients"] * 100
    ).round(1)

    summary.to_csv(SUMMARY_FILE, index=False)

    print("\n========== CYTOGENETIC RISK QC ==========")
    print(f"Total patients: {len(df)}")
    print(
        "Patients with risk category:",
        int(df[RISK_COLUMN].notna().sum())
    )
    print(
        "Patients missing risk category:",
        int(df[RISK_COLUMN].isna().sum())
    )

    print("\nRisk category distribution:")
    print(
        df[RISK_COLUMN]
        .value_counts(dropna=False)
        .to_string()
    )

    print("\nRisk group survival summary:")
    print(summary.to_string(index=False))

    print("\nSaved:")
    print(SUMMARY_FILE)
    print(DETAIL_FILE)
    print("=========================================")


if __name__ == "__main__":
    main()
