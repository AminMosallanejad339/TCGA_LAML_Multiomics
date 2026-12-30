
from pathlib import Path

import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
INPUT_FILE = ROOT / "results" / "tables" / "rna_clinical_matched_qc.csv"

OUTPUT_DIR = ROOT / "results" / "tables"
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

FINAL_FILE = OUTPUT_DIR / "survival_endpoint_final.csv"
EXCLUDED_FILE = OUTPUT_DIR / "survival_endpoint_excluded.csv"
SUMMARY_FILE = OUTPUT_DIR / "survival_endpoint_summary.csv"


def main():
    if not INPUT_FILE.exists():
        raise FileNotFoundError(f"Input file not found: {INPUT_FILE}")

    df = pd.read_csv(INPUT_FILE)

    required = [
        "bcr_patient_barcode",
        "vital_status",
        "days_to_death",
        "days_to_last_followup",
    ]

    missing = [col for col in required if col not in df.columns]
    if missing:
        raise ValueError(f"Missing required columns: {missing}")

    df["days_to_death"] = pd.to_numeric(
        df["days_to_death"], errors="coerce"
    )
    df["days_to_last_followup"] = pd.to_numeric(
        df["days_to_last_followup"], errors="coerce"
    )

    df["vital_status"] = (
        df["vital_status"].astype("string").str.strip().str.title()
    )

    # Build OS endpoint without substituting follow-up for missing death time.
    df["OS_time_days"] = np.nan
    df["OS_event"] = np.nan
    df["exclusion_reason"] = ""

    dead = df["vital_status"].eq("Dead")
    alive = df["vital_status"].eq("Alive")

    valid_death = dead & df["days_to_death"].notna() & (
        df["days_to_death"] >= 0
    )
    valid_followup = alive & df["days_to_last_followup"].notna() & (
        df["days_to_last_followup"] >= 0
    )

    df.loc[valid_death, "OS_time_days"] = df.loc[
        valid_death, "days_to_death"
    ]
    df.loc[valid_death, "OS_event"] = 1

    df.loc[valid_followup, "OS_time_days"] = df.loc[
        valid_followup, "days_to_last_followup"
    ]
    df.loc[valid_followup, "OS_event"] = 0

    df.loc[dead & ~valid_death, "exclusion_reason"] = (
        "Dead_without_valid_days_to_death"
    )
    df.loc[alive & ~valid_followup, "exclusion_reason"] = (
        "Alive_without_valid_followup_time"
    )

    unknown = ~(dead | alive)
    df.loc[unknown, "exclusion_reason"] = "Unknown_vital_status"

    # Preserve zero-day records; do not silently change or remove them.
    df["OS_time_zero"] = df["OS_time_days"].eq(0)

    included = df[df["OS_time_days"].notna()].copy()
    excluded = df[df["OS_time_days"].isna()].copy()

    included["OS_event"] = included["OS_event"].astype(int)
    included["OS_time_days"] = included["OS_time_days"].astype(float)

    # Basic integrity checks
    assert included["bcr_patient_barcode"].notna().all()
    assert included["bcr_patient_barcode"].is_unique
    assert included["OS_time_days"].ge(0).all()
    assert included["OS_event"].isin([0, 1]).all()

    included.to_csv(FINAL_FILE, index=False)
    excluded.to_csv(EXCLUDED_FILE, index=False)

    summary = pd.DataFrame(
        {
            "metric": [
                "matched_patients",
                "included_patients",
                "excluded_patients",
                "death_events",
                "censored_patients",
                "zero_day_records",
                "zero_day_death_events",
                "zero_day_censored_records",
                "median_OS_time_days",
                "minimum_OS_time_days",
                "maximum_OS_time_days",
            ],
            "value": [
                len(df),
                len(included),
                len(excluded),
                int(included["OS_event"].sum()),
                int((included["OS_event"] == 0).sum()),
                int(included["OS_time_zero"].sum()),
                int(
                    (
                        included["OS_time_zero"]
                        & included["OS_event"].eq(1)
                    ).sum()
                ),
                int(
                    (
                        included["OS_time_zero"]
                        & included["OS_event"].eq(0)
                    ).sum()
                ),
                included["OS_time_days"].median(),
                included["OS_time_days"].min(),
                included["OS_time_days"].max(),
            ],
        }
    )

    summary.to_csv(SUMMARY_FILE, index=False)

    print("\n========== FINAL OS ENDPOINT ==========")
    print(f"Matched patients: {len(df)}")
    print(f"Included patients: {len(included)}")
    print(f"Excluded patients: {len(excluded)}")
    print("\nEvent distribution:")
    print(included["OS_event"].value_counts().sort_index())
    print("\nVital status distribution:")
    print(included["vital_status"].value_counts())
    print("\nZero-day records:")
    print(f"Total: {int(included['OS_time_zero'].sum())}")
    print(
        "Deaths at day zero:",
        int(
            (
                included["OS_time_zero"]
                & included["OS_event"].eq(1)
            ).sum()
        ),
    )
    print(
        "Censored at day zero:",
        int(
            (
                included["OS_time_zero"]
                & included["OS_event"].eq(0)
            ).sum()
        ),
    )

    print("\nOS time summary:")
    print(included["OS_time_days"].describe())

    print("\nExcluded records:")
    if excluded.empty:
        print("None")
    else:
        print(excluded["exclusion_reason"].value_counts())

    print("\nSaved files:")
    print(FINAL_FILE)
    print(EXCLUDED_FILE)
    print(SUMMARY_FILE)
    print("=======================================")


if __name__ == "__main__":
    main()
