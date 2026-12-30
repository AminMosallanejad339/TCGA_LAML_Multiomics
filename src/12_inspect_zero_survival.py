
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
TABLES = ROOT / "results" / "tables"

df = pd.read_csv(
    TABLES / "rna_clinical_matched_qc.csv"
)

for col in [
    "days_to_death",
    "days_to_last_followup",
    "survival_time_candidate"
]:
    df[col] = pd.to_numeric(df[col], errors="coerce")

zero = df[df["survival_time_candidate"] == 0].copy()

columns = [
    "bcr_patient_barcode",
    "vital_status",
    "days_to_death",
    "days_to_last_followup",
    "survival_time_candidate",
    "survival_event_candidate",
    "endpoint_issue"
]

print("\n========== ZERO-DAY SURVIVAL RECORDS ==========")
print(f"Total zero-day records: {len(zero)}")
print(zero[columns].to_string(index=False))

print("\n========== ZERO-DAY STATUS SUMMARY ==========")
print(zero["vital_status"].value_counts(dropna=False))

print("\n========== ZERO-DAY EVENT SUMMARY ==========")
print(zero["survival_event_candidate"].value_counts(dropna=False))

zero[columns].to_csv(
    TABLES / "zero_day_survival_records.csv",
    index=False
)

print("\nSaved:")
print(TABLES / "zero_day_survival_records.csv")
print("==============================================")
