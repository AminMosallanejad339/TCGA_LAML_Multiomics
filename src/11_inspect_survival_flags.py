
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
FILE = ROOT / "results" / "tables" / "rna_clinical_matched_qc.csv"

df = pd.read_csv(FILE)

time_cols = ["days_to_death", "days_to_last_followup",
             "survival_time_candidate"]

for col in time_cols:
    df[col] = pd.to_numeric(df[col], errors="coerce")

print("\n========== FLAGGED RECORDS ==========")

flagged = df[df["endpoint_issue"].fillna("") != ""]

cols = [
    "bcr_patient_barcode",
    "vital_status",
    "days_to_death",
    "days_to_last_followup",
    "survival_time_candidate",
    "endpoint_issue"
]

print(flagged[cols].to_string(index=False))

print("\n========== CANDIDATE TIME SUMMARY ==========")
print(df["survival_time_candidate"].describe())

print("\n========== ZERO AND NEGATIVE TIMES ==========")

for col in time_cols:
    values = df[col].dropna()
    print(f"\n{col}")
    print("Zero:", (values == 0).sum())
    print("Negative:", (values < 0).sum())
    print("Missing:", df[col].isna().sum())

print("\n========== STATUS / TIME CROSS-CHECK ==========")

dead = df[df["vital_status"] == "Dead"]
alive = df[df["vital_status"] == "Alive"]

print("Dead with valid death time:",
      dead["days_to_death"].ge(0).sum())

print("Dead with missing death time:",
      dead["days_to_death"].isna().sum())

print("Alive with valid follow-up:",
      alive["days_to_last_followup"].ge(0).sum())

print("Alive with missing follow-up:",
      alive["days_to_last_followup"].isna().sum())

print("\n========== END ==========")
