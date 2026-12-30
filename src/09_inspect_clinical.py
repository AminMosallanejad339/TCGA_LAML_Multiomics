from pathlib import Path
import csv
from collections import Counter

ROOT = Path(__file__).resolve().parents[1]
FILE = ROOT / "data" / "raw" / "nationwidechildrens.org_clinical_patient_laml.txt"

with open(FILE, "r", encoding="utf-8-sig", newline="") as f:
    rows = list(csv.reader(f, delimiter="\t"))

print("\n========== CLINICAL STRUCTURE QC ==========")
print(f"Total rows: {len(rows)}")

for i in range(min(3, len(rows))):
    print(f"Header row {i + 1}: {len(rows[i])} columns")
    print("First 12 fields:", rows[i][:12])

if len(rows) < 4:
    raise ValueError("Clinical file has too few rows.")

header = rows[1]
data_rows = rows[3:]

print(f"\nCandidate header columns: {len(header)}")
print(f"Clinical data rows: {len(data_rows)}")

widths = Counter(len(row) for row in data_rows)
print("\nData row column-count distribution:")
for width, count in sorted(widths.items()):
    print(f"{width} columns: {count} rows")

key_fields = [
    "patient_id",
    "vital_status",
    "days_to_last_followup",
    "days_to_death",
    "age_at_initial_pathologic_diagnosis",
    "acute_myeloid_leukemia_calgb_cytogenetics_risk_category",
]

print("\nKey field positions in candidate header:")
for field in key_fields:
    positions = [i for i, name in enumerate(header) if name == field]
    print(f"{field}: {positions if positions else 'NOT FOUND'}")

print("\nFields containing survival-related terms:")
for i, name in enumerate(header):
    if any(term in name.lower() for term in ["vital", "death", "followup", "survival"]):
        print(f"{i}: {name}")

print("\n========== END QC ==========")
