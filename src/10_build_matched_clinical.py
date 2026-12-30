
from pathlib import Path
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
TABLES = ROOT / "results" / "tables"

clinical = pd.read_csv(
    TABLES / "clinical_qc_table.csv",
    dtype=str
)

mapping = pd.read_csv(
    TABLES / "rna_sample_patient_mapping.csv",
    dtype=str
)

# Use full TCGA barcodes in both datasets.
rna_ids = set(mapping["patient_id"].dropna().str.strip().str.upper())

clinical["bcr_patient_barcode"] = (
    clinical["bcr_patient_barcode"].astype(str).str.strip().str.upper()
)

matched = clinical[
    clinical["bcr_patient_barcode"].isin(rna_ids)
].copy()

# Convert survival time fields to numeric.
for col in ["days_to_death", "days_to_last_followup",
            "age_at_initial_pathologic_diagnosis"]:
    matched[col] = pd.to_numeric(matched[col], errors="coerce")

matched["vital_status"] = (
    matched["vital_status"].astype(str).str.strip().str.title()
)

matched["death_time_valid"] = (
    matched["days_to_death"].notna()
    & (matched["days_to_death"] >= 0)
)

matched["followup_time_valid"] = (
    matched["days_to_last_followup"].notna()
    & (matched["days_to_last_followup"] >= 0)
)

matched["survival_time_candidate"] = pd.NA
matched["survival_event_candidate"] = pd.NA

# Candidate endpoint only; contradictions are flagged separately.
dead = matched["vital_status"] == "Dead"
alive = matched["vital_status"] == "Alive"

matched.loc[dead, "survival_time_candidate"] = (
    matched.loc[dead, "days_to_death"]
)
matched.loc[dead, "survival_event_candidate"] = 1

matched.loc[alive, "survival_time_candidate"] = (
    matched.loc[alive, "days_to_last_followup"]
)
matched.loc[alive, "survival_event_candidate"] = 0

matched["survival_time_candidate"] = pd.to_numeric(
    matched["survival_time_candidate"], errors="coerce"
)

# Flag missing or contradictory endpoint information.
matched["endpoint_issue"] = ""

matched.loc[
    dead & ~matched["death_time_valid"],
    "endpoint_issue"
] = "Dead_without_valid_days_to_death"

matched.loc[
    alive & ~matched["followup_time_valid"],
    "endpoint_issue"
] = "Alive_without_valid_followup_time"

matched.loc[
    ~dead & ~alive,
    "endpoint_issue"
] = "Unrecognized_vital_status"

matched.loc[
    dead & matched["followup_time_valid"],
    "endpoint_issue"
] = matched.loc[
    dead & matched["followup_time_valid"], "endpoint_issue"
].apply(lambda x: x + ";Check_followup_field" if x else "Check_followup_field")

matched.loc[
    alive & matched["death_time_valid"],
    "endpoint_issue"
] = matched.loc[
    alive & matched["death_time_valid"], "endpoint_issue"
].apply(lambda x: x + ";Check_death_field" if x else "Check_death_field")

matched["endpoint_candidate_valid"] = (
    matched["survival_time_candidate"].notna()
    & (matched["survival_time_candidate"] >= 0)
    & matched["survival_event_candidate"].notna()
    & (matched["endpoint_issue"] == "")
)

# Save local patient-level data; do not publish it to GitHub.
matched.to_csv(
    TABLES / "rna_clinical_matched_qc.csv",
    index=False
)

print("\n========== MATCHED CLINICAL COHORT ==========")
print(f"Matched patients: {len(matched)}")

print("\nVital status:")
print(matched["vital_status"].value_counts(dropna=False))

print("\nValid time fields:")
print("Valid days_to_death:", matched["death_time_valid"].sum())
print("Valid days_to_last_followup:",
      matched["followup_time_valid"].sum())

print("\nCandidate endpoint:")
print("Valid candidate endpoints:",
      matched["endpoint_candidate_valid"].sum())
print("Missing/invalid candidate endpoints:",
      (~matched["endpoint_candidate_valid"]).sum())

print("\nEndpoint issues:")
print(matched["endpoint_issue"].value_counts(dropna=False))

print("\nSaved:")
print(TABLES / "rna_clinical_matched_qc.csv")
print("============================================\n")
