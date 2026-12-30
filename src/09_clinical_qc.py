from pathlib import Path
import pandas as pd
import re

ROOT = Path(__file__).resolve().parents[1]

clinical_file = (
    ROOT / "data" / "raw" /
    "nationwidechildrens.org_clinical_patient_laml.txt"
)
mapping_file = (
    ROOT / "results" / "tables" /
    "rna_sample_patient_mapping.csv"
)
output_dir = ROOT / "results" / "tables"
output_dir.mkdir(parents=True, exist_ok=True)

print("\n========== CLINICAL VALUE QC ==========")

# Read the tab-delimited file without assuming its header layout.
raw = pd.read_csv(
    clinical_file,
    sep="\t",
    header=None,
    dtype=str,
    keep_default_na=False
)

if raw.shape[0] < 4:
    raise ValueError("Clinical file has fewer than four rows.")

# Row 2 contains the normalized/current field names.
headers = raw.iloc[1].astype(str).str.strip().tolist()
clinical = raw.iloc[3:].copy()
clinical.columns = headers
clinical = clinical.reset_index(drop=True)

print(f"Clinical records: {len(clinical)}")
print(f"Clinical columns: {len(clinical.columns)}")

# Normalize empty strings and common missing-value tokens.
missing_tokens = {"", "NA", "N/A", "NULL", "null", "[Not Available]",
                  "[Not Applicable]", "[Unknown]"}

for col in clinical.columns:
    clinical[col] = clinical[col].astype(str).str.strip()
    clinical[col] = clinical[col].replace(
        list(missing_tokens), pd.NA
    )

# Identify patient identifier column.
id_candidates = [
    "patient_id",
    "bcr_patient_barcode",
    "submitter_id"
]

id_col = next(
    (col for col in id_candidates if col in clinical.columns),
    None
)

if id_col is None:
    print("\nAvailable columns containing 'patient' or 'barcode':")
    print([
        col for col in clinical.columns
        if "patient" in col.lower() or "barcode" in col.lower()
    ])
    raise KeyError("Could not identify a clinical patient ID column.")

print(f"\nPatient identifier column: {id_col}")

# Inspect survival and selected clinical fields.
candidate_fields = [
    "vital_status",
    "days_to_last_followup",
    "days_to_death",
    "age_at_initial_pathologic_diagnosis",
    "acute_myeloid_leukemia_calgb_cytogenetics_risk_category"
]

available_fields = [
    col for col in candidate_fields if col in clinical.columns
]

print("\n========== FIELD MISSINGNESS ==========")
for col in available_fields:
    missing = clinical[col].isna().sum()
    print(f"{col}: {len(clinical) - missing} present, {missing} missing")

print("\n========== SURVIVAL VALUE DISTRIBUTIONS ==========")
for col in [
    "vital_status",
    "days_to_last_followup",
    "days_to_death"
]:
    if col in clinical.columns:
        print(f"\n{col}")
        print(clinical[col].value_counts(dropna=False).head(20))

# Normalize TCGA patient barcodes to the first 12 characters.
def normalize_patient_id(value):
    if pd.isna(value):
        return pd.NA
    value = str(value).strip().upper()
    match = re.search(r"TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}", value)
    return match.group(0) if match else value

clinical["patient_id_normalized"] = (
    clinical[id_col].apply(normalize_patient_id)
)

print("\n========== RNA-CLINICAL OVERLAP ==========")

mapping = pd.read_csv(mapping_file, dtype=str)

if "patient_id" not in mapping.columns:
    raise KeyError(
        f"'patient_id' not found in mapping file. "
        f"Columns: {mapping.columns.tolist()}"
    )

rna_ids = set(
    mapping["patient_id"]
    .dropna()
    .apply(normalize_patient_id)
)

clinical_ids = set(
    clinical["patient_id_normalized"].dropna()
)

overlap = rna_ids.intersection(clinical_ids)

print(f"RNA unique patients: {len(rna_ids)}")
print(f"Clinical unique patients: {len(clinical_ids)}")
print(f"Overlapping patients: {len(overlap)}")
print(f"RNA patients without clinical record: {len(rna_ids - clinical_ids)}")
print(f"Clinical patients without RNA record: {len(clinical_ids - rna_ids)}")

# Save a cleaned clinical table and overlap summary locally.
clinical.to_csv(
    output_dir / "clinical_qc_table.csv",
    index=False
)

overlap_table = pd.DataFrame({
    "patient_id": sorted(overlap)
})

overlap_table.to_csv(
    output_dir / "rna_clinical_overlap_patient_ids.csv",
    index=False
)

missingness = pd.DataFrame({
    "field": clinical.columns,
    "missing_count": [
        clinical[col].isna().sum() for col in clinical.columns
    ],
    "present_count": [
        clinical[col].notna().sum() for col in clinical.columns
    ]
})

missingness.to_csv(
    output_dir / "clinical_missingness.csv",
    index=False
)

print("\nSaved:")
print(output_dir / "clinical_qc_table.csv")
print(output_dir / "rna_clinical_overlap_patient_ids.csv")
print(output_dir / "clinical_missingness.csv")

print("\n========== QC COMPLETE ==========")
