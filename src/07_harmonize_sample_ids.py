
from pathlib import Path
import pandas as pd


# ============================================================
# 1. Project paths
# ============================================================

ROOT = Path(__file__).resolve().parents[1]

MANIFEST = ROOT / "data" / "raw" / "rna_download_manifest.csv"
TABLES = ROOT / "results" / "tables"

COUNT_FILE = TABLES / "rna_raw_counts.csv"
TPM_FILE = TABLES / "rna_tpm.csv"

MAP_OUT = TABLES / "rna_sample_patient_mapping.csv"
COUNT_OUT = TABLES / "rna_raw_counts_patient_ids.csv"
TPM_OUT = TABLES / "rna_tpm_patient_ids.csv"


# ============================================================
# 2. Load input files
# ============================================================

print("\n========== SAMPLE-PATIENT HARMONIZATION ==========")

for file_path in [MANIFEST, COUNT_FILE, TPM_FILE]:
    if not file_path.exists():
        raise FileNotFoundError(
            f"Required input file not found: {file_path}"
        )

manifest = pd.read_csv(MANIFEST, dtype=str)

counts = pd.read_csv(
    COUNT_FILE,
    index_col="gene_id"
)

tpm = pd.read_csv(
    TPM_FILE,
    index_col="gene_id"
)


# ============================================================
# 3. Validate manifest columns
# ============================================================

required_columns = {
    "file_id",
    "file_name",
    "patient_id",
    "workflow_type"
}

missing_columns = required_columns - set(manifest.columns)

if missing_columns:
    raise ValueError(
        f"Missing manifest columns: {sorted(missing_columns)}"
    )

manifest["file_name"] = manifest["file_name"].str.strip()
manifest["patient_id"] = manifest["patient_id"].str.strip()

if manifest[["file_name", "patient_id"]].isna().any().any():
    raise ValueError(
        "Missing file_name or patient_id values in manifest."
    )

if (manifest["file_name"] == "").any():
    raise ValueError("Empty file_name detected.")

if (manifest["patient_id"] == "").any():
    raise ValueError("Empty patient_id detected.")


# ============================================================
# 4. Generate sample IDs from downloaded filenames
# ============================================================

manifest["sample_id"] = (
    manifest["file_name"]
    .str.replace(".tsv", "", regex=False)
)

if manifest["sample_id"].duplicated().any():
    duplicated = manifest.loc[
        manifest["sample_id"].duplicated(keep=False),
        ["file_name", "sample_id", "patient_id"]
    ]

    raise ValueError(
        "Duplicate sample IDs found in manifest:\n"
        f"{duplicated.to_string(index=False)}"
    )


# ============================================================
# 5. Validate expression matrices
# ============================================================

if not counts.index.equals(tpm.index):
    raise ValueError(
        "Gene IDs or gene order differ between count and TPM matrices."
    )

if set(counts.columns) != set(tpm.columns):
    raise ValueError(
        "Sample columns differ between count and TPM matrices."
    )

if counts.columns.duplicated().any():
    raise ValueError("Duplicate sample columns in count matrix.")

if tpm.columns.duplicated().any():
    raise ValueError("Duplicate sample columns in TPM matrix.")


# ============================================================
# 6. Match matrix samples with manifest samples
# ============================================================

matrix_samples = set(counts.columns)
manifest_samples = set(manifest["sample_id"])

missing_in_manifest = matrix_samples - manifest_samples
missing_in_matrix = manifest_samples - matrix_samples

if missing_in_manifest or missing_in_matrix:
    raise ValueError(
        "Sample matching failed.\n"
        f"Missing in manifest: {len(missing_in_manifest)}\n"
        f"Missing in matrix: {len(missing_in_matrix)}"
    )

# Build mapping in exactly the same order as matrix columns
mapping = (
    manifest[
        [
            "file_id",
            "file_name",
            "sample_id",
            "patient_id",
            "workflow_type"
        ]
    ]
    .copy()
    .set_index("sample_id")
    .loc[counts.columns]
    .rename_axis("sample_id")
    .reset_index()
)


# ============================================================
# 7. Check patient-level uniqueness
# ============================================================

patient_duplicates = (
    mapping[
        mapping["patient_id"].duplicated(keep=False)
    ]
    .sort_values("patient_id")
)

print(f"Expression matrix samples: {counts.shape[1]}")
print(f"Manifest records: {len(manifest)}")
print(f"Unique patient IDs: {mapping['patient_id'].nunique()}")
print(
    "Patients with multiple RNA files: "
    f"{patient_duplicates['patient_id'].nunique()}"
)

# Save sample-to-patient mapping regardless of duplicates
mapping.to_csv(MAP_OUT, index=False)

print(f"\nSample-patient mapping saved: {MAP_OUT}")


# ============================================================
# 8. Generate patient-level expression matrices
# ============================================================

if not patient_duplicates.empty:

    print("\nWARNING: Multiple RNA files found for some patients.")
    print("Patient-level matrices were NOT generated.")

    duplicate_file = TABLES / "rna_patient_duplicates.csv"
    patient_duplicates.to_csv(duplicate_file, index=False)

    print(f"Duplicate report saved: {duplicate_file}")

else:

    rename_map = dict(
        zip(
            mapping["sample_id"],
            mapping["patient_id"]
        )
    )

    patient_counts = counts.rename(columns=rename_map)
    patient_tpm = tpm.rename(columns=rename_map)

    # Final validation
    if patient_counts.columns.duplicated().any():
        raise ValueError(
            "Duplicate patient IDs detected after renaming count matrix."
        )

    if patient_tpm.columns.duplicated().any():
        raise ValueError(
            "Duplicate patient IDs detected after renaming TPM matrix."
        )

    if list(patient_counts.columns) != list(patient_tpm.columns):
        raise ValueError(
            "Patient order differs between final expression matrices."
        )

    patient_counts.to_csv(COUNT_OUT)
    patient_tpm.to_csv(TPM_OUT)

    print("\nPatient-level matrices saved successfully.")
    print(f"Raw counts shape: {patient_counts.shape}")
    print(f"TPM shape: {patient_tpm.shape}")

    print(f"\nRaw counts: {COUNT_OUT}")
    print(f"TPM: {TPM_OUT}")


# ============================================================
# 9. Final summary
# ============================================================

print("\n========== FINAL SUMMARY ==========")
print(f"Total RNA samples: {len(mapping)}")
print(f"Unique patients: {mapping['patient_id'].nunique()}")
print(
    "Duplicate patient records: "
    f"{len(patient_duplicates)}"
)

print("Mapping validation completed.")

if patient_duplicates.empty:
    print("STATUS: SUCCESS")
else:
    print("STATUS: REVIEW REQUIRED")

print("===================================\n")
