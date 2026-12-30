from pathlib import Path
import pandas as pd

root = Path(__file__).resolve().parents[1]
source = root / "data" / "raw" / "gdc_file_metadata.csv"
output = root / "data" / "raw" / "rna_download_manifest.csv"

df = pd.read_csv(source)

rna = df[
    (df["data_type"] == "Gene Expression Quantification") &
    (df["workflow_type"] == "STAR - Counts")
].copy()

# Keep only primary peripheral blood cancer samples
rna = rna[
    rna["sample_types"].fillna("").str.contains(
        "Primary Blood Derived Cancer - Peripheral Blood",
        regex=False
    )
].copy()

# Check patient-level duplicates
rna["patient_id"] = rna["patient_ids"].fillna("").str.split(";").str[0].str.strip()

duplicates = rna[rna["patient_id"].duplicated(keep=False)]

print("Selected RNA files:", len(rna))
print("Unique patient IDs:", rna["patient_id"].nunique())
print("Duplicate patient records:", len(duplicates))
print("Total download size (MB):", round(rna["file_size"].sum() / 1024**2, 2))

if len(duplicates):
    print("\nDuplicate patient records:")
    print(duplicates[["file_id", "patient_id", "file_name"]].to_string(index=False))

rna[[
    "file_id",
    "file_name",
    "file_size",
    "patient_id",
    "workflow_type"
]].to_csv(output, index=False, encoding="utf-8-sig")

print("\nManifest saved to:", output)
