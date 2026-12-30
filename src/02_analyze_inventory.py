from pathlib import Path
import pandas as pd

root = Path(__file__).resolve().parents[1]
source = root / "data" / "raw" / "gdc_file_metadata.csv"
output = root / "reports"

output.mkdir(exist_ok=True)

df = pd.read_csv(source)

print("\n========== GDC DATA INVENTORY ==========")

print("\n1. RNA EXPRESSION FILES")
rna = df[df["data_type"] == "Gene Expression Quantification"]
print("Total:", len(rna))

print("\nRNA Workflow types:")
print(rna["workflow_type"].value_counts(dropna=False))

print("\nRNA file sizes:")
print(rna["file_size"].describe())

print("\n2. CLINICAL FILES")
clinical = df[df["data_category"] == "Clinical"]
print("Total:", len(clinical))

print("\n3. METHYLATION FILES")
meth = df[df["data_type"] == "Methylation Beta Value"]
print("Total:", len(meth))

print("\n4. PATIENT IDENTIFIERS")

def unique_patients(frame):
    values = set()
    for entry in frame["patient_ids"].dropna():
        for patient in str(entry).split(";"):
            if patient.strip():
                values.add(patient.strip())
    return values

for name, frame in [
    ("RNA", rna),
    ("Methylation", meth),
    ("Clinical", clinical)
]:
    patients = unique_patients(frame)
    print(f"{name}: {len(patients)} unique patient IDs")

print("\n5. SAMPLE TYPES IN RNA")
sample_types = (
    rna["sample_types"]
    .dropna()
    .str.split(";")
    .explode()
    .value_counts()
)
print(sample_types)

print("\n6. SAVE RNA METADATA")
rna.to_csv(
    output / "rna_file_inventory.csv",
    index=False,
    encoding="utf-8-sig"
)

print("\n7. SAVE METHYLATION METADATA")
meth.to_csv(
    output / "methylation_file_inventory.csv",
    index=False,
    encoding="utf-8-sig"
)

print("\n8. SAVE CLINICAL METADATA")
clinical.to_csv(
    output / "clinical_file_inventory.csv",
    index=False,
    encoding="utf-8-sig"
)

print("\nInventory analysis completed successfully.")
