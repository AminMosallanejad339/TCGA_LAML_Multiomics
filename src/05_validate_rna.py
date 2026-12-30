
from pathlib import Path
import pandas as pd
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
RNA_DIR = ROOT / "data" / "raw" / "rna"
OUT_DIR = ROOT / "results" / "tables"
OUT_DIR.mkdir(parents=True, exist_ok=True)

EXPECTED_COLUMNS = [
    "gene_id",
    "gene_name",
    "gene_type",
    "unstranded",
    "stranded_first",
    "stranded_second",
    "tpm_unstranded",
    "fpkm_unstranded",
    "fpkm_uq_unstranded",
]

files = sorted(RNA_DIR.glob("*.tsv"))

if not files:
    raise FileNotFoundError(f"No TSV files found in {RNA_DIR}")

qc_records = []
reference_genes = None
count_matrix = {}
tpm_matrix = {}

for index, file_path in enumerate(files, start=1):
    print(f"[{index}/{len(files)}] Checking {file_path.name}")

    df = pd.read_csv(
        file_path,
        sep="\t",
        skiprows=1,
        dtype={"gene_id": "string"},
    )

    missing = set(EXPECTED_COLUMNS) - set(df.columns)
    if missing:
        raise ValueError(
            f"{file_path.name}: missing columns {sorted(missing)}"
        )

    # Remove STAR summary rows; retain actual gene records.
    df = df[df["gene_id"].str.startswith("ENSG", na=False)].copy()

    if df["gene_id"].duplicated().any():
        raise ValueError(f"Duplicate gene IDs in {file_path.name}")

    counts = pd.to_numeric(df["unstranded"], errors="coerce")
    tpm = pd.to_numeric(df["tpm_unstranded"], errors="coerce")

    if counts.isna().any() or tpm.isna().any():
        raise ValueError(f"Non-numeric or missing expression values: {file_path.name}")

    if (counts < 0).any() or (tpm < 0).any():
        raise ValueError(f"Negative expression values: {file_path.name}")

    if not np.allclose(counts, counts.round()):
        raise ValueError(f"Non-integer raw counts: {file_path.name}")

    genes = df["gene_id"].tolist()

    if reference_genes is None:
        reference_genes = genes
    elif set(genes) != set(reference_genes):
        raise ValueError(f"Gene set differs in {file_path.name}")

    sample_id = file_path.stem

    count_matrix[sample_id] = pd.Series(
        counts.to_numpy(),
        index=genes,
    )

    tpm_matrix[sample_id] = pd.Series(
        tpm.to_numpy(),
        index=genes,
    )

    qc_records.append({
        "file": file_path.name,
        "sample_id": sample_id,
        "gene_count": len(df),
        "zero_count_genes": int((counts == 0).sum()),
        "total_raw_counts": int(counts.sum()),
        "total_tpm": float(tpm.sum()),
        "missing_counts": int(counts.isna().sum()),
        "missing_tpm": int(tpm.isna().sum()),
    })

count_df = pd.DataFrame(count_matrix)
tpm_df = pd.DataFrame(tpm_matrix)

count_df.index.name = "gene_id"
tpm_df.index.name = "gene_id"

count_df.to_csv(OUT_DIR / "rna_raw_counts.csv")
tpm_df.to_csv(OUT_DIR / "rna_tpm.csv")

qc_df = pd.DataFrame(qc_records)
qc_df.to_csv(OUT_DIR / "rna_qc_report.csv", index=False)

print("\n========== RNA QC SUMMARY ==========")
print(f"Files processed: {len(files)}")
print(f"Genes per sample: {len(reference_genes)}")
print(f"Count matrix shape: {count_df.shape}")
print(f"TPM matrix shape: {tpm_df.shape}")
print("QC report saved:", OUT_DIR / "rna_qc_report.csv")
print("Raw count matrix saved:", OUT_DIR / "rna_raw_counts.csv")
print("TPM matrix saved:", OUT_DIR / "rna_tpm.csv")
print("\nAll files passed structural QC.")
