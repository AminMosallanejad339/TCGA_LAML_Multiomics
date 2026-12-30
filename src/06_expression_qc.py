
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns

ROOT = Path(__file__).resolve().parents[1]
TABLE_DIR = ROOT / "results" / "tables"
FIGURE_DIR = ROOT / "results" / "figures"

FIGURE_DIR.mkdir(parents=True, exist_ok=True)

counts = pd.read_csv(
    TABLE_DIR / "rna_raw_counts.csv",
    index_col="gene_id"
)

tpm = pd.read_csv(
    TABLE_DIR / "rna_tpm.csv",
    index_col="gene_id"
)

if not counts.index.equals(tpm.index):
    raise ValueError("Gene IDs do not match between matrices.")

if not counts.columns.equals(tpm.columns):
    raise ValueError("Sample IDs do not match between matrices.")

# Sample-level quality metrics
sample_qc = pd.DataFrame(index=counts.columns)

sample_qc["total_raw_counts"] = counts.sum(axis=0)
sample_qc["detected_genes"] = (counts > 0).sum(axis=0)
sample_qc["zero_count_genes"] = (counts == 0).sum(axis=0)
sample_qc["median_tpm"] = tpm.median(axis=0)
sample_qc["total_tpm"] = tpm.sum(axis=0)

sample_qc["zero_gene_percent"] = (
    sample_qc["zero_count_genes"] / counts.shape[0] * 100
)

sample_qc.to_csv(TABLE_DIR / "rna_sample_qc.csv")

# Gene-level expression filtering
# Exploratory filter: TPM >= 1 in at least 10% of samples
min_samples = int(np.ceil(0.10 * tpm.shape[1]))

gene_pass = (tpm >= 1).sum(axis=1) >= min_samples

filtered_tpm = tpm.loc[gene_pass].copy()

filtered_tpm.to_csv(
    TABLE_DIR / "rna_tpm_filtered.csv"
)

gene_summary = pd.DataFrame({
    "gene_id": tpm.index,
    "samples_tpm_ge_1": (tpm >= 1).sum(axis=1).values,
    "mean_tpm": tpm.mean(axis=1).values,
    "median_tpm": tpm.median(axis=1).values,
})

gene_summary.to_csv(
    TABLE_DIR / "rna_gene_expression_summary.csv",
    index=False
)

# Plot 1: detected genes per sample
plt.figure(figsize=(12, 5))
sns.histplot(sample_qc["detected_genes"], bins=20, kde=True)
plt.xlabel("Number of detected genes")
plt.ylabel("Number of samples")
plt.title("RNA-seq: Detected genes per sample")
plt.tight_layout()
plt.savefig(FIGURE_DIR / "detected_genes_distribution.png", dpi=300)
plt.close()

# Plot 2: total raw counts
plt.figure(figsize=(12, 5))
sns.histplot(
    np.log10(sample_qc["total_raw_counts"].clip(lower=1)),
    bins=20,
    kde=True
)
plt.xlabel("Log10 total raw counts")
plt.ylabel("Number of samples")
plt.title("RNA-seq: Total counts per sample")
plt.tight_layout()
plt.savefig(FIGURE_DIR / "total_counts_distribution.png", dpi=300)
plt.close()

# Plot 3: sample-level detected genes
plt.figure(figsize=(14, 5))
sns.boxplot(y=sample_qc["detected_genes"])
plt.ylabel("Detected genes")
plt.title("RNA-seq: Sample-level gene detection")
plt.tight_layout()
plt.savefig(FIGURE_DIR / "detected_genes_boxplot.png", dpi=300)
plt.close()

print("\n========== EXPRESSION QC SUMMARY ==========")
print(f"Samples: {counts.shape[1]}")
print(f"Original genes: {counts.shape[0]}")
print(f"Genes retained: {filtered_tpm.shape[0]}")
print(f"Genes removed: {counts.shape[0] - filtered_tpm.shape[0]}")
print(f"Minimum samples for filtering: {min_samples}")

print("\nDetected genes per sample:")
print(sample_qc["detected_genes"].describe().round(2))

print("\nTotal raw counts per sample:")
print(sample_qc["total_raw_counts"].describe().round(2))

print("\nSaved sample QC, gene summary, filtered TPM and figures.")
