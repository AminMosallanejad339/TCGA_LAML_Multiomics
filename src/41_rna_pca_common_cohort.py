
from pathlib import Path
import gc

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt


ROOT = Path(__file__).resolve().parents[1]

RNA_FILE = (
    ROOT / "results" / "tables" /
    "rna_log2_tpm_survival_filtered.csv"
)

METHYLATION_PCA_FILE = (
    ROOT / "results" / "tables" /
    "methylation_pca_scores.csv"
)

TABLE_DIR = ROOT / "results" / "tables"
FIGURE_DIR = ROOT / "results" / "figures"
REPORT_DIR = ROOT / "reports"

N_COMPONENTS = 10

for folder in [TABLE_DIR, FIGURE_DIR, REPORT_DIR]:
    folder.mkdir(parents=True, exist_ok=True)


def main():

    # --------------------------------------------------
    # 1. Load RNA expression matrix
    # --------------------------------------------------

    print("Loading RNA expression matrix...")

    if not RNA_FILE.exists():
        raise FileNotFoundError(RNA_FILE)

    rna = pd.read_csv(RNA_FILE, index_col=0)

    print(f"Original RNA matrix shape: {rna.shape}")

    if rna.empty:
        raise ValueError("RNA expression matrix is empty.")

    if rna.index.duplicated().any():
        raise ValueError("Duplicate gene IDs detected.")

    if rna.columns.duplicated().any():
        raise ValueError("Duplicate patient IDs detected.")

    # Ensure numeric expression values
    rna = rna.apply(pd.to_numeric, errors="coerce")

    if rna.isna().any().any():
        raise ValueError(
            "RNA matrix contains missing or non-numeric values."
        )

    if not np.isfinite(rna.to_numpy()).all():
        raise ValueError("Non-finite RNA expression values detected.")

    # --------------------------------------------------
    # 2. Load methylation PCA patient IDs
    # --------------------------------------------------

    print("\nLoading methylation PCA patient IDs...")

    methylation_pca = pd.read_csv(METHYLATION_PCA_FILE)

    if "patient_id" not in methylation_pca.columns:
        raise ValueError("patient_id column not found.")

    if methylation_pca["patient_id"].duplicated().any():
        raise ValueError("Duplicate methylation patient IDs detected.")

    common_patients = methylation_pca["patient_id"].astype(str).tolist()

    missing_patients = [
        patient for patient in common_patients
        if patient not in rna.columns.astype(str)
    ]

    if missing_patients:
        raise ValueError(
            f"{len(missing_patients)} methylation patients "
            "are missing from the RNA matrix."
        )

    # Preserve exact methylation PCA patient order
    rna.columns = rna.columns.astype(str)

    rna = rna.loc[:, common_patients]

    n_genes_original = rna.shape[0]
    n_samples = rna.shape[1]

    print(f"Common patients: {n_samples}")
    print(f"RNA genes before variance filtering: {n_genes_original}")

    if n_samples != 137:
        print(
            f"WARNING: Expected 137 patients, found {n_samples}."
        )

    if n_samples <= N_COMPONENTS:
        raise ValueError("Insufficient samples for requested PCA.")

    # --------------------------------------------------
    # 3. Prepare samples x genes matrix
    # --------------------------------------------------

    print("\nPreparing RNA matrix...")

    X = rna.to_numpy(dtype=np.float64).T

    del rna
    gc.collect()

    # --------------------------------------------------
    # 4. Remove zero-variance genes
    # --------------------------------------------------

    print("Checking gene variance...")

    gene_means = X.mean(axis=0)
    gene_sd = X.std(axis=0, ddof=1)

    valid_genes = (
        np.isfinite(gene_sd) &
        (gene_sd > 1e-10)
    )

    n_genes_removed = int((~valid_genes).sum())

    X = X[:, valid_genes]

    retained_gene_ids = np.asarray(
        pd.read_csv(RNA_FILE, index_col=0, usecols=[0]).index
    )[valid_genes]

    n_genes_retained = X.shape[1]

    if n_genes_retained == 0:
        raise ValueError("No variable genes remain.")

    print(f"Genes removed: {n_genes_removed}")
    print(f"Genes retained: {n_genes_retained}")

    # --------------------------------------------------
    # 5. Standardize each gene across patients
    # --------------------------------------------------

    print("\nStandardizing RNA expression...")

    X -= gene_means[valid_genes]
    X /= gene_sd[valid_genes]

    del gene_means, gene_sd, valid_genes
    gc.collect()

    if not np.isfinite(X).all():
        raise ValueError("Non-finite values after standardization.")

    # --------------------------------------------------
    # 6. Compute sample covariance matrix
    # --------------------------------------------------

    print("\nComputing RNA sample covariance matrix...")

    gram = X @ X.T
    gram /= (n_samples - 1)

    del X
    gc.collect()

    print(f"Gram matrix shape: {gram.shape}")

    # --------------------------------------------------
    # 7. Eigen decomposition
    # --------------------------------------------------

    print("\nPerforming RNA PCA eigendecomposition...")

    eigenvalues, eigenvectors = np.linalg.eigh(gram)

    order = np.argsort(eigenvalues)[::-1]

    eigenvalues = eigenvalues[order]
    eigenvectors = eigenvectors[:, order]

    eigenvalues = np.maximum(eigenvalues, 0)

    total_variance = eigenvalues.sum()

    if total_variance <= 0:
        raise ValueError("Total RNA variance is zero.")

    explained_variance_ratio = (
        eigenvalues / total_variance
    )

    cumulative_variance = np.cumsum(
        explained_variance_ratio
    )

    # --------------------------------------------------
    # 8. Calculate PCA scores
    # --------------------------------------------------

    n_components = min(N_COMPONENTS, n_samples)

    scores = (
        eigenvectors[:, :n_components] *
        np.sqrt(
            eigenvalues[:n_components] * (n_samples - 1)
        )
    )

    patient_ids = common_patients

    pc_columns = [
        f"PC{i + 1}" for i in range(n_components)
    ]

    scores_df = pd.DataFrame(
        scores,
        index=patient_ids,
        columns=pc_columns
    )

    scores_df.index.name = "patient_id"

    scores_path = (
        TABLE_DIR / "rna_pca_common_cohort_scores.csv"
    )

    scores_df.to_csv(scores_path)

    # --------------------------------------------------
    # 9. Save explained variance
    # --------------------------------------------------

    variance_df = pd.DataFrame({
        "PC": [
            f"PC{i + 1}" for i in range(len(eigenvalues))
        ],
        "eigenvalue": eigenvalues,
        "explained_variance_ratio": explained_variance_ratio,
        "explained_variance_percent": (
            explained_variance_ratio * 100
        ),
        "cumulative_variance_percent": (
            cumulative_variance * 100
        )
    })

    variance_path = (
        REPORT_DIR / "rna_pca_common_cohort_variance.csv"
    )

    variance_df.to_csv(variance_path, index=False)

    # --------------------------------------------------
    # 10. Save PCA summary
    # --------------------------------------------------

    summary = pd.DataFrame([{
        "n_samples": n_samples,
        "n_genes_before_filtering": n_genes_original,
        "n_genes_removed_zero_variance": n_genes_removed,
        "n_genes_retained": n_genes_retained,
        "normalization": "gene-wise z-score",
        "input_expression": "log2(TPM + 1)",
        "n_components_saved": n_components,
        "PC1_variance_percent": (
            explained_variance_ratio[0] * 100
        ),
        "PC2_variance_percent": (
            explained_variance_ratio[1] * 100
        ),
        "PC1_PC2_cumulative_percent": (
            cumulative_variance[1] * 100
        ),
        "PC1_PC10_cumulative_percent": (
            cumulative_variance[9] * 100
        )
    }])

    summary_path = (
        REPORT_DIR / "rna_pca_common_cohort_summary.csv"
    )

    summary.to_csv(summary_path, index=False)

    # --------------------------------------------------
    # 11. Scree plot
    # --------------------------------------------------

    plt.figure(figsize=(9, 6))

    plt.plot(
        np.arange(1, n_components + 1),
        explained_variance_ratio[:n_components] * 100,
        marker="o"
    )

    plt.xlabel("Principal Component")
    plt.ylabel("Explained Variance (%)")
    plt.title("RNA-seq PCA Scree Plot - Common Cohort")
    plt.xticks(range(1, n_components + 1))
    plt.grid(alpha=0.3)
    plt.tight_layout()

    scree_path = (
        FIGURE_DIR / "rna_pca_common_cohort_scree.png"
    )

    plt.savefig(scree_path, dpi=300)
    plt.close()

    # --------------------------------------------------
    # 12. PC1 vs PC2 scatter plot
    # --------------------------------------------------

    plt.figure(figsize=(9, 7))

    plt.scatter(
        scores[:, 0],
        scores[:, 1],
        alpha=0.8
    )

    plt.xlabel(
        f"PC1 ({explained_variance_ratio[0] * 100:.2f}%)"
    )

    plt.ylabel(
        f"PC2 ({explained_variance_ratio[1] * 100:.2f}%)"
    )

    plt.title("RNA-seq PCA - 137 Patient Common Cohort")
    plt.grid(alpha=0.25)
    plt.tight_layout()

    scatter_path = (
        FIGURE_DIR / "rna_pca_common_cohort_scatter.png"
    )

    plt.savefig(scatter_path, dpi=300)
    plt.close()

    # --------------------------------------------------
    # 13. Save retained gene list
    # --------------------------------------------------

    gene_path = (
        TABLE_DIR / "rna_pca_retained_genes.csv"
    )

    pd.DataFrame({
        "gene_id": retained_gene_ids
    }).to_csv(gene_path, index=False)

    # --------------------------------------------------
    # 14. Final output
    # --------------------------------------------------

    print("\n========== RNA PCA SUMMARY ==========")

    print(f"Samples: {n_samples}")
    print(f"Original genes: {n_genes_original}")
    print(f"Removed genes: {n_genes_removed}")
    print(f"Retained genes: {n_genes_retained}")

    print(
        f"PC1 variance: "
        f"{explained_variance_ratio[0] * 100:.4f}%"
    )

    print(
        f"PC2 variance: "
        f"{explained_variance_ratio[1] * 100:.4f}%"
    )

    print(
        f"PC1 + PC2 cumulative: "
        f"{cumulative_variance[1] * 100:.4f}%"
    )

    print(
        f"PC1-PC10 cumulative: "
        f"{cumulative_variance[9] * 100:.4f}%"
    )

    print("\nSaved outputs:")

    for path in [
        scores_path,
        variance_path,
        summary_path,
        gene_path,
        scree_path,
        scatter_path
    ]:
        print(path)


if __name__ == "__main__":
    main()
