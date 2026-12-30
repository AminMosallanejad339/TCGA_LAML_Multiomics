
from pathlib import Path

import gc
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt


ROOT = Path(__file__).resolve().parents[1]

INPUT_FILE = (
    ROOT / "data" / "processed" /
    "methylation_beta_450k_5pct.npz"
)

TABLE_DIR = ROOT / "results" / "tables"
FIGURE_DIR = ROOT / "results" / "figures"
REPORT_DIR = ROOT / "reports"

N_COMPONENTS = 10

for folder in [TABLE_DIR, FIGURE_DIR, REPORT_DIR]:
    folder.mkdir(parents=True, exist_ok=True)


def main():

    # --------------------------------------------------
    # 1. Load and validate matrix
    # --------------------------------------------------

    print("Loading methylation matrix...")

    if not INPUT_FILE.exists():
        raise FileNotFoundError(INPUT_FILE)

    # This NPZ was generated locally by this project.
    # Object arrays require pickle-enabled loading.
    with np.load(INPUT_FILE, allow_pickle=True) as data:

        required = {"beta", "probe_ids", "patient_ids"}

        if not required.issubset(data.files):
            raise ValueError(
                f"Missing NPZ keys. Found: {data.files}"
            )

        beta = np.asarray(data["beta"], dtype=np.float64)
        probe_ids = np.asarray(
            data["probe_ids"]
        ).astype(str)

        patient_ids = np.asarray(
            data["patient_ids"]
        ).astype(str)

    n_probes, n_samples = beta.shape

    print(f"Matrix shape: {beta.shape}")
    print(f"Samples: {n_samples}")
    print(f"CpG probes: {n_probes}")

    if len(probe_ids) != n_probes:
        raise ValueError("Probe ID count does not match matrix rows.")

    if len(patient_ids) != n_samples:
        raise ValueError("Patient ID count does not match matrix columns.")

    if len(np.unique(probe_ids)) != n_probes:
        raise ValueError("Duplicate probe IDs detected.")

    if len(np.unique(patient_ids)) != n_samples:
        raise ValueError("Duplicate patient IDs detected.")

    if not np.isfinite(beta[~np.isnan(beta)]).all():
        raise ValueError("Invalid numerical values detected.")

    observed = beta[~np.isnan(beta)]

    if observed.size == 0:
        raise ValueError("No observed beta values.")

    if observed.min() < 0 or observed.max() > 1:
        raise ValueError("Beta values outside [0, 1].")

    print(f"Observed beta range: {observed.min():.6f} - {observed.max():.6f}")

    del observed
    gc.collect()

    # --------------------------------------------------
    # 2. Impute missing values using probe-wise median
    # --------------------------------------------------

    print("\nImputing missing values using probe-wise medians...")

    missing_before = int(np.isnan(beta).sum())

    probe_medians = np.nanmedian(beta, axis=1)

    if not np.isfinite(probe_medians).all():
        raise ValueError(
            "Some probes have no valid observations."
        )

    missing_rows, missing_cols = np.where(np.isnan(beta))

    beta[missing_rows, missing_cols] = probe_medians[missing_rows]

    del missing_rows, missing_cols, probe_medians
    gc.collect()

    missing_after = int(np.isnan(beta).sum())

    if missing_after != 0:
        raise ValueError("Missing values remain after imputation.")

    print(f"Missing before imputation: {missing_before:,}")
    print(f"Missing after imputation: {missing_after:,}")

    # --------------------------------------------------
    # 3. Center CpG probes across samples
    # --------------------------------------------------

    print("\nCentering CpG probes...")

    probe_means = beta.mean(axis=1, keepdims=True)

    beta -= probe_means

    del probe_means
    gc.collect()

    # --------------------------------------------------
    # 4. Compute sample covariance matrix
    # --------------------------------------------------

    print("\nComputing sample covariance matrix...")

    gram = beta.T @ beta

    gram /= (n_samples - 1)

    print(f"Gram matrix shape: {gram.shape}")

    del beta
    gc.collect()

    # --------------------------------------------------
    # 5. Eigen decomposition
    # --------------------------------------------------

    print("\nPerforming eigendecomposition...")

    eigenvalues, eigenvectors = np.linalg.eigh(gram)

    order = np.argsort(eigenvalues)[::-1]

    eigenvalues = eigenvalues[order]
    eigenvectors = eigenvectors[:, order]

    eigenvalues = np.maximum(eigenvalues, 0)

    total_variance = eigenvalues.sum()

    if total_variance <= 0:
        raise ValueError("Total variance is zero.")

    explained_variance_ratio = (
        eigenvalues / total_variance
    )

    cumulative_variance = np.cumsum(
        explained_variance_ratio
    )

    # --------------------------------------------------
    # 6. Calculate PC scores
    # --------------------------------------------------

    n_components = min(N_COMPONENTS, n_samples)

    selected_eigenvalues = eigenvalues[:n_components]
    selected_eigenvectors = eigenvectors[:, :n_components]

    scores = (
        selected_eigenvectors *
        np.sqrt(
            selected_eigenvalues * (n_samples - 1)
        )
    )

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
        TABLE_DIR / "methylation_pca_scores.csv"
    )

    scores_df.to_csv(scores_path)

    # --------------------------------------------------
    # 7. Save explained variance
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
        REPORT_DIR / "methylation_pca_variance.csv"
    )

    variance_df.to_csv(
        variance_path,
        index=False
    )

    # --------------------------------------------------
    # 8. Save PCA summary
    # --------------------------------------------------

    summary = pd.DataFrame([{
        "n_samples": n_samples,
        "n_probes": n_probes,
        "missing_values_before_imputation": missing_before,
        "missing_values_after_imputation": missing_after,
        "imputation_method": "probe-wise median",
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
            cumulative_variance[
                min(9, len(cumulative_variance) - 1)
            ] * 100
        )
    }])

    summary_path = (
        REPORT_DIR / "methylation_pca_summary.csv"
    )

    summary.to_csv(
        summary_path,
        index=False
    )

    # --------------------------------------------------
    # 9. Scree plot
    # --------------------------------------------------

    plt.figure(figsize=(9, 6))

    plt.plot(
        np.arange(1, n_components + 1),
        explained_variance_ratio[:n_components] * 100,
        marker="o"
    )

    plt.xlabel("Principal Component")
    plt.ylabel("Explained Variance (%)")
    plt.title("Methylation PCA Scree Plot")
    plt.xticks(range(1, n_components + 1))
    plt.grid(alpha=0.3)
    plt.tight_layout()

    scree_path = (
        FIGURE_DIR / "methylation_pca_scree.png"
    )

    plt.savefig(scree_path, dpi=300)
    plt.close()

    # --------------------------------------------------
    # 10. PC1 vs PC2 scatter plot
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

    plt.title("HumanMethylation450 PCA")
    plt.grid(alpha=0.25)
    plt.tight_layout()

    pca_path = (
        FIGURE_DIR / "methylation_pca_scatter.png"
    )

    plt.savefig(pca_path, dpi=300)
    plt.close()

    # --------------------------------------------------
    # 11. Final output
    # --------------------------------------------------

    print("\n========== PCA SUMMARY ==========")

    print(f"Samples: {n_samples}")
    print(f"CpG probes: {n_probes}")
    print(f"Missing values imputed: {missing_before:,}")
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

    print("\nSaved:")
    print(scores_path)
    print(variance_path)
    print(summary_path)
    print(scree_path)
    print(pca_path)


if __name__ == "__main__":
    main()
