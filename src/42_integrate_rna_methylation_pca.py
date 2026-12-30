
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from scipy.stats import pearsonr, spearmanr
from statsmodels.stats.multitest import multipletests


ROOT = Path(__file__).resolve().parents[1]

RNA_PCA_FILE = (
    ROOT / "results" / "tables" /
    "rna_pca_common_cohort_scores.csv"
)

METH_PCA_FILE = (
    ROOT / "results" / "tables" /
    "methylation_pca_scores.csv"
)

TABLE_DIR = ROOT / "results" / "tables"
FIGURE_DIR = ROOT / "results" / "figures"
REPORT_DIR = ROOT / "reports"

N_COMPONENTS = 10

for folder in [TABLE_DIR, FIGURE_DIR, REPORT_DIR]:
    folder.mkdir(parents=True, exist_ok=True)


def load_pca(path, label):

    if not path.exists():
        raise FileNotFoundError(path)

    df = pd.read_csv(path)

    if "patient_id" not in df.columns:
        raise ValueError(f"patient_id missing from {label} PCA.")

    if df["patient_id"].duplicated().any():
        raise ValueError(f"Duplicate patient IDs in {label} PCA.")

    df["patient_id"] = df["patient_id"].astype(str)

    pc_columns = [
        f"PC{i}" for i in range(1, N_COMPONENTS + 1)
    ]

    missing = [
        col for col in pc_columns
        if col not in df.columns
    ]

    if missing:
        raise ValueError(
            f"Missing components in {label}: {missing}"
        )

    df[pc_columns] = df[pc_columns].apply(
        pd.to_numeric,
        errors="coerce"
    )

    if df[pc_columns].isna().any().any():
        raise ValueError(f"Missing/non-numeric scores in {label}.")

    if not np.isfinite(df[pc_columns].to_numpy()).all():
        raise ValueError(f"Non-finite scores in {label}.")

    return df[["patient_id"] + pc_columns]


def adjust_fdr(results):

    results = results.copy()

    results["FDR_BH"] = np.nan

    valid = results["p_value"].notna()

    if valid.any():
        results.loc[valid, "FDR_BH"] = multipletests(
            results.loc[valid, "p_value"],
            method="fdr_bh"
        )[1]

    return results


def main():

    # --------------------------------------------------
    # 1. Load both PCA datasets
    # --------------------------------------------------

    print("Loading RNA and methylation PCA scores...")

    rna = load_pca(RNA_PCA_FILE, "RNA")
    meth = load_pca(METH_PCA_FILE, "Methylation")

    print(f"RNA patients: {len(rna)}")
    print(f"Methylation patients: {len(meth)}")

    # --------------------------------------------------
    # 2. Verify identical cohort
    # --------------------------------------------------

    merged = rna.merge(
        meth,
        on="patient_id",
        how="inner",
        suffixes=("_RNA", "_Methylation"),
        validate="one_to_one"
    )

    if len(merged) != len(rna) or len(merged) != len(meth):
        raise ValueError(
            "RNA and methylation PCA cohorts do not match exactly."
        )

    if set(rna["patient_id"]) != set(meth["patient_id"]):
        raise ValueError("Patient ID sets differ between modalities.")

    merged = merged.sort_values("patient_id").reset_index(drop=True)

    print(f"Matched patients: {len(merged)}")

    merged_path = (
        TABLE_DIR / "integrated_rna_methylation_pca_scores.csv"
    )

    merged.to_csv(merged_path, index=False)

    # --------------------------------------------------
    # 3. Calculate Pearson and Spearman correlations
    # --------------------------------------------------

    print("\nCalculating cross-omics correlations...")

    rna_pcs = [f"PC{i}_RNA" for i in range(1, N_COMPONENTS + 1)]
    meth_pcs = [
        f"PC{i}_Methylation"
        for i in range(1, N_COMPONENTS + 1)
    ]

    pearson_matrix = pd.DataFrame(
        index=[f"RNA_PC{i}" for i in range(1, N_COMPONENTS + 1)],
        columns=[
            f"Methylation_PC{i}"
            for i in range(1, N_COMPONENTS + 1)
        ],
        dtype=float
    )

    spearman_matrix = pearson_matrix.copy()

    pearson_rows = []
    spearman_rows = []

    for i, rna_pc in enumerate(rna_pcs, start=1):

        for j, meth_pc in enumerate(meth_pcs, start=1):

            x = merged[rna_pc].to_numpy()
            y = merged[meth_pc].to_numpy()

            pearson_r, pearson_p = pearsonr(x, y)

            spearman_rho, spearman_p = spearmanr(x, y)

            pearson_matrix.loc[
                f"RNA_PC{i}", f"Methylation_PC{j}"
            ] = pearson_r

            spearman_matrix.loc[
                f"RNA_PC{i}", f"Methylation_PC{j}"
            ] = spearman_rho

            pearson_rows.append({
                "RNA_PC": f"PC{i}",
                "Methylation_PC": f"PC{j}",
                "pearson_r": pearson_r,
                "p_value": pearson_p
            })

            spearman_rows.append({
                "RNA_PC": f"PC{i}",
                "Methylation_PC": f"PC{j}",
                "spearman_rho": spearman_rho,
                "p_value": spearman_p
            })

    pearson_results = adjust_fdr(
        pd.DataFrame(pearson_rows)
    )

    spearman_results = adjust_fdr(
        pd.DataFrame(spearman_rows)
    )

    # --------------------------------------------------
    # 4. Save correlation matrices and results
    # --------------------------------------------------

    pearson_matrix.to_csv(
        TABLE_DIR / "integrated_pearson_correlation_matrix.csv"
    )

    spearman_matrix.to_csv(
        TABLE_DIR / "integrated_spearman_correlation_matrix.csv"
    )

    pearson_results.to_csv(
        REPORT_DIR / "integrated_pearson_correlations.csv",
        index=False
    )

    spearman_results.to_csv(
        REPORT_DIR / "integrated_spearman_correlations.csv",
        index=False
    )

    # --------------------------------------------------
    # 5. Rank strongest correlations
    # --------------------------------------------------

    pearson_results["abs_r"] = (
        pearson_results["pearson_r"].abs()
    )

    spearman_results["abs_rho"] = (
        spearman_results["spearman_rho"].abs()
    )

    pearson_top = pearson_results.sort_values(
        ["FDR_BH", "abs_r"],
        ascending=[True, False]
    )

    spearman_top = spearman_results.sort_values(
        ["FDR_BH", "abs_rho"],
        ascending=[True, False]
    )

    pearson_top.to_csv(
        REPORT_DIR / "integrated_pearson_ranked.csv",
        index=False
    )

    spearman_top.to_csv(
        REPORT_DIR / "integrated_spearman_ranked.csv",
        index=False
    )

    # --------------------------------------------------
    # 6. Heatmap plotting
    # --------------------------------------------------

    def plot_heatmap(matrix, title, filename, color_label):

        values = matrix.to_numpy(dtype=float)

        fig, ax = plt.subplots(figsize=(11, 9))

        image = ax.imshow(
            values,
            cmap="coolwarm",
            vmin=-1,
            vmax=1,
            aspect="auto"
        )

        ax.set_xticks(range(N_COMPONENTS))
        ax.set_xticklabels(
            [f"PC{i}" for i in range(1, N_COMPONENTS + 1)]
        )

        ax.set_yticks(range(N_COMPONENTS))
        ax.set_yticklabels(
            [f"PC{i}" for i in range(1, N_COMPONENTS + 1)]
        )

        ax.set_xlabel("Methylation principal components")
        ax.set_ylabel("RNA principal components")
        ax.set_title(title)

        for i in range(N_COMPONENTS):
            for j in range(N_COMPONENTS):
                ax.text(
                    j,
                    i,
                    f"{values[i, j]:.2f}",
                    ha="center",
                    va="center",
                    fontsize=8
                )

        colorbar = fig.colorbar(image, ax=ax)
        colorbar.set_label(color_label)

        fig.tight_layout()

        output = FIGURE_DIR / filename

        fig.savefig(output, dpi=300)
        plt.close(fig)

        return output

    pearson_plot = plot_heatmap(
        pearson_matrix,
        "RNA-Methylation PCA Pearson Correlations",
        "integrated_pearson_correlation_heatmap.png",
        "Pearson correlation"
    )

    spearman_plot = plot_heatmap(
        spearman_matrix,
        "RNA-Methylation PCA Spearman Correlations",
        "integrated_spearman_correlation_heatmap.png",
        "Spearman correlation"
    )

    # --------------------------------------------------
    # 7. Summary
    # --------------------------------------------------

    n_pearson_significant = int(
        (pearson_results["FDR_BH"] < 0.05).sum()
    )

    n_spearman_significant = int(
        (spearman_results["FDR_BH"] < 0.05).sum()
    )

    strongest_pearson = pearson_results.loc[
        pearson_results["abs_r"].idxmax()
    ]

    strongest_spearman = spearman_results.loc[
        spearman_results["abs_rho"].idxmax()
    ]

    summary = pd.DataFrame([{
        "n_patients": len(merged),
        "n_rna_components": N_COMPONENTS,
        "n_methylation_components": N_COMPONENTS,
        "n_correlations_per_method": (
            N_COMPONENTS * N_COMPONENTS
        ),
        "pearson_significant_FDR05": n_pearson_significant,
        "spearman_significant_FDR05": n_spearman_significant,
        "strongest_pearson_RNA_PC": strongest_pearson["RNA_PC"],
        "strongest_pearson_Methylation_PC": strongest_pearson["Methylation_PC"],
        "strongest_pearson_r": strongest_pearson["pearson_r"],
        "strongest_pearson_FDR": strongest_pearson["FDR_BH"],
        "strongest_spearman_RNA_PC": strongest_spearman["RNA_PC"],
        "strongest_spearman_Methylation_PC": strongest_spearman["Methylation_PC"],
        "strongest_spearman_rho": strongest_spearman["spearman_rho"],
        "strongest_spearman_FDR": strongest_spearman["FDR_BH"]
    }])

    summary_path = (
        REPORT_DIR / "integrated_rna_methylation_summary.csv"
    )

    summary.to_csv(summary_path, index=False)

    # --------------------------------------------------
    # 8. Console output
    # --------------------------------------------------

    print("\n========== INTEGRATED PCA SUMMARY ==========")

    print(summary.to_string(index=False))

    print("\nTop Pearson correlations:")
    print(
        pearson_top[
            [
                "RNA_PC",
                "Methylation_PC",
                "pearson_r",
                "p_value",
                "FDR_BH"
            ]
        ].head(10).to_string(index=False)
    )

    print("\nTop Spearman correlations:")
    print(
        spearman_top[
            [
                "RNA_PC",
                "Methylation_PC",
                "spearman_rho",
                "p_value",
                "FDR_BH"
            ]
        ].head(10).to_string(index=False)
    )

    print("\nSaved outputs:")

    for path in [
        merged_path,
        TABLE_DIR / "integrated_pearson_correlation_matrix.csv",
        TABLE_DIR / "integrated_spearman_correlation_matrix.csv",
        REPORT_DIR / "integrated_pearson_correlations.csv",
        REPORT_DIR / "integrated_spearman_correlations.csv",
        REPORT_DIR / "integrated_pearson_ranked.csv",
        REPORT_DIR / "integrated_spearman_ranked.csv",
        summary_path,
        pearson_plot,
        spearman_plot
    ]:
        print(path)


if __name__ == "__main__":
    main()
