
from pathlib import Path
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt

from lifelines import KaplanMeierFitter
from lifelines.statistics import logrank_test
from statsmodels.stats.multitest import multipletests


ROOT = Path(__file__).resolve().parents[1]

TABLE_DIR = ROOT / "results" / "tables"
FIGURE_DIR = ROOT / "results" / "figures"

EXPRESSION_FILE = (
    TABLE_DIR / "rna_log2_tpm_survival_filtered.csv"
)

CLINICAL_FILE = (
    TABLE_DIR / "survival_expression_matched.csv"
)

GENE_FILE = (
    TABLE_DIR / "robust_candidate_genes.csv"
)

RESULT_FILE = (
    TABLE_DIR / "gene_km_results.csv"
)

FIGURE_DIR.mkdir(parents=True, exist_ok=True)


def load_data():

    expression = pd.read_csv(
        EXPRESSION_FILE,
        index_col=0
    )

    clinical = pd.read_csv(CLINICAL_FILE)

    genes = pd.read_csv(GENE_FILE)

    required_clinical = [
        "patient_id",
        "OS_time_days",
        "OS_event"
    ]

    missing = [
        col for col in required_clinical
        if col not in clinical.columns
    ]

    if missing:
        raise ValueError(
            f"Missing clinical columns: {missing}"
        )

    if clinical["patient_id"].duplicated().any():
        raise ValueError(
            "Duplicate patient IDs in clinical data."
        )

    if expression.columns.duplicated().any():
        raise ValueError(
            "Duplicate patient IDs in expression matrix."
        )

    return expression, clinical, genes


def analyze_gene(gene, symbol, expression, clinical):

    if gene not in expression.index:
        return None

    values = expression.loc[gene]

    data = clinical[
        ["patient_id", "OS_time_days", "OS_event"]
    ].copy()

    data["expression"] = (
        data["patient_id"].map(values)
    )

    data = data.dropna(
        subset=[
            "OS_time_days",
            "OS_event",
            "expression"
        ]
    ).copy()

    data = data[
        data["OS_time_days"] > 0
    ].copy()

    if len(data) < 30:
        print(f"Skipped {symbol}: insufficient patients")
        return None

    median_expression = data["expression"].median()

    data["expression_group"] = np.where(
        data["expression"] >= median_expression,
        "High",
        "Low"
    )

    low = data[
        data["expression_group"] == "Low"
    ]

    high = data[
        data["expression_group"] == "High"
    ]

    if len(low) < 5 or len(high) < 5:
        print(f"Skipped {symbol}: small group")
        return None

    test = logrank_test(
        low["OS_time_days"],
        high["OS_time_days"],
        event_observed_A=low["OS_event"],
        event_observed_B=high["OS_event"]
    )

    kmf = KaplanMeierFitter()

    fig, ax = plt.subplots(figsize=(7, 5))

    for group, subset in [
        ("Low", low),
        ("High", high)
    ]:

        kmf.fit(
            durations=subset["OS_time_days"],
            event_observed=subset["OS_event"],
            label=(
                f"{group} expression "
                f"(n={len(subset)})"
            )
        )

        kmf.plot_survival_function(
            ax=ax,
            ci_show=True,
            show_censors=True
        )

    ax.set_title(
        f"{symbol}: Overall Survival by Expression"
    )

    ax.set_xlabel("Time (days)")
    ax.set_ylabel("Overall survival probability")
    ax.set_ylim(0, 1.02)
    ax.grid(alpha=0.25)

    ax.text(
        0.03,
        0.05,
        f"Log-rank p = {test.p_value:.4g}\n"
        f"Median expression = {median_expression:.3f}",
        transform=ax.transAxes,
        fontsize=9,
        verticalalignment="bottom"
    )

    fig.tight_layout()

    output_plot = (
        FIGURE_DIR / f"km_gene_{symbol}.png"
    )

    fig.savefig(
        output_plot,
        dpi=300,
        bbox_inches="tight"
    )

    plt.close(fig)

    return {
        "gene_id": gene,
        "gene_symbol": symbol,
        "n_patients": len(data),
        "n_low": len(low),
        "n_high": len(high),
        "events_low": int(low["OS_event"].sum()),
        "events_high": int(high["OS_event"].sum()),
        "median_expression": median_expression,
        "logrank_statistic": test.test_statistic,
        "logrank_p_value": test.p_value,
        "plot_file": str(output_plot.relative_to(ROOT))
    }


def main():

    print("\n========== GENE KAPLAN-MEIER ANALYSIS ==========\n")

    expression, clinical, genes = load_data()

    results = []

    for _, row in genes.iterrows():

        gene = row["gene_id"]
        symbol = row["gene_symbol"]

        result = analyze_gene(
            gene,
            symbol,
            expression,
            clinical
        )

        if result is not None:
            results.append(result)

            print(
                f"{symbol}: "
                f"n={result['n_patients']}, "
                f"log-rank p={result['logrank_p_value']:.5g}"
            )

    if not results:
        raise RuntimeError(
            "No gene Kaplan-Meier analyses completed."
        )

    result_df = pd.DataFrame(results)

    result_df["logrank_FDR_BH"] = multipletests(
        result_df["logrank_p_value"],
        method="fdr_bh"
    )[1]

    result_df = result_df.sort_values(
        "logrank_FDR_BH"
    )

    result_df.to_csv(
        RESULT_FILE,
        index=False
    )

    print("\n========== RESULTS ==========")
    print(
        result_df[
            [
                "gene_symbol",
                "n_patients",
                "events_low",
                "events_high",
                "logrank_p_value",
                "logrank_FDR_BH"
            ]
        ].to_string(index=False)
    )

    print("\nSaved:")
    print(RESULT_FILE)
    print(FIGURE_DIR)

    print("\nSTATUS: SUCCESS")
    print("==============================================")


if __name__ == "__main__":
    main()
