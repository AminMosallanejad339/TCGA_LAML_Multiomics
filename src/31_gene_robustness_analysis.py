
from pathlib import Path
import numpy as np
import pandas as pd


# ============================================================
# CONFIGURATION
# ============================================================

ROOT = Path(__file__).resolve().parents[1]
TABLE_DIR = ROOT / "results" / "tables"

INPUT_FILE = (
    TABLE_DIR / "adjusted_gene_cox_annotated.csv"
)

OUTPUT_FILE = (
    TABLE_DIR / "gene_robustness_comparison.csv"
)

ROBUST_FILE = (
    TABLE_DIR / "robust_candidate_genes.csv"
)

SUMMARY_FILE = (
    TABLE_DIR / "gene_robustness_summary.csv"
)


# ============================================================
# LOAD DATA
# ============================================================

def load_results():

    if not INPUT_FILE.exists():
        raise FileNotFoundError(INPUT_FILE)

    df = pd.read_csv(INPUT_FILE)

    required = [
        "gene_id",
        "gene_symbol",
        "analysis",
        "status",
        "gene_HR_per_1SD",
        "gene_CI_lower",
        "gene_CI_upper",
        "gene_p_value",
        "gene_FDR_BH"
    ]

    missing = [
        col for col in required
        if col not in df.columns
    ]

    if missing:
        raise ValueError(
            f"Missing columns: {missing}"
        )

    df = df[
        df["status"].eq("success")
    ].copy()

    if df.duplicated(
        subset=["gene_id", "analysis"]
    ).any():
        raise ValueError(
            "Duplicate gene-analysis records detected."
        )

    return df


# ============================================================
# PREPARE MAIN AND SENSITIVITY RESULTS
# ============================================================

def compare_analyses(df):

    main = df[
        df["analysis"] == "all_records"
    ].copy()

    sensitivity = df[
        df["analysis"] == "exclude_zero_day"
    ].copy()

    if main.empty or sensitivity.empty:
        raise ValueError(
            "Main or sensitivity analysis is missing."
        )

    main = main.rename(columns={
        "gene_symbol": "gene_symbol_main",
        "gene_HR_per_1SD": "HR_main",
        "gene_CI_lower": "CI_lower_main",
        "gene_CI_upper": "CI_upper_main",
        "gene_p_value": "p_main",
        "gene_FDR_BH": "FDR_main"
    })

    sensitivity = sensitivity.rename(columns={
        "gene_symbol": "gene_symbol_sensitivity",
        "gene_HR_per_1SD": "HR_sensitivity",
        "gene_CI_lower": "CI_lower_sensitivity",
        "gene_CI_upper": "CI_upper_sensitivity",
        "gene_p_value": "p_sensitivity",
        "gene_FDR_BH": "FDR_sensitivity"
    })

    columns_main = [
        "gene_id",
        "gene_symbol_main",
        "HR_main",
        "CI_lower_main",
        "CI_upper_main",
        "p_main",
        "FDR_main"
    ]

    columns_sensitivity = [
        "gene_id",
        "gene_symbol_sensitivity",
        "HR_sensitivity",
        "CI_lower_sensitivity",
        "CI_upper_sensitivity",
        "p_sensitivity",
        "FDR_sensitivity"
    ]

    merged = main[columns_main].merge(
        sensitivity[columns_sensitivity],
        on="gene_id",
        how="outer",
        validate="one_to_one"
    )

    merged["gene_symbol"] = (
        merged["gene_symbol_main"]
        .fillna(merged["gene_symbol_sensitivity"])
    )

    # --------------------------------------------------------
    # Significance in each analysis
    # --------------------------------------------------------

    merged["significant_main"] = (
        merged["FDR_main"] < 0.05
    )

    merged["significant_sensitivity"] = (
        merged["FDR_sensitivity"] < 0.05
    )

    # --------------------------------------------------------
    # Direction of effect
    # --------------------------------------------------------

    merged["direction_main"] = np.select(
        [
            merged["HR_main"] > 1,
            merged["HR_main"] < 1
        ],
        [
            "positive",
            "negative"
        ],
        default="neutral"
    )

    merged["direction_sensitivity"] = np.select(
        [
            merged["HR_sensitivity"] > 1,
            merged["HR_sensitivity"] < 1
        ],
        [
            "positive",
            "negative"
        ],
        default="neutral"
    )

    merged["direction_consistent"] = (
        merged["direction_main"]
        == merged["direction_sensitivity"]
    )

    # --------------------------------------------------------
    # Effect size comparison
    # --------------------------------------------------------

    merged["HR_difference"] = (
        merged["HR_sensitivity"]
        - merged["HR_main"]
    )

    merged["absolute_HR_difference"] = (
        merged["HR_difference"].abs()
    )

    # --------------------------------------------------------
    # Robustness classification
    # --------------------------------------------------------

    merged["robust_candidate"] = (
        merged["significant_main"]
        & merged["significant_sensitivity"]
        & merged["direction_consistent"]
    )

    merged["robustness_category"] = np.select(
        [
            merged["robust_candidate"],

            (
                merged["significant_main"]
                & merged["significant_sensitivity"]
                & ~merged["direction_consistent"]
            ),

            (
                merged["significant_main"]
                & ~merged["significant_sensitivity"]
            ),

            (
                ~merged["significant_main"]
                & merged["significant_sensitivity"]
            )
        ],
        [
            "Robust_significant",
            "Significant_but_direction_changed",
            "Main_only_significant",
            "Sensitivity_only_significant"
        ],
        default="Not_significant_in_both"
    )

    merged = merged.sort_values(
        [
            "robust_candidate",
            "FDR_main",
            "FDR_sensitivity"
        ],
        ascending=[False, True, True]
    )

    return merged


# ============================================================
# CREATE SUMMARY
# ============================================================

def create_summary(comparison):

    summary = pd.DataFrame([{
        "total_genes_compared": len(comparison),

        "significant_main": int(
            comparison["significant_main"].sum()
        ),

        "significant_sensitivity": int(
            comparison["significant_sensitivity"].sum()
        ),

        "significant_in_both": int(
            (
                comparison["significant_main"]
                & comparison["significant_sensitivity"]
            ).sum()
        ),

        "direction_consistent": int(
            comparison["direction_consistent"].sum()
        ),

        "robust_candidates": int(
            comparison["robust_candidate"].sum()
        ),

        "robust_percentage": (
            100 * comparison["robust_candidate"].mean()
        ),

        "median_absolute_HR_difference": (
            comparison["absolute_HR_difference"].median()
        )
    }])

    return summary


# ============================================================
# MAIN
# ============================================================

def main():

    print("\n========== GENE ROBUSTNESS ANALYSIS ==========\n")

    df = load_results()

    print(f"Successful model records: {len(df)}")

    comparison = compare_analyses(df)

    summary = create_summary(comparison)

    robust = comparison[
        comparison["robust_candidate"]
    ].copy()

    comparison.to_csv(
        OUTPUT_FILE,
        index=False
    )

    robust.to_csv(
        ROBUST_FILE,
        index=False
    )

    summary.to_csv(
        SUMMARY_FILE,
        index=False
    )

    print("\n========== ROBUSTNESS SUMMARY ==========")
    print(summary.to_string(index=False))

    print("\n========== ROBUST CANDIDATE GENES ==========")

    display_columns = [
        "gene_symbol",
        "gene_id",
        "HR_main",
        "FDR_main",
        "HR_sensitivity",
        "FDR_sensitivity",
        "direction_consistent"
    ]

    print(
        robust[display_columns]
        .head(25)
        .to_string(index=False)
    )

    print("\n========== ROBUSTNESS CATEGORIES ==========")

    print(
        comparison["robustness_category"]
        .value_counts()
        .to_string()
    )

    print("\nSaved:")
    print(OUTPUT_FILE)
    print(ROBUST_FILE)
    print(SUMMARY_FILE)

    print("\nSTATUS: SUCCESS")
    print("=============================================")


if __name__ == "__main__":
    main()
