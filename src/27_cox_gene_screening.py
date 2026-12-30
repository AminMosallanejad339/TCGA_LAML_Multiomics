
from pathlib import Path

import numpy as np
import pandas as pd

from scipy.stats import chi2
from statsmodels.stats.multitest import multipletests


# ============================================================
# CONFIGURATION
# ============================================================

ROOT = Path(__file__).resolve().parents[1]
TABLE_DIR = ROOT / "results" / "tables"

EXPRESSION_FILE = (
    TABLE_DIR / "rna_log2_tpm_survival_filtered.csv"
)

SURVIVAL_FILE = (
    TABLE_DIR / "survival_expression_matched.csv"
)

OUTPUT_FILE = (
    TABLE_DIR / "cox_gene_screening_results.csv"
)

SUMMARY_FILE = (
    TABLE_DIR / "cox_gene_screening_summary.csv"
)

CHUNK_SIZE = 2000


# ============================================================
# LOAD AND VALIDATE DATA
# ============================================================

def load_data():

    expression = pd.read_csv(
        EXPRESSION_FILE,
        index_col=0
    )

    survival = pd.read_csv(SURVIVAL_FILE)

    required = [
        "patient_id",
        "OS_time_days",
        "OS_event"
    ]

    missing = [
        col for col in required
        if col not in survival.columns
    ]

    if missing:
        raise ValueError(
            f"Missing survival columns: {missing}"
        )

    if expression.index.duplicated().any():
        raise ValueError("Duplicate gene IDs.")

    if expression.columns.duplicated().any():
        raise ValueError("Duplicate expression patient IDs.")

    survival["patient_id"] = (
        survival["patient_id"].astype(str)
    )

    expression.columns = (
        expression.columns.astype(str)
    )

    if survival["patient_id"].duplicated().any():
        raise ValueError("Duplicate survival patient IDs.")

    if set(expression.columns) != set(survival["patient_id"]):
        raise ValueError(
            "Expression and survival patient sets do not match."
        )

    survival = (
        survival.set_index("patient_id")
        .loc[expression.columns]
        .reset_index()
    )

    time = pd.to_numeric(
        survival["OS_time_days"],
        errors="raise"
    ).to_numpy(dtype=float)

    event = pd.to_numeric(
        survival["OS_event"],
        errors="raise"
    ).to_numpy(dtype=int)

    if not np.isfinite(time).all():
        raise ValueError("Invalid survival times.")

    if (time < 0).any():
        raise ValueError("Negative survival times.")

    if not np.isin(event, [0, 1]).all():
        raise ValueError("OS_event must contain only 0 and 1.")

    if event.sum() == 0:
        raise ValueError("No observed events.")

    X = expression.to_numpy(dtype=float)

    if not np.isfinite(X).all():
        raise ValueError("Non-finite expression values.")

    if X.shape[1] != len(time):
        raise ValueError("Patient dimension mismatch.")

    return expression, time, event


# ============================================================
# COX SCORE TEST
# Breslow handling of tied event times
# ============================================================

def calculate_score_tests(X, time, event):

    n_genes = X.shape[0]

    score = np.zeros(n_genes)
    information = np.zeros(n_genes)

    event_times = np.unique(
        time[event == 1]
    )

    for t in event_times:

        risk_mask = time >= t

        event_mask = (
            (time == t) & (event == 1)
        )

        n_events = int(event_mask.sum())

        risk_X = X[:, risk_mask]

        s0 = risk_mask.sum()

        s1 = risk_X.sum(axis=1)

        s2 = np.square(risk_X).sum(axis=1)

        event_sum = X[:, event_mask].sum(axis=1)

        mean_risk = s1 / s0

        variance_risk = (
            s2 / s0 - mean_risk ** 2
        )

        score += (
            event_sum - n_events * mean_risk
        )

        information += (
            n_events * variance_risk
        )

    valid = (
        np.isfinite(score)
        & np.isfinite(information)
        & (information > 1e-12)
    )

    statistic = np.full(n_genes, np.nan)
    p_values = np.full(n_genes, np.nan)

    statistic[valid] = (
        score[valid] ** 2 / information[valid]
    )

    p_values[valid] = chi2.sf(
        statistic[valid],
        df=1
    )

    return score, information, statistic, p_values


# ============================================================
# MAIN
# ============================================================

def main():

    print("\n========== COX GENE SCREENING ==========")

    expression, time, event = load_data()

    genes = expression.index.to_numpy()

    X = expression.to_numpy(dtype=float)

    n_genes, n_samples = X.shape

    print(f"Genes: {n_genes}")
    print(f"Patients: {n_samples}")
    print(f"Deaths: {event.sum()}")
    print(f"Censored: {(event == 0).sum()}")
    print(f"Zero-day records: {(time == 0).sum()}")

    # Standardize each gene across patients.
    means = X.mean(axis=1, keepdims=True)

    stds = X.std(axis=1, ddof=1, keepdims=True)

    if (stds <= 0).any():
        raise ValueError(
            "Zero-variance genes detected."
        )

    X = (X - means) / stds

    all_results = []

    # Process genes in chunks to control memory usage.
    for start in range(0, n_genes, CHUNK_SIZE):

        end = min(
            start + CHUNK_SIZE,
            n_genes
        )

        X_chunk = X[start:end, :]

        score, information, statistic, p_values = (
            calculate_score_tests(
                X_chunk,
                time,
                event
            )
        )

        chunk_results = pd.DataFrame({
            "gene_id": genes[start:end],
            "cox_score": score,
            "score_information": information,
            "score_chi2": statistic,
            "p_value": p_values
        })

        all_results.append(chunk_results)

        print(
            f"Processed genes: {end:,}/{n_genes:,}"
        )

    results = pd.concat(
        all_results,
        ignore_index=True
    )

    # Benjamini-Hochberg FDR correction.
    valid = results["p_value"].notna()

    results["FDR_BH"] = np.nan

    if valid.any():

        results.loc[valid, "FDR_BH"] = (
            multipletests(
                results.loc[valid, "p_value"],
                method="fdr_bh"
            )[1]
        )

    results = results.sort_values(
        ["FDR_BH", "p_value"],
        na_position="last"
    ).reset_index(drop=True)

    results["rank"] = np.arange(
        1,
        len(results) + 1
    )

    # Save complete gene-level results.
    results.to_csv(
        OUTPUT_FILE,
        index=False
    )

    # Summary.
    summary = pd.DataFrame([{
        "genes_tested": n_genes,
        "patients": n_samples,
        "deaths": int(event.sum()),
        "censored": int((event == 0).sum()),
        "zero_day_records": int((time == 0).sum()),
        "valid_tests": int(valid.sum()),
        "genes_FDR_below_0_05": int(
            (results["FDR_BH"] < 0.05).sum()
        ),
        "genes_FDR_below_0_10": int(
            (results["FDR_BH"] < 0.10).sum()
        ),
        "minimum_p_value": results["p_value"].min(),
        "minimum_FDR": results["FDR_BH"].min()
    }])

    summary.to_csv(
        SUMMARY_FILE,
        index=False
    )

    print("\n========== SCREENING SUMMARY ==========")

    print(summary.to_string(index=False))

    print("\nTop 20 genes:")

    print(
        results[
            [
                "gene_id",
                "cox_score",
                "score_chi2",
                "p_value",
                "FDR_BH"
            ]
        ].head(20).to_string(index=False)
    )

    print("\nSaved:")
    print(OUTPUT_FILE)
    print(SUMMARY_FILE)

    print("\nSTATUS: SUCCESS")
    print("========================================")


if __name__ == "__main__":
    main()
