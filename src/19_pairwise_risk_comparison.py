
from pathlib import Path
from itertools import combinations

import numpy as np
import pandas as pd
from lifelines.statistics import logrank_test
from statsmodels.stats.multitest import multipletests


ROOT = Path(__file__).resolve().parents[1]
TABLE_DIR = ROOT / "results" / "tables"

INPUT_FILE = TABLE_DIR / "survival_endpoint_final.csv"
OUTPUT_FILE = TABLE_DIR / "cytogenetic_risk_pairwise_logrank.csv"

RISK_COLUMN = (
    "acute_myeloid_leukemia_calgb_cytogenetics_risk_category"
)

GROUPS = [
    "Favorable",
    "Intermediate/Normal",
    "Poor",
]


def main():
    if not INPUT_FILE.exists():
        raise FileNotFoundError(INPUT_FILE)

    df = pd.read_csv(INPUT_FILE)

    required = ["OS_time_days", "OS_event", RISK_COLUMN]
    missing = [c for c in required if c not in df.columns]

    if missing:
        raise ValueError(f"Missing columns: {missing}")

    df["OS_time_days"] = pd.to_numeric(
        df["OS_time_days"], errors="coerce"
    )
    df["OS_event"] = pd.to_numeric(
        df["OS_event"], errors="coerce"
    )
    df[RISK_COLUMN] = (
        df[RISK_COLUMN].astype("string").str.strip()
    )

    df = df.dropna(
        subset=["OS_time_days", "OS_event", RISK_COLUMN]
    ).copy()

    df = df[df[RISK_COLUMN].isin(GROUPS)].copy()

    if not df["OS_event"].isin([0, 1]).all():
        raise ValueError("OS_event must contain only 0 and 1.")

    if (df["OS_time_days"] < 0).any():
        raise ValueError("Negative survival times detected.")

    rows = []

    for group_a, group_b in combinations(GROUPS, 2):
        a = df[df[RISK_COLUMN] == group_a]
        b = df[df[RISK_COLUMN] == group_b]

        result = logrank_test(
            a["OS_time_days"],
            b["OS_time_days"],
            event_observed_A=a["OS_event"],
            event_observed_B=b["OS_event"],
        )

        rows.append({
            "group_A": group_a,
            "group_B": group_b,
            "n_A": len(a),
            "n_B": len(b),
            "events_A": int(a["OS_event"].sum()),
            "events_B": int(b["OS_event"].sum()),
            "test_statistic": float(result.test_statistic),
            "p_value": float(result.p_value),
        })

    results = pd.DataFrame(rows)

    # Holm correction for the three pairwise comparisons.
    reject, adjusted_p, _, _ = multipletests(
        results["p_value"],
        alpha=0.05,
        method="holm",
    )

    results["p_value_holm"] = adjusted_p
    results["significant_after_holm"] = reject

    results.to_csv(OUTPUT_FILE, index=False)

    print("\n========== PAIRWISE LOG-RANK ==========")
    print(f"Patients analyzed: {len(df)}")
    print(f"Zero-day records: {int((df['OS_time_days'] == 0).sum())}")

    print("\nPairwise comparisons:")
    print(results.to_string(index=False))

    print("\nSaved:")
    print(OUTPUT_FILE)
    print("=======================================")


if __name__ == "__main__":
    main()
