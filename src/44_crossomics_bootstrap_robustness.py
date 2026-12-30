
from pathlib import Path

import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]

DATA_FILE = (
    ROOT / "results" / "tables" /
    "integrated_crossomics_clinical_matched.csv"
)

RESULTS_FILE = (
    ROOT / "reports" /
    "integrated_adjusted_crossomics_correlations.csv"
)

REPORT_DIR = ROOT / "reports"

AGE_COL = "age_at_initial_pathologic_diagnosis"

RISK_COL = (
    "acute_myeloid_leukemia_calgb_cytogenetics_risk_category"
)

N_BOOTSTRAP = 1000
RANDOM_SEED = 42

REPORT_DIR.mkdir(parents=True, exist_ok=True)


def partial_r(x, y, age, risk):

    age_sd = np.std(age)

    if age_sd < 1e-12:
        return np.nan

    age_z = (age - np.mean(age)) / age_sd

    risk_cat = pd.Categorical(
        risk,
        categories=[
            "Favorable",
            "Intermediate/Normal",
            "Poor"
        ]
    )

    risk_dummies = pd.get_dummies(
        risk_cat,
        drop_first=True,
        dtype=float
    ).to_numpy()

    design = np.column_stack([
        np.ones(len(x)),
        age_z,
        risk_dummies
    ])

    beta_x = np.linalg.lstsq(
        design, x, rcond=None
    )[0]

    beta_y = np.linalg.lstsq(
        design, y, rcond=None
    )[0]

    residual_x = x - design @ beta_x
    residual_y = y - design @ beta_y

    sx = np.std(residual_x)
    sy = np.std(residual_y)

    if sx < 1e-12 or sy < 1e-12:
        return np.nan

    return float(
        np.corrcoef(residual_x, residual_y)[0, 1]
    )


def main():

    print("Loading matched cross-omics cohort...")

    df = pd.read_csv(DATA_FILE)
    previous = pd.read_csv(RESULTS_FILE)

    required = [
        "patient_id",
        AGE_COL,
        RISK_COL
    ]

    missing = [
        col for col in required
        if col not in df.columns
    ]

    if missing:
        raise ValueError(f"Missing columns: {missing}")

    df[AGE_COL] = pd.to_numeric(
        df[AGE_COL],
        errors="coerce"
    )

    df = df.dropna(
        subset=[AGE_COL, RISK_COL]
    ).copy()

    df[RISK_COL] = df[RISK_COL].astype(str).str.strip()

    allowed = [
        "Favorable",
        "Intermediate/Normal",
        "Poor"
    ]

    df = df[
        df[RISK_COL].isin(allowed)
    ].reset_index(drop=True)

    n = len(df)

    print(f"Patients: {n}")

    print("\nRisk groups:")
    print(df[RISK_COL].value_counts().to_string())

    if n < 30:
        raise ValueError("Insufficient sample size.")

    # Verify the original adjusted correlations
    # are available for all 100 component pairs.

    if len(previous) != 100:
        raise ValueError(
            "Expected 100 adjusted cross-omics correlations."
        )

    rng = np.random.default_rng(RANDOM_SEED)

    age = df[AGE_COL].to_numpy(dtype=float)
    risk = df[RISK_COL].to_numpy()

    results = []

    print(
        f"\nRunning {N_BOOTSTRAP} bootstrap iterations "
        "for each of 100 component pairs..."
    )

    for _, row in previous.iterrows():

        rna_pc = row["RNA_PC"]
        meth_pc = row["Methylation_PC"]

        x = df[f"{rna_pc}_RNA"].to_numpy(dtype=float)
        y = df[
            f"{meth_pc}_Methylation"
        ].to_numpy(dtype=float)

        original_r = partial_r(
            x, y, age, risk
        )

        bootstrap_values = []

        for iteration in range(N_BOOTSTRAP):

            indices = rng.integers(
                0,
                n,
                size=n
            )

            boot_r = partial_r(
                x[indices],
                y[indices],
                age[indices],
                risk[indices]
            )

            if np.isfinite(boot_r):
                bootstrap_values.append(boot_r)

        values = np.asarray(bootstrap_values)

        if len(values) < 0.9 * N_BOOTSTRAP:
            lower = np.nan
            upper = np.nan
            sign_consistency = np.nan

        else:

            lower, upper = np.percentile(
                values,
                [2.5, 97.5]
            )

            if original_r >= 0:
                sign_consistency = (
                    np.mean(values > 0) * 100
                )
            else:
                sign_consistency = (
                    np.mean(values < 0) * 100
                )

        ci_excludes_zero = (
            np.isfinite(lower)
            and np.isfinite(upper)
            and (
                lower > 0
                or upper < 0
            )
        )

        results.append({

            "RNA_PC": rna_pc,

            "Methylation_PC": meth_pc,

            "original_partial_r": original_r,

            "bootstrap_mean": (
                np.mean(values)
                if len(values) else np.nan
            ),

            "bootstrap_CI95_lower": lower,

            "bootstrap_CI95_upper": upper,

            "bootstrap_valid_iterations": len(values),

            "sign_consistency_percent": sign_consistency,

            "bootstrap_CI_excludes_zero": ci_excludes_zero,

            "original_FDR_BH": row["adjusted_FDR_BH"],

            "original_FDR_significant": (
                row["adjusted_FDR_BH"] < 0.05
            )
        })

    output = pd.DataFrame(results)

    output = output.sort_values(
        ["original_FDR_BH", "sign_consistency_percent"],
        ascending=[True, False]
    )

    output_path = (
        REPORT_DIR /
        "integrated_crossomics_bootstrap_results.csv"
    )

    output.to_csv(output_path, index=False)

    # --------------------------------------------------
    # Summary
    # --------------------------------------------------

    significant = output[
        output["original_FDR_significant"]
    ]

    stable = significant[
        significant["bootstrap_CI_excludes_zero"]
        & (
            significant["sign_consistency_percent"] >= 95
        )
    ]

    summary = pd.DataFrame([{

        "n_patients": n,

        "bootstrap_iterations": N_BOOTSTRAP,

        "n_component_pairs": len(output),

        "original_FDR_significant_pairs": len(significant),

        "significant_pairs_with_CI_excluding_zero": int(
            significant["bootstrap_CI_excludes_zero"].sum()
        ),

        "significant_pairs_with_95pct_sign_consistency": int(
            (
                significant["sign_consistency_percent"] >= 95
            ).sum()
        ),

        "robust_pairs_CI_and_sign_consistency": len(stable)

    }])

    summary_path = (
        REPORT_DIR /
        "integrated_crossomics_bootstrap_summary.csv"
    )

    summary.to_csv(summary_path, index=False)

    print("\n========== BOOTSTRAP SUMMARY ==========")

    print(summary.to_string(index=False))

    print("\nTop 15 associations:")

    print(
        output[
            [
                "RNA_PC",
                "Methylation_PC",
                "original_partial_r",
                "bootstrap_CI95_lower",
                "bootstrap_CI95_upper",
                "sign_consistency_percent",
                "original_FDR_BH",
                "bootstrap_CI_excludes_zero"
            ]
        ].head(15).to_string(index=False)
    )

    print("\nSaved:")
    print(output_path)
    print(summary_path)


if __name__ == "__main__":
    main()
