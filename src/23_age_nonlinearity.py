
from pathlib import Path
import warnings

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from scipy.stats import chi2
from patsy import dmatrix, build_design_matrices
from lifelines import CoxPHFitter


# ============================================================
# CONFIGURATION
# ============================================================

ROOT = Path(__file__).resolve().parents[1]

TABLE_DIR = ROOT / "results" / "tables"
FIGURE_DIR = ROOT / "results" / "figures"

INPUT_FILE = TABLE_DIR / "survival_endpoint_final.csv"

RISK_COLUMN = (
    "acute_myeloid_leukemia_calgb_cytogenetics_risk_category"
)

AGE_COLUMN = "age_at_initial_pathologic_diagnosis"

TIME_COLUMN = "OS_time_days"
EVENT_COLUMN = "OS_event"

SPLINE_DF = 4

RESULT_FILE = TABLE_DIR / "age_linearity_model_comparison.csv"
LRT_FILE = TABLE_DIR / "age_nonlinearity_likelihood_ratio_test.csv"
COEF_FILE = TABLE_DIR / "age_spline_coefficients.csv"
PREDICTION_FILE = TABLE_DIR / "age_hazard_predictions.csv"
FIGURE_FILE = FIGURE_DIR / "age_spline_hazard_curve.png"


# ============================================================
# DATA PREPARATION
# ============================================================

def prepare_data():

    if not INPUT_FILE.exists():
        raise FileNotFoundError(
            f"Input file not found: {INPUT_FILE}"
        )

    df = pd.read_csv(INPUT_FILE)

    required = [
        TIME_COLUMN,
        EVENT_COLUMN,
        RISK_COLUMN,
        AGE_COLUMN,
    ]

    missing = [
        col for col in required
        if col not in df.columns
    ]

    if missing:
        raise ValueError(
            f"Missing required columns: {missing}"
        )

    for col in [TIME_COLUMN, EVENT_COLUMN, AGE_COLUMN]:
        df[col] = pd.to_numeric(
            df[col],
            errors="coerce",
        )

    df[RISK_COLUMN] = (
        df[RISK_COLUMN]
        .astype("string")
        .str.strip()
    )

    df = df.dropna(
        subset=required
    ).copy()

    allowed_groups = [
        "Favorable",
        "Intermediate/Normal",
        "Poor",
    ]

    df = df[
        df[RISK_COLUMN].isin(allowed_groups)
    ].copy()

    if len(df) == 0:
        raise ValueError("No eligible patients remain.")

    if (df[TIME_COLUMN] < 0).any():
        raise ValueError("Negative survival times detected.")

    if (df[AGE_COLUMN] <= 0).any():
        raise ValueError("Invalid age values detected.")

    if not df[EVENT_COLUMN].isin([0, 1]).all():
        raise ValueError("OS_event must contain only 0 and 1.")

    if df[RISK_COLUMN].nunique() != 3:
        raise ValueError(
            "All three cytogenetic risk groups are required."
        )

    if df[AGE_COLUMN].nunique() < 5:
        raise ValueError("Insufficient unique age values.")

    df[EVENT_COLUMN] = df[EVENT_COLUMN].astype(int)

    return df


# ============================================================
# COMMON COVARIATES
# ============================================================

def build_common_data(df):

    model_df = pd.DataFrame(index=df.index)

    model_df[TIME_COLUMN] = (
        df[TIME_COLUMN].astype(float)
    )

    model_df[EVENT_COLUMN] = (
        df[EVENT_COLUMN].astype(int)
    )

    # Favorable is the reference group.
    model_df["Intermediate_Normal"] = (
        df[RISK_COLUMN] == "Intermediate/Normal"
    ).astype(int)

    model_df["Poor"] = (
        df[RISK_COLUMN] == "Poor"
    ).astype(int)

    return model_df


# ============================================================
# LINEAR AGE COX MODEL
# ============================================================

def fit_linear_model(df):

    model_df = build_common_data(df)

    model_df["Age_per_10_years"] = (
        df[AGE_COLUMN].astype(float) / 10.0
    )

    cph = CoxPHFitter()

    with warnings.catch_warnings(record=True) as caught:

        warnings.simplefilter("always")

        cph.fit(
            model_df,
            duration_col=TIME_COLUMN,
            event_col=EVENT_COLUMN,
        )

    for warning in caught:
        print(
            "Linear model warning:",
            warning.message,
        )

    return cph, model_df


# ============================================================
# NATURAL CUBIC SPLINE COX MODEL
# ============================================================

def fit_spline_model(df):

    model_df = build_common_data(df)

    age = df[AGE_COLUMN].astype(float)

    # Fit natural cubic spline basis once.
    # Retain design_info to reuse identical knots for predictions.
    spline_basis = dmatrix(
        f"cr(age, df={SPLINE_DF}, constraints='center') - 1",
        {"age": age},
        return_type="dataframe",
    )

    spline_design_info = spline_basis.design_info

    spline_basis = pd.DataFrame(
        np.asarray(spline_basis),
        index=df.index,
        columns=[
            f"Age_spline_{i + 1}"
            for i in range(spline_basis.shape[1])
        ],
    )

    model_df = pd.concat(
        [model_df, spline_basis],
        axis=1,
    )

    cph = CoxPHFitter()

    with warnings.catch_warnings(record=True) as caught:

        warnings.simplefilter("always")

        cph.fit(
            model_df,
            duration_col=TIME_COLUMN,
            event_col=EVENT_COLUMN,
        )

    for warning in caught:
        print(
            "Spline model warning:",
            warning.message,
        )

    return (
        cph,
        model_df,
        spline_basis,
        spline_design_info,
    )


# ============================================================
# LIKELIHOOD RATIO TEST
# ============================================================

def compare_models(linear_model, spline_model):

    ll_linear = float(
        linear_model.log_likelihood_
    )

    ll_spline = float(
        spline_model.log_likelihood_
    )

    lr_statistic = 2.0 * (
        ll_spline - ll_linear
    )

    # Difference in model parameter counts.
    df_difference = (
        len(spline_model.params_)
        - len(linear_model.params_)
    )

    if df_difference <= 0:
        raise ValueError(
            "Spline model must have more parameters "
            "than the linear model."
        )

    if lr_statistic < -1e-6:
        raise ValueError(
            "Spline model has lower likelihood than linear model. "
            "Check model specification."
        )

    lr_statistic = max(0.0, lr_statistic)

    p_value = float(
        chi2.sf(
            lr_statistic,
            df_difference,
        )
    )

    return {
        "linear_log_likelihood": ll_linear,
        "spline_log_likelihood": ll_spline,
        "LR_statistic": lr_statistic,
        "degrees_of_freedom": df_difference,
        "p_value": p_value,
    }


# ============================================================
# RELATIVE HAZARD PREDICTIONS
# ============================================================

def generate_predictions(
    df,
    spline_model,
    spline_design_info,
):

    age_min = float(
        df[AGE_COLUMN].min()
    )

    age_max = float(
        df[AGE_COLUMN].max()
    )

    age_values = np.linspace(
        age_min,
        age_max,
        100,
    )

    # Use the original training spline transformation.
    prediction_basis = build_design_matrices(
        [spline_design_info],
        {"age": age_values},
        return_type="dataframe",
    )[0]

    prediction_basis = pd.DataFrame(
        np.asarray(prediction_basis),
        columns=[
            f"Age_spline_{i + 1}"
            for i in range(prediction_basis.shape[1])
        ],
    )

    # Favorable reference group.
    prediction_basis["Intermediate_Normal"] = 0
    prediction_basis["Poor"] = 0

    prediction_basis = prediction_basis[
        spline_model.params_.index
    ]

    partial_hazard = (
        spline_model
        .predict_partial_hazard(prediction_basis)
        .to_numpy()
    )

    # Reference hazard at median age.
    reference_age = float(
        df[AGE_COLUMN].median()
    )

    reference_basis = build_design_matrices(
        [spline_design_info],
        {"age": [reference_age]},
        return_type="dataframe",
    )[0]

    reference_basis = pd.DataFrame(
        np.asarray(reference_basis),
        columns=[
            f"Age_spline_{i + 1}"
            for i in range(reference_basis.shape[1])
        ],
    )

    reference_basis["Intermediate_Normal"] = 0
    reference_basis["Poor"] = 0

    reference_basis = reference_basis[
        spline_model.params_.index
    ]

    reference_hazard = float(
        spline_model
        .predict_partial_hazard(reference_basis)
        .iloc[0]
    )

    relative_hazard = (
        partial_hazard / reference_hazard
    )

    predictions = pd.DataFrame({
        "age_years": age_values,
        "relative_hazard": relative_hazard,
    })

    return predictions


# ============================================================
# PLOT
# ============================================================

def create_plot(predictions):

    fig, ax = plt.subplots(figsize=(9, 6))

    ax.plot(
        predictions["age_years"],
        predictions["relative_hazard"],
        linewidth=2,
    )

    ax.axhline(
        1.0,
        linestyle="--",
        linewidth=1,
    )

    ax.set_xlabel("Age at diagnosis (years)")
    ax.set_ylabel("Relative hazard")
    ax.set_title(
        "Nonlinear Age Effect on Overall Survival"
    )

    ax.grid(
        True,
        alpha=0.25,
    )

    fig.tight_layout()

    fig.savefig(
        FIGURE_FILE,
        dpi=300,
        bbox_inches="tight",
    )

    plt.close(fig)


# ============================================================
# MAIN
# ============================================================

def main():

    TABLE_DIR.mkdir(
        parents=True,
        exist_ok=True,
    )

    FIGURE_DIR.mkdir(
        parents=True,
        exist_ok=True,
    )

    df = prepare_data()

    print(
        "\n========== AGE NONLINEARITY ANALYSIS =========="
    )

    print(f"Patients: {len(df)}")

    print(
        f"Deaths: {int(df[EVENT_COLUMN].sum())}"
    )

    print(
        f"Censored: {int((df[EVENT_COLUMN] == 0).sum())}"
    )

    print(
        f"Age range: {df[AGE_COLUMN].min():.0f}-"
        f"{df[AGE_COLUMN].max():.0f}"
    )

    print(
        f"Median age: {df[AGE_COLUMN].median():.1f}"
    )

    print(
        "Zero-day records:",
        int((df[TIME_COLUMN] == 0).sum()),
    )

    # --------------------------------------------------------
    # LINEAR MODEL
    # --------------------------------------------------------

    print("\nFitting linear-age Cox model...")

    linear_model, linear_data = fit_linear_model(df)

    # --------------------------------------------------------
    # SPLINE MODEL
    # --------------------------------------------------------

    print(
        "Fitting natural cubic spline Cox model..."
    )

    (
        spline_model,
        spline_data,
        spline_basis,
        spline_design_info,
    ) = fit_spline_model(df)

    # --------------------------------------------------------
    # MODEL COMPARISON
    # --------------------------------------------------------

    comparison = compare_models(
        linear_model,
        spline_model,
    )

    comparison_df = pd.DataFrame([
        comparison
    ])

    model_results = pd.DataFrame([
        {
            "model": "Linear age",
            "patients": len(df),
            "deaths": int(df[EVENT_COLUMN].sum()),
            "parameters": len(linear_model.params_),
            "log_likelihood": linear_model.log_likelihood_,
            "partial_AIC": linear_model.AIC_partial_,
            "concordance_index": linear_model.concordance_index_,
        },
        {
            "model": "Natural cubic spline age",
            "patients": len(df),
            "deaths": int(df[EVENT_COLUMN].sum()),
            "parameters": len(spline_model.params_),
            "log_likelihood": spline_model.log_likelihood_,
            "partial_AIC": spline_model.AIC_partial_,
            "concordance_index": spline_model.concordance_index_,
        },
    ])

    # --------------------------------------------------------
    # SAVE MODEL COEFFICIENTS
    # --------------------------------------------------------

    spline_summary = (
        spline_model.summary.reset_index()
    )

    spline_summary = spline_summary.rename(
        columns={
            spline_summary.columns[0]: "variable"
        }
    )

    # --------------------------------------------------------
    # GENERATE PREDICTIONS
    # --------------------------------------------------------

    predictions = generate_predictions(
        df,
        spline_model,
        spline_design_info,
    )

    # --------------------------------------------------------
    # SAVE OUTPUTS
    # --------------------------------------------------------

    model_results.to_csv(
        RESULT_FILE,
        index=False,
    )

    comparison_df.to_csv(
        LRT_FILE,
        index=False,
    )

    spline_summary.to_csv(
        COEF_FILE,
        index=False,
    )

    predictions.to_csv(
        PREDICTION_FILE,
        index=False,
    )

    create_plot(predictions)

    # --------------------------------------------------------
    # DISPLAY RESULTS
    # --------------------------------------------------------

    print(
        "\n========== MODEL COMPARISON =========="
    )

    print(
        model_results.to_string(index=False)
    )

    print(
        "\n========== LIKELIHOOD RATIO TEST =========="
    )

    print(
        comparison_df.to_string(index=False)
    )

    print(
        "\n========== SPLINE COEFFICIENTS =========="
    )

    print(
        spline_summary.to_string(index=False)
    )

    print(
        "\n========== RELATIVE HAZARD PREDICTIONS =========="
    )

    print(
        predictions.head(10).to_string(index=False)
    )

    print(
        "\n========== OUTPUT FILES =========="
    )

    print(RESULT_FILE)
    print(LRT_FILE)
    print(COEF_FILE)
    print(PREDICTION_FILE)
    print(FIGURE_FILE)

    print(
        "\nSTATUS: SUCCESS"
    )

    print(
        "=============================================="
    )


if __name__ == "__main__":
    main()
