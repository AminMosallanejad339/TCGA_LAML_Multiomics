
import pandas as pd
import pytest

from src.validation import (
    RISK_COL,
    validate_survival_dataframe,
    validate_risk_groups,
    validate_gene_cox_results,
    validate_gene_km_results,
    validate_pca_alignment,
    validate_crossomics_correlations,
    validate_bootstrap_results,
)


def make_pca_data(patient_ids):
    data = {"patient_id": patient_ids}

    for i in range(1, 11):
        data[f"PC{i}"] = [float(j + i) for j in range(len(patient_ids))]

    return pd.DataFrame(data)


def test_valid_survival_dataframe():
    df = pd.DataFrame({
        "OS_time_days": [100, 200, 300],
        "OS_event": [1, 0, 1],
    })

    assert validate_survival_dataframe(df)


def test_invalid_survival_event():
    df = pd.DataFrame({
        "OS_time_days": [100, 200],
        "OS_event": [1, 2],
    })

    with pytest.raises(ValueError):
        validate_survival_dataframe(df)


def test_valid_cytogenetic_risk_groups():
    df = pd.DataFrame({
        RISK_COL: [
            "Favorable",
            "Intermediate/Normal",
            "Poor",
        ]
    })

    assert validate_risk_groups(df)


def test_valid_gene_cox_results():
    df = pd.DataFrame({
        "gene_id": ["GENE1", "GENE2"],
        "gene_HR_per_1SD": [1.5, 0.7],
        "gene_FDR_BH": [0.01, 0.04],
    })

    assert validate_gene_cox_results(df)


def test_invalid_gene_cox_fdr():
    df = pd.DataFrame({
        "gene_id": ["GENE1"],
        "gene_HR_per_1SD": [1.5],
        "gene_FDR_BH": [1.5],
    })

    with pytest.raises(ValueError):
        validate_gene_cox_results(df)


def test_valid_gene_km_results():
    df = pd.DataFrame({
        "gene_symbol": ["GENE1", "GENE2"],
        "logrank_p_value": [0.001, 0.2],
        "logrank_FDR_BH": [0.01, 0.3],
    })

    assert validate_gene_km_results(df)


def test_valid_rna_methylation_pca_alignment():
    patients = ["P1", "P2", "P3"]

    rna = make_pca_data(patients)
    methylation = make_pca_data(patients)

    assert validate_pca_alignment(rna, methylation)


def test_invalid_rna_methylation_pca_alignment():
    rna = make_pca_data(["P1", "P2", "P3"])
    methylation = make_pca_data(["P1", "P2", "P4"])

    with pytest.raises(ValueError):
        validate_pca_alignment(rna, methylation)


def test_valid_adjusted_crossomics_correlations():
    df = pd.DataFrame({
        "adjusted_partial_r": [0.4] * 100,
        "adjusted_FDR_BH": [0.01] * 100,
    })

    assert validate_crossomics_correlations(df)


def test_valid_bootstrap_robustness():
    df = pd.DataFrame({
        "original_FDR_significant": [True, True],
        "bootstrap_CI_excludes_zero": [True, True],
        "sign_consistency_percent": [100.0, 99.8],
    })

    assert validate_bootstrap_results(df)


def test_invalid_bootstrap_robustness():
    df = pd.DataFrame({
        "original_FDR_significant": [True],
        "bootstrap_CI_excludes_zero": [False],
        "sign_consistency_percent": [90.0],
    })

    with pytest.raises(ValueError):
        validate_bootstrap_results(df)
