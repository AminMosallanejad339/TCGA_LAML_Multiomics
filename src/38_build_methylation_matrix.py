from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]

MANIFEST = ROOT / "reports" / "methylation_450k_survival_manifest.csv"
DATA_DIR = ROOT / "data" / "raw" / "methylation_450k"

PROBE_QC = ROOT / "results" / "tables" / "methylation_probe_missingness.csv"
OUTPUT_DIR = ROOT / "data" / "processed"
TABLE_DIR = ROOT / "results" / "tables"
REPORT_DIR = ROOT / "reports"

OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
TABLE_DIR.mkdir(parents=True, exist_ok=True)
REPORT_DIR.mkdir(parents=True, exist_ok=True)

MATRIX_OUT = OUTPUT_DIR / "methylation_beta_450k_5pct.npz"
SAMPLE_QC_OUT = TABLE_DIR / "methylation_filtered_sample_qc.csv"
SUMMARY_OUT = REPORT_DIR / "methylation_matrix_summary.csv"

MAX_MISSING_RATE = 0.05


def read_cg_file(row):
    file_id = str(row["file_id"])
    file_name = Path(str(row["file_name"])).name
    path = DATA_DIR / f"{file_id}_{file_name}"

    if not path.exists():
        raise FileNotFoundError(path)

    df = pd.read_csv(
        path,
        sep="\t",
        header=None,
        names=["probe_id", "beta_value"],
        dtype={"probe_id": "string"},
        na_values=["NA", "NaN", "nan", ""]
    )

    df["probe_id"] = df["probe_id"].str.strip()
    df["beta_value"] = pd.to_numeric(
        df["beta_value"],
        errors="coerce"
    )

    df = df[
        df["probe_id"].str.startswith("cg", na=False)
    ].copy()

    if df["probe_id"].duplicated().any():
        raise ValueError(f"Duplicate CpG IDs: {file_name}")

    return df


def main():
    manifest = pd.read_csv(MANIFEST)
    probe_qc = pd.read_csv(PROBE_QC)

    print("Manifest samples:", len(manifest))

    # Select probes with no more than 5% missingness.
    selected = probe_qc[
        probe_qc["missing_rate"] <= MAX_MISSING_RATE
    ].copy()

    probe_ids = selected["probe_id"].astype(str).to_numpy()

    if len(probe_ids) == 0:
        raise RuntimeError("No probes passed the missingness filter")

    if len(set(probe_ids)) != len(probe_ids):
        raise ValueError("Duplicate probe IDs in filtered probe list")

    patient_ids = manifest["patient_id"].astype(str).to_numpy()

    if len(set(patient_ids)) != len(patient_ids):
        raise ValueError("Duplicate patient IDs in manifest")

    n_probes = len(probe_ids)
    n_samples = len(manifest)

    print("Selected probes:", n_probes)
    print("Maximum missingness:", MAX_MISSING_RATE)
    print("Matrix dimensions:", n_probes, "x", n_samples)

    # Float32 reduces memory use.
    matrix = np.full(
        (n_probes, n_samples),
        np.nan,
        dtype=np.float32
    )

    probe_index = {
        probe_id: i
        for i, probe_id in enumerate(probe_ids)
    }

    sample_results = []

    for sample_index, row in manifest.iterrows():
        patient_id = str(row["patient_id"])

        print(f"[{sample_index + 1}/{n_samples}] {patient_id}")

        df = read_cg_file(row)

        # Keep only probes selected by the missingness filter.
        df = df[df["probe_id"].isin(probe_index)].copy()

        row_indices = df["probe_id"].map(probe_index).to_numpy()
        values = df["beta_value"].to_numpy(dtype=np.float32)

        if len(row_indices) != n_probes:
            raise ValueError(
                f"Probe count mismatch for {patient_id}: "
                f"{len(row_indices)} vs {n_probes}"
            )

        if len(np.unique(row_indices)) != n_probes:
            raise ValueError(
                f"Duplicate or missing selected probe IDs for {patient_id}"
            )

        matrix[row_indices, sample_index] = values

        observed = np.isfinite(values)

        sample_results.append({
            "patient_id": patient_id,
            "total_filtered_probes": n_probes,
            "observed_probes": int(observed.sum()),
            "missing_probes": int((~observed).sum()),
            "missing_percent": 100 * (~observed).mean()
        })

    # Final numerical validation.
    finite_values = matrix[np.isfinite(matrix)]

    if finite_values.size == 0:
        raise RuntimeError("Matrix contains no valid beta values")

    if np.any((finite_values < 0) | (finite_values > 1)):
        raise ValueError("Out-of-range beta values detected")

    sample_qc = pd.DataFrame(sample_results)

    # Save compressed matrix with identifiers.
    np.savez_compressed(
        MATRIX_OUT,
        beta=matrix,
        probe_ids=probe_ids,
        patient_ids=patient_ids
    )

    sample_qc.to_csv(
        SAMPLE_QC_OUT,
        index=False,
        encoding="utf-8-sig"
    )

    summary = {
        "n_samples": n_samples,
        "n_probes_before_filtering": len(probe_qc),
        "n_probes_after_filtering": n_probes,
        "max_missing_rate": MAX_MISSING_RATE,
        "matrix_rows": n_probes,
        "matrix_columns": n_samples,
        "total_matrix_values": int(matrix.size),
        "observed_values": int(finite_values.size),
        "missing_values": int(np.isnan(matrix).sum()),
        "missing_percent": 100 * np.isnan(matrix).mean(),
        "beta_min": float(finite_values.min()),
        "beta_max": float(finite_values.max()),
        "matrix_dtype": str(matrix.dtype)
    }

    pd.DataFrame([summary]).to_csv(
        SUMMARY_OUT,
        index=False,
        encoding="utf-8-sig"
    )

    print("\n========== MATRIX SUMMARY ==========")

    for key, value in summary.items():
        print(f"{key}: {value}")

    print("\nFiltered sample missingness:")
    print(sample_qc["missing_percent"].describe().to_string())

    print("\nSaved matrix:", MATRIX_OUT)
    print("Saved sample QC:", SAMPLE_QC_OUT)
    print("Saved summary:", SUMMARY_OUT)


if __name__ == "__main__":
    main()
