from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]

MANIFEST = ROOT / "reports" / "methylation_450k_survival_manifest.csv"
DATA_DIR = ROOT / "data" / "raw" / "methylation_450k"
OUTPUT_DIR = ROOT / "results" / "tables"
REPORT_DIR = ROOT / "reports"

OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
REPORT_DIR.mkdir(parents=True, exist_ok=True)

PROBE_OUT = OUTPUT_DIR / "methylation_probe_missingness.csv"
SAMPLE_OUT = OUTPUT_DIR / "methylation_sample_missingness.csv"
SUMMARY_OUT = REPORT_DIR / "methylation_missingness_summary.csv"

THRESHOLDS = [0.01, 0.05, 0.10, 0.15, 0.20, 0.30]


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
        raise ValueError(f"Duplicate CpG IDs in {file_name}")

    return df


def main():
    manifest = pd.read_csv(MANIFEST)

    print("Samples:", len(manifest))

    reference = read_cg_file(manifest.iloc[0])
    reference_ids = reference["probe_id"].to_numpy()

    n_probes = len(reference_ids)
    n_samples = len(manifest)

    missing_counts = np.zeros(n_probes, dtype=np.uint16)
    sample_results = []

    reference_set = set(reference_ids)

    for index, row in manifest.iterrows():
        patient_id = str(row["patient_id"])

        print(f"[{index + 1}/{n_samples}] {patient_id}")

        df = read_cg_file(row)

        current_ids = df["probe_id"].to_numpy()

        if len(current_ids) != n_probes:
            raise ValueError(
                f"Probe count mismatch for {patient_id}: "
                f"{len(current_ids)} vs {n_probes}"
            )

        if set(current_ids) != reference_set:
            raise ValueError(
                f"Probe ID set mismatch for {patient_id}"
            )

        # Align beta values to the reference probe order.
        aligned = df.set_index("probe_id").reindex(reference_ids)

        beta = aligned["beta_value"].to_numpy(dtype=np.float32)
        missing = ~np.isfinite(beta)

        missing_counts += missing.astype(np.uint16)

        sample_results.append({
            "patient_id": patient_id,
            "total_cg_probes": n_probes,
            "missing_cg_probes": int(missing.sum()),
            "observed_cg_probes": int((~missing).sum()),
            "missing_percent": 100 * missing.mean()
        })

    missing_rate = missing_counts / n_samples

    probe_results = pd.DataFrame({
        "probe_id": reference_ids,
        "missing_samples": missing_counts,
        "observed_samples": n_samples - missing_counts,
        "missing_rate": missing_rate,
        "missing_percent": 100 * missing_rate
    })

    probe_results.to_csv(
        PROBE_OUT,
        index=False,
        encoding="utf-8-sig"
    )

    sample_df = pd.DataFrame(sample_results)

    sample_df.to_csv(
        SAMPLE_OUT,
        index=False,
        encoding="utf-8-sig"
    )

    threshold_results = []

    for threshold in THRESHOLDS:
        retained = int((missing_rate <= threshold).sum())

        threshold_results.append({
            "max_missing_rate": threshold,
            "max_missing_percent": threshold * 100,
            "retained_probes": retained,
            "removed_probes": n_probes - retained,
            "retained_percent": 100 * retained / n_probes
        })

    threshold_df = pd.DataFrame(threshold_results)

    threshold_df.to_csv(
        SUMMARY_OUT,
        index=False,
        encoding="utf-8-sig"
    )

    print("\n========== PROBE MISSINGNESS ==========")
    print("Total CpG probes:", n_probes)
    print("Total samples:", n_samples)

    print("\nMissing rate distribution:")
    print(probe_results["missing_percent"].describe().to_string())

    print("\nProbes with no missing values:",
          int((missing_counts == 0).sum()))

    print("Probes missing in all samples:",
          int((missing_counts == n_samples).sum()))

    print("\n========== FILTERING THRESHOLDS ==========")
    print(threshold_df.to_string(index=False))

    print("\n========== SAMPLE MISSINGNESS ==========")
    print(sample_df["missing_percent"].describe().to_string())

    print("\nHighest missingness samples:")
    print(
        sample_df.sort_values(
            "missing_percent",
            ascending=False
        ).head(10).to_string(index=False)
    )

    print("\nSaved:")
    print(PROBE_OUT)
    print(SAMPLE_OUT)
    print(SUMMARY_OUT)


if __name__ == "__main__":
    main()
