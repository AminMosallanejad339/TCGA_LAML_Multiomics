from pathlib import Path
import pandas as pd
import numpy as np

ROOT = Path(__file__).resolve().parents[1]

DATA_DIR = ROOT / "data" / "raw" / "methylation_450k"
MANIFEST = ROOT / "reports" / "methylation_450k_survival_manifest.csv"
DOWNLOAD_REPORT = ROOT / "reports" / "methylation_download_report.csv"
OUTPUT_DIR = ROOT / "results" / "tables"
REPORT_DIR = ROOT / "reports"

OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
REPORT_DIR.mkdir(parents=True, exist_ok=True)

QC_OUT = OUTPUT_DIR / "methylation_sample_qc.csv"
SUMMARY_OUT = REPORT_DIR / "methylation_qc_summary.csv"
PROBE_OUT = OUTPUT_DIR / "methylation_probe_type_summary.csv"


def inspect_file(row):
    file_id = str(row["file_id"])
    file_name = Path(str(row["file_name"])).name
    patient_id = str(row["patient_id"])

    path = DATA_DIR / f"{file_id}_{file_name}"

    result = {
        "file_id": file_id,
        "patient_id": patient_id,
        "file_name": file_name,
        "exists": path.exists(),
        "status": "failed"
    }

    if not path.exists():
        result["status"] = "missing_file"
        return result, None

    try:
        df = pd.read_csv(
            path,
            sep="\t",
            header=None,
            names=["probe_id", "beta_value"],
            dtype={"probe_id": "string"},
            na_values=["NA", "NaN", "nan", ""],
            keep_default_na=True
        )

        if df.shape[1] != 2:
            result["status"] = "invalid_column_count"
            return result, None

        df["probe_id"] = df["probe_id"].str.strip()
        df["beta_value"] = pd.to_numeric(
            df["beta_value"],
            errors="coerce"
        )

        probe = df["probe_id"].fillna("")

        cg_mask = probe.str.startswith("cg")
        ch_mask = probe.str.startswith("ch")
        ctl_mask = probe.str.startswith("ctl")
        rs_mask = probe.str.startswith("rs")

        beta = df["beta_value"]
        valid_beta = beta.notna() & np.isfinite(beta)
        invalid_beta = valid_beta & ((beta < 0) | (beta > 1))

        duplicate_count = int(
            df.loc[cg_mask, "probe_id"].duplicated().sum()
        )

        cg = df.loc[cg_mask].copy()
        cg_valid = cg["beta_value"].notna() & np.isfinite(
            cg["beta_value"]
        )

        result.update({
            "total_rows": len(df),
            "cg_probes": int(cg_mask.sum()),
            "ch_probes": int(ch_mask.sum()),
            "ctl_probes": int(ctl_mask.sum()),
            "rs_probes": int(rs_mask.sum()),
            "other_probes": int(
                len(df) - cg_mask.sum() - ch_mask.sum()
                - ctl_mask.sum() - rs_mask.sum()
            ),
            "valid_beta_values": int(valid_beta.sum()),
            "missing_beta_values": int(beta.isna().sum()),
            "invalid_beta_values": int(invalid_beta.sum()),
            "cg_valid_beta_values": int(cg_valid.sum()),
            "cg_missing_beta_values": int(cg["beta_value"].isna().sum()),
            "duplicate_cg_probe_ids": duplicate_count,
            "cg_missing_percent": (
                100 * cg["beta_value"].isna().mean()
                if len(cg) else np.nan
            ),
            "cg_beta_min": cg["beta_value"].min(),
            "cg_beta_max": cg["beta_value"].max(),
            "status": "passed"
        })

        return result, df

    except Exception as exc:
        result["status"] = "read_error"
        result["error"] = str(exc)
        return result, None


def main():
    manifest = pd.read_csv(MANIFEST)
    download = pd.read_csv(DOWNLOAD_REPORT)

    if len(manifest) != 137:
        print("WARNING: Expected 137 manifest rows, found", len(manifest))

    valid_downloads = download[
        download["status"].isin(["success", "already_valid"])
    ]

    valid_ids = set(valid_downloads["file_id"].astype(str))
    manifest_ids = set(manifest["file_id"].astype(str))

    print("Manifest files:", len(manifest_ids))
    print("Validated downloads:", len(valid_ids))
    print("Missing from download report:", len(manifest_ids - valid_ids))

    results = []
    probe_summaries = []

    for index, row in manifest.iterrows():
        print(
            f"[{index + 1}/{len(manifest)}] "
            f"{row['patient_id']}"
        )

        result, df = inspect_file(row)
        results.append(result)

        if df is not None:
            counts = (
                df["probe_id"]
                .fillna("")
                .str[:2]
                .value_counts()
            )

            for probe_type, count in counts.items():
                probe_summaries.append({
                    "file_id": result["file_id"],
                    "patient_id": result["patient_id"],
                    "probe_type": probe_type,
                    "count": int(count)
                })

    qc = pd.DataFrame(results)

    qc.to_csv(
        QC_OUT,
        index=False,
        encoding="utf-8-sig"
    )

    probe_summary = pd.DataFrame(probe_summaries)

    probe_summary.to_csv(
        PROBE_OUT,
        index=False,
        encoding="utf-8-sig"
    )

    passed = qc[qc["status"] == "passed"]

    summary = {
        "manifest_samples": len(manifest),
        "samples_passed": len(passed),
        "samples_failed": len(qc) - len(passed),
        "total_cg_probes": (
            int(passed["cg_probes"].sum())
            if not passed.empty else 0
        ),
        "mean_cg_probes_per_sample": (
            passed["cg_probes"].mean()
            if not passed.empty else np.nan
        ),
        "mean_cg_missing_percent": (
            passed["cg_missing_percent"].mean()
            if not passed.empty else np.nan
        ),
        "total_invalid_beta_values": (
            int(passed["invalid_beta_values"].sum())
            if not passed.empty else 0
        ),
        "total_duplicate_cg_probe_ids": (
            int(passed["duplicate_cg_probe_ids"].sum())
            if not passed.empty else 0
        )
    }

    pd.DataFrame([summary]).to_csv(
        SUMMARY_OUT,
        index=False,
        encoding="utf-8-sig"
    )

    print("\n========== METHYLATION QC SUMMARY ==========")

    for key, value in summary.items():
        print(f"{key}: {value}")

    print("\nSample status:")
    print(qc["status"].value_counts().to_string())

    if not passed.empty:
        print("\nCG probe count distribution:")
        print(passed["cg_probes"].describe().to_string())

        print("\nCG missing percentage distribution:")
        print(
            passed["cg_missing_percent"].describe().to_string()
        )

    print("\nSaved:")
    print(QC_OUT)
    print(SUMMARY_OUT)
    print(PROBE_OUT)


if __name__ == "__main__":
    main()
