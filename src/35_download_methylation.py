from pathlib import Path
import hashlib
import time
import requests
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]

MANIFEST = ROOT / "reports" / "methylation_450k_survival_manifest.csv"
OUTPUT_DIR = ROOT / "data" / "raw" / "methylation_450k"
REPORT_DIR = ROOT / "reports"

OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
REPORT_DIR.mkdir(parents=True, exist_ok=True)

REPORT_FILE = REPORT_DIR / "methylation_download_report.csv"

GDC_DATA_URL = "https://api.gdc.cancer.gov/data"
CHUNK_SIZE = 1024 * 1024


def calculate_md5(path):
    digest = hashlib.md5()

    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(CHUNK_SIZE), b""):
            digest.update(chunk)

    return digest.hexdigest()


def is_valid_file(path, expected_size, expected_md5):
    if not path.exists():
        return False

    if expected_size and path.stat().st_size != expected_size:
        return False

    if expected_md5:
        return calculate_md5(path).lower() == expected_md5.lower()

    return True


def download_file(session, file_id, destination):
    temporary = destination.with_suffix(destination.suffix + ".part")

    if temporary.exists():
        temporary.unlink()

    response = session.get(
        f"{GDC_DATA_URL}/{file_id}",
        stream=True,
        timeout=(30, 300)
    )

    response.raise_for_status()

    with open(temporary, "wb") as handle:
        for chunk in response.iter_content(chunk_size=CHUNK_SIZE):
            if chunk:
                handle.write(chunk)

    temporary.replace(destination)


def main():
    if not MANIFEST.exists():
        raise FileNotFoundError(MANIFEST)

    manifest = pd.read_csv(MANIFEST)

    required = {"file_id", "file_name", "file_size", "md5sum"}
    missing = required - set(manifest.columns)

    if missing:
        raise ValueError(f"Missing columns: {sorted(missing)}")

    if manifest["file_id"].duplicated().any():
        raise ValueError("Duplicate file IDs found in manifest")

    results = []

    session = requests.Session()
    session.headers.update({
        "User-Agent": "TCGA-LAML-MultiOmics-Research/1.0"
    })

    total = len(manifest)

    try:
        for index, row in manifest.iterrows():
            file_id = str(row["file_id"])
            file_name = Path(str(row["file_name"])).name

            expected_size = int(row["file_size"])
            expected_md5 = str(row["md5sum"])

            destination = OUTPUT_DIR / f"{file_id}_{file_name}"

            print(f"\n[{index + 1}/{total}] {file_name}")

            status = "failed"
            error = ""

            if is_valid_file(
                destination,
                expected_size,
                expected_md5
            ):
                status = "already_valid"
                print("  Existing file passed size and MD5 checks.")

            else:
                if destination.exists():
                    destination.unlink()

                for attempt in range(1, 4):
                    try:
                        print(f"  Download attempt {attempt}/3")

                        download_file(
                            session,
                            file_id,
                            destination
                        )

                        if not is_valid_file(
                            destination,
                            expected_size,
                            expected_md5
                        ):
                            raise ValueError(
                                "Downloaded file failed size or MD5 validation"
                            )

                        status = "success"
                        print("  Download and validation successful.")
                        break

                    except Exception as exc:
                        error = str(exc)
                        print("  Error:", error)

                        if destination.exists():
                            destination.unlink()

                        temporary = destination.with_suffix(
                            destination.suffix + ".part"
                        )

                        if temporary.exists():
                            temporary.unlink()

                        if attempt < 3:
                            time.sleep(3 * attempt)

            results.append({
                "file_id": file_id,
                "file_name": file_name,
                "patient_id": row.get("patient_id", ""),
                "expected_size": expected_size,
                "actual_size": (
                    destination.stat().st_size
                    if destination.exists()
                    else None
                ),
                "expected_md5": expected_md5,
                "actual_md5": (
                    calculate_md5(destination)
                    if destination.exists()
                    else None
                ),
                "status": status,
                "error": error,
                "local_path": str(destination) if destination.exists() else ""
            })

            pd.DataFrame(results).to_csv(
                REPORT_FILE,
                index=False,
                encoding="utf-8-sig"
            )

    finally:
        session.close()

    report = pd.DataFrame(results)

    print("\n========== DOWNLOAD SUMMARY ==========")
    print(report["status"].value_counts(dropna=False).to_string())

    successful = report[
        report["status"].isin(["success", "already_valid"])
    ]

    print("\nValidated files:", len(successful))
    print("Total files:", total)

    print(
        "Validated size (MB):",
        round(successful["actual_size"].sum() / (1024 ** 2), 2)
        if not successful.empty else 0
    )

    print("\nDownload report:", REPORT_FILE)

    if len(successful) != total:
        print("\nWARNING: Some files were not downloaded successfully.")
    else:
        print("\nAll methylation files passed validation.")


if __name__ == "__main__":
    main()
