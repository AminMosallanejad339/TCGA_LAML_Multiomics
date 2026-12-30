from pathlib import Path
import time
import requests
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
MANIFEST = ROOT / "data" / "raw" / "rna_download_manifest.csv"
OUT_DIR = ROOT / "data" / "raw" / "rna"
LOG_FILE = ROOT / "logs" / "rna_download_log.csv"

API = "https://api.gdc.cancer.gov/data"
OUT_DIR.mkdir(parents=True, exist_ok=True)
LOG_FILE.parent.mkdir(parents=True, exist_ok=True)

df = pd.read_csv(MANIFEST)
session = requests.Session()

results = []

print(f"Starting download of {len(df)} RNA files...")
print(f"Destination: {OUT_DIR}")

for index, row in df.iterrows():
    file_id = str(row["file_id"])
    file_name = Path(str(row["file_name"])).name
    expected_size = int(row["file_size"])

    destination = OUT_DIR / file_name
    temp_file = destination.with_suffix(destination.suffix + ".part")

    if destination.exists() and destination.stat().st_size == expected_size:
        print(f"[{index + 1}/{len(df)}] Already downloaded: {file_name}")
        results.append({
            "file_id": file_id,
            "file_name": file_name,
            "status": "skipped_existing",
            "size": destination.stat().st_size
        })
        continue

    success = False
    error_message = ""

    for attempt in range(1, 4):
        try:
            if temp_file.exists():
                temp_file.unlink()

            print(
                f"[{index + 1}/{len(df)}] Downloading "
                f"{file_name} (attempt {attempt}/3)"
            )

            with session.get(
                f"{API}/{file_id}",
                stream=True,
                timeout=(30, 180)
            ) as response:
                response.raise_for_status()

                with open(temp_file, "wb") as handle:
                    for chunk in response.iter_content(chunk_size=1024 * 1024):
                        if chunk:
                            handle.write(chunk)

            actual_size = temp_file.stat().st_size

            if actual_size != expected_size:
                raise ValueError(
                    f"Size mismatch: expected {expected_size}, "
                    f"received {actual_size}"
                )

            temp_file.replace(destination)
            success = True
            print(f"  OK ({actual_size / 1024**2:.2f} MB)")
            break

        except Exception as exc:
            error_message = str(exc)
            print(f"  ERROR: {error_message}")

            if temp_file.exists():
                temp_file.unlink()

            time.sleep(3 * attempt)

    results.append({
        "file_id": file_id,
        "file_name": file_name,
        "status": "success" if success else "failed",
        "size": destination.stat().st_size if success else 0,
        "error": error_message
    })

    pd.DataFrame(results).to_csv(
        LOG_FILE, index=False, encoding="utf-8-sig"
    )

    time.sleep(0.2)

session.close()

result_df = pd.DataFrame(results)
result_df.to_csv(LOG_FILE, index=False, encoding="utf-8-sig")

print("\n========== DOWNLOAD SUMMARY ==========")
print(result_df["status"].value_counts())
print("Successful/skipped:", result_df["status"].isin(
    ["success", "skipped_existing"]
).sum())
print("Failed:", (result_df["status"] == "failed").sum())
print("Log:", LOG_FILE)
