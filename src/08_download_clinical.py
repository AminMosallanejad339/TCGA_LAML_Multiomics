
from pathlib import Path
import requests
import time

# ============================================================
# Configuration
# ============================================================

ROOT = Path(__file__).resolve().parents[1]
RAW_DIR = ROOT / "data" / "raw"

FILE_ID = "c07a64a0-7588-4653-95ef-982b41a1a804"
FILE_NAME = "nationwidechildrens.org_clinical_patient_laml.txt"

URL = f"https://api.gdc.cancer.gov/data/{FILE_ID}"
OUTPUT_FILE = RAW_DIR / FILE_NAME

EXPECTED_SIZE = 313180
MAX_RETRIES = 3

# ============================================================
# Prepare output directory
# ============================================================

RAW_DIR.mkdir(parents=True, exist_ok=True)

print("\n========== CLINICAL DATA DOWNLOAD ==========")
print(f"File: {FILE_NAME}")
print(f"GDC ID: {FILE_ID}")

# ============================================================
# Download with retries
# ============================================================

if OUTPUT_FILE.exists():
    existing_size = OUTPUT_FILE.stat().st_size

    if existing_size == EXPECTED_SIZE:
        print("\nFile already exists with expected size.")
        print(f"Path: {OUTPUT_FILE}")
        print("STATUS: SKIPPED")
        raise SystemExit(0)

    print("\nExisting file has unexpected size.")
    print("It will be downloaded again.")

for attempt in range(1, MAX_RETRIES + 1):

    try:
        print(f"\nDownload attempt {attempt}/{MAX_RETRIES}")

        with requests.get(
            URL,
            stream=True,
            timeout=(30, 180)
        ) as response:

            response.raise_for_status()

            temp_file = OUTPUT_FILE.with_suffix(
                OUTPUT_FILE.suffix + ".part"
            )

            downloaded = 0

            with open(temp_file, "wb") as file:

                for chunk in response.iter_content(
                    chunk_size=1024 * 1024
                ):
                    if chunk:
                        file.write(chunk)
                        downloaded += len(chunk)

            if downloaded == 0:
                raise ValueError("Downloaded file is empty.")

            if downloaded != EXPECTED_SIZE:
                raise ValueError(
                    f"Size mismatch: expected {EXPECTED_SIZE}, "
                    f"received {downloaded} bytes."
                )

            temp_file.replace(OUTPUT_FILE)

        print("\nDownload completed successfully.")
        print(f"Downloaded bytes: {downloaded}")
        print(f"Saved to: {OUTPUT_FILE}")
        print("STATUS: SUCCESS")
        break

    except Exception as error:

        print(f"Download error: {error}")

        temp_file = OUTPUT_FILE.with_suffix(
            OUTPUT_FILE.suffix + ".part"
        )

        if temp_file.exists():
            temp_file.unlink()

        if attempt == MAX_RETRIES:
            raise RuntimeError(
                "Clinical file download failed after all retries."
            ) from error

        time.sleep(5)

# ============================================================
# Final validation
# ============================================================

if not OUTPUT_FILE.exists():
    raise FileNotFoundError("Downloaded clinical file not found.")

final_size = OUTPUT_FILE.stat().st_size

if final_size != EXPECTED_SIZE:
    raise ValueError("Final file size validation failed.")

print("\n========== FINAL VALIDATION ==========")
print(f"File exists: {OUTPUT_FILE.exists()}")
print(f"File size: {final_size:,} bytes")
print("Validation: PASSED")
print("======================================\n")
