"""Fetch TCGA-LAML open-access metadata from GDC."""

import json
import logging
from pathlib import Path

import pandas as pd
import requests

from gdc_client import GDC_BASE_URL

PROJECT_ID = "TCGA-LAML"
PAGE_SIZE = 100
OUTPUT_DIR = Path(__file__).resolve().parents[1] / "data" / "raw"
OUTPUT_FILE = OUTPUT_DIR / "gdc_file_metadata.csv"

logging.basicConfig(level=logging.INFO, format="%(levelname)s: %(message)s")


def fetch_metadata():
    filters = {
        "op": "and",
        "content": [
            {
                "op": "in",
                "content": {
                    "field": "cases.project.project_id",
                    "value": [PROJECT_ID]
                }
            },
            {
                "op": "in",
                "content": {
                    "field": "access",
                    "value": ["open"]
                }
            }
        ]
    }

    fields = ",".join([
        "file_id",
        "file_name",
        "data_category",
        "data_type",
        "access",
        "file_size",
        "analysis.workflow_type",
        "cases.submitter_id",
        "cases.samples.sample_type"
    ])

    records = []
    offset = 0

    while True:
        params = {
            "filters": json.dumps(filters),
            "fields": fields,
            "format": "JSON",
            "size": PAGE_SIZE,
            "from": offset
        }

        response = requests.get(
            f"{GDC_BASE_URL}/files",
            params=params,
            timeout=60
        )
        response.raise_for_status()

        data = response.json()["data"]
        hits = data["hits"]
        total = data["pagination"]["total"]

        for item in hits:
            cases = item.get("cases") or []
            case_ids = [
                case.get("submitter_id", "")
                for case in cases
            ]

            sample_types = [
                sample.get("sample_type", "")
                for case in cases
                for sample in case.get("samples", [])
            ]

            records.append({
                "file_id": item.get("file_id"),
                "file_name": item.get("file_name"),
                "data_category": item.get("data_category"),
                "data_type": item.get("data_type"),
                "access": item.get("access"),
                "file_size": item.get("file_size"),
                "workflow_type": (
                    item.get("analysis") or {}
                ).get("workflow_type"),
                "patient_ids": ";".join(case_ids),
                "sample_types": ";".join(sample_types)
            })

        logging.info("Retrieved %s of %s files", len(records), total)

        if not hits or len(records) >= total:
            break

        offset += len(hits)

    return records


def main():
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

    records = fetch_metadata()
    df = pd.DataFrame(records)

    df.to_csv(OUTPUT_FILE, index=False, encoding="utf-8-sig")

    print("\nGDC metadata retrieval completed.")
    print(f"Project: {PROJECT_ID}")
    print(f"Total files: {len(df)}")
    print(f"Output: {OUTPUT_FILE}")

    if not df.empty:
        print("\nFiles by data type:")
        print(df["data_type"].value_counts(dropna=False))

        print("\nFiles by data category:")
        print(df["data_category"].value_counts(dropna=False))


if __name__ == "__main__":
    main()
