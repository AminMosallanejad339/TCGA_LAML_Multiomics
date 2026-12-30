from pathlib import Path
import time
import requests
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]

SOURCE = ROOT / "reports" / "methylation_file_inventory.csv"
SURVIVAL = ROOT / "results" / "tables" / "survival_expression_matched.csv"

OUTPUT_DIR = ROOT / "reports"
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

MANIFEST_OUT = OUTPUT_DIR / "methylation_450k_survival_manifest.csv"
METADATA_OUT = OUTPUT_DIR / "methylation_gdc_platform_metadata.csv"

GDC_FILES_API = "https://api.gdc.cancer.gov/files"
BATCH_SIZE = 40


def get_survival_patients(path):
    df = pd.read_csv(path)

    if "patient_id" not in df.columns:
        raise ValueError("patient_id column not found in survival cohort")

    patients = set(
        df["patient_id"].dropna().astype(str).str.strip()
    )

    return {p for p in patients if p.startswith("TCGA-")}


def retrieve_gdc_batch(session, file_ids, batch_number, total_batches):
    filters = {
        "op": "in",
        "content": {
            "field": "file_id",
            "value": file_ids
        }
    }

    fields = [
        "file_id",
        "file_name",
        "file_size",
        "md5sum",
        "data_type",
        "data_category",
        "data_format",
        "platform",
        "access",
        "state",
        "analysis.workflow_type",
        "cases.submitter_id",
        "cases.samples.submitter_id",
        "cases.samples.sample_type",
        "cases.samples.portions.analytes.aliquots.submitter_id"
    ]

    payload = {
        "filters": filters,
        "fields": ",".join(fields),
        "expand": "analysis,cases.samples.portions.analytes.aliquots",
        "format": "JSON",
        "size": len(file_ids),
        "from": 0
    }

    for attempt in range(1, 4):
        try:
            response = session.post(
                GDC_FILES_API,
                json=payload,
                timeout=120
            )

            response.raise_for_status()

            data = response.json()["data"]
            hits = data["hits"]
            total = data["pagination"]["total"]

            print(
                f"Batch {batch_number}/{total_batches}: "
                f"{len(hits)}/{len(file_ids)} records returned"
            )

            if total != len(file_ids):
                print(
                    f"  WARNING: requested {len(file_ids)}, "
                    f"GDC reports {total}"
                )

            return hits

        except Exception as exc:
            print(
                f"  Batch {batch_number}, attempt {attempt}/3 "
                f"failed: {exc}"
            )

            if attempt == 3:
                raise

            time.sleep(3 * attempt)

    return []


def extract_metadata(hit):
    patient_ids = set()
    sample_ids = set()
    sample_types = set()
    aliquot_ids = set()

    for case in hit.get("cases", []) or []:
        patient = case.get("submitter_id")
        if patient:
            patient_ids.add(patient)

        for sample in case.get("samples", []) or []:
            sample_id = sample.get("submitter_id")
            if sample_id:
                sample_ids.add(sample_id)

            sample_type = sample.get("sample_type")
            if sample_type:
                sample_types.add(sample_type)

            for portion in sample.get("portions", []) or []:
                for analyte in portion.get("analytes", []) or []:
                    for aliquot in analyte.get("aliquots", []) or []:
                        aliquot_id = aliquot.get("submitter_id")
                        if aliquot_id:
                            aliquot_ids.add(aliquot_id)

    analysis = hit.get("analysis") or {}

    return {
        "file_id": hit.get("file_id"),
        "file_name": hit.get("file_name"),
        "file_size": hit.get("file_size"),
        "md5sum": hit.get("md5sum"),
        "data_type": hit.get("data_type"),
        "data_category": hit.get("data_category"),
        "data_format": hit.get("data_format"),
        "platform": hit.get("platform"),
        "access": hit.get("access"),
        "state": hit.get("state"),
        "workflow_type": analysis.get("workflow_type"),
        "patient_ids": ";".join(sorted(patient_ids)),
        "sample_ids": ";".join(sorted(sample_ids)),
        "sample_types": ";".join(sorted(sample_types)),
        "aliquot_ids": ";".join(sorted(aliquot_ids))
    }


def main():
    if not SOURCE.exists():
        raise FileNotFoundError(SOURCE)

    if not SURVIVAL.exists():
        raise FileNotFoundError(SURVIVAL)

    inventory = pd.read_csv(SOURCE)

    required = {
        "file_id",
        "file_name",
        "file_size",
        "patient_ids"
    }

    missing = required - set(inventory.columns)
    if missing:
        raise ValueError(
            f"Missing inventory columns: {sorted(missing)}"
        )

    survival_patients = get_survival_patients(SURVIVAL)

    file_ids = (
        inventory["file_id"]
        .dropna()
        .astype(str)
        .unique()
        .tolist()
    )

    print("Survival cohort patients:", len(survival_patients))
    print("Methylation inventory files:", len(inventory))
    print("Unique GDC file IDs:", len(file_ids))

    batches = [
        file_ids[i:i + BATCH_SIZE]
        for i in range(0, len(file_ids), BATCH_SIZE)
    ]

    session = requests.Session()
    all_hits = []

    for index, batch in enumerate(batches, start=1):
        hits = retrieve_gdc_batch(
            session,
            batch,
            index,
            len(batches)
        )
        all_hits.extend(hits)
        time.sleep(0.2)

    session.close()

    metadata = pd.DataFrame(
        [extract_metadata(hit) for hit in all_hits]
    )

    if metadata.empty:
        raise RuntimeError("GDC returned no metadata records")

    metadata = metadata.drop_duplicates(subset=["file_id"])

    returned_ids = set(metadata["file_id"].dropna().astype(str))
    requested_ids = set(file_ids)

    missing_ids = requested_ids - returned_ids
    unexpected_ids = returned_ids - requested_ids

    print("\n========== METADATA VALIDATION ==========")
    print("Requested unique IDs:", len(requested_ids))
    print("Returned unique IDs:", len(returned_ids))
    print("Missing IDs:", len(missing_ids))
    print("Unexpected IDs:", len(unexpected_ids))

    if missing_ids:
        print("Missing file IDs:")
        for file_id in sorted(missing_ids):
            print(file_id)

    if unexpected_ids:
        raise RuntimeError("Unexpected GDC file IDs returned")

    if missing_ids:
        raise RuntimeError(
            "Metadata retrieval incomplete. "
            "Manifest generation stopped."
        )

    metadata.to_csv(
        METADATA_OUT,
        index=False,
        encoding="utf-8-sig"
    )

    # Select only released, open HumanMethylation450 beta files.
    selected = metadata[
        (metadata["platform"] == "Illumina Human Methylation 450") &
        (metadata["data_type"] == "Methylation Beta Value") &
        (metadata["access"] == "open") &
        (metadata["state"] == "released")
    ].copy()

    selected["patient_list"] = (
        selected["patient_ids"]
        .fillna("")
        .apply(
            lambda value: [
                p.strip()
                for p in value.split(";")
                if p.strip()
            ]
        )
    )

    # Keep files belonging to the survival cohort.
    selected["matched_patients"] = selected["patient_list"].apply(
        lambda patients: sorted(set(patients) & survival_patients)
    )

    selected = selected[
        selected["matched_patients"].apply(len) > 0
    ].copy()

    selected["patient_id"] = selected["matched_patients"].apply(
        lambda patients: patients[0]
    )

    selected.drop(
        columns=["patient_list", "matched_patients"],
        inplace=True
    )

    duplicate_patients = selected[
        selected["patient_id"].duplicated(keep=False)
    ].sort_values("patient_id")

    if not duplicate_patients.empty:
        print("\nWARNING: Multiple 450K files found per patient:")
        print(
            duplicate_patients[
                [
                    "patient_id",
                    "file_id",
                    "file_name",
                    "aliquot_ids"
                ]
            ].to_string(index=False)
        )

    selected.to_csv(
        MANIFEST_OUT,
        index=False,
        encoding="utf-8-sig"
    )

    selected_patients = set(selected["patient_id"].dropna())
    missing_patients = survival_patients - selected_patients

    print("\n========== MANIFEST SUMMARY ==========")
    print("All GDC metadata records:", len(metadata))
    print("450K released/open files:", len(
        metadata[
            (metadata["platform"] == "Illumina Human Methylation 450") &
            (metadata["access"] == "open") &
            (metadata["state"] == "released")
        ]
    ))
    print("Selected survival-cohort files:", len(selected))
    print("Unique selected patients:", len(selected_patients))
    print("Survival patients:", len(survival_patients))
    print("Survival patients with 450K:", len(selected_patients))
    print("Survival patients without 450K:", len(missing_patients))
    print("Duplicate patient files:", len(duplicate_patients))

    if missing_patients:
        print("\nPatients without selected 450K:")
        for patient in sorted(missing_patients):
            print(patient)

    if not selected.empty:
        sizes = pd.to_numeric(
            selected["file_size"],
            errors="coerce"
        )

        print("\nFile sizes (MB):")
        print(
            (sizes / (1024 ** 2))
            .describe()
            .to_string()
        )

    print("\nSaved manifest:", MANIFEST_OUT)
    print("Saved metadata:", METADATA_OUT)


if __name__ == "__main__":
    main()
