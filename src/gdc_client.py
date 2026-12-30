"""Client for the NCI Genomic Data Commons API."""

import requests

GDC_BASE_URL = "https://api.gdc.cancer.gov"


def get_open_files(project_id="TCGA-LAML", page_size=100):
    """Retrieve open-access file metadata without downloading file contents."""

    filters = {
        "op": "and",
        "content": [
            {
                "op": "in",
                "content": {
                    "field": "cases.project.project_id",
                    "value": [project_id]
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

    params = {
        "filters": __import__("json").dumps(filters),
        "fields": (
            "file_id,file_name,data_category,data_type,"
            "access,file_size,analysis.workflow_type,"
            "cases.submitter_id,cases.samples.sample_type"
        ),
        "format": "JSON",
        "size": page_size,
        "from": 0
    }

    response = requests.get(
        f"{GDC_BASE_URL}/files",
        params=params,
        timeout=60
    )
    response.raise_for_status()

    result = response.json()
    return result["data"]["hits"], result["data"]["pagination"]


if __name__ == "__main__":
    files, pagination = get_open_files()

    print(f"Total matching files: {pagination['total']}")
    print(f"Files returned: {len(files)}")

    for item in files[:5]:
        print(item.get("file_name"), item.get("data_type"))
