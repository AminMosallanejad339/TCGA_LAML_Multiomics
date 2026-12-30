
from pathlib import Path
import pandas as pd
import numpy as np


# ============================================================
# CONFIGURATION
# ============================================================

ROOT = Path(__file__).resolve().parents[1]

RNA_DIR = ROOT / "data" / "raw" / "rna"
TABLE_DIR = ROOT / "results" / "tables"

INPUT_FILE = TABLE_DIR / "adjusted_gene_cox_results.csv"

OUTPUT_FILE = (
    TABLE_DIR / "adjusted_gene_cox_annotated.csv"
)

TOP_GENES_FILE = (
    TABLE_DIR / "top_adjusted_genes_annotated.csv"
)

ANNOTATION_QC_FILE = (
    TABLE_DIR / "gene_annotation_qc.csv"
)


# ============================================================
# HELPERS
# ============================================================

def base_ensembl_id(value):
    """
    Remove Ensembl version suffix.

    Example:
    ENSG00000171794.4 -> ENSG00000171794
    """

    if pd.isna(value):
        return None

    return str(value).strip().split(".")[0]


# ============================================================
# LOAD GENCODE ANNOTATION
# ============================================================

def load_annotation():

    files = sorted(
        RNA_DIR.glob("*.tsv")
    )

    if not files:
        raise FileNotFoundError(
            f"No RNA TSV files found in {RNA_DIR}"
        )

    annotation_file = files[0]

    print("\n========== GENE ANNOTATION ==========")
    print(f"Annotation source: {annotation_file.name}")

    annotation = pd.read_csv(
        annotation_file,
        sep="\t",
        comment="#",
        usecols=["gene_id", "gene_name"],
        dtype=str
    )

    annotation = annotation.dropna(
        subset=["gene_id"]
    ).copy()

    annotation["gene_id_base"] = (
        annotation["gene_id"].apply(base_ensembl_id)
    )

    annotation["gene_name"] = (
        annotation["gene_name"]
        .fillna("")
        .astype(str)
        .str.strip()
    )

    # Keep only Ensembl gene identifiers.
    annotation = annotation[
        annotation["gene_id_base"].str.startswith(
            "ENSG",
            na=False
        )
    ].copy()

    # Remove duplicate mappings.
    annotation = annotation[
        ["gene_id_base", "gene_name"]
    ].drop_duplicates()

    # Check whether one Ensembl ID maps to conflicting names.
    conflicts = (
        annotation.groupby("gene_id_base")["gene_name"]
        .nunique()
    )

    conflicts = conflicts[conflicts > 1]

    if len(conflicts) > 0:
        raise ValueError(
            "Conflicting gene-name mappings detected for "
            f"{len(conflicts)} Ensembl IDs."
        )

    annotation = annotation.drop_duplicates(
        subset=["gene_id_base"]
    )

    print(f"Annotated Ensembl genes: {len(annotation)}")

    return annotation


# ============================================================
# ANNOTATE COX RESULTS
# ============================================================

def annotate_results(annotation):

    if not INPUT_FILE.exists():
        raise FileNotFoundError(
            f"Missing input: {INPUT_FILE}"
        )

    results = pd.read_csv(INPUT_FILE)

    required = [
        "gene_id",
        "analysis",
        "status",
        "gene_HR_per_1SD",
        "gene_CI_lower",
        "gene_CI_upper",
        "gene_p_value",
        "gene_FDR_BH"
    ]

    missing = [
        col for col in required
        if col not in results.columns
    ]

    if missing:
        raise ValueError(
            f"Missing result columns: {missing}"
        )

    results["gene_id_base"] = (
        results["gene_id"].apply(base_ensembl_id)
    )

    results = results.merge(
        annotation,
        on="gene_id_base",
        how="left",
        validate="many_to_one"
    )

    results["annotation_status"] = np.where(
        results["gene_name"].notna()
        & results["gene_name"].ne(""),
        "annotated",
        "not_found"
    )

    results["gene_symbol"] = results["gene_name"]

    results.to_csv(
        OUTPUT_FILE,
        index=False
    )

    return results


# ============================================================
# CREATE TOP GENE TABLE
# ============================================================

def create_top_gene_table(results):

    main = results[
        (results["analysis"] == "all_records")
        & (results["status"] == "success")
    ].copy()

    main = main.sort_values(
        ["gene_FDR_BH", "gene_p_value"]
    )

    columns = [
        "screening_rank",
        "gene_id",
        "gene_symbol",
        "gene_name",
        "gene_HR_per_1SD",
        "gene_CI_lower",
        "gene_CI_upper",
        "gene_p_value",
        "gene_FDR_BH",
        "concordance_index",
        "n_patients",
        "n_events",
        "annotation_status"
    ]

    columns = [
        col for col in columns
        if col in main.columns
    ]

    top = main[columns].copy()

    top.to_csv(
        TOP_GENES_FILE,
        index=False
    )

    return top


# ============================================================
# ANNOTATION QUALITY CONTROL
# ============================================================

def create_annotation_qc(results):

    main = results[
        results["analysis"] == "all_records"
    ].copy()

    total = len(main)

    annotated = (
        main["annotation_status"] == "annotated"
    ).sum()

    missing = total - annotated

    summary = pd.DataFrame([{
        "analysis": "all_records",
        "total_gene_models": total,
        "annotated_gene_models": int(annotated),
        "unannotated_gene_models": int(missing),
        "annotation_percentage": (
            100 * annotated / total if total else np.nan
        ),
        "annotation_source": "GDC STAR Counts / GENCODE v36"
    }])

    summary.to_csv(
        ANNOTATION_QC_FILE,
        index=False
    )

    return summary


# ============================================================
# MAIN
# ============================================================

def main():

    annotation = load_annotation()

    results = annotate_results(annotation)

    top = create_top_gene_table(results)

    qc = create_annotation_qc(results)

    print("\n========== ANNOTATION QC ==========")
    print(qc.to_string(index=False))

    print("\n========== TOP 20 ADJUSTED GENES ==========")

    display_columns = [
        col for col in [
            "screening_rank",
            "gene_id",
            "gene_symbol",
            "gene_HR_per_1SD",
            "gene_CI_lower",
            "gene_CI_upper",
            "gene_p_value",
            "gene_FDR_BH"
        ]
        if col in top.columns
    ]

    print(
        top[display_columns]
        .head(20)
        .to_string(index=False)
    )

    print("\nSaved files:")
    print(OUTPUT_FILE)
    print(TOP_GENES_FILE)
    print(ANNOTATION_QC_FILE)

    print("\nSTATUS: SUCCESS")
    print("====================================")


if __name__ == "__main__":
    main()
