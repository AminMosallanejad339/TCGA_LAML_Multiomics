# TCGA-LAML Integrative Multi-Omics Analysis Pipeline







An end-to-end computational biology pipeline for the analysis and integration of RNA sequencing, DNA methylation, and clinical survival data from The Cancer Genome Atlas Acute Myeloid Leukemia cohort (TCGA-LAML).

**Repository:** [AminMosallanejad339/TCGA_LAML_Multiomics](https://github.com/AminMosallanejad339/TCGA_LAML_Multiomics)
**Release:** [v1.0.0](https://github.com/AminMosallanejad339/TCGA_LAML_Multiomics/releases/tag/v1.0.0)
**Archived version:** https://doi.org/10.5281/zenodo.25798508

## Overview

This project implements a reproducible multi-omics workflow for TCGA-LAML, combining transcriptomic, epigenomic, and clinical information to investigate:

- RNA-seq data quality and gene expression patterns.
- Overall survival and cytogenetic risk groups.
- Survival-associated gene expression.
- DNA methylation quality, variability, and principal components.
- Associations between molecular components across omics layers.
- The internal robustness of cross-omics associations using bootstrap resampling.

The workflow includes data acquisition and validation, quality control, clinical harmonization, statistical modeling, multi-omics integration, automated tests, and an interactive Streamlit dashboard.

**Important:** This is an exploratory research project. Identified associations are not clinically validated biomarkers and require independent external validation.

## Key results at a glance

| Analysis component                                      | Main result |
| ------------------------------------------------------- | ----------- |
| RNA-seq samples                                         | 151         |
| Matched DNA methylation samples                         | 137         |
| Patients with valid overall survival                    | 140         |
| Patients in age- and risk-adjusted cross-omics analysis | 135         |
| Filtered RNA-seq genes for survival analysis            | 31,216      |
| Retained DNA methylation probes                         | 405,572     |
| Adjusted cross-omics associations passing FDR           | 22          |
| Bootstrap iterations                                    | 1,000       |
| Automated tests                                         | 11 passed   |

## Study workflow

```
flowchart TD
    A["TCGA-LAML data from GDC"] --> B["Data acquisition and file validation"]
    B --> C["RNA-seq quality control"]
    B --> D["Clinical data harmonization"]
    B --> E["DNA methylation quality control"]
    C --> F["Gene expression and survival analysis"]
    D --> F
    E --> G["Methylation PCA"]
    C --> H["RNA-seq PCA"]
    H --> I["Cross-omics integration"]
    G --> I
    I --> J["Covariate-adjusted correlations"]
    J --> K["Bootstrap robustness assessment"]
    F --> L["Statistical results and figures"]
    K --> L
    L --> M["Interactive Streamlit dashboard"]
```

## Data and cohort

Data were obtained from the Genomic Data Commons (GDC) TCGA-LAML project.

| Data type        | Cohort size          | Processing                                                |
| ---------------- | -------------------- | --------------------------------------------------------- |
| RNA-seq          | 151 samples          | STAR Counts validation, expression QC and filtering       |
| DNA methylation  | 137 matched patients | 450K platform selection, missingness filtering and PCA    |
| Clinical         | 151 matched patients | Clinical harmonization and survival endpoint construction |
| Overall survival | 140 patients         | Valid endpoint analysis                                   |

RNA-seq and clinical records were matched using patient barcodes. For DNA methylation, the HumanMethylation450 platform was selected when both 27K and 450K data were available for a patient.

The survival cohort contained 87 deaths and 53 censored observations. Ten patients had zero-day survival observations; these were retained in the primary analysis and evaluated separately in sensitivity analyses.

### Data access

The TCGA data are not included in this repository.

Researchers should obtain the required data through the [NCI Genomic Data Commons](https://portal.gdc.cancer.gov/), subject to the applicable data access and use policies.

Do not upload raw TCGA files, sample-level clinical data, or other controlled or restricted data to this repository.

## Analysis and results

### 1. RNA-seq quality control

A total of 151 RNA-seq files were downloaded and validated.

The expression matrix contained 60,660 genes across 151 samples. After applying the expression filter (TPM ≥ 1 in at least 16 samples), 30,915 genes were retained.

Key observations:

- All 151 RNA-seq files passed the implemented validation checks.
- Mean detected genes per sample: approximately 37,732.
- Standard deviation of detected genes per sample: approximately 1,536.
- Approximately 51% of the initial gene set passed the expression filter.

### 2. Overall survival analysis

Overall survival was evaluated in 140 patients with valid survival endpoints.

The Kaplan–Meier analysis showed:

| Time point | Estimated overall survival |
| ---------- | -------------------------- |
| 6 months   | 78.0%                      |
| 12 months  | 55.6%                      |
| 24 months  | 43.7%                      |

The estimated median overall survival was 577 days (approximately 19 months).

#### Survival probability over time

```
xychart-beta
    title "Kaplan-Meier overall survival estimates"
    x-axis ["6 months", "12 months", "24 months"]
    y-axis "Overall survival (%)" 0 --> 100
    line [78.0, 55.6, 43.7]
```

These are selected Kaplan–Meier estimates at the specified time points, not a reconstruction of the complete survival curve.

### 3. Cytogenetic risk and survival

Cytogenetic risk groups were available for 138 patients:

| Risk group            | Patients |
| --------------------- | -------- |
| Favorable             | 30       |
| Intermediate / Normal | 77       |
| Poor                  | 31       |

The overall Kaplan–Meier comparison indicated differences between risk groups (log-rank p = 0.000543).

In the age-adjusted Cox model, compared with the favorable-risk group:

| Risk group            | Adjusted hazard ratio | 95% CI    | p-value  |
| --------------------- | --------------------- | --------- | -------- |
| Intermediate / Normal | 2.60                  | 1.30–5.19 | 0.006773 |
| Poor                  | 3.00                  | 1.38–6.52 | 0.005539 |

Age was also associated with overall survival (HR per 10-year increase = 1.442, 95% CI 1.234–1.687).

Sensitivity analyses excluding zero-day survival observations showed consistent risk-group associations.

### 4. Survival-associated gene analysis

Gene-level survival screening was conducted using 31,216 filtered genes.

- 874 genes passed an FDR threshold of 0.05 in the initial screening.
- The top 50 candidates were refitted using Cox proportional hazards models.
- Age- and cytogenetic-risk-adjusted models were evaluated.
- 46 of the 50 selected genes remained significant in both the primary and zero-day-exclusion sensitivity analyses.
- All 50 genes retained the same direction of association across the two analyses.

The results provide a set of candidate survival-associated genes for further investigation.

**Interpretation caution:** Candidate selection and evaluation were performed within the same cohort. These findings are exploratory and do not constitute independent validation or evidence of clinical utility.

### 5. DNA methylation quality control and PCA

The methylation dataset contained 137 matched patients and 482,421 probes per sample before filtering.

After probe missingness filtering:

- 405,572 probes were retained.
- 84.07% of the initial probes passed the filter.
- The filtered matrix contained 55,563,364 measurements.
- The remaining missingness was approximately 0.11%.

Median imputation was used for PCA only; the original filtered methylation matrix was not overwritten.

#### Methylation PCA

| Component | Explained variance |
| --------- | ------------------ |
| PC1       | 16.39%             |
| PC2       | 9.15%              |
| PC1 + PC2 | 25.54%             |
| PC1–PC10  | 47.87%             |

```
xychart-beta
    title "DNA methylation PCA explained variance"
    x-axis ["PC1", "PC2", "PC1-2", "PC1-10"]
    y-axis "Explained variance (%)" 0 --> 55
    bar [16.39, 9.15, 25.54, 47.87]
```

Age showed an association with methylation PC2 (Spearman rho = 0.373, FDR = 2.9 × 10⁻⁵). Some unadjusted associations with cytogenetic risk and survival were attenuated after covariate adjustment.

### 6. RNA-seq PCA

RNA-seq PCA was performed on the same 137-patient matched cohort used for multi-omics integration.

The analysis included 31,216 genes and gene-wise z-score standardization.

| Component | Explained variance |
| --------- | ------------------ |
| PC1       | 15.03%             |
| PC2       | 8.22%              |
| PC1 + PC2 | 23.25%             |
| PC1–PC10  | 50.78%             |

### 7. Integrative multi-omics analysis

RNA-seq and DNA methylation PCA scores were integrated across the 137 matched patients.

The analysis initially evaluated correlations among the first ten principal components from each omics layer, resulting in 100 RNA–methylation component pairs.

After adjustment for age and cytogenetic risk (complete-case n = 135):

- 22 of 100 component pairs passed FDR correction.
- The strongest association was between RNA-seq PC6 and methylation PC6.
- The adjusted partial correlation for this pair was approximately -0.532.
- Its FDR-adjusted p-value was approximately 5.44 × 10⁻⁹.

#### Strongest adjusted cross-omics association

| RNA component | Methylation component | Partial correlation | FDR         |
| ------------- | --------------------- | ------------------- | ----------- |
| PC6           | PC6                   | -0.532              | 5.44 × 10⁻⁹ |
| PC9           | PC9                   | +0.448              | 3.63 × 10⁻⁶ |
| PC7           | PC4                   | -0.367              | 2.46 × 10⁻⁴ |

The direction of principal component axes is mathematically arbitrary. Therefore, the sign of a component correlation should be interpreted in the context of the corresponding PCA loadings, rather than as an inherently positive or negative biological effect.

### 8. Bootstrap robustness assessment

Bootstrap resampling was used to evaluate the internal stability of the 22 adjusted cross-omics associations.

- Bootstrap iterations: 1,000.
- All 22 associations had 95% bootstrap confidence intervals excluding zero.
- Direction consistency was at least 99.8% for the reported significant associations.
- The strongest association (RNA PC6–methylation PC6) had a bootstrap 95% confidence interval of approximately -0.638 to -0.397.

```
flowchart TD
    A["137 matched patients"] --> B["Age- and risk-adjusted PCA correlations"]
    B --> C["100 component pairs"]
    C --> D["FDR correction"]
    D --> E["22 significant associations"]
    E --> F["1,000 bootstrap iterations"]
    F --> G["Confidence intervals and direction consistency"]
    G --> H["Internal robustness assessment"]
```

Bootstrap analysis evaluates internal robustness within the available cohort. It does not replace validation in an independent patient cohort.

## Interactive dashboard

The project includes a Streamlit dashboard for exploring the analytical results.

Dashboard sections:

1. Project Overview
2. Survival Analysis
3. Gene Analysis
4. RNA-seq PCA
5. DNA Methylation
6. Multi-Omics Integration

The dashboard uses Plotly for interactive visualizations.

To launch the dashboard after installing the dependencies and preparing the required local analysis outputs:

```
streamlit run app/app.py
```

The dashboard depends on locally available analytical output files. These data and output files are intentionally excluded from the public repository.

## Repository structure

```
TCGA_LAML_Multiomics/
│
├── app/
│   └── app.py
│
├── data/
│   ├── raw/
│   └── processed/
│
├── docs/
│
├── reports/
│
├── results/
│   ├── figures/
│   └── tables/
│
├── src/
│   ├── gdc_client.py
│   ├── validation.py
│   └── analysis pipeline scripts
│
├── tests/
│
├── .gitignore
├── CITATION.cff
├── LICENSE
├── README.md
├── requirements.txt
└── requirements-lock.txt
```

Raw and processed data, local analytical outputs, and other non-public data files are not tracked by Git.

## Installation

Clone the repository:

```
git clone https://github.com/AminMosallanejad339/TCGA_LAML_Multiomics.git
cd TCGA_LAML_Multiomics
```

Create and activate a virtual environment.

**Windows PowerShell:**

```
python -m venv .venv
.\.venv\Scripts\Activate.ps1
```

**Linux / macOS:**

```
python -m venv .venv
source .venv/bin/activate
```

Install dependencies:

```
python -m pip install --upgrade pip
pip install -r requirements.txt
```

For the pinned environment:

```
pip install -r requirements-lock.txt
```

## Running tests

The project includes automated tests for key analytical validation functions.

Run:

```
python -m pytest -q
```

The release validation run completed with:

```
11 passed
```

The tests use synthetic datasets to check analytical function behavior, data structures, and validation rules. They do not independently reproduce or validate every result from the TCGA cohort.

## Reproducibility and statistical considerations

The pipeline incorporates several practices intended to improve analytical transparency:

- Validation of downloaded files and data structures.
- Explicit matching of patient identifiers across data modalities.
- Filtering based on expression and methylation probe missingness.
- Defined survival endpoints and sensitivity analyses.
- Covariate-adjusted Cox regression and cross-omics correlation analyses.
- Multiple-testing correction using FDR.
- Bootstrap assessment of internal robustness.
- Automated tests using synthetic data.

Important analytical considerations:

- The cohort is observational and the findings are exploratory.
- Gene screening and candidate evaluation were conducted in the same cohort.
- Bootstrap resampling is an internal robustness assessment, not external validation.
- Cell composition and other potential technical or biological confounders may influence molecular measurements.
- PCA component signs are arbitrary and should be interpreted alongside component loadings.
- Statistical association does not establish causality.

## Limitations

1. **No independent external validation:** Findings require replication in independent AML cohorts.
2. **Cohort size:** The matched multi-omics cohort is relatively small for high-dimensional analyses.
3. **Potential confounding:** Not all relevant clinical, cellular, and technical factors could be accounted for.
4. **Exploratory gene screening:** Candidate selection and evaluation in the same cohort can lead to optimistic estimates.
5. **Platform considerations:** DNA methylation measurements are based on the selected 450K platform.
6. **Clinical interpretation:** The identified associations should not be used for patient-level clinical decisions.

## Technologies

- Python
- pandas
- NumPy
- SciPy
- scikit-learn
- statsmodels
- lifelines
- Matplotlib
- Seaborn
- Plotly
- Streamlit
- pytest
- GDC API

## Citation

If you use this project, please cite the archived release:

**Mosallanejad, A. (2026).** *TCGA-LAML Multi-Omics Analysis Pipeline* (v1.0.0). Zenodo.

https://doi.org/10.5281/zenodo.25798508

### BibTeX

```
@software{mosallanejad_tcga_laml_multiomics_2026,
  author    = {Mosallanejad, Amin},
  title     = {TCGA-LAML Multi-Omics Analysis Pipeline},
  version   = {1.0.0},
  year      = {2026},
  publisher = {Zenodo},
  doi       = {10.5281/zenodo.25798508},
  url       = {https://doi.org/10.5281/zenodo.25798508}
}
```

## License

This project is distributed under the MIT License. See the [LICENSE](LICENSE) file.

The MIT License applies to the original code in this repository. It does not change the terms or restrictions governing TCGA datasets or other third-party resources.

## Acknowledgements

- The Cancer Genome Atlas (TCGA) research network.
- The National Cancer Institute Genomic Data Commons (GDC).
- The researchers and institutions contributing to the TCGA-LAML project.

**Release:** v1.0.0
**DOI:** [10.5281/zenodo.25798508](https://doi.org/10.5281/zenodo.25798508)
**Repository:** [GitHub — TCGA_LAML_Multiomics](https://github.com/AminMosallanejad339/TCGA_LAML_Multiomics)

