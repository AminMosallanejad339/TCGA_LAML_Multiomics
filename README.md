# TCGA-LAML Integrative Multi-Omics Analysis Pipeline

An end-to-end computational biology pipeline integrating RNA sequencing, DNA methylation, and clinical survival data from The Cancer Genome Atlas Acute Myeloid Leukemia (TCGA-LAML) cohort.

**Repository:** [GitHub — TCGA_LAML_Multiomics](https://github.com/AminMosallanejad339/TCGA_LAML_Multiomics)
**Release:** [v1.0.0](https://github.com/AminMosallanejad339/TCGA_LAML_Multiomics/releases/tag/v1.0.0)
**DOI:** [10.5281/zenodo.25798508](https://doi.org/10.5281/zenodo.25798508)

## Project Overview

This project implements a reproducible multi-omics analysis workflow for TCGA-LAML, combining transcriptomic, epigenomic, and clinical information to investigate molecular variation and its relationship with patient survival.

The pipeline covers:

- RNA-seq data acquisition, validation, and quality control.
- Clinical data harmonization and overall survival analysis.
- Cytogenetic risk group comparisons.
- Gene-level survival association screening.
- DNA methylation quality control and dimensionality reduction.
- RNA-seq principal component analysis.
- Cross-omics correlation analysis.
- Covariate-adjusted statistical association testing.
- Bootstrap assessment of internal robustness.
- Automated validation tests.
- An interactive Streamlit dashboard.

The project emphasizes reproducibility, statistical transparency, and explicit documentation of analytical limitations.

> **Research scope:** This is an exploratory computational research project. Identified associations are not clinically validated biomarkers and should not be used for patient-level clinical decisions.

## Key Results at a Glance

| Analysis                                     | Main result  |
| -------------------------------------------- | ------------ |
| RNA-seq samples                              | 151          |
| Matched DNA methylation samples              | 137          |
| Patients with valid overall survival         | 140          |
| Death events                                 | 87           |
| Censored observations                        | 53           |
| Filtered RNA-seq genes for survival analysis | 31,216       |
| Retained DNA methylation probes              | 405,572      |
| Age- and risk-adjusted cross-omics analysis  | 135 patients |
| Cross-omics component pairs passing FDR      | 22 / 100     |
| Bootstrap iterations                         | 1,000        |
| Automated tests                              | 11 passed    |

## Analytical Workflow

```
flowchart TD
    A["TCGA-LAML data from GDC"] --> B["Data acquisition and validation"]
    B --> C["RNA-seq quality control"]
    B --> D["Clinical data harmonization"]
    B --> E["DNA methylation quality control"]

    C --> F["Gene expression and survival analysis"]
    D --> F

    C --> G["RNA-seq PCA"]
    E --> H["Methylation PCA"]

    G --> I["Cross-omics integration"]
    H --> I

    I --> J["Covariate-adjusted correlations"]
    J --> K["FDR correction"]
    K --> L["Bootstrap robustness assessment"]

    F --> M["Statistical results and figures"]
    L --> M

    M --> N["Interactive Streamlit dashboard"]
```

# Data and Cohort

Data were obtained from the [NCI Genomic Data Commons (GDC)](https://portal.gdc.cancer.gov/) TCGA-LAML project.

| Data type        | Cohort size          | Processing                                                |
| ---------------- | -------------------- | --------------------------------------------------------- |
| RNA-seq          | 151 samples          | STAR Counts validation, expression QC and filtering       |
| DNA methylation  | 137 matched patients | 450K platform selection, missingness filtering and PCA    |
| Clinical         | 151 matched patients | Clinical harmonization and survival endpoint construction |
| Overall survival | 140 patients         | Valid survival endpoint analysis                          |

RNA-seq and clinical records were matched using patient barcodes.

For DNA methylation, the HumanMethylation450 platform was selected when both 27K and 450K data were available for a patient.

The survival cohort included 87 death events and 53 censored observations. Ten patients had zero-day survival observations. These observations were retained in the primary analysis and evaluated separately through sensitivity analysis.

### Data access and privacy

TCGA data are not included in this repository.

Researchers should obtain the required data through the [NCI Genomic Data Commons](https://portal.gdc.cancer.gov/), subject to applicable access and data-use policies.

Raw TCGA files, sample-level clinical data, and restricted data are intentionally excluded from the public repository.

# Analysis and Results

## 1. RNA-seq Quality Control

A total of 151 RNA-seq files were downloaded and passed the implemented validation checks.

The initial expression matrix contained 60,660 genes across 151 samples.

An expression filter was applied, retaining genes with TPM ≥ 1 in at least 16 samples.

### Main findings

- All 151 RNA-seq files passed the implemented validation checks.
- The initial expression matrix contained 60,660 genes.
- A total of 30,915 genes passed the expression filter.
- Approximately 50.98% of the initial gene set was retained.
- Mean detected genes per sample: approximately 37,732.
- Standard deviation of detected genes per sample: approximately 1,536.

### Distribution of detected genes



*Figure 1. Distribution of detected genes across the 151 RNA-seq samples.*



*Figure 2. Sample-level distribution of detected genes.*

These QC summaries provide an overview of variation in gene detection across the RNA-seq cohort.

## 2. Overall Survival Analysis

Overall survival was evaluated in 140 patients with valid survival endpoints.

The Kaplan–Meier estimator was used to characterize survival probability over time.

### Main survival estimates

| Time point | Estimated overall survival |
| ---------- | -------------------------- |
| 6 months   | 78.0%                      |
| 12 months  | 55.6%                      |
| 24 months  | 43.7%                      |

The estimated median overall survival was 577 days, corresponding to approximately 19 months.

### Kaplan–Meier overall survival



*Figure 3. Kaplan–Meier estimate of overall survival in the TCGA-LAML survival cohort.*

### Survival time distribution



*Figure 4. Distribution of observed survival times.*

These results describe survival patterns in the analyzed cohort and should not be interpreted as population-wide clinical estimates.

## 3. Cytogenetic Risk and Survival

Cytogenetic risk information was available for 138 patients.

| Risk group            | Patients |
| --------------------- | -------- |
| Favorable             | 30       |
| Intermediate / Normal | 77       |
| Poor                  | 31       |

The Kaplan–Meier comparison indicated differences among cytogenetic risk groups:

**Log-rank p-value = 0.000543**

### Survival by cytogenetic risk



*Figure 5. Overall survival stratified by cytogenetic risk group.*

### Age-adjusted Cox proportional hazards model

Using the favorable-risk group as the reference:

| Risk group            | Adjusted HR | 95% CI    | p-value  |
| --------------------- | ----------- | --------- | -------- |
| Intermediate / Normal | 2.60        | 1.30–5.19 | 0.006773 |
| Poor                  | 3.00        | 1.38–6.52 | 0.005539 |

Age was also associated with overall survival:

- HR per 10-year increase: 1.442
- 95% CI: 1.234–1.687
- p-value: 0.000004

Sensitivity analysis excluding zero-day survival observations showed consistent risk-group associations.

The results support an association between cytogenetic risk classification and overall survival within this cohort.

### Age-related hazard pattern



*Figure 6. Age-related hazard curve from the survival modeling analysis.*

The spline-based assessment did not provide significant evidence that a nonlinear age effect was preferable to a linear age term (likelihood-ratio test p = 0.331).

## 4. Survival-Associated Gene Analysis

Gene-level survival screening was conducted using 31,216 filtered genes in the 140-patient survival cohort.

The analysis included univariable Cox screening followed by more detailed evaluation of selected candidate genes.

### Screening results

- 31,216 genes were evaluated in the initial screening.
- 874 genes passed the FDR threshold of 0.05.
- The top 50 candidate genes were refitted using Cox proportional hazards models.
- Age- and cytogenetic-risk-adjusted models were evaluated.
- 46 of the 50 selected genes remained significant in both the primary and zero-day-exclusion sensitivity analyses.
- All 50 selected genes retained the same direction of association across the two analyses.

These findings identify candidate genes whose expression was associated with survival in the analyzed cohort.

### Representative gene-level Kaplan–Meier analyses

The following plots illustrate selected genes from the candidate survival analysis.

**BATF**



**UTF1**



**CBR1**



**CENPC**



**SOCS1**



**TAGLN2**



**CCND3**



**THEMIS3P**



**SNORA73**



### Interpretation

The candidate gene results provide a basis for further investigation of transcriptomic variation associated with survival.

However, candidate selection and evaluation were performed within the same cohort. This can lead to optimistic estimates of association strength and statistical significance.

The results are therefore exploratory and require independent validation in external AML cohorts before any clinical interpretation.

## 5. DNA Methylation Quality Control

The DNA methylation dataset contained 137 matched patients and 482,421 probes per sample before filtering.

Initial sample-level missingness averaged approximately 13.82%.

Probe-level missingness filtering was applied to improve data completeness.

### Filtering results

| Metric                       | Result              |
| ---------------------------- | ------------------- |
| Initial probes               | 482,421             |
| Retained probes              | 405,572             |
| Percentage retained          | 84.07%              |
| Measurements after filtering | 55,563,364          |
| Remaining missingness        | Approximately 0.11% |

The filtered beta-value matrix contained 405,572 probes across 137 patients.

Median imputation was used for PCA only. The original filtered methylation matrix was not overwritten.

## 6. DNA Methylation PCA

Principal component analysis was performed to characterize major sources of variation in DNA methylation profiles.

### Explained variance

| Component | Explained variance |
| --------- | ------------------ |
| PC1       | 16.39%             |
| PC2       | 9.15%              |
| PC1 + PC2 | 25.54%             |
| PC1–PC10  | 47.87%             |

### PCA scree plot



*Figure 7. Explained variance across DNA methylation principal components.*

### Sample distribution



*Figure 8. Sample distribution in the first two DNA methylation principal components.*

### PCA by cytogenetic risk



*Figure 9. DNA methylation PCA scores stratified by cytogenetic risk.*

### Associations with clinical variables

Methylation PC2 showed an association with age:

- Spearman rho = 0.373
- FDR = 2.9 × 10⁻⁵

An unadjusted association between PC2 and cytogenetic risk was attenuated after age adjustment.

The adjusted overall association with risk was not statistically significant at the conventional 0.05 threshold (p = 0.0699).

### PC1 and age



*Figure 10. Relationship between methylation PC1 and patient age.*

### PC2, age, and cytogenetic risk



*Figure 11. Relationship between methylation PC2 and age, stratified by cytogenetic risk.*

Overall, the PCA results indicate substantial inter-patient variation in methylation profiles, with age associated with one of the major components.

## 7. RNA-seq PCA

RNA-seq PCA was performed using the same 137-patient matched cohort used for multi-omics integration.

The analysis included 31,216 genes and gene-wise z-score standardization.

### Explained variance

| Component | Explained variance |
| --------- | ------------------ |
| PC1       | 15.03%             |
| PC2       | 8.22%              |
| PC1 + PC2 | 23.25%             |
| PC1–PC10  | 50.78%             |

### RNA-seq PCA scree plot



*Figure 12. Explained variance across RNA-seq principal components.*

### RNA-seq sample distribution



*Figure 13. RNA-seq sample distribution in the first two principal components.*

Using the same matched patient cohort for both molecular modalities provides a consistent basis for cross-omics comparison.

## 8. Integrative Multi-Omics Analysis

RNA-seq and DNA methylation PCA scores were integrated across 137 matched patients.

The analysis evaluated associations among the first ten principal components from each omics layer, resulting in 100 RNA–methylation component pairs.

Pearson and Spearman correlation analyses were initially performed, followed by covariate-adjusted partial correlation analysis.

### Initial correlation screening

Among the 100 component pairs:

- 28 Pearson correlations passed FDR correction.
- 27 Spearman correlations passed FDR correction.

### Pearson correlation heatmap



*Figure 14. Pearson correlation structure between RNA-seq and DNA methylation principal components.*

### Spearman correlation heatmap



*Figure 15. Spearman correlation structure between RNA-seq and DNA methylation principal components.*

### Covariate-adjusted analysis

After adjustment for age and cytogenetic risk, using 135 complete cases:

**22 of 100 RNA–methylation component pairs passed FDR correction.**

The strongest adjusted associations included:

| RNA component | Methylation component | Partial correlation | FDR         |
| ------------- | --------------------- | ------------------- | ----------- |
| PC6           | PC6                   | -0.532              | 5.44 × 10⁻⁹ |
| PC9           | PC9                   | +0.448              | 3.63 × 10⁻⁶ |
| PC7           | PC4                   | -0.367              | 2.46 × 10⁻⁴ |

The strongest association was observed between RNA-seq PC6 and methylation PC6.

Its adjusted partial correlation was approximately -0.532, with an FDR-adjusted p-value of approximately 5.44 × 10⁻⁹.

### Interpretation

The results indicate that selected transcriptomic and methylation variation patterns were statistically associated after adjustment for age and cytogenetic risk.

Principal component directions are mathematically arbitrary. Therefore, the sign of a component correlation should be interpreted alongside the corresponding PCA loadings rather than as an inherently positive or negative biological effect.

These associations do not establish causal relationships between gene expression and DNA methylation.

## 9. Bootstrap Robustness Assessment

Bootstrap resampling was used to evaluate the internal stability of the 22 adjusted cross-omics associations.

### Bootstrap design

- Number of iterations: 1,000.
- Number of adjusted significant associations evaluated: 22.
- Confidence interval: 95%.
- Assessment: bootstrap confidence intervals and direction consistency.

### Main findings

- All 22 associations had 95% bootstrap confidence intervals excluding zero.
- Direction consistency was at least 99.8% for the reported significant associations.
- The strongest association, RNA PC6–methylation PC6, had a bootstrap 95% confidence interval of approximately -0.638 to -0.397.
- The bootstrap analysis supported internal stability of the identified associations.

### Workflow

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

Bootstrap resampling evaluates internal robustness within the available cohort. It does not replace validation in an independent patient cohort.

# Interactive Dashboard

The project includes a Streamlit dashboard for exploring analytical results through interactive visualizations.

### Dashboard sections

1. Project Overview
2. Survival Analysis
3. Gene Analysis
4. RNA-seq PCA
5. DNA Methylation
6. Multi-Omics Integration

The dashboard uses Plotly for interactive visualizations.

### Launching the dashboard

After installing dependencies and preparing the required local analysis outputs:

```
streamlit run app/app.py
```

The dashboard depends on locally available analytical output files. These data and output files are intentionally excluded from the public repository.

# Repository Structure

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
│   ├── figures/
│   ├── TCGA-LAML Integrated Multi-Omics Analysis.md
│   └── TCGA-LAML Multi-Omics Analysis Pipeline.md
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

The curated figures displayed in this README are maintained in `docs/figures/`.

# Installation

## 1. Clone the repository

```
git clone https://github.com/AminMosallanejad339/TCGA_LAML_Multiomics.git
cd TCGA_LAML_Multiomics
```

## 2. Create a virtual environment

### Windows PowerShell

```
python -m venv .venv
.\.venv\Scripts\Activate.ps1
```

### Linux / macOS

```
python -m venv .venv
source .venv/bin/activate
```

## 3. Install dependencies

```
python -m pip install --upgrade pip
pip install -r requirements.txt
```

For the pinned environment:

```
pip install -r requirements-lock.txt
```

## 4. Prepare local data

Obtain the required TCGA-LAML data from the GDC portal and prepare the local data and analytical outputs according to the project pipeline.

The public repository does not include raw or processed TCGA data.

# Running Tests

The project includes automated tests for key analytical validation functions.

Run:

```
python -m pytest -q
```

Release validation completed with:

```
11 passed
```

The tests use synthetic datasets to check analytical function behavior, data structures, and validation rules.

They do not independently reproduce or validate every result from the TCGA cohort.

# Reproducibility and Statistical Considerations

The pipeline incorporates several practices intended to improve analytical transparency:

- Validation of downloaded files and data structures.
- Explicit matching of patient identifiers across data modalities.
- Expression filtering and methylation probe missingness filtering.
- Defined survival endpoints and sensitivity analyses.
- Cox proportional hazards modeling.
- Covariate-adjusted cross-omics correlation analysis.
- Multiple-testing correction using FDR.
- Bootstrap assessment of internal robustness.
- Automated tests using synthetic datasets.

Important analytical considerations:

- The cohort is observational and the findings are exploratory.
- Gene screening and candidate evaluation were conducted in the same cohort.
- Bootstrap resampling is an internal robustness assessment, not external validation.
- Cell composition and other potential technical or biological confounders may influence molecular measurements.
- PCA component signs are arbitrary and should be interpreted alongside component loadings.
- Statistical association does not establish causality.

# Limitations

1. **No independent external validation:** Findings require replication in independent AML cohorts.
2. **Cohort size:** The matched multi-omics cohort is relatively small for high-dimensional analyses.
3. **Potential confounding:** Not all relevant clinical, cellular, and technical factors could be accounted for.
4. **Exploratory gene screening:** Candidate selection and evaluation in the same cohort can lead to optimistic estimates.
5. **Platform considerations:** DNA methylation measurements are based on the selected 450K platform.
6. **Clinical interpretation:** The identified associations should not be used for patient-level clinical decisions.

# Technologies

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

# Citation

If you use this project, please cite the archived release:

**Mosallanejad, A. (2026).** *TCGA-LAML Multi-Omics Analysis Pipeline* (v1.0.0). Zenodo.

**DOI:** [10.5281/zenodo.25798508](https://doi.org/10.5281/zenodo.25798508)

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

# License

This project is distributed under the MIT License. See the [LICENSE](LICENSE) file.

The MIT License applies to the original code in this repository. It does not change the terms or restrictions governing TCGA datasets or other third-party resources.

# Acknowledgements

- The Cancer Genome Atlas (TCGA) research network.
- The National Cancer Institute Genomic Data Commons (GDC).
- The researchers and institutions contributing to the TCGA-LAML project.

**Release:** v1.0.0
**DOI:** [10.5281/zenodo.25798508](https://doi.org/10.5281/zenodo.25798508)
**Repository:** [GitHub — TCGA_LAML_Multiomics](https://github.com/AminMosallanejad339/TCGA_LAML_Multiomics)
