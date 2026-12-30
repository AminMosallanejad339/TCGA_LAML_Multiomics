# TCGA-LAML Multi-Omics Analysis Pipeline

**An integrative bioinformatics workflow for transcriptomic, DNA methylation, and clinical survival analysis in Acute Myeloid Leukemia (AML).**





## Overview

This project implements a reproducible multi-omics bioinformatics pipeline using publicly available data from The Cancer Genome Atlas (TCGA) Acute Myeloid Leukemia (LAML) cohort.

The primary objective is to investigate molecular variation, clinical characteristics, and survival outcomes by integrating RNA-sequencing expression profiles, DNA methylation beta values, and clinical annotations.

The workflow includes data acquisition, quality control, sample harmonization, survival analysis, gene-level screening, dimensionality reduction, and cross-omics integration.

The analyses are exploratory and intended for research and portfolio demonstration. They do not constitute clinical validation or a diagnostic or prognostic tool.

## Research Objectives

- Characterize RNA-seq expression profiles in the TCGA-LAML cohort.
- Investigate DNA methylation patterns using Illumina HumanMethylation450 data.
- Evaluate overall survival in relation to cytogenetic risk groups.
- Identify candidate genes associated with overall survival.
- Explore transcriptomic and methylation variation using PCA.
- Investigate cross-omics associations between RNA-seq and DNA methylation.
- Assess the robustness of selected findings through sensitivity analyses and bootstrap resampling.

## Data Sources

Data were obtained from the Genomic Data Commons (GDC) using the TCGA-LAML project.

**Data modalities:**

| Data type       | Description                                                  |
| --------------- | ------------------------------------------------------------ |
| RNA-seq         | STAR gene-level count and TPM quantification                 |
| DNA methylation | Illumina HumanMethylation450 beta values                     |
| Clinical        | Patient demographics, vital status, follow-up, and cytogenetic risk |

Raw TCGA data are not included in this repository. Users must obtain the data through the GDC data portal or API and comply with the applicable data-use requirements.

## Cohort and Data Processing

### RNA-seq

- 151 RNA-seq samples were downloaded.
- All files passed structural and numerical quality-control checks.
- Each sample contained 60,660 Ensembl gene identifiers.
- Expression filtering retained 30,915 genes in the initial expression QC stage.
- For survival-related gene analysis, a matched cohort of 140 patients was constructed.
- A subsequent expression filter retained 31,216 genes for survival screening.

### Clinical and Survival Cohort

- Clinical information was available for 200 patients.
- 151 patients overlapped with the RNA-seq cohort.
- The final overall survival dataset contained 140 patients.
- 87 death events and 53 censored observations were included.
- Ten zero-day survival observations were retained in the primary analysis and evaluated through sensitivity analyses.

Overall survival was defined using days to death for deceased patients and days to last follow-up for living patients. Patients without valid survival time information were excluded.

### DNA Methylation

- 388 methylation files were identified in the GDC inventory.
- HumanMethylation450 files were selected for the primary analysis.
- 137 patients had eligible methylation data matching the survival cohort.
- All 137 files passed file-size and checksum validation.
- Initial probe-level QC identified 482,421 CpG probes per sample.
- A maximum probe missingness threshold of 5% retained 405,572 CpG probes.
- The final methylation matrix contained 137 patients and 405,572 CpG probes.

Missing values were imputed using probe-wise median values exclusively for PCA. The original filtered beta-value matrix was not modified by this imputation step.

## Analytical Workflow

### 1. Data Acquisition and Quality Control

- GDC API-based file discovery and metadata retrieval.
- RNA-seq and methylation data download.
- File integrity and checksum validation.
- Expression and methylation quality control.
- Sample and patient identifier harmonization.
- Clinical cohort matching.

### 2. Clinical Survival Analysis

Overall survival was investigated using:

- Kaplan–Meier survival estimation.
- Cytogenetic risk group comparisons.
- Log-rank tests and pairwise comparisons with Holm correction.
- Univariable Cox proportional hazards regression.
- Age-adjusted multivariable Cox regression.
- Sensitivity analysis excluding zero-day survival observations.
- Age nonlinearity assessment using spline-based Cox models.
- Proportional hazards assumption diagnostics.

### 3. RNA-seq Survival-Associated Gene Screening

A gene-level exploratory survival analysis was performed using:

- Expression filtering.
- Univariate Cox score-test screening.
- Benjamini–Hochberg false discovery rate correction.
- Refitting of the top 50 candidate genes.
- Age- and cytogenetic-risk-adjusted Cox models.
- Sensitivity analysis excluding zero-day observations.
- GENCODE v36 gene annotation.
- Proportional hazards diagnostics.
- Gene-level Kaplan–Meier analysis.

Candidate selection and subsequent evaluation were performed within the same cohort. Therefore, these findings require independent validation.

### 4. DNA Methylation Analysis

- HumanMethylation450 beta-value matrix construction.
- CpG probe filtering based on missingness.
- Sample-level and probe-level QC.
- Missing-value assessment.
- Principal component analysis.
- Association testing between methylation PCs and clinical variables.
- Age-adjusted regression analysis of methylation-derived components.

### 5. Multi-Omics Integration

RNA-seq and methylation PCA were performed using the same 137-patient cohort.

Cross-omics integration included:

- Pearson correlation analysis.
- Spearman correlation analysis.
- Benjamini–Hochberg correction across 100 component pairs.
- Partial correlation analysis adjusted for age and cytogenetic risk.
- Bootstrap robustness assessment using 1,000 resampling iterations.

## Key Findings

### Clinical Survival Analysis

The final overall survival cohort included 140 patients, with 87 death events and 53 censored observations.

The Kaplan–Meier estimated median overall survival was 577 days.

Cytogenetic risk groups showed significantly different survival distributions:

- Favorable: median survival not reached.
- Intermediate/Normal: median survival of approximately 489 days.
- Poor: median survival of approximately 274 days.

The overall log-rank test indicated a significant difference between risk groups (p = 0.000543).

In age-adjusted Cox regression, compared with the Favorable group:

- Intermediate/Normal: HR = 2.60, 95% CI 1.30–5.19, p = 0.0068.
- Poor: HR = 3.00, 95% CI 1.38–6.52, p = 0.0055.

Age was also associated with overall survival (HR = 1.44 per 10-year increase, 95% CI 1.23–1.69, p < 0.001).

These results represent exploratory associations within the analyzed cohort.

### RNA-seq Survival-Associated Genes

A total of 31,216 genes were evaluated in univariate survival screening.

- 874 genes had FDR < 0.05 in the initial screening.
- The top 50 candidates were further evaluated using adjusted Cox models.
- 47 of 50 genes remained significant in the primary adjusted analysis.
- 46 of 50 remained significant after excluding zero-day observations.
- All 50 candidate genes showed consistent hazard-ratio direction across the two adjusted analyses.
- All 50 candidates were mapped to GENCODE v36 gene annotations.

These results should be interpreted as candidate associations rather than independently validated prognostic biomarkers.

### DNA Methylation PCA

The filtered methylation matrix contained 405,572 CpG probes across 137 patients.

The first two principal components explained:

- PC1: 16.39%
- PC2: 9.15%
- Combined: 25.54%

PC2 showed a significant association with patient age and an unadjusted association with cytogenetic risk. Its association with cytogenetic risk was attenuated after age adjustment.

### RNA-seq PCA

RNA-seq PCA was performed in the same 137-patient cohort.

- 31,216 genes were retained.
- PC1 explained 15.03% of the variance.
- PC2 explained 8.22%.
- The first two components explained 23.25% cumulatively.

### Cross-Omics Integration

Across 100 RNA-seq and methylation principal component pairs:

- 28 Pearson correlations remained significant after FDR correction in the initial 137-patient analysis.
- 22 associations remained significant after adjustment for age and cytogenetic risk in 135 complete-case patients.
- The strongest adjusted association was observed between RNA PC6 and methylation PC6 (partial r = -0.532, FDR = 5.44 × 10⁻⁹).
- RNA PC7 and methylation PC4 also showed a significant adjusted association (partial r = -0.367, FDR = 2.46 × 10⁻⁴).

### Bootstrap Robustness

Bootstrap analysis was performed using 1,000 resampling iterations.

All 22 adjusted significant associations:

- Had bootstrap 95% confidence intervals excluding zero.
- Maintained their correlation direction in at least 95% of bootstrap iterations.

The strongest association, RNA PC6 versus methylation PC6, had a bootstrap 95% confidence interval of -0.638 to -0.397.

Bootstrap analysis evaluates internal robustness and does not replace independent external validation.

## Repository Structure

```
tcga-laml-multiomics/
│
├── data/
│   ├── raw/
│   └── processed/
│
├── src/
│   ├── gdc_client.py
│   ├── 01_fetch_gdc.py
│   ├── 02_analyze_inventory.py
│   ├── ...
│   ├── 41_rna_pca_common_cohort.py
│   ├── 42_integrate_rna_methylation_pca.py
│   ├── 43_adjusted_crossomics_correlations.py
│   └── 44_crossomics_bootstrap_robustness.py
│
├── results/
│   ├── figures/
│   └── tables/
│
├── reports/
│
├── tests/
│
├── app/
│
├── requirements.txt
├── CITATION.cff
├── LICENSE
├── .gitignore
└── README.md
```

The structure above describes the intended project organization. Some directories and files may be added or finalized during the remaining dashboard and repository validation stages.

## Installation

Clone the repository:

```
git clone https://github.com/AminMosallanejad339/tcga-laml-multiomics.git
cd tcga-laml-multiomics
```

Create a virtual environment:

```
python -m venv .venv
```

Activate it on Windows PowerShell:

```
.\.venv\Scripts\Activate.ps1
```

Install dependencies:

```
pip install -r requirements.txt
```

## Running the Pipeline

The analysis scripts are designed to be executed sequentially after the required GDC data have been obtained.

Example:

```
python .\src\01_fetch_gdc.py
python .\src\02_analyze_inventory.py
```

Continue with the subsequent numbered scripts according to their input dependencies.

The full execution order and dashboard launch instructions will be documented after final pipeline validation.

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
- GDC API

## Limitations

Several limitations should be considered when interpreting the results:

1. The cohort size is relatively small, particularly for multi-omics analyses.
2. The analyses are exploratory and do not establish causal relationships.
3. Gene selection and subsequent evaluation were performed within the same cohort, potentially introducing selection bias.
4. Cross-omics PCA correlations may be influenced by unmeasured clinical or technical factors.
5. Bootstrap resampling assesses internal robustness but does not constitute external validation.
6. DNA methylation and RNA-seq PCA components may capture multiple biological and technical sources of variation.
7. No independent external cohort has yet been used to validate the findings.

## Reproducibility and Data Availability

The project uses publicly available TCGA-LAML data obtained through the GDC API.

Raw and large processed datasets are excluded from version control. The repository is intended to contain original analysis scripts, documentation, selected derived results, and visualizations where appropriate.

Users should retrieve the required data independently and verify the corresponding GDC metadata before running the pipeline.

## License

This project is distributed under the MIT License.

The license applies to the original code and documentation in this repository. It does not change the licensing or data-use conditions associated with TCGA/GDC datasets.

## Author

**Amin Mosallanejad**

Bioinformatics | Computational Biology | Multi-Omics Data Analysis

GitHub: [AminMosallanejad339](https://github.com/AminMosallanejad339)

*This repository is an academic and portfolio-oriented computational biology project. Its findings should not be used for clinical decision-making.*
