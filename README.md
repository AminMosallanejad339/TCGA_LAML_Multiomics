# TCGA-LAML Integrative Multi-Omics Analysis Pipeline





An end-to-end computational biology project integrating RNA-seq expression, DNA methylation, clinical survival, and cytogenetic risk data from The Cancer Genome Atlas (TCGA) acute myeloid leukemia (LAML) cohort.

The project combines quality control, survival modeling, gene-level screening, dimensionality reduction, cross-omics correlation analysis, covariate adjustment, and bootstrap robustness assessment. It also includes an interactive Streamlit dashboard for exploring the analytical results.

**Repository:** [GitHub – TCGA-LAML Multi-Omics](https://github.com/AminMosallanejad339/TCGA_LAML_Multiomics)
**Release:** [v1.0.0](https://github.com/AminMosallanejad339/TCGA_LAML_Multiomics/releases/tag/v1.0.0)
**DOI:** [10.5281/zenodo.25798508](https://doi.org/10.5281/zenodo.25798508)

## Table of Contents

- [Project Overview](#project-overview)
- [Key Results](#key-results)
- [Analytical Workflow](#analytical-workflow)
- [Data and Cohort](#data-and-cohort)
- [Analysis and Results](#analysis-and-results)
  - [RNA-seq Quality Control](#1-rna-seq-quality-control)
  - [Overall Survival Analysis](#2-overall-survival-analysis)
  - [Cytogenetic Risk and Survival](#3-cytogenetic-risk-and-survival)
  - [Survival-Associated Gene Analysis](#4-survival-associated-gene-analysis)
  - [DNA Methylation Quality Control](#5-dna-methylation-quality-control)
  - [DNA Methylation PCA](#6-dna-methylation-principal-component-analysis)
  - [RNA-seq PCA](#7-rna-seq-principal-component-analysis)
  - [Integrative Multi-Omics Analysis](#8-integrative-multi-omics-analysis)
  - [Bootstrap Robustness Assessment](#9-bootstrap-robustness-assessment)
- [Interactive Dashboard](#interactive-dashboard)
- [Repository Structure](#repository-structure)
- [Installation](#installation)
- [Running Tests](#running-tests)
- [Reproducibility and Statistical Considerations](#reproducibility-and-statistical-considerations)
- [Limitations](#limitations)
- [Technologies](#technologies)
- [Citation](#citation)
- [License](#license)

## Project Overview

Acute myeloid leukemia (AML) is a biologically heterogeneous hematological malignancy. Its clinical behavior and outcomes are influenced by molecular alterations, gene-expression patterns, epigenetic regulation, and patient-level clinical characteristics.

This project investigates the relationship between transcriptomic, epigenetic, and clinical information in the TCGA-LAML cohort.

The main objectives are:

1. Perform quality control and preprocessing of RNA-seq expression data.
2. Characterize overall survival and evaluate clinical risk factors.
3. Identify genes associated with patient survival.
4. Assess DNA methylation quality and dimensional structure.
5. Explore transcriptomic and methylation variation using principal component analysis (PCA).
6. Quantify cross-omics relationships using Pearson and Spearman correlations.
7. Evaluate whether cross-omics associations remain after adjustment for age and cytogenetic risk.
8. Assess the internal robustness of adjusted associations using bootstrap resampling.
9. Provide an interactive dashboard for exploring the results.

The analysis is exploratory and computational. The identified associations should not be interpreted as clinically validated biomarkers.

## Key Results

| Analysis                      | Main result                                                  |
| ----------------------------- | ------------------------------------------------------------ |
| RNA-seq cohort                | 151 samples passed initial QC                                |
| RNA-seq expression filtering  | 30,915 genes retained                                        |
| Survival cohort               | 140 patients with valid overall survival information         |
| Overall survival events       | 87 deaths and 53 censored observations                       |
| Median overall survival       | 577 days                                                     |
| Cytogenetic risk              | Significant survival differences across risk groups          |
| Gene survival screening       | 31,216 genes screened                                        |
| Gene screening results        | 874 genes with FDR < 0.05                                    |
| DNA methylation               | 405,572 probes retained after filtering                      |
| Methylation PCA               | First two PCs explained 25.54% of variance                   |
| RNA-seq PCA                   | First two PCs explained 23.25% of variance                   |
| Adjusted cross-omics analysis | 22 of 100 PC-pair associations remained significant          |
| Bootstrap assessment          | All 22 adjusted associations had 95% confidence intervals excluding zero |

These results provide an overview of the main analytical findings. Detailed methods and interpretations are presented below.

## Analytical Workflow

The project follows a multi-stage workflow from data quality control to integrated statistical analysis.

```
flowchart TD
    A["TCGA-LAML Data"] --> B["RNA-seq Expression"]
    A --> C["DNA Methylation"]
    A --> D["Clinical and Survival Data"]

    B --> E["RNA-seq Quality Control"]
    E --> F["Expression Filtering"]
    F --> G["RNA-seq PCA"]

    C --> H["Methylation Quality Control"]
    H --> I["Probe Filtering"]
    I --> J["Methylation PCA"]

    D --> K["Clinical Data Processing"]
    K --> L["Kaplan-Meier and Cox Models"]

    F --> M["Gene-Level Survival Screening"]
    L --> M

    G --> N["Cross-Omics Integration"]
    J --> N
    K --> N

    N --> O["Covariate-Adjusted Correlations"]
    O --> P["Bootstrap Robustness Assessment"]

    M --> Q["Results and Figures"]
    P --> Q
    Q --> R["Interactive Dashboard"]
```

## Data and Cohort

The study uses molecular and clinical data from the TCGA-LAML project.

The analytical components include:

- RNA-seq gene-expression measurements.
- DNA methylation beta values.
- Clinical survival information.
- Age and cytogenetic risk annotations.

### Cohort overview

| Dataset                                   | Number of samples |
| ----------------------------------------- | ----------------- |
| RNA-seq quality-control cohort            | 151               |
| DNA methylation cohort                    | 137               |
| Valid overall survival cohort             | 140               |
| Complete-case adjusted multi-omics cohort | 135               |

The sample counts differ across analyses because each molecular dataset and statistical model requires its own available measurements and clinical annotations.

### Data access and privacy

Raw and processed TCGA data are not included in this public repository.

Users must obtain the appropriate data independently and prepare the local input files according to the project pipeline.

Patient-level clinical records and sample-level molecular data are intentionally excluded from the public GitHub repository.

# Analysis and Results

## 1. RNA-seq Quality Control

RNA-seq quality control was performed to evaluate sample-level expression characteristics and identify genes suitable for downstream analysis.

The initial RNA-seq dataset contained 151 samples and 60,660 genes.

Gene filtering was based on an expression threshold of TPM ≥ 1 in at least 16 samples.

After filtering, 30,915 genes were retained, corresponding to approximately 50.98% of the original genes.

### Main findings

- All 151 RNA-seq samples passed the initial quality-control assessment.
- The mean number of detected genes per sample was approximately 37,732.
- The standard deviation was approximately 1,536 genes.
- Expression filtering substantially reduced the feature space while retaining genes with measurable expression across the cohort.

### Distribution of detected genes

![Distribution of detected genes](docs/figures/detected_genes_distribution.png)

![Detected genes per sample](docs/figures/detected_genes_boxplot.png)

The following figures illustrate sample-level gene detection and its distribution across the cohort.





These distributions provide a descriptive assessment of RNA-seq sample quality and variability. Passing initial QC does not eliminate all potential technical or biological confounding.

## 2. Overall Survival Analysis

Overall survival (OS) was evaluated using Kaplan–Meier estimation.

A total of 140 patients had valid survival information:

- 87 death events.
- 53 censored observations.

Ten observations had zero-day survival times. These observations were retained in the primary analysis and examined separately in sensitivity analyses.

### Main survival estimates

| Measure                       | Estimate |
| ----------------------------- | -------- |
| Patients                      | 140      |
| Death events                  | 87       |
| Censored observations         | 53       |
| Median overall survival       | 577 days |
| 6-month survival probability  | 77.96%   |
| 12-month survival probability | 55.63%   |
| 24-month survival probability | 43.67%   |

The estimated median overall survival was approximately 19 months.

### Kaplan–Meier overall survival

![Kaplan-Meier overall survival curve](docs/figures/kaplan_meier_overall_survival.png)



### Survival time distribution

![Distribution of overall survival time](docs/figures/survival_time_distribution.png)



The Kaplan–Meier curve describes the survival experience of the cohort, while the survival-time distribution illustrates the observed follow-up pattern.

These estimates are descriptive and should be interpreted in the context of cohort composition, censoring, and available follow-up.

## 3. Cytogenetic Risk and Survival

Survival was further evaluated according to cytogenetic risk classification.

Among 138 patients with available risk information:

| Cytogenetic risk group | Patients |
| ---------------------- | -------- |
| Favorable              | 30       |
| Intermediate / Normal  | 77       |
| Poor                   | 31       |

Two patients had missing cytogenetic risk information.

### Survival by cytogenetic risk

![Kaplan-Meier survival by cytogenetic risk](docs/figures/kaplan_meier_by_cytogenetic_risk.png)

Kaplan–Meier analysis demonstrated differences in survival among the three risk groups.

The overall log-rank test was statistically significant:

**Log-rank p = 0.000543**

Estimated median survival:

| Risk group            | Median survival |
| --------------------- | --------------- |
| Favorable             | Not reached     |
| Intermediate / Normal | 489 days        |
| Poor                  | 274 days        |

The favorable-risk group did not reach its estimated median survival during the available follow-up.



### Age-adjusted Cox proportional hazards model

A multivariable Cox proportional hazards model was fitted to evaluate cytogenetic risk while adjusting for age.

The favorable-risk group was used as the reference category.

| Variable                           | Hazard ratio | 95% CI      | p-value  |
| ---------------------------------- | ------------ | ----------- | -------- |
| Intermediate / Normal vs Favorable | 2.60         | 1.30–5.19   | 0.006773 |
| Poor vs Favorable                  | 3.00         | 1.38–6.52   | 0.005539 |
| Age per 10 years                   | 1.442        | 1.234–1.687 | 0.000004 |

Both intermediate and poor cytogenetic risk groups showed higher estimated hazards compared with the favorable-risk group after age adjustment.

Age was also significantly associated with overall survival.

### Sensitivity analysis

To assess the influence of zero-day survival observations, the Cox model was repeated after excluding those observations.

The main associations remained:

- Intermediate / Normal risk: HR = 2.88, p = 0.004195.
- Poor risk: HR = 2.83, p = 0.014629.
- Age per 10 years: HR = 1.388, p = 0.000058.

The consistency of these findings supports the robustness of the observed clinical associations to this particular sensitivity analysis.

### Age-related hazard pattern

![Age spline hazard curve](docs/figures/age_spline_hazard_curve.png)



A spline-based age model did not provide significant evidence of nonlinearity compared with a linear age effect (likelihood-ratio test p = 0.331).

The linear age specification was therefore retained for the primary adjusted model.

## 4. Survival-Associated Gene Analysis

Gene-level survival screening was performed to identify transcriptomic features associated with overall survival.

A total of 31,216 genes were evaluated using univariable Cox score tests.

### Screening results

| Measure                       | Result |
| ----------------------------- | ------ |
| Genes screened                | 31,216 |
| Genes with FDR < 0.05         | 874    |
| Genes with FDR < 0.10         | 2,252  |
| Top candidate models refitted | 50     |
| Adjusted models converged     | 50     |

The top candidate genes were subsequently evaluated using adjusted Cox models incorporating age and cytogenetic risk.

### Adjusted candidate-gene analysis

Among the 50 adjusted candidate-gene models:

- 47 were significant at FDR < 0.05 in the primary analysis.
- 46 remained significant after excluding zero-day survival observations.
- 46 genes were significant in both analyses.
- All 50 genes retained the same estimated direction of association across the two analyses.

The median absolute difference in hazard-ratio estimates between the primary and sensitivity analyses was approximately 0.0385.

### Representative gene-level Kaplan–Meier analyses

![BATF survival analysis](docs/figures/km_gene_BATF.png)

![UTF1 survival analysis](docs/figures/km_gene_UTF1.png)

![CBR1 survival analysis](docs/figures/km_gene_CBR1.png)

![CENPC survival analysis](docs/figures/km_gene_CENPC.png)

![SOCS1 survival analysis](docs/figures/km_gene_SOCS1.png)

![TAGLN2 survival analysis](docs/figures/km_gene_TAGLN2.png)

![CCND3 survival analysis](docs/figures/km_gene_CCND3.png)

![THEMIS3P survival analysis](docs/figures/km_gene_THEMIS3P.png)

![SNORA73 survival analysis](docs/figures/km_gene_SNORA73.png)

The following figures illustrate representative candidate genes from the survival analysis.



















### Interpretation

The candidate-gene analysis identified multiple transcriptomic features associated with survival.

Examples of adjusted associations included:

| Gene     | Approximate adjusted HR |
| -------- | ----------------------- |
| BATF     | 1.83                    |
| UTF1     | 1.50                    |
| CBR1     | 1.93                    |
| CENPC    | 0.579                   |
| SOCS1    | 1.71                    |
| TAGLN2   | 1.74                    |
| CCND3    | 1.67                    |
| THEMIS3P | 1.56                    |
| SNORA73  | 0.645                   |

Hazard ratios above 1 indicate higher estimated hazard with increasing expression under the fitted model; hazard ratios below 1 indicate lower estimated hazard.

The gene-level findings are exploratory. Candidate selection and evaluation were performed within the same cohort, so the results do not constitute independent validation. The Kaplan–Meier plots are descriptive visualizations and do not establish clinical utility.

## 5. DNA Methylation Quality Control

DNA methylation beta values were analyzed to evaluate probe-level missingness, sample-level quality, and suitability for downstream dimensionality reduction.

The initial methylation dataset contained:

- 137 patients.
- 482,421 probes per sample.
- Approximately 66.1 million probe-level measurements.

### Initial quality assessment

The mean missing-value rate per sample was approximately 13.82%.

Sample-level missingness ranged from approximately 13.28% to 19.27%.

No invalid beta values or duplicate probe identifiers were detected during the initial checks.

### Probe filtering

Probes with more than 5% missing values were excluded.

| Measure                            | Result              |
| ---------------------------------- | ------------------- |
| Initial probes                     | 482,421             |
| Retained probes                    | 405,572             |
| Retained proportion                | 84.07%              |
| Filtered measurements              | 55,563,364          |
| Missing values after filtering     | 60,951              |
| Missing proportion after filtering | Approximately 0.11% |

The filtered beta-value matrix contained 405,572 probes across 137 patients.

The observed beta values ranged from approximately 0.00385 to 0.99641.

The filtering step substantially reduced missingness while retaining most probes.

## 6. DNA Methylation Principal Component Analysis

Principal component analysis was applied to the filtered methylation matrix to investigate major sources of variation across patients.

Median imputation was used for PCA computation only. The original filtered methylation matrix was not overwritten.

### Explained variance

| Component    | Explained variance |
| ------------ | ------------------ |
| PC1          | 16.39%             |
| PC2          | 9.15%              |
| PC1 + PC2    | 25.54%             |
| First 10 PCs | 47.87%             |

The first two components captured approximately one quarter of the total methylation variance.

### PCA scree plot

![Methylation PCA scree plot](docs/figures/methylation_pca_scree.png)



### Patient distribution in methylation PCA space

![Methylation PCA scatter plot](docs/figures/methylation_pca_scatter.png)



### Methylation PCA by cytogenetic risk

![Methylation PCA colored by cytogenetic risk](docs/figures/methylation_pca_by_risk.png)



The PCA plots provide an overview of global methylation variation and the distribution of patients according to cytogenetic risk.

Visual separation in PCA space should not be interpreted as evidence of statistically independent molecular subtypes.

### Associations with clinical variables

Several exploratory associations were evaluated between methylation principal components and clinical variables.

Key observations included:

- Methylation PC2 was positively associated with age (Spearman rho = 0.373, FDR = 2.9 × 10⁻⁵).
- PC2 showed an unadjusted association with cytogenetic risk (FDR = 0.0221).
- The overall PC2 risk association attenuated after age adjustment (p = 0.0699).
- PC1 showed a modest negative correlation with overall survival time (Spearman rho = -0.201, FDR = 0.0375), although event-group differences were not statistically significant.

### PC1 and age

![Methylation PC1 versus age](docs/figures/methylation_pc1_vs_age.png)



### PC2, age, and cytogenetic risk

![Methylation PC2 versus age by cytogenetic risk](docs/figures/methylation_pc2_vs_age_by_risk.png)



These findings suggest that age is an important clinical correlate of methylation variation in this cohort. Some unadjusted associations with cytogenetic risk were attenuated after accounting for age.

## 7. RNA-seq Principal Component Analysis

RNA-seq PCA was performed in the common multi-omics cohort to enable comparison with methylation-derived principal components.

The analysis included 137 patients and 31,216 genes.

Gene-wise z-score standardization was applied before PCA.

### Explained variance

| Measure      | Explained variance |
| ------------ | ------------------ |
| PC1          | 15.03%             |
| PC2          | 8.22%              |
| PC1 + PC2    | 23.25%             |
| First 10 PCs | 50.78%             |

### RNA-seq PCA scree plot

![RNA-seq PCA scree plot](docs/figures/rna_pca_common_cohort_scree.png)



### RNA-seq patient distribution

![RNA-seq PCA scatter plot](docs/figures/rna_pca_common_cohort_scatter.png)



The first two RNA-seq principal components captured approximately 23.25% of total transcriptomic variance.

Using the same patient cohort for RNA-seq and methylation PCA reduces sample-composition differences in the subsequent cross-omics analysis.

## 8. Integrative Multi-Omics Analysis

To investigate relationships between transcriptomic and epigenetic variation, RNA-seq and methylation principal components were integrated.

The analysis considered pairwise associations between the first ten RNA-seq PCs and the first ten methylation PCs, resulting in 100 cross-omics comparisons.

### Initial correlation screening

Pearson and Spearman correlation analyses were performed to assess linear and rank-based associations.

In the initial unadjusted analysis:

- 28 of 100 Pearson correlations were significant after FDR correction.
- 27 of 100 Spearman correlations were significant after FDR correction.

### Pearson correlation heatmap

![Integrated Pearson correlation heatmap](docs/figures/integrated_pearson_correlation_heatmap.png)



### Spearman correlation heatmap

![Integrated Spearman correlation heatmap](docs/figures/integrated_spearman_correlation_heatmap.png)



The heatmaps summarize the relationships between transcriptomic and methylation principal components.

### Covariate-adjusted analysis

To account for potential clinical confounding, partial correlations were calculated after adjustment for:

- Patient age.
- Cytogenetic risk.

The complete-case adjusted analysis included 135 patients.

### Main adjusted findings

Out of 100 RNA-seq–methylation PC-pair comparisons:

**22 associations remained significant after FDR correction.**

Representative associations included:

| RNA-seq PC | Methylation PC | Partial correlation | FDR         |
| ---------- | -------------- | ------------------- | ----------- |
| PC6        | PC6            | -0.532              | 5.44 × 10⁻⁹ |
| PC9        | PC9            | 0.448               | 3.63 × 10⁻⁶ |
| PC7        | PC4            | -0.367              | 2.46 × 10⁻⁴ |

The strongest adjusted association was observed between RNA-seq PC6 and methylation PC6.

Its estimated partial correlation was approximately -0.532, indicating an inverse relationship after adjustment for age and cytogenetic risk.

### Interpretation

The persistence of 22 significant associations after covariate adjustment suggests that some transcriptomic and epigenetic variation is correlated beyond the measured effects of age and cytogenetic risk.

However, these results do not establish causal relationships between gene expression and DNA methylation.

Principal component signs are mathematically arbitrary: reversing the sign of a component reverses the sign of its correlations without changing the underlying PCA solution.

## 9. Bootstrap Robustness Assessment

Bootstrap resampling was used to evaluate the internal stability of the covariate-adjusted cross-omics associations.

The analysis included 1,000 bootstrap iterations across the 100 PC-pair comparisons.

### Bootstrap design

The bootstrap assessment evaluated:

- The distribution of adjusted correlation estimates.
- The 95% bootstrap confidence interval.
- The consistency of the estimated association direction across resamples.

### Main findings

All 22 associations that were significant in the adjusted analysis had bootstrap 95% confidence intervals excluding zero.

Their direction consistency was at least 99.8%.

For the strongest association (RNA-seq PC6 versus methylation PC6):

| Measure                      | Result           |
| ---------------------------- | ---------------- |
| Adjusted partial correlation | -0.532           |
| Bootstrap 95% CI             | -0.638 to -0.397 |
| Direction consistency        | 100%             |
| Bootstrap iterations         | 1,000            |

### Interpretation

The bootstrap results support the internal stability of the adjusted cross-omics associations under the resampling procedure.

Bootstrap stability does not replace validation in an independent patient cohort and does not eliminate potential technical or biological confounding.

## Interactive Dashboard

An interactive Streamlit dashboard is included to provide an accessible interface for exploring the project results.

The dashboard contains six main sections:

1. **Project Overview** – cohort characteristics and key findings.
2. **Survival Analysis** – overall survival and clinical risk analyses.
3. **Gene Analysis** – survival-associated gene results.
4. **RNA-seq PCA** – transcriptomic dimensionality reduction.
5. **DNA Methylation** – methylation QC and PCA.
6. **Multi-Omics Integration** – cross-omics correlation results.

### Launching the dashboard

After installing the project dependencies and preparing the required local data and analytical outputs, run:

```
streamlit run app/app.py
```

The dashboard is designed to work with locally available project outputs. Raw TCGA data are not distributed through this repository.

## Repository Structure

```
TCGA_LAML_Multiomics/
│
├── app/
│   └── app.py
│
├── config/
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
├── results/
│   ├── figures/
│   └── tables/
│
├── reports/
│
├── src/
│   └── validation.py
│
├── tests/
│
├── .gitignore
├── LICENSE
├── README.md
├── requirements.txt
└── requirements-lock.txt
```

The `docs/figures/` directory contains the curated figures displayed in this README.

Raw and processed data, local analytical outputs, and other potentially sensitive files are excluded from the public repository.

## Installation

### 1. Clone the repository

```
git clone https://github.com/AminMosallanejad339/TCGA_LAML_Multiomics.git
cd TCGA_LAML_Multiomics
```

### 2. Create a virtual environment

**Windows PowerShell**

```
python -m venv .venv
.\.venv\Scripts\Activate.ps1
```

**Linux / macOS**

```
python3 -m venv .venv
source .venv/bin/activate
```

### 3. Install dependencies

```
python -m pip install --upgrade pip
pip install -r requirements.txt
```

For a fully pinned environment, use:

```
pip install -r requirements-lock.txt
```

### 4. Prepare local data

Obtain the required TCGA-LAML molecular and clinical datasets from the appropriate data sources.

Place the input files in the expected local data directories and prepare the analytical outputs required by the dashboard.

Raw and processed patient-level data are not included in this repository.

## Running Tests

The project includes data-independent tests for core validation functions.

Run the test suite with:

```
python -m pytest -q
```

The tests cover validation logic for:

- Survival data.
- Cytogenetic risk groups.
- Gene-level Cox results.
- Gene-level Kaplan–Meier results.
- PCA sample alignment.
- Cross-omics correlation results.
- Bootstrap results.

The tests use synthetic data to validate schemas and analytical invariants. Passing tests should not be interpreted as independent validation of the biological findings.

## Reproducibility and Statistical Considerations

Several measures were implemented to improve analytical transparency and reproducibility:

- Explicit sample matching across molecular and clinical datasets.
- Quality-control checks before downstream analysis.
- Documented expression and methylation filtering criteria.
- False discovery rate correction for multiple comparisons.
- Multivariable Cox models with clinical covariates.
- Sensitivity analysis excluding zero-day survival observations.
- Bootstrap resampling for internal robustness assessment.
- Data-independent validation tests.
- Separation of public documentation and figures from local patient-level data.

### Statistical interpretation

The analyses are observational and exploratory.

Associations identified through correlation, PCA, or survival modeling do not establish causation.

FDR correction addresses multiple testing within the specified testing procedures but does not eliminate bias arising from cohort selection, model assumptions, or reuse of the same cohort for candidate selection and evaluation.

## Limitations

Several limitations should be considered when interpreting the findings:

1. **Cohort size:** The number of patients available for integrated analyses is limited by the overlap of molecular and clinical datasets.
2. **Exploratory gene screening:** Gene selection and evaluation were conducted within the same cohort. Independent validation is required.
3. **Potential confounding:** The adjusted cross-omics analysis accounts for age and cytogenetic risk, but other sources of variation, including cellular composition and technical batch effects, may remain.
4. **PCA interpretation:** Principal components summarize variation and do not directly identify biological mechanisms.
5. **Survival modeling:** Cox model estimates depend on model assumptions and the available follow-up information.
6. **Bootstrap validation:** Bootstrap resampling evaluates internal stability but cannot substitute for an independent validation cohort.
7. **Clinical translation:** No candidate gene or cross-omics association should be considered a clinically validated prognostic biomarker based on this analysis alone.

## Technologies

The project uses the following tools and libraries:

- **Python** – primary programming language.
- **Pandas and NumPy** – data manipulation and numerical computation.
- **SciPy** – statistical analysis.
- **Statsmodels** – statistical modeling and multiple-testing correction.
- **Lifelines** – survival analysis and Cox proportional hazards modeling.
- **Scikit-learn** – preprocessing and principal component analysis.
- **Matplotlib and Seaborn** – scientific visualization.
- **Plotly** – interactive visualizations.
- **Streamlit** – interactive dashboard.
- **Pytest** – automated testing.
- **Git and GitHub** – version control and project hosting.
- **Zenodo** – research software archiving and DOI assignment.

## Citation

If you use this project in research or other work, please cite the archived release.

**Project:** TCGA-LAML Integrative Multi-Omics Analysis Pipeline
**Version:** 1.0.0
**DOI:** [10.5281/zenodo.25798508](https://doi.org/10.5281/zenodo.25798508)

### BibTeX

```
@software{mosallanejad_tcga_laml_multiomics,
  author    = {Mosallanejad, Amin},
  title     = {TCGA-LAML Integrative Multi-Omics Analysis Pipeline},
  version   = {1.0.0},
  year      = {2026},
  doi       = {10.5281/zenodo.25798508},
  url       = {https://doi.org/10.5281/zenodo.25798508}
}
```

## License

This project is distributed under the MIT License. See the [LICENSE](LICENSE) file for details.

## Acknowledgements

This project uses data generated by The Cancer Genome Atlas (TCGA) Research Network.

The author acknowledges the researchers, clinicians, data contributors, and infrastructure teams who made these molecular and clinical datasets available to the scientific community.

**For questions, suggestions, or reproducibility discussions, please use the GitHub repository.**

[Back to top](#tcga-laml-integrative-multi-omics-analysis-pipeline)
