# TCGA-LAML Integrated Multi-Omics Analysis

## Comprehensive Project Report

**Project:** TCGA-LAML Integrative Multi-Omics Analysis Pipeline
**Project owner:** Amin Mosallanejad
**Report date:** 30 December 2026
**Disease:** Acute Myeloid Leukemia (AML)
**Primary data source:** The Cancer Genome Atlas (TCGA)
**Data repository:** Genomic Data Commons (GDC)
**Project status:** Core analyses, multi-omics integration, interactive dashboard, and automated software tests completed.

# Abstract

Acute Myeloid Leukemia (AML) is a heterogeneous hematological malignancy characterized by substantial molecular and clinical variation. Integrative analysis of transcriptomic, epigenetic, and clinical data can help characterize this heterogeneity and identify molecular patterns associated with patient outcomes.

This project developed a reproducible Python-based bioinformatics pipeline for the analysis of TCGA-LAML data. The workflow incorporated RNA sequencing (RNA-seq), DNA methylation beta values, and clinical annotations obtained through the Genomic Data Commons (GDC).

The initial data inventory contained 4,099 files across multiple genomic and clinical data categories. A total of 151 RNA-seq STAR count files were downloaded and validated. Clinical information was available for 200 patients, with 151 patients successfully matched to the RNA-seq cohort. Following survival endpoint quality control, 140 patients were retained for the primary overall survival analysis, including 87 death events and 53 censored observations.

Survival analysis identified significant differences among cytogenetic risk groups. In an age-adjusted Cox model, Intermediate/Normal and Poor risk groups showed higher hazards of death compared with the Favorable group. Genome-wide univariate Cox screening evaluated 31,216 filtered genes and identified 874 genes with an FDR below 0.05. Subsequent adjusted analyses and sensitivity testing identified 46 candidate genes with consistent statistical significance across the primary and zero-day-exclusion analyses.

DNA methylation analysis included 137 matched patients and 405,572 retained CpG probes after probe-level missingness filtering. Principal component analysis (PCA) identified associations between methylation-derived components and clinical variables, particularly patient age.

RNA-seq PCA was performed in the same 137-patient cohort. Cross-omics analysis examined 100 RNA and methylation component pairs. After adjustment for age and cytogenetic risk, 22 associations remained statistically significant. Bootstrap analysis using 1,000 resampling iterations supported the internal stability of all 22 associations.

The project also delivered a six-section Streamlit dashboard and an automated validation suite, with all 11 unit tests passing.

Overall, the project demonstrates an end-to-end computational workflow for TCGA-LAML data acquisition, quality control, survival analysis, gene-level screening, methylation analysis, and exploratory multi-omics integration. All findings are exploratory and require independent external validation before any clinical interpretation.

**Keywords:** Acute Myeloid Leukemia, TCGA-LAML, RNA-seq, DNA methylation, survival analysis, Cox regression, Kaplan–Meier, PCA, multi-omics integration, bootstrap, bioinformatics.

# 1. Introduction

Acute Myeloid Leukemia is a heterogeneous hematological cancer characterized by abnormal proliferation and differentiation of myeloid precursor cells. Patients with AML can exhibit substantial differences in molecular characteristics, clinical presentation, treatment response, and survival outcomes.

Genomic and transcriptomic alterations contribute to AML heterogeneity. DNA methylation represents another important molecular layer that may reflect epigenetic variation. Integrating these molecular measurements with clinical information provides an opportunity to investigate relationships between molecular profiles, patient characteristics, and survival outcomes.

The Cancer Genome Atlas (TCGA) provides publicly accessible molecular and clinical data that support computational investigation of cancer biology.

This project uses the TCGA-LAML cohort to develop a reproducible multi-omics analysis workflow. The analysis combines RNA-seq expression measurements, DNA methylation beta values, clinical annotations, and survival outcomes.

The project is designed as an exploratory computational biology study and a reproducible software portfolio. It is not intended to develop a clinically validated prognostic model or diagnostic tool.

# 2. Project Objectives

The primary objectives were:

1. Retrieve relevant TCGA-LAML molecular and clinical data through the GDC API.
2. Perform structural and numerical quality control on downloaded RNA-seq files.
3. Harmonize sample-level and patient-level identifiers.
4. Construct a clinically interpretable overall survival endpoint.
5. Characterize survival distributions across cytogenetic risk groups.
6. Evaluate clinical associations using Kaplan–Meier and Cox proportional hazards models.
7. Perform genome-wide exploratory gene–survival screening.
8. Assess the robustness of candidate gene associations through sensitivity analyses.
9. Investigate DNA methylation variation using HumanMethylation450 beta values.
10. Perform PCA independently on RNA-seq and DNA methylation data using a shared patient cohort.
11. Investigate cross-omics associations between transcriptomic and methylation-derived components.
12. Evaluate the internal robustness of adjusted cross-omics associations using bootstrap resampling.
13. Implement an interactive dashboard for visualization of analytical results.
14. Establish automated software validation tests.

# 3. Data Sources and Initial Inventory

## 3.1 Data acquisition

Data were obtained from the Genomic Data Commons using the GDC API.

The initial open-access inventory contained 4,099 files distributed across multiple data categories.

| Data category               | Number of files |
| --------------------------- | --------------- |
| Copy Number Variation       | 1,666           |
| DNA Methylation             | 1,164           |
| Transcriptome Profiling     | 710             |
| Biospecimen                 | 205             |
| Clinical                    | 201             |
| Simple Nucleotide Variation | 153             |
| **Total**                   | **4,099**       |

The initial inventory identified:

- 151 RNA-seq files.
- 388 DNA methylation beta-value files.
- 201 clinical supplement files.

These inventory counts describe available files and do not necessarily represent independent patient observations. Patient-level matching was therefore performed before downstream analyses.

## 3.2 RNA-seq data

The RNA-seq dataset consisted of 151 open-access STAR gene-level count files.

All selected files represented primary blood-derived cancer samples from the TCGA-LAML project.

The selected workflow was STAR Counts.

The downloaded files were used to construct raw count and TPM expression matrices.

## 3.3 Clinical data

Clinical information was obtained from the GDC clinical supplement.

The clinical dataset contained 200 patient records and included the following variables:

- Vital status.
- Days to death.
- Days to last follow-up.
- Age at initial pathological diagnosis.
- Cytogenetic risk classification.

The clinical information was used to construct the overall survival endpoint and investigate clinical associations.

## 3.4 DNA methylation data

The initial methylation inventory contained 388 beta-value files from 194 unique patients.

Two methylation platforms were represented:

- HumanMethylation27.
- HumanMethylation450.

The HumanMethylation450 platform was selected for the primary methylation analysis because it provided the larger probe set.

The final matched methylation cohort contained 137 patients.

# 4. Data Processing and Quality Control

## 4.1 RNA-seq acquisition and validation

A total of 151 STAR count files were downloaded successfully.

| Metric                         | Result    |
| ------------------------------ | --------- |
| Selected RNA-seq files         | 151       |
| Successfully downloaded        | 151       |
| Failed downloads               | 0         |
| Download success rate          | 100%      |
| Approximate downloaded size    | 610.1 MiB |
| Structural QC failures         | 0         |
| Genes in raw expression matrix | 60,660    |
| Samples in expression matrix   | 151       |

All 151 files passed the implemented structural and numerical quality-control checks.

Validation included:

- Expected file structure and columns.
- Numeric expression values.
- Non-negative count values.
- Integer-valued raw counts.
- Consistency of gene identifiers.
- Successful construction of expression matrices.

The resulting matrices contained:

- Raw counts: 60,660 genes × 151 samples.
- TPM: 60,660 genes × 151 samples.

The STAR files included unstranded, stranded-first, and stranded-second count measurements. The current raw-count matrix uses the unstranded column. Library strandedness should be verified before performing formal count-based differential-expression analysis.

TPM values were retained for exploratory expression analysis and survival-associated gene screening. They should not be substituted for raw counts in count-based differential-expression methods.

## 4.2 Exploratory RNA expression quality control

An exploratory expression filter retained genes with TPM ≥ 1 in at least 10% of samples, corresponding to at least 16 of 151 patients.

| Metric                                       | Result        |
| -------------------------------------------- | ------------- |
| Original genes                               | 60,660        |
| Retained genes                               | 30,915        |
| Removed genes                                | 29,745        |
| Retained fraction                            | 50.98%        |
| Samples                                      | 151           |
| Minimum samples meeting expression threshold | 16            |
| Mean detected genes per sample               | 37,732.45     |
| Standard deviation                           | 1,535.79      |
| Minimum detected genes per sample            | 32,854        |
| Median detected genes per sample             | 37,713        |
| Maximum detected genes per sample            | 44,161        |
| Mean total raw counts per sample             | 31,885,487.30 |

The retained genes represented approximately 51% of the original expression features.

This filtering step was designed for exploratory expression analysis and visualization. A separate outcome-independent filtering procedure was subsequently applied to the survival-analysis cohort.

## 4.3 Sample-to-patient harmonization

RNA-seq sample identifiers were harmonized with patient-level identifiers.

| Metric                                  | Result |
| --------------------------------------- | ------ |
| RNA expression samples                  | 151    |
| Manifest records                        | 151    |
| Unique RNA patients                     | 151    |
| Patients with multiple RNA files        | 0      |
| Duplicate patient records after mapping | 0      |
| Unmatched matrix samples                | 0      |
| Unmatched manifest samples              | 0      |

All RNA-seq samples were successfully mapped to unique patients.

No patient-level aggregation was required because each patient was represented by one selected RNA-seq file.

## 4.4 Clinical quality control

The clinical supplement contained 200 patient records.

| Clinical variable         | Available records | Missing records |
| ------------------------- | ----------------- | --------------- |
| Vital status              | 200               | 0               |
| Days to last follow-up    | 68                | 132             |
| Days to death             | 120               | 80              |
| Age at diagnosis          | 200               | 0               |
| Cytogenetic risk category | 197               | 3               |

The full clinical cohort contained:

- 133 deceased patients.
- 67 living patients.

These figures describe the complete clinical dataset, not the final RNA-matched survival cohort.

## 4.5 RNA-seq and clinical matching

An initial matching attempt produced no overlap because a shortened clinical identifier was used.

The matching procedure was corrected by using the complete patient barcode in both datasets.

| Metric                       | Patients |
| ---------------------------- | -------- |
| RNA-seq patients             | 151      |
| Clinical patients            | 200      |
| Shared RNA–clinical patients | 151      |
| RNA-only patients            | 0        |
| Clinical-only patients       | 49       |

All 151 RNA-seq patients had corresponding clinical records.

This established the patient-level foundation for survival analysis.

# 5. Overall Survival Endpoint Construction

## 5.1 Survival endpoint definition

Overall survival was defined using the clinical vital-status information.

For deceased patients:

- Event indicator = 1.
- Survival time = days to death.

For living patients:

- Event indicator = 0.
- Survival time = days to last follow-up.

Patients without a valid survival time under the status-based definition were excluded.

## 5.2 Final survival cohort

Of the 151 RNA–clinical matched patients, 140 had valid overall survival endpoints.

| Metric                      | Result |
| --------------------------- | ------ |
| Matched RNA–clinical cohort | 151    |
| Final survival cohort       | 140    |
| Excluded patients           | 11     |
| Retained proportion         | 92.7%  |
| Death events                | 87     |
| Censored observations       | 53     |

The final survival cohort consisted of 87 death events and 53 censored observations.

## 5.3 Zero-day survival observations

Ten patients had zero-day survival observations.

| Zero-day observation              | Number |
| --------------------------------- | ------ |
| Death events on day zero          | 9      |
| Censored observations on day zero | 1      |
| **Total**                         | **10** |

These observations were retained in the primary survival analysis.

They were not automatically changed to one day or removed. Instead, their potential influence was evaluated through sensitivity analyses excluding zero-day observations.

This approach preserved the original clinical information while allowing assessment of the sensitivity of the findings to zero-time records.

## 5.4 Descriptive survival statistics

| Statistic                     | Result      |
| ----------------------------- | ----------- |
| Patients                      | 140         |
| Death events                  | 87          |
| Censored observations         | 53          |
| Mean observed survival time   | 577.14 days |
| Standard deviation            | 603.39 days |
| Median observed survival time | 334.5 days  |
| First quartile                | 153 days    |
| Third quartile                | 799.5 days  |
| Minimum                       | 0 days      |
| Maximum                       | 2,861 days  |

The median observed time differs from the Kaplan–Meier estimated median because the former is a descriptive statistic of observed times and does not account for censoring in the same way as survival estimation.

# 6. Clinical Survival Analysis

## 6.1 Overall Kaplan–Meier analysis

Kaplan–Meier estimation was performed using the final 140-patient survival cohort.

The analysis included:

- 140 patients.
- 87 death events.
- 53 censored observations.

The estimated median overall survival was:

**577 days, approximately 18.96 months.**

Estimated survival probabilities were:

| Time point | Estimated survival probability |
| ---------- | ------------------------------ |
| 6 months   | 77.96%                         |
| 12 months  | 55.63%                         |
| 24 months  | 43.67%                         |

These estimates are exploratory cohort-level results and should not be interpreted as generalizable predictions for individual patients.

## 6.2 Cytogenetic risk classification

Cytogenetic risk information was available for 138 of the 140 survival patients.

The risk groups were:

| Risk group          | Patients | Deaths | Censored |
| ------------------- | -------- | ------ | -------- |
| Favorable           | 30       | 10     | 20       |
| Intermediate/Normal | 77       | 53     | 24       |
| Poor                | 31       | 22     | 9        |
| **Total**           | **138**  | **85** | **53**   |

Two patients lacked usable cytogenetic risk classification and were excluded from risk-group analyses.

## 6.3 Kaplan–Meier analysis by cytogenetic risk

The Kaplan–Meier estimates showed differences in survival distributions among the three cytogenetic risk groups.

| Risk group          | Median overall survival |
| ------------------- | ----------------------- |
| Favorable           | Not reached             |
| Intermediate/Normal | 489 days                |
| Poor                | 274 days                |

The overall log-rank test identified a statistically significant difference among the three groups.

- Chi-square statistic: 15.037.
- Degrees of freedom: 2.
- p-value: 0.000543.

The Favorable group had the longest estimated survival, while the Poor group had the shortest estimated median survival.

## 6.4 Pairwise log-rank comparisons

Pairwise comparisons were performed with Holm correction for multiple testing.

| Comparison                       | Adjusted p-value | Interpretation  |
| -------------------------------- | ---------------- | --------------- |
| Favorable vs Intermediate/Normal | 0.001844         | Significant     |
| Favorable vs Poor                | 0.001104         | Significant     |
| Intermediate/Normal vs Poor      | 0.202            | Not significant |

The significant overall test was primarily supported by differences between the Favorable group and each of the other two groups.

The analysis did not provide sufficient evidence of a statistically significant difference between Intermediate/Normal and Poor groups in the pairwise comparison.

## 6.5 Univariable Cox proportional hazards analysis

Univariable Cox models were fitted to evaluate the association between cytogenetic risk and overall survival.

Using Favorable risk as the reference group:

| Risk group          | Hazard ratio | 95% confidence interval | p-value  |
| ------------------- | ------------ | ----------------------- | -------- |
| Intermediate/Normal | 2.93         | 1.48–5.78               | 0.001944 |
| Poor                | 4.13         | 1.93–8.83               | 0.000260 |

Both non-favorable groups showed higher estimated hazards of death relative to the Favorable group.

These estimates are unadjusted associations and do not establish independent prognostic effects.

## 6.6 Age-adjusted multivariable Cox analysis

A multivariable Cox model was fitted with age and cytogenetic risk group.

The model included 138 patients and 85 death events.

Using Favorable risk as the reference group:

| Variable                  | Hazard ratio | 95% confidence interval | p-value  |
| ------------------------- | ------------ | ----------------------- | -------- |
| Intermediate/Normal       | 2.60         | 1.30–5.19               | 0.006773 |
| Poor                      | 3.00         | 1.38–6.52               | 0.005539 |
| Age, per 10-year increase | 1.442        | 1.234–1.687             | 0.000004 |

After adjustment for age, both Intermediate/Normal and Poor risk groups retained statistically significant associations with higher hazards of death compared with the Favorable group.

Age was also significantly associated with overall survival.

The adjusted results suggest that the observed risk-group associations were not fully explained by age differences in this cohort.

These findings remain exploratory and do not establish causality or clinical predictive validity.

## 6.7 Sensitivity analysis excluding zero-day observations

A sensitivity analysis was performed after excluding the ten zero-day survival observations.

The resulting cohort contained 128 patients and 76 death events.

| Variable                  | Hazard ratio | 95% confidence interval | p-value  |
| ------------------------- | ------------ | ----------------------- | -------- |
| Intermediate/Normal       | 2.88         | 1.40–5.94               | 0.004195 |
| Poor                      | 2.83         | 1.23–6.53               | 0.014629 |
| Age, per 10-year increase | 1.388        | 1.18–1.63               | 0.000058 |

The associations remained statistically significant after excluding zero-day observations.

The consistency of the direction and statistical significance supports the robustness of the primary clinical survival findings to this specific sensitivity analysis.

## 6.8 Age nonlinearity assessment

The relationship between age and survival was evaluated using linear and spline-based Cox models.

| Metric                        | Result      |
| ----------------------------- | ----------- |
| Patients                      | 138         |
| Death events                  | 85          |
| Median age                    | 57 years    |
| Age range                     | 21–88 years |
| Linear model AIC              | 690.833     |
| Spline model AIC              | 693.410     |
| Likelihood-ratio test p-value | 0.331       |

The likelihood-ratio test did not identify statistically significant evidence of nonlinearity.

The linear age term was therefore retained for the primary adjusted Cox model.

## 6.9 Proportional hazards assumption

The proportional hazards assumption was evaluated using Schoenfeld residual-based tests with rank and Kaplan–Meier time transformations.

Primary cohort:

| Variable            | Rank-based p-value |
| ------------------- | ------------------ |
| Age per 10 years    | 0.0577             |
| Intermediate/Normal | 0.2129             |
| Poor                | 0.9966             |

The Kaplan–Meier transformation also did not identify statistically significant violations. The age test produced a p-value of 0.0935.

In the zero-time-excluded sensitivity cohort:

| Variable            | Rank-based p-value |
| ------------------- | ------------------ |
| Age per 10 years    | 0.2175             |
| Intermediate/Normal | 0.4446             |
| Poor                | 0.9661             |

No statistically significant proportional hazards violation was detected at the 0.05 level.

The age result in the primary model was relatively close to the conventional significance threshold and should be interpreted cautiously.

Failure to detect a violation does not prove that the proportional hazards assumption is exactly satisfied.

# 7. RNA-seq Gene-Level Survival Analysis

## 7.1 Construction of the expression–survival cohort

The RNA expression data were matched to the finalized survival cohort.

The resulting expression–survival dataset contained:

- 140 patients.
- 87 death events.
- 53 censored observations.
- 60,660 initial expression features.

The expression matrix contained no missing or non-numeric values after cohort construction.

## 7.2 Outcome-independent gene filtering

Genes were filtered based on expression rather than their association with survival.

The filtering criteria were:

- TPM ≥ 1 in at least 10% of patients.
- At least 14 of 140 patients meeting the expression threshold.
- Exclusion of genes with zero expression variance.
- Transformation to log2(TPM + 1) for subsequent analysis.

| Metric                  | Result       |
| ----------------------- | ------------ |
| Initial genes           | 60,660       |
| Retained genes          | 31,216       |
| Removed genes           | 29,444       |
| Retained fraction       | 51.46%       |
| Patients retained       | 140          |
| Final matrix dimensions | 31,216 × 140 |

The filtering procedure was independent of survival outcomes, reducing the risk of directly selecting genes based on their observed survival association.

## 7.3 Genome-wide univariate Cox screening

A genome-wide univariate Cox score-test screening was performed across all 31,216 filtered genes.

Analysis characteristics:

| Parameter                   | Value                 |
| --------------------------- | --------------------- |
| Genes tested                | 31,216                |
| Patients                    | 140                   |
| Death events                | 87                    |
| Censored observations       | 53                    |
| Zero-day records            | 10                    |
| Tied event handling         | Breslow approximation |
| Multiple-testing correction | Benjamini–Hochberg    |

Results:

| Metric                     | Result      |
| -------------------------- | ----------- |
| Genes with FDR below 0.05  | 874         |
| Percentage of tested genes | 2.80%       |
| Genes with FDR below 0.10  | 2,252       |
| Minimum nominal p-value    | 2.30 × 10⁻⁹ |
| Minimum adjusted FDR       | 7.2 × 10⁻⁵  |

The screening identified a substantial number of exploratory expression–survival associations.

However, these results were derived from univariable screening and do not establish independent prognostic effects.

## 7.4 Refitting of the top 50 candidate genes

The 50 genes with the strongest screening evidence were selected for full univariable Cox model fitting.

All 50 models converged successfully.

Hazard ratios were expressed per one-standard-deviation increase in log2(TPM + 1) expression.

Examples of leading results included:

| Ensembl gene identifier | Hazard ratio | 95% confidence interval |
| ----------------------- | ------------ | ----------------------- |
| ENSG00000125878.6       | 1.76         | 1.46–2.14               |
| ENSG00000159228.13      | 2.23         | 1.70–2.94               |
| ENSG00000240436.1       | 0.54         | 0.43–0.68               |

A hazard ratio above 1 indicates an association with a higher instantaneous hazard of death per standard-deviation increase in expression. A hazard ratio below 1 indicates an inverse association.

Importantly, the same cohort was used for initial selection and subsequent refitting. Therefore, the refitted estimates should not be interpreted as independent confirmation.

## 7.5 Age- and cytogenetic-risk-adjusted gene models

The top 50 candidate genes were further evaluated using multivariable Cox models adjusted for:

- Age.
- Cytogenetic risk group.

All 50 models converged in the primary analysis.

Primary analysis:

| Metric                        | Result |
| ----------------------------- | ------ |
| Candidate genes               | 50     |
| Patients                      | 138    |
| Death events                  | 85     |
| Censored observations         | 53     |
| Successfully converged models | 50     |
| Genes with FDR below 0.05     | 47     |

Sensitivity analysis excluding zero-day observations:

| Metric                    | Result |
| ------------------------- | ------ |
| Patients                  | 128    |
| Death events              | 76     |
| Censored observations     | 52     |
| Genes with FDR below 0.05 | 46     |

The results indicate that most selected candidate associations remained statistically significant after adjustment for age and cytogenetic risk.

## 7.6 Gene annotation

All 50 selected candidate genes were mapped to gene symbols using the GENCODE v36 annotation embedded in the GDC STAR gene-count files.

| Metric                        | Result |
| ----------------------------- | ------ |
| Genes in reference annotation | 60,616 |
| Selected candidate genes      | 50     |
| Successfully annotated genes  | 50     |
| Annotation success rate       | 100%   |

Selected annotated candidates included:

| Gene symbol | Adjusted HR | 95% confidence interval | FDR      |
| ----------- | ----------- | ----------------------- | -------- |
| UTF1        | 1.50        | 1.27–1.78               | 0.000079 |
| THEMIS3P    | 1.56        | 1.30–1.89               | 0.000079 |
| BATF        | 1.83        | 1.41–2.38               | 0.000084 |
| TAGLN2      | 1.74        | 1.37–2.21               | 0.000084 |
| CENPC       | 0.58        | 0.45–0.74               | 0.000110 |
| CBR1        | 1.93        | 1.43–2.61               | 0.000116 |
| SOCS1       | 1.71        | 1.32–2.20               | 0.000159 |
| CCND3       | 1.67        | 1.28–2.17               | 0.000529 |

Successful annotation establishes identifier-to-symbol mapping. It does not establish biological validation or clinical biomarker status.

## 7.7 Robustness of adjusted gene associations

The primary adjusted models were compared with the sensitivity models excluding zero-day observations.

| Metric                               | Result |
| ------------------------------------ | ------ |
| Candidate genes                      | 50     |
| Significant in both analyses         | 46     |
| Percentage significant in both       | 92%    |
| Same direction across both analyses  | 50     |
| Significant only in primary analysis | 1      |
| Not significant in either analysis   | 3      |
| Direction changes                    | 0      |
| Median absolute HR difference        | 0.0385 |

All 50 genes retained the same direction of association across the primary and sensitivity analyses.

Selected stable genes included CBR1, BATF, TAGLN2, SOCS1, CCND3, and CENPC.

These results indicate that most candidate gene associations were robust to the exclusion of zero-day observations.

However, this is internal sensitivity analysis rather than independent validation.

## 7.8 Gene-level Kaplan–Meier analysis

Kaplan–Meier analyses were performed for the 46 robust candidate genes.

Patients were divided into high- and low-expression groups using the median expression value.

| Parameter                   | Result             |
| --------------------------- | ------------------ |
| Genes evaluated             | 46                 |
| Patients per analysis       | 130                |
| Grouping method             | Median expression  |
| Zero-day observations       | Excluded           |
| Multiple-testing correction | Benjamini–Hochberg |

Following correction across the 46 gene-level log-rank tests:

- 43 genes showed significant survival differences.
- 3 genes did not retain significance.

Examples of non-significant genes included THEMIS3P, MYOSLID, and AC055876.4.

Selected leading results:

| Gene      | Log-rank p-value | FDR      |
| --------- | ---------------- | -------- |
| PARP3     | 1.98 × 10⁻⁷      | 0.000009 |
| CLCN5     | 8.46 × 10⁻⁷      | 0.000019 |
| RPL35AP14 | 1.41 × 10⁻⁶      | 0.000022 |
| TCF15     | 5.15 × 10⁻⁶      | 0.000049 |
| RHOBTB2   | 5.92 × 10⁻⁶      | 0.000049 |
| CCND3     | 8.38 × 10⁻⁶      | 0.000055 |
| UTF1      | 3.21 × 10⁻⁵      | 0.000164 |
| CBR1      | 6.25 × 10⁻⁵      | 0.000261 |
| BATF      | 0.00221          | 0.002762 |
| CENPC     | 0.01038          | 0.011641 |

The gene-level Kaplan–Meier results provide an additional exploratory visualization of expression-associated survival differences.

The Cox and Kaplan–Meier analyses do not have identical cohort sizes because their inclusion criteria differ. The results should therefore not be treated as directly interchangeable.

## 7.9 Proportional hazards diagnostics for candidate genes

Proportional hazards diagnostics were performed for the selected leading candidate genes.

For the ten genes assessed in the detailed PH validation step, no statistically significant proportional hazards violations remained after Benjamini–Hochberg correction.

This supports the continued use of the fitted models for exploratory association analysis, while recognizing that limited sample size can reduce the power of diagnostic tests.

# 8. DNA Methylation Analysis

## 8.1 Platform selection and cohort matching

The initial methylation inventory contained 388 files from 194 unique patients.

Two methylation file types were identified per patient:

- HumanMethylation27.
- HumanMethylation450.

The HumanMethylation450 platform was selected for the main analysis.

A total of 137 patients had eligible methylation data matching the common RNA-seq and clinical cohort.

All 137 selected methylation files passed the implemented file-size and checksum validation.

The downloaded methylation data represented approximately 1.72 GB.

## 8.2 Initial methylation quality control

Each selected methylation sample contained approximately 482,421 CpG probes in the initial processed matrix.

| Metric                        | Result     |
| ----------------------------- | ---------- |
| Patients                      | 137        |
| Initial probes per sample     | 482,421    |
| Total initial measurements    | 66,091,677 |
| Mean sample-level missingness | 13.82%     |
| Minimum sample missingness    | 13.28%     |
| Maximum sample missingness    | 19.27%     |
| Invalid beta values           | 0          |
| Duplicate CpG probes          | 0          |

The initial quality-control stage identified substantial missingness, requiring probe-level filtering before PCA.

## 8.3 Probe-level missingness filtering

CpG probes were filtered using a maximum missingness threshold of 5%.

| Metric                        | Result  |
| ----------------------------- | ------- |
| Initial CpG probes            | 482,421 |
| Probes missing in all samples | 63,587  |
| Retained probes               | 405,572 |
| Retained fraction             | 84.07%  |
| Removed fraction              | 15.93%  |
| Patients                      | 137     |

The final filtered matrix contained:

**405,572 CpG probes × 137 patients.**

Across the filtered matrix:

- Total measurements: 55,563,364.
- Remaining missing measurements: 60,951.
- Overall missingness: approximately 0.11%.
- Beta-value range: 0.00385–0.99641.

The filtering procedure substantially reduced missingness while retaining most CpG probes.

## 8.4 Missing-value handling

Median imputation was applied exclusively for PCA.

The original filtered beta-value matrix was not modified by the imputation step.

This distinction preserves the original filtered measurements while allowing PCA to be performed using a complete input matrix.

## 8.5 Methylation principal component analysis

PCA was performed on the filtered methylation matrix containing 405,572 probes across 137 patients.

| Metric       | Explained variance |
| ------------ | ------------------ |
| PC1          | 16.3866%           |
| PC2          | 9.1523%            |
| PC1 + PC2    | 25.5389%           |
| First 10 PCs | 47.8685%           |

The first two components explained approximately one-quarter of the total variation in the methylation data.

The first ten components collectively explained approximately 47.87%.

## 8.6 Association between methylation components and clinical variables

Methylation-derived principal components were examined in relation to age, cytogenetic risk, vital status, and observed survival time.

### PC2 and age

PC2 showed a positive association with age at diagnosis.

- Spearman correlation: ρ = 0.3726.
- FDR: 2.9 × 10⁻⁵.

This indicates that methylation PC2 scores tended to increase with patient age in the analyzed cohort.

### PC2 and cytogenetic risk

An unadjusted Kruskal–Wallis analysis identified a significant association between PC2 and cytogenetic risk groups.

- FDR: 0.0221.

However, the association was attenuated after adjustment for age.

- Age-adjusted overall p-value: 0.0699.

This suggests that age may partly explain the observed relationship between PC2 and cytogenetic risk.

### PC1 and observed survival time

PC1 showed a weak negative correlation with observed survival time.

- Spearman correlation: ρ = −0.2006.
- FDR: 0.0375.

This finding is exploratory. Observed survival time includes censored observations and therefore a simple correlation with follow-up time is not a substitute for a valid survival model.

Neither PC1 nor PC2 showed a statistically significant difference by vital status after multiple-testing correction.

## 8.7 Age-adjusted methylation component analysis

Adjusted regression models were constructed for:

- PC1 ~ age + cytogenetic risk.
- PC2 ~ age + cytogenetic risk.

HC3 robust standard errors were used.

| Analysis                          | PC1        | PC2        |
| --------------------------------- | ---------- | ---------- |
| Unadjusted risk association       | p = 0.358  | p = 0.022  |
| Adjusted overall risk association | p = 0.0296 | p = 0.0699 |

The adjusted analysis identified an overall association between PC1 and cytogenetic risk.

The unadjusted PC2–risk association was attenuated after controlling for age.

For PC2, the age coefficient in the adjusted model was 0.408, with p = 0.000977.

These findings suggest that age and cytogenetic risk may be related to different aspects of methylation-derived variation. They remain exploratory and do not establish independent clinical or biological effects.

# 9. RNA-seq Principal Component Analysis

## 9.1 Common cohort construction

RNA-seq PCA was performed using the same 137-patient cohort used for methylation PCA.

This common cohort enabled direct comparison of transcriptomic and methylation-derived sample patterns.

The RNA-seq input contained 31,216 filtered genes.

No zero-variance genes were detected in the PCA input.

Gene-wise z-score standardization was applied before PCA.

## 9.2 RNA-seq PCA results

| Metric                      | Result |
| --------------------------- | ------ |
| Patients                    | 137    |
| Input genes                 | 31,216 |
| Zero-variance genes removed | 0      |
| PC1 explained variance      | 15.03% |
| PC2 explained variance      | 8.22%  |
| PC1 + PC2                   | 23.25% |
| First 10 PCs                | 50.78% |

The first two components explained approximately 23.25% of total transcriptomic variation.

The first ten components explained approximately 50.78%.

## 9.3 Comparison of RNA-seq and methylation PCA

| Metric       | RNA-seq | DNA methylation |
| ------------ | ------- | --------------- |
| Patients     | 137     | 137             |
| PC1          | 15.03%  | 16.39%          |
| PC2          | 8.22%   | 9.15%           |
| PC1 + PC2    | 23.25%  | 25.54%          |
| First 10 PCs | 50.78%  | 47.87%          |

Both molecular layers showed distributed variation across multiple principal components.

The first two components did not capture all of the biological or technical variation in either dataset.

# 10. Multi-Omics Integration

## 10.1 Integration strategy

RNA-seq and DNA methylation PCA were performed independently using the same 137-patient cohort.

The integration analysis compared patient-level component scores across the two molecular layers.

The objective was to investigate coordinated variation between transcriptomic and methylation profiles.

This approach evaluates relationships between molecular data patterns. It does not directly test whether a specific CpG site regulates a specific gene.

## 10.2 Unadjusted cross-omics correlations

A total of 100 RNA-seq and methylation component pairs were examined.

Pearson and Spearman correlation analyses were performed, followed by Benjamini–Hochberg correction.

| Correlation method | Significant pairs after FDR correction |
| ------------------ | -------------------------------------- |
| Pearson            | 28                                     |
| Spearman           | 27                                     |

The strongest unadjusted association was observed between RNA PC7 and methylation PC4.

| Metric                | Result       |
| --------------------- | ------------ |
| RNA component         | PC7          |
| Methylation component | PC4          |
| Pearson correlation   | −0.617       |
| Pearson FDR           | 9.84 × 10⁻¹⁴ |
| Spearman correlation  | −0.600       |
| Spearman FDR          | 9.78 × 10⁻¹³ |

The agreement between Pearson and Spearman analyses suggests that this association was not entirely dependent on the choice of correlation method.

Other notable unadjusted relationships included:

- RNA PC6 and methylation PC6.
- RNA PC9 and methylation PC9.
- RNA PC4 and methylation PC3.

These findings indicate coordinated variation between the two molecular layers, although they may also reflect shared clinical or technical influences.

## 10.3 Adjustment for age and cytogenetic risk

To investigate whether the observed associations persisted after accounting for clinical covariates, partial correlations were calculated while controlling for:

- Age at diagnosis.
- Cytogenetic risk group.

The complete-case adjusted cohort contained 135 patients.

Across the 100 component pairs:

**22 associations remained significant after Benjamini–Hochberg correction at FDR < 0.05.**

The strongest adjusted association was observed between RNA PC6 and methylation PC6.

| Metric                       | Result       |
| ---------------------------- | ------------ |
| RNA component                | PC6          |
| Methylation component        | PC6          |
| Complete-case patients       | 135          |
| Adjusted partial correlation | −0.531587    |
| Adjusted p-value             | 5.44 × 10⁻¹¹ |
| Adjusted FDR                 | 5.44 × 10⁻⁹  |

Another notable adjusted association was:

| Metric                       | Result      |
| ---------------------------- | ----------- |
| RNA component                | PC7         |
| Methylation component        | PC4         |
| Adjusted partial correlation | −0.367285   |
| Adjusted FDR                 | 2.46 × 10⁻⁴ |

The strongest unadjusted association was not the strongest adjusted association.

This distinction is important because adjustment for age and cytogenetic risk changed the relative strength of some component relationships.

The strongest adjusted PC6–PC6 association involves components explaining only approximately 2.7–2.9% of variance in their respective molecular layers. It should therefore not be presented as the dominant pattern of the entire dataset.

## 10.4 Bootstrap robustness analysis

Bootstrap analysis was performed to evaluate the internal stability of the adjusted cross-omics associations.

Analysis parameters:

| Parameter                  | Result                   |
| -------------------------- | ------------------------ |
| Patients                   | 135                      |
| Component pairs examined   | 100                      |
| Adjusted significant pairs | 22                       |
| Bootstrap iterations       | 1,000                    |
| Covariates controlled      | Age and cytogenetic risk |

The bootstrap procedure assessed confidence intervals and directional consistency for the adjusted component associations.

Results:

| Robustness measure                                           | Result  |
| ------------------------------------------------------------ | ------- |
| Significant associations with 95% CI excluding zero          | 22 / 22 |
| Associations with direction preserved in at least 95% of iterations | 22 / 22 |

The strongest association was RNA PC6 versus methylation PC6.

| Metric                            | Result           |
| --------------------------------- | ---------------- |
| Adjusted partial correlation      | −0.532           |
| Bootstrap 95% confidence interval | −0.638 to −0.397 |
| Direction preservation            | 100%             |
| Adjusted FDR                      | 5.44 × 10⁻⁹      |

All 22 adjusted significant associations retained confidence intervals excluding zero and showed at least 95% directional consistency.

These results support internal statistical robustness within the analyzed cohort.

Bootstrap resampling does not constitute independent external validation and cannot eliminate residual confounding.

## 10.5 Interpretation of cross-omics findings

The integration analysis identified coordinated variation between RNA-seq and DNA methylation component scores.

Several associations persisted after adjustment for age and cytogenetic risk, suggesting that these measured clinical variables did not fully explain the observed cross-omics relationships.

However, the results should be interpreted cautiously.

Potential sources of residual variation include:

- Technical batch effects.
- Differences in cellular composition.
- Unmeasured clinical variables.
- Biological heterogeneity.
- Other sources of molecular variation not represented by the adjustment variables.

The analysis does not demonstrate direct molecular regulation between DNA methylation and gene expression.

A validated CpG-to-gene mapping and dedicated locus-level analyses would be required to investigate such relationships.

# 11. Software Development and Reproducibility

## 11.1 Analysis pipeline

The project was implemented in Python and organized into sequential analysis scripts.

The pipeline includes:

1. GDC metadata retrieval.
2. Initial file inventory.
3. RNA-seq file selection.
4. RNA-seq downloading.
5. RNA-seq structural validation.
6. Expression quality control.
7. Sample-to-patient harmonization.
8. Clinical data acquisition.
9. Clinical quality control.
10. RNA–clinical matching.
11. Survival endpoint construction.
12. Descriptive survival analysis.
13. Kaplan–Meier estimation.
14. Cytogenetic risk analysis.
15. Cox regression and pairwise comparisons.
16. Survival sensitivity analyses.
17. Age nonlinearity and proportional hazards diagnostics.
18. Gene filtering and genome-wide survival screening.
19. Candidate gene refitting and adjusted models.
20. Gene annotation and robustness assessment.
21. Gene-level Kaplan–Meier analysis.
22. Methylation manifest construction and downloading.
23. Methylation quality control and missingness filtering.
24. Methylation PCA and clinical association analysis.
25. RNA-seq PCA on the common cohort.
26. Cross-omics component correlation analysis.
27. Adjusted cross-omics analysis.
28. Bootstrap robustness assessment.

The scripts are organized under the project's `src/` directory.

## 11.2 Interactive Streamlit dashboard

A Streamlit dashboard was developed to make the analytical results accessible through an interactive interface.

The dashboard contains six sections:

1. **Project Overview** — project objectives, datasets, and analytical summary.
2. **Survival Analysis** — overall survival and cytogenetic risk analysis.
3. **Gene Analysis** — candidate gene associations and survival results.
4. **RNA-seq PCA** — transcriptomic principal component analysis.
5. **DNA Methylation** — methylation quality control, PCA, and clinical associations.
6. **Multi-Omics Integration** — adjusted cross-omics associations and bootstrap robustness.

The dashboard was successfully launched and all six analytical sections were checked in the browser. Their visualizations were rendered successfully.

## 11.3 Automated software validation

A data-independent validation module was implemented in `src/validation.py`.

Automated tests were implemented using pytest.

The test suite covered:

- Survival endpoint validation.
- Invalid survival event detection.
- Cytogenetic risk group validation.
- Gene-level Cox result validation.
- FDR validity checks.
- Gene-level Kaplan–Meier result validation.
- RNA–methylation PCA cohort alignment.
- Invalid cohort alignment detection.
- Adjusted cross-omics correlation validation.
- Bootstrap robustness validation.
- Invalid bootstrap result detection.

Final test execution:

| Validation metric     | Result       |
| --------------------- | ------------ |
| Total automated tests | 11           |
| Passed tests          | 11           |
| Failed tests          | 0            |
| Python version        | 3.13.5       |
| Test framework        | pytest 9.2.0 |

**All 11 automated tests passed successfully.**

The dashboard also passed Python syntax compilation.

These tests validate defined data and software integrity rules. They do not independently reproduce every statistical result or establish biological validity.

## 11.4 Software environment

The project uses the following main technologies:

| Technology   | Purpose                            |
| ------------ | ---------------------------------- |
| Python       | Main programming language          |
| pandas       | Data processing                    |
| NumPy        | Numerical operations               |
| SciPy        | Statistical analysis               |
| scikit-learn | PCA and machine learning utilities |
| statsmodels  | Statistical modeling               |
| lifelines    | Survival analysis                  |
| Matplotlib   | Static visualization               |
| Seaborn      | Statistical visualization          |
| Plotly       | Interactive visualization          |
| Streamlit    | Interactive dashboard              |
| requests     | GDC API communication              |
| pytest       | Automated software testing         |

The environment was managed through a Python virtual environment.

Dependency consistency was checked using `pip check`, which reported no broken requirements.

# 12. Overall Interpretation

The project produced several important analytical findings.

First, the RNA-seq and clinical datasets could be harmonized successfully, resulting in a 151-patient matched cohort. A valid overall survival endpoint was constructed for 140 patients.

Second, cytogenetic risk groups showed statistically significant differences in survival distributions. Age-adjusted Cox models retained significant associations for Intermediate/Normal and Poor risk groups compared with the Favorable group. The findings remained directionally consistent in a sensitivity analysis excluding zero-day observations.

Third, genome-wide gene-level screening identified 874 genes with FDR below 0.05. Subsequent adjusted models and sensitivity analyses identified a substantial subset of candidate genes with consistent associations. Gene-level Kaplan–Meier analysis also identified significant differences for 43 of the 46 robust candidates.

Fourth, DNA methylation analysis retained 405,572 CpG probes across 137 patients after missingness filtering. Methylation PC2 showed a clear association with age, while its unadjusted association with cytogenetic risk was attenuated after age adjustment.

Fifth, RNA-seq and methylation PCA were performed using the same 137-patient cohort, enabling direct comparison of component scores. Twenty-two cross-omics associations remained significant after adjustment for age and cytogenetic risk.

Finally, bootstrap analysis supported the internal stability of these 22 adjusted associations across 1,000 resampling iterations.

Together, these findings demonstrate the feasibility of an integrated computational workflow for transcriptomic, epigenetic, and clinical analysis in TCGA-LAML.

# 13. Limitations

Several limitations must be considered when interpreting the results.

## 13.1 Cohort size

The final survival cohort contained 140 patients, while the common multi-omics cohort contained 137 patients. The adjusted cross-omics cohort contained 135 complete cases.

These sample sizes limit statistical power, particularly for complex multivariable models.

## 13.2 Exploratory gene selection

Candidate genes were selected and evaluated using the same underlying patient cohort.

This introduces potential selection bias and may result in optimistic estimates of effect sizes and statistical significance.

The 46 robust candidates should therefore be considered exploratory associations rather than validated prognostic biomarkers.

## 13.3 Lack of external validation

No independent external patient cohort was used to validate the survival-associated genes or cross-omics relationships.

Independent validation is required before generalizing these findings.

## 13.4 Residual confounding

The adjusted cross-omics analysis controlled for age and cytogenetic risk.

However, other potential confounders, including technical batch effects and cellular composition, were not fully accounted for.

## 13.5 PCA interpretation

Principal components represent mathematical patterns of variation.

They do not automatically correspond to specific biological pathways or mechanisms.

The direction of a principal component is arbitrary, and component correlations should be interpreted as relationships between sample-level variation patterns.

## 13.6 Methylation and gene-expression interpretation

The integration analysis compared RNA-seq and methylation component scores.

It did not directly establish locus-specific methylation effects on gene expression.

A validated CpG-to-gene mapping and dedicated regulatory analyses would be required for such conclusions.

## 13.7 Bootstrap limitations

Bootstrap resampling assessed the internal statistical stability of the adjusted cross-omics associations.

It does not replace independent external validation, remove all sources of bias, or establish generalizability to other AML populations.

## 13.8 Clinical interpretation

The project was designed for computational research and portfolio demonstration.

No result should be used as a clinical diagnostic, treatment-selection, or patient-level prognostic recommendation.

# 14. Conclusions

This project successfully developed an end-to-end bioinformatics workflow for exploratory multi-omics analysis of TCGA-LAML data.

The pipeline integrated RNA-seq expression profiles, clinical annotations, overall survival outcomes, and DNA methylation beta values.

The major achievements were:

- Successful acquisition and validation of 151 RNA-seq files.
- Successful matching of 151 RNA-seq patients to clinical records.
- Construction of a 140-patient overall survival cohort.
- Identification of significant survival differences across cytogenetic risk groups.
- Development of age-adjusted Cox models and sensitivity analyses.
- Genome-wide screening of 31,216 genes.
- Identification of 46 candidate genes with robust significance across primary and sensitivity analyses.
- Construction and quality control of a 137-patient methylation matrix containing 405,572 retained CpG probes.
- PCA of both RNA-seq and DNA methylation data in a common patient cohort.
- Identification of 22 adjusted cross-omics component associations.
- Bootstrap assessment supporting the internal robustness of all 22 associations.
- Development and successful execution of a six-section Streamlit dashboard.
- Successful completion of all 11 automated software validation tests.

The project demonstrates practical skills in bioinformatics data acquisition, data harmonization, statistical survival analysis, gene-level screening, epigenetic data processing, dimensionality reduction, multi-omics integration, visualization, and software validation.

The results provide a foundation for further investigation of molecular heterogeneity in AML. Independent validation and additional biological interpretation remain necessary before the findings can support clinical or mechanistic conclusions.

# 15. Future Directions

The following activities would strengthen the scientific and technical value of the project:

1. Validate candidate gene associations in an independent AML cohort.
2. Investigate the biological functions and pathways associated with robust candidate genes.
3. Explore locus-level relationships between DNA methylation and gene expression using validated CpG-to-gene annotations.
4. Investigate potential batch effects and cellular-composition confounding.
5. Extend survival models with additional clinically justified covariates where sample size permits.
6. Evaluate model stability using appropriate resampling or independent validation strategies.
7. Improve the documentation of the complete pipeline execution order.
8. Finalize repository documentation and prepare a public GitHub release containing code and documentation only.

# 16. Data Availability and Responsible Data Handling

The project uses publicly accessible TCGA-LAML data obtained through the Genomic Data Commons.

Raw and processed patient-level datasets are maintained locally and excluded from version control.

The public repository should contain original source code, documentation, software configuration, and appropriately reviewed non-identifying materials.

Raw TCGA files, patient-level clinical records, patient identifiers, and derived sample-level matrices should not be uploaded to the public repository.

Users reproducing the project should obtain the required data independently through GDC and follow the applicable data-use requirements.

# 17. Reproducibility and Project Deliverables

The project deliverables include:

- GDC API client and data acquisition scripts.
- RNA-seq download and validation workflow.
- Clinical matching and survival endpoint construction.
- Clinical survival analysis scripts.
- Gene-level survival screening and robustness analysis.
- DNA methylation acquisition and QC workflow.
- RNA-seq and methylation PCA scripts.
- Cross-omics correlation and bootstrap analysis.
- Streamlit interactive dashboard.
- Automated validation module.
- Pytest test suite.
- Project documentation and dependency specifications.

The analytical outputs are stored locally in the project results and reports directories. Patient-level data and derived matrices are excluded from public version control.

## Final Project Statement

The TCGA-LAML Integrated Multi-Omics Analysis project demonstrates the development of a reproducible computational biology workflow combining transcriptomic, epigenetic, and clinical survival data.

Beyond performing individual statistical analyses, the project integrates data acquisition, quality control, patient-level harmonization, survival modeling, gene-level association screening, dimensionality reduction, cross-omics analysis, bootstrap robustness assessment, interactive visualization, and automated software validation.

The project provides a practical demonstration of bioinformatics and computational biology skills, while maintaining appropriate distinctions between exploratory statistical associations, internal robustness, independent validation, and clinical evidence.

**All findings remain exploratory and should be independently validated before biological or clinical conclusions are drawn.**

**End of Report**

**Author:** Amin Mosallanejad
**Project:** TCGA-LAML Integrated Multi-Omics Analysis
**Date:** 30 December 2026