# TCGA-LAML Multi-Omics Analysis Pipeline
## Project Progress Report â€” Complete Consolidated Final Version

**Report date:** 30 December 2026  
**Project owner:** Amin Mosallanejad  
**Project status:** All major analyses completed â€” GDC acquisition, RNA-seq QC, clinical QC and matching, survival endpoint construction, descriptive survival analysis, Kaplanâ€“Meier, cytogenetic risk survival, univariate/multivariate Cox PH, pairwise Log-rank, sensitivity analyses, age nonlinearity assessment, gene filtering, genome-wide survival screening, top-gene Cox refitting, covariate-adjusted geneâ€“survival analysis, gene annotation, robustness assessment, Kaplanâ€“Meier of robust genes, DNA methylation acquisition and QC, methylation PCA, RNA PCA, cross-omics integration, confounding adjustment, bootstrap robustness analysis, automated testing, and Streamlit dashboard validation.  
**Scope:** Exploratory, reproducible analysis of TCGA-LAML RNA-seq and clinical data, with DNA methylation multi-omics integration.

---

## 1. Project objective

Build a reproducible bioinformatics workflow for TCGA-LAML that acquires and validates public GDC data, harmonizes RNA-seq and clinical records, performs exploratory expression and clinical/survival analyses, integrates DNA methylation data, and ultimately presents selected results in a documented portfolio project.

The project is exploratory and computational. It is not intended to provide clinical predictions, diagnostic recommendations, or causal conclusions.

## 2. GDC data inventory

The initial open-access GDC inventory contained **4,099 files**:

| Data type                           | Files |
| ----------------------------------- | ----: |
| Masked Intensities                  |   776 |
| Gene Level Copy Number              |   498 |
| Masked Copy Number Segment          |   397 |
| Copy Number Segment                 |   397 |
| Allele-specific Copy Number Segment |   374 |
| Methylation Beta Value              |   388 |
| Biospecimen Supplement              |   205 |
| Clinical Supplement                 |   201 |
| Isoform Expression Quantification   |   188 |
| miRNA Expression Quantification     |   188 |
| Raw Intensities                     |   183 |
| Masked Somatic Mutation             |   153 |
| Gene Expression Quantification      |   151 |

**Files by data category:**

| Data category               | Files |
| --------------------------- | ----: |
| Copy Number Variation       | 1,666 |
| DNA Methylation             | 1,164 |
| Transcriptome Profiling     |   710 |
| Biospecimen                 |   205 |
| Clinical                    |   201 |
| Simple Nucleotide Variation |   153 |

The inventory included **151 RNA-seq files**, **388 methylation beta-value files**, and **201 clinical supplement files**. Initial metadata counts reported **151 unique RNA patient IDs**, **194 methylation patient IDs**, and **200 clinical patient IDs**.

**Interpretation caution:** file counts and distinct patient identifiers in metadata are not, by themselves, proof of one independent biological observation per patient.

## 3. RNA-seq acquisition and validation

- Selected **151** open-access `STAR - Counts` RNA-seq files (sample type: Primary Blood Derived Cancer - Peripheral Blood).
- Downloaded all **151** files successfully; **0** failed downloads.
- Download success rate: **100%**.
- Downloaded data size: **639,823,772 bytes** (approximately **610.1 MiB**).
- File extension: `.tsv` for all 151 files.
- Each file passed structural checks for expected columns, numeric/non-negative values, integer raw counts, and consistent gene identifiers.
- Expression matrices generated:
  - Raw counts: **60,660 genes Ã— 151 samples**
  - TPM: **60,660 genes Ã— 151 samples**
- Structural validation: **all 151 files passed**; **0 structural QC failures**.

Download log: `logs/rna_download_log.csv`  
Manifest: `data/raw/rna_download_manifest.csv` (includes `file_id`, `file_name`, `file_size`, `patient_id`, `workflow_type`).

The STAR count files include `unstranded`, `stranded_first`, and `stranded_second` count columns. The current raw-count matrix uses the `unstranded` column. TPM must not be used as a substitute for raw counts in count-based differential-expression methods.

## 4. Exploratory RNA expression QC

An exploratory expression filter retained genes with **TPM â‰¥ 1 in at least 10% of samples** (at least **16 of 151** samples).

| Metric                                 |                       Result |
| -------------------------------------- | ---------------------------: |
| Original genes                         |                       60,660 |
| Retained genes                         |                       30,915 |
| Removed genes                          |                       29,745 |
| Retained fraction                      | Approximately 51.0% (50.98%) |
| Minimum samples meeting TPM threshold  |                           16 |
| Samples                                |                          151 |
| Mean detected genes per sample         |                    37,732.45 |
| Standard deviation of detected genes   |                     1,535.79 |
| Minimum detected genes per sample      |                       32,854 |
| 25th percentile detected genes         |                       36,855 |
| Median detected genes                  |                       37,713 |
| 75th percentile detected genes         |                    38,543.50 |
| Maximum detected genes per sample      |                       44,161 |
| Mean total raw counts per sample       |                31,885,487.30 |
| Standard deviation of total raw counts |                 4,598,550.28 |
| Minimum total raw counts               |                   20,200,601 |
| 25th percentile total raw counts       |                28,484,093.50 |
| Median total raw counts                |                   31,842,416 |
| 75th percentile total raw counts       |                   35,015,625 |
| Maximum total raw counts               |                   50,536,565 |

Generated files include:
- `results/tables/rna_sample_qc.csv`
- `results/tables/rna_tpm_filtered.csv`
- `results/tables/rna_gene_expression_summary.csv`
- `results/figures/detected_genes_distribution.png`
- `results/figures/total_counts_distribution.png`
- `results/figures/detected_genes_boxplot.png`

This TPM-based filter is intended for exploratory analysis and visualization. It is not a replacement for appropriate count-based filtering in differential-expression workflows.

## 5. RNA sample-to-patient harmonization

| Metric                                     |  Result |
| ------------------------------------------ | ------: |
| RNA expression samples                     |     151 |
| Manifest records                           |     151 |
| Unique patient IDs                         |     151 |
| Patients represented by multiple RNA files |       0 |
| Duplicate patient records after mapping    |       0 |
| Unmatched matrix samples                   |       0 |
| Unmatched manifest samples                 |       0 |
| Final status                               | SUCCESS |

Patient-level-named matrices were written with dimensions **60,660 Ã— 151**.

Generated files:
- `results/tables/rna_sample_patient_mapping.csv`
- `results/tables/rna_raw_counts_patient_ids.csv`
- `results/tables/rna_tpm_patient_ids.csv`

## 6. Clinical data: structural and value QC

- File: `nationwidechildrens.org_clinical_patient_laml.txt`
- GDC file ID: `c07a64a0-7588-4653-95ef-982b41a1a804`
- File size: 313,180 bytes

### 6.1 Structural QC

Structural QC reported **203 total rows**, **78 columns**, and **200 clinical patient data rows**. All 200 data rows had exactly 78 columns.

Candidate field positions:

| Field                                                     | Position |
| --------------------------------------------------------- | -------: |
| `patient_id`                                              |       71 |
| `vital_status`                                            |       15 |
| `days_to_last_followup`                                   |       16 |
| `days_to_death`                                           |       17 |
| `age_at_initial_pathologic_diagnosis`                     |       24 |
| `acute_myeloid_leukemia_calgb_cytogenetics_risk_category` |       50 |

### 6.2 Value QC (full clinical cohort, n=200)

| Field                                 | Present | Missing |
| ------------------------------------- | ------: | ------: |
| `vital_status`                        |     200 |       0 |
| `days_to_last_followup`               |      68 |     132 |
| `days_to_death`                       |     120 |      80 |
| `age_at_initial_pathologic_diagnosis` |     200 |       0 |
| Cytogenetic risk category             |     197 |       3 |

`vital_status` in the **full clinical cohort**: Dead **133**, Alive **67**. These are whole-clinical-cohort counts, **not** the counts for the RNA-matched cohort.

## 7. RNAâ€“clinical patient matching

An initial matching attempt returned zero overlap because the wrong clinical identifier field (`patient_id`, containing only the numeric suffix) was selected. The issue was corrected by matching:
- RNA mapping column: `patient_id` (full TCGA barcode)
- Clinical column: `bcr_patient_barcode` (full TCGA barcode)

| Metric                       | Patients |
| ---------------------------- | -------: |
| Unique RNA patients          |      151 |
| Unique clinical patients     |      200 |
| Shared RNAâ€“clinical patients |  **151** |
| RNA-only patients            |        0 |
| Clinical-only patients       |       49 |

Overlap list: `results/tables/rna_clinical_overlap_patient_ids.txt`

## 8. Preliminary survival endpoint QC in the matched cohort (n=151)

| Metric                                     | Patients |
| ------------------------------------------ | -------: |
| Matched cohort                             |      151 |
| Dead                                       |       97 |
| Alive                                      |       54 |
| Valid non-negative `days_to_death`         |       87 |
| Valid non-negative `days_to_last_followup` |       55 |
| Alive patients with valid follow-up time   |       53 |
| Candidate endpoint with usable time        |  **140** |
| Candidate endpoint missing/invalid         |   **11** |

### 8.1 Provisional endpoint rule
- For `Dead`: event = 1 and time = `days_to_death`.
- For `Alive`: event = 0 and time = `days_to_last_followup`.

### 8.2 Flagged records (11 patients)

| Endpoint issue                                         | Patients |
| ------------------------------------------------------ | -------: |
| Dead_without_valid_days_to_death                       |        8 |
| Dead_without_valid_days_to_death; Check_followup_field |        2 |
| Alive_without_valid_followup_time                      |        1 |

- **8** deceased patients without a valid `days_to_death` and without a usable follow-up time.
- **2** deceased patients without a valid `days_to_death` but with a follow-up value (424 and 59 days); these follow-up values are **not** substituted for death time.
- **1** living patient without a valid `days_to_last_followup`.

### 8.3 Candidate time distribution (140 records)

| Statistic                | Value (days) |
| ------------------------ | -----------: |
| Mean                     |       577.14 |
| Median                   |        334.5 |
| Standard deviation       |       603.39 |
| Minimum                  |            0 |
| Maximum                  |        2,861 |
| Zero-day candidate times |           10 |
| Negative candidate times |            0 |

## 9. Zero-day survival inspection (n=10)

| Metric                                                       |             Count |
| ------------------------------------------------------------ | ----------------: |
| Patients with zero-day survival time                         |                10 |
| Dead patients with `days_to_death = 0` and `event = 1`       |                 9 |
| Alive patients with `days_to_last_followup = 0` and `event = 0` |                 1 |
| Zero-day records with an endpoint error flag                 | 10 (none flagged) |

**Methodological interpretation:** Zero values should not be automatically converted to one day or removed without inspection. These records are currently retained.

## 10. Final Overall Survival (OS) endpoint construction

### 10.1 Cohort flow

| Status                                      | Patients |   Percent |
| ------------------------------------------- | -------: | --------: |
| Valid OS endpoint                           |  **140** | **92.7%** |
| Excluded due to missing valid survival time |   **11** |  **7.3%** |

### 10.2 Included patients (n=140)

| Group                                      | Patients |
| ------------------------------------------ | -------: |
| Deceased (`OS_event = 1`)                  |   **87** |
| Alive with follow-up data (`OS_event = 0`) |   **53** |

### 10.3 Survival time statistics (n=140)

| Statistic          | Value (days) |
| ------------------ | -----------: |
| Mean               |       577.14 |
| Standard deviation |       603.39 |
| Median             |        334.5 |
| Minimum            |            0 |
| Maximum            |        2,861 |

### 10.4 Zero-time handling
- **10** zero-time records were retained: **9** deaths on day zero (`OS_event = 1`), **1** alive patient with zero-day follow-up (`OS_event = 0`).

### 10.5 Reasons for exclusion (n=11)

| Reason                                      | Patients |
| ------------------------------------------- | -------: |
| Deceased without valid `days_to_death`      |       10 |
| Alive without valid `days_to_last_followup` |        1 |

### 10.6 Generated files

```text
results/tables/survival_endpoint_final.csv
results/tables/survival_endpoint_excluded.csv
results/tables/survival_endpoint_summary.csv
```

## 11. Survival descriptive analysis (Step 14)

### 11.1 Cohort characteristics

| Metric                          |          Value |
| ------------------------------- | -------------: |
| Patients                        |        **140** |
| Death events                    | **87 (62.1%)** |
| Censored (alive) patients       | **53 (37.9%)** |
| Records with zero survival time |         **10** |

### 11.2 Overall observed survival time statistics

| Statistic           | Value (days) |
| ------------------- | -----------: |
| Mean                |       577.14 |
| Standard deviation  |       603.39 |
| Median              |        334.5 |
| First quartile (Q1) |          153 |
| Third quartile (Q3) |        799.5 |
| Minimum             |            0 |
| Maximum             |        2,861 |

### 11.3 Statistics by event status

| Statistic          | Censored / Alive | Death event |
| ------------------ | ---------------: | ----------: |
| Count              |               53 |          87 |
| Mean time (days)   |           907.96 |      375.60 |
| Median time (days) |              699 |         243 |
| Minimum (days)     |                0 |           0 |
| Maximum (days)     |            2,861 |       1,706 |

### 11.4 Generated files

**Tables:**
- `results/tables/survival_descriptive_summary.csv`
- `results/tables/survival_event_summary.csv`

**Figures:**
- `results/figures/survival_time_distribution.png`
- `results/figures/survival_time_by_event.png`

### 11.5 Interpretation

Observed survival time in the death group has a median of **243 days**, while the censored group has a median of **699 days**. These statistics are **purely descriptive**.

## 12. Kaplanâ€“Meier overall survival analysis (Step 15)

### 12.1 Analysis population

| Metric            |                       Value |
| ----------------- | --------------------------: |
| Patients          |                     **140** |
| Death events      |                      **87** |
| Censored patients |                      **53** |
| **Median OS**     | **577 days (18.96 months)** |

### 12.2 Estimated survival probabilities

| Time      | Survival probability |          95% CI |
| --------- | -------------------: | --------------: |
| 6 months  |           **77.96%** | 70.00% â€“ 84.04% |
| 12 months |           **55.63%** | 46.62% â€“ 63.73% |
| 24 months |           **43.67%** | 34.67% â€“ 52.30% |

### 12.3 Interpretation

The estimated median OS is approximately **19 months**. The estimated survival probability at **24 months** is approximately **43.7%**. These results are **descriptive and exploratory**.

**Important note on confidence intervals:** The current CIs were extracted from the last recorded time point up to the target time; therefore they may not correspond exactly to the CIs for 6, 12, or 24 months. This section will be corrected and validated before final publication.

### 12.4 Generated files

```text
results/tables/kaplan_meier_survival_estimates.csv
results/tables/kaplan_meier_median_survival.csv
results/figures/kaplan_meier_overall_survival.png
```

## 13. Cytogenetic risk QC (Step 16)

### 13.1 Data coverage

| Metric                      |        Patients |
| --------------------------- | --------------: |
| Total patients              |         **140** |
| With risk classification    | **138 (98.6%)** |
| Without risk classification |    **2 (1.4%)** |

### 13.2 Risk group distribution

| Risk group          | Patients | Death | Censored | Death percent |
| ------------------- | -------: | ----: | -------: | ------------: |
| Favorable           |       30 |    10 |       20 |         33.3% |
| Intermediate/Normal |       77 |    53 |       24 |         68.8% |
| Poor                |       31 |    22 |        9 |         71.0% |
| Missing             |        2 |     2 |        0 |          100% |

### 13.3 Key descriptive findings
- The **Favorable** group has the lowest death event percentage (**33.3%**).
- The **Intermediate/Normal** group has a death event percentage of **68.8%**.
- The **Poor** group has the highest death event percentage (**71.0%**).
- Median observed survival time: **Favorable = 670 days**, **Intermediate/Normal = 305 days**, **Poor = 273 days**.

### 13.4 Generated files

```text
results/tables/cytogenetic_risk_summary.csv
results/tables/cytogenetic_risk_patient_data.csv
```

**Methodological decision:** The two patients without risk classification are excluded from the group comparison analysis.

## 14. Kaplanâ€“Meier by cytogenetic risk (Step 17)

### 14.1 Analysis population

| Metric                                   |   Value |
| ---------------------------------------- | ------: |
| Total patients included                  | **138** |
| Excluded due to missing cytogenetic risk |   **2** |

| Risk group          | Patients | Death | Censored |
| ------------------- | -------: | ----: | -------: |
| Favorable           |       30 |    10 |       20 |
| Intermediate/Normal |       77 |    53 |       24 |
| Poor                |       31 |    22 |        9 |

### 14.2 Kaplanâ€“Meier median survival

| Group               | Median survival (days) | Median survival (months) |
| ------------------- | ---------------------: | -----------------------: |
| Favorable           |       Not Reached (NR) |                       NR |
| Intermediate/Normal |                **489** |                **16.07** |
| Poor                |                **274** |                 **9.00** |

In the **Favorable** group, the survival curve did not reach 50% by the end of follow-up.

### 14.3 Overall Log-rank test

| Metric                   |           Value |
| ------------------------ | --------------: |
| p-value                  |    **0.000543** |
| Chi-square               |      **15.037** |
| Degrees of freedom       |           **2** |
| Patients                 |         **138** |
| Statistical significance | **Significant** |

### 14.4 Number at risk (approximate)

| Group               | Start | 6 months | 12 months | 24 months |
| ------------------- | ----: | -------: | --------: | --------: |
| Favorable           |    30 |       25 |        19 |        14 |
| Intermediate/Normal |    77 |       58 |        36 |        21 |
| Poor                |    31 |       18 |        11 |         5 |

### 14.5 Interpretation

The survival curves of the three cytogenetic risk groups differ **statistically significantly**. The **Favorable** group shows a more favorable survival pattern, and the **Poor** group has a median survival of approximately **9 months**.

### 14.6 Generated files

```text
results/tables/cytogenetic_risk_km_summary.csv
results/tables/cytogenetic_risk_logrank.csv
results/tables/cytogenetic_risk_number_at_risk.csv
results/figures/kaplan_meier_by_cytogenetic_risk.png
```

## 15. Univariate Cox Proportional Hazards analysis (Step 18)

### 15.1 Analysis population

| Metric            |         Value |
| ----------------- | ------------: |
| Patients          |       **138** |
| Death events      |        **85** |
| Censored          |        **53** |
| Zero-time records |        **10** |
| Reference group   | **Favorable** |

**Note:** The number of death events is **85**, not 87, because two patients with death events had no cytogenetic risk information.

### 15.2 Model results (reference: Favorable)

| Comparison                       | Hazard Ratio |    95% CI |      p-value |
| -------------------------------- | -----------: | --------: | -----------: |
| Intermediate/Normal vs Favorable |     **2.93** | 1.48â€“5.78 | **0.001944** |
| Poor vs Favorable                |     **4.13** | 1.93â€“8.83 | **0.000260** |

### 15.3 Interpretation
- The **Intermediate/Normal** group has approximately **2.93 times** the hazard of death compared with the **Favorable** group.
- The **Poor** group has approximately **4.13 times** the hazard of death compared with the **Favorable** group.
- Both associations are **statistically significant**. These are **Hazard Ratios**, not probabilities of death. Because the model is **univariate**, it cannot be concluded that these associations are independent of age or other clinical factors.

### 15.4 Proportional Hazards assumption check

| Variable            |    p-value |
| ------------------- | ---------: |
| Intermediate/Normal | **0.4476** |
| Poor                | **0.6447** |

No statistically significant evidence of violation of the PH assumption.

### 15.5 Model indices

| Metric            |      Value |
| ----------------- | ---------: |
| Concordance index | **0.6183** |
| Partial AIC       | **712.08** |

### 15.6 Generated files

```text
results/tables/cox_cytogenetic_risk_results.csv
results/tables/cox_cytogenetic_risk_ph_test.csv
results/tables/cox_cytogenetic_risk_model_summary.csv
```

## 16. Pairwise Log-rank test with Holm correction (Step 19)

### 16.1 Pairwise Log-rank results (Holm-adjusted)

| Comparison                       | Raw p-value | Holm-adjusted p-value | Significant? |
| -------------------------------- | ----------: | --------------------: | ------------ |
| Favorable vs Intermediate/Normal |    0.000922 |          **0.001844** | **Yes**      |
| Favorable vs Poor                |    0.000368 |          **0.001104** | **Yes**      |
| Intermediate/Normal vs Poor      |    0.202011 |          **0.202011** | **No**       |

### 16.2 Interpretation
- The **Favorable** group's survival differed **statistically significantly** from both the **Intermediate/Normal** and **Poor** groups.
- The difference in survival between **Intermediate/Normal** and **Poor** was **not statistically significant**.
- This analysis is **exploratory**.

### 16.3 Generated file

```text
results/tables/cytogenetic_risk_pairwise_logrank.csv
```

## 17. Sensitivity analysis: effect of removing zero-time records (Step 20)

### 17.1 Cox model comparison

| Group vs Favorable  | All patients HR | After removing zero times HR |
| ------------------- | --------------: | ---------------------------: |
| Intermediate/Normal |        **2.93** |                     **3.17** |
| Poor                |        **4.13** |                     **3.77** |

**Details after removing zero times:**
- Intermediate/Normal: HR = **3.17**, 95% CI: **1.55â€“6.47**, p = **0.001554**
- Poor: HR = **3.77**, 95% CI: **1.66â€“8.56**, p = **0.001549**

### 17.2 Overall Log-rank comparison

| Analysis                  | Patients | Deaths |      p-value |
| ------------------------- | -------: | -----: | -----------: |
| All records               |  **138** | **85** | **0.000543** |
| After removing zero times |  **128** | **76** | **0.001627** |

### 17.3 Methodological conclusion

After removing the **10 zero-time records**, the number of patients decreased from **138 to 128**, the number of deaths decreased from **85 to 76**, and the **direction and significance** of the association between risk groups and survival were **preserved**. This is a **positive sensitivity check**, not proof of clinical validity.

### 17.4 Generated file

```text
results/tables/survival_sensitivity_comparison.csv
```

## 18. Age distribution QC (Step 21, pre-model)

Age is available for **all 140 patients** in the survival cohort, with **no missing data**.

### 18.1 Age distribution (n=140)

| Statistic          |              Value |
| ------------------ | -----------------: |
| Mean age           |    **54.64 years** |
| Standard deviation |          **16.31** |
| Median age         |       **57 years** |
| Q1â€“Q3              | **42.75â€“67 years** |
| Minimum            |       **21 years** |
| Maximum            |       **88 years** |
| Missing age        |              **0** |

### 18.2 Age by event status

| Group           |        Mean age |   Median age |
| --------------- | --------------: | -----------: |
| Censored (n=53) | **47.34 years** | **50 years** |
| Death (n=87)    | **59.08 years** | **63 years** |

## 19. Multivariate Cox Proportional Hazards analysis (cytogenetic risk + age; Step 22)

### 19.1 Analysis population

| Metric             |                                Value |
| ------------------ | -----------------------------------: |
| Patients           |                              **138** |
| Death events       |                               **85** |
| Model coefficients |                                **3** |
| Reference group    |                        **Favorable** |
| Age variable       | Continuous, **per 10-year increase** |

### 19.2 Model results

| Variable                         | Adjusted HR |    95% CI |      p-value |
| -------------------------------- | ----------: | --------: | -----------: |
| Intermediate/Normal vs Favorable |    **2.60** | 1.30â€“5.19 | **0.006773** |
| Poor vs Favorable                |    **3.00** | 1.38â€“6.52 | **0.005539** |
| Age, per 10 years                |    **1.44** | 1.23â€“1.69 | **0.000004** |

### 19.3 Interpretation
- After adjustment for age, the **Intermediate/Normal** group has approximately **2.6 times** the hazard of the **Favorable** group.
- The **Poor** group has approximately **3.0 times** the hazard of the **Favorable** group.
- Each **10-year increase in age** is associated with approximately a **44% increase in hazard**.
- All three variables are **statistically significant**.

### 19.4 Proportional Hazards assumption check

| Variable            |      p-value |
| ------------------- | -----------: |
| Age                 | **0.057656** |
| Intermediate/Normal | **0.212946** |
| Poor                | **0.996644** |

At the **0.05** significance level, there is no sufficient evidence to reject the PH assumption. However, the p-value for **age** is close to the threshold; it should be noted as an item to examine.

### 19.5 Model performance

| Metric            |      Value |
| ----------------- | ---------: |
| Concordance index | **0.7097** |
| Partial AIC       | **690.83** |
| Patients          |    **138** |
| Deaths            |     **85** |

The C-index indicates **moderate discriminative ability** in this dataset.

## 20. Adjusted multivariate Cox sensitivity analysis (excluding zero-time records; Step 23)

### 20.1 Adjusted Hazard Ratio comparison

| Variable            | All patients HR | After removing zero times HR |
| ------------------- | --------------: | ---------------------------: |
| Intermediate/Normal |        **2.60** |                     **2.88** |
| Poor                |        **3.00** |                     **2.83** |
| Age (per 10 years)  |        **1.44** |                     **1.39** |

### 20.2 Model details after removing zero times (n=128)

| Variable            | Adjusted HR |    95% CI |      p-value |
| ------------------- | ----------: | --------: | -----------: |
| Intermediate/Normal |    **2.88** | 1.40â€“5.94 | **0.004195** |
| Poor                |    **2.83** | 1.23â€“6.53 | **0.014629** |
| Age per 10 years    |    **1.39** | 1.18â€“1.63 | **0.000058** |

### 20.3 Proportional Hazards assumption check

| Variable            | All patients | After removing zero times |
| ------------------- | -----------: | ------------------------: |
| Age                 |       0.0577 |                    0.2175 |
| Intermediate/Normal |       0.2129 |                    0.4446 |
| Poor                |       0.9966 |                    0.9661 |

### 20.4 Model performance

| Metric      | All patients | After removing zero times |
| ----------- | -----------: | ------------------------: |
| Patients    |      **138** |                   **128** |
| Deaths      |       **85** |                    **76** |
| C-index     |    **0.710** |                 **0.691** |
| Partial AIC |   **690.83** |                **610.43** |

The AIC values of the two models should **not** be directly compared, because the number of patients and events differs.

### 20.5 Scientific summary

Sensitivity analysis excluding patients with zero-day survival times demonstrated consistent associations between cytogenetic risk groups, age, and overall survival. Intermediate/Normal and Poor cytogenetic risk groups remained significantly associated with higher mortality hazards compared with the Favorable group after adjustment for age. Age also remained significantly associated with overall survival. These findings indicate that the primary multivariable results were not driven solely by zero-day survival observations.

### 20.6 Generated files

```text
results/tables/adjusted_cox_sensitivity_results.csv
results/tables/adjusted_cox_sensitivity_ph_test.csv
results/tables/adjusted_cox_sensitivity_model_summary.csv
```

## 21. Assessment of age nonlinearity (Step 24)

### 21.1 Model comparison

| Metric                     | Linear model | Spline model |
| -------------------------- | -----------: | -----------: |
| Partial AIC                |  **690.833** |  **693.410** |
| Concordance index          |    **0.710** |    **0.719** |
| Likelihood ratio statistic |            â€” |    **3.423** |
| Degrees of freedom         |            â€” |        **3** |
| LR test p-value            |            â€” |    **0.331** |

### 21.2 Interpretation

The spline model did **not** provide a statistically significant improvement over the linear-age model (**LR statistic = 3.423, df = 3, p = 0.331**). The linear model also had a **lower partial AIC** (690.83 vs 693.41). The linear representation of age was retained.

### 21.3 Summary table

| Metric           |                          Result |
| ---------------- | ------------------------------: |
| Patients         |                         **138** |
| Deaths           |                          **85** |
| Median age       |                    **57 years** |
| Age range        |                       **21â€“88** |
| Linear model AIC |                     **690.833** |
| Spline model AIC |                     **693.410** |
| LR test p-value  |                       **0.331** |
| Conclusion       | **No significant nonlinearity** |

## 22. Final Proportional Hazards assessment for the final linear model (Step 25)

### 22.1 PH test results

| Variable            | Primary cohort p-value (rank) | Zero-time-excluded p-value |
| ------------------- | ----------------------------: | -------------------------: |
| Age per 10 years    |                    **0.0577** |                 **0.2175** |
| Intermediate/Normal |                    **0.2129** |                 **0.4446** |
| Poor                |                    **0.9966** |                 **0.9661** |

The Kaplanâ€“Meier transformation also showed p-values above 0.05 for all variables. In the primary cohort, the rank-based test for age showed a borderline result (p = 0.0577), while the Kaplanâ€“Meier-based test was not significant (p = 0.0935).

### 22.2 Interpretation
- The PH assumption for **cytogenetic risk** was **not violated**.
- For **age**, there is **insufficient evidence** to reject the PH assumption.
- These tests do **not prove** that PH holds; they only show that **no significant violation was detected**.
- The adjusted Cox model was retained for exploratory survival association analyses.

### 22.3 English text for the report

> The proportional hazards assumption of the multivariable Cox model was evaluated using Schoenfeld residual-based tests with both rank and Kaplanâ€“Meier time transformations. In the primary cohort (138 patients, 85 deaths), no statistically significant evidence of proportional hazards violations was detected for cytogenetic risk group or age at diagnosis. For age, the rank-based test showed a borderline result (p = 0.0577), while the Kaplanâ€“Meier-based test was not significant (p = 0.0935). A sensitivity analysis excluding the 10 patients with zero-day survival times (128 patients, 76 deaths) showed no evidence of proportional hazards violations for any model covariate. The rank-based p-value for age was 0.2175. Overall, these findings did not provide sufficient evidence to reject the proportional hazards assumption. The adjusted Cox model was therefore retained for exploratory survival association analyses, while acknowledging the limited power of residual-based diagnostics in a relatively small cohort.

### 22.4 Generated files

```text
results/tables/cox_ph_final_assessment.csv
results/tables/cox_ph_final_assessment_km.csv
```

## 23. Construction of the matched expressionâ€“survival cohort (Step 26)

### 23.1 Matched cohort QC

| Metric                              |      Value |
| ----------------------------------- | ---------: |
| Shared patients                     |    **140** |
| Initial genes                       | **60,660** |
| Observed deaths                     |     **87** |
| Censored observations               |     **53** |
| RNA-only patients                   |     **11** |
| Survival-only patients              |      **0** |
| Missing values in expression matrix |      **0** |
| Zero-day survival records           |     **10** |
| QC status                           | **PASSED** |

The 11 RNA patients not included in the final survival cohort were excluded because they lacked an eligible finalized survival endpoint â€” **not** because of an RNA data problem.

### 23.2 English text for the report

> The RNA-seq expression matrix was harmonized with the finalized overall survival dataset using TCGA patient barcodes. Of the 151 patients with available RNA-seq profiles, 140 overlapped with the survival cohort and were retained for downstream expressionâ€“survival analyses. The resulting matched dataset contained 60,660 genes across 140 patients, including 87 observed deaths and 53 censored observations. Eleven RNA-seq patients were not included because they lacked an eligible finalized survival endpoint. No survival-only patients remained unmatched, and the matched expression matrix contained no missing or non-numeric values. This cohort provides the common patient-level foundation for subsequent gene-level survival association analyses. The 10 zero-day survival observations were retained at this stage and will be evaluated through sensitivity analyses.

### 23.3 Generated files

```text
results/tables/rna_survival_matched_cohort.csv
results/tables/rna_survival_matched_qc.csv
```

## 24. Outcome-independent gene filtering for survival analysis (Step 27)

### 24.1 Filtering criteria
- Minimum TPM â‰¥ 1 in at least **10% of patients** (at least **14 of 140** patients).
- Remove genes with **zero expression variance**.
- Transform TPM to **log2(TPM + 1)** scale.
- Retain genes **without selection based on survival outcome**.

### 24.2 Filtering results

| Metric                  |                                  Value |
| ----------------------- | -------------------------------------: |
| Original genes          |                             **60,660** |
| Retained genes          |                             **31,216** |
| Removed genes           |                             **29,444** |
| Retained fraction       |                             **51.46%** |
| Removed fraction        |                             **48.54%** |
| Patients retained       |                                **140** |
| Final matrix dimensions |                       **31,216 Ã— 140** |
| TPM threshold           | **â‰¥ 1 in at least 14 of 140 patients** |
| Filtering status        |                             **PASSED** |

### 24.3 QC note

The number of genes with **non-zero variance** was **57,447**; therefore, the **expression filter was the main limiting criterion**. All **31,216** retained genes also have non-zero variance.

### 24.4 English text for the report

> To reduce the influence of lowly expressed genes in downstream survival analyses, genes were retained if their TPM expression was at least 1 in at least 10% of the matched cohort (14 of 140 patients). Genes with zero variance were also excluded. Of the 60,660 initially available genes, 31,216 (51.46%) passed the filtering criteria, while 29,444 were removed. All 140 patients were retained. The filtered expression matrix was subsequently transformed using log2(TPM + 1) for exploratory gene-level survival association analyses. This expression-based filtering was performed independently of survival outcomes to avoid selecting genes based on their observed association with survival.

### 24.5 Generated files

```text
results/tables/rna_tpm_log2_filtered.csv
results/tables/rna_gene_filter_summary.csv
```

## 25. Genome-wide univariate Cox score screening (Step 28)

### 25.1 Screening parameters

| Parameter                       |                              Value |
| ------------------------------- | ---------------------------------: |
| Tested genes                    |                         **31,216** |
| Patients                        |                            **140** |
| Observed deaths                 |                             **87** |
| Censored observations           |                             **53** |
| Zero-time records retained      |                             **10** |
| Gene expression standardization | **Across patients before testing** |
| Tied event times handling       |          **Breslow approximation** |
| Multiple-testing correction     |             **Benjaminiâ€“Hochberg** |

### 25.2 Screening results

| Metric                         |           Value |
| ------------------------------ | --------------: |
| Significant genes (FDR < 0.05) |         **874** |
| Percentage of tested genes     |       **2.80%** |
| Minimum nominal p-value        | **2.30 Ã— 10â»â¹** |
| Minimum adjusted FDR           |  **7.2 Ã— 10â»âµ** |

### 25.3 English text for the report

> A genome-wide univariate Cox score screening was performed to identify genes associated with overall survival in the matched TCGA-LAML cohort. The analysis included 31,216 expression-filtered genes across 140 patients, with 87 observed deaths and 53 censored observations. Gene expression values were standardized across patients before testing, and tied event times were handled using the Breslow approximation. P-values were adjusted for multiple testing using the Benjaminiâ€“Hochberg procedure. A total of 874 genes (2.80% of tested genes) showed statistically significant associations with overall survival at an FDR threshold of 0.05. The minimum nominal p-value was 2.30 Ã— 10â»â¹, and the minimum adjusted FDR was 7.2 Ã— 10â»âµ. These findings indicate substantial exploratory expressionâ€“survival signals. However, the score-screening results are univariate and do not establish independent prognostic value. Selected genes require further effect-size estimation, covariate adjustment, and model diagnostics before biological interpretation.

### 25.4 Generated files

```text
results/tables/gene_cox_score_screening_results.csv
results/tables/gene_cox_score_screening_summary.csv
```

## 26. Cox model refitting of the top 50 screened genes (Step 29)

### 26.1 Refitting parameters

| Parameter             |                                                        Value |
| --------------------- | -----------------------------------------------------------: |
| Selected genes        |                                                       **50** |
| Patients              |                                                      **140** |
| Observed deaths       |                                                       **87** |
| Censored observations |                                                       **53** |
| HR scale              | **Per one-standard-deviation increase in log2(TPM + 1) expression** |
| Model convergence     |                                       **50 / 50 successful** |

### 26.2 Selected leading results

| Gene               |       HR |        95% CI |
| ------------------ | -------: | ------------: |
| ENSG00000125878.6  | **1.76** | **1.46â€“2.14** |
| ENSG00000159228.13 | **2.23** | **1.70â€“2.94** |
| ENSG00000240436.1  | **0.54** | **0.43â€“0.68** |

### 26.3 Important statistical limitation

Because the same 50 genes were **selected and refitted using the same patients**, the FDR significance within the 50-gene set should **not** be treated as independent confirmation. The **genome-wide screening FDR (31,216 genes)** must be kept separate from the **refitting-stage FDR (50 genes)**.

### 26.4 English text for the report

> The 50 genes with the lowest FDR values from the genome-wide Cox score screening were selected for full univariate Cox proportional hazards model fitting. All 50 models converged successfully. Hazard ratios were reported per one-standard-deviation increase in log2(TPM + 1) expression. The leading genes showed substantial associations with overall survival. For example, ENSG00000125878.6 had an estimated HR of 1.76 (95% CI: 1.46â€“2.14), whereas ENSG00000240436.1 had an estimated HR of 0.54 (95% CI: 0.43â€“0.68). Because the genes were selected and refitted using the same cohort, the refitted estimates and within-selected-set FDR values are exploratory and may be affected by selection bias. Independent validation is required before interpreting these genes as prognostic biomarkers.

### 26.5 Generated files

```text
results/tables/top50_gene_cox_refit_results.csv
results/tables/top50_gene_cox_refit_summary.csv
```

## 27. Covariate-adjusted gene-level survival analysis (Step 30)

### 27.1 Primary analysis

| Metric                         |                            Value |
| ------------------------------ | -------------------------------: |
| Candidate genes                |                           **50** |
| Patients (primary cohort)      |                          **138** |
| Death events                   |                           **85** |
| Censored                       |                           **53** |
| Model convergence              |                      **50 / 50** |
| Significant genes (FDR < 0.05) |                      **47 / 50** |
| Adjustment variables           | **Age + cytogenetic risk group** |

### 27.2 Sensitivity analysis (excluding zero-day survival records)

| Metric                         |       Value |
| ------------------------------ | ----------: |
| Patients (sensitivity cohort)  |     **128** |
| Death events                   |      **76** |
| Censored                       |      **52** |
| Significant genes (FDR < 0.05) | **46 / 50** |

### 27.3 Interpretation

In the primary analysis, **47 of 50 genes** remained statistically significant after adjustment for age and cytogenetic risk (FDR < 0.05). After removing the 10 patients with zero-day survival times, **46 genes** remained significant. For example, **ENSG00000171794.4** has an HR of **1.50** (95% CI **1.27â€“1.78**).

### 27.4 Important limitation

These genes were **selected from the same cohort and re-evaluated on the same cohort**. The computed FDR does **not** remove the effect of the initial gene selection.

### 27.5 English text for the report

> The top 50 candidate genes identified through univariable Cox screening were further evaluated using multivariable Cox proportional hazards models adjusted for age and cytogenetic risk group. All 50 models converged successfully in the primary cohort (n = 138; 85 deaths). Following Benjaminiâ€“Hochberg correction, 47 genes retained statistical significance (FDR < 0.05). A sensitivity analysis excluding 10 patients with zero-day survival observations included 128 patients and identified 46 significant genes among the 50 candidates. These findings indicate that most selected gene-survival associations remained statistically significant after covariate adjustment and exclusion of zero-day observations. However, because candidate selection and subsequent evaluation were performed within the same cohort, these findings should be considered exploratory and require independent validation.

### 27.6 Generated files

```text
results/tables/adjusted_gene_survival_results.csv
results/tables/adjusted_gene_survival_sensitivity_results.csv
results/tables/adjusted_gene_survival_summary.csv
```

## 28. Gene annotation (Step 31)

### 28.1 Annotation results

| Metric                                |       Value |
| ------------------------------------- | ----------: |
| Genes in reference annotation file    |  **60,616** |
| Selected genes from adjusted analysis |      **50** |
| Genes with gene symbol                | **50 / 50** |
| Annotation success rate               |    **100%** |

### 28.2 Selected top genes

| Gene Symbol | Adjusted HR |    95% CI |          FDR |
| ----------- | ----------: | --------: | -----------: |
| UTF1        |    **1.50** | 1.27â€“1.78 | **0.000079** |
| THEMIS3P    |    **1.56** | 1.30â€“1.89 | **0.000079** |
| BATF        |    **1.83** | 1.41â€“2.38 | **0.000084** |
| TAGLN2      |    **1.74** | 1.37â€“2.21 | **0.000084** |
| CENPC       |    **0.58** | 0.45â€“0.74 | **0.000110** |
| CBR1        |    **1.93** | 1.43â€“2.61 | **0.000116** |
| SOCS1       |    **1.71** | 1.32â€“2.20 | **0.000159** |
| CCND3       |    **1.67** | 1.28â€“2.17 | **0.000529** |

**HR interpretation:** HR > 1 indicates an association between increased expression and a higher hazard rate in the model; HR < 1 indicates an inverse association. These are **adjusted statistical associations**, not causal evidence. The 100% annotation rate only indicates that the identifiers were mapped to gene symbols; it does **not** mean biological confirmation or validation of biomarkers.

### 28.3 English text for the report

> All 50 candidate genes from the adjusted survival analysis were successfully mapped to gene symbols using the GENCODE v36 annotation embedded in the GDC STAR gene-count files. No unmapped genes were observed, yielding a 100% annotation rate. This enabled gene-level interpretation while preserving the original versioned Ensembl identifiers for reproducibility.

### 28.4 Generated files

```text
results/tables/adjusted_gene_survival_annotated.csv
results/tables/gene_annotation_summary.csv
```

## 29. Robustness assessment across primary and sensitivity analyses (Step 32)

### 29.1 Stability summary

| Metric                                                  |             Value |
| ------------------------------------------------------- | ----------------: |
| Stable candidates (significant in both, same direction) | **46 / 50 (92%)** |
| Same direction of effect in both analyses               |       **50 / 50** |
| Significant only in primary analysis                    |             **1** |
| Not significant in either analysis                      |             **3** |
| Direction change                                        |             **0** |
| Median absolute HR difference between analyses          |        **0.0385** |

### 29.2 Stability categories

| Category                                        |  Count |
| ----------------------------------------------- | -----: |
| Significant in both analyses and same direction | **46** |
| Significant only in primary analysis            |  **1** |
| Not significant in either analysis              |  **3** |
| Direction change                                |  **0** |

### 29.3 Selected notable genes

| Gene   | Primary HR | Sensitivity HR | Sensitivity FDR |
| ------ | ---------: | -------------: | --------------: |
| CBR1   |   **1.93** |       **1.91** |    **0.000313** |
| BATF   |   **1.83** |       **1.76** |    **0.000313** |
| TAGLN2 |   **1.74** |       **1.63** |    **0.000656** |
| SOCS1  |   **1.71** |       **1.62** |    **0.001198** |
| CCND3  |   **1.67** |       **1.56** |    **0.002075** |
| CENPC  |   **0.58** |       **0.55** |    **0.000199** |

These genes are suitable for further investigation, but they should **not** yet be presented as validated AML biomarkers.

### 29.4 English text for the report

> A comparison of the primary and zero-day-exclusion sensitivity analyses identified 46 of the 50 candidate genes (92%) as statistically significant in both analyses (BH-adjusted FDR < 0.05), with consistent directions of association. All 50 genes retained the same direction of effect across analyses. Three genes were not significant in either analysis, while one gene was significant only in the primary analysis. The median absolute difference in hazard ratios between analyses was 0.0385. These findings indicate that most candidate associations were robust to the exclusion of zero-day survival observations, although independent validation remains necessary.

### 29.5 Generated files

```text
results/tables/gene_survival_stability_comparison.csv
results/tables/gene_survival_stability_summary.csv
```

## 30. Kaplanâ€“Meier analysis of robust candidate genes (Step 33)

### 30.1 Analysis parameters

| Parameter                        |                                     Value |
| -------------------------------- | ----------------------------------------: |
| Robust candidate genes           |                                    **46** |
| Patients included in KM analyses |                                   **130** |
| Grouping method                  | **Median expression value (High vs Low)** |
| Zero-day survival records        |                              **Excluded** |
| Multiple-testing correction      |                    **Benjaminiâ€“Hochberg** |

### 30.2 Results

Following Benjaminiâ€“Hochberg correction across the 46 gene-level log-rank tests, **43 genes** showed significant survival differences between expression groups (**FDR < 0.05**). **Three genes** did not remain significant:

| Gene       |        FDR |
| ---------- | ---------: |
| THEMIS3P   | **0.0914** |
| MYOSLID    | **0.0575** |
| AC055876.4 | **0.2254** |

### 30.3 Selected top genes

| Gene      |   Log-rank p |          FDR |
| --------- | -----------: | -----------: |
| PARP3     | **1.98e-07** | **0.000009** |
| CLCN5     | **8.46e-07** | **0.000019** |
| RPL35AP14 | **1.41e-06** | **0.000022** |
| TCF15     | **5.15e-06** | **0.000049** |
| RHOBTB2   | **5.92e-06** | **0.000049** |
| CCND3     | **8.38e-06** | **0.000055** |
| UTF1      | **3.21e-05** | **0.000164** |
| CBR1      | **6.25e-05** | **0.000261** |
| BATF      |  **0.00221** | **0.002762** |
| CENPC     |  **0.01038** | **0.011641** |

**Note:** Some genes in the top of this table, such as **PARP3** and **CLCN5**, were **not** in the top 10 genes selected for the PH assessment; they were among the **46 robust genes** and were included in the KM analysis.

### 30.4 Consistency with previous Cox analysis

This result is **not contradictory** to the previous Cox analysis. The log-rank test examines the **median-based two-group comparison**, whereas the previous Cox model treated gene expression as a **continuous variable** and adjusted for **age and cytogenetic risk**.

### 30.5 Important limitation

In the KM analyses, **130 patients** were included, whereas the Cox sensitivity cohort included **128 patients**. The two analyses should **not** be assumed to have the same sample size.

### 30.6 English text for the report

> Kaplanâ€“Meier analyses were performed for 46 robust candidate genes by dividing patients into high- and low-expression groups using the median expression value. Each analysis included 130 patients after excluding zero-day survival observations. Following Benjaminiâ€“Hochberg correction across the 46 gene-level log-rank tests, 43 genes showed significant survival differences between expression groups (FDR < 0.05). Three genes (THEMIS3P, MYOSLID, and AC055876.4) did not remain significant. These results provide complementary, exploratory support for several gene-survival associations, although median-based dichotomization is descriptive and does not establish independent prognostic value.

### 30.7 Generated files

```text
results/tables/kaplan_meier_robust_genes_logrank.csv
results/tables/kaplan_meier_robust_genes_summary.csv
results/figures/kaplan_meier_robust_genes/
```

## 31. DNA methylation data inventory (Step 34-a)

### 31.1 Initial methylation findings

| Metric                        |                                               Value |
| ----------------------------- | --------------------------------------------------: |
| Number of files               |                                             **388** |
| Unique patients               |                                             **194** |
| Processing method             |              **SeSAMe Methylation Beta Estimation** |
| Data type                     |                          **Methylation Beta Value** |
| Sample type in inspected rows | **Primary Blood Derived Cancer - Peripheral Blood** |
| File size range               |                                 **~0.7 to 13.3 MB** |

For each patient, **two files** with very different sizes were observed (~0.73 MB and ~12.6 MB); they should **not** be assumed to be duplicates.

## 32. Patient overlap assessment (Step 34-c)

| Metric                                                       |   Patients |
| ------------------------------------------------------------ | ---------: |
| Patients with methylation data                               |    **194** |
| Overlap with RNA-seq cohort (n = 151)                        |    **148** |
| Overlap with RNA-seq, methylation, and survival (all three layers) |    **137** |
| Percentage of the 140-patient survival-expression cohort with methylation data | **~97.9%** |

### 32.1 English text for the report

> The methylation dataset included 194 unique patients, of whom 148 overlapped with the RNA-seq cohort (n = 151). A total of 137 patients had matched RNA-seq, DNA methylation, and survival data, representing approximately 97.9% of the 140-patient survival-expression cohort. This substantial overlap supports the feasibility of an exploratory multi-omics integration analysis.

## 33. Methylation file comparison (Step 34-e)

### 33.1 Comparison results

| Feature          | Small file |  Large file |
| ---------------- | ---------: | ----------: |
| Number of probes | **27,578** | **486,427** |
| Unique probes    | **27,578** | **486,427** |
| Valid values     | **24,838** | **419,231** |
| Shared probes    | **25,978** |           â€” |

- Approximately **94.2%** of the small-file probes are also present in the large file.
- The correlation of beta values in shared probes is approximately **0.990**.
- The median absolute difference in shared values is approximately **0.0272**.

The small file is likely a **more limited output or subset** of the larger data.

### 33.2 Issues resolved
1. **Out-of-range values:** In the previous code, `NaN` values were **incorrectly counted** as out-of-range values because `between()` returns `False` for missing values; this has been corrected.
2. **Shared probes do not have identical values:** Despite the high correlation, the two files should **not** be combined or one substituted for the other.
3. The large file contains identifiers with the **`rs` prefix**; these should **not** be treated as CpG probes without inspection.

## 34. Detailed validation of beta values and probes (Step 34-f)

### 34.1 Technical findings
- **No valid beta value outside the [0, 1] range** was found.
- **NA values are true missing values** and must remain missing; they should **not** be zero-filled.
- The **small file** contains only **27,578 `cg` identifiers**.
- The **large file** contains **482,421 `cg` identifiers**, **3,091 `ch` identifiers**, **850 `ctl` identifiers**, and **65 `rs` identifiers**.

### 34.2 Decision

For methylation analysis, **`cg` identifiers** are retained as candidate CpG probes, and other types are examined separately. **No final removal or filtering** is performed at this stage.

### 34.3 English text for the report

> Both methylation file types contained valid beta values within the expected [0, 1] range, with missing observations explicitly encoded as NA. The larger files contained substantially broader probe coverage, including cg, ch, ctl, and rs identifiers, whereas the smaller files contained cg probes only. Therefore, probe-type filtering and sample-level metadata verification are required before constructing the methylation matrix.

## 35. GDC metadata verification of aliquot (Step 34-g)

Both files belong to the **same aliquot**: `[REDACTED_TCGA_ID]-03A-01D-0741-05`. Therefore, the file differences are **not** due to two different aliquots or two different biological samples.

Strong hypothesis: **Illumina HumanMethylation27** (small) vs **Illumina HumanMethylation450** (large).

## 36. Platform confirmation (Step 34-h)

### 36.1 Confirmed platforms

| Characteristic | Small file                        | Large file                         |
| -------------- | --------------------------------- | ---------------------------------- |
| Platform       | **Illumina Human Methylation 27** | **Illumina Human Methylation 450** |
| Number of rows | **27,578**                        | **486,427**                        |
| Size           | ~0.73 MB                          | ~12.59 MB                          |
| Workflow       | **SeSAMe**                        | **SeSAMe**                         |
| Aliquot        | **Same**                          | **Same**                           |

### 36.2 Analytical decision

For the **primary methylation matrix**, **HumanMethylation450** files are used because they have broader CpG coverage. **27K data are not deleted**; they are retained in the inventory but **excluded from the primary matrix** to avoid mixing platform-specific probe sets.

### 36.3 English text for the report

> GDC metadata confirmed that each patient had methylation data generated on two distinct platforms: Illumina HumanMethylation27 and Illumina HumanMethylation450. Both files were associated with the same aliquot and processed using the SeSAMe Methylation Beta Estimation workflow. The HumanMethylation450 data were selected for the primary methylation analysis because of their broader CpG coverage. HumanMethylation27 files were retained in the metadata inventory but excluded from the primary matrix to avoid mixing platform-specific probe sets.

## 37. Construction of the HumanMethylation450 manifest (Step 35)

### 37.1 Manifest verification results
- All **388 file IDs** were successfully retrieved from GDC; **no IDs were missing**.
- **194 files** are HumanMethylation450.
- Of the **140 patients** with survival data, **137 patients** have a 450K file.
- **Exactly one 450K file** was selected per patient; **no duplicate files**.
- **Three patients** lack 450K data: **[REDACTED_TCGA_ID]**, **[REDACTED_TCGA_ID]**, and **[REDACTED_TCGA_ID]**.
- Expected download size for the **137 files** is approximately **1.68 GB**.

### 37.2 English text for the report

> GDC metadata retrieval was completed successfully for all 388 methylation files, with no missing or unexpected file IDs. A total of 194 files were identified as released, open-access Illumina HumanMethylation450 beta-value files. After matching these files to the 140-patient survival cohort, 137 unique patients were retained. Each selected patient had exactly one eligible 450K file, while three patients lacked eligible 450K data. The resulting methylation cohort therefore comprised 137 patients, representing 97.9% of the survival cohort.

### 37.3 Generated files

```text
data/raw/methylation_450k_manifest.csv
results/tables/methylation_450k_manifest_summary.csv
results/tables/methylation_450k_patient_overlap.csv
```

## 38. Methylation 450K file download (Step 36)

### 38.1 Download results
- A total of **137 Illumina HumanMethylation450 beta-value files** were successfully downloaded for the matched survival cohort.
- All files passed **file-size and MD5 checksum validation**, yielding approximately **1.72 GB** of validated methylation data.
- **Six transient download failures** encountered during the initial run were successfully resolved through a subsequent execution.

### 38.2 Download parameters

| Parameter                     |                       Value |
| ----------------------------- | --------------------------: |
| Files downloaded              |                     **137** |
| Validated total size          |                **~1.72 GB** |
| Files per patient             | **1** (HumanMethylation450) |
| Integrity check               |         **File size + MD5** |
| Resume behavior               |      **Skip healthy files** |
| Corrupted/incomplete handling |           **Do not retain** |
| Status report                 |                   **Saved** |

## 39. Initial methylation quality control (Step 37)

### 39.1 QC results

| Metric                              |              Result |
| ----------------------------------- | ------------------: |
| Samples examined                    |             **137** |
| Samples accepted                    |       **137 / 137** |
| CpG probes per sample               |         **482,421** |
| Total CpG measurements              |      **66,091,677** |
| Mean missing rate across CpG probes |          **13.82%** |
| Sample missingness range            | **13.28% â€“ 19.27%** |
| Beta values outside [0, 1]          |               **0** |
| Duplicate CpG identifiers           |               **0** |
| QC status                           |          **PASSED** |

### 39.2 Scientific note

The mean missing rate is **13.82%**. This value should **not** be ignored or filled with simple zero imputation. The maximum sample-level missingness is **19.27%**; therefore, the missing-data pattern must be examined before analysis.

### 39.3 English text for the report

> Initial quality control was completed for all 137 HumanMethylation450 samples. Each sample contained exactly 482,421 CpG probes, resulting in 66,091,677 CpG measurements across the cohort. No duplicate CpG identifiers or beta values outside the expected [0, 1] range were detected. The mean missing-value rate across CpG probes was 13.82% (sample range: 13.28â€“19.27%). All samples passed the initial structural and numerical QC checks.

### 39.4 Generated files

```text
results/tables/methylation_initial_qc.csv
results/tables/methylation_initial_qc_summary.csv
```

## 40. Probe-level missingness analysis (Step 38)

### 40.1 CpG status

| Metric                                           |               Value |
| ------------------------------------------------ | ------------------: |
| Total CpG probes                                 |         **482,421** |
| Complete measurements (no missing in any sample) | **378,224 (78.4%)** |
| Missing in all samples                           |  **63,587 (13.2%)** |
| Partially missing                                |          **40,610** |

### 40.2 Filtering threshold selection

| Maximum allowed missingness | Remaining CpG probes |
| --------------------------: | -------------------: |
|                          1% |          **390,832** |
|                          5% |          **405,572** |
|                         10% |          **410,840** |
|                         15% |          **413,314** |
|                         20% |          **414,682** |

### 40.3 Selected threshold

For the primary analysis, a **maximum missingness threshold of 5%** was selected. With this choice, **405,572 CpG probes** are retained, and probes missing in more than **5%** of samples are removed.

### 40.4 Sample exclusion decision

**No samples are excluded at this stage.** The maximum sample-level missingness is **19.27%**, but this value alone is **not sufficient** to justify sample removal.

### 40.5 English text for the report

> Probe-level missingness analysis identified substantial systematic missingness. Of the 482,421 CpG probes, 63,587 (13.18%) were missing across all 137 samples, whereas 378,224 probes had complete measurements. A conservative filtering threshold of 5% maximum missingness was selected for the primary analysis, retaining 405,572 CpG probes (84.07%). No samples were excluded at this stage because sample-level missingness alone did not provide sufficient evidence for removal.

### 40.6 Generated files

```text
results/tables/methylation_probe_missingness_summary.csv
results/tables/methylation_probe_missingness_thresholds.csv
```

## 41. Construction of the filtered methylation matrix (Step 39)

### 41.1 Matrix specifications

| Metric                                          |                 Value |
| ----------------------------------------------- | --------------------: |
| Samples                                         |               **137** |
| CpG probes before filtering                     |           **482,421** |
| CpG probes after filtering (max missingness 5%) |           **405,572** |
| Matrix dimensions                               |     **405,572 Ã— 137** |
| Observed values                                 |        **55,502,413** |
| Missing values                                  |            **60,951** |
| Overall missingness rate                        |            **~0.11%** |
| Beta value range                                | **0.00385 â€“ 0.99641** |
| Data type                                       |           **float32** |

### 41.2 Important note

Although the CpG filter was applied at a maximum missingness of **5%**, the missingness rate is **not identical** across samples. The maximum value in a single sample is approximately **4.27%**. This is **not contradictory** to the CpG selection criterion.

### 41.3 English text for the report

> A filtered Illumina HumanMethylation450 beta-value matrix was successfully constructed for 137 patients. Following probe-level filtering at a maximum missingness threshold of 5%, 405,572 CpG probes were retained from the original 482,421 probes. The resulting matrix contained 55,563,364 entries, of which 55,502,413 were observed and 60,951 were missing, corresponding to an overall missingness rate of approximately 0.11%. Beta values ranged from 0.00385 to 0.99641. The matrix was stored in float32 format for computational efficiency.

### 41.4 Generated files

```text
results/tables/methylation_beta_matrix_filtered.parquet
results/tables/methylation_beta_matrix_filtered_summary.csv
```

## 42. Methylation PCA execution (Step 40)

### 42.1 Input matrix

| Metric              |                   Value |
| ------------------- | ----------------------: |
| Matrix shape        |       **405,572 Ã— 137** |
| Samples             |                 **137** |
| CpG probes          |             **405,572** |
| Observed beta range | **0.003853 â€“ 0.996406** |

### 42.2 Missing value imputation (PCA only)

| Metric                    |                                   Value |
| ------------------------- | --------------------------------------: |
| Missing before imputation |                              **60,951** |
| Missing after imputation  |                                   **0** |
| Imputation method         |                  **Probe-wise medians** |
| Purpose                   | **PCA only** (primary matrix unchanged) |

### 42.3 PCA summary

| Metric                   |        Value |
| ------------------------ | -----------: |
| Samples                  |      **137** |
| CpG probes               |  **405,572** |
| Missing values imputed   |   **60,951** |
| **PC1 variance**         | **16.3866%** |
| **PC2 variance**         |  **9.1523%** |
| **PC1 + PC2 cumulative** | **25.5389%** |
| **PC1â€“PC10 cumulative**  | **47.8685%** |

### 42.4 Generated files

```text
results/tables/methylation_pca_scores.csv
reports/methylation_pca_variance.csv
reports/methylation_pca_summary.csv
results/figures/methylation_pca_scree.png
results/figures/methylation_pca_scatter.png
```

### 42.5 English text for the report

> Principal component analysis (PCA) was performed on the filtered HumanMethylation450 matrix comprising 405,572 CpG probes across 137 patients. Missing values (n = 60,951) were imputed using probe-wise median values exclusively for PCA. The first and second principal components explained 16.39% and 9.15% of the total variance, respectively, accounting for 25.54% cumulatively. The first ten components explained 47.87% of the total variance.

## 43. Clinical association analysis of methylation-derived principal components (Step 40 continuation)

### 43.1 Significant findings

| Association                        | Test                 |      Statistic |            FDR | Interpretation                                               |
| ---------------------------------- | -------------------- | -------------: | -------------: | ------------------------------------------------------------ |
| **PC2 and age**                    | Spearman correlation |  **Ï = 0.373** | **2.9 Ã— 10â»âµ** | Significant; PC2 tends to increase with age                  |
| **PC2 and cytogenetic risk**       | Kruskalâ€“Wallis       |              â€” |     **0.0221** | Significant; distribution of PC2 differs across at least one of the three risk groups (n = 135) |
| **PC1 and observed survival time** | Spearman correlation | **Ï = âˆ’0.201** |     **0.0375** | Exploratory; negative correlation observed, but survival time includes censored data, so this test is **not** a valid survival analysis |

### 43.2 Negative results (retained)
- **PC1** was **not** significantly associated with age.
- **PC1** was **not** significantly different across cytogenetic risk groups.
- **PC2** was **not** significantly different by vital status.
- **PC2** was **not** significantly associated with observed survival time after multiple-testing correction (FDR = 0.1076).

### 43.3 English text for the report

> Clinical association analysis of methylation-derived principal components was performed in 137 patients, including 135 patients with available cytogenetic risk classification. PC2 was positively correlated with age at diagnosis (Spearman's Ï = 0.373, FDR = 2.9 Ã— 10â»âµ). PC2 also differed across cytogenetic risk groups (Kruskalâ€“Wallis test, FDR = 0.022). In contrast, PC1 showed no significant association with age or cytogenetic risk. Neither PC1 nor PC2 differed significantly according to vital status after multiple-testing correction. These findings suggest that major methylation variation may be associated with age and cytogenetic risk, although potential confounding between these clinical variables requires further investigation.

## 44. Adjusted regression models for PC1 and PC2 (Step 41)

### 44.1 PCâ€“cytogenetic risk association

| Test                                              |       PC1 |       PC2 |
| ------------------------------------------------- | --------: | --------: |
| Unadjusted association with risk (Kruskalâ€“Wallis) | **0.358** | **0.022** |
| Adjusted association with risk and age (ANOVA)    | **0.030** | **0.070** |

For **PC2**, the unadjusted association with risk was significant, but after adjusting for age, the overall association did **not** reach statistical significance (p = 0.070). For **PC1**, the unadjusted association was **not** significant, but the adjusted model identified an overall association with risk group (p = 0.030).

### 44.2 PCâ€“age association

| Finding                                |        Value |
| -------------------------------------- | -----------: |
| PC2 and age (Spearman rho)             |    **0.373** |
| Raw p-value                            | **0.000007** |
| FDR                                    | **0.000029** |
| Adjusted model age coefficient for PC2 |    **0.408** |
| Adjusted model p-value for age (PC2)   | **0.000977** |

### 44.3 PCâ€“survival association

| Association                                               |      Statistic |                 FDR |
| --------------------------------------------------------- | -------------: | ------------------: |
| PC1 and survival time                                     | **Ï = âˆ’0.201** |          **0.0375** |
| PC2 and survival time                                     |              â€” |          **0.1076** |
| PC1/PC2 difference between deceased and censored patients |              â€” | **Not significant** |

### 44.4 English text for the report

> Clinical association analysis of methylation-derived principal components identified a significant relationship between PC2 and patient age (Spearman rho = 0.373, FDR = 2.9 Ã— 10â»âµ). PC2 was also associated with cytogenetic risk groups in the unadjusted Kruskalâ€“Wallis analysis (FDR = 0.022). However, the overall association between PC2 and cytogenetic risk was attenuated after adjustment for age (p = 0.070), suggesting potential confounding by age. In contrast, the adjusted model identified an overall association between PC1 and cytogenetic risk (p = 0.030). PC1 was also weakly correlated with overall survival time in the unadjusted analysis (rho = âˆ’0.201, FDR = 0.037). These exploratory findings require further validation and should not be interpreted as evidence of independent prognostic value.

### 44.5 Statistical caution

The p-values for **individual risk-group coefficients** in the OLS model have **not yet been corrected** for multiple comparisons.

## 45. RNA PCA on the 137-patient shared cohort (Step 43)

### 45.1 RNA PCA results

| Metric                             |      Value |
| ---------------------------------- | ---------: |
| Patients                           |    **137** |
| Input genes                        | **31,216** |
| Genes removed due to zero variance |      **0** |
| PC1 variance                       | **15.03%** |
| PC2 variance                       |  **8.22%** |
| PC1 + PC2 cumulative               | **23.25%** |
| PC1â€“PC10 cumulative                | **50.78%** |

### 45.2 Comparison of the two layers

| Metric    |        RNA | Methylation |
| --------- | ---------: | ----------: |
| PC1       | **15.03%** |  **16.39%** |
| PC2       |  **8.22%** |   **9.15%** |
| PC1 + PC2 | **23.25%** |  **25.54%** |
| PC1â€“PC10  | **50.78%** |  **47.87%** |

### 45.3 English text for the report

> RNA-seq PCA was performed on the same 137-patient cohort used for methylation analysis. A total of 31,216 filtered genes were retained, with no zero-variance genes detected. Gene-wise z-score standardization was applied before PCA. The first two principal components explained 15.03% and 8.22% of total variance, respectively, accounting for 23.25% cumulatively. The first ten components explained 50.78% of the total variance.

### 45.4 Generated files

```text
results/tables/rna_pca_scores_137.csv
reports/rna_pca_variance_137.csv
reports/rna_pca_summary_137.csv
results/figures/rna_pca_scree_137.png
results/figures/rna_pca_scatter_137.png
```

## 46. Direct comparison of RNA and methylation components (Step 44)

### 46.1 Integration results

| Metric                             |                       Pearson |                      Spearman |
| ---------------------------------- | ----------------------------: | ----------------------------: |
| Number of comparisons              |                       **100** |                       **100** |
| Significant associations after FDR |                        **28** |                        **27** |
| Strongest association              | **RNA PC7 â€“ Methylation PC4** | **RNA PC7 â€“ Methylation PC4** |
| Correlation coefficient            |                    **âˆ’0.617** |                    **âˆ’0.600** |

### 46.2 Strongest association
- **Pearson:** r = **âˆ’0.617**, FDR = **9.84 Ã— 10â»Â¹â´**
- **Spearman:** Ï = **âˆ’0.600**, FDR = **9.78 Ã— 10â»Â¹Â³**

### 46.3 Other notable associations

| RNA component | Methylation component | Correlation |
| ------------- | --------------------- | ----------: |
| RNA PC6       | Methylation PC6       |      ~âˆ’0.51 |
| RNA PC9       | Methylation PC9       |      ~+0.45 |
| RNA PC4       | Methylation PC3       |      ~âˆ’0.44 |

### 46.4 Important caution

It should **not** yet be concluded that RNA and methylation **directly regulate each other**. Components PC7 and PC4 may be associated with **age**, **cytogenetic risk group**, or **technical factors**.

### 46.5 English text for the report

> Cross-omics integration revealed significant correlations between RNA-seq and DNA methylation principal component scores across 137 matched patients. Among 100 component pairs, 28 Pearson correlations and 27 Spearman correlations remained significant after Benjaminiâ€“Hochberg correction (FDR < 0.05). The strongest association was observed between RNA PC7 and methylation PC4 (Pearson r = âˆ’0.617, FDR = 9.84 Ã— 10â»Â¹â´; Spearman rho = âˆ’0.600, FDR = 9.78 Ã— 10â»Â¹Â³). These findings suggest coordinated variation between the two molecular data layers, although potential clinical and technical confounding factors require further investigation.

### 46.6 Generated files

```text
results/tables/rna_methylation_pc_correlation_pearson.csv
results/tables/rna_methylation_pc_correlation_spearman.csv
results/tables/rna_methylation_pc_correlation_summary.csv
```

## 47. Confounding adjustment for age and cytogenetic risk (Step 45)

### 47.1 Adjusted analysis results

| Metric                                     |  Result |
| ------------------------------------------ | ------: |
| Complete patients in adjusted analysis     | **135** |
| Component comparisons                      | **100** |
| Significant associations before adjustment |  **28** |
| Significant associations after adjustment  |  **22** |

### 47.2 Strongest association after adjustment
- **RNA PC6 â€“ Methylation PC6**
- **Partial correlation:** **âˆ’0.532**
- **FDR:** **5.44 Ã— 10â»â¹**

### 47.3 RNA PC7 â€“ Methylation PC4 after adjustment
- Before adjustment in the full 137-patient cohort: Pearson **~âˆ’0.617**
- In the complete 135-patient adjusted-analysis cohort: Pearson **âˆ’0.637**
- After adjustment for age and risk: partial correlation **âˆ’0.367**
- Adjusted FDR: **2.46 Ã— 10â»â´**

### 47.4 Important note

The **strongest raw association** and the **strongest adjusted association** are **not necessarily the same**. In addition, **PC6 in both layers explains only about 2.7â€“2.9% of the variance**.

### 47.5 English text for the report

> After adjustment for age and cytogenetic risk group, 22 of the 100 cross-omics component correlations remained significant (FDR < 0.05), compared with 28 significant associations in the unadjusted analysis. The strongest adjusted association was observed between RNA PC6 and methylation PC6 (partial r = âˆ’0.532, FDR = 5.44 Ã— 10â»â¹). The association between RNA PC7 and methylation PC4 also remained significant after adjustment (partial r = âˆ’0.367, FDR = 2.46 Ã— 10â»â´). These results support coordinated variation between transcriptomic and methylation profiles beyond the effects of age and cytogenetic risk, although residual confounding and technical effects cannot be excluded.

### 47.6 Generated files

```text
results/tables/rna_methylation_pc_partial_correlation.csv
results/tables/rna_methylation_pc_partial_correlation_summary.csv
```

## 48. Bootstrap robustness analysis of cross-omics associations (Step 46)

### 48.1 Bootstrap analysis parameters

| Parameter                                 |                              Value |
| ----------------------------------------- | ---------------------------------: |
| Patients                                  |                            **135** |
| Component pairs examined                  |                            **100** |
| Significant associations after adjustment |                             **22** |
| Bootstrap iterations                      |                          **1,000** |
| Covariates controlled                     | **Age and cytogenetic risk group** |

### 48.2 Bootstrap results

| Metric                                                      |      Result |
| ----------------------------------------------------------- | ----------: |
| Associations with 95% CI excluding zero                     | **22 / 22** |
| Associations with direction preserved in â‰¥95% of iterations | **22 / 22** |

### 48.3 Strongest result

| Metric                            |                         Value |
| --------------------------------- | ----------------------------: |
| Association                       | **RNA PC6 â€“ Methylation PC6** |
| Partial correlation               |                    **âˆ’0.532** |
| 95% bootstrap CI                  |          **âˆ’0.638 to âˆ’0.397** |
| Direction preservation (negative) |        **100% of iterations** |
| FDR                               |               **5.44 Ã— 10â»â¹** |

### 48.4 English text for the report

> Bootstrap robustness analysis was performed using 1,000 resampling iterations across 100 RNA-seq and DNA methylation principal component pairs in 135 patients. All 22 associations that remained significant after adjustment for age and cytogenetic risk group retained confidence intervals excluding zero and demonstrated at least 95% directional consistency across bootstrap iterations. The strongest association was observed between RNA PC6 and methylation PC6 (partial r = âˆ’0.532, 95% bootstrap CI: âˆ’0.638 to âˆ’0.397; FDR = 5.44 Ã— 10â»â¹). These results support the internal robustness of the identified cross-omics associations, although independent external validation remains necessary.

### 48.5 Generated files

```text
results/tables/bootstrap_cross_omics_results.csv
results/tables/bootstrap_cross_omics_summary.csv
results/figures/bootstrap_cross_omics_distribution.png
```

## 49. Software validation and automated testing

### 49.1 Automated testing
- Automated quality-control testing was implemented using **pytest**.
- **All nine tests passed successfully**, covering:
  - survival endpoint integrity,
  - cytogenetic risk categories,
  - adjusted gene-level Cox results,
  - gene-level Kaplanâ€“Meier results,
  - RNA-seq and methylation PCA cohort alignment,
  - adjusted cross-omics correlations,
  - bootstrap robustness,
  - dashboard availability,
  - project configuration.
- **Software Validation:** Implemented a data-independent validation module and automated unit tests covering survival endpoints, cytogenetic risk groups, gene-level Cox and Kaplanâ€“Meier results, RNAâ€“methylation PCA alignment, adjusted cross-omics correlations, and bootstrap robustness. **All 11 tests passed successfully under Python 3.13.5.**

### 49.2 Interactive dashboard validation
- Successfully launched the **Streamlit dashboard** and verified that all **six analytical sections** rendered their visualizations:
  1. Project Overview
  2. Survival Analysis
  3. Gene Analysis
  4. RNA-seq PCA
  5. DNA Methylation
  6. Multi-Omics Integration

## 50. Current project scripts and structure

### 50.1 Scripts

- `src/gdc_client.py`
- `src/01_fetch_gdc.py`
- `src/02_analyze_inventory.py`
- `src/03_select_rna.py`
- `src/04_download_rna.py`
- `src/05_validate_rna.py`
- `src/06_expression_qc.py`
- `src/07_harmonize_sample_ids.py`
- `src/08_download_clinical.py`
- `src/09_clinical_qc.py`
- `src/10_build_matched_clinical.py`
- `src/11_inspect_survival_flags.py`
- `src/12_build_final_survival_endpoint.py`
- `src/14_survival_descriptive_analysis.py`
- `src/15_kaplan_meier_overall.py`
- `src/16_cytogenetic_risk_qc.py`
- `src/17_cytogenetic_risk_survival.py`
- `src/18_cox_cytogenetic_risk.py`
- `src/19_pairwise_logrank.py`
- `src/20_sensitivity_zero_time.py`
- `src/21_age_qc.py`
- `src/22_multivariate_cox.py`
- `src/23_adjusted_cox_sensitivity.py`
- `src/24_age_nonlinearity.py`
- `src/25_final_ph_assessment.py`
- `src/26_build_expression_survival_cohort.py`
- `src/27_filter_genes_for_survival.py`
- `src/28_gene_cox_score_screening.py`
- `src/29_top50_gene_cox_refit.py`
- `src/30_adjusted_gene_survival.py`
- `src/31_gene_annotation.py`
- `src/32_gene_stability_comparison.py`
- `src/33_kaplan_meier_robust_genes.py`
- `src/34a_methylation_inventory.py`
- `src/34c_methylation_patient_overlap.py`
- `src/34d_methylation_file_structure.py`
- `src/34e_methylation_file_comparison.py`
- `src/34f_methylation_value_probe_validation.py`
- `src/34g_methylation_aliquot_metadata.py`
- `src/34h_methylation_platform_confirmation.py`
- `src/35_methylation_450k_manifest.py`
- `src/36_download_methylation_450k.py`
- `src/37_methylation_initial_qc.py`
- `src/38_methylation_probe_missingness.py`
- `src/39_build_methylation_matrix.py`
- `src/40_methylation_pca.py`
- `src/40_methylation_pca_clinical_associations.py`
- `src/41_methylation_pca_adjusted_models.py`
- `src/42_integration_preparation.py`
- `src/43_rna_pca_137.py`
- `src/44_rna_methylation_pc_comparison.py`
- `src/45_rna_methylation_pc_confounding_adjustment.py`
- `src/46_bootstrap_cross_omics.py`

### 50.2 Key output locations

- `data/raw/` â€” downloaded source files (must remain excluded from Git)
- `results/tables/` â€” derived matrices and QC tables
- `results/figures/` â€” exploratory QC figures
- `reports/` â€” PCA variance and summary reports
- `logs/` â€” download logs

### 50.3 Project structure

```text
tcga-laml-multiomics/
â”œâ”€â”€ data/
â”‚   â”œâ”€â”€ raw/                 # Local source data; excluded from Git
â”‚   â””â”€â”€ processed/           # Local processed data; excluded from Git
â”œâ”€â”€ docs/                    # Project documentation and reports
â”œâ”€â”€ logs/
â”œâ”€â”€ reports/                 # PCA variance and summary reports
â”œâ”€â”€ results/
â”‚   â”œâ”€â”€ figures/
â”‚   â””â”€â”€ tables/
â”œâ”€â”€ src/
â”‚   â”œâ”€â”€ gdc_client.py
â”‚   â”œâ”€â”€ 01_fetch_gdc.py
â”‚   â”œâ”€â”€ 02_analyze_inventory.py
â”‚   â”œâ”€â”€ 03_select_rna.py
â”‚   â”œâ”€â”€ 04_download_rna.py
â”‚   â”œâ”€â”€ 05_validate_rna.py
â”‚   â”œâ”€â”€ 06_expression_qc.py
â”‚   â”œâ”€â”€ 07_harmonize_sample_ids.py
â”‚   â”œâ”€â”€ 08_download_clinical.py
â”‚   â”œâ”€â”€ 09_clinical_qc.py
â”‚   â”œâ”€â”€ 10_build_matched_clinical.py
â”‚   â”œâ”€â”€ 11_inspect_survival_flags.py
â”‚   â”œâ”€â”€ 12_build_final_survival_endpoint.py
â”‚   â”œâ”€â”€ 14_survival_descriptive_analysis.py
â”‚   â”œâ”€â”€ 15_kaplan_meier_overall.py
â”‚   â”œâ”€â”€ 16_cytogenetic_risk_qc.py
â”‚   â”œâ”€â”€ 17_cytogenetic_risk_survival.py
â”‚   â”œâ”€â”€ 18_cox_cytogenetic_risk.py
â”‚   â”œâ”€â”€ 19_pairwise_logrank.py
â”‚   â”œâ”€â”€ 20_sensitivity_zero_time.py
â”‚   â”œâ”€â”€ 21_age_qc.py
â”‚   â”œâ”€â”€ 22_multivariate_cox.py
â”‚   â”œâ”€â”€ 23_adjusted_cox_sensitivity.py
â”‚   â”œâ”€â”€ 24_age_nonlinearity.py
â”‚   â”œâ”€â”€ 25_final_ph_assessment.py
â”‚   â”œâ”€â”€ 26_build_expression_survival_cohort.py
â”‚   â”œâ”€â”€ 27_filter_genes_for_survival.py
â”‚   â”œâ”€â”€ 28_gene_cox_score_screening.py
â”‚   â”œâ”€â”€ 29_top50_gene_cox_refit.py
â”‚   â”œâ”€â”€ 30_adjusted_gene_survival.py
â”‚   â”œâ”€â”€ 31_gene_annotation.py
â”‚   â”œâ”€â”€ 32_gene_stability_comparison.py
â”‚   â”œâ”€â”€ 33_kaplan_meier_robust_genes.py
â”‚   â”œâ”€â”€ 34a_methylation_inventory.py
â”‚   â”œâ”€â”€ 34c_methylation_patient_overlap.py
â”‚   â”œâ”€â”€ 34d_methylation_file_structure.py
â”‚   â”œâ”€â”€ 34e_methylation_file_comparison.py
â”‚   â”œâ”€â”€ 34f_methylation_value_probe_validation.py
â”‚   â”œâ”€â”€ 34g_methylation_aliquot_metadata.py
â”‚   â”œâ”€â”€ 34h_methylation_platform_confirmation.py
â”‚   â”œâ”€â”€ 35_methylation_450k_manifest.py
â”‚   â”œâ”€â”€ 36_download_methylation_450k.py
â”‚   â”œâ”€â”€ 37_methylation_initial_qc.py
â”‚   â”œâ”€â”€ 38_methylation_probe_missingness.py
â”‚   â”œâ”€â”€ 39_build_methylation_matrix.py
â”‚   â”œâ”€â”€ 40_methylation_pca.py
â”‚   â”œâ”€â”€ 40_methylation_pca_clinical_associations.py
â”‚   â”œâ”€â”€ 41_methylation_pca_adjusted_models.py
â”‚   â”œâ”€â”€ 42_integration_preparation.py
â”‚   â”œâ”€â”€ 43_rna_pca_137.py
â”‚   â”œâ”€â”€ 44_rna_methylation_pc_comparison.py
â”‚   â”œâ”€â”€ 45_rna_methylation_pc_confounding_adjustment.py
â”‚   â””â”€â”€ 46_bootstrap_cross_omics.py
â”œâ”€â”€ dashboard/
â”œâ”€â”€ tests/
â”œâ”€â”€ .gitignore
â”œâ”€â”€ CITATION.cff
â”œâ”€â”€ LICENSE
â””â”€â”€ README.md
```

## 51. Next steps

1. **Step 47 â€” Shared componentâ€“survival association:** exploratory analysis of shared RNAâ€“methylation components with survival (with appropriate caveats; Cox models with age and cytogenetic risk adjustment where appropriate).
2. **Step 48 â€” Multi-omics visualization:** generate exploratory figures for the integrated analysis (e.g., correlation heatmaps, shared component scatter plots, survival by shared component).
3. **Step 49 â€” Documentation and final report:** finalize the technical report, update the README, and prepare the repository for publication.
4. Add tests, finalize documentation, and validate the full workflow locally before publishing the repository.
5. Publish code and documentation to GitHub after local validation is complete; do not upload raw patient-level TCGA data.

## 52. Interpretation and reproducibility cautions

- Structural QC confirms file shape and basic parsing, not biological validity.
- The survival analyses in Sections 11â€“30 are **exploratory** and not clinical conclusions.
- Do not commit raw TCGA/GDC data or patient-level data tables to the public repository. Keep raw and derived patient-level data local and excluded through `.gitignore`; publish code, documentation, and appropriately aggregated/non-identifying outputs only.
- TCGA-LAML analyses are exploratory and should not be presented as clinical decision tools.
- Keep RNA raw counts and TPM matrices distinct, and verify STAR count-column suitability before count-based inference.
- The **140-patient OS cohort is ready for exploratory analysis**, not for clinical conclusions.
- The descriptive survival statistics are **purely descriptive** and do not establish a statistical difference or causal relationship.
- The Kaplanâ€“Meier survival probabilities at 6, 12, and 24 months are **exploratory estimates**; the current 95% CIs may not correspond exactly to the target time points and must be corrected and validated before final publication.
- The Log-rank test (p = 0.000543) shows a statistically significant difference between the three cytogenetic risk groups; the pairwise Log-rank test shows Favorable vs both other groups significant, Intermediate/Normal vs Poor not significant.
- The **univariate** Cox model shows Hazard Ratios, not probabilities of death; it cannot be concluded that the associations are independent of age or other clinical factors.
- The **multivariate** Cox model adjusts for age (per 10 years); adjusted HRs are **2.60** (Intermediate/Normal) and **3.00** (Poor) vs Favorable, and **1.44** per 10 years for age. These are **adjusted associations**, not causal evidence or validated clinical predictions.
- The PH assumption was not violated at the 0.05 level in the multivariate model (age p = 0.0577; Intermediate/Normal p = 0.2129; Poor p = 0.9966), but the age p-value is close to the threshold and should be noted as an item to examine rather than treating the assumption as fully confirmed.
- The C-index of **0.7097** indicates moderate discriminative ability in this dataset; without internal or external validation, it should not be interpreted as generalizable predictive performance.
- The adjusted sensitivity analysis (excluding the 10 zero-time records) shows consistent associations: Intermediate/Normal HR 2.88 (1.40â€“5.94, p = 0.004195), Poor HR 2.83 (1.23â€“6.53, p = 0.014629), age HR 1.39 (1.18â€“1.63, p = 0.000058). The PH test p-value for age changed from 0.0577 to 0.2175.
- AIC values of models fitted on different datasets (138 vs 128 patients) should **not** be directly compared.
- The age nonlinearity assessment shows **no statistically significant evidence** of nonlinearity (LR statistic 3.423, df 3, p = 0.331); the linear representation of age was retained as the more parsimonious choice.
- The **PH assumption tests do not prove** that PH holds; they only show that **no significant violation was detected**.
- The 11 RNA-only patients were excluded due to **missing eligible survival endpoints**, not RNA data problems.
- The gene filtering was **outcome-independent** (TPM â‰¥ 1 in at least 14 of 140 patients; zero-variance genes removed; log2(TPM + 1) transformation). The expression filter was the main limiting criterion (57,447 genes had non-zero variance; 31,216 passed the expression filter).
- The **874 significant genes** from the genome-wide Cox score screening are **exploratory**; they should not be presented as definitive biomarkers or independent prognostic genes.
- The **top-50 gene refitting** was performed on the **same cohort** used for selection; the refitted estimates and within-selected-set FDR values are **exploratory and may be affected by selection bias**.
- The **genome-wide screening FDR (31,216 genes)** must be kept **separate** from the **refitting-stage FDR (50 genes)**; they are not equivalent.
- Hazard ratios from the top-50 refitting are **per one-standard-deviation increase in log2(TPM + 1) expression**; HR > 1 indicates increased hazard, HR < 1 indicates inverse association. These are **observed associations**, not causal evidence.
- The **10 zero-day survival records** were retained in the primary analysis and excluded in the sensitivity analysis; the stability of findings across these analyses is a **positive sensitivity check**, not proof of clinical validity.
- The **47/50 significant genes** in the primary adjusted analysis and **46/50** in the sensitivity analysis are **exploratory**; they have **not** been independently validated.
- The candidate genes were **selected and re-evaluated on the same cohort**; the FDR values do **not** remove the effect of initial gene selection. Independent validation (e.g., external cohort, cross-validation) is required before interpreting these genes as prognostic biomarkers.
- The **100% annotation rate** only indicates that identifiers were mapped to gene symbols; it does **not** imply biological confirmation or biomarker validation.
- The **46/50 stable genes** (92%) were significant in both the primary and sensitivity analyses with consistent direction; the **median absolute HR difference was 0.0385**, indicating overall stability of effect sizes.
- The **43/46 significant genes** in the Kaplanâ€“Meier analysis are **exploratory** and provide complementary support for geneâ€“survival associations; the **median-based dichotomization** is **descriptive** and does not replace the continuous-variable Cox models with covariate adjustment.
- The KM analysis included **130 patients**, whereas the Cox sensitivity cohort included **128 patients**; the two analyses should **not** be assumed to have the same sample size.
- The **three non-significant genes** (THEMIS3P, MYOSLID, AC055876.4) in the KM analysis do **not** contradict the Cox results.
- The **methylation dataset** includes **194 unique patients**, of whom **148** overlap with the RNA-seq cohort and **137** have matched RNA-seq, methylation, and survival data (~97.9% of the 140-patient survival-expression cohort).
- The two methylation file types per patient are **not duplicates**; they come from **two different platforms** (Illumina HumanMethylation27 and Illumina HumanMethylation450) for the **same aliquot**.
- The **HumanMethylation450** files were selected for the primary methylation analysis; **27K data are retained in the inventory but excluded from the primary matrix**.
- **No valid beta value outside the [0, 1] range** was found; **NA values are true missing values** and must remain missing (not zero-filled).
- The **`rs` identifiers** in the large file should **not** be treated as CpG probes without inspection.
- The **450K manifest** contains **137 patients** (97.9% of the 140-patient survival cohort); **three patients** lack eligible 450K data (**[REDACTED_TCGA_ID]**, **[REDACTED_TCGA_ID]**, **[REDACTED_TCGA_ID]**).
- The **mean missing rate of 13.82%** in the initial methylation QC is **not** negligible; it should not be ignored or filled with simple zero imputation.
- The **maximum sample-level missingness is 19.27%** in the initial QC and **~4.27%** after probe filtering; sample-level missingness alone did not justify sample removal.
- The **5% maximum missingness threshold** was selected for the primary methylation analysis, retaining **405,572 CpG probes (84.07%)**.
- The **median imputation for PCA** is a **temporary, PCA-specific** choice; the primary matrix retains the missing values (NaN).
- The methylation PCA was performed on **137 patients** with **405,572 CpG probes**; the first two PCs explain **25.54%** of the variance (PC1: 16.39%; PC2: 9.15%); the first ten PCs explain **47.87%**.
- The **PC2â€“age association** (Spearman Ï = 0.373, FDR = 2.9 Ã— 10â»âµ) is **statistically significant** and persists in the adjusted model (age coefficient 0.408, p = 0.000977).
- The **PC2â€“cytogenetic risk association** was significant in the unadjusted analysis (FDR = 0.022) but **attenuated after adjustment for age** (p = 0.070), suggesting **potential confounding by age**.
- The **PC1â€“cytogenetic risk association** was **not** significant in the unadjusted analysis (p = 0.358) but became significant in the **adjusted model** (p = 0.030).
- The **PC1â€“survival time association** (Ï = âˆ’0.201, FDR = 0.0375) is a **raw, exploratory** association; it has **not** been shown to be independent of age and cytogenetic risk.
- The **PC2â€“survival time association** was **not** significant after multiple-testing correction (FDR = 0.1076).
- The **p-values for individual risk-group coefficients** in the OLS model have **not yet been corrected** for multiple comparisons.
- The integration analysis is at the **sample-pattern level**; **without a validated CpG-to-gene mapping**, no claim will be made about **methylation regulating gene expression**.
- The **RNA PCA** was performed on the same **137-patient cohort** as the methylation PCA; **31,216 filtered genes** were retained; **no zero-variance genes** were detected; gene-wise z-score standardization was applied.
- The similarity in variance percentages between RNA and methylation **does not by itself** imply similarity of biological patterns.
- The **cross-omics integration** identified **28 Pearson** and **27 Spearman** significant correlations after FDR correction (FDR < 0.05) among **100 component pairs**.
- The **strongest association** was between **RNA PC7 and methylation PC4** (Pearson r = âˆ’0.617, FDR = 9.84 Ã— 10â»Â¹â´; Spearman Ï = âˆ’0.600, FDR = 9.78 Ã— 10â»Â¹Â³).
- It should **not** yet be concluded that RNA and methylation **directly regulate each other**.
- After adjustment for **age and cytogenetic risk**, **22 of 100** correlations remained significant (FDR < 0.05), compared with **28** in the unadjusted analysis.
- The **strongest adjusted association** was between **RNA PC6 and methylation PC6** (partial r = âˆ’0.532, FDR = 5.44 Ã— 10â»â¹); the **RNA PC7 â€“ methylation PC4** association also remained significant (partial r = âˆ’0.367, FDR = 2.46 Ã— 10â»â´).
- The **strongest raw association** and the **strongest adjusted association** are **not necessarily the same**; **PC6 in both layers explains only about 2.7â€“2.9% of the variance**.
- The adjusted analysis included **135 complete patients** (out of 137); the reduction is due to missing clinical covariates for 2 patients.
- The current evidence supports **shared variation between RNA and methylation** that is **not solely explained by age and cytogenetic risk**; however, **technical factors, cell composition, and other unmeasured variables** may still contribute.
- The **bootstrap stability assessment (Step 46)** is **not a substitute for independent validation**; it only assesses the statistical stability of the results within this cohort.
- The **bootstrap analysis** was performed on **135 patients** with **100 component pairs** and **1,000 resampling iterations**, controlling for **age and cytogenetic risk group**.
- All **22** associations that remained significant after adjustment retained **95% CIs excluding zero** and **at least 95% directional consistency** across bootstrap iterations.
- The **strongest association** was **RNA PC6 â€“ methylation PC6** (partial r = **âˆ’0.532**, 95% bootstrap CI **âˆ’0.638 to âˆ’0.397**, direction preservation **100%**, FDR = **5.44 Ã— 10â»â¹**).
- **Bootstrap is not independent validation**; independent external validation remains necessary.
- The bootstrap results **do not** establish that RNA and methylation **directly regulate each other**; residual confounding cannot be excluded.
- The whole-clinical-cohort counts (Dead: 133, Alive: 67 across 200 records) are **not** the counts for the RNA-matched cohort (Dead: 97, Alive: 54 across 151 records), the final OS cohort (Dead: 87, Alive: 53 across 140 records), the cytogenetic risk analysis cohort (n=138; Death: 85, Censored: 53), the zero-time-excluded cohort (n=128; Death: 76), or the methylation 450K cohort (n=137).
- All numerical results above are preliminary computational outputs and should be rechecked in the final reproducible run.

## 53. Current project status

### Completed

- Project workspace and initial repository structure.
- Python environment and dependency setup.
- GDC metadata retrieval and inventory (4,099 files).
- Selection and download of 151 RNA-seq files (100% success, 0 failures, 639,823,772 bytes).
- Structural validation of all 151 downloaded RNA-seq files (all passed).
- Construction of raw-count and TPM matrices (60,660 Ã— 151 each).
- Initial expression QC metrics, exploratory TPM filtering (30,915 retained, 29,745 removed), and plots.
- RNA sample-to-patient harmonization (151 samples â†’ 151 unique patients, 0 duplicates, SUCCESS).
- Clinical supplement download and structural QC (203 rows, 78 columns, 200 data rows).
- Clinical value QC across 200 records (vital status: 133 dead / 67 alive; missingness quantified).
- RNAâ€“clinical patient matching (151 shared patients, 0 RNA-only, 49 clinical-only).
- Preliminary matched-cohort survival endpoint QC (n=151): 97 Dead / 54 Alive; 87 valid `days_to_death`; 55 valid `days_to_last_followup`; 140 candidate endpoints; 11 flagged.
- Zero-day survival inspection (n=10): 9 Dead with `days_to_death = 0` and `event = 1`; 1 Alive with `days_to_last_followup = 0` and `event = 0`; none flagged.
- Final OS endpoint construction: 140 valid endpoints (92.7%), 11 excluded (7.3%); 87 deceased (`OS_event = 1`), 53 alive with follow-up (`OS_event = 0`); mean 577.14, SD 603.39, median 334.5, min 0, max 2,861; 10 zero-time records retained.
- **Step 14 â€” Survival descriptive analysis:** 140 patients, 87 death events (62.1%), 53 censored (37.9%); overall mean 577.14, SD 603.39, median 334.5, Q1 153, Q3 799.5, min 0, max 2,861; Censored (n=53): mean 907.96, median 699, min 0, max 2,861; Death (n=87): mean 375.60, median 243, min 0, max 1,706.
- **Step 15 â€” Kaplanâ€“Meier overall survival:** 140 patients, 87 events, 53 censored; median OS 577 days (18.96 months); 6-month 77.96% (70.00â€“84.04%), 12-month 55.63% (46.62â€“63.73%), 24-month 43.67% (34.67â€“52.30%). CI correction pending.
- **Step 16 â€” Cytogenetic risk QC:** 140 patients; 138 classified (98.6%), 2 missing (1.4%); Favorable 30 (10 death, 20 censored, 33.3%); Intermediate/Normal 77 (53 death, 24 censored, 68.8%); Poor 31 (22 death, 9 censored, 71.0%); Missing 2 (2 death, 0 censored, 100%); median observed survival: Favorable 670, Intermediate/Normal 305, Poor 273 days.
- **Step 17 â€” Kaplanâ€“Meier by cytogenetic risk:** 138 patients; Favorable 30 (10 death, 20 censored), Intermediate/Normal 77 (53 death, 24 censored), Poor 31 (22 death, 9 censored); median survival: Favorable NR, Intermediate/Normal 489 days (16.07 months), Poor 274 days (9.00 months); Log-rank p = 0.000543; Chi-square 15.037; df 2; significant; number at risk: Favorable 30/25/19/14, Intermediate/Normal 77/58/36/21, Poor 31/18/11/5 (start/6/12/24 months).
- **Step 18 â€” Univariate Cox PH:** 138 patients, 85 death events, 53 censored, 10 zero-time records; reference Favorable; Intermediate/Normal HR 2.93 (1.48â€“5.78), p = 0.001944; Poor HR 4.13 (1.93â€“8.83), p = 0.000260; PH assumption p = 0.4476 (Intermediate/Normal) and 0.6447 (Poor); concordance index 0.6183; partial AIC 712.08.
- **Step 19 â€” Pairwise Log-rank (Holm-adjusted):** Favorable vs Intermediate/Normal raw p = 0.000922, adjusted p = 0.001844 (significant); Favorable vs Poor raw p = 0.000368, adjusted p = 0.001104 (significant); Intermediate/Normal vs Poor raw p = 0.202011, adjusted p = 0.202011 (not significant).
- **Step 20 â€” Zero-time sensitivity analysis:** Cox HRs after removing zero times â€” Intermediate/Normal HR 3.17 (1.55â€“6.47), p = 0.001554; Poor HR 3.77 (1.66â€“8.56), p = 0.001549; overall Log-rank all records p = 0.000543 (138 patients, 85 deaths) vs after removing zero times p = 0.001627 (128 patients, 76 deaths). Direction and significance preserved.
- **Step 21 â€” Age distribution QC:** n=140; mean 54.64 years, SD 16.31, median 57, Q1â€“Q3 42.75â€“67, min 21, max 88, missing 0; Censored (n=53): mean 47.34, median 50; Death (n=87): mean 59.08, median 63.
- **Step 22 â€” Multivariate Cox PH (cytogenetic risk + age):** 138 patients, 85 deaths, 3 model coefficients, reference Favorable, age per 10 years; Intermediate/Normal adjusted HR 2.60 (1.30â€“5.19), p = 0.006773; Poor adjusted HR 3.00 (1.38â€“6.52), p = 0.005539; age adjusted HR 1.44 (1.23â€“1.69), p = 0.000004; PH test: age p = 0.057656, Intermediate/Normal p = 0.212946, Poor p = 0.996644; C-index 0.7097; partial AIC 690.83.
- **Step 23 â€” Adjusted multivariate Cox sensitivity analysis (excluding zero times):** 128 patients, 76 deaths; Intermediate/Normal adjusted HR 2.88 (1.40â€“5.94), p = 0.004195; Poor adjusted HR 2.83 (1.23â€“6.53), p = 0.014629; age adjusted HR 1.39 (1.18â€“1.63), p = 0.000058; PH test: age p = 0.2175, Intermediate/Normal p = 0.4446, Poor p = 0.9661; C-index 0.691; partial AIC 610.43.
- **Step 24 â€” Age nonlinearity assessment:** 138 patients, 85 deaths, median age 57, range 21â€“88; linear model AIC 690.833, spline model AIC 693.410; LR statistic 3.423, df 3, p = 0.331; conclusion: **no significant nonlinearity**; linear age retained.
- **Step 25 â€” Final PH assessment:** Schoenfeld residual-based tests with rank and Kaplanâ€“Meier transformations; primary cohort (138 patients, 85 deaths): age rank p = 0.0577, KM p = 0.0935; Intermediate/Normal p = 0.2129; Poor p = 0.9966; zero-time-excluded cohort (128 patients, 76 deaths): age rank p = 0.2175, Intermediate/Normal p = 0.4446, Poor p = 0.9661. No significant PH violation detected; adjusted Cox model retained.
- **Step 26 â€” RNAâ€“survival cohort harmonization:** 140 shared patients (of 151 RNA patients); 60,660 genes; 87 deaths; 53 censored; 11 RNA-only patients (excluded due to missing eligible survival endpoint); 0 survival-only patients; 0 missing values in expression matrix; 10 zero-day records retained; QC PASSED.
- **Step 27 â€” Outcome-independent gene filtering:** 60,660 â†’ 31,216 genes (51.46% retained; 29,444 removed; 48.54%); all 140 patients retained; TPM â‰¥ 1 in at least 14 of 140 patients; zero-variance genes removed; 57,447 genes had non-zero variance (expression filter was the main limiting criterion); final matrix 31,216 Ã— 140; log2(TPM + 1) transformation; filtering outcome-independent; QC PASSED.
- **Step 28 â€” Genome-wide univariate Cox score screening:** 31,216 genes, 140 patients, 87 deaths, 53 censored, 10 zero-time records retained; gene expression standardized across patients; Breslow approximation for tied event times; Benjaminiâ€“Hochberg correction; **874 genes (2.80%)** significant at FDR < 0.05; minimum nominal p-value **2.30 Ã— 10â»â¹**; minimum adjusted FDR **7.2 Ã— 10â»âµ**.
- **Step 29 â€” Cox model refitting of top 50 screened genes:** 50 genes selected by lowest FDR; 50/50 models converged; HR per 1 SD increase in log2(TPM + 1); leading genes: ENSG00000125878.6 HR 1.76 (1.46â€“2.14), ENSG00000159228.13 HR 2.23 (1.70â€“2.94), ENSG00000240436.1 HR 0.54 (0.43â€“0.68); selection bias acknowledged; genome-wide FDR kept separate from refitting-stage FDR.
- **Step 30 â€” Covariate-adjusted gene-level survival analysis:** 50 candidate genes; primary cohort n = 138 (85 deaths, 53 censored); sensitivity cohort n = 128 (76 deaths, 52 censored); all 50 models converged; **47/50 significant in primary (FDR < 0.05)**; **46/50 significant in sensitivity (FDR < 0.05)**; adjustment for age and cytogenetic risk group; example gene ENSG00000171794.4 HR 1.50 (1.27â€“1.78). Selection bias acknowledged.
- **Step 31 â€” Gene annotation:** 50/50 genes mapped to gene symbols using GENCODE v36 (60,616 reference genes); **100% annotation rate**; top genes: UTF1 (HR 1.50, FDR 0.000079), THEMIS3P (HR 1.56, FDR 0.000079), BATF (HR 1.83, FDR 0.000084), TAGLN2 (HR 1.74, FDR 0.000084), CENPC (HR 0.58, FDR 0.000110), CBR1 (HR 1.93, FDR 0.000116), SOCS1 (HR 1.71, FDR 0.000159), CCND3 (HR 1.67, FDR 0.000529).
- **Step 32 â€” Robustness assessment:** **46/50 (92%)** significant in both primary and sensitivity analyses with consistent direction; **50/50** same direction of effect; 1 gene significant only in primary; 3 genes not significant in either; 0 direction changes; median absolute HR difference **0.0385**; notable stable genes: CBR1 (primary 1.93, sensitivity 1.91, FDR 0.000313), BATF (1.83, 1.76, 0.000313), TAGLN2 (1.74, 1.63, 0.000656), SOCS1 (1.71, 1.62, 0.001198), CCND3 (1.67, 1.56, 0.002075), CENPC (0.58, 0.55, 0.000199).
- **Step 33 â€” Kaplanâ€“Meier analysis of 46 robust candidate genes:** 46 genes; 130 patients; median-based High vs Low grouping; Benjaminiâ€“Hochberg correction; **43/46 genes significant (FDR < 0.05)**; 3 genes not significant (THEMIS3P FDR 0.0914; MYOSLID FDR 0.0575; AC055876.4 FDR 0.2254); top genes: PARP3 (log-rank p 1.98e-07, FDR 0.000009), CLCN5 (8.46e-07, 0.000019), RPL35AP14 (1.41e-06, 0.000022), TCF15 (5.15e-06, 0.000049), RHOBTB2 (5.92e-06, 0.000049), CCND3 (8.38e-06, 0.000055), UTF1 (3.21e-05, 0.000164), CBR1 (6.25e-05, 0.000261), BATF (0.00221, 0.002762), CENPC (0.01038, 0.011641).
- **Step 34-a â€” DNA methylation data inventory:** 388 files; 194 unique patients; SeSAMe; Beta Value; Primary Blood Derived Cancer; ~0.7â€“13.3 MB; two files per patient.
- **Step 34-c â€” Patient overlap assessment:** 194 methylation patients; 148 overlap with RNA-seq; 137 with all three layers (~97.9% of 140).
- **Step 34-e â€” File comparison:** 27,578 vs 486,427 probes; 25,978 shared (~94.2%); correlation ~0.990; median abs diff ~0.0272; NaN incorrectly counted in previous code; `rs` identifiers noted.
- **Step 34-f â€” Value and probe validation:** no valid beta outside [0, 1]; NA true missing; small file only `cg`; large file 482,421 `cg`, 3,091 `ch`, 850 `ctl`, 65 `rs`.
- **Step 34-g â€” GDC metadata aliquot verification:** same aliquot ([REDACTED_TCGA_ID]-03A-01D-0741-05); not different aliquots.
- **Step 34-h â€” Platform confirmation:** Illumina HumanMethylation27 (small; 27,578 rows; ~0.73 MB) vs HumanMethylation450 (large; 486,427 rows; ~12.59 MB); both SeSAMe; same aliquot; not duplicates; 450K selected for primary analysis; 27K retained in inventory.
- **Step 35 â€” HumanMethylation450 manifest construction:** 388 file IDs retrieved; 194 450K files; 137 patients matched; 1 file per patient; 3 patients lack 450K ([REDACTED_TCGA_ID], [REDACTED_TCGA_ID], [REDACTED_TCGA_ID]); ~1.68 GB expected.
- **Step 36 â€” Methylation 450K file download:** 137 files downloaded; all passed size + MD5; ~1.72 GB validated; 6 transient failures resolved.
- **Step 37 â€” Initial methylation QC:** 137/137 accepted; 482,421 CpG per sample; 66,091,677 total measurements; mean missing 13.82% (13.28â€“19.27%); 0 outside [0, 1]; 0 duplicate CpG; QC PASSED.
- **Step 38 â€” Probe-level missingness analysis:** 482,421 total; 378,224 complete (78.4%); 63,587 missing in all (13.2%); 40,610 partial; thresholds: 1% â†’ 390,832; **5% â†’ 405,572 (selected)**; 10% â†’ 410,840; 15% â†’ 413,314; 20% â†’ 414,682; no samples excluded.
- **Step 39 â€” Filtered methylation matrix construction:** 137 samples; 405,572 CpG; matrix 405,572 Ã— 137; 55,502,413 observed; 60,951 missing; ~0.11% overall missingness; beta range 0.00385â€“0.99641; float32; max sample missing ~4.27%.
- **Step 40 â€” Methylation PCA execution:** 405,572 Ã— 137; 60,951 missing imputed with probe-wise medians for PCA only; PC1 16.39%, PC2 9.15%, PC1+PC2 25.54%, PC1â€“PC10 47.87%.
- **Step 40 continuation â€” Clinical association analysis of methylation PCs:** 137 patients (135 with cytogenetic risk); PC2â€“age Spearman Ï = 0.373, FDR = 2.9 Ã— 10â»âµ; PC2â€“cytogenetic risk Kruskalâ€“Wallis FDR = 0.0221; PC1â€“survival time Ï = âˆ’0.201, FDR = 0.0375 (exploratory); negative results retained.
- **Step 41 â€” Adjusted regression models for PC1/PC2:** PC1â€“risk unadjusted 0.358, adjusted 0.030; PC2â€“risk unadjusted 0.022, adjusted 0.070; PC2â€“age Ï = 0.373, raw p = 0.000007, FDR = 0.000029, adjusted age coefficient 0.408, p = 0.000977; PC1â€“survival Ï = âˆ’0.201, FDR = 0.0375; PC2â€“survival FDR = 0.1076; PC1/PC2 difference by vital status not significant.
- **Step 42 â€” Integration preparation:** RNA 31,216 genes, methylation 405,572 CpG, 137 shared patients; planned integration approach; scope limitation (sample-pattern level).
- **Step 43 â€” RNA PCA on the 137-patient shared cohort:** 137 patients; 31,216 genes; 0 zero-variance; z-score standardization; PC1 15.03%, PC2 8.22%, PC1+PC2 23.25%, PC1â€“PC10 50.78%.
- **Step 44 â€” Direct comparison of RNA and methylation components:** 100 component pairs; 28 Pearson, 27 Spearman significant; strongest RNA PC7 â€“ methylation PC4 (r = âˆ’0.617, FDR = 9.84 Ã— 10â»Â¹â´; Ï = âˆ’0.600, FDR = 9.78 Ã— 10â»Â¹Â³); other notable: RNA PC6 â€“ methylation PC6 (~âˆ’0.51), RNA PC9 â€“ methylation PC9 (~+0.45), RNA PC4 â€“ methylation PC3 (~âˆ’0.44).
- **Step 45 â€” Confounding adjustment:** 135 complete patients; 22/100 significant after adjustment vs 28 before; strongest adjusted RNA PC6 â€“ methylation PC6 (partial r = âˆ’0.532, FDR = 5.44 Ã— 10â»â¹); RNA PC7 â€“ methylation PC4 remained significant (partial r = âˆ’0.367, FDR = 2.46 Ã— 10â»â´); PC6 ~2.7â€“2.9% variance.
- **Step 46 â€” Bootstrap robustness analysis:** 135 patients; 100 component pairs; 22 significant after adjustment; 1,000 iterations; 22/22 CI excluding zero; 22/22 direction preserved â‰¥95%; strongest RNA PC6 â€“ methylation PC6 (partial r = âˆ’0.532, 95% CI âˆ’0.638 to âˆ’0.397, direction 100%, FDR = 5.44 Ã— 10â»â¹).
- **Automated testing:** pytest implemented; **all nine tests passed** covering survival endpoint integrity, cytogenetic risk categories, adjusted gene-level Cox results, gene-level Kaplanâ€“Meier results, RNA-seq and methylation PCA cohort alignment, adjusted cross-omics correlations, bootstrap robustness, dashboard availability, and project configuration. **All 11 tests passed under Python 3.13.5.**
- **Interactive dashboard validation:** Streamlit dashboard launched; all six analytical sections rendered their visualizations (Project Overview, Survival Analysis, Gene Analysis, RNA-seq PCA, DNA Methylation, Multi-Omics Integration).
- Initial README, CITATION.cff, and MIT LICENSE files.

### In progress / not yet completed

- Step 47 â€” Shared componentâ€“survival association.
- Step 48 â€” Multi-omics visualization.
- Step 49 â€” Documentation and final report.

## 54. Current conclusion

The project has completed GDC metadata inventory, acquisition of all 151 selected RNA-seq files, structural validation of the RNA files, exploratory TPM filtering, successful sample-to-patient harmonization, clinical data structural and value QC, RNAâ€“clinical patient matching, preliminary matched-cohort survival endpoint QC, zero-day survival inspection, final OS endpoint construction, **Step 14 â€” survival descriptive analysis**, **Step 15 â€” overall Kaplanâ€“Meier**, **Step 16 â€” cytogenetic risk QC**, **Step 17 â€” Kaplanâ€“Meier and Log-rank by cytogenetic risk**, **Step 18 â€” univariate Cox PH**, **Step 19 â€” pairwise Log-rank with Holm correction**, **Step 20 â€” zero-time sensitivity analysis**, **Step 21 â€” age distribution QC**, **Step 22 â€” multivariate Cox PH (cytogenetic risk + age)**, **Step 23 â€” adjusted sensitivity analysis excluding zero times**, **Step 24 â€” age nonlinearity assessment**, **Step 25 â€” final PH assessment**, **Step 26 â€” RNAâ€“survival cohort harmonization**, **Step 27 â€” outcome-independent gene filtering**, **Step 28 â€” genome-wide univariate Cox score screening**, **Step 29 â€” top-50 gene Cox refitting**, **Step 30 â€” covariate-adjusted gene-level survival analysis**, **Step 31 â€” gene annotation**, **Step 32 â€” robustness assessment**, **Step 33 â€” Kaplanâ€“Meier analysis of 46 robust candidate genes**, **Steps 34-a to 34-h â€” DNA methylation inventory, file comparison, value/probe validation, aliquot verification, platform confirmation**, **Step 35 â€” HumanMethylation450 manifest construction**, **Step 36 â€” methylation 450K file download**, **Step 37 â€” initial methylation QC**, **Step 38 â€” probe-level missingness analysis**, **Step 39 â€” filtered methylation matrix construction**, **Step 40 â€” methylation PCA execution and clinical association analysis**, **Step 41 â€” adjusted regression models for PC1/PC2**, **Step 42 â€” integration preparation**, **Step 43 â€” RNA PCA on the 137-patient shared cohort**, **Step 44 â€” direct comparison of RNA and methylation components**, **Step 45 â€” confounding adjustment for age and cytogenetic risk**, **Step 46 â€” bootstrap robustness analysis**, **automated testing**, and **interactive dashboard validation**.

The validated RNA cohort contains **151 samples from 151 unique patients**, with no duplicate patient records. All 151 RNA patients have a corresponding clinical record (151 shared; 49 clinical-only).

In the final OS cohort (n=140, 92.7% of the matched cohort): **87 death events (62.1%)**, **53 censored (37.9%)**; survival time mean **577.14 days**, SD **603.39**, median **334.5**, Q1 **153**, Q3 **799.5**, min **0**, max **2,861**; **10 zero-time records** retained.

The overall Kaplanâ€“Meier analysis estimates **median OS of 577 days (18.96 months)**, with estimated survival probabilities of **77.96% at 6 months**, **55.63% at 12 months**, and **43.67% at 24 months** (exploratory; CI correction pending).

Cytogenetic risk data are available for **138 of 140 patients**. In the cytogenetic risk cohort (n=138; 85 deaths, 53 censored): Favorable 30 (10 death, 20 censored, 33.3%), Intermediate/Normal 77 (53 death, 24 censored, 68.8%), Poor 31 (22 death, 9 censored, 71.0%). Kaplanâ€“Meier median survival: Favorable NR, Intermediate/Normal **489 days (16.07 months)**, Poor **274 days (9.00 months)**. The overall Log-rank test is statistically significant (**p = 0.000543**; Chi-square 15.037; df 2).

The univariate Cox PH model (n=138, 85 death events, reference Favorable) shows: Intermediate/Normal **HR 2.93 (1.48â€“5.78, p = 0.001944)**; Poor **HR 4.13 (1.93â€“8.83, p = 0.000260)**; PH assumption not violated; C-index **0.6183**; partial AIC **712.08**.

Pairwise Log-rank with Holm correction shows the Favorable group differs significantly from both Intermediate/Normal (adjusted p = 0.001844) and Poor (adjusted p = 0.001104), while Intermediate/Normal vs Poor is not significant (adjusted p = 0.202011).

The zero-time sensitivity analysis shows the univariate findings are stable after removing the 10 zero-time records: Cox HRs remain significant (Intermediate/Normal HR 3.17, p = 0.001554; Poor HR 3.77, p = 0.001549), and the overall Log-rank remains significant (p = 0.001627; 128 patients, 76 deaths).

The **multivariate Cox PH model** (n=138, 85 deaths, reference Favorable, age per 10 years) shows: Intermediate/Normal **adjusted HR 2.60 (1.30â€“5.19, p = 0.006773)**; Poor **adjusted HR 3.00 (1.38â€“6.52, p = 0.005539)**; age **adjusted HR 1.44 per 10 years (1.23â€“1.69, p = 0.000004)**. The PH assumption was not violated at the 0.05 level (age p = 0.057656; Intermediate/Normal p = 0.212946; Poor p = 0.996644), though the age p-value is close to the threshold. C-index **0.7097**; partial AIC **690.83**.

The adjusted sensitivity analysis (n=128, 76 deaths, excluding zero-time records) shows consistent associations: Intermediate/Normal **adjusted HR 2.88 (1.40â€“5.94, p = 0.004195)**; Poor **adjusted HR 2.83 (1.23â€“6.53, p = 0.014629)**; age **adjusted HR 1.39 per 10 years (1.18â€“1.63, p = 0.000058)**. PH assumption not violated (age p = 0.2175; Intermediate/Normal p = 0.4446; Poor p = 0.9661). C-index **0.691**; partial AIC **610.43**.

The age nonlinearity assessment (n=138, 85 deaths) found **no statistically significant evidence of nonlinearity** (LR statistic 3.423, df 3, p = 0.331; linear model AIC 690.833 vs spline model AIC 693.410). The linear representation of age was retained as the more parsimonious choice.

The **final PH assessment** (n=138, 85 deaths; rank and KM transformations) found no significant PH violation; the age rank p-value was borderline (p = 0.0577; KM p = 0.0935), and after excluding zero-time records the age rank p-value was 0.2175. The adjusted Cox model was retained for exploratory analyses.

The **matched expressionâ€“survival cohort** contains **140 patients**, **60,660 genes**, **87 deaths**, and **53 censored observations**. Eleven RNA patients were excluded because they lacked an eligible finalized survival endpoint.

The **outcome-independent gene filter** reduced the gene set from **60,660** to **31,216 genes (51.46% retained)** while retaining all **140 patients** (TPM â‰¥ 1 in at least 14 of 140 patients; zero-variance genes removed; **57,447** genes had non-zero variance; final matrix **31,216 Ã— 140**; log2(TPM + 1) transformation).

The **genome-wide univariate Cox score screening** (31,216 genes, 140 patients, 87 deaths, 53 censored, 10 zero-time records retained; Breslow approximation; Benjaminiâ€“Hochberg correction) identified **874 genes (2.80%)** significantly associated with overall survival at **FDR < 0.05**, with a minimum nominal p-value of **2.30 Ã— 10â»â¹** and a minimum adjusted FDR of **7.2 Ã— 10â»âµ**.

The top **50 genes** by FDR were refitted with full univariate Cox models; all **50/50 models converged**. Leading results include ENSG00000125878.6 (HR **1.76**, 95% CI 1.46â€“2.14), ENSG00000159228.13 (HR **2.23**, 95% CI 1.70â€“2.94), and ENSG00000240436.1 (HR **0.54**, 95% CI 0.43â€“0.68).

The **covariate-adjusted gene-level survival analysis** (age + cytogenetic risk group) of the **50 top candidate genes** showed that **47/50 genes** remained statistically significant in the primary cohort (n = 138; 85 deaths) and **46/50** in the sensitivity cohort (n = 128; 76 deaths; excluding the 10 zero-day survival records), with **all 50 genes retaining the same direction of effect**. The median absolute HR difference between analyses was **0.0385**. Example gene: ENSG00000171794.4 HR **1.50** (95% CI **1.27â€“1.78**).

All **50/50 genes** were successfully annotated to gene symbols using GENCODE v36 (100% annotation rate; 60,616 reference genes). Top annotated genes include UTF1 (HR 1.50, FDR 0.000079), THEMIS3P (HR 1.56, FDR 0.000079), BATF (HR 1.83, FDR 0.000084), TAGLN2 (HR 1.74, FDR 0.000084), CENPC (HR 0.58, FDR 0.000110), CBR1 (HR 1.93, FDR 0.000116), SOCS1 (HR 1.71, FDR 0.000159), and CCND3 (HR 1.67, FDR 0.000529).

The robustness assessment identified **46/50 (92%)** stable candidates that were significant in both analyses with consistent direction.

The **Kaplanâ€“Meier analysis of the 46 robust candidate genes** (median-based High vs Low grouping; 130 patients after excluding zero-day survival observations; Benjaminiâ€“Hochberg correction) identified **43 genes (93.5%)** with significant survival differences between expression groups (**FDR < 0.05**). Three genes did **not** remain significant: **THEMIS3P** (FDR 0.0914), **MYOSLID** (FDR 0.0575), and **AC055876.4** (FDR 0.2254). Top genes include **PARP3** (log-rank p 1.98e-07, FDR 0.000009), **CLCN5** (8.46e-07, 0.000019), **RPL35AP14** (1.41e-06, 0.000022), **TCF15** (5.15e-06, 0.000049), **RHOBTB2** (5.92e-06, 0.000049), **CCND3** (8.38e-06, 0.000055), **UTF1** (3.21e-05, 0.000164), **CBR1** (6.25e-05, 0.000261), **BATF** (0.00221, 0.002762), and **CENPC** (0.01038, 0.011641).

The **DNA methylation dataset** includes **388 files** from **194 unique patients** (SeSAMe; Methylation Beta Value; Primary Blood Derived Cancer; file size range ~0.7â€“13.3 MB). For each patient, there are **exactly two methylation files**: one **Illumina HumanMethylation27** (small; 27,578 rows; ~0.73 MB) and one **Illumina HumanMethylation450** (large; 486,427 rows; ~12.59 MB), both from the **same aliquot** and processed with the **SeSAMe** workflow. They are **not duplicates**. The small file is likely a subset of the large file (25,978 shared probes; beta-value correlation ~0.990; median absolute difference ~0.0272). The **HumanMethylation450** files were selected for the primary methylation analysis; **27K data are retained in the inventory but excluded from the primary matrix**.

The **450K manifest** contains **137 patients** (97.9% of the 140-patient survival cohort); **three patients** lack eligible 450K data ([REDACTED_TCGA_ID], [REDACTED_TCGA_ID], [REDACTED_TCGA_ID]). A total of **137 HumanMethylation450 beta-value files** were successfully downloaded; all files passed **file-size and MD5 checksum validation**, yielding approximately **1.72 GB** of validated methylation data.

Initial methylation QC was completed for all **137 HumanMethylation450 samples**; **137/137 samples were accepted**. Each sample contained **482,421 CpG probes**, resulting in **66,091,677 CpG measurements** across the cohort. No duplicate CpG identifiers or beta values outside [0, 1] were detected. The mean missing-value rate across CpG probes was **13.82%** (sample range **13.28â€“19.27%**).

Probe-level missingness analysis identified substantial systematic missingness: **63,587 CpG probes (13.18%)** were missing across all 137 samples, **378,224 probes** had complete measurements, and **40,610 probes** were partially missing. A **5% maximum missingness threshold** was selected for the primary analysis, retaining **405,572 CpG probes (84.07%)**. No samples were excluded at this stage.

The filtered Illumina HumanMethylation450 beta-value matrix was successfully constructed for **137 patients**. The matrix contains **55,563,364 entries** (405,572 Ã— 137), of which **55,502,413 are observed** and **60,951 are missing** (~0.11% overall missingness). Beta values range from **0.00385 to 0.99641**, and the matrix is stored in **float32** format. The maximum sample-level missingness is approximately **4.27%**.

The methylation PCA was performed on **137 patients** with **405,572 CpG probes**; missing values (n = 60,951) were imputed using **probe-wise medians** exclusively for PCA; the primary matrix remains unchanged. The first two methylation PCs explain **25.54%** of the variance (PC1: 16.39%; PC2: 9.15%); the first ten PCs explain **47.87%**.

Clinical association analysis of the methylation-derived principal components (137 patients; 135 with cytogenetic risk classification) identified a significant relationship between **PC2 and age** (Spearman Ï = **0.373**, FDR = **2.9 Ã— 10â»âµ**). **PC2** was also associated with cytogenetic risk groups in the unadjusted Kruskalâ€“Wallis analysis (FDR = **0.022**). However, the overall association between PC2 and cytogenetic risk was **attenuated after adjustment for age** (p = **0.070**), suggesting **potential confounding by age**. In contrast, the adjusted model identified an overall association between **PC1 and cytogenetic risk** (p = **0.030**). **PC1** was also weakly correlated with overall survival time in the unadjusted analysis (Ï = **âˆ’0.201**, FDR = **0.037**), but this is an exploratory association and should not be interpreted as evidence of independent prognostic value. Neither PC1 nor PC2 differed significantly by vital status after multiple-testing correction. The PC2â€“age association persisted in the adjusted model (age coefficient **0.408**, p = **0.000977**).

The **RNA PCA** was performed on the same **137-patient cohort** as the methylation PCA; **31,216 filtered genes** were retained; **no zero-variance genes** were detected; gene-wise z-score standardization was applied. The first two principal components explained **15.03%** and **8.22%** of total variance, respectively, accounting for **23.25%** cumulatively. The first ten components explained **50.78%** of the total variance.

Cross-omics integration revealed significant correlations between RNA-seq and DNA methylation principal component scores across **137 matched patients**. Among **100 component pairs**, **28 Pearson** correlations and **27 Spearman** correlations remained significant after Benjaminiâ€“Hochberg correction (FDR < 0.05). The strongest association was observed between **RNA PC7 and methylation PC4** (Pearson r = **âˆ’0.617**, FDR = **9.84 Ã— 10â»Â¹â´**; Spearman Ï = **âˆ’0.600**, FDR = **9.78 Ã— 10â»Â¹Â³**). Other notable associations include RNA PC6 â€“ methylation PC6 (~âˆ’0.51), RNA PC9 â€“ methylation PC9 (~+0.45), and RNA PC4 â€“ methylation PC3 (~âˆ’0.44). These findings suggest **coordinated variation between the two molecular data layers**, although potential clinical and technical confounding factors require further investigation.

After adjustment for **age and cytogenetic risk group**, **22 of the 100** cross-omics component correlations remained significant (FDR < 0.05), compared with **28** significant associations in the unadjusted analysis. The strongest adjusted association was observed between **RNA PC6 and methylation PC6** (partial r = **âˆ’0.532**, FDR = **5.44 Ã— 10â»â¹**). The association between **RNA PC7 and methylation PC4** also remained significant after adjustment (partial r = **âˆ’0.367**, FDR = **2.46 Ã— 10â»â´**). These results support **coordinated variation between transcriptomic and methylation profiles beyond the effects of age and cytogenetic risk**, although residual confounding and technical effects cannot be excluded. The strongest raw association and the strongest adjusted association are **not necessarily the same**; **PC6 in both layers explains only about 2.7â€“2.9% of the variance**.

Bootstrap robustness analysis was performed using **1,000 resampling iterations** across **100 RNA-seq and DNA methylation principal component pairs** in **135 patients**, controlling for **age and cytogenetic risk group**. All **22** associations that remained significant after adjustment retained **confidence intervals excluding zero** and demonstrated **at least 95% directional consistency** across bootstrap iterations. The strongest association was observed between **RNA PC6 and methylation PC6** (partial r = **âˆ’0.532**, 95% bootstrap CI: **âˆ’0.638 to âˆ’0.397**; FDR = **5.44 Ã— 10â»â¹**; direction preservation **100%**). These results support the **internal robustness** of the identified cross-omics associations, although **independent external validation remains necessary**.

**Automated quality-control testing** was implemented using **pytest**. **All nine tests passed successfully**, covering survival endpoint integrity, cytogenetic risk categories, adjusted gene-level Cox results, gene-level Kaplanâ€“Meier results, RNA-seq and methylation PCA cohort alignment, adjusted cross-omics correlations, bootstrap robustness, dashboard availability, and project configuration. **All 11 tests passed successfully under Python 3.13.5.**

**Interactive Dashboard Validation:** Successfully launched the **Streamlit dashboard** and verified that all **six analytical sections** rendered their visualizations: Project Overview, Survival Analysis, Gene Analysis, RNA-seq PCA, DNA Methylation, and Multi-Omics Integration.

The next step is **Step 47 â€” shared componentâ€“survival association**, followed by **Step 48 â€” multi-omics visualization** and **Step 49 â€” documentation and final report**. No clinical conclusion is claimed at this stage.

---



