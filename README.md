# Inflammatory and Socioeconomic Predictors of Depression and Suicidal Ideation: NHANES 2005–2023

**Authors:** Afsheen Afsheen, Tejaswi Manchikanti, Meiling Zhou, Kevin A. Maupin  
**Institution:** Grand Valley State University (GVSU)  
**Target Journal:** Journal of Affective Disorders  

---

## Overview

This repository contains all R analysis code used in the manuscript:

> *"Inflammatory and Socioeconomic Contributions to Depression and Suicidal Ideation: NHANES 2005–2023"*

We examined whether inflammatory blood markers (neutrophil count, hemoglobin, composite indices) predict depression and suicidal ideation in a nationally representative U.S. sample, and how much they add beyond socioeconomic predictors.

---

## Data Source

Data come from the **National Health and Nutrition Examination Survey (NHANES)**, a continuous CDC program producing nationally representative health estimates.

- **Cycles used:** 2005–2006 through 2021–2023 (9 consecutive two-year cycles)
- **Total participants:** 49,990
- **Depressed individuals:** 4,658 (9.3%)
- **Data access:** Publicly available at https://wwwn.cdc.gov/nchs/nhanes/

---

## Repository Structure

```
├── all_models_clean.R                    # Main logistic regression models (A, B, C, D)
├── block_analysis_clean.R                # Sequential block entry AUC analysis
├── forest_plots_clean.R                  # Forest plots for depression and suicidality
├── descriptive_tables_clean.R            # Descriptive Tables 1 and 2
├── sex_stratified_clean_FDR.R            # Sex-stratified models with BH FDR correction
├── suicidality_composite_markers_clean.R # Composite inflammatory marker models
└── README.md                             # This file
```

---

## File Descriptions

### `all_models_clean.R`
Runs the four main survey-weighted logistic regression models:
- **Model A:** Demographics + socioeconomic + WBC and NLR
- **Model B:** Demographics + socioeconomic + individual cell differentials
- **Model C:** Demographics + socioeconomic + composite markers (SII, SIRI, NLR, PLR, MLR)
- **Model D:** Suicidality model (depressed subset only)

### `block_analysis_clean.R`
Sequential block entry analysis quantifying incremental AUC improvement:
- Block 1: Demographics alone
- Block 2: + Socioeconomic variables
- Block 3A: + WBC and NLR
- Block 3B: + Individual cell differentials

### `forest_plots_clean.R`
Generates all three forest plots:
- Figure 1: Depression predictors (Model B)
- Figure 2: Suicidality predictors (Model D)
- Supplementary Figure S1: Model A (WBC + NLR specification)

### `descriptive_tables_clean.R`
Produces weighted descriptive statistics:
- Table 1: Sample characteristics by depression status
- Table 2: Sample characteristics by suicidal ideation status (depressed subset)

### `sex_stratified_clean_FDR.R`
Sex-stratified logistic regression models with Benjamini-Hochberg (BH) False Discovery Rate (FDR) correction applied to all biomarker p-values within each sex × outcome stratum.

### `suicidality_composite_markers_clean.R`
Evaluates composite inflammatory indices (SII, SIRI, NLR, PLR, MLR) as predictors of suicidal ideation within the depressed subset.

---

## Requirements

### R Version
R 4.6.0 or later

### Required Packages
```r
install.packages(c(
  "survey",      # Survey-weighted analysis
  "pROC",        # AUC calculation
  "ggplot2",     # Forest plots
  "dplyr",       # Data manipulation
  "tidyr",       # Data reshaping
  "haven",       # Reading SAS/SPSS files
  "nhanesA"      # NHANES data download (optional)
))
```

---

## How to Reproduce

1. Download NHANES data from https://wwwn.cdc.gov/nchs/nhanes/ for cycles 2005–2023
2. Place raw SAS transport (.xpt) files in your working directory
3. Run scripts in this order:
   ```
   1. descriptive_tables_clean.R
   2. all_models_clean.R
   3. block_analysis_clean.R
   4. sex_stratified_clean_FDR.R
   5. suicidality_composite_markers_clean.R
   6. forest_plots_clean.R
   ```

---

## Key Findings

- Socioeconomic variables (income, education, marital status) were the strongest predictors of depression (ΔAUC = +0.123)
- Inflammatory biomarkers added a smaller but significant increment (ΔAUC = +0.008)
- Neutrophil count was the only blood cell differential independently associated with depression (OR = 1.08)
- Sex-stratified analyses revealed differences in the direction of the hemoglobin association after FDR correction
- No inflammatory or socioeconomic marker reliably predicted suicidal ideation within the depressed subset

---

## Ethics

This project was determined to not constitute human subjects research by the Grand Valley State University (GVSU) Office of Research Compliance and Integrity (Study No. 26-097-H, October 29, 2025). All analyses used publicly available, de-identified NHANES data in accordance with NCHS data use guidelines.

---

## Contact

For questions about the code or analysis, please contact the corresponding author.
