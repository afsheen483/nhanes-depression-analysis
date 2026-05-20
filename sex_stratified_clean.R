# ============================================================
# FILE: sex_stratified_analysis.R
# PROJECT: NHANES Survey-Weighted Analysis
# PURPOSE: Sex-Stratified Models for Depression and Suicidality
#
# MOTIVATION:
#   Blood marker associations may differ between males and
#   females due to physiological differences (e.g., hemoglobin
#   reference ranges, hormonal effects on inflammation).
#   Running separate models for each sex reveals whether
#   findings are driven by one group or are consistent
#   across both.
#
# MODELS RUN:
#   Depression  — Male,   WBC + NLR       (Model A)
#   Depression  — Male,   Individual Cells (Model B)
#   Depression  — Female, WBC + NLR       (Model A)
#   Depression  — Female, Individual Cells (Model B)
#   Suicidality — Male,   Individual Cells (Model B)
#   Suicidality — Female, Individual Cells (Model B)
#
# KEY FINDING:
#   Hemoglobin showed opposite directions in males vs females:
#   Males:   OR = 0.920 (protective, p = 0.042)
#   Females: OR = 1.113 (risk factor, p = 0.003)
#   This sex-specific reversal may reflect physiological
#   differences in hemoglobin metabolism and anemia subtypes.
#
# TECHNICAL NOTE:
#   When subsetting NHANES data by sex, some strata may contain
#   only one PSU, causing variance estimation errors.
#   Fix: options(survey.lonely.psu = "adjust") — this is the
#   standard NHANES-recommended approach for subgroup analyses.
#
# NOTE: Requires df_clean from all_models.R
# ============================================================

library(survey)
library(pROC)
library(car)
library(tidyverse)


# ============================================================
# CRITICAL: Set Lonely PSU Option
# ------------------------------------------------------------
# When subsetting by sex, some strata lose one of their PSUs.
# The "adjust" option centers the single-PSU stratum at the
# grand mean, which is the standard NHANES recommended fix.
# ============================================================

options(survey.lonely.psu = "adjust")
cat("survey.lonely.psu set to 'adjust'\n")


# ============================================================
# STEP 1: Create Complete Case Dataset and Sex Subsets
# ------------------------------------------------------------
# Filter to rows with no missing values across all variables
# needed for either Model A or Model B.
# This prevents length mismatches in AUC calculation.
# ============================================================

complete_vars <- c(
  "depression_label", "age", "sex_label", "race_label",
  "education_collapsed", "income_ratio", "marital_collapsed",
  "household_size", "wbc", "nlr",
  "neutrophil", "lymphocyte", "monocyte", "eosinophil",
  "bmi", "hemoglobin", "platelet",
  "SDMVPSU", "SDMVSTRA", "weight_adj"
)

df_complete <- df_clean %>%
  filter(!is.na(depression_label)) %>%
  filter(if_all(all_of(complete_vars), ~ !is.na(.)))

df_male   <- df_complete %>% filter(sex_label == "Male")
df_female <- df_complete %>% filter(sex_label == "Female")

cat("\n=== Sample Sizes ===\n")
cat("Total complete cases:", nrow(df_complete), "\n")
cat("Males:   ", nrow(df_male),
    "| Depressed:", sum(df_male$depression_label == 1), "\n")
cat("Females: ", nrow(df_female),
    "| Depressed:", sum(df_female$depression_label == 1), "\n")


# ============================================================
# STEP 2: Create Sex-Specific Survey Design Objects
# ------------------------------------------------------------
# Separate survey designs are required for male and female
# subsets because each subset has its own PSU/strata structure
# ============================================================

design_male <- svydesign(
  id      = ~SDMVPSU,
  strata  = ~SDMVSTRA,
  weights = ~weight_adj,
  data    = df_male,
  nest    = TRUE
)

design_female <- svydesign(
  id      = ~SDMVPSU,
  strata  = ~SDMVSTRA,
  weights = ~weight_adj,
  data    = df_female,
  nest    = TRUE
)

cat("Survey designs created for male and female subsets.\n")


# ============================================================
# HELPER: Calculate AUC with 95% CI
# ============================================================

get_auc <- function(model, outcome_vec) {
  pred    <- predict(model, type = "response")
  roc_obj <- pROC::roc(outcome_vec,
                        as.numeric(pred),
                        quiet = TRUE)
  auc_val <- pROC::auc(roc_obj)
  ci_val  <- pROC::ci.auc(roc_obj)
  list(
    auc = round(as.numeric(auc_val), 3),
    lo  = round(ci_val[1], 3),
    hi  = round(ci_val[3], 3)
  )
}


# ============================================================
# HELPER: Extract OR Table and Save to CSV
# ============================================================

save_OR <- function(model, filename) {
  coefs <- summary(model)$coefficients
  ci    <- confint(model)
  df_or <- data.frame(
    Variable = rownames(coefs),
    OR       = round(exp(coefs[, 1]), 3),
    CI_Lower = round(exp(ci[, 1]), 3),
    CI_Upper = round(exp(ci[, 2]), 3),
    P_Value  = round(coefs[, 4], 4)
  ) %>% filter(Variable != "(Intercept)")
  write.csv(df_or, filename, row.names = FALSE)
  cat("Saved:", filename, "\n")
  return(df_or)
}


# ============================================================
# STEP 3: Depression Models — Males
# ------------------------------------------------------------
# Sex is excluded from the model formula because the
# dataset is already restricted to males only
# ============================================================

cat("\n========================================\n")
cat("DEPRESSION — MALE MODELS\n")
cat("========================================\n")

# Model A: WBC + NLR
cat("\n--- Male Model A: WBC + NLR ---\n")
male_dep_A <- svyglm(
  depression_label ~
    age + race_label +
    education_collapsed + income_ratio +
    marital_collapsed + household_size +
    wbc + nlr + bmi + hemoglobin + platelet,
  design = design_male,
  family = quasibinomial()
)
auc_male_A <- get_auc(male_dep_A, df_male$depression_label)
cat("AUC:", auc_male_A$auc,
    "(", auc_male_A$lo, "-", auc_male_A$hi, ")\n")
cat("VIF:\n")
print(round(car::vif(male_dep_A), 2))
save_OR(male_dep_A,
        "D:/GA & thesis/OR_Depression_Male_ModelA.csv")

# Model B: Individual Cell Types
cat("\n--- Male Model B: Individual Cells ---\n")
male_dep_B <- svyglm(
  depression_label ~
    age + race_label +
    education_collapsed + income_ratio +
    marital_collapsed + household_size +
    neutrophil + lymphocyte + monocyte + eosinophil +
    bmi + hemoglobin + platelet,
  design = design_male,
  family = quasibinomial()
)
auc_male_B <- get_auc(male_dep_B, df_male$depression_label)
cat("AUC:", auc_male_B$auc,
    "(", auc_male_B$lo, "-", auc_male_B$hi, ")\n")
save_OR(male_dep_B,
        "D:/GA & thesis/OR_Depression_Male_ModelB.csv")


# ============================================================
# STEP 4: Depression Models — Females
# ============================================================

cat("\n========================================\n")
cat("DEPRESSION — FEMALE MODELS\n")
cat("========================================\n")

# Model A: WBC + NLR
cat("\n--- Female Model A: WBC + NLR ---\n")
female_dep_A <- svyglm(
  depression_label ~
    age + race_label +
    education_collapsed + income_ratio +
    marital_collapsed + household_size +
    wbc + nlr + bmi + hemoglobin + platelet,
  design = design_female,
  family = quasibinomial()
)
auc_female_A <- get_auc(female_dep_A, df_female$depression_label)
cat("AUC:", auc_female_A$auc,
    "(", auc_female_A$lo, "-", auc_female_A$hi, ")\n")
cat("VIF:\n")
print(round(car::vif(female_dep_A), 2))
save_OR(female_dep_A,
        "D:/GA & thesis/OR_Depression_Female_ModelA.csv")

# Model B: Individual Cell Types
cat("\n--- Female Model B: Individual Cells ---\n")
female_dep_B <- svyglm(
  depression_label ~
    age + race_label +
    education_collapsed + income_ratio +
    marital_collapsed + household_size +
    neutrophil + lymphocyte + monocyte + eosinophil +
    bmi + hemoglobin + platelet,
  design = design_female,
  family = quasibinomial()
)
auc_female_B <- get_auc(female_dep_B, df_female$depression_label)
cat("AUC:", auc_female_B$auc,
    "(", auc_female_B$lo, "-", auc_female_B$hi, ")\n")
save_OR(female_dep_B,
        "D:/GA & thesis/OR_Depression_Female_ModelB.csv")


# ============================================================
# STEP 5: Suicidality Models — Sex Stratified
# ------------------------------------------------------------
# Restricted to depressed individuals only.
# Suicidal ideation defined as PHQ-9 Question 9 > 0.
# Complete cases filter applied to prevent AUC length mismatch.
# ============================================================

cat("\n========================================\n")
cat("SUICIDALITY — SEX-STRATIFIED MODELS\n")
cat("========================================\n")

sui_vars <- c(
  "suicide_q9", "age", "race_label",
  "education_collapsed", "income_ratio",
  "marital_collapsed", "household_size",
  "neutrophil", "lymphocyte", "monocyte", "eosinophil",
  "bmi", "hemoglobin", "platelet",
  "SDMVPSU", "SDMVSTRA", "WTMEC2YR"
)

# Male suicidality subset
df_sui_male <- df_clean %>%
  filter(depression_label == 1,
         sex_label == "Male") %>%
  mutate(suicidal = ifelse(suicide_q9 > 0, 1, 0)) %>%
  filter(!is.na(suicidal)) %>%
  filter(if_all(all_of(sui_vars), ~ !is.na(.)))

# Female suicidality subset
df_sui_female <- df_clean %>%
  filter(depression_label == 1,
         sex_label == "Female") %>%
  mutate(suicidal = ifelse(suicide_q9 > 0, 1, 0)) %>%
  filter(!is.na(suicidal)) %>%
  filter(if_all(all_of(sui_vars), ~ !is.na(.)))

cat("Male suicidal subset:\n")
cat("  Total:", nrow(df_sui_male),
    "| Suicidal:", sum(df_sui_male$suicidal == 1), "\n")
cat("Female suicidal subset:\n")
cat("  Total:", nrow(df_sui_female),
    "| Suicidal:", sum(df_sui_female$suicidal == 1), "\n")

# Survey designs for suicidality subsets
design_sui_male <- svydesign(
  ids     = ~SDMVPSU,
  strata  = ~SDMVSTRA,
  weights = ~WTMEC2YR,
  nest    = TRUE,
  data    = df_sui_male
)

design_sui_female <- svydesign(
  ids     = ~SDMVPSU,
  strata  = ~SDMVSTRA,
  weights = ~WTMEC2YR,
  nest    = TRUE,
  data    = df_sui_female
)

# Male Suicidality — Individual Cells
cat("\n--- Male Suicidality: Individual Cells ---\n")
male_sui_B <- svyglm(
  suicidal ~
    age + race_label +
    education_collapsed + income_ratio +
    marital_collapsed + household_size +
    neutrophil + lymphocyte + monocyte + eosinophil +
    bmi + hemoglobin + platelet,
  design = design_sui_male,
  family = quasibinomial()
)
auc_sui_male <- get_auc(male_sui_B, df_sui_male$suicidal)
cat("AUC:", auc_sui_male$auc,
    "(", auc_sui_male$lo, "-", auc_sui_male$hi, ")\n")
save_OR(male_sui_B,
        "D:/GA & thesis/OR_Suicidality_Male_ModelB.csv")

# Female Suicidality — Individual Cells
cat("\n--- Female Suicidality: Individual Cells ---\n")
female_sui_B <- svyglm(
  suicidal ~
    age + race_label +
    education_collapsed + income_ratio +
    marital_collapsed + household_size +
    neutrophil + lymphocyte + monocyte + eosinophil +
    bmi + hemoglobin + platelet,
  design = design_sui_female,
  family = quasibinomial()
)
auc_sui_female <- get_auc(female_sui_B, df_sui_female$suicidal)
cat("AUC:", auc_sui_female$auc,
    "(", auc_sui_female$lo, "-", auc_sui_female$hi, ")\n")
save_OR(female_sui_B,
        "D:/GA & thesis/OR_Suicidality_Female_ModelB.csv")


# ============================================================
# STEP 6: AUC Summary Table
# ============================================================

cat("\n")
cat("============================================================\n")
cat("SEX-STRATIFIED ANALYSIS — AUC SUMMARY\n")
cat("============================================================\n")
cat(sprintf("%-40s %6s  %13s\n", "Model", "AUC", "95% CI"))
cat(rep("-", 63), "\n", sep = "")

cat("\n--- DEPRESSION ---\n")
cat(sprintf("%-40s %6.3f  (%5.3f-%5.3f)\n",
            "Male   — WBC + NLR",
            auc_male_A$auc,
            auc_male_A$lo, auc_male_A$hi))
cat(sprintf("%-40s %6.3f  (%5.3f-%5.3f)\n",
            "Male   — Individual Cells",
            auc_male_B$auc,
            auc_male_B$lo, auc_male_B$hi))
cat(sprintf("%-40s %6.3f  (%5.3f-%5.3f)\n",
            "Female — WBC + NLR",
            auc_female_A$auc,
            auc_female_A$lo, auc_female_A$hi))
cat(sprintf("%-40s %6.3f  (%5.3f-%5.3f)\n",
            "Female — Individual Cells",
            auc_female_B$auc,
            auc_female_B$lo, auc_female_B$hi))

cat("\n--- SUICIDALITY ---\n")
cat(sprintf("%-40s %6.3f  (%5.3f-%5.3f)\n",
            "Male   — Individual Cells",
            auc_sui_male$auc,
            auc_sui_male$lo, auc_sui_male$hi))
cat(sprintf("%-40s %6.3f  (%5.3f-%5.3f)\n",
            "Female — Individual Cells",
            auc_sui_female$auc,
            auc_sui_female$lo, auc_sui_female$hi))

cat(rep("=", 63), "\n", sep = "")
cat("\n Sex-Stratified Analysis Complete!\n")
cat("Output files saved in D:/GA & thesis/\n")
