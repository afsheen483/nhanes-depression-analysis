# ============================================================
# FILE: block_analysis.R
# PROJECT: NHANES Survey-Weighted Analysis
# PURPOSE: Sequential Block Entry Analysis for Depression
#
# APPROACH:
#   Variables are entered in theoretically meaningful blocks
#   to quantify the incremental predictive contribution
#   of each group of variables beyond the previous block.
#
# BLOCKS:
#   Block 1:  Demographics only (Age, Sex, Race)
#   Block 2:  + Socioeconomic factors (Education, Income,
#               Marital Status, Household Size)
#   Block 3A: + Inflammatory biomarkers — WBC + NLR + BMI
#               + Hemoglobin + Platelet
#   Block 3B: + Inflammatory biomarkers — Individual cell types
#               (Neutrophil, Lymphocyte, Monocyte, Eosinophil)
#               + BMI + Hemoglobin + Platelet
#
# NOTE: Requires df_clean and nhanes_design from all_models.R
# ============================================================

library(survey)
library(pROC)
library(car)
library(tidyverse)


# ============================================================
# HELPER: Check VIF for Multicollinearity
# ============================================================

check_vif <- function(model, label) {
  v <- vif(model)
  if (is.matrix(v)) {
    vdf <- data.frame(
      Feature = rownames(v),
      VIF     = round(v[, 1], 3))
  } else {
    vdf <- data.frame(
      Feature = names(v),
      VIF     = round(v, 3))
  }
  vdf <- vdf %>% arrange(desc(VIF))
  cat("\n--- VIF:", label, "---\n")
  print(vdf)
  return(vdf)
}


# ============================================================
# HELPER: Calculate AUC with 95% CI
# ============================================================

calc_auc <- function(model, data, outcome_var,
                     model_vars, label) {
  complete_idx <- complete.cases(data[, model_vars])
  preds        <- as.numeric(predict(model, type = "response"))
  roc_obj      <- roc(data[[outcome_var]][complete_idx],
                      preds, ci = TRUE, quiet = TRUE)
  cat("\nAUC (", label, "):",
      round(auc(roc_obj), 3),
      "| 95% CI:",
      round(roc_obj$ci[1], 3), "-",
      round(roc_obj$ci[3], 3), "\n")
  return(roc_obj)
}


# ============================================================
# VARIABLE LISTS PER BLOCK
# ============================================================

vars_block1 <- c("age", "sex_label", "race_label")

vars_block2 <- c("age", "sex_label", "race_label",
                 "education_collapsed", "income_ratio",
                 "marital_collapsed", "household_size")

vars_block3A <- c("age", "sex_label", "race_label",
                  "education_collapsed", "income_ratio",
                  "marital_collapsed", "household_size",
                  "wbc", "nlr",
                  "bmi", "hemoglobin", "platelet")

vars_block3B <- c("age", "sex_label", "race_label",
                  "education_collapsed", "income_ratio",
                  "marital_collapsed", "household_size",
                  "neutrophil", "lymphocyte",
                  "monocyte", "eosinophil",
                  "bmi", "hemoglobin", "platelet")

outcome <- "depression_label"


# ============================================================
# BLOCK 1: Demographics Only
# ------------------------------------------------------------
# Baseline model with age, sex, and race/ethnicity
# Establishes how much demographic factors alone predict
# depression before any socioeconomic or biomarker variables
# ============================================================

cat("\n\n========== BLOCK 1: Demographics ==========\n")

block1 <- svyglm(
  depression_label ~ age + sex_label + race_label,
  design = nhanes_design,
  family = quasibinomial()
)
summary(block1)
check_vif(block1, "Block 1")
auc_b1 <- calc_auc(block1, df_clean, outcome,
                   c(outcome, vars_block1), "Block 1")


# ============================================================
# BLOCK 2: + Socioeconomic Variables
# ------------------------------------------------------------
# Adds education, income-to-poverty ratio, marital status,
# and household size to the demographic base model
# Wald F-test assesses whether this block significantly
# improves model fit beyond Block 1
# ============================================================

cat("\n\n========== BLOCK 2: + Socioeconomic ==========\n")

block2 <- svyglm(
  depression_label ~
    age + sex_label + race_label +
    education_collapsed + income_ratio +
    marital_collapsed + household_size,
  design = nhanes_design,
  family = quasibinomial()
)
summary(block2)
check_vif(block2, "Block 2")
auc_b2 <- calc_auc(block2, df_clean, outcome,
                   c(outcome, vars_block2), "Block 2")

cat("\n--- Wald F-test: Block 2 variables (vs Block 1) ---\n")
print(regTermTest(block2,
                  ~ education_collapsed + income_ratio +
                    marital_collapsed + household_size))


# ============================================================
# BLOCK 3A: + WBC, NLR, and Other Biomarkers
# ------------------------------------------------------------
# Adds composite inflammatory markers (WBC, NLR) along with
# BMI, hemoglobin, and platelet count
# Tests whether inflammatory biomarkers contribute predictive
# value beyond sociodemographic factors
# ============================================================

cat("\n\n========== BLOCK 3A: + WBC + NLR ==========\n")

block3A <- svyglm(
  depression_label ~
    age + sex_label + race_label +
    education_collapsed + income_ratio +
    marital_collapsed + household_size +
    wbc + nlr +
    bmi + hemoglobin + platelet,
  design = nhanes_design,
  family = quasibinomial()
)
summary(block3A)
check_vif(block3A, "Block 3A")
auc_b3A <- calc_auc(block3A, df_clean, outcome,
                    c(outcome, vars_block3A), "Block 3A")

cat("\n--- Wald F-test: Block 3A variables (vs Block 2) ---\n")
print(regTermTest(block3A,
                  ~ wbc + nlr + bmi + hemoglobin + platelet))


# ============================================================
# BLOCK 3B: + Individual Cell Types and Other Biomarkers
# ------------------------------------------------------------
# Adds individual white blood cell types (neutrophil,
# lymphocyte, monocyte, eosinophil) instead of WBC/NLR
# Provides more mechanistic specificity than composite markers
# WBC and NLR are excluded to avoid internal collinearity
# ============================================================

cat("\n\n========== BLOCK 3B: + Individual Cells ==========\n")

block3B <- svyglm(
  depression_label ~
    age + sex_label + race_label +
    education_collapsed + income_ratio +
    marital_collapsed + household_size +
    neutrophil + lymphocyte + monocyte + eosinophil +
    bmi + hemoglobin + platelet,
  design = nhanes_design,
  family = quasibinomial()
)
summary(block3B)
check_vif(block3B, "Block 3B")
auc_b3B <- calc_auc(block3B, df_clean, outcome,
                    c(outcome, vars_block3B), "Block 3B")

cat("\n--- Wald F-test: Block 3B variables (vs Block 2) ---\n")
print(regTermTest(block3B,
                  ~ neutrophil + lymphocyte + monocyte +
                    eosinophil + bmi + hemoglobin + platelet))


# ============================================================
# AUC AND DELTA AUC SUMMARY
# ------------------------------------------------------------
# Delta AUC quantifies the incremental improvement in
# predictive accuracy for each block added to the model
# ============================================================

cat("\n\n========== AUC COMPARISON SUMMARY ==========\n")
cat(sprintf(
  "Block 1  (Demographics):           AUC = %.3f (%.3f-%.3f)\n",
  auc(auc_b1), auc_b1$ci[1], auc_b1$ci[3]))
cat(sprintf(
  "Block 2  (+ Socioeconomic):        AUC = %.3f (%.3f-%.3f)\n",
  auc(auc_b2), auc_b2$ci[1], auc_b2$ci[3]))
cat(sprintf(
  "Block 3A (+ WBC + NLR):            AUC = %.3f (%.3f-%.3f)\n",
  auc(auc_b3A), auc_b3A$ci[1], auc_b3A$ci[3]))
cat(sprintf(
  "Block 3B (+ Individual Cells):     AUC = %.3f (%.3f-%.3f)\n",
  auc(auc_b3B), auc_b3B$ci[1], auc_b3B$ci[3]))

cat("\n--- Delta AUC ---\n")
cat(sprintf(
  "Block 1 -> Block 2  (Socioeconomic added):   ΔAUC = +%.3f\n",
  auc(auc_b2) - auc(auc_b1)))
cat(sprintf(
  "Block 2 -> Block 3A (WBC + NLR added):       ΔAUC = +%.3f\n",
  auc(auc_b3A) - auc(auc_b2)))
cat(sprintf(
  "Block 2 -> Block 3B (Ind. Cells added):      ΔAUC = +%.3f\n",
  auc(auc_b3B) - auc(auc_b2)))

cat("\n Block Analysis Complete!\n")
