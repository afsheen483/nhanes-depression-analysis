# ============================================================
# FILE: block_analysis_clean.R
# PROJECT: NHANES Survey-Weighted Analysis
# PURPOSE: Sequential Block Entry Analysis for Depression
#
# APPROACH:
#   Variables are entered in theoretically meaningful blocks
#   to quantify the incremental predictive contribution
#   of each group of variables beyond the previous block.
#
#   ALL blocks (including the reversed-order blocks) are fit
#   on the SAME complete-case sample (participants with no
#   missing values on any Block 3A or Block 3B variable), so
#   that Delta AUC reflects the added variables only and not
#   a change in the analytic sample.
#
# BLOCKS:
#   Block 1:  Demographics only (Age, Sex, Race)
#   Block 2:  + Socioeconomic factors (Education, Income,
#               Marital Status, Household Size)
#   Block 3A: + WBC + NLR + BMI + Hemoglobin + Platelet
#   Block 3B: + Individual cell types (Neutrophil, Lymphocyte,
#               Monocyte, Eosinophil) + BMI + Hemoglobin + Platelet
#
# NOTE: Requires df_clean and nhanes_design from all_models_clean.R
#       (run all_models_clean.R first, in the same R session)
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
  y       <- data[[outcome_var]][complete_idx]
  p       <- preds
  roc_obj <- pROC::roc(y, p, ci = TRUE, quiet = TRUE)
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
# SAME COMPLETE-CASE SAMPLE FOR ALL BLOCKS
# ------------------------------------------------------------
# nhanes_design_cc : survey design restricted (domain subset)
#                    to the complete-case sample
# df_cc            : matching data frame, same rows, same order
# ============================================================

cc_block <- complete.cases(df_clean[, unique(c(outcome, vars_block3A, vars_block3B))])
nhanes_design_cc <- subset(nhanes_design, cc_block)
df_cc <- df_clean[cc_block, ]

cat("Block analysis sample N:", nrow(df_cc),
    "| Depressed:", sum(df_cc$depression_label), "\n")


# ============================================================
# BLOCK 1: Demographics Only
# ============================================================

cat("\n\n========== BLOCK 1: Demographics ==========\n")

block1 <- svyglm(
  depression_label ~ age + sex_label + race_label,
  design = nhanes_design_cc,
  family = quasibinomial()
)
summary(block1)
check_vif(block1, "Block 1")
auc_b1 <- calc_auc(block1, df_cc, outcome,
                   c(outcome, vars_block1), "Block 1")


# ============================================================
# BLOCK 2: + Socioeconomic Variables
# ============================================================

cat("\n\n========== BLOCK 2: + Socioeconomic ==========\n")

block2 <- svyglm(
  depression_label ~
    age + sex_label + race_label +
    education_collapsed + income_ratio +
    marital_collapsed + household_size,
  design = nhanes_design_cc,
  family = quasibinomial()
)
summary(block2)
check_vif(block2, "Block 2")
auc_b2 <- calc_auc(block2, df_cc, outcome,
                   c(outcome, vars_block2), "Block 2")

cat("\n--- Wald F-test: Block 2 variables (vs Block 1) ---\n")
print(regTermTest(block2,
                  ~ education_collapsed + income_ratio +
                    marital_collapsed + household_size))


# ============================================================
# BLOCK 3A: + WBC, NLR, and Other Biomarkers
# ============================================================

cat("\n\n========== BLOCK 3A: + WBC + NLR ==========\n")

block3A <- svyglm(
  depression_label ~
    age + sex_label + race_label +
    education_collapsed + income_ratio +
    marital_collapsed + household_size +
    wbc + nlr +
    bmi + hemoglobin + platelet,
  design = nhanes_design_cc,
  family = quasibinomial()
)
summary(block3A)
check_vif(block3A, "Block 3A")
auc_b3A <- calc_auc(block3A, df_cc, outcome,
                    c(outcome, vars_block3A), "Block 3A")

cat("\n--- Wald F-test: Block 3A variables (vs Block 2) ---\n")
print(regTermTest(block3A,
                  ~ wbc + nlr + bmi + hemoglobin + platelet))


# ============================================================
# BLOCK 3B: + Individual Cell Types and Other Biomarkers
# ============================================================

cat("\n\n========== BLOCK 3B: + Individual Cells ==========\n")

block3B <- svyglm(
  depression_label ~
    age + sex_label + race_label +
    education_collapsed + income_ratio +
    marital_collapsed + household_size +
    neutrophil + lymphocyte + monocyte + eosinophil +
    bmi + hemoglobin + platelet,
  design = nhanes_design_cc,
  family = quasibinomial()
)
summary(block3B)
check_vif(block3B, "Block 3B")
auc_b3B <- calc_auc(block3B, df_cc, outcome,
                    c(outcome, vars_block3B), "Block 3B")

cat("\n--- Wald F-test: Block 3B variables (vs Block 2) ---\n")
print(regTermTest(block3B,
                  ~ neutrophil + lymphocyte + monocyte +
                    eosinophil + bmi + hemoglobin + platelet))


# ============================================================
# AUC AND DELTA AUC SUMMARY
# ============================================================

cat("\n\n========== AUC COMPARISON SUMMARY ==========\n")
cat("Sample (all blocks): N =", nrow(df_cc),
    "| Depressed =", sum(df_cc$depression_label), "\n\n")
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
  "Block 1 -> Block 2  (Socioeconomic added):   DeltaAUC = +%.3f\n",
  auc(auc_b2) - auc(auc_b1)))
cat(sprintf(
  "Block 2 -> Block 3A (WBC + NLR added):       DeltaAUC = +%.3f\n",
  auc(auc_b3A) - auc(auc_b2)))
cat(sprintf(
  "Block 2 -> Block 3B (Ind. Cells added):      DeltaAUC = +%.3f\n",
  auc(auc_b3B) - auc(auc_b2)))

cat("\n Block Analysis Complete!\n")


# ============================================================
# REVERSED ORDER ANALYSIS — MODEL B (Individual Cells)
# Demographics -> Blood Markers -> SES
# ============================================================

cat("\n\n========== REVERSED ORDER ANALYSIS ==========\n")
cat("Order: Demographics -> Blood Markers -> SES\n")

blockR2 <- svyglm(
  depression_label ~
    age + sex_label + race_label +
    neutrophil + lymphocyte +
    monocyte + eosinophil +
    bmi + hemoglobin + platelet,
  design = nhanes_design_cc,
  family = quasibinomial()
)

vars_blockR2 <- c("age", "sex_label", "race_label",
                  "neutrophil", "lymphocyte",
                  "monocyte", "eosinophil",
                  "bmi", "hemoglobin", "platelet")

auc_bR2 <- calc_auc(blockR2, df_cc, outcome,
                    c(outcome, vars_blockR2),
                    "Reversed Block 2 (Blood only)")

cat("\n--- Wald F-test: Blood markers alone ---\n")
print(regTermTest(blockR2,
                  ~ neutrophil + lymphocyte +
                    monocyte + eosinophil +
                    bmi + hemoglobin + platelet))

blockR3 <- svyglm(
  depression_label ~
    age + sex_label + race_label +
    neutrophil + lymphocyte +
    monocyte + eosinophil +
    bmi + hemoglobin + platelet +
    education_collapsed + income_ratio +
    marital_collapsed + household_size,
  design = nhanes_design_cc,
  family = quasibinomial()
)

vars_blockR3 <- c("age", "sex_label", "race_label",
                  "neutrophil", "lymphocyte",
                  "monocyte", "eosinophil",
                  "bmi", "hemoglobin", "platelet",
                  "education_collapsed", "income_ratio",
                  "marital_collapsed", "household_size")

auc_bR3 <- calc_auc(blockR3, df_cc, outcome,
                    c(outcome, vars_blockR3),
                    "Reversed Block 3 (+ SES)")

cat("\n--- Wald F-test: SES after blood markers ---\n")
print(regTermTest(blockR3,
                  ~ education_collapsed + income_ratio +
                    marital_collapsed + household_size))


# ============================================================
# REVERSED ORDER ANALYSIS — MODEL A (WBC + NLR)
# Demographics -> Blood Markers (WBC+NLR) -> SES
# ============================================================

cat("\n\n========== REVERSED ORDER ANALYSIS — MODEL A (WBC+NLR) ==========\n")
cat("Order: Demographics -> Blood Markers (WBC+NLR) -> SES\n")

blockRA2 <- svyglm(
  depression_label ~
    age + sex_label + race_label +
    wbc + nlr +
    bmi + hemoglobin + platelet,
  design = nhanes_design_cc,
  family = quasibinomial()
)

vars_blockRA2 <- c("age", "sex_label", "race_label",
                   "wbc", "nlr",
                   "bmi", "hemoglobin", "platelet")

auc_bRA2 <- calc_auc(blockRA2, df_cc, outcome,
                     c(outcome, vars_blockRA2),
                     "Reversed Block 2 - Model A (WBC+NLR only)")

print(regTermTest(blockRA2,
                  ~ wbc + nlr + bmi + hemoglobin + platelet))

blockRA3 <- svyglm(
  depression_label ~
    age + sex_label + race_label +
    wbc + nlr +
    bmi + hemoglobin + platelet +
    education_collapsed + income_ratio +
    marital_collapsed + household_size,
  design = nhanes_design_cc,
  family = quasibinomial()
)

vars_blockRA3 <- c("age", "sex_label", "race_label",
                   "wbc", "nlr",
                   "bmi", "hemoglobin", "platelet",
                   "education_collapsed", "income_ratio",
                   "marital_collapsed", "household_size")

auc_bRA3 <- calc_auc(blockRA3, df_cc, outcome,
                     c(outcome, vars_blockRA3),
                     "Reversed Block 3 - Model A (+ SES)")

print(regTermTest(blockRA3,
                  ~ education_collapsed + income_ratio +
                    marital_collapsed + household_size))


# ============================================================
# ORDER COMPARISON SUMMARIES
# ============================================================

cat("\n\n========== ORDER COMPARISON — MODEL A (WBC+NLR) ==========\n")
cat(sprintf("  Block 1 Demographics:  AUC = %.3f\n", auc(auc_b1)))
cat(sprintf("  Block 2 + WBC+NLR:     AUC = %.3f  DeltaAUC = +%.3f\n",
            auc(auc_bRA2), auc(auc_bRA2) - auc(auc_b1)))
cat(sprintf("  Block 3 + SES:         AUC = %.3f  DeltaAUC = +%.3f\n",
            auc(auc_bRA3), auc(auc_bRA3) - auc(auc_bRA2)))

cat("\n\n========== ORDER COMPARISON — MODEL B (Individual Cells) ==========\n")
cat("\nORIGINAL ORDER (Demographics -> SES -> Blood):\n")
cat(sprintf("  Block 1 Demographics:  AUC = %.3f\n", auc(auc_b1)))
cat(sprintf("  Block 2 + SES:         AUC = %.3f  DeltaAUC = +%.3f\n",
            auc(auc_b2), auc(auc_b2) - auc(auc_b1)))
cat(sprintf("  Block 3 + Blood:       AUC = %.3f  DeltaAUC = +%.3f\n",
            auc(auc_b3B), auc(auc_b3B) - auc(auc_b2)))

cat("\nREVERSED ORDER (Demographics -> Blood -> SES):\n")
cat(sprintf("  Block 1 Demographics:  AUC = %.3f\n", auc(auc_b1)))
cat(sprintf("  Block 2 + Blood:       AUC = %.3f  DeltaAUC = +%.3f\n",
            auc(auc_bR2), auc(auc_bR2) - auc(auc_b1)))
cat(sprintf("  Block 3 + SES:         AUC = %.3f  DeltaAUC = +%.3f\n",
            auc(auc_bR3), auc(auc_bR3) - auc(auc_bR2)))

cat("\n========== BLOCK ANALYSIS (ALL ORDERS) COMPLETE ==========\n")