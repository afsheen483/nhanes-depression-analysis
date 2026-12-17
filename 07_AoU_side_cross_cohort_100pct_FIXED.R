# =====================================================================
# ALL OF US SIDE: aou_side_cross_cohort_100pct_FIXED.R
#
# FIX APPLIED (root cause confirmed): NHANES's race_label was built from
# RIDRETH1 (used consistently across all 2005-2023 cycles in the Python
# preprocessing notebook — see rename_map: "RIDRETH1": "race"). RIDRETH1
# has NO separate "Non-Hispanic Asian" category in ANY cycle — Asian
# participants are always folded into "Other Race - Including
# Multi-Racial". This is not a bug, it's how NHANES's RIDRETH1 works,
# and RIDRETH3 (which does have a separate Asian category) only exists
# for 2011+ cycles, so switching to it would drop ~15,760 participants
# from 2005/2007/2009.
#
# DECISION: keep NHANES's RIDRETH1-based 4-category scheme as-is
# (Non-Hispanic White, Hispanic, Non-Hispanic Black, Other/Multi-racial)
# and match AoU to it — fold AoU's "Non-Hispanic Asian" into
# "Other/Multi-racial" too, so both datasets' model matrices align
# and no coefficient is silently dropped.
#
# PREREQUISITE: analysis_data_v2 must exist in memory.
# Also requires nhanes_trained_coefficients_100pct_for_external_validation.csv
# already uploaded to the AoU workbench (produced by 05a script — NOTE:
# if you re-run 05a on the NHANES side after this fix, the coefficient
# file itself doesn't change, since race_collapsed on the NHANES side
# never had real Asian data to begin with — the fix is AoU-side only).
# =====================================================================
library(tidyverse)

poverty_guideline_2020 <- function(household_size) {
  base <- c(12760,17240,21720,26200,30680,35140,39620,44120)
  hh <- pmax(round(household_size),1)
  ifelse(hh<=8, base[hh], 44120+(hh-8)*4480)
}
income_bracket_midpoint <- function(income_level) {
  case_when(income_level==1~5000, income_level==2~17500, income_level==3~30000,
    income_level==4~42500, income_level==5~62500, income_level==6~87500,
    income_level==7~125000, income_level==8~175000, income_level==9~250000, TRUE~NA_real_)
}

analysis_data_v2 <- analysis_data_v2 %>%
  mutate(income_dollar_approx = income_bracket_midpoint(income_level),
         poverty_threshold = poverty_guideline_2020(household_size),
         income_ratio_approx = pmin(income_dollar_approx/poverty_threshold, 5),
         education_collapsed = factor(education_level, levels=c(4,3,2,1),
           labels=c("College Degree+","Some College","High School / GED","Less than High School")),
         # ---- FIX: fold Non-Hispanic Asian into Other/Multi-racial to match
         #      NHANES's RIDRETH1-based scheme (only 4 race categories exist
         #      in NHANES's data: White, Hispanic, Black, Other/Multi-racial) ----
         race_collapsed = case_when(
           race_ethnicity_label == "Non-Hispanic White" ~ "Non-Hispanic White",
           race_ethnicity_label == "Hispanic" ~ "Hispanic",
           race_ethnicity_label == "Non-Hispanic Black" ~ "Non-Hispanic Black",
           race_ethnicity_label %in% c("Non-Hispanic Asian", "Other/Multi-racial") ~ "Other/Multi-racial",
           TRUE ~ NA_character_
         ),
         race_collapsed = factor(race_collapsed,
           levels=c("Non-Hispanic White","Hispanic","Non-Hispanic Black","Other/Multi-racial")),
         marital_collapsed = case_when(marital_collapsed=="Divorced/Widowed/Separated"~"Previously Married", TRUE~marital_collapsed),
         marital_collapsed = factor(marital_collapsed, levels=c("Married/Partnered","Previously Married","Never Married")))

cat("=== Race recoding check (should show NO separate Asian category) ===\n")
print(table(analysis_data_v2$race_collapsed, useNA = "always"))
cat("\n")

# NEW coefficients file (100% NHANES trained)
nhanes_coefs_100pct <- read.csv("nhanes_trained_coefficients_100pct_for_external_validation.csv")

apply_external_coefs <- function(data, coefs_df, model_name) {
  coefs_model <- coefs_df %>% filter(model == model_name)
  if (model_name == "Model A") {
    mm <- model.matrix(~age+sex_label+race_collapsed+education_collapsed+marital_collapsed+
      household_size+income_ratio_approx+bmi+hemoglobin+platelet+wbc+nlr, data=data)
  } else {
    mm <- model.matrix(~age+sex_label+race_collapsed+education_collapsed+marital_collapsed+
      household_size+income_ratio_approx+bmi+hemoglobin+platelet+lymphocyte+monocyte+neutrophil+eosinophil, data=data)
  }
  colnames(mm) <- gsub("income_ratio_approx", "income_ratio", colnames(mm))
  coef_vec <- coefs_model$estimate; names(coef_vec) <- coefs_model$term
  common_terms <- intersect(colnames(mm), names(coef_vec))

  missing_terms <- setdiff(colnames(mm), names(coef_vec))
  if (length(missing_terms) > 0) {
    cat("WARNING - terms in AoU data with NO matching NHANES coefficient (dropped):\n")
    print(missing_terms)
  } else {
    cat("OK — all AoU model terms have a matching NHANES coefficient.\n")
  }

  lin_pred <- mm[, common_terms, drop=FALSE] %*% coef_vec[common_terms]
  as.numeric(1/(1+exp(-lin_pred)))
}

# Model A/B complete-case sets (using income_ratio_approx now, full 100% AoU as test)
model_a_ext_100 <- analysis_data_v2 %>%
  filter(!is.na(wbc) & !is.na(nlr) &
         !is.na(age) & !is.na(sex_label) & !is.na(race_collapsed) &
         !is.na(marital_collapsed) & !is.na(household_size) & !is.na(bmi) &
         !is.na(hemoglobin) & !is.na(platelet) &
         !is.na(income_ratio_approx) & !is.na(education_collapsed)) %>%
  mutate(across(c(sex_label, race_collapsed, marital_collapsed, education_collapsed), droplevels))

model_b_ext_100 <- analysis_data_v2 %>%
  filter(!is.na(neutrophil) & !is.na(lymphocyte) & !is.na(monocyte) & !is.na(eosinophil) &
         !is.na(age) & !is.na(sex_label) & !is.na(race_collapsed) &
         !is.na(marital_collapsed) & !is.na(household_size) & !is.na(bmi) &
         !is.na(hemoglobin) & !is.na(platelet) &
         !is.na(income_ratio_approx) & !is.na(education_collapsed)) %>%
  mutate(across(c(sex_label, race_collapsed, marital_collapsed, education_collapsed), droplevels))

cat("=== Testing on FULL All of Us sample ===\n")
cat("Model A N =", nrow(model_a_ext_100), "| Model B N =", nrow(model_b_ext_100), "\n\n")

pred_a_ext_100 <- apply_external_coefs(model_a_ext_100, nhanes_coefs_100pct, "Model A")
roc_a_ext_100 <- pROC::roc(model_a_ext_100$depression_label, pred_a_ext_100, quiet=TRUE)
ci_a_100 <- pROC::ci.auc(roc_a_ext_100)
cat("*** Model A - Cross-Cohort External Validation (100% NHANES -> 100% AoU, FIXED race) AUC:",
    round(as.numeric(pROC::auc(roc_a_ext_100)),4),
    "| 95% CI:", round(ci_a_100[1],4), "-", round(ci_a_100[3],4), "***\n")

pred_b_ext_100 <- apply_external_coefs(model_b_ext_100, nhanes_coefs_100pct, "Model B")
roc_b_ext_100 <- pROC::roc(model_b_ext_100$depression_label, pred_b_ext_100, quiet=TRUE)
ci_b_100 <- pROC::ci.auc(roc_b_ext_100)
cat("*** Model B - Cross-Cohort External Validation (100% NHANES -> 100% AoU, FIXED race) AUC:",
    round(as.numeric(pROC::auc(roc_b_ext_100)),4),
    "| 95% CI:", round(ci_b_100[1],4), "-", round(ci_b_100[3],4), "***\n\n")

cat("Compare to:\n")
cat("  80% NHANES -> 100% AoU (unfixed):  Model A = 0.6768 | Model B = 0.6784\n")
cat("  100% NHANES -> 100% AoU (unfixed): Model A = 0.6744 | Model B = 0.6767\n")
