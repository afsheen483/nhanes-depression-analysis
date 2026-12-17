# =====================================================================
# ALL OF US SIDE: aou_side_pooled_cohort_training.R
#
# Prof Maupin's question: train on a COMBINED 80% of NHANES + 80% of
# AoU, then test SEPARATELY on the 20% NHANES holdout and the 20% AoU
# holdout — to see how a "more general" pooled model performs on each
# cohort individually.
#
# This is a FOURTH validation approach alongside the existing three:
#   1. Internal Validation            (NHANES 80/20)
#   2. Validation in Independent Cohort (AoU 80/20)
#   3. Cross-Cohort External Validation (NHANES 100% -> AoU 100%, frozen)
#   4. Pooled-Cohort Training          (NHANES 80% + AoU 80% combined
#                                        -> tested on NHANES 20% and
#                                        AoU 20% separately)  <- THIS ONE
#
# PREREQUISITE: analysis_data_v2 must exist in memory (run
# 00_AoU_Rebuild_Core_Data_Parts0to5.R first if this is a fresh session).
# Also requires nhanes_harmonized_for_pooled_training.csv to have been
# manually uploaded to the AoU workbench (produced by
# 08a_NHANES_side_export_harmonized_for_pooled_training.R).
#
# NOTE: because pooling requires a SINGLE complete-case set that works
# for both Model A (WBC+NLR) and Model B (individual cell types) — same
# as how the NHANES-side scripts already do it — this uses one combined
# complete-case AoU set (all cell markers non-missing), same as NHANES's
# df_ml. This means N here is slightly lower than the separate
# model_a_full_v2 (11,457) / model_b_full_v2 (11,223) used elsewhere,
# since it requires ALL cell types present at once, matching NHANES's
# own convention.
# =====================================================================
library(tidyverse); library(caret); library(pROC)

# ---- Step 1: harmonize AoU data (same race/education/marital/income fix
#      as the Cross-Cohort External Validation scripts) ----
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

# ---- Step 2: build AoU complete-case set requiring ALL cell markers,
#      matching NHANES's df_ml convention (needed so one dataset works
#      for both Model A and Model B) ----
aou_ml <- analysis_data_v2 %>%
  filter(!is.na(wbc) & !is.na(nlr) &
         !is.na(neutrophil) & !is.na(lymphocyte) & !is.na(monocyte) & !is.na(eosinophil) &
         !is.na(age) & !is.na(sex_label) & !is.na(race_collapsed) &
         !is.na(marital_collapsed) & !is.na(household_size) & !is.na(bmi) &
         !is.na(hemoglobin) & !is.na(platelet) &
         !is.na(income_ratio_approx) & !is.na(education_collapsed)) %>%
  transmute(
    cohort = "AoU",
    depression_label,
    age,
    sex_label = as.character(sex_label),
    race_collapsed = as.character(race_collapsed),
    education_collapsed = as.character(education_collapsed),
    marital_collapsed = as.character(marital_collapsed),
    household_size,
    income_ratio = income_ratio_approx,
    bmi, hemoglobin, platelet, wbc, nlr, lymphocyte, monocyte, neutrophil, eosinophil
  )

cat("=== AoU pooled-eligible complete-case N =", nrow(aou_ml), "===\n")
cat("(Note: lower than model_a_full_v2/model_b_full_v2 since this requires\n")
cat(" ALL cell markers non-missing at once, matching NHANES's convention)\n\n")

# ---- Step 3: load NHANES harmonized export, re-factor to match ----
nhanes_ml <- read.csv("nhanes_harmonized_for_pooled_training.csv", stringsAsFactors = FALSE)
cat("=== NHANES pooled-eligible complete-case N =", nrow(nhanes_ml), "===\n\n")

# Ensure identical factor levels on both sides before combining
race_levels <- c("Non-Hispanic White","Hispanic","Non-Hispanic Black","Other/Multi-racial")
edu_levels  <- c("College Degree+","Some College","High School / GED","Less than High School")
marital_levels <- c("Married/Partnered","Previously Married","Never Married")
sex_levels <- c("Male","Female")

harmonize_factors <- function(df) {
  df %>% mutate(
    sex_label = factor(sex_label, levels = sex_levels),
    race_collapsed = factor(race_collapsed, levels = race_levels),
    education_collapsed = factor(education_collapsed, levels = edu_levels),
    marital_collapsed = factor(marital_collapsed, levels = marital_levels)
  )
}

nhanes_ml <- harmonize_factors(nhanes_ml)
aou_ml    <- harmonize_factors(aou_ml)

# ---- Step 4: stratified 80/20 split, done SEPARATELY per cohort
#      (seed=42, matching the convention used throughout this project) ----
set.seed(42)
nh_train_idx <- createDataPartition(nhanes_ml$depression_label, p = 0.8, list = FALSE, times = 1)
nh_train <- nhanes_ml[nh_train_idx, ]
nh_test  <- nhanes_ml[-nh_train_idx, ]

set.seed(42)
aou_train_idx <- createDataPartition(aou_ml$depression_label, p = 0.8, list = FALSE, times = 1)
aou_train <- aou_ml[aou_train_idx, ]
aou_test  <- aou_ml[-aou_train_idx, ]

cat("=== Split sizes ===\n")
cat("NHANES: train =", nrow(nh_train), "| test =", nrow(nh_test), "\n")
cat("AoU:    train =", nrow(aou_train), "| test =", nrow(aou_test), "\n\n")

# ---- Step 5: combine the two 80% training sets ----
combined_train <- bind_rows(nh_train, aou_train)
cat("=== Combined (pooled) training set N =", nrow(combined_train),
    "(", nrow(nh_train), "NHANES +", nrow(aou_train), "AoU ) ===\n\n")

# ---- Step 6: fit Model A (WBC+NLR) and Model B (individual cells) on
#      the pooled training set (cohort NOT included as a covariate —
#      this tests whether pooling alone helps; adding a cohort term is
#      a natural follow-up extension if this looks promising) ----
model_a_pooled <- glm(
  depression_label ~ age + sex_label + race_collapsed + education_collapsed +
                      marital_collapsed + household_size + income_ratio +
                      bmi + hemoglobin + platelet + wbc + nlr,
  data = combined_train, family = binomial()
)

model_b_pooled <- glm(
  depression_label ~ age + sex_label + race_collapsed + education_collapsed +
                      marital_collapsed + household_size + income_ratio +
                      bmi + hemoglobin + platelet +
                      neutrophil + lymphocyte + monocyte + eosinophil,
  data = combined_train, family = binomial()
)

# ---- Step 7: test SEPARATELY on each cohort's own 20% holdout ----
eval_on <- function(model, test_df, label) {
  pred <- predict(model, newdata = test_df, type = "response")
  roc_obj <- roc(test_df$depression_label, pred, quiet = TRUE)
  ci_obj <- ci.auc(roc_obj)
  cat("***", label, "AUC:", round(as.numeric(auc(roc_obj)), 4),
      "| 95% CI:", round(ci_obj[1], 4), "-", round(ci_obj[3], 4),
      "| N =", nrow(test_df), "***\n")
  invisible(roc_obj)
}

cat("\n========== MODEL A (WBC + NLR) — Pooled-Cohort Training ==========\n")
eval_on(model_a_pooled, nh_test,  "Model A, tested on NHANES 20% holdout")
eval_on(model_a_pooled, aou_test, "Model A, tested on AoU 20% holdout")

cat("\n========== MODEL B (Individual Cell Types) — Pooled-Cohort Training ==========\n")
eval_on(model_b_pooled, nh_test,  "Model B, tested on NHANES 20% holdout")
eval_on(model_b_pooled, aou_test, "Model B, tested on AoU 20% holdout")

cat("\n========== COMPARISON TO EXISTING BASELINES ==========\n")
cat("Internal Validation (NHANES 80/20, NHANES-only train):        Model A = 0.7156 | Model B = 0.7168\n")
cat("Validation in Independent Cohort (AoU 80/20, AoU-only train): Model A = 0.7026 | Model B = 0.7144\n")
cat("Cross-Cohort (NHANES 100% -> AoU 100%, frozen, fixed race):   Model A = 0.6745 | Model B = 0.6768\n")
cat("Pooled-Cohort Training (this script) -- see AUCs printed above for both test sets\n")
