# ============================================================
# FILE: all_models.R
# PROJECT: NHANES Survey-Weighted Analysis
# PURPOSE: Depression and Suicidality — 4 Logistic Regression Models
#
# MODELS:
#   Model A: Full dataset  — WBC + NLR only
#   Model B: Full dataset  — Individual white blood cell types only
#   Model C: Suicidality   — WBC + NLR only (depressed subset)
#   Model D: Suicidality   — Individual cell types only (depressed subset)
#
# VARIABLES REMOVED (high missingness):
#   - CRP (69.9% missing)
#   - Waist-hip ratio (63.9% missing)
#   - RBC — hemoglobin retained as primary anemia marker 
#
# VARIABLES RECODED:
#   - marital_status  → marital_collapsed (3 categories)
#   - education       → education_collapsed (4 categories)
#   - Refused/Don't know responses → NA
#   - sex, race       → clean labeled factors
#
# REFERENCE CATEGORIES:
#   - Sex:       Male
#   - Race:      Non-Hispanic White
#   - Education: College Degree or More
#   - Marital:   Married/Partnered
#
# NOTE: Sex coding was corrected — NHANES Python recode used
#       0 = Male, 1 = Female (verified against literature:
#       ~63% of depressed group should be female)
# ============================================================


# ============================================================
# STEP 1: Load Libraries
# ============================================================

library(survey)
library(tidyverse)
library(pROC)
library(car)


# ============================================================
# STEP 2: Load Data
# ============================================================

df <- read.csv("D:/GA & thesis/nhanes_dataset_primary.csv")
cat("Total Rows:    ", nrow(df), "\n")
cat("Total Columns: ", ncol(df), "\n")


# ============================================================
# STEP 3: Filter and Fix Depression Label
# ------------------------------------------------------------
# Keep only rows with valid depression_label (0 or 1)
# Remove rows where depression status is unknown
# ============================================================

df <- df %>%
  filter(!is.na(depression_label)) %>%
  filter(depression_label %in% c(0, 1))
df$depression_label <- as.numeric(df$depression_label)

cat("Depressed (n):  ", sum(df$depression_label), "\n")
cat("Depression (%): ", round(mean(df$depression_label) * 100, 2), "%\n")
cat("Rows remaining: ", nrow(df), "\n")


# ============================================================
# STEP 4: Missing Data Check
# ------------------------------------------------------------
# Identify variables with high missingness
# CRP and waist_hip_ratio removed due to >60% missing
# ============================================================

cat("\n--- Overall Missing Data (%) ---\n")
miss_df <- data.frame(
  Variable    = colnames(df),
  Missing_Pct = round(colSums(is.na(df)) / nrow(df) * 100, 2)
)
miss_df <- miss_df[order(-miss_df$Missing_Pct), ]
print(miss_df[miss_df$Missing_Pct > 0, ])


# ============================================================
# STEP 5: Marital Status — Differential Missingness Audit
# ------------------------------------------------------------
# Check whether missingness in marital_status differs
# between depressed and non-depressed groups
# Differential missingness could bias results
# ============================================================

cat("\n--- Marital Status Missingness Audit ---\n")
cat("Overall missing %:",
    round(mean(is.na(df$marital_status)) * 100, 2), "%\n")

cat("\nBy depression_label:\n")
print(
  df %>%
    group_by(depression_label) %>%
    summarise(
      n           = n(),
      n_missing   = sum(is.na(marital_status)),
      pct_missing = round(mean(is.na(marital_status)) * 100, 2)
    )
)

cat("\nBy race:\n")
print(
  df %>%
    group_by(race) %>%
    summarise(
      n           = n(),
      n_missing   = sum(is.na(marital_status)),
      pct_missing = round(mean(is.na(marital_status)) * 100, 2)
    ) %>% arrange(desc(pct_missing))
)

cat("\nBy sex:\n")
print(
  df %>%
    group_by(sex) %>%
    summarise(
      n           = n(),
      n_missing   = sum(is.na(marital_status)),
      pct_missing = round(mean(is.na(marital_status)) * 100, 2)
    )
)

df$marital_missing <- as.integer(is.na(df$marital_status))
chisq_result <- chisq.test(
  table(df$marital_missing, df$depression_label)
)
cat("\nChi-square (marital missingness vs depression):\n")
print(chisq_result)


# ============================================================
# STEP 6: Create Clean Dataset
# ------------------------------------------------------------
# Remove rows missing survey design variables
# (PSU, strata, weight) — required for svydesign()
# ============================================================

df_clean <- df %>%
  filter(!is.na(SDMVPSU),
         !is.na(SDMVSTRA),
         !is.na(weight_adj))

cat("\nRows after cleaning:", nrow(df_clean), "\n")


# ============================================================
# STEP 7: Recode and Collapse Variables
# ------------------------------------------------------------
# Collapse marital status into 3 meaningful categories
# Collapse education into 4 meaningful categories
# Refused/Don't know responses set to NA
# Apply clean labels to sex and race
# ============================================================

# --- Marital Status ---
# 1 = Married, 6 = Living with partner → Married/Partnered
# 2 = Widowed, 3 = Divorced, 4 = Separated → Previously Married
# 5 = Never married → Never Married
# 77 = Refused, 99 = Don't know → NA

df_clean$marital_collapsed <- dplyr::recode(
  as.character(df_clean$marital_status),
  "1"  = "Married/Partnered",
  "6"  = "Married/Partnered",
  "2"  = "Previously Married",
  "3"  = "Previously Married",
  "4"  = "Previously Married",
  "5"  = "Never Married",
  "77" = NA_character_,
  "99" = NA_character_
)
df_clean$marital_collapsed <- factor(
  df_clean$marital_collapsed,
  levels = c("Married/Partnered",
             "Previously Married",
             "Never Married")
)

# --- Education ---
# 1 = Less than 9th grade, 2 = 9-11th grade → Less than High School
# 3 = High school graduate / GED → High School / GED
# 4 = Some college or AA degree → Some College
# 5 = College graduate or above → College Degree or More
# 7 = Refused, 9 = Don't know → NA

df_clean$education_collapsed <- dplyr::recode(
  as.character(df_clean$education),
  "1" = "Less than High School",
  "2" = "Less than High School",
  "3" = "High School / GED",
  "4" = "Some College",
  "5" = "College Degree or More",
  "7" = NA_character_,
  "9" = NA_character_
)
df_clean$education_collapsed <- factor(
  df_clean$education_collapsed,
  levels = c("College Degree or More",
             "Some College",
             "High School / GED",
             "Less than High School")
)

# --- Sex ---
# NHANES Python recode: 0 = Male, 1 = Female
# Reference level: Male

df_clean$sex_label <- factor(
  dplyr::recode(as.character(df_clean$sex),
                "0" = "Male",
                "1" = "Female"),
  levels = c("Male", "Female")
)

# --- Race/Ethnicity ---
# Reference level: Non-Hispanic White

df_clean$race_label <- factor(
  dplyr::recode(as.character(df_clean$race),
                "1" = "Mexican American",
                "2" = "Other Hispanic",
                "3" = "Non-Hispanic White",
                "4" = "Non-Hispanic Black",
                "5" = "Other/Multiracial"),
  levels = c("Non-Hispanic White",
             "Mexican American",
             "Other Hispanic",
             "Non-Hispanic Black",
             "Other/Multiracial")
)

# --- Set Reference Levels ---
df_clean$sex_label <- relevel(
  df_clean$sex_label, ref = "Male")
df_clean$race_label <- relevel(
  df_clean$race_label, ref = "Non-Hispanic White")
df_clean$education_collapsed <- relevel(
  df_clean$education_collapsed, ref = "College Degree or More")
df_clean$marital_collapsed <- relevel(
  df_clean$marital_collapsed, ref = "Married/Partnered")

cat("Recoding and reference levels set!\n")


# ============================================================
# STEP 8: Create Survey Design Object
# ------------------------------------------------------------
# NHANES uses a complex multistage cluster sampling design
# Must account for PSUs, strata, and survey weights
# to produce nationally representative estimates
# ============================================================

nhanes_design <- svydesign(
  id      = ~SDMVPSU,
  strata  = ~SDMVSTRA,
  weights = ~weight_adj,
  data    = df_clean,
  nest    = TRUE
)
cat("Survey design created!\n")


# ============================================================
# HELPER FUNCTIONS
# ============================================================

# --- Extract Odds Ratios and Save to CSV ---
extract_OR <- function(model, label, outfile) {
  or <- data.frame(
    Feature  = names(coef(model)),
    OR       = exp(coef(model)),
    CI_Lower = exp(confint(model)[, 1]),
    CI_Upper = exp(confint(model)[, 2]),
    P_Value  = summary(model)$coefficients[, 4]
  ) %>%
    mutate(across(where(is.numeric), ~round(., 4))) %>%
    filter(Feature != "(Intercept)")
  cat("\n--- OR Table:", label, "---\n")
  print(or)
  write.csv(or, outfile, row.names = FALSE)
  cat("Saved:", outfile, "\n")
  return(or)
}

# --- Check VIF for Multicollinearity ---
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
  cat("High VIF (> 5):\n");    print(vdf[vdf$VIF > 5, ])
  cat("Problem VIF (> 10):\n"); print(vdf[vdf$VIF > 10, ])
  return(vdf)
}

# --- Calculate AUC with 95% CI ---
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
# BASE VARIABLE LISTS
# ============================================================

base_vars    <- c("age", "sex_label", "race_label",
                  "education_collapsed", "marital_collapsed",
                  "household_size", "income_ratio",
                  "bmi", "hemoglobin", "platelet")
wbc_nlr_vars <- c("wbc", "nlr")
cell_vars    <- c("lymphocyte", "monocyte",
                  "neutrophil", "eosinophil")


# ============================================================
# MODEL A: Full Dataset — WBC + NLR Only
# ------------------------------------------------------------
# Outcome:   depression_label (0 = non-depressed, 1 = depressed)
# Blood markers: WBC (total white blood cells) and NLR
#                (neutrophil-to-lymphocyte ratio)
# ============================================================

cat("\n\n========== MODEL A: Full Dataset | WBC + NLR ==========\n")

model_A <- svyglm(
  depression_label ~
    age + sex_label + race_label +
    education_collapsed + marital_collapsed +
    household_size + income_ratio +
    bmi + hemoglobin + platelet +
    wbc + nlr,
  design = nhanes_design,
  family = quasibinomial()
)

summary(model_A)
check_vif(model_A, "Model A")
or_A <- extract_OR(
  model_A,
  "Model A: Full | WBC + NLR",
  "D:/GA & thesis/OR_ModelA_full_wbc_nlr.csv"
)
calc_auc(model_A, df_clean, "depression_label",
         c("depression_label", base_vars, wbc_nlr_vars),
         "Model A")


# ============================================================
# MODEL B: Full Dataset — Individual Cell Types Only
# ------------------------------------------------------------
# Outcome:   depression_label
# Blood markers: Lymphocyte, Monocyte, Neutrophil, Eosinophil
# Note: WBC and NLR excluded to avoid collinearity
#       (WBC is the sum of all cell types;
#        NLR overlaps with neutrophil and lymphocyte)
# ============================================================

cat("\n\n========== MODEL B: Full Dataset | Individual Cells ==========\n")

model_B <- svyglm(
  depression_label ~
    age + sex_label + race_label +
    education_collapsed + marital_collapsed +
    household_size + income_ratio +
    bmi + hemoglobin + platelet +
    lymphocyte + monocyte + neutrophil + eosinophil,
  design = nhanes_design,
  family = quasibinomial()
)

summary(model_B)
check_vif(model_B, "Model B")
or_B <- extract_OR(
  model_B,
  "Model B: Full | Individual Cells",
  "D:/GA & thesis/OR_ModelB_full_cells.csv"
)
calc_auc(model_B, df_clean, "depression_label",
         c("depression_label", base_vars, cell_vars),
         "Model B")


# ============================================================
# SUICIDALITY SUBSET
# ------------------------------------------------------------
# Restrict to depressed individuals only (depression_label == 1)
# Suicidality outcome: PHQ-9 Question 9 > 0 = suicidal ideation
# A separate survey design is required for this subset
# ============================================================

depressed_only <- subset(df_clean, depression_label == 1)
depressed_only$suicidal <- ifelse(
  depressed_only$suicide_q9 > 0, 1, 0)

cat("\nDepressed N:   ", nrow(depressed_only), "\n")
cat("Suicidal N:    ", sum(depressed_only$suicidal, na.rm = TRUE), "\n")
cat("Suicidal %:    ",
    round(mean(depressed_only$suicidal, na.rm = TRUE) * 100, 2),
    "%\n")

nhanes_design <- update(nhanes_design,
                        suicidal = ifelse(suicide_q9 > 0, 1, 0))
svy_suicidal <- subset(nhanes_design, depression_label == 1)
cat("Suicidality survey design created!\n")


# ============================================================
# MODEL C: Suicidality — WBC + NLR Only
# ------------------------------------------------------------
# Outcome:   suicidal (0 = non-suicidal, 1 = suicidal ideation)
# Sample:    Depressed individuals only
# Blood markers: WBC and NLR
# ============================================================

cat("\n\n========== MODEL C: Suicidality | WBC + NLR ==========\n")

model_C <- svyglm(
  suicidal ~
    age + sex_label + race_label +
    education_collapsed + marital_collapsed +
    household_size + income_ratio +
    bmi + hemoglobin + platelet +
    wbc + nlr,
  design = svy_suicidal,
  family = quasibinomial()
)

summary(model_C)
check_vif(model_C, "Model C")
or_C <- extract_OR(
  model_C,
  "Model C: Suicidality | WBC + NLR",
  "D:/GA & thesis/OR_ModelC_suicidal_wbc_nlr.csv"
)
calc_auc(model_C, depressed_only, "suicidal",
         c("suicidal", base_vars, wbc_nlr_vars),
         "Model C")


# ============================================================
# MODEL D: Suicidality — Individual Cell Types Only
# ------------------------------------------------------------
# Outcome:   suicidal
# Sample:    Depressed individuals only
# Blood markers: Lymphocyte, Monocyte, Neutrophil, Eosinophil
# ============================================================

cat("\n\n========== MODEL D: Suicidality | Individual Cells ==========\n")

model_D <- svyglm(
  suicidal ~
    age + sex_label + race_label +
    education_collapsed + marital_collapsed +
    household_size + income_ratio +
    bmi + hemoglobin + platelet +
    lymphocyte + monocyte + neutrophil + eosinophil,
  design = svy_suicidal,
  family = quasibinomial()
)

summary(model_D)
check_vif(model_D, "Model D")
or_D <- extract_OR(
  model_D,
  "Model D: Suicidality | Individual Cells",
  "D:/GA & thesis/OR_ModelD_suicidal_cells.csv"
)
calc_auc(model_D, depressed_only, "suicidal",
         c("suicidal", base_vars, cell_vars),
         "Model D")


cat("\n\n========== ALL MODELS COMPLETE ==========\n")
cat("Output files saved in D:/GA & thesis/\n")
