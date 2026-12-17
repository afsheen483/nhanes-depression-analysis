# =====================================================================
# NHANES SIDE: nhanes_side_train_export.R
# Cross-Cohort External Validation (80% NHANES train -> exported for AoU)
# This is the ORIGINAL version (80/20 split), gave AUC 0.6768 / 0.6784
# on the AoU side. Kept for reference / supplementary materials.
#
# For the 100%-training version Meiling requested, use
# 05a_NHANES_side_train_export_100pct.R instead.
# =====================================================================
library(survey); library(caret); library(pROC); library(tidyverse)

df_clean <- df_clean %>%
  mutate(race_collapsed = case_when(
    race_label %in% c("Mexican American","Other Hispanic") ~ "Hispanic",
    race_label == "Non-Hispanic White" ~ "Non-Hispanic White",
    race_label == "Non-Hispanic Black" ~ "Non-Hispanic Black",
    TRUE ~ "Other/Multi-racial"),
    race_collapsed = factor(race_collapsed, levels=c("Non-Hispanic White","Hispanic","Non-Hispanic Black","Other/Multi-racial")))

complete_vars <- c("depression_label","age","sex_label","race_collapsed","education_collapsed",
  "marital_collapsed","household_size","income_ratio","bmi","hemoglobin","platelet",
  "wbc","nlr","lymphocyte","monocyte","neutrophil","eosinophil")
df_ml <- df_clean %>% filter(if_all(all_of(complete_vars), ~!is.na(.)))

set.seed(42)
train_idx <- createDataPartition(df_ml$depression_label, p=0.8, list=FALSE, times=1)
df_train <- df_ml[train_idx,]; df_test <- df_ml[-train_idx,]

model_a_nhanes_train <- glm(depression_label ~ age+sex_label+race_collapsed+education_collapsed+
  marital_collapsed+household_size+income_ratio+bmi+hemoglobin+platelet+wbc+nlr,
  data=df_train, family=binomial())
model_b_nhanes_train <- glm(depression_label ~ age+sex_label+race_collapsed+education_collapsed+
  marital_collapsed+household_size+income_ratio+bmi+hemoglobin+platelet+
  lymphocyte+monocyte+neutrophil+eosinophil, data=df_train, family=binomial())

# sanity check on NHANES's own held-out test (gave AUC 0.7156/0.7168, matching manuscript)
pred_a_nh_test <- predict(model_a_nhanes_train, newdata=df_test, type="response")
roc_a_nh_test <- roc(df_test$depression_label, pred_a_nh_test, quiet=TRUE)
cat("Model A NHANES held-out AUC:", round(as.numeric(auc(roc_a_nh_test)),4), "\n")

coefs_export <- bind_rows(
  broom::tidy(model_a_nhanes_train) %>% mutate(model="Model A"),
  broom::tidy(model_b_nhanes_train) %>% mutate(model="Model B")
)
write.csv(coefs_export, "D:/GA & thesis/nhanes_trained_coefficients_for_external_validation.csv", row.names=FALSE)
cat("=== Saved to D:/GA & thesis/nhanes_trained_coefficients_for_external_validation.csv ===\n")
cat("=== Manually upload this CSV into the All of Us workbench file browser ===\n")
