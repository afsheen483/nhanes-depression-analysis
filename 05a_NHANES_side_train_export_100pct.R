# =====================================================================
# NHANES SIDE: nhanes_side_train_100pct_export.R
# Meiling's request (per chat, "try: Training 100% NHANES, Testing 100%
# All of Us, maybe AUC will improve? since 0.6 is very close to 0.7")
#
# Only change from the original 80/20 version: NO createDataPartition /
# NO split — train the model on the FULL NHANES complete-case sample.
#
# PREREQUISITE: run all_models.R first so df_clean exists.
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

cat("=== Training on FULL NHANES sample, N =", nrow(df_ml), "===\n\n")

# NOTE: no createDataPartition / no split this time — using all of df_ml
model_a_nhanes_full <- glm(depression_label ~ age+sex_label+race_collapsed+education_collapsed+
  marital_collapsed+household_size+income_ratio+bmi+hemoglobin+platelet+wbc+nlr,
  data=df_ml, family=binomial())

model_b_nhanes_full <- glm(depression_label ~ age+sex_label+race_collapsed+education_collapsed+
  marital_collapsed+household_size+income_ratio+bmi+hemoglobin+platelet+
  lymphocyte+monocyte+neutrophil+eosinophil, data=df_ml, family=binomial())

coefs_export_100pct <- bind_rows(
  broom::tidy(model_a_nhanes_full) %>% mutate(model="Model A"),
  broom::tidy(model_b_nhanes_full) %>% mutate(model="Model B")
)
write.csv(coefs_export_100pct, "D:/GA & thesis/nhanes_trained_coefficients_100pct_for_external_validation.csv", row.names=FALSE)
cat("=== Saved to D:/GA & thesis/nhanes_trained_coefficients_100pct_for_external_validation.csv ===\n")
cat("=== Manually upload this CSV into the All of Us workbench file browser ===\n")
