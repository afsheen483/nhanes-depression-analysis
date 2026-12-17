#############################################################################
# ALL OF US — COMPLETE PIPELINE (run top to bottom in a fresh RStudio session)
#
# Produces:
#   - depression cohort + models (Internal/Independent-Cohort Validation numbers)
#   - suicidality outcome + models
#   - Block-wise ROC figures (depression + suicidality)
#   - OR/CI tables (depression + suicidality)
#   - Table 1 (sample characteristics)
#
# NOTE: All of Us sessions restart frequently — ALL in-memory objects are
# lost on restart. Run this ENTIRE script top to bottom in any fresh session
# before running any other script that depends on analysis_data_v2,
# model_a_full_v2, model_b_full_v2, suicidality_model_a/b, etc.
#############################################################################


# ============================================================
# PART 0: ENVIRONMENT SETUP
# ============================================================
setwd("~/workspace")
Sys.setenv(GOOGLE_PROJECT = "wb-lambent-citrus-6945")
Sys.setenv(WORKSPACE_CDR = "wb-affable-acorn-7941.R2024Q3R9")

library(bigrquery)
library(tidyverse)
library(bit64)
library(pROC)
library(caret)
library(broom)
library(ggplot2)

download_data <- function(query) {
  tb <- bq_project_query(
    "wb-lambent-citrus-6945",
    str_glue(query),
    default_dataset = Sys.getenv("WORKSPACE_CDR")
  )
  bq_table_download(tb, bigint = "integer64", page_size = 5000)
}

cat("=== Part 0 complete: environment ready ===\n\n")


# ============================================================
# PART 1: PHQ-9 DEPRESSION LABEL
# ============================================================
query_phq9_score = "
SELECT
    person_id, question, start_datetime,
    CASE answer
        WHEN 'Not at all' THEN 0
        WHEN 'Several days' THEN 1
        WHEN 'More than half the days' THEN 2
        WHEN 'Nearly every day' THEN 3
        ELSE NULL
    END as score
FROM cb_review_survey
WHERE (
    LOWER(question) LIKE '%little interest or pleasure%'
    OR LOWER(question) LIKE '%feeling down, depressed%'
    OR LOWER(question) LIKE '%trouble falling or staying asleep%'
    OR LOWER(question) LIKE '%feeling tired%'
    OR LOWER(question) LIKE '%poor appetite%'
    OR LOWER(question) LIKE '%feeling bad about yourself%'
    OR LOWER(question) LIKE '%trouble concentrating%'
    OR LOWER(question) LIKE '%moving or speaking so slowly%'
    OR LOWER(question) LIKE '%better off dead%'
)
AND answer IN ('Not at all', 'Several days', 'More than half the days', 'Nearly every day')
"
phq9_scores_v2 <- download_data(query_phq9_score)

phq9_scores_dedup <- phq9_scores_v2 %>%
  group_by(person_id, question) %>%
  filter(start_datetime == max(start_datetime)) %>%
  slice(1) %>% ungroup()

phq9_total_v2 <- phq9_scores_dedup %>%
  group_by(person_id) %>%
  summarise(n_questions = n_distinct(question), phq9_total = sum(score, na.rm = TRUE)) %>%
  filter(n_questions >= 7) %>%
  mutate(depression_label = ifelse(phq9_total >= 10, 1, 0))

phq9_ids <- unique(phq9_total_v2$person_id)

cat("=== Part 1 complete: PHQ-9 cohort =", nrow(phq9_total_v2),
    "| Depression rate =", round(mean(phq9_total_v2$depression_label)*100,2), "% ===\n\n")


# ============================================================
# PART 2: BLOOD MARKERS (with unit fixes)
# ============================================================
query_blood_markers = "
SELECT person_id, measurement_concept_id, measurement_datetime, value_as_number, unit_source_value
FROM measurement
WHERE measurement_concept_id IN (
    SELECT concept_id FROM concept
    WHERE concept_code IN ('718-7', '6690-2', '777-3', '731-0', '751-8', '742-7', '711-2')
)
AND value_as_number IS NOT NULL
"
blood_raw <- download_data(query_blood_markers)
blood_cohort <- blood_raw %>% filter(person_id %in% phq9_ids)

marker_labels <- bind_rows(
  tibble(measurement_concept_id = as.integer64(3004327), marker = "lymphocyte"),
  tibble(measurement_concept_id = as.integer64(3000905), marker = "wbc"),
  tibble(measurement_concept_id = as.integer64(3024929), marker = "platelet"),
  tibble(measurement_concept_id = as.integer64(3028615), marker = "eosinophil"),
  tibble(measurement_concept_id = as.integer64(3013650), marker = "neutrophil"),
  tibble(measurement_concept_id = as.integer64(3000963), marker = "hemoglobin"),
  tibble(measurement_concept_id = as.integer64(3033575), marker = "monocyte")
)

blood_labeled <- blood_cohort %>% inner_join(marker_labels, by = "measurement_concept_id")

accepted_units_cells <- c("10*3/uL", "10*9/L")
accepted_units_hgb   <- c("g/dL")

blood_filtered <- blood_labeled %>%
  filter(
    (marker != "hemoglobin" & unit_source_value %in% accepted_units_cells) |
    (marker == "hemoglobin" & unit_source_value %in% accepted_units_hgb)
  )

plausible_ranges <- tribble(
  ~marker,      ~min_val, ~max_val,
  "wbc",         0.1,     200,
  "neutrophil",  0,       100,
  "lymphocyte",  0,       50,
  "monocyte",    0,       20,
  "eosinophil",  0,       20,
  "platelet",    1,       2000
)

blood_plausible <- blood_filtered %>%
  filter(marker != "hemoglobin") %>%
  inner_join(plausible_ranges, by = "marker") %>%
  filter(value_as_number >= min_val & value_as_number <= max_val) %>%
  select(-min_val, -max_val)

hgb_corrected <- blood_filtered %>%
  filter(marker == "hemoglobin") %>%
  mutate(
    value_corrected = case_when(
      value_as_number >= 100 & value_as_number <= 1000 ~ value_as_number / 10,
      value_as_number >= 1   & value_as_number <= 25   ~ value_as_number,
      TRUE ~ NA_real_
    )
  ) %>%
  filter(!is.na(value_corrected)) %>%
  select(person_id, marker, measurement_datetime, value_as_number = value_corrected)

blood_clean_all <- bind_rows(hgb_corrected, blood_plausible)

blood_latest <- blood_clean_all %>%
  group_by(person_id, marker) %>%
  filter(measurement_datetime == max(measurement_datetime)) %>%
  slice(1) %>% ungroup()

blood_wide <- blood_latest %>%
  select(person_id, marker, value_as_number) %>%
  pivot_wider(names_from = marker, values_from = value_as_number) %>%
  mutate(nlr = ifelse(lymphocyte > 0, neutrophil / lymphocyte, NA_real_))

cat("=== Part 2 complete: Blood marker cohort =", nrow(blood_wide), "===\n\n")


# ============================================================
# PART 3: SOCIOECONOMIC (income, education, employment)
# ============================================================
query_sdoh_extract = "
SELECT person_id, question, answer, start_datetime
FROM cb_review_survey
WHERE question IN ('Income: Annual Income', 'Education Level: Highest Grade', 'Employment: Employment Status')
"
sdoh_raw <- download_data(query_sdoh_extract)

sdoh_recoded <- sdoh_raw %>%
  filter(!answer %in% c("PMI: Prefer Not To Answer", "PMI: Skip")) %>%
  mutate(
    value = case_when(
      question == "Income: Annual Income" & answer == "Annual Income: less 10k"   ~ 1,
      question == "Income: Annual Income" & answer == "Annual Income: 10k 25k"    ~ 2,
      question == "Income: Annual Income" & answer == "Annual Income: 25k 35k"    ~ 3,
      question == "Income: Annual Income" & answer == "Annual Income: 35k 50k"    ~ 4,
      question == "Income: Annual Income" & answer == "Annual Income: 50k 75k"    ~ 5,
      question == "Income: Annual Income" & answer == "Annual Income: 75k 100k"   ~ 6,
      question == "Income: Annual Income" & answer == "Annual Income: 100k 150k"  ~ 7,
      question == "Income: Annual Income" & answer == "Annual Income: 150k 200k"  ~ 8,
      question == "Income: Annual Income" & answer == "Annual Income: more 200k"  ~ 9,
      question == "Education Level: Highest Grade" & answer == "Less than a high school degree or equivalent" ~ 1,
      question == "Education Level: Highest Grade" & answer == "Highest Grade: Twelve Or GED"                 ~ 2,
      question == "Education Level: Highest Grade" & answer == "Highest Grade: College One to Three"          ~ 3,
      question == "Education Level: Highest Grade" & answer == "College graduate or advanced degree"          ~ 4,
      question == "Employment: Employment Status" & answer == "Employed for wages or self-employed" ~ 1,
      question == "Employment: Employment Status" & answer == "Not currently employed for wages"    ~ 0,
      TRUE ~ NA_real_
    ),
    var_name = case_when(
      question == "Income: Annual Income"            ~ "income_level",
      question == "Education Level: Highest Grade"    ~ "education_level",
      question == "Employment: Employment Status"     ~ "employed"
    )
  ) %>%
  filter(!is.na(value))

sdoh_latest <- sdoh_recoded %>%
  group_by(person_id, var_name) %>%
  filter(start_datetime == max(start_datetime)) %>%
  slice(1) %>% ungroup()

sdoh_wide <- sdoh_latest %>%
  select(person_id, var_name, value) %>%
  pivot_wider(names_from = var_name, values_from = value)

cat("=== Part 3 complete: Socioeconomic cohort =", nrow(sdoh_wide), "===\n\n")


# ============================================================
# PART 4: DEMOGRAPHICS (age, sex, race/ethnicity, marital, household, BMI)
# ============================================================
query_demographics = "
SELECT person_id, year_of_birth, c1.concept_name AS sex_at_birth,
       c2.concept_name AS race, c3.concept_name AS ethnicity
FROM person p
LEFT JOIN concept c1 ON p.sex_at_birth_concept_id = c1.concept_id
LEFT JOIN concept c2 ON p.race_concept_id = c2.concept_id
LEFT JOIN concept c3 ON p.ethnicity_concept_id = c3.concept_id
"
demographics_raw <- download_data(query_demographics)

demographics_clean <- demographics_raw %>%
  filter(person_id %in% phq9_ids) %>%
  mutate(
    age = 2020 - as.numeric(year_of_birth),
    sex_label = case_when(sex_at_birth == "Female" ~ "Female", sex_at_birth == "Male" ~ "Male", TRUE ~ NA_character_),
    race_ethnicity_label = case_when(
      ethnicity == "Hispanic or Latino" ~ "Hispanic",
      ethnicity == "Not Hispanic or Latino" & race == "White" ~ "Non-Hispanic White",
      ethnicity == "Not Hispanic or Latino" & race == "Black or African American" ~ "Non-Hispanic Black",
      ethnicity == "Not Hispanic or Latino" & race == "Asian" ~ "Non-Hispanic Asian",
      ethnicity == "Not Hispanic or Latino" & race %in% c("More than one population", "Another single population") ~ "Other/Multi-racial",
      TRUE ~ NA_character_
    )
  ) %>%
  select(person_id, age, sex_label, race_ethnicity_label)

query_marital = "
SELECT person_id, question, answer, start_datetime
FROM cb_review_survey
WHERE question IN ('Marital Status: Current Marital Status', 'What is your current marital status?')
"
marital_raw <- download_data(query_marital)

marital_latest <- marital_raw %>%
  filter(person_id %in% phq9_ids) %>%
  filter(!answer %in% c("PMI: Prefer Not To Answer", "PMI: Skip", "Prefer not to answer")) %>%
  mutate(
    marital_collapsed = case_when(
      answer %in% c("Current Marital Status: Married", "Married") ~ "Married/Partnered",
      answer %in% c("Current Marital Status: Never Married", "Never married") ~ "Never Married",
      answer %in% c("Current Marital Status: Divorced", "Divorced",
                    "Current Marital Status: Widowed", "Widowed",
                    "Current Marital Status: Separated", "Separated") ~ "Divorced/Widowed/Separated",
      TRUE ~ NA_character_
    )
  ) %>%
  filter(!is.na(marital_collapsed)) %>%
  group_by(person_id) %>%
  filter(start_datetime == max(start_datetime)) %>%
  slice(1) %>% ungroup() %>%
  select(person_id, marital_collapsed)

query_household = "
SELECT person_id, answer, start_datetime
FROM cb_review_survey
WHERE question = 'Living Situation: How Many People'
"
household_raw <- download_data(query_household)

household_clean <- household_raw %>%
  filter(person_id %in% phq9_ids) %>%
  filter(!answer %in% c("PMI: Skip", "Response removed due to invalid value")) %>%
  mutate(household_size = case_when(
    answer == "11 or more household members" ~ 11,
    TRUE ~ suppressWarnings(as.numeric(answer))
  )) %>%
  filter(!is.na(household_size)) %>%
  group_by(person_id) %>%
  filter(start_datetime == max(start_datetime)) %>%
  slice(1) %>% ungroup() %>%
  select(person_id, household_size)

query_bmi = "
SELECT person_id, measurement_datetime, value_as_number
FROM measurement
WHERE measurement_concept_id IN (SELECT concept_id FROM concept WHERE concept_code = '39156-5')
AND value_as_number IS NOT NULL
"
bmi_raw <- download_data(query_bmi)

bmi_clean <- bmi_raw %>%
  filter(person_id %in% phq9_ids) %>%
  filter(value_as_number >= 10 & value_as_number <= 80) %>%
  group_by(person_id) %>%
  filter(measurement_datetime == max(measurement_datetime)) %>%
  slice(1) %>% ungroup() %>%
  select(person_id, bmi = value_as_number)

covariates_extra <- demographics_clean %>%
  left_join(marital_latest, by = "person_id") %>%
  left_join(household_clean, by = "person_id") %>%
  left_join(bmi_clean, by = "person_id")

cat("=== Part 4 complete: Demographics cohort =", nrow(covariates_extra), "===\n\n")


# ============================================================
# PART 5: COMBINE + FULL-COVARIATE COMPLETE-CASE SETS
# ============================================================
analysis_data_v2 <- phq9_total_v2 %>%
  inner_join(blood_wide, by = "person_id") %>%
  inner_join(sdoh_wide, by = "person_id") %>%
  inner_join(covariates_extra, by = "person_id") %>%
  mutate(
    sex_label = factor(sex_label, levels = c("Male", "Female")),
    race_ethnicity_label = factor(race_ethnicity_label,
                                   levels = c("Non-Hispanic White", "Hispanic",
                                              "Non-Hispanic Black", "Non-Hispanic Asian",
                                              "Other/Multi-racial")),
    marital_collapsed = factor(marital_collapsed,
                                levels = c("Married/Partnered", "Never Married",
                                           "Divorced/Widowed/Separated")),
    education_level_f = factor(education_level, levels = c(4, 3, 2, 1),
                                labels = c("College Degree+", "Some College",
                                           "HS/GED", "Less than HS"))
  )

cat("=== Part 5a: Combined cohort =", nrow(analysis_data_v2), "===\n\n")

model_a_full_v2 <- analysis_data_v2 %>%
  filter(!is.na(wbc) & !is.na(nlr) &
         !is.na(age) & !is.na(sex_label) & !is.na(race_ethnicity_label) &
         !is.na(marital_collapsed) & !is.na(household_size) & !is.na(bmi) &
         !is.na(hemoglobin) & !is.na(platelet) &
         !is.na(income_level) & !is.na(education_level_f)) %>%
  mutate(across(c(sex_label, race_ethnicity_label, marital_collapsed, education_level_f), droplevels))

model_b_full_v2 <- analysis_data_v2 %>%
  filter(!is.na(neutrophil) & !is.na(lymphocyte) & !is.na(monocyte) & !is.na(eosinophil) &
         !is.na(age) & !is.na(sex_label) & !is.na(race_ethnicity_label) &
         !is.na(marital_collapsed) & !is.na(household_size) & !is.na(bmi) &
         !is.na(hemoglobin) & !is.na(platelet) &
         !is.na(income_level) & !is.na(education_level_f)) %>%
  mutate(across(c(sex_label, race_ethnicity_label, marital_collapsed, education_level_f), droplevels))

cat("=== Part 5b: Model A complete cases =", nrow(model_a_full_v2), "\n")
cat("=== Part 5b: Model B complete cases =", nrow(model_b_full_v2), "===\n\n")


# ============================================================
# PART 6: VALIDATION IN AN INDEPENDENT COHORT (AoU 80% train -> 20% test)
# (formerly called "External Validation 1" — renamed per Meiling's suggestion:
#  this is internal-style validation, just carried out in a different cohort)
# ============================================================
set.seed(42)
train_idx_a <- createDataPartition(model_a_full_v2$depression_label, p = 0.8, list = FALSE, times = 1)
train_a <- model_a_full_v2[train_idx_a, ]
test_a  <- model_a_full_v2[-train_idx_a, ]

model_a_split <- glm(
  depression_label ~ age + sex_label + race_ethnicity_label +
                      education_level_f + marital_collapsed + household_size +
                      income_level + bmi + hemoglobin + platelet + wbc + nlr,
  data = train_a, family = binomial()
)
pred_a_test <- predict(model_a_split, newdata = test_a, type = "response")
roc_a_test  <- roc(test_a$depression_label, pred_a_test, quiet = TRUE)
auc_a_test  <- as.numeric(auc(roc_a_test))
ci_a_test   <- ci.auc(roc_a_test)

cat("*** Model A - VALIDATION IN AN INDEPENDENT COHORT (AoU) TEST AUC:", round(auc_a_test, 4),
    "| 95% CI:", round(ci_a_test[1], 4), "-", round(ci_a_test[3], 4), "***\n")

set.seed(42)
train_idx_b <- createDataPartition(model_b_full_v2$depression_label, p = 0.8, list = FALSE, times = 1)
train_b <- model_b_full_v2[train_idx_b, ]
test_b  <- model_b_full_v2[-train_idx_b, ]

model_b_split <- glm(
  depression_label ~ age + sex_label + race_ethnicity_label +
                      education_level_f + marital_collapsed + household_size +
                      income_level + bmi + hemoglobin + platelet +
                      neutrophil + lymphocyte + monocyte + eosinophil,
  data = train_b, family = binomial()
)
pred_b_test <- predict(model_b_split, newdata = test_b, type = "response")
roc_b_test  <- roc(test_b$depression_label, pred_b_test, quiet = TRUE)
auc_b_test  <- as.numeric(auc(roc_b_test))
ci_b_test   <- ci.auc(roc_b_test)

cat("*** Model B - VALIDATION IN AN INDEPENDENT COHORT (AoU) TEST AUC:", round(auc_b_test, 4),
    "| 95% CI:", round(ci_b_test[1], 4), "-", round(ci_b_test[3], 4), "***\n\n")

cat("========== VALIDATION SUMMARY ==========\n")
cat("Internal Validation (NHANES 80/20):                 Model A = 0.7156 | Model B = 0.7168\n")
cat("Validation in an Independent Cohort (AoU 80/20):    Model A =", round(auc_a_test,4),
    "| Model B =", round(auc_b_test,4), "\n")
cat("Cross-Cohort External Validation (NHANES->AoU 100%): Model A = 0.6768 | Model B = 0.6784\n\n")


# ============================================================
# PART 7: SUICIDALITY OUTCOME (PHQ-9 Q9, depressed individuals only)
# ============================================================
q9_scores <- phq9_scores_dedup %>%
  filter(grepl("better off dead", question, ignore.case = TRUE)) %>%
  select(person_id, q9_score = score)

suicidality_data <- phq9_total_v2 %>%
  filter(depression_label == 1) %>%
  left_join(q9_scores, by = "person_id") %>%
  filter(!is.na(q9_score)) %>%
  mutate(suicidal_ideation = ifelse(q9_score > 0, 1, 0))

cat("=== Part 7a: Depressed individuals with Q9 data =", nrow(suicidality_data), "\n")
cat("=== Part 7a: Suicidal ideation prevalence among depressed =",
    round(mean(suicidality_data$suicidal_ideation) * 100, 1), "% (NHANES: 28.6%) ===\n\n")

suicidality_full <- suicidality_data %>%
  select(person_id, suicidal_ideation) %>%
  inner_join(analysis_data_v2 %>% select(-depression_label, -phq9_total, -n_questions),
             by = "person_id")

suicidality_model_a <- suicidality_full %>%
  filter(!is.na(wbc) & !is.na(nlr) &
         !is.na(age) & !is.na(sex_label) & !is.na(race_ethnicity_label) &
         !is.na(marital_collapsed) & !is.na(household_size) & !is.na(bmi) &
         !is.na(hemoglobin) & !is.na(platelet) &
         !is.na(income_level) & !is.na(education_level_f)) %>%
  mutate(across(c(sex_label, race_ethnicity_label, marital_collapsed, education_level_f), droplevels))

suicidality_model_b <- suicidality_full %>%
  filter(!is.na(neutrophil) & !is.na(lymphocyte) & !is.na(monocyte) & !is.na(eosinophil) &
         !is.na(age) & !is.na(sex_label) & !is.na(race_ethnicity_label) &
         !is.na(marital_collapsed) & !is.na(household_size) & !is.na(bmi) &
         !is.na(hemoglobin) & !is.na(platelet) &
         !is.na(income_level) & !is.na(education_level_f)) %>%
  mutate(across(c(sex_label, race_ethnicity_label, marital_collapsed, education_level_f), droplevels))

cat("=== Part 7b: Suicidality Model A complete cases =", nrow(suicidality_model_a), "\n")
cat("=== Part 7b: Suicidality Model B complete cases =", nrow(suicidality_model_b), "===\n\n")


# ============================================================
# PART 8: BLOCK-WISE ROC FIGURES (depression + suicidality)
# ============================================================
block_colors <- c(
  "Demographics"          = "#E69F00",
  "+ SDOH"                = "#0072B2",
  "+ Blood-count markers" = "#009E73"
)

build_block_rocs <- function(data, block1_formula, block2_formula, block3_formula) {
  m1 <- glm(as.formula(block1_formula), data = data, family = binomial())
  m2 <- glm(as.formula(block2_formula), data = data, family = binomial())
  m3 <- glm(as.formula(block3_formula), data = data, family = binomial())

  roc1 <- roc(m1$y, m1$fitted.values, quiet = TRUE)
  roc2 <- roc(m2$y, m2$fitted.values, quiet = TRUE)
  roc3 <- roc(m3$y, m3$fitted.values, quiet = TRUE)

  auc1 <- round(as.numeric(auc(roc1)), 3)
  auc2 <- round(as.numeric(auc(roc2)), 3)
  auc3 <- round(as.numeric(auc(roc3)), 3)

  df1 <- data.frame(fpr = 1 - roc1$specificities, tpr = roc1$sensitivities,
                     Block = paste0("Block 1 (Demographics) (AUC=", auc1, ")"), Block_base = "Block 1 (Demographics)")
  df2 <- data.frame(fpr = 1 - roc2$specificities, tpr = roc2$sensitivities,
                     Block = paste0("Block 2 (+ Socioeconomic) (AUC=", auc2, ")"), Block_base = "Block 2 (+ Socioeconomic)")
  df3 <- data.frame(fpr = 1 - roc3$specificities, tpr = roc3$sensitivities,
                     Block = paste0("Block 3 (+ Biomarkers) (AUC=", auc3, ")"), Block_base = "Block 3 (+ Biomarkers)")

  list(plot_data = bind_rows(df1, df2, df3), aucs = c(Block1 = auc1, Block2 = auc2, Block3 = auc3))
}

plot_block_roc <- function(roc_result, title_text) {
  ggplot(roc_result$plot_data, aes(x = fpr, y = tpr, color = Block_base, group = Block)) +
    geom_step(size = 1) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "black") +
    scale_color_manual(values = block_colors, labels = unique(roc_result$plot_data$Block)) +
    labs(title = title_text, x = "False Positive Rate", y = "True Positive Rate", color = NULL) +
    coord_equal() +
    theme_minimal(base_size = 12) +
    theme(plot.title = element_text(face = "bold", hjust = 0.5, size = 13),
          legend.position = "bottom", legend.direction = "vertical")
}

# ---- DEPRESSION figure ----
dep_block1 <- "depression_label ~ age + sex_label + race_ethnicity_label"
dep_block2 <- paste(dep_block1, "+ education_level_f + marital_collapsed + household_size + income_level")
dep_block3 <- paste(dep_block2, "+ bmi + hemoglobin + platelet + wbc + nlr")

dep_roc_aou <- build_block_rocs(model_a_full_v2, dep_block1, dep_block2, dep_block3)
fig_dep_aou <- plot_block_roc(dep_roc_aou, "All of Us: Depression - Block-wise ROC (Model A)")
print(fig_dep_aou)
ggsave("Figure_AoU_Depression_BlockROC.png", fig_dep_aou, width = 7, height = 7.5, dpi = 300)
cat("=== Part 8a: Depression block AUCs (AoU):", dep_roc_aou$aucs, "===\n\n")

# ---- SUICIDALITY figure ----
suic_block1 <- "suicidal_ideation ~ age + sex_label + race_ethnicity_label"
suic_block2 <- paste(suic_block1, "+ education_level_f + marital_collapsed + household_size + income_level")
suic_block3 <- paste(suic_block2, "+ bmi + hemoglobin + platelet + wbc + nlr")

suic_roc_aou <- build_block_rocs(suicidality_model_a, suic_block1, suic_block2, suic_block3)
fig_suic_aou <- plot_block_roc(suic_roc_aou, "All of Us: Suicidal Ideation - Block-wise ROC (Model A)")
print(fig_suic_aou)
ggsave("Figure_AoU_Suicidality_BlockROC.png", fig_suic_aou, width = 7, height = 7.5, dpi = 300)
cat("=== Part 8b: Suicidality block AUCs (AoU):", suic_roc_aou$aucs, "(NHANES range: 0.572-0.585) ===\n\n")


# ============================================================
# PART 9: OR/CI TABLES (depression + suicidality)
# ============================================================
make_or_table <- function(model, model_label) {
  tidy(model, conf.int = TRUE, exponentiate = TRUE) %>%
    filter(term != "(Intercept)") %>%
    transmute(
      Model = model_label, Variable = term,
      OR = round(estimate, 3),
      `95% CI Lower` = round(conf.low, 3),
      `95% CI Upper` = round(conf.high, 3),
      `p-value` = ifelse(p.value < 0.001, "<0.001", sprintf("%.3f", p.value))
    )
}

model_a_full_glm <- glm(
  depression_label ~ age + sex_label + race_ethnicity_label +
                      education_level_f + marital_collapsed + household_size +
                      income_level + bmi + hemoglobin + platelet + wbc + nlr,
  data = model_a_full_v2, family = binomial()
)
model_b_full_glm <- glm(
  depression_label ~ age + sex_label + race_ethnicity_label +
                      education_level_f + marital_collapsed + household_size +
                      income_level + bmi + hemoglobin + platelet +
                      neutrophil + lymphocyte + monocyte + eosinophil,
  data = model_b_full_v2, family = binomial()
)
suic_model_a_glm <- glm(
  suicidal_ideation ~ age + sex_label + race_ethnicity_label +
                       education_level_f + marital_collapsed + household_size +
                       income_level + bmi + hemoglobin + platelet + wbc + nlr,
  data = suicidality_model_a, family = binomial()
)
suic_model_b_glm <- glm(
  suicidal_ideation ~ age + sex_label + race_ethnicity_label +
                       education_level_f + marital_collapsed + household_size +
                       income_level + bmi + hemoglobin + platelet +
                       neutrophil + lymphocyte + monocyte + eosinophil,
  data = suicidality_model_b, family = binomial()
)

or_table_all <- bind_rows(
  make_or_table(model_a_full_glm, "Depression - Model A (WBC+NLR)"),
  make_or_table(model_b_full_glm, "Depression - Model B (Individual cells)"),
  make_or_table(suic_model_a_glm, "Suicidality - Model A (WBC+NLR)"),
  make_or_table(suic_model_b_glm, "Suicidality - Model B (Individual cells)")
)

print(or_table_all, n = 100)
write.csv(or_table_all, "Table_AoU_OR_CI_AllModels.csv", row.names = FALSE)
cat("=== Part 9 complete: Saved Table_AoU_OR_CI_AllModels.csv ===\n\n")


# ============================================================
# PART 10: TABLE 1 - SAMPLE CHARACTERISTICS
# ============================================================
make_table1 <- function(data) {
  cont_vars <- c("age", "bmi", "household_size", "hemoglobin", "platelet", "wbc", "nlr")
  cat_vars  <- c("sex_label", "race_ethnicity_label", "education_level_f", "marital_collapsed")

  cont_summary <- map_dfr(cont_vars, function(v) {
    data %>%
      group_by(depression_label) %>%
      summarise(mean_val = mean(.data[[v]], na.rm = TRUE),
                sd_val = sd(.data[[v]], na.rm = TRUE), .groups = "drop") %>%
      mutate(Variable = v, Summary = sprintf("%.2f (%.2f)", mean_val, sd_val)) %>%
      select(Variable, depression_label, Summary)
  })

  cat_summary <- map_dfr(cat_vars, function(v) {
    data %>%
      group_by(depression_label, .data[[v]]) %>%
      summarise(n = n(), .groups = "drop") %>%
      group_by(depression_label) %>%
      mutate(pct = round(100 * n / sum(n), 1)) %>%
      ungroup() %>%
      transmute(Variable = paste0(v, ": ", .data[[v]]), depression_label,
                Summary = sprintf("%d (%.1f%%)", n, pct))
  })

  bind_rows(cont_summary, cat_summary) %>%
    pivot_wider(names_from = depression_label, values_from = Summary, names_prefix = "Depression_")
}

table1_aou <- make_table1(analysis_data_v2)
print(table1_aou, n = 50)
write.csv(table1_aou, "Table1_AllofUs_SampleCharacteristics.csv", row.names = FALSE)
cat("=== Part 10 complete: Saved Table1_AllofUs_SampleCharacteristics.csv ===\n\n")

cat("\n\n========== ALL OF US PIPELINE FULLY COMPLETE ==========\n")
cat("Files saved to current working directory (check getwd() if unsure):\n")
cat("  - Figure_AoU_Depression_BlockROC.png\n")
cat("  - Figure_AoU_Suicidality_BlockROC.png\n")
cat("  - Table_AoU_OR_CI_AllModels.csv\n")
cat("  - Table1_AllofUs_SampleCharacteristics.csv\n")
