#############################################################################
# AoU — REBUILD CORE DATA ONLY (Parts 0-5)
#
# Use this whenever the AoU Verily Workbench R session has restarted and
# you just need analysis_data_v2 / model_a_full_v2 / model_b_full_v2 back
# in memory — without re-running the full pipeline (figures, tables, etc.
# from 01_AoU_Master_Pipeline.R Parts 6-10).
#
# After running this, exists("analysis_data_v2") should return TRUE.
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

cat("\n========== CORE DATA REBUILT ==========\n")
cat("analysis_data_v2, model_a_full_v2, model_b_full_v2 are now in memory.\n")
cat("You can now run: Parts 6-10 of 01_AoU_Master_Pipeline.R,\n")
cat("or 05b_AoU_side_cross_cohort_100pct.R, or 04b_AoU_side_external_validation_80pct.R\n")
