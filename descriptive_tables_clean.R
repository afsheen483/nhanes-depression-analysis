# ============================================================
# FILE: descriptive_tables.R
# PROJECT: NHANES Survey-Weighted Analysis
# PURPOSE: Survey-Weighted Descriptive Tables
#
# TABLE 1: Depressed vs Non-Depressed
# TABLE 2: Suicidal vs Non-Suicidal (depressed subset only)
#
# STATISTICAL TESTS:
#   Continuous variables:  svyttest()  — weighted t-test
#   Categorical variables: svychisq() — weighted chi-square
#
# NOTE: Run all_models.R first to create df_clean, 
#       nhanes_design, and svy_suicidal in memory
# ============================================================

library(survey)
library(tidyverse)


# ============================================================
# STEP 1: Verify Required Objects Exist in Memory
# ============================================================

if (!exists("df_clean"))      stop("df_clean not found — run all_models.R first")
if (!exists("nhanes_design")) stop("nhanes_design not found — run all_models.R first")
if (!exists("svy_suicidal"))  stop("svy_suicidal not found — run all_models.R first")

cat("All required objects found. Proceeding...\n")


# ============================================================
# STEP 2: Rebuild Survey Designs with Recoded Variables
# ------------------------------------------------------------
# Rebuilding ensures recoded variables (marital_collapsed,
# education_collapsed, sex_label, race_label) are reflected
# in the survey design objects
# ============================================================

nhanes_design <- svydesign(
  id      = ~SDMVPSU,
  strata  = ~SDMVSTRA,
  weights = ~weight_adj,
  data    = df_clean,
  nest    = TRUE
)

depressed_only <- subset(df_clean, depression_label == 1)
depressed_only$suicidal <- ifelse(
  depressed_only$suicide_q9 > 0, 1, 0)

svy_suicidal <- svydesign(
  ids     = ~SDMVPSU,
  strata  = ~SDMVSTRA,
  weights = ~WTMEC2YR,
  nest    = TRUE,
  data    = depressed_only
)

cat("Survey designs rebuilt with recoded variables!\n")


# ============================================================
# HELPER: Continuous Variable Row
# ------------------------------------------------------------
# Returns survey-weighted mean (SD) for each group
# and a weighted t-test p-value
# ============================================================

weighted_cont_row <- function(var, group_var, design) {
  formula_str   <- as.formula(paste("~", var))
  group_formula <- as.formula(paste("~", group_var))

  means <- svyby(formula_str, group_formula,
                 design, svymean, na.rm = TRUE)
  sds   <- svyby(formula_str, group_formula,
                 design, svyvar,  na.rm = TRUE)

  m0 <- round(means[means[[group_var]] == 0, var], 3)
  s0 <- round(sqrt(sds[sds[[group_var]] == 0, var]), 3)
  m1 <- round(means[means[[group_var]] == 1, var], 3)
  s1 <- round(sqrt(sds[sds[[group_var]] == 1, var]), 3)

  pv <- tryCatch(
    round(svyttest(
      as.formula(paste(var, "~", group_var)),
      design)$p.value, 4),
    error = function(e) NA
  )

  data.frame(
    Variable       = var,
    Type           = "Continuous",
    Group0_Mean_SD = paste0(m0, " (", s0, ")"),
    Group1_Mean_SD = paste0(m1, " (", s1, ")"),
    P_Value        = pv,
    stringsAsFactors = FALSE
  )
}


# ============================================================
# HELPER: Categorical Variable Row
# ------------------------------------------------------------
# Returns survey-weighted percentage for each category level
# and a weighted chi-square p-value
# ============================================================

weighted_cat_row <- function(var, group_var, design) {
  cross_formula <- as.formula(paste("~", var, "+", group_var))

  tryCatch({
    chi  <- svychisq(cross_formula, design,
                     statistic = "Chisq")
    pv   <- round(chi$p.value, 4)
    lvls <- levels(design$variables[[var]])
    lvls <- lvls[!is.na(lvls)]

    d0 <- subset(design,
                 design$variables[[group_var]] == 0)
    d1 <- subset(design,
                 design$variables[[group_var]] == 1)

    get_pct <- function(d, lv) {
      tryCatch({
        tbl <- svytable(as.formula(paste("~", var)), d)
        round(tbl[as.character(lv)] / sum(tbl) * 100, 1)
      }, error = function(e) NA)
    }

    rows <- lapply(lvls, function(lv) {
      data.frame(
        Variable       = as.character(lv),
        Type           = "Categorical",
        Group0_Mean_SD = paste0(get_pct(d0, lv), "%"),
        Group1_Mean_SD = paste0(get_pct(d1, lv), "%"),
        P_Value        = ifelse(lv == lvls[1], pv, ""),
        stringsAsFactors = FALSE
      )
    })

    do.call(rbind, rows)

  }, error = function(e) {
    cat("  ERROR in", var, ":", conditionMessage(e), "\n")
    data.frame(
      Variable       = var,
      Type           = "Categorical",
      Group0_Mean_SD = "Error",
      Group1_Mean_SD = "Error",
      P_Value        = NA,
      stringsAsFactors = FALSE
    )
  })
}


# ============================================================
# HELPER: Build Complete Descriptive Table
# ------------------------------------------------------------
# Combines continuous and categorical rows into one table
# Column headers include group labels and sample sizes
# ============================================================

build_table <- function(design, group_var,
                        group0_label, group1_label,
                        cont_vars, cat_vars) {
  n0 <- sum(design$variables[[group_var]] == 0,
            na.rm = TRUE)
  n1 <- sum(design$variables[[group_var]] == 1,
            na.rm = TRUE)
  cat("N (", group0_label, "):", n0, "\n")
  cat("N (", group1_label, "):", n1, "\n")

  cont_rows <- lapply(cont_vars, function(v) {
    cat("  Continuous:", v, "\n")
    weighted_cont_row(v, group_var, design)
  })

  cat_rows <- lapply(cat_vars, function(v) {
    cat("  Categorical:", v, "\n")
    weighted_cat_row(v, group_var, design)
  })

  tbl <- do.call(rbind, c(cont_rows, cat_rows))
  colnames(tbl) <- c(
    "Variable", "Type",
    paste0(group0_label, " (n=", n0, ")"),
    paste0(group1_label, " (n=", n1, ")"),
    "P_Value"
  )
  return(tbl)
}


# ============================================================
# STEP 3: Define Variable Lists for Tables
# ============================================================

cont_vars_tbl <- c(
  "age", "bmi",
  "hemoglobin", "platelet",
  "wbc", "nlr",
  "lymphocyte", "monocyte", "neutrophil", "eosinophil",
  "income_ratio", "household_size"
)

cat_vars_tbl <- c(
  "sex_label", "race_label",
  "education_collapsed", "marital_collapsed"
)


# ============================================================
# TABLE 1: Depressed vs Non-Depressed
# ============================================================

cat("\n========== TABLE 1: Depressed vs Non-Depressed ==========\n")

table1 <- build_table(
  design       = nhanes_design,
  group_var    = "depression_label",
  group0_label = "Non-Depressed",
  group1_label = "Depressed",
  cont_vars    = cont_vars_tbl,
  cat_vars     = cat_vars_tbl
)

print(table1, row.names = FALSE)
write.csv(table1,
          "D:/GA & thesis/Table1_Depressed_vs_NonDepressed.csv",
          row.names = FALSE)
cat("Table 1 saved!\n")


# ============================================================
# TABLE 2: Suicidal vs Non-Suicidal (Depressed Only)
# ============================================================

cat("\n========== TABLE 2: Suicidal vs Non-Suicidal ==========\n")

table2 <- build_table(
  design       = svy_suicidal,
  group_var    = "suicidal",
  group0_label = "Non-Suicidal",
  group1_label = "Suicidal",
  cont_vars    = cont_vars_tbl,
  cat_vars     = cat_vars_tbl
)

print(table2, row.names = FALSE)
write.csv(table2,
          "D:/GA & thesis/Table2_Suicidal_vs_NonSuicidal.csv",
          row.names = FALSE)
cat("Table 2 saved!\n")

cat("\n========== ALL DONE ==========\n")
