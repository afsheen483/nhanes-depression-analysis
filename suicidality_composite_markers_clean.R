# ============================================================
# FILE: suicidality_composite_markers.R
# PROJECT: NHANES Survey-Weighted Analysis
# PURPOSE: Composite Inflammatory Marker Analysis — Suicidality
#
# MARKERS EXAMINED:
#   SII  = (Platelet x Neutrophil) / Lymphocyte
#          Systemic Immune-Inflammation Index
#          Originally developed for cancer prognosis;
#          gaining traction in psychiatric literature
#
#   SIRI = (Neutrophil x Monocyte) / Lymphocyte 
#          Systemic Inflammation Response Index
#          Captures chronic systemic inflammation
#
#   NLR  = Neutrophil / Lymphocyte
#          Neutrophil-to-Lymphocyte Ratio
#          Most commonly reported inflammatory ratio
#          in depression literature
#
#   PLR  = Platelet / Lymphocyte
#          Platelet-to-Lymphocyte Ratio
#          Platelet-based inflammation marker
#
#   MLR  = Monocyte / Lymphocyte
#          Monocyte-to-Lymphocyte Ratio
#          Chronic inflammation marker
#
# APPROACH:
#   1. Magnitude comparison: weighted mean + % difference
#      between suicidal and non-suicidal groups
#   2. Unadjusted odds ratios for each marker individually
#   3. VIF check to confirm markers cannot be modeled together
#   4. Adjusted models: each marker with full covariate set
#
# RESULT SUMMARY:
#   None of the composite markers showed meaningful signal
#   for suicidality. This contrasts with depression findings
#   where SII (+9.04%) and SIRI (+7.73%) were significant.
#   This supports the conclusion that inflammatory pathways
#   are more relevant to depression than suicidal ideation.
#
# NOTE: Requires df_clean from all_models.R
# ============================================================

library(survey)
library(pROC)
library(car)
library(tidyverse)

# Set lonely PSU option — required for NHANES subgroup analysis
options(survey.lonely.psu = "adjust")


# ============================================================
# STEP 1: Create Suicidal Subset with Composite Markers
# ------------------------------------------------------------
# Restrict to depressed individuals only.
# Calculate suicidal outcome from PHQ-9 Question 9 > 0.
# Calculate all five composite inflammatory markers.
# Filter complete cases to prevent AUC length mismatch errors.
# ============================================================

depressed_only <- df_clean %>%
  filter(depression_label == 1) %>%
  mutate(
    suicidal = ifelse(suicide_q9 > 0, 1, 0),

    # NLR: higher values indicate more inflammation
    # relative to adaptive immune defense
    nlr_calc  = neutrophil / lymphocyte,

    # PLR: platelet-based systemic inflammation marker
    plr_calc  = platelet / lymphocyte,

    # MLR: reflects chronic monocyte-driven inflammation
    mlr_calc  = monocyte / lymphocyte,

    # SII: combines innate immune cells and platelets;
    # captures both inflammatory and thrombotic activity
    sii_calc  = (platelet * neutrophil) / lymphocyte,

    # SIRI: focuses on neutrophil and monocyte activity
    # relative to lymphocyte-mediated adaptive immunity
    siri_calc = (neutrophil * monocyte) / lymphocyte
  ) %>%
  filter(!is.na(suicidal)) %>%
  filter(
    !is.na(neutrophil), !is.na(lymphocyte),
    !is.na(monocyte),   !is.na(platelet),
    !is.na(nlr_calc),   !is.na(plr_calc),
    !is.na(mlr_calc),   !is.na(sii_calc),
    !is.na(siri_calc),
    !is.na(age),        !is.na(race_label),
    !is.na(sex_label),
    !is.na(education_collapsed), !is.na(income_ratio),
    !is.na(marital_collapsed),   !is.na(household_size),
    !is.na(bmi),        !is.na(hemoglobin)
  )

cat("=== Suicidality Sample (Complete Cases) ===\n")
cat("Total depressed:", nrow(depressed_only), "\n")
cat("Suicidal (1):   ", sum(depressed_only$suicidal == 1), "\n")
cat("Non-Suicidal (0):", sum(depressed_only$suicidal == 0), "\n")


# ============================================================
# STEP 2: Create Survey Design Object
# ------------------------------------------------------------
# NHANES uses a complex multistage cluster sampling design.
# WTMEC2YR is used for the depressed/suicidal subset
# as it corresponds to the mobile examination center weights.
# ============================================================

nhanes_design <- update(nhanes_design,
                        nlr_calc  = neutrophil / lymphocyte,
                        plr_calc  = platelet / lymphocyte,
                        mlr_calc  = monocyte / lymphocyte,
                        sii_calc  = (platelet * neutrophil) / lymphocyte,
                        siri_calc = (neutrophil * monocyte) / lymphocyte
)
svy_sui <- subset(nhanes_design, SEQN %in% depressed_only$SEQN)

cat("\nSurvey design ready!\n")


# ============================================================
# STEP 3: Magnitude Comparison — Suicidal vs Non-Suicidal
# ------------------------------------------------------------
# Survey-weighted means for each group are compared.
# Percent difference quantifies the magnitude of difference.
# svyttest() provides a survey-adjusted p-value.
# ============================================================

cat("\n=== MAGNITUDE COMPARISON: Suicidal vs Non-Suicidal ===\n")
cat(sprintf("%-8s  %12s  %12s  %8s  %8s\n",
            "Marker", "Non-Suicidal", "Suicidal",
            "% Diff", "p-value"))
cat(rep("-", 55), "\n", sep = "")

markers <- list(
  list(var = "sii_calc",  name = "SII"),
  list(var = "siri_calc", name = "SIRI"),
  list(var = "nlr_calc",  name = "NLR"),
  list(var = "plr_calc",  name = "PLR"),
  list(var = "mlr_calc",  name = "MLR")
)

magnitude_results <- list()

for (m in markers) {

  formula_var <- as.formula(paste0("~", m$var))

  # Survey-weighted group means
  group_means <- svyby(formula_var, ~suicidal,
                       svy_sui, svymean, na.rm = TRUE)
  mean_0 <- group_means[group_means$suicidal == 0, m$var]
  mean_1 <- group_means[group_means$suicidal == 1, m$var]

  # Percent difference: (suicidal - non-suicidal) / non-suicidal
  pct_diff <- ((mean_1 - mean_0) / mean_0) * 100

  # Survey-weighted t-test
  ttest_formula <- as.formula(paste0(m$var, " ~ suicidal"))
  ttest <- svyttest(ttest_formula, svy_sui)
  pval  <- ttest$p.value

  cat(sprintf("%-8s  %12.3f  %12.3f  %+7.2f%%  %8.4f\n",
              m$name, mean_0, mean_1, pct_diff, pval))

  magnitude_results[[m$name]] <- list(
    mean_0   = mean_0,
    mean_1   = mean_1,
    pct_diff = pct_diff,
    pval     = pval
  )
}


# ============================================================
# STEP 4: Unadjusted Odds Ratios
# ------------------------------------------------------------
# Each marker modeled separately with no covariates.
# Shows raw (unadjusted) association with suicidality.
# ============================================================

cat("\n=== UNADJUSTED ODDS RATIOS ===\n")
cat(sprintf("%-8s  %8s  %20s  %8s\n",
            "Marker", "OR", "95% CI", "p-value"))
cat(rep("-", 50), "\n", sep = "")

or_results <- list()

for (m in markers) {

  formula_glm <- as.formula(paste0("suicidal ~ ", m$var))

  model_uni <- svyglm(formula_glm,
                      design = svy_sui,
                      family = quasibinomial())

  coef_val <- summary(model_uni)$coefficients[2, ]
  ci_vals  <- confint(model_uni)[2, ]

  or_val <- exp(coef_val[1])
  ci_lo  <- exp(ci_vals[1])
  ci_hi  <- exp(ci_vals[2])
  pval   <- coef_val[4]

  cat(sprintf("%-8s  %8.3f  (%6.3f - %6.3f)  %8.4f\n",
              m$name, or_val, ci_lo, ci_hi, pval))

  or_results[[m$name]] <- list(
    or   = or_val,
    lo   = ci_lo,
    hi   = ci_hi,
    pval = pval
  )
}


# ============================================================
# STEP 5: VIF Check — Confirm Markers Cannot Be Combined
# ------------------------------------------------------------
# All five markers share component variables (neutrophil,
# lymphocyte, platelet, monocyte), creating high collinearity
# when included together. VIF confirms they must be modeled
# separately.
# ============================================================

cat("\n=== VIF CHECK: All Composite Markers in Same Model ===\n")
cat("Expected: high VIF — confirms markers cannot be combined\n\n")

model_all_markers <- svyglm(
  suicidal ~ sii_calc + siri_calc +
    nlr_calc + plr_calc + mlr_calc,
  design = svy_sui,
  family = quasibinomial()
)
print(round(car::vif(model_all_markers), 2))


# ============================================================
# STEP 6: Adjusted Models — Each Marker Individually
# ------------------------------------------------------------
# Each composite marker is tested in a fully adjusted model
# controlling for demographic and socioeconomic covariates.
# AUC is calculated for each specification to compare
# predictive performance.
# ============================================================

cat("\n=== ADJUSTED MODELS: Each Marker with Full Covariate Set ===\n")

adjusted_results <- data.frame()

for (m in markers) {

  formula_adj <- as.formula(paste0(
    "suicidal ~ age + sex_label + race_label +
     education_collapsed + income_ratio +
     marital_collapsed + household_size +
     bmi + hemoglobin + ", m$var
  ))

  model_adj <- svyglm(formula_adj,
                      design = svy_sui,
                      family = quasibinomial())

  coef_tbl   <- summary(model_adj)$coefficients
  ci_tbl     <- confint(model_adj)
  marker_row <- which(rownames(coef_tbl) == m$var)

  or_adj   <- exp(coef_tbl[marker_row, 1])
  lo_adj   <- exp(ci_tbl[marker_row, 1])
  hi_adj   <- exp(ci_tbl[marker_row, 2])
  pval_adj <- coef_tbl[marker_row, 4]

  # AUC for this adjusted specification
  pred    <- predict(model_adj, type = "response")
  roc_obj <- pROC::roc(depressed_only$suicidal,
                        as.numeric(pred), quiet = TRUE)
  auc_val <- round(as.numeric(pROC::auc(roc_obj)), 3)

  cat(sprintf(
    "%-8s  OR = %.3f (%.3f-%.3f)  p = %.4f  AUC = %.3f\n",
    m$name, or_adj, lo_adj, hi_adj, pval_adj, auc_val))

  adjusted_results <- bind_rows(
    adjusted_results,
    data.frame(
      Marker   = m$name,
      OR       = round(or_adj, 3),
      CI_Lower = round(lo_adj, 3),
      CI_Upper = round(hi_adj, 3),
      P_Value  = round(pval_adj, 4),
      AUC      = auc_val
    )
  )
}


# ============================================================
# STEP 7: Final Summary Table
# ============================================================

cat("\n")
cat("============================================================\n")
cat("SUICIDALITY COMPOSITE MARKERS — FINAL SUMMARY\n")
cat("============================================================\n")
cat(sprintf("%-8s  %10s  %10s  %8s  %10s  %8s\n",
            "Marker", "Non-Sui", "Suicidal",
            "% Diff", "Unadj. OR", "p-val"))
cat(rep("-", 60), "\n", sep = "")

for (m_name in names(magnitude_results)) {
  mag <- magnitude_results[[m_name]]
  orr <- or_results[[m_name]]
  cat(sprintf(
    "%-8s  %10.3f  %10.3f  %+7.2f%%  %10.3f  %8.4f\n",
    m_name,
    mag$mean_0, mag$mean_1,
    mag$pct_diff,
    orr$or,
    orr$pval))
}

cat(rep("=", 60), "\n", sep = "")

# Save adjusted model results
write.csv(
  adjusted_results,
  "D:/GA & thesis/Composite_Markers_Suicidality.csv",
  row.names = FALSE
)
cat("\nSaved: D:/GA & thesis/Composite_Markers_Suicidality.csv\n")
cat("\n Suicidality Composite Marker Analysis Complete!\n")
