# ============================================================
# FILE: NHANES_CORRECTED_Bootstrap.R
# PURPOSE: Properly separated Train/Test Bootstrap
#          FIXES: Bootstrap now ONLY on training data
#                 Test data remains INDEPENDENT (never resampled)
#
# MEILING'S CORRECTION:
#   "Bootstrap should only be applied to training data,
#    never to test data, which must remain independent
#    for unbiased evaluation."
#
# WHAT WAS WRONG BEFORE:
#   - We bootstrapped the FULL dataset
#   - Then predicted on the SAME full dataset
#   - This caused data leakage (some bootstrap samples
#     included the same data points we tested on)
#
# WHAT'S FIXED NOW:
#   1. Split data ONCE into Train (80%) / Test (20%)
#   2. Bootstrap resampling happens ONLY on Train data
#   3. Each bootstrap model is tested on the SAME
#      held-out Test set (never touched by bootstrap)
#   4. This gives unbiased, honest performance estimates
# ============================================================

library(survey)
library(pROC)
library(caret)
library(tidyverse)

options(survey.lonely.psu = "adjust")

cat("\n========== CORRECTED BOOTSTRAP (Train/Test Separated) ==========\n")

# ============================================================
# STEP 1: Prepare Data
# ============================================================

complete_vars <- c(
  "depression_label", "age", "sex_label", "race_label",
  "education_collapsed", "marital_collapsed",
  "household_size", "income_ratio",
  "bmi", "hemoglobin", "platelet",
  "wbc", "nlr", "lymphocyte", "monocyte", "neutrophil", "eosinophil",
  "SDMVPSU", "SDMVSTRA", "weight_adj"
)

df_cv <- df_clean %>%
  filter(if_all(all_of(complete_vars), ~!is.na(.)))

cat("Total N:", nrow(df_cv), "\n")

# ============================================================
# STEP 2: ONE-TIME Train/Test Split (held out, never touched again)
# ============================================================

set.seed(42)
train_idx <- createDataPartition(
  df_cv$depression_label,
  p = 0.8,
  list = FALSE,
  times = 1
)

df_train <- df_cv[train_idx, ]   # Bootstrap happens HERE only
df_test  <- df_cv[-train_idx, ]  # NEVER resampled, NEVER touched

cat("\n--- ONE-TIME SPLIT (held constant for all bootstraps) ---\n")
cat("Train N:", nrow(df_train), "| Depressed:", sum(df_train$depression_label), "\n")
cat("Test N: ", nrow(df_test),  "| Depressed:", sum(df_test$depression_label), "\n")
cat("\nTest set is now FROZEN — it will be used for evaluation only,\n")
cat("and will NEVER be resampled or included in any bootstrap sample.\n")

# ============================================================
# STEP 3: Model Formulas
# ============================================================

formula_A <- "depression_label ~ age + sex_label + race_label + 
              education_collapsed + marital_collapsed + 
              household_size + income_ratio + 
              bmi + hemoglobin + platelet + 
              wbc + nlr"

formula_B <- "depression_label ~ age + sex_label + race_label + 
              education_collapsed + marital_collapsed + 
              household_size + income_ratio + 
              bmi + hemoglobin + platelet + 
              lymphocyte + monocyte + neutrophil + eosinophil"

# ============================================================
# STEP 4: Fit Survey Model (helper)
# ============================================================

fit_survey_model <- function(data, formula_str) {
  design <- svydesign(
    id      = ~SDMVPSU,
    strata  = ~SDMVSTRA,
    weights = ~weight_adj,
    data    = data,
    nest    = TRUE
  )
  svyglm(as.formula(formula_str), design = design, family = quasibinomial())
}

# ============================================================
# STEP 5: CORRECTED Bootstrap Function
#   - Resamples ONLY df_train
#   - Always evaluates on the SAME frozen df_test
# ============================================================

bootstrap_train_test <- function(df_train, df_test, formula_str,
                                  outcome_var = "depression_label",
                                  n_boot = 1000, seed = 42) {
  set.seed(seed)

  boot_aucs <- numeric(n_boot)
  n_train   <- nrow(df_train)

  for (b in 1:n_boot) {
    if (b %% 100 == 0) cat("Bootstrap iteration:", b, "/", n_boot, "\n")

    # ---- Resample WITH replacement from TRAINING data ONLY ----
    boot_idx  <- sample(n_train, replace = TRUE)
    boot_data <- df_train[boot_idx, ]

    tryCatch({
      # ---- Fit model on bootstrap sample (from training data) ----
      model <- fit_survey_model(boot_data, formula_str)

      # ---- Evaluate on the FROZEN, INDEPENDENT test set ----
      pred_formula <- formula(model)
      pred_coef    <- coef(model)

      model_mat  <- model.matrix(pred_formula, data = df_test)
      common     <- intersect(names(pred_coef), colnames(model_mat))

      if (length(common) > 0) {
        lin_pred  <- model_mat[, common, drop = FALSE] %*% pred_coef[common]
        prob_pred <- 1 / (1 + exp(-lin_pred))

        roc_obj <- roc(df_test[[outcome_var]], as.numeric(prob_pred),
                        quiet = TRUE)
        boot_aucs[b] <- as.numeric(auc(roc_obj))
      } else {
        boot_aucs[b] <- NA
      }
    }, error = function(e) {
      boot_aucs[b] <- NA
    })
  }

  boot_aucs <- boot_aucs[!is.na(boot_aucs)]

  list(
    mean_auc   = mean(boot_aucs),
    median_auc = median(boot_aucs),
    sd_auc     = sd(boot_aucs),
    ci_lower   = quantile(boot_aucs, 0.025),
    ci_upper   = quantile(boot_aucs, 0.975),
    n_valid    = length(boot_aucs),
    all_aucs   = boot_aucs
  )
}

# ============================================================
# STEP 6: Run Corrected Bootstrap — Model A
# ============================================================

cat("\n\n========== MODEL A (WBC + NLR) — CORRECTED BOOTSTRAP ==========\n")
boot_A <- bootstrap_train_test(
  df_train = df_train,
  df_test  = df_test,
  formula_str = formula_A,
  n_boot = 1000,
  seed = 42
)

cat("\nModel A Results (evaluated on INDEPENDENT test set):\n")
cat("Mean AUC:   ", round(boot_A$mean_auc, 4), "\n")
cat("Median AUC: ", round(boot_A$median_auc, 4), "\n")
cat("SD AUC:     ", round(boot_A$sd_auc, 4), "\n")
cat("95% CI:     ", round(boot_A$ci_lower, 4), "-", round(boot_A$ci_upper, 4), "\n")
cat("Valid boots:", boot_A$n_valid, "/1000\n")

# ============================================================
# STEP 7: Run Corrected Bootstrap — Model B
# ============================================================

cat("\n\n========== MODEL B (Individual Cells) — CORRECTED BOOTSTRAP ==========\n")
boot_B <- bootstrap_train_test(
  df_train = df_train,
  df_test  = df_test,
  formula_str = formula_B,
  n_boot = 1000,
  seed = 42
)

cat("\nModel B Results (evaluated on INDEPENDENT test set):\n")
cat("Mean AUC:   ", round(boot_B$mean_auc, 4), "\n")
cat("Median AUC: ", round(boot_B$median_auc, 4), "\n")
cat("SD AUC:     ", round(boot_B$sd_auc, 4), "\n")
cat("95% CI:     ", round(boot_B$ci_lower, 4), "-", round(boot_B$ci_upper, 4), "\n")
cat("Valid boots:", boot_B$n_valid, "/1000\n")

# ============================================================
# STEP 8: Compare to Original (Biased) Approach
# ============================================================

cat("\n\n========== WHY THIS MATTERS ==========\n")
cat("OLD (incorrect) approach: bootstrapped FULL data,\n")
cat("                          tested on SAME full data\n")
cat("                          -> optimistic/biased AUC\n\n")
cat("NEW (correct) approach:   bootstrap TRAIN only,\n")
cat("                          test on INDEPENDENT held-out set\n")
cat("                          -> honest, unbiased AUC\n")
cat("                          -> typically slightly LOWER, which is expected\n")

# ============================================================
# STEP 9: Save Results
# ============================================================

boot_summary <- data.frame(
  Model        = c("Model A (WBC+NLR)", "Model B (Individual Cells)"),
  Mean_AUC     = c(boot_A$mean_auc, boot_B$mean_auc),
  Median_AUC   = c(boot_A$median_auc, boot_B$median_auc),
  SD_AUC       = c(boot_A$sd_auc, boot_B$sd_auc),
  CI_Lower     = c(boot_A$ci_lower, boot_B$ci_lower),
  CI_Upper     = c(boot_A$ci_upper, boot_B$ci_upper),
  N_Valid_Boots = c(boot_A$n_valid, boot_B$n_valid)
)

write.csv(boot_summary,
          "D:/GA & thesis/Corrected_Bootstrap_Summary.csv",
          row.names = FALSE)

cat("\n✓ Saved: Corrected_Bootstrap_Summary.csv\n")

# ============================================================
# STEP 10: Visualization
# ============================================================

library(ggplot2)

pdf("D:/GA & thesis/Corrected_Bootstrap_Distribution.pdf", width = 10, height = 6)

boot_data <- data.frame(
  AUC = c(boot_A$all_aucs, boot_B$all_aucs),
  Model = c(rep("Model A (WBC+NLR)", length(boot_A$all_aucs)),
            rep("Model B (Individual Cells)", length(boot_B$all_aucs)))
)

p <- ggplot(boot_data, aes(x = AUC, fill = Model)) +
  geom_histogram(alpha = 0.6, bins = 30, position = "identity") +
  geom_vline(aes(xintercept = boot_A$mean_auc), linetype = "dashed",
             color = "red", size = 1) +
  geom_vline(aes(xintercept = boot_B$mean_auc), linetype = "dashed",
             color = "blue", size = 1) +
  labs(
    title = "Corrected Bootstrap: Train Resampled, Test Held Independent",
    subtitle = "1000 iterations | Bootstrap on training data only | Evaluated on frozen test set",
    x = "AUC (on independent test set)",
    y = "Frequency",
    fill = "Model"
  ) +
  theme_minimal() +
  theme(
    plot.title    = element_text(hjust = 0.5, face = "bold", size = 13),
    plot.subtitle = element_text(hjust = 0.5, size = 10, color = "gray40"),
    legend.position = "top"
  )

print(p)
dev.off()

cat("✓ Saved: Corrected_Bootstrap_Distribution.pdf\n")

cat("\n\n========== CORRECTED BOOTSTRAP COMPLETE ==========\n")
