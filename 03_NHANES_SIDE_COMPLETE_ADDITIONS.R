#############################################################################
# NHANES SIDE - COMPLETE ADDITIONS
# Run AFTER: all_models.R -> block_analysis_clean.R -> forest_plots_clean_v2.R
#
# All outputs save to "D:/GA & thesis/" per the established convention.
#############################################################################

library(survey); library(pROC); library(ggplot2); library(dplyr)

# ---- PART B: Suicidality block-wise analysis (new — did not exist before) ----
calc_auc <- function(model, data, outcome_var, model_vars, label) {
  complete_idx <- complete.cases(data[, model_vars])
  preds <- as.numeric(predict(model, type = "response"))
  y <- data[[outcome_var]][complete_idx]
  p <- preds
  roc_obj <- pROC::roc(y, p, ci = TRUE, quiet = TRUE)
  cat("\nAUC (", label, "):", round(auc(roc_obj), 3),
      "| 95% CI:", round(roc_obj$ci[1], 3), "-", round(roc_obj$ci[3], 3), "\n")
  return(roc_obj)
}

df_suicidal <- df_clean %>% filter(depression_label == 1)
df_suicidal <- df_suicidal %>% mutate(suicidal_ideation = ifelse(suicide_q9 > 0, 1, 0))
cat("Suicidal ideation prevalence:", round(mean(df_suicidal$suicidal_ideation)*100,1), "%\n")

outcome_suic <- "suicidal_ideation"
vars_suic_block1 <- c("age", "sex_label", "race_label")
vars_suic_block2 <- c("age","sex_label","race_label","education_collapsed","income_ratio","marital_collapsed","household_size")
vars_suic_block3 <- c(vars_suic_block2, "wbc","nlr","bmi","hemoglobin","platelet")

model_suic_block1 <- glm(as.formula(paste(outcome_suic,"~",paste(vars_suic_block1,collapse=" + "))), data=df_suicidal, family=binomial())
model_suic_block2 <- glm(as.formula(paste(outcome_suic,"~",paste(vars_suic_block2,collapse=" + "))), data=df_suicidal, family=binomial())
model_suic_block3 <- glm(as.formula(paste(outcome_suic,"~",paste(vars_suic_block3,collapse=" + "))), data=df_suicidal, family=binomial())

roc_suic_block1 <- calc_auc(model_suic_block1, df_suicidal, outcome_suic, vars_suic_block1, "Suicidality Block 1")
roc_suic_block2 <- calc_auc(model_suic_block2, df_suicidal, outcome_suic, vars_suic_block2, "Suicidality Block 2")
roc_suic_block3 <- calc_auc(model_suic_block3, df_suicidal, outcome_suic, vars_suic_block3, "Suicidality Block 3 (WBC+NLR)")

# ---- PART C: OR/CI table export ----
# NOTE: requires pd_A, pd_B, pd_D from forest_plots_clean_v2.R to already exist in memory
export_or_table <- function(pd, label) {
  pd %>% filter(!is.na(OR)) %>%
    transmute(Model=label, Variable=Label, OR=round(OR,3),
      `95% CI Lower`=round(lo,3), `95% CI Upper`=round(hi,3),
      `p-value`=ifelse(is.na(pval), NA_character_, ifelse(pval<0.001,"<0.001",sprintf("%.3f",pval))))
}

or_table_depression_A <- export_or_table(pd_A, "Depression - Model A (WBC+NLR)")
or_table_depression_B <- export_or_table(pd_B, "Depression - Model B (Individual cells)")
or_table_suicidality_D <- export_or_table(pd_D, "Suicidality - Model D (Individual cells)")

if (exists("model_C")) {
  rows_C <- rows_A
  pd_C <- make_plot_df(model_C, rows_C, label_map)
  or_table_suicidality_C <- export_or_table(pd_C, "Suicidality - Model C (WBC+NLR)")
} else {
  # Fit fresh if not already defined in all_models.R — worth checking this matches
  # any pre-existing Model C to avoid two slightly different versions floating around
  model_C <- svyglm(
    suicidal_ideation ~ age + sex_label + race_label + education_collapsed + income_ratio +
      marital_collapsed + household_size + wbc + nlr + bmi + hemoglobin + platelet,
    design = subset(nhanes_design, depression_label == 1), family = quasibinomial()
  )
  rows_C <- rows_A
  pd_C <- make_plot_df(model_C, rows_C, label_map)
  or_table_suicidality_C <- export_or_table(pd_C, "Suicidality - Model C (WBC+NLR)")
}

all_or_tables <- bind_rows(or_table_depression_A, or_table_depression_B, or_table_suicidality_C, or_table_suicidality_D)
str(all_or_tables)
print(head(as.data.frame(all_or_tables), 20))
write.csv(all_or_tables, "D:/GA & thesis/Table_NHANES_OR_CI_AllModels.csv", row.names = FALSE)

# ---- PART D: Block-wise ROC figures ----
block_colors <- c("Block 1 (Demographics)"="#E69F00","Block 2 (+ Socioeconomic)"="#0072B2","Block 3 (+ Biomarkers)"="#009E73")

roc_to_df <- function(roc_obj, block_label) {
  auc_val <- round(as.numeric(auc(roc_obj)), 3)
  data.frame(fpr=1-roc_obj$specificities, tpr=roc_obj$sensitivities,
             Block=paste0(block_label," (AUC=",auc_val,")"), Block_base=block_label)
}

plot_nhanes_block_roc <- function(roc1, roc2, roc3, title_text) {
  plot_data <- bind_rows(roc_to_df(roc1,"Block 1 (Demographics)"), roc_to_df(roc2,"Block 2 (+ Socioeconomic)"), roc_to_df(roc3,"Block 3 (+ Biomarkers)"))
  ggplot(plot_data, aes(x=fpr,y=tpr,color=Block_base,group=Block)) +
    geom_step(size=1) + geom_abline(slope=1,intercept=0,linetype="dashed",color="black") +
    scale_color_manual(values=block_colors, labels=unique(plot_data$Block)) +
    labs(title=title_text, x="False Positive Rate", y="True Positive Rate", color=NULL) +
    coord_equal() + theme_minimal(base_size=12) +
    theme(plot.title=element_text(face="bold",hjust=0.5,size=13), legend.position="bottom", legend.direction="vertical")
}

# NOTE: auc_b1, auc_b2, auc_b3A come from block_analysis_clean.R (already run, no changes needed)
fig_dep_nhanes <- plot_nhanes_block_roc(auc_b1, auc_b2, auc_b3A, "NHANES: Depression - Block-wise ROC (Model A)")
print(fig_dep_nhanes)
ggsave("D:/GA & thesis/Figure_NHANES_Depression_BlockROC.png", fig_dep_nhanes, width=7, height=7.5, dpi=300)

fig_suic_nhanes <- plot_nhanes_block_roc(roc_suic_block1, roc_suic_block2, roc_suic_block3, "NHANES: Suicidal Ideation - Block-wise ROC (Model C)")
print(fig_suic_nhanes)
ggsave("D:/GA & thesis/Figure_NHANES_Suicidality_BlockROC.png", fig_suic_nhanes, width=7, height=7.5, dpi=300)

cat("\n=== NHANES SIDE ADDITIONS COMPLETE ===\n")
cat("Files saved to D:/GA & thesis/:\n")
cat("  - Table_NHANES_OR_CI_AllModels.csv\n")
cat("  - Figure_NHANES_Depression_BlockROC.png\n")
cat("  - Figure_NHANES_Suicidality_BlockROC.png\n")
