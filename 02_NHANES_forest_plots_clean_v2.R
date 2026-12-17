# ============================================================
# FILE: forest_plots_clean_FINAL_v2.R
#
# PREREQUISITE: run all_models.R then block_analysis_clean.R FIRST
# (no changes needed to those two files — their existing calc_auc()
# calls already save auc_b1, auc_b2, auc_b3A, auc_b3B as roc objects,
# used directly by NHANES_SIDE_COMPLETE_ADDITIONS.R later)
#
# UPDATED: image dimensions reduced (14in x 10in @ 200dpi instead of
# 24.93in x 18in @ 300dpi — original size caused a memory error that
# silently stopped the script after pd_A). Added tryCatch around each
# draw_forest() call so a plotting/saving failure doesn't block the
# pd_B/pd_D data frames from being built.
# ============================================================

library(tidyverse)
library(survey)

options(survey.lonely.psu = "adjust")

if (!exists("block3A")) stop("block3A not found — run block_analysis.R first")
if (!exists("block3B")) stop("block3B not found — run block_analysis.R first")
if (!exists("model_D")) stop("model_D not found — run all_models.R first")

cat("All models found. Building forest plots...\n")

label_map <- c(
  "age"                                      = "Age (years)",
  "sex_labelFemale"                          = "Female",
  "race_labelMexican American"               = "Mexican American",
  "race_labelOther Hispanic"                 = "Other Hispanic",
  "race_labelNon-Hispanic Black"             = "Non-Hispanic Black",
  "race_labelOther/Multiracial"              = "Other/Multiracial",
  "education_collapsedSome College"          = "Some College",
  "education_collapsedHigh School / GED"     = "High School or GED",
  "education_collapsedLess than High School" = "Less than High School",
  "income_ratio"                             = "Income-to-Poverty Ratio",
  "marital_collapsedPreviously Married"      = "Previously Married",
  "marital_collapsedNever Married"           = "Never Married",
  "household_size"                           = "Household Size",
  "bmi"                                      = "Body Mass Index (kg/m\u00b2)",
  "hemoglobin"                               = "Hemoglobin (g/dL)",
  "platelet"                                 = "Platelet Count (10\u00b3/\u00b5L)",
  "wbc"                                      = "White Blood Cell Count (10\u00b3/\u00b5L)",
  "nlr"                                      = "Neutrophil-to-Lymphocyte Ratio",
  "neutrophil"                               = "Neutrophil Count (10\u00b3/\u00b5L)",
  "lymphocyte"                               = "Lymphocyte Count (10\u00b3/\u00b5L)",
  "monocyte"                                 = "Monocyte Count (10\u00b3/\u00b5L)",
  "eosinophil"                               = "Eosinophil Count (10\u00b3/\u00b5L)",
  "ref_sex"                                  = "Male (Reference)",
  "ref_race"                                 = "Non-Hispanic White (Reference)",
  "ref_edu"                                  = "College Degree or More (Reference)",
  "ref_marital"                              = "Married or Partnered (Reference)"
)

demo_labels <- c("Age (years)", "Male (Reference)", "Female",
  "Non-Hispanic White (Reference)", "Mexican American", "Other Hispanic",
  "Non-Hispanic Black", "Other/Multiracial")

socio_labels <- c("College Degree or More (Reference)", "Some College",
  "High School or GED", "Less than High School",
  "Married or Partnered (Reference)", "Previously Married", "Never Married",
  "Income-to-Poverty Ratio", "Household Size")

bio_labels_A <- c("Body Mass Index (kg/m\u00b2)", "Hemoglobin (g/dL)",
  "Platelet Count (10\u00b3/\u00b5L)", "White Blood Cell Count (10\u00b3/\u00b5L)",
  "Neutrophil-to-Lymphocyte Ratio")

bio_labels_B <- c("Body Mass Index (kg/m\u00b2)", "Hemoglobin (g/dL)",
  "Platelet Count (10\u00b3/\u00b5L)", "Neutrophil Count (10\u00b3/\u00b5L)",
  "Lymphocyte Count (10\u00b3/\u00b5L)", "Monocyte Count (10\u00b3/\u00b5L)",
  "Eosinophil Count (10\u00b3/\u00b5L)")

bio_labels_D <- bio_labels_B

rows_A <- c(demo_labels, socio_labels, bio_labels_A)
rows_B <- c(demo_labels, socio_labels, bio_labels_B)
rows_D <- c(demo_labels, socio_labels, bio_labels_D)

get_OR_data <- function(model) {
  coefs <- summary(model)$coefficients
  ci    <- confint(model)
  data.frame(
    Feature = rownames(coefs), OR = exp(coefs[, 1]),
    lo = exp(ci[, 1]), hi = exp(ci[, 2]), pval = coefs[, 4],
    stringsAsFactors = FALSE
  ) %>% filter(Feature != "(Intercept)")
}

make_plot_df <- function(model, rows_order, label_map) {
  or_data <- get_OR_data(model)
  ref_df <- data.frame(
    Feature = c("ref_sex", "ref_race", "ref_edu", "ref_marital"),
    OR = c(1,1,1,1), lo = c(NA,NA,NA,NA), hi = c(NA,NA,NA,NA), pval = c(NA,NA,NA,NA),
    stringsAsFactors = FALSE
  )
  all_data <- bind_rows(or_data, ref_df)
  all_data$Label <- label_map[all_data$Feature]
  all_data <- all_data %>% filter(Label %in% rows_order) %>% filter(!duplicated(Label))
  n <- length(rows_order)
  pos_df <- data.frame(Label = rows_order, ypos = seq(n, 1, by = -1), stringsAsFactors = FALSE)
  result <- left_join(pos_df, all_data, by = "Label")
  result$sig <- case_when(is.na(result$pval) ~ "Reference", result$pval < 0.05 ~ "p < 0.05", TRUE ~ "p >= 0.05")
  result$ci_text <- ifelse(is.na(result$lo), "Reference", sprintf("%.2f (%.2f-%.2f)", result$OR, result$lo, result$hi))
  return(result)
}

get_group_rects <- function(rows_vec) {
  n <- length(rows_vec)
  demo_rows <- which(rows_vec %in% demo_labels)
  socio_rows <- which(rows_vec %in% socio_labels)
  bio_rows <- which(rows_vec %in% c(bio_labels_A, bio_labels_B))
  demo_y <- (n+1)-demo_rows; socio_y <- (n+1)-socio_rows; bio_y <- (n+1)-bio_rows
  data.frame(
    group = c("Demographics","Socioeconomic","Biomarkers"),
    ymin = c(min(demo_y)-0.5, min(socio_y)-0.5, min(bio_y)-0.5),
    ymax = c(max(demo_y)+0.5, max(socio_y)+0.5, max(bio_y)+0.5),
    label_y = c(mean(demo_y), mean(socio_y), mean(bio_y)),
    stringsAsFactors = FALSE
  )
}

draw_forest <- function(pd, rows_vec, title_str, outfile,
                        subtitle_str = "Survey-weighted logistic regression | NHANES") {
  n <- length(rows_vec)
  rects <- get_group_rects(rows_vec)
  x_text <- 3.6
  p <- ggplot(pd, aes(x = OR, y = ypos)) +
    geom_rect(data = rects, aes(xmin=0, xmax=Inf, ymin=ymin, ymax=ymax, fill=group),
              inherit.aes=FALSE, alpha=0.25) +
    scale_fill_manual(values = c("Demographics"="#DDEEFF","Socioeconomic"="#F0F0F0",
                                 "Biomarkers"="#DDFFF0"), guide="none") +
    geom_vline(xintercept=1, linetype="dashed", color="gray40", linewidth=0.4) +
    geom_errorbar(data = pd %>% filter(sig != "Reference"),
                  aes(xmin=lo, xmax=hi, color=sig), width=0.35, linewidth=0.5) +
    geom_point(data = pd %>% filter(sig != "Reference"), aes(color=sig), size=2) +
    geom_point(data = pd %>% filter(sig == "Reference"), shape=18, size=2.8, color="gray50") +
    geom_text(aes(x=x_text, label=ci_text), hjust=0, size=2.6, color="black") +
    scale_y_continuous(breaks=pd$ypos, labels=pd$Label, limits=c(0.5, n+0.5), expand=c(0,0),
                       sec.axis = sec_axis(transform=~., breaks=rects$label_y, labels=rects$group)) +
    scale_x_log10(limits=c(0.25, 14), breaks=c(0.25, 0.5, 1, 2)) +
    scale_color_manual(values=c("p < 0.05"="steelblue","p >= 0.05"="gray60","Reference"="gray50"),
                       name="Significance") +
    labs(title=title_str, subtitle=subtitle_str, x="Odds Ratio (95% CI, log scale)", y=NULL) +
    theme_minimal(base_size=10) +
    theme(legend.position="bottom",
          axis.text.y=element_text(size=8.5, hjust=1),
          axis.text.y.right=element_text(size=9, face="bold", hjust=0, color="gray25"),
          axis.ticks.y.right=element_blank(),
          plot.title=element_text(face="bold", size=11),
          plot.subtitle=element_text(size=9),
          plot.title.position="plot",
          panel.grid.major.y=element_blank(),
          panel.grid.minor=element_blank(),
          plot.margin=ggplot2::margin(t=8, r=8, b=8, l=8))
  outfile_tif <- sub("\\.png$", ".tif", outfile)
  ggsave(outfile_tif, plot=p, width=7.5, height=8.75, dpi=300,
         device="tiff", compression="lzw")
  cat("Saved:", outfile_tif, "\n")
  return(p)
}

cat("\n--- Generating Supp. Fig S1: Model A (WBC + NLR) ---\n")
pd_A <- make_plot_df(block3A, rows_A, label_map)
tryCatch({
  draw_forest(pd_A, rows_A, "Odds Ratios - Depression, Model A (WBC + NLR)",
              "D:/GA & thesis/forest_block3A_wbc_nlr.png")
}, error = function(e) cat("WARNING: Model A plot failed:", conditionMessage(e), "\n"))

cat("\n--- Generating Figure 1: Model B (Individual Cells) ---\n")
pd_B <- make_plot_df(block3B, rows_B, label_map)
tryCatch({
  draw_forest(pd_B, rows_B, "Odds Ratios - Depression, Model B (Individual Cell Types)",
              "D:/GA & thesis/forest_block3B_cells.png")
}, error = function(e) cat("WARNING: Model B plot failed:", conditionMessage(e), "\n"))

cat("\n--- Generating Figure 2: Model D (Suicidality) ---\n")
pd_D <- make_plot_df(model_D, rows_D, label_map)
tryCatch({
  draw_forest(pd_D, rows_D, "Odds Ratios - Suicidal Ideation, Model D (Individual Cell Types)",
              "D:/GA & thesis/forest_suicidality_ModelD.png",
              subtitle_str = "Survey-weighted logistic regression | NHANES | Depressed Individuals Only")
}, error = function(e) cat("WARNING: Model D plot failed:", conditionMessage(e), "\n"))

cat("\npd_A rows:", nrow(pd_A), "| pd_B rows:", nrow(pd_B), "| pd_D rows:", nrow(pd_D), "\n")
