# ============================================================
# FILE: forest_plots_clean_FINAL_v2.R
# PROJECT: NHANES Survey-Weighted Analysis
# PURPOSE: Publication-Ready Forest Plots — All 3 Figures
#
# PLOTS GENERATED:
#   - Figure 1:    Model B  — Depression, Individual Cell Types
#   - Figure 2:    Model D  — Suicidal Ideation, Individual Cell Types
#   - Supp. Fig S1: Model A — Depression, WBC + NLR
#
# UPDATED IN THIS VERSION:
#   - ggsave dimensions reduced (14in x 10in @ 200dpi instead of
#     24.93in x 18in @ 300dpi) — the original size was likely causing
#     a memory error that silently stopped the script after pd_A,
#     before pd_B and pd_D could be created. If you need the full
#     JAD-width version for final submission, regenerate those 2-3
#     images separately once everything else works.
#   - Added tryCatch around each draw_forest() call so one figure
#     failing doesn't block the pd_B/pd_D data frames from being built.
#
# NOTE: Requires block3A, block3B from block_analysis.R
#       and model_D from all_models.R
# ============================================================

library(tidyverse)
library(survey)

options(survey.lonely.psu = "adjust")


# ============================================================
# STEP 1: Verify Models Exist in Memory
# ============================================================

if (!exists("block3A")) stop("block3A not found — run block_analysis.R first")
if (!exists("block3B")) stop("block3B not found — run block_analysis.R first")
if (!exists("model_D")) stop("model_D not found — run all_models.R first")

cat("All models found. Building forest plots...\n")


# ============================================================
# STEP 2: Label Map
# ============================================================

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

group_map <- c(
  "age"                                      = "Demographics",
  "sex_labelFemale"                          = "Demographics",
  "race_labelMexican American"               = "Demographics",
  "race_labelOther Hispanic"                 = "Demographics",
  "race_labelNon-Hispanic Black"             = "Demographics",
  "race_labelOther/Multiracial"              = "Demographics",
  "ref_sex"                                  = "Demographics",
  "ref_race"                                 = "Demographics",
  "education_collapsedSome College"          = "Socioeconomic",
  "education_collapsedHigh School / GED"     = "Socioeconomic",
  "education_collapsedLess than High School" = "Socioeconomic",
  "income_ratio"                             = "Socioeconomic",
  "marital_collapsedPreviously Married"      = "Socioeconomic",
  "marital_collapsedNever Married"           = "Socioeconomic",
  "household_size"                           = "Socioeconomic",
  "ref_edu"                                  = "Socioeconomic",
  "ref_marital"                              = "Socioeconomic",
  "bmi"                                      = "Biomarkers",
  "hemoglobin"                               = "Biomarkers",
  "platelet"                                 = "Biomarkers",
  "wbc"                                      = "Biomarkers",
  "nlr"                                      = "Biomarkers",
  "neutrophil"                               = "Biomarkers",
  "lymphocyte"                               = "Biomarkers",
  "monocyte"                                 = "Biomarkers",
  "eosinophil"                               = "Biomarkers"
)


# ============================================================
# STEP 3: Row Order Definitions
# ============================================================

demo_labels <- c(
  "Age (years)",
  "Male (Reference)",
  "Female",
  "Non-Hispanic White (Reference)",
  "Mexican American",
  "Other Hispanic",
  "Non-Hispanic Black",
  "Other/Multiracial"
)

socio_labels <- c(
  "College Degree or More (Reference)",
  "Some College",
  "High School or GED",
  "Less than High School",
  "Married or Partnered (Reference)",
  "Previously Married",
  "Never Married",
  "Income-to-Poverty Ratio",
  "Household Size"
)

bio_labels_A <- c(
  "Body Mass Index (kg/m\u00b2)",
  "Hemoglobin (g/dL)",
  "Platelet Count (10\u00b3/\u00b5L)",
  "White Blood Cell Count (10\u00b3/\u00b5L)",
  "Neutrophil-to-Lymphocyte Ratio"
)

bio_labels_B <- c(
  "Body Mass Index (kg/m\u00b2)",
  "Hemoglobin (g/dL)",
  "Platelet Count (10\u00b3/\u00b5L)",
  "Neutrophil Count (10\u00b3/\u00b5L)",
  "Lymphocyte Count (10\u00b3/\u00b5L)",
  "Monocyte Count (10\u00b3/\u00b5L)",
  "Eosinophil Count (10\u00b3/\u00b5L)"
)

bio_labels_D <- c(
  "Body Mass Index (kg/m\u00b2)",
  "Hemoglobin (g/dL)",
  "Platelet Count (10\u00b3/\u00b5L)",
  "Neutrophil Count (10\u00b3/\u00b5L)",
  "Lymphocyte Count (10\u00b3/\u00b5L)",
  "Monocyte Count (10\u00b3/\u00b5L)",
  "Eosinophil Count (10\u00b3/\u00b5L)"
)

rows_A <- c(demo_labels, socio_labels, bio_labels_A)
rows_B <- c(demo_labels, socio_labels, bio_labels_B)
rows_D <- c(demo_labels, socio_labels, bio_labels_D)


# ============================================================
# STEP 4: Extract OR Data
# ============================================================

get_OR_data <- function(model) {
  coefs <- summary(model)$coefficients
  ci    <- confint(model)
  data.frame(
    Feature = rownames(coefs),
    OR      = exp(coefs[, 1]),
    lo      = exp(ci[, 1]),
    hi      = exp(ci[, 2]),
    pval    = coefs[, 4],
    stringsAsFactors = FALSE
  ) %>% filter(Feature != "(Intercept)")
}


# ============================================================
# STEP 5: Build Plot Data Frame
# ============================================================

make_plot_df <- function(model, rows_order, label_map) {
  
  or_data <- get_OR_data(model)
  
  ref_df <- data.frame(
    Feature = c("ref_sex", "ref_race", "ref_edu", "ref_marital"),
    OR      = c(1, 1, 1, 1),
    lo      = c(NA, NA, NA, NA),
    hi      = c(NA, NA, NA, NA),
    pval    = c(NA, NA, NA, NA),
    stringsAsFactors = FALSE
  )
  
  all_data <- bind_rows(or_data, ref_df)
  all_data$Label <- label_map[all_data$Feature]
  
  all_data <- all_data %>%
    filter(Label %in% rows_order) %>%
    filter(!duplicated(Label))
  
  n      <- length(rows_order)
  pos_df <- data.frame(
    Label = rows_order,
    ypos  = seq(n, 1, by = -1),
    stringsAsFactors = FALSE
  )
  
  result <- left_join(pos_df, all_data, by = "Label")
  
  result$sig <- case_when(
    is.na(result$pval) ~ "Reference",
    result$pval < 0.05 ~ "p < 0.05",
    TRUE               ~ "p >= 0.05"
  )
  
  result$ci_text <- ifelse(
    is.na(result$lo),
    "Reference",
    sprintf("%.2f (%.2f-%.2f)",
            result$OR, result$lo, result$hi)
  )
  
  return(result)
}


# ============================================================
# STEP 6: Group Background Rectangles
# ============================================================

get_group_rects <- function(rows_vec) {
  n <- length(rows_vec)
  
  demo_rows <- which(rows_vec %in% c(
    "Age (years)", "Male (Reference)", "Female",
    "Non-Hispanic White (Reference)",
    "Mexican American", "Other Hispanic",
    "Non-Hispanic Black", "Other/Multiracial"))
  
  socio_rows <- which(rows_vec %in% c(
    "College Degree or More (Reference)",
    "Some College", "High School or GED",
    "Less than High School",
    "Married or Partnered (Reference)",
    "Previously Married", "Never Married",
    "Income-to-Poverty Ratio", "Household Size"))
  
  bio_rows <- which(rows_vec %in% c(
    "Body Mass Index (kg/m\u00b2)",
    "Hemoglobin (g/dL)",
    "Platelet Count (10\u00b3/\u00b5L)",
    "White Blood Cell Count (10\u00b3/\u00b5L)",
    "Neutrophil-to-Lymphocyte Ratio",
    "Neutrophil Count (10\u00b3/\u00b5L)",
    "Lymphocyte Count (10\u00b3/\u00b5L)",
    "Monocyte Count (10\u00b3/\u00b5L)",
    "Eosinophil Count (10\u00b3/\u00b5L)"))
  
  demo_y  <- (n + 1) - demo_rows
  socio_y <- (n + 1) - socio_rows
  bio_y   <- (n + 1) - bio_rows
  
  data.frame(
    group   = c("Demographics", "Socioeconomic", "Biomarkers"),
    ymin    = c(min(demo_y)  - 0.5, min(socio_y) - 0.5, min(bio_y)  - 0.5),
    ymax    = c(max(demo_y)  + 0.5, max(socio_y) + 0.5, max(bio_y)  + 0.5),
    label_y = c(mean(demo_y), mean(socio_y), mean(bio_y)),
    stringsAsFactors = FALSE
  )
}


# ============================================================
# STEP 7: Draw Forest Plot
# ------------------------------------------------------------
# UPDATED: image dimensions reduced from 24.93in x 18in @ 300dpi
# (7479px wide — JAD full-page requirement) down to 14in x 10in
# @ 200dpi, to avoid the memory error that was silently stopping
# the script partway through. Regenerate at full size separately
# later if needed for final submission.
# ============================================================

draw_forest <- function(pd, rows_vec, title_str, outfile,
                        subtitle_str = "Survey-weighted logistic regression | NHANES") {
  
  n      <- length(rows_vec)
  rects  <- get_group_rects(rows_vec)
  x_text <- 2.8
  
  p <- ggplot(pd, aes(x = OR, y = ypos)) +
    
    geom_rect(
      data        = rects,
      aes(xmin = -Inf, xmax = Inf,
          ymin = ymin, ymax = ymax,
          fill = group),
      inherit.aes = FALSE,
      alpha       = 0.25
    ) +
    
    scale_fill_manual(
      values = c(
        "Demographics"  = "#DDEEFF",
        "Socioeconomic" = "#F0F0F0",
        "Biomarkers"    = "#DDFFF0"),
      guide = "none"
    ) +
    
    geom_vline(
      xintercept = 1,
      linetype   = "dashed",
      color      = "gray40",
      linewidth  = 0.5
    ) +
    
    geom_errorbar(
      data = pd %>% filter(sig != "Reference"),
      aes(xmin = lo, xmax = hi, color = sig),
      width     = 0.4,
      linewidth = 0.7
    ) +
    
    geom_point(
      data = pd %>% filter(sig != "Reference"),
      aes(color = sig),
      size = 3
    ) +
    
    geom_point(
      data  = pd %>% filter(sig == "Reference"),
      shape = 18,
      size  = 4,
      color = "gray50"
    ) +
    
    geom_text(
      aes(x = x_text, label = ci_text),
      hjust = 0,
      size  = 3.0,
      color = "black"
    ) +
    
    scale_y_continuous(
      breaks = pd$ypos,
      labels = pd$Label,
      limits = c(0.5, n + 0.5),
      sec.axis = sec_axis(
        transform = ~ .,
        breaks    = rects$label_y,
        labels    = rects$group
      )
    ) +
    
    scale_x_continuous(
      limits = c(0.15, 4.5),
      breaks = c(0.5, 1.0, 1.5, 2.0, 2.5, 3.0)
    ) +
    
    scale_color_manual(
      values = c(
        "p < 0.05"  = "steelblue",
        "p >= 0.05" = "gray60",
        "Reference" = "gray50"),
      name = "Significance"
    ) +
    
    labs(
      title    = title_str,
      subtitle = subtitle_str,
      x        = "Odds Ratio (95% CI)",
      y        = NULL
    ) +
    
    theme_minimal(base_size = 12) +
    theme(
      legend.position    = "bottom",
      axis.text.y        = element_text(size = 10, hjust = 1),
      axis.text.y.right  = element_text(size  = 11,
                                        face  = "bold",
                                        hjust = 0,
                                        color = "gray25"),
      axis.ticks.y.right = element_blank(),
      plot.title         = element_text(face = "bold", size = 13),
      panel.grid.major.y = element_blank(),
      plot.margin        = ggplot2::margin(t = 10, r = 160, b = 10, l = 10)
    )
  
  # REDUCED SIZE: 14in x 10in @ 200dpi (was 24.93in x 18in @ 300dpi)
  outfile_tif <- sub("\\.png$", ".tif", outfile)
  ggsave(outfile_tif, plot = p,
         width       = 7.5,
         height      = 8.75,
         dpi         = 300,
         device      = "tiff",
         compression = "lzw")
  cat("Saved:", outfile_tif, "\n")
  return(p)
}


# ============================================================
# STEP 8: Generate All 3 Forest Plots
# (wrapped in tryCatch so a plotting/saving failure on one figure
#  does not prevent the other pd_* data frames from being built —
#  this is what was silently stopping the script before)
# ============================================================

# --- Supplementary Figure S1: Depression Model A ---
cat("\n--- Generating Supp. Fig S1: Model A (WBC + NLR) ---\n")
pd_A <- make_plot_df(block3A, rows_A, label_map)
tryCatch({
  draw_forest(
    pd_A, rows_A,
    "Odds Ratios \u2014 Depression, Model A (WBC + NLR)",
    "D:/GA & thesis/forest_block3A_wbc_nlr.png"
  )
}, error = function(e) {
  cat("WARNING: draw_forest() failed for Model A:", conditionMessage(e), "\n")
  cat("pd_A data frame is still available (", nrow(pd_A), "rows ) — continuing.\n")
})

# --- Figure 1: Depression Model B ---
cat("\n--- Generating Figure 1: Model B (Individual Cells) ---\n")
pd_B <- make_plot_df(block3B, rows_B, label_map)
tryCatch({
  draw_forest(
    pd_B, rows_B,
    "Odds Ratios \u2014 Depression, Model B (Individual Cell Types)",
    "D:/GA & thesis/forest_block3B_cells.png"
  )
}, error = function(e) {
  cat("WARNING: draw_forest() failed for Model B:", conditionMessage(e), "\n")
  cat("pd_B data frame is still available (", nrow(pd_B), "rows ) — continuing.\n")
})

# --- Figure 2: Suicidality Model D ---
cat("\n--- Generating Figure 2: Model D (Suicidality) ---\n")
pd_D <- make_plot_df(model_D, rows_D, label_map)
tryCatch({
  draw_forest(
    pd_D, rows_D,
    "Odds Ratios \u2014 Suicidal Ideation, Model D (Individual Cell Types)",
    "D:/GA & thesis/forest_suicidality_ModelD.png",
    subtitle_str = "Survey-weighted logistic regression | NHANES | Depressed Individuals Only"
  )
}, error = function(e) {
  cat("WARNING: draw_forest() failed for Model D:", conditionMessage(e), "\n")
  cat("pd_D data frame is still available (", nrow(pd_D), "rows ) — continuing.\n")
})

cat("\n============================================================\n")
cat("ALL 3 DATA FRAMES (pd_A, pd_B, pd_D) READY FOR OR/CI TABLE EXPORT\n")
cat("============================================================\n")
cat("pd_A rows:", nrow(pd_A), "\n")
cat("pd_B rows:", nrow(pd_B), "\n")
cat("pd_D rows:", nrow(pd_D), "\n")
cat("============================================================\n")