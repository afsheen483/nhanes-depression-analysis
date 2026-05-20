# ============================================================
# FILE: forest_plots.R
# PROJECT: NHANES Survey-Weighted Analysis
# PURPOSE: Publication-Ready Forest Plots for Depression Models
#
# PLOTS GENERATED:
#   - Model A forest plot: WBC + NLR specification
#   - Model B forest plot: Individual cell types specification
#
# PLOT FEATURES:
#   - Variables grouped by block: Demographics, Socioeconomic,
#     Biomarkers (shown as shaded background regions)
#   - Group labels on right-side secondary y-axis
#   - Reference categories shown with diamond markers
#   - OR + 95% CI values displayed on right side
#   - Blue = statistically significant (p < 0.05)
#   - Gray = non-significant
#
# VARIABLE ORDER (top to bottom):
#   Demographics:  Age, Male(Ref), Female,
#                  NHW(Ref), Mexican American, Other Hispanic,
#                  Non-Hispanic Black, Other/Multiracial
#   Socioeconomic: College+(Ref), Some College, HS/GED, <HS,
#                  Married(Ref), Prev Married, Never Married,
#                  Income-to-Poverty Ratio, Household Size
#   Biomarkers:    BMI, Hemoglobin, Platelet,
#                  WBC + NLR (Model A) OR
#                  Individual cell types (Model B)
#
# NOTE: Requires block3A, block3B from block_analysis.R
#       and df_clean, nhanes_design from all_models.R
# ============================================================

library(tidyverse)
library(survey)

# Set lonely PSU option for NHANES subgroup compatibility
options(survey.lonely.psu = "adjust")


# ============================================================
# STEP 1: Verify Models Exist in Memory
# ============================================================

if (!exists("block3A")) stop("block3A not found — run block_analysis.R first")
if (!exists("block3B")) stop("block3B not found — run block_analysis.R first")

cat("Models found. Building forest plots...\n")


# ============================================================
# STEP 2: Label Map
# ------------------------------------------------------------
# Maps internal R variable names to publication-ready labels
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
# STEP 3: Define Exact Row Order (Top to Bottom)
# ------------------------------------------------------------
# Hardcoded order ensures consistent display regardless of
# factor level ordering in the underlying model output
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

# Full row order vectors for each model
rows_A <- c(demo_labels, socio_labels, bio_labels_A)
rows_B <- c(demo_labels, socio_labels, bio_labels_B)


# ============================================================
# STEP 4: Extract OR Data from Model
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
# ------------------------------------------------------------
# Assigns numeric y-positions based on the desired row order
# Reference rows are added manually (OR = 1, no CI)
# y-position: row 1 (top) gets highest numeric value
# ============================================================

make_plot_df <- function(model, rows_order, label_map) {

  or_data <- get_OR_data(model)

  # Add reference category rows (displayed as diamonds at OR = 1)
  ref_df <- data.frame(
    Feature = c("ref_sex", "ref_race", "ref_edu", "ref_marital"),
    OR      = c(1, 1, 1, 1),
    lo      = c(NA, NA, NA, NA),
    hi      = c(NA, NA, NA, NA),
    pval    = c(NA, NA, NA, NA),
    stringsAsFactors = FALSE
  )

  all_data <- bind_rows(or_data, ref_df)

  # Apply labels from label_map
  all_data$Label <- label_map[all_data$Feature]

  # Keep only rows present in the desired order vector
  all_data <- all_data %>%
    filter(Label %in% rows_order) %>%
    filter(!duplicated(Label))

  # Assign y-positions: top row gets highest number
  n      <- length(rows_order)
  pos_df <- data.frame(
    Label = rows_order,
    ypos  = seq(n, 1, by = -1),
    stringsAsFactors = FALSE
  )

  result <- left_join(pos_df, all_data, by = "Label")

  # Significance classification
  result$sig <- case_when(
    is.na(result$pval) ~ "Reference",
    result$pval < 0.05 ~ "p < 0.05",
    TRUE               ~ "p >= 0.05"
  )

  # OR + 95% CI label for right-side text
  result$ci_text <- ifelse(
    is.na(result$lo),
    "Reference",
    sprintf("%.2f (%.2f-%.2f)",
            result$OR, result$lo, result$hi)
  )

  return(result)
}


# ============================================================
# STEP 6: Compute Group Background Rectangle Coordinates
# ------------------------------------------------------------
# Calculates ymin, ymax, and label_y for each group panel
# Used to shade background regions by variable group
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

  # Convert row index to y-position (row 1 = n, row n = 1)
  demo_y  <- (n + 1) - demo_rows
  socio_y <- (n + 1) - socio_rows
  bio_y   <- (n + 1) - bio_rows

  data.frame(
    group   = c("Demographics", "Socioeconomic", "Biomarkers"),
    ymin    = c(min(demo_y) - 0.5,
                min(socio_y) - 0.5,
                min(bio_y)  - 0.5),
    ymax    = c(max(demo_y) + 0.5,
                max(socio_y) + 0.5,
                max(bio_y)  + 0.5),
    label_y = c(mean(demo_y), mean(socio_y), mean(bio_y)),
    stringsAsFactors = FALSE
  )
}


# ============================================================
# STEP 7: Draw Forest Plot
# ------------------------------------------------------------
# Uses numeric y-positions (not factor levels) to guarantee
# correct row ordering regardless of R's factor handling
# Group labels displayed on secondary right-side y-axis
# ============================================================

draw_forest <- function(pd, rows_vec, title_str, outfile) {

  n     <- length(rows_vec)
  rects <- get_group_rects(rows_vec)

  x_max  <- max(pd$hi, na.rm = TRUE)
  x_min  <- min(pd$lo, na.rm = TRUE)
  x_text <- x_max * 1.45

  p <- ggplot(pd, aes(x = OR, y = ypos)) +

    # Shaded background panels for each variable group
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

    # Reference line at OR = 1
    geom_vline(
      xintercept = 1,
      linetype   = "dashed",
      color      = "gray40",
      linewidth  = 0.5
    ) +

    # Confidence interval bars (non-reference rows only)
    geom_errorbar(
      data = pd %>% filter(sig != "Reference"),
      aes(xmin = lo, xmax = hi, color = sig),
      width     = 0.4,
      linewidth = 0.7
    ) +

    # Point estimates (non-reference rows)
    geom_point(
      data = pd %>% filter(sig != "Reference"),
      aes(color = sig),
      size = 3
    ) +

    # Diamond marker for reference categories
    geom_point(
      data  = pd %>% filter(sig == "Reference"),
      shape = 18,
      size  = 4,
      color = "gray50"
    ) +

    # OR + 95% CI text on right side
    geom_text(
      aes(x = x_text, label = ci_text),
      hjust = 0,
      size  = 3.0,
      color = "black"
    ) +

    # Variable name labels on left y-axis
    scale_y_continuous(
      breaks = pd$ypos,
      labels = pd$Label,
      limits = c(0.5, n + 0.5),
      # Group labels on secondary right y-axis
      sec.axis = sec_axis(
        transform = ~ .,
        breaks    = rects$label_y,
        labels    = rects$group
      )
    ) +

    scale_x_continuous(
      limits = c(x_min * 0.3, x_max * 2.3)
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
      subtitle = "Survey-weighted logistic regression | NHANES",
      x        = "Odds Ratio (95% CI)",
      y        = NULL
    ) +

    theme_minimal(base_size = 12) +
    theme(
      legend.position    = "bottom",
      axis.text.y        = element_text(size = 10, hjust = 1),
      axis.text.y.right  = element_text(size = 11,
                                         face  = "bold",
                                         hjust = 0,
                                         color = "gray25"),
      axis.ticks.y.right = element_blank(),
      plot.title         = element_text(face = "bold", size = 13),
      panel.grid.major.y = element_blank(),
      plot.margin        = margin(t = 10, r = 120,
                                  b = 10, l = 10)
    )

  ggsave(outfile, plot = p, width = 14, height = 11, dpi = 300)
  cat("Saved:", outfile, "\n")
  return(p)
}


# ============================================================
# STEP 8: Generate Forest Plots
# ============================================================

cat("\n--- Generating Model A Forest Plot (WBC + NLR) ---\n")
pd_A <- make_plot_df(block3A, rows_A, label_map)
draw_forest(
  pd_A, rows_A,
  "Odds Ratios - Depression Model A (WBC + NLR)",
  "D:/GA & thesis/forest_block3A_wbc_nlr.png"
)

cat("\n--- Generating Model B Forest Plot (Individual Cells) ---\n")
pd_B <- make_plot_df(block3B, rows_B, label_map)
draw_forest(
  pd_B, rows_B,
  "Odds Ratios - Depression Model B (Individual Cell Types)",
  "D:/GA & thesis/forest_block3B_cells.png"
)

cat("\n Forest plots complete!\n")
cat("Files saved in D:/GA & thesis/\n")
