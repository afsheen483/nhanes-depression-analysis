# ============================================================
# FILE: 11_Validation_Summary_Figure_S4.R
# PURPOSE: Supplementary Figure S4 - Cross-Cohort Validation Summary
#
# Standalone script - does NOT need df_clean, analysis_data_v2, or any
# other project object in memory. Uses the final validation numbers
# already computed earlier (Tables 7 and 8 in the manuscript). Can be
# run in either the NHANES or the AoU R environment, or any machine
# with R + ggplot2 installed.
# ============================================================

library(ggplot2)
library(dplyr)

# ---- Data: one row per Model A estimate, one row per Model B estimate ----
validation_data <- tribble(
  ~design,                                      ~group,          ~model, ~auc,   ~ci_lo, ~ci_hi,
  "Internal Validation\n(NHANES 80/20)",         "Primary",       "Model A", 0.7156, NA,     NA,
  "Internal Validation\n(NHANES 80/20)",         "Primary",       "Model B", 0.7168, NA,     NA,
  "Validation in Independent\nCohort (AoU 80/20)","Primary",      "Model A", 0.7026, 0.6744, 0.7308,
  "Validation in Independent\nCohort (AoU 80/20)","Primary",      "Model B", 0.7144, 0.6864, 0.7425,
  "Matched Bootstrap\n(NHANES)",                 "Primary",       "Model A", 0.7178, 0.7122, 0.7223,
  "Matched Bootstrap\n(NHANES)",                 "Primary",       "Model B", 0.7183, 0.7129, 0.7228,
  "Matched Bootstrap\n(All of Us)",              "Primary",       "Model A", 0.7197, 0.7134, 0.7247,
  "Matched Bootstrap\n(All of Us)",              "Primary",       "Model B", 0.7196, 0.7135, 0.7248,
  "Cross-Cohort External\n(NHANES -> AoU, frozen)",  "Supplementary", "Model A", 0.6745, 0.6616, 0.6873,
  "Cross-Cohort External\n(NHANES -> AoU, frozen)",  "Supplementary", "Model B", 0.6768, 0.6639, 0.6897,
  "Pooled-Cohort Training\n(tested on NHANES)",  "Supplementary", "Model A", 0.6635, NA,     NA,
  "Pooled-Cohort Training\n(tested on NHANES)",  "Supplementary", "Model B", 0.6647, NA,     NA,
  "Pooled-Cohort Training\n(tested on AoU)",     "Supplementary", "Model A", 0.6785, NA,     NA,
  "Pooled-Cohort Training\n(tested on AoU)",     "Supplementary", "Model B", 0.6796, NA,     NA,
)

# preserve top-to-bottom display order (Primary first, then Supplementary)
design_order <- c(
  "Internal Validation\n(NHANES 80/20)",
  "Validation in Independent\nCohort (AoU 80/20)",
  "Matched Bootstrap\n(NHANES)",
  "Matched Bootstrap\n(All of Us)",
  "Cross-Cohort External\n(NHANES -> AoU, frozen)",
  "Pooled-Cohort Training\n(tested on NHANES)",
  "Pooled-Cohort Training\n(tested on AoU)"
)
validation_data$design <- factor(validation_data$design, levels = rev(design_order))

# small vertical offset so Model A and Model B don't overlap on the same row
validation_data <- validation_data %>%
  mutate(y_offset = if_else(model == "Model A", 0.15, -0.15),
         y_pos = as.numeric(design) + y_offset)

model_colors <- c("Model A" = "#0072B2", "Model B" = "#E69F00")  # Okabe-Ito, colorblind-safe

fig_s4 <- ggplot(validation_data, aes(x = auc, y = y_pos, color = model, shape = model)) +
  geom_errorbarh(aes(xmin = ci_lo, xmax = ci_hi), height = 0.12, linewidth = 0.7,
                  na.rm = TRUE) +
  geom_point(size = 3) +
  geom_hline(yintercept = 3.5, linetype = "solid", color = "gray60", linewidth = 0.5) +
  scale_y_continuous(breaks = 1:length(design_order), labels = rev(design_order)) +
  scale_color_manual(values = model_colors, name = NULL) +
  scale_shape_manual(values = c("Model A" = 16, "Model B" = 15), name = NULL) +
  coord_cartesian(xlim = c(0.63, 0.76)) +
  labs(
    title = "Cross-Cohort Validation Summary",
    x = "AUC (95% CI where available)",
    y = NULL
  ) +
  annotate("text", x = 0.635, y = 7.4, label = "Primary validation",
           hjust = 0, fontface = "italic", size = 3.3, color = "gray40") +
  annotate("text", x = 0.635, y = 3.4, label = "Supplementary transportability analyses",
           hjust = 0, fontface = "italic", size = 3.3, color = "gray40") +
  theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5, size = 13),
    legend.position = "bottom",
    panel.grid.minor = element_blank(),
    axis.text.y = element_text(size = 9.5)
  )

print(fig_s4)

ggsave("Supplementary_Figure_S4_Validation_Summary.png", fig_s4,
       width = 9, height = 6.5, dpi = 300)

cat("=== Saved: Supplementary_Figure_S4_Validation_Summary.png (check getwd()) ===\n")
