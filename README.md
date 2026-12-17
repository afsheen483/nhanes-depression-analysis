# NHANES / All of Us Depression-Inflammation Study — Script Library

All scripts from the project, saved so they can be re-run any time without
re-writing from scratch. **Session note:** All of Us RStudio sessions lose
all in-memory objects on restart (even if the notebook UI says "session
restored") — check with `exists("analysis_data_v2")` before assuming your
data is still loaded, and re-run the relevant script(s) from the top if not.

---

## File index & run order

### 1. `01_AoU_Master_Pipeline.R`  (All of Us side)
Run **top to bottom in a fresh AoU RStudio session** any time you need the
AoU cohort, models, figures, or tables. Self-contained — only needs your
AoU workbench credentials (already set in Part 0).
Produces: `analysis_data_v2`, `model_a_full_v2`, `model_b_full_v2`,
`suicidality_model_a/b`, plus these output files:
- `Figure_AoU_Depression_BlockROC.png`
- `Figure_AoU_Suicidality_BlockROC.png`
- `Table_AoU_OR_CI_AllModels.csv`
- `Table1_AllofUs_SampleCharacteristics.csv`

If you only need `analysis_data_v2` (e.g. to feed into script 05b), you can
stop after **Part 5** — Parts 6–10 are for the full validation numbers,
figures, and tables and take longer (BigQuery calls in Parts 1–2 are the
slowest step).

### 2. `02_NHANES_forest_plots_clean_v2.R`  (NHANES side)
Run after your existing `all_models.R` and `block_analysis_clean.R`.
Produces `pd_A`, `pd_B`, `pd_D` (data frames with OR/CI/p-value) and the
forest plot JPGs, saved to `D:/GA & thesis/`.

### 3. `03_NHANES_SIDE_COMPLETE_ADDITIONS.R`  (NHANES side)
Run after script 02 (needs `pd_A`, `pd_B`, `pd_D` in memory) and after
`block_analysis_clean.R` (needs `auc_b1`, `auc_b2`, `auc_b3A`).
Produces:
- `Table_NHANES_OR_CI_AllModels.csv`
- `Figure_NHANES_Depression_BlockROC.png`
- `Figure_NHANES_Suicidality_BlockROC.png`

**→ Together, scripts 1–3 produce all 7 files for Prof Maupin's grant
package.**

---

## Cross-Cohort External Validation (supplementary / methodology work)

### Original version (80% NHANES train → 100% AoU test)
- `04a_NHANES_side_train_export_80pct.R` — run on NHANES side, exports
  `nhanes_trained_coefficients_for_external_validation.csv` to
  `D:/GA & thesis/`. **Manually upload this CSV to the AoU workbench.**
- `04b_AoU_side_external_validation_80pct.R` — run on AoU side after
  uploading the CSV above (needs `analysis_data_v2`). Gave AUC 0.6768
  (Model A) / 0.6784 (Model B).

### New version — Meiling's request (100% NHANES train → 100% AoU test)
- `05a_NHANES_side_train_export_100pct.R` — same idea, but trains on the
  **full** NHANES sample (no 80/20 split). Exports
  `nhanes_trained_coefficients_100pct_for_external_validation.csv`.
  **Manually upload this CSV to the AoU workbench.**
- `05b_AoU_side_cross_cohort_100pct.R` — applies the 100%-trained
  coefficients to 100% of AoU. Prints the new AUC and compares it to the
  0.6768/0.6784 baseline. Also flags any AoU model terms with no matching
  NHANES coefficient (relevant to the known "Non-Hispanic Asian" gap).

---

## Naming update (per Meiling, for manuscript/abstract writing)

| Old name | New name |
|---|---|
| Internal Validation (NHANES 80/20) | **Internal Validation** (unchanged) |
| External Validation 1 (AoU 80/20) | **Validation in an Independent Cohort** (AoU→AoU) |
| External Validation 2 (NHANES→AoU) | **Cross-Cohort External Validation** (NHANES→AoU) |

Script `01_AoU_Master_Pipeline.R` Part 6 has already been updated to print
this new terminology in its console output.

---

## Still pending (from the project summary, Section 13)

1. Run AoU 5-fold CV + 1000 bootstrap (script exists separately, not
   included here — `aou_cv_bootstrap_matching_nhanes.R`) and report to Meiling
2. Re-run class-imbalance weighted sensitivity check on the current
   primary sample (N=11,457/11,223), not just the old temporal subsample
3. Resolve/document the "Non-Hispanic Asian" gap in Cross-Cohort External
   Validation (scripts 04b/05b will print a WARNING listing any dropped terms)
4. Draft abstract's generalizability narrative
5. Build final comparison table/figure with captions for reviewers
6. Send grant package (7 files) to Prof Maupin
7. Draft manuscript Results section
8. Update GitHub repo with final scripts/numbers
9. Verify Model C's fresh `svyglm()` fit (script 03) against any
   pre-existing Model C in the original NHANES scripts
