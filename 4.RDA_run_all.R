# ==============================================================================
# RUN ALL RDA SCRIPTS
# Main analysis, Figure 6 and supplementary tables B-4 to B-6, followed by the
# sensitivity analyses on the redundancy in Y (richness change = gains − losses).
# Run from the project folder (the one containing my_data/, nutnet_data/ and
# results/). See README_rda.txt.
# ==============================================================================

run_sensitivity <- TRUE  # FALSE: main analysis, figure and tables only

rm(list = setdiff(ls(), "run_sensitivity"))


# 1. MAIN ANALYSIS (all nine response variables) -------------------------------
source("rda_analysis.R")
source("rda_figure.R")
source("rda_supplementary_tables.R")


# 2. SENSITIVITY TO THE REDUNDANCY IN Y (supplementary material) ---------------
# Each script runs the analysis on its own; objects are kept in `runs`
# (comparison) and `run` (last variant), not in the global environment.
if (run_sensitivity) {
  source("rda_compare_Y_variants.R")
  source("rda_without_richness_change.R")
  source("rda_without_gains_losses.R")
}