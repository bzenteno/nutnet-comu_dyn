RDA OF COMMUNITY PROCESSES (NutNet) — README
==============================================================================

Redundancy analysis (RDA) of community processes associated with NPK
fertilization (NPK − Control differences), as a function of the response
syndrome and of site-level biotic, climatic and soil predictors.


1. QUICK START
------------------------------------------------------------------------------
1. Open R (or RStudio) with the project folder as the working directory
   (the folder that contains my_data/, nutnet_data/ and results/).
2. Run: "4.RDA_run_all.R"

   This runs the main analysis, draws Figure 6, writes the supplementary
   tables and runs the sensitivity analyses.

To run only the main analysis, figure and tables, set
run_sensitivity <- FALSE at the top of rda_run_all.R.


2. SCRIPTS
------------------------------------------------------------------------------
4.RDA_run_all.R
    Runs all the scripts below in the correct order.

rda_analysis.R
    Main analysis. Builds the response matrix Y (NPK − Control differences,
    averaged over years within each site × block) and the site-level
    predictors X; tests the unique fraction of each predictor block and the
    final model (syndrome + community structure) with permutations of whole
    sites; computes effect sizes on site means (adjusted R², variation
    partitioning, % variance per axis); runs pairwise syndrome contrasts and
    the test of homogeneity of multivariate dispersion.

rda_figure.R
    Figure 6 (process scores on RDA1 and RDA2 + triplot).
    Requires the objects created by rda_analysis.R.

rda_supplementary_tables.R
    Supplementary tables B-4 to B-6 as tab-separated text.
    Requires the objects created by rda_analysis.R and rda_figure.R.

rda_compare_Y_variants.R
    Runs the analysis with all response variables, without richness change
    and without gains and losses, and compares the results (p-values,
    adjusted R², Procrustes analysis, predictor arrows, process correlations,
    syndrome centroids). Independent of the other scripts.

rda_without_richness_change.R
rda_without_gains_losses.R
    Run the analysis and the figure without the redundant response variables.
    Objects are stored in the environment `run` (e.g. run$var_part).
    Independent of the other scripts.


3. RUNNING ORDER (if not using rda_run_all.R)
------------------------------------------------------------------------------
Main analysis, in this order and in the same R session:

      rm(list = ls())
      source("rda_analysis.R")
      source("rda_figure.R")
      source("rda_supplementary_tables.R")

Sensitivity analyses (any time, in any order):

      source("rda_compare_Y_variants.R")
      source("rda_without_richness_change.R")
      source("rda_without_gains_losses.R")


4. INPUT FILES
------------------------------------------------------------------------------
my_data/selected_sites.csv                          sites to analyse
my_data/RAC_change_results.csv                      interannual changes per plot
my_data/RAC_diff_results.csv                        NPK − Control differences per block
my_data/soil-data_summarised.csv                    soil per site and treatment
my_data/richness_evennes.csv                        baseline community
my_data/temp_anom.csv                               interannual temperature variability
nutnet_data/comb-by-plot-2025-12-09.csv             plot metadata (sep = ";")
nutnet_data/comb-by-plot-clim-soil-2025-12-09.csv   climate and regional richness
results/centroid-dist_variance-diff.csv             response syndrome per site

R packages: dplyr, tidyr, tibble, vegan, permute, ggplot2, ggrepel, patchwork.


5. OUTPUTS
------------------------------------------------------------------------------
Console          all test results, variation partitioning and comparisons
results/fig6_rda_<lang>.png
                 Figure 6 (only if save_fig <- TRUE in rda_figure.R)
results/fig6_rda_<lang>_without_<variables>.png
                 figures of the sensitivity variants (same condition)
results/supplementary_tables_rda.txt
                 tables B-4 to B-6. To build a table in Word: paste the lines
                 of one table, select them and use
                 Insert > Table > Convert Text to Table (separate at: tabs).


6. PARAMETERS YOU MAY NEED TO CHANGE
------------------------------------------------------------------------------
rda_analysis.R, section 1 (PARAMETERS)
    min_year            treatment years used (> min_year)
    max_blocks          blocks used per site (balanced design required)
    excluded_sites      sites removed from the analysis
    excluded_syndrome   syndrome removed from the analysis
    n_perm, n_perm_pairwise, seed
    predictor_blocks    predictors in each block
    log_vars            predictors that are log-transformed

rda_figure.R, section 1 (SETTINGS)
    fig_langs           languages of the figure ("es", "en")
    save_fig            TRUE to save the figure as PNG
    axis_anchor, anchor_sign
                        orientation of RDA1 and RDA2 (see notes)


7. NOTES
------------------------------------------------------------------------------
- Analysis levels. All predictors are measured at the site level. Tests use
  the site × block data and permute whole sites; adjusted R², variation
  partitioning, F statistics in the tables and % variance per axis are
  computed on site means (n = number of sites). Both give the same
  permutation p-values.

- Order matters. rda_figure.R and rda_supplementary_tables.R use objects
  created by rda_analysis.R in the same session; otherwise they stop with
  "object not found".

- exclude_Y. rda_analysis.R uses all nine response variables unless an
  object exclude_Y exists when it is run. If you set exclude_Y by hand,
  remove it (rm(exclude_Y)) or restart R before running the main analysis.
  The line "Response variables:" in the output lists the variables used.

- Axis orientation. Signs of RDA axes are arbitrary. Each axis is oriented
  so that an anchor variable (axis_anchor) has a score of the sign given in
  anchor_sign. After any change in the data, check that the figure keeps the
  intended orientation.

- PDF export. Use ggsave(..., device = cairo_pdf); the default pdf device
  may not render the minus sign (−) or the superscript (²).

- After re-running (e.g. after adding, removing or changing a site):
  tables are regenerated automatically, but numbers copied into the results
  text and the figure caption (including the number of sites) must be
  updated by hand.