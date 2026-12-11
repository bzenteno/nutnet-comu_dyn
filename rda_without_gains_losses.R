# ==============================================================================
# RDA WITHOUT d_gains AND d_losses
# richness_change = gains − losses. Dropping gains and losses removes the
# redundancy but also the information on total turnover (gains + losses).
#
# Objects are created in the environment `run` (e.g. run$var_part, run$pairwise).
# ==============================================================================

run <- new.env()
run$exclude_Y <- c("d_gains", "d_losses")
sys.source("rda_analysis.R", envir = run)
sys.source("rda_figure.R",   envir = run)
