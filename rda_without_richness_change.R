# ==============================================================================
# RDA WITHOUT d_richness_change
# richness_change = gains − losses, so d_richness_change is an exact linear
# combination of d_gains and d_losses. Dropping it removes the redundancy
# without losing information.
#
# Objects are created in the environment `run` (e.g. run$var_part, run$pairwise).
# ==============================================================================

run <- new.env()
run$exclude_Y <- "d_richness_change"
sys.source("rda_analysis.R", envir = run)
sys.source("rda_figure.R",   envir = run)
