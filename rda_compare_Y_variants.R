# ==============================================================================
# SENSITIVITY OF THE RDA TO THE REDUNDANCY IN Y
# richness_change = gains − losses, so d_richness_change = d_gains − d_losses.
# The analysis (rda_analysis.R) is run with all response variables and without
# each redundant set, and the variants are compared with the reference:
#
#   1. Inference: p-values of the unique fractions, final model, marginal
#      effects, axes, pairwise contrasts and dispersion test; rows where the
#      conclusion at alpha changes are listed.
#   2. Effect sizes (site means): adjusted R² of the final model and of each
#      block. Total variation differs among variants (different number of
#      response variables), so compare ranking and magnitude, not exact values.
#   3. Ordination: Procrustes correlation between the site configurations on
#      RDA1–RDA2 (invariant to rotation and sign), axis-wise correlations of
#      site scores, angle between predictor arrows, correlations of the shared
#      processes with the axes and position of the syndrome centroids.
#      Axis signs of each variant are aligned with the reference first.
#      protest() p-values only test similarity against random configurations;
#      the Procrustes r is the measure of agreement.
# ==============================================================================

library(vegan)
library(dplyr)
options(width = 200)  # wide tables


# 1. SETTINGS ------------------------------------------------------------------
variants <- list(
  all                  = character(0),
  without_richness     = "d_richness_change",
  without_gains_losses = c("d_gains", "d_losses")
)
reference         <- "all"
alpha             <- 0.05
n_perm_procrustes <- 999


# 2. RUN THE ANALYSIS FOR EACH VARIANT -----------------------------------------
runs <- lapply(variants, function(ex) {
  run <- new.env()
  run$exclude_Y <- ex
  invisible(capture.output(sys.source("rda_analysis.R", envir = run)))
  run
})
ref    <- runs[[reference]]
others <- setdiff(names(runs), reference)

# All variants must use the same sites
stopifnot(all(sapply(runs, function(r) identical(rownames(r$Y_site), rownames(ref$Y_site)))))


# 3. INFERENCE -----------------------------------------------------------------
p_value <- function(a) a[["Pr(>F)"]][1]

inference <- sapply(runs, function(r) {
  margin <- r$test_margin[rownames(r$test_margin) != "Residual", ]
  c(setNames(sapply(r$block_tests, p_value), paste("unique:", names(r$block_tests))),
    "final model" = p_value(r$test_global),
    setNames(margin[["Pr(>F)"]], paste("marginal:", rownames(margin))),
    setNames(r$test_axes[["Pr(>F)"]][1:2], paste0("axis: RDA", 1:2)),
    setNames(r$pairwise$p_holm, paste("pairwise (Holm):", r$pairwise$comparison)),
    "dispersion" = r$test_dispersion$tab[1, "Pr(>F)"])
})
cat("\n== P-VALUES ==\n"); print(round(inference, 3))

changed <- (inference[, others, drop = FALSE] < alpha) != (inference[, reference] < alpha)
cat("\nConclusions that change at alpha =", alpha, "relative to", reference, ":\n")
if (any(changed)) print(inference[rowSums(changed) > 0, , drop = FALSE]) else cat("none\n")


# 4. EFFECT SIZES (site means) -------------------------------------------------
blocks <- names(ref$predictor_blocks)
effects <- sapply(runs, function(r) {
  vp <- r$var_part$part
  c("among-site share"     = r$between_share,
    "final model R2adj"    = RsquareAdj(r$rda_site)$adj.r.squared,
    setNames(vp$fract$Adj.R.square[1:4],    paste("alone:", blocks)),
    setNames(vp$indfract$Adj.R.square[1:4], paste("unique:", blocks)),
    setNames(r$pct_axis[1:2], paste0("% RDA", 1:2)))
})
cat("\n== EFFECT SIZES (adjusted R², site means) ==\n"); print(round(effects, 3))


# 5. ORDINATION ----------------------------------------------------------------
site_scores <- function(r) scores(r$rda_site, display = "sites", choices = 1:2, scaling = 3)
lc_scores   <- function(r) scores(r$rda_site, display = "lc",    choices = 1:2)

# Sign of each axis relative to the reference (from site-score correlations)
axis_cor <- sapply(runs, function(r) diag(cor(site_scores(ref), site_scores(r))))
signs    <- sign(axis_cor)

procrustes <- t(sapply(runs[others], function(r) {
  set.seed(ref$seed)
  pro <- protest(site_scores(ref), site_scores(r), permutations = n_perm_procrustes)
  c(r = pro$t0, p = pro$signif)
}))
cat("\n== SITE CONFIGURATION ==\n")
cat("Axis-wise correlation of site scores with", reference, ":\n"); print(round(abs(axis_cor), 3))
cat("Procrustes (RDA1–RDA2):\n"); print(round(procrustes, 3))

# Biotic predictors: biplot scores (aligned) and angle with the reference arrow
biplot_aligned <- function(r, v) {
  bp <- scores(r$rda_site, display = "bp", choices = 1:2)[ref$predictor_blocks$biotic, ]
  sweep(bp, 2, signs[, v], "*")
}
bp_ref <- biplot_aligned(ref, reference)
arrow_angle <- sapply(others, function(v) {
  bp <- biplot_aligned(runs[[v]], v)
  cos_sim <- rowSums(bp * bp_ref) / sqrt(rowSums(bp^2) * rowSums(bp_ref^2))
  acos(pmin(cos_sim, 1)) * 180 / pi
})
cat("\n== BIOTIC PREDICTORS ==\n")
print(round(do.call(cbind, lapply(names(runs), function(v) {
  setNames(as.data.frame(biplot_aligned(runs[[v]], v)), paste(v, c("RDA1", "RDA2")))
})), 3))
cat("Angle with the reference arrow (degrees):\n"); print(round(arrow_angle, 1))

# Shared processes: correlation with the LC axes (aligned)
shared_Y <- Reduce(intersect, lapply(runs, `[[`, "vars_Y"))
process_cor <- do.call(cbind, lapply(names(runs), function(v) {
  r  <- runs[[v]]
  cc <- sweep(cor(r$Y_site[, shared_Y], lc_scores(r)), 2, signs[, v], "*")
  setNames(as.data.frame(cc), paste(v, c("RDA1", "RDA2")))
}))
cat("\n== SHARED PROCESSES: correlation with LC axes ==\n"); print(round(process_cor, 3))

# Syndrome centroids (aligned site scores)
centroids <- do.call(cbind, lapply(names(runs), function(v) {
  sc <- sweep(site_scores(runs[[v]]), 2, signs[, v], "*")
  setNames(as.data.frame(apply(sc, 2, function(s) tapply(s, ref$X_site$category_2, mean))),
           paste(v, c("RDA1", "RDA2")))
}))
cat("\n== SYNDROME CENTROIDS ==\n"); print(round(centroids, 3))

