# ==============================================================================
# SUPPLEMENTARY TABLES B-4 TO B-6 (RDA)
#
# Requires the objects created by rda_analysis.R and rda_figure.R (run both
# first, in the same session). Adjusted R², variances and F statistics are
# computed on site means (n = number of sites); p-values come from the
# whole-site permutation tests of rda_analysis.R. Scores follow the axis
# orientation and scaling of the figure.
#
# Output: tab-separated text (printed and saved to out_file). To build a table
# in Word, paste the lines of one table, select them and use
# Insert > Table > Convert Text to Table (separate text at: tabs).
# ==============================================================================

if (!exists("sign_axes")) stop("Run rda_analysis.R and rda_figure.R first (in the same session).")

out_file <- file.path(out_dir, "supplementary_tables_rda.txt")


# 1. LABELS --------------------------------------------------------------------
block_labels <- c(syndrome = "Response syndrome", biotic = "Community structure",
                  climate = "Climate", soil = "Soil")
term_labels <- c(category_2 = "Response syndrome", SimpsonEvenness = "Simpson's evenness",
                 Evar = "Evar", richness = "Local richness", site_richness = "Regional richness")
process_labels <- c(species_diff = "Species composition", rank_diff = "Abundance ranks",
                    evenness_diff = "Evenness", richness_diff = "Richness",
                    d_rank_change = "Reordering", d_gains = "Gains", d_losses = "Losses",
                    d_evenness_change = "Evenness", d_richness_change = "Richness")
syndrome_short <- c(difmean_convergence = "Convergence", difmean_eqvar = "Parallel change",
                    difmean_divergence = "Divergence")


# 2. HELPERS -------------------------------------------------------------------
fmt <- function(x, d) {
  x <- round(x, d) + 0  # + 0 drops the sign of negative zero
  ifelse(is.na(x), "—", sub("^-", "−", formatC(x, format = "f", digits = d)))
}
p_value <- function(a) a[["Pr(>F)"]][1]

# Site-level RDA, its adjusted R² and its F statistic (no permutations needed)
site_rda <- function(terms, conditions = NULL) {
  rda(make_formula("Y_site", terms, conditions), data = X_site)
}
adj_r2 <- function(terms) RsquareAdj(site_rda(terms))$adj.r.squared
F_stat <- function(m) anova(m, permutations = 0)$F[1]

# Assemble a table: header + rows (section titles are rows with a single cell)
as_lines <- function(title, header, rows) {
  rows <- lapply(rows, function(r) c(r, rep("", length(header) - length(r))))
  c(title, vapply(c(list(header), rows), paste, "", collapse = "\t"), "")
}


# 3. TABLE B-4: VARIATION PARTITIONING -----------------------------------------
all_terms <- unlist(predictor_blocks, use.names = FALSE)
adj_all   <- adj_r2(all_terms)

alone_rows <- lapply(names(predictor_blocks), function(b) {
  m <- site_rda(predictor_blocks[[b]])
  c(block_labels[[b]], m$CCA$qrank, fmt(RsquareAdj(m)$adj.r.squared, 3), "—", "—")
})

unique_adj <- setNames(numeric(length(predictor_blocks)), names(predictor_blocks))
unique_rows <- lapply(names(predictor_blocks), function(b) {
  others <- unlist(predictor_blocks[names(predictor_blocks) != b], use.names = FALSE)
  m <- site_rda(predictor_blocks[[b]], others)
  unique_adj[b] <<- adj_all - adj_r2(others)
  c(block_labels[[b]], m$CCA$qrank, fmt(unique_adj[b], 3),
    fmt(F_stat(m), 2), fmt(p_value(block_tests[[b]]), 3))
})

conditional_pairs <- list(c("climate", "biotic"), c("biotic", "climate"),
                          c("climate", "syndrome"), c("biotic", "syndrome"),
                          c("soil", "biotic"))
conditional_rows <- lapply(conditional_pairs, function(pr) {
  a <- predictor_blocks[[pr[1]]]
  b <- predictor_blocks[[pr[2]]]
  c(paste(block_labels[[pr[1]]], "|", tolower(block_labels[[pr[2]]])),
    site_rda(a, b)$CCA$qrank, fmt(adj_r2(c(a, b)) - adj_r2(b), 3), "—", "—")
})

table_b4 <- as_lines(
  "Table B-4",
  c("Set or fraction", "df", "Adjusted R²", "F", "p"),
  c(list("Variation explained by each set alone"), alone_rows,
    list("Unique fractions (each set conditioned on the other three)"), unique_rows,
    list(c("Shared fractions (sum)", "—", fmt(adj_all - sum(unique_adj), 3), "—", "—"),
         c("Total explained", site_rda(all_terms)$CCA$qrank,
           fmt(adj_all, 3), "—", "—"),
         c("Residual", "—", fmt(1 - adj_all, 3), "—", "—"),
         "Contributions conditioned on a single set"),
    conditional_rows))


# 4. TABLE B-5: FINAL MODEL -----------------------------------------------------
res_var <- rda_site$CA$tot.chi
df_res  <- nrow(X_site) - 1 - rda_site$CCA$qrank
r2_fin  <- RsquareAdj(rda_site)

# Marginal effects: variance lost when each term is dropped from the final model
vif <- vif.cca(rda_site)
marginal_rows <- lapply(final_terms, function(term) {
  reduced <- site_rda(setdiff(final_terms, term))
  d_var   <- rda_site$CCA$tot.chi - reduced$CCA$tot.chi
  d_df    <- rda_site$CCA$qrank - reduced$CCA$qrank
  v       <- vif[startsWith(names(vif), term)]
  c(term_labels[[term]], d_df, fmt(d_var, 3), fmt((d_var / d_df) / (res_var / df_res), 2),
    fmt(test_margin[term, "Pr(>F)"], 3),
    if (length(v) > 1) paste(fmt(min(v), 2), fmt(max(v), 2), sep = "–") else fmt(v, 2))
})

eig <- rda_site$CCA$eig
axis_rows <- lapply(seq_along(eig), function(k) {
  c(sprintf("%s (%.1f%% / %.1f%%)", names(eig)[k], 100 * eig[k] / rda_site$tot.chi,
            100 * eig[k] / sum(eig)),
    1, fmt(eig[k], 3), fmt(eig[k] / (res_var / df_res), 2),
    fmt(test_axes[k, "Pr(>F)"], 3), "—")
})

# Processes: scores (figure orientation and scaling) and r²; predictors:
# correlation with the constrained axes
proc_scores <- sweep(scores(rda_site, display = "species", choices = 1:2, scaling = fig_scaling),
                     2, sign_axes, "*")
proc_rows <- function(vars) {
  lapply(intersect(process_order, vars), function(v) {
    c(process_labels[[v]], fmt(proc_scores[v, 1], 2), fmt(proc_r2[v, 1], 2),
      fmt(proc_scores[v, 2], 2), fmt(proc_r2[v, 2], 2))
  })
}
pred_cor <- sweep(cor(X_site[predictor_blocks$biotic],
                      scores(rda_site, display = "lc", choices = 1:2)), 2, sign_axes, "*")
pred_rows <- lapply(predictor_blocks$biotic, function(v) {
  c(term_labels[[v]], fmt(pred_cor[v, 1], 2), "—", fmt(pred_cor[v, 2], 2), "—")
})

table_b5 <- as_lines(
  "Table B-5",
  c("Term", "df", "Variance", "F", "p", "VIF"),
  c(list(sprintf("Global model (R² = %s; adjusted R² = %s)",
                 fmt(r2_fin$r.squared, 3), fmt(r2_fin$adj.r.squared, 3)),
         c("Model", rda_site$CCA$qrank, fmt(rda_site$CCA$tot.chi, 3),
           fmt(F_stat(rda_site), 2), fmt(p_value(test_global), 3), "—"),
         c("Residual", df_res, fmt(res_var, 3), "—", "—", "—"),
         "Marginal effects"),
    marginal_rows,
    list("Canonical axes (% of among-site variation / % of constrained variation)"),
    axis_rows,
    list(c("Variable", "RDA1 score", "RDA1 r²", "RDA2 score", "RDA2 r²"),
         "NPK − Control differences"),
    proc_rows(vars_diff),
    list("NPK − Control differences in interannual changes"),
    proc_rows(vars_change),
    list("Predictors (correlation with the constrained axes)"),
    pred_rows))


# 5. TABLE B-6: PAIRWISE SYNDROME CONTRASTS -------------------------------------
pair_rows <- lapply(seq_len(nrow(pairwise)), function(i) {
  pair <- strsplit(pairwise$comparison[i], " vs. ", fixed = TRUE)[[1]]
  keep <- X_site$category_2 %in% pair
  X_p  <- droplevels(X_site[keep, ])
  Y_p  <- Y_site[keep, ]
  m    <- rda(make_formula("Y_p", predictor_blocks$syndrome, predictor_blocks$biotic),
              data = X_p)
  c(paste(syndrome_short[pair], collapse = " vs. "), pairwise$n_sites[i],
    fmt(F_stat(m), 2), fmt(pairwise$p[i], 3), fmt(pairwise$p_holm[i], 3))
})

table_b6 <- as_lines("Table B-6",
                     c("Comparison", "Sites", "F", "p", "p (Holm)"),
                     pair_rows)


# 6. OUTPUT --------------------------------------------------------------------
tables <- c(table_b4, table_b5, table_b6)
cat(tables, sep = "\n")
writeLines(tables, out_file)