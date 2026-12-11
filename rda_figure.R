# ==============================================================================
# FIGURE 6 — RDA OF COMMUNITY PROCESSES (RDA1 x RDA2)
#
#   a) Scores of the response variables (processes) on RDA1
#   b) Scores of the response variables (processes) on RDA2
#      (bars coloured by r², on a colour scale shared by a and b)
#   c) Triplot RDA1 x RDA2: sites coloured by response syndrome, 1-SD ellipses,
#      syndrome centroids and arrows of the biotic predictors (significance from
#      marginal permutation tests)
#
# Requires the objects created by rda_analysis.R. Geometry, r² and % of
# variance come from the site-level model (rda_site); p-values come from the
# whole-site permutation tests (test_axes, test_margin).
# Figure text is defined in LABELS and exported in every language in fig_langs.
# ==============================================================================

library(ggplot2)
library(ggrepel)
library(patchwork)


# 1. SETTINGS ------------------------------------------------------------------
fig_langs     <- c(#"es", 
                   "en")
out_dir       <- "./results"
save_fig      <- TRUE
fig_scaling   <- 3               # symmetric scaling, used in all panels
arrow_fill    <- 0.85            # predictor arrows span this fraction of the site cloud
ellipse_level <- 1 - exp(-1/2)   # 1-SD ellipse of a bivariate normal
show_r2       <- TRUE            # print r² values next to the bars

# Axis orientation. Axis signs are arbitrary and can flip between fits (e.g.
# with a different set of response variables), so each axis is oriented so that
# an anchor variable (predictor or response) has a score of the sign given in
# anchor_sign. [check that the figure keeps the intended orientation]
axis_anchor <- c(RDA1 = "site_richness", RDA2 = "richness")
anchor_sign <- c(RDA1 = 1, RDA2 = 1)

# Processes in panels a and b, top to bottom (variables not in Y are dropped)
process_order <- c("species_diff", "rank_diff", "evenness_diff", "richness_diff",
                   "d_rank_change", "d_gains", "d_losses", "d_evenness_change",
                   "d_richness_change")
stopifnot(all(vars_Y %in% process_order))
process_order <- intersect(process_order, vars_Y)

# Names define the legend order
syndrome_colors <- c(difmean_convergence = "#30123B",
                     difmean_eqvar       = "#20EAAB",
                     difmean_divergence  = "#FEA632")

LABELS <- list(
  es = list(
    syndrome = c(difmean_convergence = "Convergencia temporal",
                 difmean_eqvar       = "Cambio paralelo",
                 difmean_divergence  = "Divergencia temporal"),
    process = c(richness_diff = "Riqueza", evenness_diff = "Equitatividad",
                rank_diff = "Rangos", species_diff = "Especies",
                d_richness_change = "Riqueza", d_evenness_change = "Equitatividad",
                d_rank_change = "Reordenamiento", d_gains = "Ganancias",
                d_losses = "Pérdidas"),
    # plotmath expressions: quoted text, E[var] as subscript
    predictor = c(SimpsonEvenness = "'Equitatividad de Simpson'", Evar = "E[var]",
                  richness = "'Riqueza local'", site_richness = "'Riqueza regional'"),
    type    = c(diff = "Diferencias\nNPK − Control", chg = "Cambios\ninteranuales"),
    score   = "Score en RDA%d (%s%%)",
    r2      = "r²",
    decimal = ","
  ),
  en = list(
    syndrome = c(difmean_convergence = "Temporal convergence",
                 difmean_eqvar       = "Parallel change",
                 difmean_divergence  = "Temporal divergence"),
    process = c(richness_diff = "Richness", evenness_diff = "Evenness",
                rank_diff = "Ranks", species_diff = "Species",
                d_richness_change = "Richness", d_evenness_change = "Evenness",
                d_rank_change = "Reordering", d_gains = "Gains", d_losses = "Losses"),
    predictor = c(SimpsonEvenness = "'Simpson evenness'", Evar = "E[var]",
                  richness = "'Local richness'", site_richness = "'Regional richness'"),
    type    = c(diff = "NPK − Control\ndifferences", chg = "Interannual\nchanges"),
    score   = "RDA%d score (%s%%)",
    r2      = "r²",
    decimal = "."
  )
)

stars <- function(p) as.character(cut(p, c(-Inf, 0.001, 0.01, 0.05, 0.1, Inf),
                                      c("***", "**", "*", "·", ""), right = FALSE))

# Number formatting with the decimal mark of each language
dec_labels <- function(mark) function(x) format(x, decimal.mark = mark, trim = TRUE,
                                                drop0trailing = TRUE)
fmt_num <- function(x, d, mark) formatC(x, format = "f", digits = d, decimal.mark = mark)


# 2. SCORES --------------------------------------------------------------------

# Correlation of an anchor variable with an LC axis (biplot score for
# predictors, correlation with the LC scores for responses)
anchor_score <- function(v, k) {
  bp <- scores(rda_site, display = "bp", choices = k)
  if (v %in% rownames(bp)) bp[v, 1] else cor(Y_site[, v], scores(rda_site, display = "lc", choices = k))
}
sign_axes <- anchor_sign * sign(sapply(1:2, function(k) anchor_score(axis_anchor[k], k)))

# Scores on RDA1 and RDA2, oriented with sign_axes
ord_scores <- function(display) {
  sc <- scores(rda_site, display = display, choices = 1:2, scaling = fig_scaling)
  as.data.frame(sweep(sc, 2, sign_axes, "*"))
}

p_axis <- test_axes[["Pr(>F)"]][1:2]

# Processes: scores + r² (squared correlation with the LC scores)
proc_sc <- ord_scores("species")
proc_r2 <- cor(Y_site, scores(rda_site, display = "lc", choices = 1:2))^2

proc <- bind_rows(lapply(1:2, function(k) {
  tibble(var = rownames(proc_sc), axis = k,
         score = proc_sc[[k]], r2 = proc_r2[rownames(proc_sc), k])
})) %>%
  mutate(type = ifelse(var %in% vars_diff, "diff", "chg"),
         var  = factor(var, levels = rev(process_order)))

# Sites (weighted-average scores of the site means) and syndrome centroids
site_pts  <- data.frame(X_site[c("site_code", "category_2")], ord_scores("sites"),
                        row.names = NULL)
centroids <- site_pts %>%
  group_by(category_2) %>%
  summarise(across(c(RDA1, RDA2), mean), .groups = "drop")

# Biotic predictors (the syndrome is shown through its centroids)
pred <- ord_scores("bp") %>%
  rownames_to_column("var") %>%
  filter(var %in% predictor_blocks$biotic) %>%
  mutate(p = test_margin[var, "Pr(>F)"])

mult <- arrow_fill * max(abs(c(site_pts$RDA1, site_pts$RDA2))) /
  max(sqrt(pred$RDA1^2 + pred$RDA2^2))
pred <- mutate(pred, x = RDA1 * mult, y = RDA2 * mult)

print(proc, n = Inf); print(pred)


# 3. PLOTS ---------------------------------------------------------------------

base_theme <- theme_classic(base_size = 11) +
  theme(plot.tag         = element_text(face = "bold"),
        strip.background = element_blank(),
        strip.text.y     = element_text(angle = 0, hjust = 0, face = "italic"),
        legend.position  = "bottom")

axis_title <- function(L, k) {
  paste(sprintf(L$score, k, fmt_num(pct_axis[k], 1, L$decimal)), stars(p_axis[k]))
}

# (a, b) process scores on one axis
bar_panel <- function(L, k, tag) {
  d   <- filter(proc, axis == k) %>% mutate(type = factor(L$type[type], levels = L$type))
  lim <- max(abs(d$score)) * 1.35

  p <- ggplot(d, aes(score, var, fill = r2)) +
    geom_col(width = 0.8) +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey40") +
    facet_grid(type ~ ., scales = "free_y", space = "free_y") +
    scale_y_discrete(labels = L$process) +
    scale_fill_gradient(low = "grey88", high = "grey15", limits = c(0, max(proc$r2)),
                        name = L$r2, labels = dec_labels(L$decimal),
                        guide = guide_colorbar(barwidth = unit(3, "cm"), title.vjust = 0.8)) +
    scale_x_continuous(labels = dec_labels(L$decimal)) +
    coord_cartesian(xlim = c(-lim, lim)) +
    labs(x = axis_title(L, k), y = NULL, tag = tag) +
    base_theme

  if (show_r2) {
    p <- p + geom_text(aes(label = fmt_num(r2, 2, L$decimal),
                           hjust = ifelse(score >= 0, -0.15, 1.15)),
                       size = 2.8, colour = "grey20")
  }
  p
}

# (c) triplot with biotic predictors
triplot_panel <- function(L) {
  lims <- range(c(site_pts$RDA1, site_pts$RDA2, pred$x, pred$y)) * 1.15
  syndrome_scale <- function(aesthetic) {
    scale_discrete_manual(aesthetic, values = syndrome_colors,
                          breaks = names(syndrome_colors), labels = L$syndrome, name = NULL)
  }

  ggplot() +
    geom_hline(yintercept = 0, linetype = "dashed", colour = "grey60") +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey60") +
    stat_ellipse(data = site_pts, aes(RDA1, RDA2, colour = category_2, fill = category_2),
                 geom = "polygon", type = "norm", level = ellipse_level,
                 alpha = 0.12, linewidth = 0.4) +
    geom_point(data = site_pts, aes(RDA1, RDA2, colour = category_2),
               size = 2.4, alpha = 0.6) +
    geom_point(data = centroids, aes(RDA1, RDA2, fill = category_2),
               shape = 23, size = 2.6, colour = "black", show.legend = FALSE) +
    geom_segment(data = pred, aes(0, 0, xend = x, yend = y),
                 arrow = arrow(length = unit(0.18, "cm")),
                 colour = "firebrick", linewidth = 0.7) +
    geom_text_repel(data = pred,
                    aes(x, y, label = paste0(L$predictor[var], "~'", stars(p), "'")),
                    parse = TRUE, size = 3.2, colour = "firebrick4",
                    box.padding = 0.5, max.overlaps = Inf,
                    min.segment.length = 0, seed = 1) +
    syndrome_scale("colour") +
    syndrome_scale("fill") +
    scale_x_continuous(labels = dec_labels(L$decimal)) +
    scale_y_continuous(labels = dec_labels(L$decimal)) +
    coord_equal(xlim = lims, ylim = lims) +
    labs(x = axis_title(L, 1), y = axis_title(L, 2), tag = "c") +
    base_theme
}

make_figure <- function(lang) {
  L <- LABELS[[lang]]
  ((bar_panel(L, 1, "a") / bar_panel(L, 2, "b")) | triplot_panel(L)) +
    plot_layout(widths = c(1, 1.25), guides = "collect") &
    theme(legend.position = "bottom", legend.box = "vertical")
}


# 4. EXPORT --------------------------------------------------------------------
variant_tag <- if (length(exclude_Y) > 0) paste0("_without_", paste(exclude_Y, collapse = "_"))

for (lang in fig_langs) {
  fig <- make_figure(lang)
  print(fig)
  if (save_fig) {
    ggsave(file.path(out_dir, paste0("fig6_rda-new_", lang, variant_tag, ".png")),
           fig, width = 8, height = 6, dpi = 300)
  }
}
