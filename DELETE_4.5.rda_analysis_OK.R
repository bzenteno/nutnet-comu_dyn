# ==============================================================================
# REDUNDANCY ANALYSIS (RDA)
# Relationship between the response syndrome, baseline environmental and biotic
# conditions, and community processes (NPK − Control differences) at NutNet sites
#
#   1. Response matrix (Y): NPK − Control differences in community processes,
#      averaged over years within each site × block.
#   2. Site-level predictors (X): response syndrome + biotic, climate and soil
#      blocks.
#   3. Partial RDA per predictor block, variation partitioning, final model
#      (syndrome + biotic block), pairwise syndrome contrasts and test of
#      homogeneity of multivariate dispersion among syndromes.
#   4. Figure: process scores on RDA1 and RDA2 + triplot (ES / EN).
#
# All predictors are measured at the site level, so permutation tests permute
# whole sites (blocks of a site move together).
# ==============================================================================


# 0. LIBRARIES -----------------------------------------------------------------
library(dplyr)
library(tidyr)
library(tibble)
library(vegan)
library(permute)
library(ggplot2)
library(ggrepel)
library(patchwork)


# 1. PARAMETERS ----------------------------------------------------------------

# Data filters
min_year          <- 3   # use treatment years > min_year
max_blocks        <- 3   # use blocks 1..max_blocks of each site (balanced design,
# required to permute whole sites)
excluded_sites    <- c("sevi.us", "hero.uk", "kiny.au", "marc.ar")  # [document reason]
excluded_syndrome <- "eqmean_eqvar"  # sites with no change in composition or dispersion

# Permutation tests
n_perm          <- 999
n_perm_pairwise <- 9999
seed            <- 123

# Response variables (Y). Column order affects the (arbitrary) sign of the RDA
# axes, so changing it may require updating sign_axes in the figure settings.
change_metrics <- c("richness_change", "evenness_change", "rank_change", "gains", "losses")
vars_change    <- paste0("d_", change_metrics)  # NPK − Control in interannual changes
vars_diff      <- c("richness_diff", "evenness_diff", "rank_diff", "species_diff")
vars_Y         <- c(vars_change, vars_diff)

# Site-level predictor blocks (X)
predictor_blocks <- list(
  syndrome = "category_2",
  biotic   = c("SimpsonEvenness", "Evar", "richness", "site_richness"),
  climate  = c("MAP_v2", "MAT_v2", "MAP_VAR_v2", "TEMP_VAR_v2",
               "avg_cvT"),  # [add interannual precipitation variability]
  soil     = c("pct_N", "ppm_P", "ppm_K", "pH")
)
site_vars   <- unlist(predictor_blocks, use.names = FALSE)
vars_X      <- setdiff(site_vars, predictor_blocks$syndrome)  # continuous predictors
final_terms <- c(predictor_blocks$syndrome, predictor_blocks$biotic)
log_vars    <- c("MAP_v2", "pct_N", "ppm_P", "ppm_K", "richness", "site_richness")


# 2. DATA ----------------------------------------------------------------------
selected_sites <- read.csv("./my_data/selected_sites.csv") %>% dplyr::select(site_code)
metadata       <- read.csv("./nutnet_data/comb-by-plot-2025-12-09.csv", sep = ";")
climate_meta   <- read.csv("./nutnet_data/comb-by-plot-clim-soil-2025-12-09.csv",
                           na.strings = c("NULL", "", "N/A"))
rac_change     <- read.csv("./my_data/RAC_change_results.csv")[, -1]
rac_diff       <- read.csv("./my_data/RAC_diff_results.csv")
syndromes      <- read.csv("./results/centroid-dist_variance-diff.csv")[, -1]
soil           <- read.csv("./my_data/soil-data_summarised.csv")
community      <- read.csv("./my_data/richness_evennes.csv")
climate_inter  <- read.csv("./my_data/temp_anom.csv")


# 3. RESPONSE MATRIX (Y) -------------------------------------------------------

# Mean over years within each site × block
block_mean <- function(df, vars) {
  df %>%
    group_by(site_code, block) %>%
    summarise(across(all_of(vars), ~ mean(.x, na.rm = TRUE)), .groups = "drop")
}

# NPK − Control difference (plots of the same treatment are averaged first)
npk_minus_control <- function(x, trt) mean(x[trt == "NPK"]) - mean(x[trt == "Control"])

# 3.1 Interannual changes: year pairs with both years > min_year
#     (year_trt2 is the second year of each pair)
d_change <- selected_sites %>%
  left_join(distinct(metadata, site_code, block, plot, trt), by = "site_code") %>%
  filter(trt %in% c("Control", "NPK")) %>%
  left_join(rac_change, by = c("site_code", "plot", "trt")) %>%
  filter(year_trt2 > min_year + 1) %>%
  group_by(site_code, block, year_trt2) %>%
  summarise(across(all_of(change_metrics), ~ npk_minus_control(.x, trt),
                   .names = "d_{.col}"),
            .groups = "drop") %>%
  block_mean(vars_change)

# 3.2 Differences in richness, evenness, ranks and species
d_diff <- rac_diff %>%
  filter(year_trt > min_year) %>%
  block_mean(vars_diff)


# 4. SITE-LEVEL PREDICTORS (X) -------------------------------------------------

# Each predictor is taken from one explicit source (some names, e.g. soil
# variables, also exist at plot level in climate_meta).
predictor_sources <- list(
  list(data = syndromes,
       vars = predictor_blocks$syndrome),
  list(data = climate_meta,
       vars = c(setdiff(predictor_blocks$climate, "avg_cvT"), "site_richness")),
  list(data = filter(soil, trt == "Control"),
       vars = predictor_blocks$soil),
  list(data = community,
       vars = c("SimpsonEvenness", "Evar", "richness")),
  list(data = climate_inter,
       vars = "avg_cvT")
)
stopifnot(setequal(unlist(lapply(predictor_sources, `[[`, "vars")), site_vars))

predictors <- Reduce(function(acc, src) {
  left_join(acc,
            src$data %>% dplyr::select(site_code, all_of(src$vars)) %>% distinct(),
            by = "site_code")
}, predictor_sources, init = selected_sites) %>%
  mutate(across(all_of(log_vars), log))  # reduce skewness

stopifnot(!anyDuplicated(predictors$site_code))  # one row per site


# 5. JOIN, FILTERING AND STANDARDISATION ---------------------------------------
# Y and X are built from a single table, so their rows match by construction.
dat <- d_change %>%
  inner_join(d_diff,     by = c("site_code", "block")) %>%
  inner_join(predictors, by = "site_code") %>%
  filter(block <= max_blocks,
         !site_code %in% excluded_sites,
         category_2 != excluded_syndrome) %>%  # also drops sites without syndrome
  drop_na(all_of(c(vars_Y, vars_X))) %>%
  mutate(category_2 = factor(category_2),
         sample_id  = paste(site_code, block, sep = "_")) %>%
  arrange(site_code, block) %>%
  column_to_rownames("sample_id")

# Y: standardised (mean 0, variance 1); X: syndrome + standardised predictors
Y_sc <- scale(as.matrix(dat[vars_Y]))
X    <- dat[c("site_code", site_vars)]
X[vars_X] <- lapply(X[vars_X], function(v) as.numeric(scale(v)))

sites <- distinct(X, site_code, category_2)  # one row per site, same order as X

cat("Sites:", nrow(sites), "| Rows (site × block):", nrow(X), "\n")
print(table(sites$category_2))  # number of sites per syndrome
stopifnot(n_distinct(table(X$site_code)) == 1)  # same number of blocks per site

# Mean of each column over the blocks of each site (rows ordered as `sites`)
site_mean <- function(m) {
  m <- as.matrix(m)
  t(sapply(sites$site_code, function(s) colMeans(m[X$site_code == s, , drop = FALSE])))
}


# 6. MODEL HELPERS AND PERMUTATION DESIGN --------------------------------------

# Formula from term vectors; response = "" gives a one-sided formula
make_formula <- function(response, terms, conditions = NULL, env = parent.frame()) {
  rhs <- paste(terms, collapse = " + ")
  if (length(conditions) > 0) {
    rhs <- paste0(rhs, " + Condition(", paste(conditions, collapse = " + "), ")")
  }
  as.formula(paste(response, "~", rhs), env = env)
}

# Whole sites are permuted; blocks within a site are not
site_perm <- function(site_codes, nperm = n_perm) {
  how(plots  = Plots(strata = site_codes, type = "free"),
      within = Within(type = "none"),
      nperm  = nperm)
}

perm_test <- function(model, ctrl = site_perm(X$site_code), ...) {
  set.seed(seed)
  anova(model, permutations = ctrl, ...)
}


# 7. PARTIAL RDA PER BLOCK AND VARIATION PARTITIONING --------------------------

# Unique fraction of each block, conditioned on all other blocks
block_tests <- lapply(names(predictor_blocks), function(b) {
  others <- unlist(predictor_blocks[names(predictor_blocks) != b], use.names = FALSE)
  perm_test(rda(make_formula("Y_sc", predictor_blocks[[b]], others), data = X))
})
names(block_tests) <- names(predictor_blocks)
print(block_tests)

var_part <- do.call(varpart, c(list(Y_sc),
                               unname(lapply(predictor_blocks, make_formula, response = "")),
                               list(data = X)))
print(var_part)



X_site <- X[!duplicated(X$site_code), ]   # same order as sites / site_mean()
Y_site <- site_mean(Y_sc)

# Share of total variance that lies between sites (ceiling for site-level predictors)
sum(scale(Y_site, scale = FALSE)^2) * max_blocks / sum(Y_sc^2)

var_part_site <- do.call(varpart, c(list(Y_site),
                                    unname(lapply(predictor_blocks, make_formula, response = "")),
                                    list(data = X_site)))
var_part_site

# 8. FINAL MODEL: SYNDROME + BIOTIC BLOCK --------------------------------------
rda_final <- rda(make_formula("Y_sc", final_terms), data = X)

print(RsquareAdj(rda_final))
print(vif.cca(rda_final))

test_global <- perm_test(rda_final)
test_margin <- perm_test(rda_final, by = "margin")
test_axes   <- perm_test(rda_final, by = "axis")
print(test_global); print(test_margin); print(test_axes)


# 9. PAIRWISE SYNDROME CONTRASTS (conditioned on the biotic block) -------------
pairwise <- lapply(combn(levels(X$category_2), 2, simplify = FALSE), function(pair) {
  keep   <- X$category_2 %in% pair
  X_pair <- droplevels(X[keep, ])
  Y_pair <- Y_sc[keep, ]
  test   <- perm_test(rda(make_formula("Y_pair", predictor_blocks$syndrome,
                                       predictor_blocks$biotic),
                          data = X_pair),
                      ctrl = site_perm(X_pair$site_code, n_perm_pairwise))
  tibble(comparison = paste(pair, collapse = " vs. "),
         n_sites    = n_distinct(X_pair$site_code),
         F          = test$F[1],
         p          = test$`Pr(>F)`[1])
}) %>%
  bind_rows() %>%
  mutate(p_holm = p.adjust(p, method = "holm"))
print(pairwise)


# 10. HOMOGENEITY OF MULTIVARIATE DISPERSION AMONG SYNDROMES -------------------
dispersion <- betadisper(dist(site_mean(Y_sc)), group = sites$category_2)
print(tapply(dispersion$distances, sites$category_2, mean))

set.seed(seed)
test_dispersion <- permutest(dispersion, permutations = n_perm, pairwise = TRUE)
print(test_dispersion)
print(p.adjust(test_dispersion$pairwise$permuted, method = "holm"))


# ==============================================================================
# FIGURE 6 — RDA OF COMMUNITY PROCESSES (RDA1 x RDA2)
#
#   a) Scores of the response variables (processes) on RDA1
#   b) Scores of the response variables (processes) on RDA2
#      (bars coloured by r², on a colour scale shared by a and b)
#   c) Triplot RDA1 x RDA2: sites (mean of blocks) coloured by response
#      syndrome, 1-SD ellipses, syndrome centroids and arrows of the biotic
#      predictors (significance from marginal permutation tests)
#
# Uses the final model (section 8). Figure text is defined in LABELS and
# exported in every language in fig_langs.
# ==============================================================================


# 11. FIGURE SETTINGS ----------------------------------------------------------
fig_langs     <- c("es", "en")
out_dir       <- "./results"
save_fig      <- FALSE
fig_scaling   <- 3               # symmetric scaling, used in all panels
sign_axes     <- c(-1, 1)        # sign of RDA1 and RDA2 (arbitrary; applied to all panels)
arrow_fill    <- 0.85            # predictor arrows span this fraction of the site cloud
ellipse_level <- 1 - exp(-1/2)   # 1-SD ellipse of a bivariate normal
show_r2       <- TRUE            # print r² values next to the bars

# Processes in panels a and b, top to bottom
process_order <- c("species_diff", "rank_diff", "evenness_diff", "richness_diff",
                   "d_rank_change", "d_gains", "d_losses", "d_evenness_change",
                   "d_richness_change")
stopifnot(setequal(process_order, vars_Y))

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


# 12. SCORES -------------------------------------------------------------------

# Scores on RDA1 and RDA2, with the sign convention of sign_axes
ord_scores <- function(display) {
  sc <- scores(rda_final, display = display, choices = 1:2, scaling = fig_scaling)
  as.data.frame(sweep(sc, 2, sign_axes, "*"))
}

pct_axis <- 100 * rda_final$CCA$eig[1:2] / rda_final$tot.chi
p_axis   <- test_axes[["Pr(>F)"]][1:2]

# Processes: scores + r² (squared correlation with the LC scores)
proc_sc <- ord_scores("species")
proc_r2 <- cor(Y_sc, scores(rda_final, display = "lc", choices = 1:2))^2

proc <- bind_rows(lapply(1:2, function(k) {
  tibble(var = rownames(proc_sc), axis = k,
         score = proc_sc[[k]], r2 = proc_r2[rownames(proc_sc), k])
})) %>%
  mutate(type = ifelse(var %in% vars_diff, "diff", "chg"),
         var  = factor(var, levels = rev(process_order)))

# Sites: weighted-average scores, averaged over the blocks of each site
site_pts  <- data.frame(sites, site_mean(ord_scores("sites")), row.names = NULL)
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


# 13. PLOTS --------------------------------------------------------------------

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


# 14. EXPORT -------------------------------------------------------------------
for (lang in fig_langs) {
  fig <- make_figure(lang)
  print(fig)
  #if (save_fig) {
   # ggsave(file.path(out_dir, paste0("fig6_rda_", lang, ".png")),
    #       fig, width = 8, height = 6, dpi = 300)
  #}
}
