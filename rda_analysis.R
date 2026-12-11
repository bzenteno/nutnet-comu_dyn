# ==============================================================================
# REDUNDANCY ANALYSIS (RDA)
# Relationship between the response syndrome, baseline environmental and biotic
# conditions, and community processes (NPK − Control differences) at NutNet sites
#
#   1. Response matrix (Y): NPK − Control differences in community processes,
#      averaged over years within each site × block.
#   2. Site-level predictors (X): response syndrome + biotic, climate and soil
#      blocks.
#   3. Tests: partial RDA per predictor block and final model (syndrome + biotic
#      block), with permutations of whole sites on the site × block data.
#   4. Effect sizes (adjusted R², variation partitioning, % variance per axis)
#      on site means, because all predictors are measured at the site level.
#   5. Pairwise syndrome contrasts and homogeneity of multivariate dispersion.
#
# The figure is drawn by rda_figure.R, which uses the objects created here.
# To run the analysis without some response variables, set `exclude_Y` before
# sourcing this script (see rda_without_*.R).
# ==============================================================================


# 0. LIBRARIES -----------------------------------------------------------------
library(dplyr)
library(tidyr)
library(tibble)
library(vegan)
library(permute)


# 1. PARAMETERS ----------------------------------------------------------------

# Data filters
min_year          <- 3   # use treatment years > min_year
max_blocks        <- 3   # use blocks 1..max_blocks of each site (balanced design,
                         # required to permute whole sites)
excluded_sites    <- c("sevi.us", "hero.uk", "kiny.au", "marc.ar")  # [document reason]
excluded_syndrome <- "eqmean_eqvar"  # sites with no change in composition or dispersion

# Permutation tests
n_perm          <- 999
n_perm_pairwise <- 999
seed            <- 123

# Response variables (Y). Axis orientation in the figure is fixed by anchor
# variables in rda_figure.R, so the column order does not affect it.
change_metrics <- c("richness_change", "evenness_change", "rank_change", "gains", "losses")
vars_change    <- paste0("d_", change_metrics)  # NPK − Control in interannual changes
vars_diff      <- c("richness_diff", "evenness_diff", "rank_diff", "species_diff")
vars_Y_all     <- c(vars_change, vars_diff)

# Response variables to leave out of Y. Keeps the value set before sourcing
# (e.g. by rda_without_*.R); otherwise all variables are used.
if (!exists("exclude_Y", inherits = FALSE)) exclude_Y <- character(0)
stopifnot(all(exclude_Y %in% vars_Y_all))
vars_Y <- setdiff(vars_Y_all, exclude_Y)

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
# Missing values are checked on all response variables, so every variant of Y
# uses the same sites.
dat <- d_change %>%
  inner_join(d_diff,     by = c("site_code", "block")) %>%
  inner_join(predictors, by = "site_code") %>%
  filter(block <= max_blocks,
         !site_code %in% excluded_sites,
         category_2 != excluded_syndrome) %>%  # also drops sites without syndrome
  drop_na(all_of(c(vars_Y_all, vars_X))) %>%
  mutate(category_2 = factor(category_2),
         sample_id  = paste(site_code, block, sep = "_")) %>%
  arrange(site_code, block) %>%
  column_to_rownames("sample_id")

# Site × block level. Y: standardised (mean 0, variance 1);
# X: syndrome + standardised predictors
Y_sc <- scale(as.matrix(dat[vars_Y]))
X    <- dat[c("site_code", site_vars)]
X[vars_X] <- lapply(X[vars_X], function(v) as.numeric(scale(v)))

n_blocks <- unique(table(X$site_code))
stopifnot(length(n_blocks) == 1)  # same number of blocks per site

# Site level: one row per site (same site order in X_site and Y_site)
X_site <- X[!duplicated(X$site_code), ]
Y_site <- rowsum(Y_sc, X$site_code, reorder = FALSE) / n_blocks
stopifnot(identical(rownames(Y_site), X_site$site_code))

# Share of the variation in Y that lies among sites (the rest, among blocks
# within sites, cannot be explained by site-level predictors)
between_share <- n_blocks * sum(Y_site^2) / sum(Y_sc^2)

cat("Response variables:", paste(vars_Y, collapse = ", "), "\n")
cat("Sites:", nrow(X_site), "| Rows (site × block):", nrow(X),
    "| Among-site share of variation:", round(between_share, 3), "\n")
print(table(X_site$category_2))  # number of sites per syndrome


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


# 7. TESTS: UNIQUE FRACTION OF EACH BLOCK --------------------------------------
# Partial RDA of each block, conditioned on all other blocks
block_tests <- lapply(names(predictor_blocks), function(b) {
  others <- unlist(predictor_blocks[names(predictor_blocks) != b], use.names = FALSE)
  perm_test(rda(make_formula("Y_sc", predictor_blocks[[b]], others), data = X))
})
names(block_tests) <- names(predictor_blocks)
print(block_tests)


# 8. FINAL MODEL: SYNDROME + BIOTIC BLOCK --------------------------------------

# Tests (site × block data, whole-site permutations)
rda_final   <- rda(make_formula("Y_sc", final_terms), data = X)
test_global <- perm_test(rda_final)
test_margin <- perm_test(rda_final, by = "margin")
test_axes   <- perm_test(rda_final, by = "axis")
print(test_global); print(test_margin); print(test_axes)

# Effect sizes (site means); the ordination is the same as in rda_final
rda_site <- rda(make_formula("Y_site", final_terms), data = X_site)
pct_axis <- 100 * rda_site$CCA$eig / rda_site$tot.chi  # % of among-site variation
print(RsquareAdj(rda_site))
print(round(pct_axis, 1))
print(vif.cca(rda_site))


# 9. VARIATION PARTITIONING (site means) ---------------------------------------
var_part <- do.call(varpart, c(list(Y_site),
                               unname(lapply(predictor_blocks, make_formula, response = "")),
                               list(data = X_site)))
print(var_part)


# 10. PAIRWISE SYNDROME CONTRASTS (conditioned on the biotic block) ------------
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


# 11. HOMOGENEITY OF MULTIVARIATE DISPERSION AMONG SYNDROMES (site means) ------
dispersion <- betadisper(dist(Y_site), group = X_site$category_2)
print(tapply(dispersion$distances, X_site$category_2, mean))

set.seed(seed)
test_dispersion <- permutest(dispersion, permutations = n_perm, pairwise = TRUE)
print(test_dispersion)
print(p.adjust(test_dispersion$pairwise$permuted, method = "holm"))
