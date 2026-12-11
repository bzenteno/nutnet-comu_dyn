# ==============================================================================
# MULTIMODEL INFERENCE (glmulti)
# Biotic and abiotic modulators of the site-level response to NPK: distance
# between NPK and Control centroids and difference in dispersion (NPK − Control),
# as a function of climate, soil and baseline community predictors.
#
#   1. Site-level table: responses + predictors (log-transformed where skewed).
#      Responses and predictors are standardised, so slopes are in SD units and
#      comparable among predictors and responses (AICc weights are unaffected).
#   2. Collinearity check among predictors.
#   3. For each response: all Gaussian GLMs with up to max_size predictors,
#      ranked by AICc; predictor importance (sum of Akaike weights) and
#      model-averaged coefficients.
#   4. Importance plot and result tables.
#
# Sites, predictors and transformations follow rda_analysis.R.
# ==============================================================================


# 0. LIBRARIES -----------------------------------------------------------------
library(dplyr)
library(tidyr)
library(glmulti)
library(ggplot2)
library(patchwork)


# 1. PARAMETERS ----------------------------------------------------------------

# Sites (as in rda_analysis.R)
excluded_sites    <- c("sevi.us", "hero.uk", "kiny.au", "marc.ar")  # [document reason]
excluded_syndrome <- "eqmean_eqvar"  # sites with no change in composition or dispersion

# Responses (names = columns, values = plot titles)
responses <- c(centroid_distance = "Centroid distance",
               diff_variance     = "Difference in dispersion")

# Candidate predictors (names = columns, values = plot labels)
predictor_labels <- c(
  SimpsonEvenness = "Simpson's evenness",
  Evar            = "Evar",
  richness        = "Local richness",
  site_richness   = "Regional richness",
  MAP_v2          = "MAP",
  MAT_v2          = "MAT",
  MAP_VAR_v2      = "Precipitation seasonality",
  TEMP_VAR_v2     = "Temperature seasonality",
  avg_cvT         = "Interannual temperature variability",
  pct_N           = "Soil N",
  ppm_P           = "Soil P",
  ppm_K           = "Soil K",
  pH              = "Soil pH"
)
predictors <- names(predictor_labels)
log_vars   <- c("MAP_v2", "pct_N", "ppm_P", "ppm_K", "richness", "site_richness")

# Model set and criteria
max_size       <- 3     # maximum number of predictors per model
importance_min <- 0.80  # importance threshold (Su et al., 2023)
r_max          <- 0.70  # |r| above which a pair of predictors is reported as collinear

# Output
out_dir      <- "./results"
save_outputs <- TRUE


# 2. DATA ----------------------------------------------------------------------
selected_sites <- read.csv("./my_data/selected_sites.csv") %>% dplyr::select(site_code)
syndromes      <- read.csv("./results/centroid-dist_variance-diff.csv")[, -1]
climate_meta   <- read.csv("./nutnet_data/comb-by-plot-clim-soil-2025-12-09.csv",
                           na.strings = c("NULL", "", "N/A"))
soil           <- read.csv("./my_data/soil-data_summarised.csv")
community      <- read.csv("./my_data/richness_evennes.csv")
climate_inter  <- read.csv("./my_data/temp_anom.csv")

# Each variable is taken from one explicit source
sources <- list(
  list(data = syndromes,                      vars = c("category_2", names(responses))),
  list(data = climate_meta,                   vars = c("MAP_v2", "MAT_v2", "MAP_VAR_v2",
                                                       "TEMP_VAR_v2", "site_richness")),
  list(data = filter(soil, trt == "Control"), vars = c("pct_N", "ppm_P", "ppm_K", "pH")),
  list(data = community,                      vars = c("SimpsonEvenness", "Evar", "richness")),
  list(data = climate_inter,                  vars = "avg_cvT")
)
stopifnot(setequal(unlist(lapply(sources[-1], `[[`, "vars")), predictors))


# 3. SITE-LEVEL TABLE ----------------------------------------------------------
# Complete cases only, so that every model is fitted to the same sites and
# AICc values are comparable.
dat <- Reduce(function(acc, src) {
  left_join(acc,
            src$data %>% dplyr::select(site_code, all_of(src$vars)) %>% distinct(),
            by = "site_code")
}, sources, init = selected_sites) %>%
  filter(!site_code %in% excluded_sites,
         category_2 != excluded_syndrome) %>%
  drop_na(all_of(c(names(responses), predictors))) %>%
  mutate(across(all_of(log_vars), log),
         across(all_of(c(names(responses), predictors)), ~ as.numeric(scale(.x))))

stopifnot(!anyDuplicated(dat$site_code))  # one row per site
cat("Sites:", nrow(dat), "\n")
print(table(dat$category_2))


# 4. COLLINEARITY --------------------------------------------------------------
# glmulti cannot exclude pairs of predictors from the same model, so collinear
# pairs are reported here; drop one predictor of each pair from
# predictor_labels if needed.
cor_pred  <- cor(dat[predictors])
high      <- which(abs(cor_pred) > r_max & upper.tri(cor_pred), arr.ind = TRUE)
collinear <- data.frame(var1 = rownames(cor_pred)[high[, 1]],
                        var2 = colnames(cor_pred)[high[, 2]],
                        r    = round(cor_pred[high], 2))
cat("\nPairs of predictors with |r| >", r_max, ":\n")
if (nrow(collinear) > 0) print(collinear) else cat("none\n")


# 5. MULTIMODEL INFERENCE ------------------------------------------------------
n_models <- sum(choose(length(predictors), 0:max_size))  # incl. intercept-only model
cat("\nCandidate models per response:", n_models, "\n")

run_glmulti <- function(response) {
  fit <- glmulti(y = response, xr = predictors, data = dat,
                 fitfunction = "glm", family = gaussian(), level = 1,
                 maxsize = max_size, crit = "aicc", method = "h",
                 confsetsize = n_models, plotty = FALSE, report = FALSE)
  stopifnot(nrow(weightable(fit)) == n_models)  # all candidate models were kept
  fit
}

# Model-averaged coefficients (standardised slopes) and importance
averaged_table <- function(fit) {
  cf  <- coef(fit, varweighting = "Johnson")
  col <- function(pattern) cf[, grep(pattern, colnames(cf))[1]]
  tibble(predictor  = rownames(cf),
         estimate   = col("^Estimate"),
         se         = sqrt(col("variance")),
         importance = col("^Importance")) %>%
    filter(predictor != "(Intercept)") %>%
    mutate(z         = estimate / se,
           p         = 2 * pnorm(-abs(z)),
           ci_low    = estimate - qnorm(0.975) * se,
           ci_high   = estimate + qnorm(0.975) * se,
           important = importance >= importance_min) %>%
    arrange(desc(importance))
}

fits    <- lapply(setNames(names(responses), names(responses)), run_glmulti)
results <- lapply(fits, averaged_table)

for (r in names(responses)) {
  cat("\n==", responses[[r]], "==\nBest models:\n")
  print(head(weightable(fits[[r]]), 5))
  cat("\nModel-averaged coefficients and importance:\n")
  print(mutate(results[[r]], across(where(is.numeric), ~ round(.x, 3))), n = Inf)
}

# Residual diagnostics of the best model of each response
for (r in names(responses)) {
  par(mfrow = c(2, 2), oma = c(0, 0, 2, 0))
  plot(fits[[r]]@objects[[1]])
  mtext(paste("Best model:", responses[[r]]), outer = TRUE)
}
par(mfrow = c(1, 1), oma = c(0, 0, 0, 0))


# 6. IMPORTANCE PLOT -----------------------------------------------------------
axis_labels <- setNames(ifelse(predictors %in% log_vars,
                               paste(predictor_labels, "(log)"), predictor_labels),
                        predictors)
slope_lim <- max(abs(unlist(lapply(results, `[[`, "estimate"))))  # shared colour scale

importance_plot <- function(res, title) {
  ggplot(res, aes(importance, reorder(predictor, importance), fill = estimate)) +
    geom_col() +
    geom_vline(xintercept = importance_min, linetype = "dashed") +
    scale_y_discrete(labels = axis_labels) +
    scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2)) +
    scale_fill_gradient2(low = "#2166AC", mid = "grey90", high = "#B2182B",
                         limits = c(-slope_lim, slope_lim),
                         name = "Standardised\nslope") +
    labs(x = "Importance (sum of Akaike weights)", y = NULL, title = title) +
    theme_classic() +
    theme(plot.tag = element_text(face = "bold"))
}

# Shared x-axis title and colour legend; panels tagged a, b
fig_importance <- wrap_plots(Map(importance_plot, results, responses)) +
  plot_layout(guides = "collect", axis_titles = "collect") +
  plot_annotation(tag_levels = "a")
print(fig_importance)


# 7. EXPORT --------------------------------------------------------------------
if (save_outputs) {
  for (r in names(responses)) {
    write.csv(results[[r]], file.path(out_dir, paste0("glmulti_", r, ".csv")),
              row.names = FALSE)
  }
  ggsave(file.path(out_dir, "glmulti_importance.png"), fig_importance,
         width = 11, height = 4.5, dpi = 300)
}
