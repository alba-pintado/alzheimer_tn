# Step 12: comparison of the noise effects across datasets (meta-analysis)
#
# Environment: tni-r (R 4.5.3; dplyr, ggplot2). No new packages.
# Usage: Rscript 12_cross_dataset.R
#        (no dataset argument: it reads the step-09 results of every dataset
#        listed in params$meta)
# Input: results/<dataset>/09_noise_models/contrasts.csv of each dataset.
# Output: results/cross_dataset/12_cross_dataset/.
#
# Datasets are never merged at the nucleus level: each one goes through steps
# 01-09 on its own, with the same rules, and only their RESULTS are combined.
# The effect of each contrast is in units of the within-cell-type SD of the
# metric (step 09), so it is comparable across datasets even if their depth,
# region or technology differ.
#
# For each comparison set (params$meta$comparisons), metric and cell type:
#   fixed effect     inverse-variance weighted mean of the dataset effects
#   random effects   DerSimonian-Laird: adds the between-dataset variance tau^2,
#                    the honest choice when datasets differ in region and tissue
#   heterogeneity    Cochran's Q, its p-value and I^2 (share of the variation
#                    between datasets not explained by chance)
#   direction        whether all datasets agree in sign
# Standard errors come from the step-09 95 % CI in SD units, with a normal
# approximation: se = (upper - lower) / (2 * 1.96).
#
# Each set may hold ONE contrast per dataset: two contrasts of the same dataset
# (e.g. NPH Abeta-Ctrl and AbetaTau-Ctrl) share their controls and are not
# independent. With 2-3 datasets tau^2 is imprecise; random-effects results
# are read as exploratory and the per-dataset effects are always shown.
#
# Sources: DerSimonian and Laird 1986, Control Clin Trials 7:177,
# doi:10.1016/0197-2456(86)90046-2; Higgins and Thompson 2002, Stat Med 21:1539,
# doi:10.1002/sim.1186 (I^2); Borenstein et al. 2009, Introduction to
# Meta-Analysis, Wiley.

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(readr)
  library(ggplot2)
})
source("/ngs/mllorens/aruiz/alba_tfm/scripts/lib/paths.R")

cfg    <- yaml::read_yaml(file.path(config_dir, "paths.yml"))
params <- load_params(names(cfg$datasets)[1])
pars   <- params$meta
outdir <- file.path(cfg$results_root, "cross_dataset", "12_cross_dataset")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
z <- qnorm(0.975)


# (1) EFFECTS OF EVERY DATASET, adjusted model of step 09

sets <- bind_rows(lapply(names(pars$comparisons), function(set) {
  bind_rows(lapply(pars$comparisons[[set]], as_tibble)) |> mutate(set = set, .before = 1)
}))
stopifnot(!any(duplicated(sets[c("set", "dataset")])))   # one contrast per dataset and set

effects <- bind_rows(lapply(unique(sets$dataset), function(d) {
  f <- file.path(cfg$results_root, d, "09_noise_models", "contrasts.csv")
  if (!file.exists(f)) {
    warning("No step-09 contrasts for ", d, "; skipped")
    return(NULL)
  }
  read_csv(f, show_col_types = FALSE) |> filter(model == "adjusted") |> mutate(dataset = d)
})) |>
  inner_join(sets, by = c("dataset", "contrast"), relationship = "many-to-many") |>   # a contrast can enter several sets
  mutate(se = (upper_sd - lower_sd) / (2 * z)) |>
  select(set, metric, cell_type, dataset, contrast, effect_sd, lower_sd, upper_sd, se, p, fdr)
write_csv(effects, file.path(outdir, "effects_by_dataset.csv"))


# (2) META-ANALYSIS per set x metric x cell type

meta <- function(y, se) {
  w <- 1 / se^2
  fixed <- sum(w * y) / sum(w)
  q <- sum(w * (y - fixed)^2)
  k <- length(y)
  tau2 <- max(0, (q - (k - 1)) / (sum(w) - sum(w^2) / sum(w)))
  w_re <- 1 / (se^2 + tau2)
  random <- sum(w_re * y) / sum(w_re)
  se_f <- sqrt(1 / sum(w))
  se_r <- sqrt(1 / sum(w_re))
  tibble(k = k,
         fixed_sd = fixed, fixed_lower = fixed - z * se_f, fixed_upper = fixed + z * se_f,
         fixed_p = 2 * pnorm(-abs(fixed / se_f)),
         random_sd = random, random_lower = random - z * se_r, random_upper = random + z * se_r,
         random_p = 2 * pnorm(-abs(random / se_r)),
         tau2 = tau2, q = q, q_p = pchisq(q, k - 1, lower.tail = FALSE),
         i2 = if (q > 0) max(0, (q - (k - 1)) / q) else 0,
         same_direction = length(unique(sign(y))) == 1)
}

pooled <- effects |>
  group_by(set, metric, cell_type) |>
  filter(n() >= 2) |>                                 # cell type present in >= 2 datasets
  reframe(meta(effect_sd, se)) |>
  group_by(set, metric) |>
  mutate(random_fdr = p.adjust(random_p, "BH")) |>
  ungroup()
write_csv(pooled, file.path(outdir, "meta_analysis.csv"))
options(width = 200)
print(mutate(pooled, across(where(is.numeric), ~ signif(.x, 3))), n = Inf)


# (3) FOREST PLOT: datasets and the random-effects estimate, per set

plot_data <- bind_rows(
  transmute(effects, set, metric, cell_type, source = paste(dataset, contrast),
            estimate = effect_sd, lower = lower_sd, upper = upper_sd),
  transmute(pooled, set, metric, cell_type, source = "pooled (random effects)",
            estimate = random_sd, lower = random_lower, upper = random_upper))

for (s in unique(plot_data$set)) {
  d <- filter(plot_data, set == s)
  p <- ggplot(d, aes(x = estimate, y = cell_type, colour = source)) +
    geom_vline(xintercept = 0, linetype = "dashed") +
    geom_pointrange(aes(xmin = lower, xmax = upper), position = position_dodge(width = 0.6)) +
    facet_wrap(~ metric, nrow = 1) +
    labs(x = "Effect vs control (within-cell-type SD units, 95 % CI)", y = NULL, colour = NULL,
         title = s) +
    theme_bw() +
    theme(legend.position = "bottom")
  ggsave(file.path(outdir, paste0("forest_", s, ".png")), p, width = 13, height = 5, dpi = 150)
}

sessionInfo()
