# Step 11: permutation tests and power of the noise models of step 09
#
# Environment: tni-r (R 4.5.3; lme4, lmerTest).
# Usage: Rscript 11_noise_inference.R <dataset>
# Input: results/<dataset>/09_noise_models/ (model table and contrasts).
# Output: results/<dataset>/11_noise_inference/.
#
# Step 09 answers "is there a condition effect?" with parametric p-values from
# ~20 donors. This step asks two follow-up questions on the same table:
#
# (A) PERMUTATION TEST. Are the step-09 p-values trustworthy with so few
#     donors? Condition labels are shuffled BETWEEN DONORS (each donor keeps
#     all its cell types and covariates, so the donor stays the unit), the
#     adjusted model is refitted and the condition t statistic of each cell
#     type is recorded. Permutation p = (1 + b) / (1 + m), with b the shuffles
#     with |t| at least as large as observed and m the shuffles (never zero). A max-|t| version across cell types gives a
#     family-wise adjusted p (Westfall & Young 1993, single step).
#     Caveat: shuffling breaks the age-condition link of the real data, so
#     the null is "no condition effect and no confounding"; with VIFs of
#     1.1-1.4 (step 09) this matters little.
#
# (B) POWER. Which effects could this design have detected, and how many
#     donors would a follow-up dataset need? The effect of condition inside
#     one cell type is a between-donor comparison, so its power depends on
#     the number of donors per group and the effect in within-cell-type SD
#     units, not on the metric. Two estimates:
#       analytic   two-sample t-test (power.t.test), alpha nominal and
#                  Bonferroni across cell types (a bound for BH-FDR)
#       simulated  data generated with the donor and residual variances
#                  fitted on the real data, same mixed model as step 09
#                  (without covariates), Satterthwaite p-values.
#     They should agree; the simulation checks that the mixed model does not
#     buy extra power for a per-cell-type contrast.
#     Minimum detectable effect (MDE) = smallest effect with >= 80 % power.
#
# (C) CONVERGENCE. A mixed model is fitted by an iterative optimiser; a fit
#     that stops early, or a donor variance estimated as zero (singular fit),
#     can give unstable fixed effects (beta). For each metric the adjusted
#     model is refitted with four lme4 optimisers (as lme4::allFit) and we
#     record: convergence warnings, singularity, the spread of the condition
#     coefficients across optimisers (should be ~0) and, for singular fits,
#     the same coefficients from an ordinary least-squares model without the
#     donor term (a singular mixed model reduces to it, so they should match).
#
# (D) METRIC SELECTION. Step 07 computes ~11 noise metrics and step 09 models
#     four. This makes the choice explicit: Spearman correlation between
#     donors of every metric pair, inside each cell type (so cell-type
#     differences do not inflate it), averaged over cell types with Fisher's z.
#     Metrics are grouped by hierarchical clustering on 1 - |rho| and cut at
#     |rho| >= inference$redundancy_rho: metrics of one group carry the same
#     information, so one per group is enough. The suggested representative is
#     the one least correlated with sequencing depth (UMIs). The output says
#     whether the four metrics of step 09 cover every group.
#
# (E) INFLUENCE OF EACH DONOR. With ~20 donors one atypical donor (e.g. one
#     with very low depth) can drive a result. The adjusted model is refitted
#     leaving out one donor at a time; for each condition effect we report its
#     range, the most influential donor, and how many refits change its sign
#     or its significance (p < alpha) relative to the full fit.
#
# (F) EQUIVALENCE (TOST). A non-significant effect does not show that there is
#     no effect. Two one-sided tests check whether the condition effect lies
#     inside +/- delta within-cell-type SD (inference$equivalence_sd): p_tost
#     = max of the two one-sided p-values; p_tost < alpha means the effect is
#     smaller than delta. Same model, Satterthwaite df and SD units as step 09
#     (pooled residual SD of metric ~ cell_type). The smallest bound that the
#     90 % CI excludes is also reported.
#
# Sources: Zimmerman et al. 2021, Nat Commun 12:738, doi:10.1038/s41467-021-21038-1
# and Squair et al. 2021, Nat Commun 12:5692, doi:10.1038/s41467-021-25960-2
# (donor, not nucleus, as the replicate); Phipson and Smyth 2010, Stat Appl Genet
# Mol Biol 9:39, doi:10.2202/1544-6115.1585 (permutation p-values); Westfall and
# Young 1993, Resampling-Based Multiple Testing, Wiley (max-|t| adjustment);
# Bates et al. 2015, J Stat Softw 67(1), doi:10.18637/jss.v067.i01 (lme4);
# Kuznetsova et al. 2017, J Stat Softw 82(13), doi:10.18637/jss.v082.i13
# (lmerTest, Satterthwaite); Bates et al. 2015 and lme4 help("convergence") and
# help("isSingular") for the convergence and singularity checks; Fisher 1921,
# Metron 1:3 (z transform to average correlations); Schuirmann 1987,
# J Pharmacokinet Biopharm 15:657, doi:10.1007/BF01068419, and Lakens 2017, Soc
# Psychol Personal Sci 8:355, doi:10.1177/1948550617697177 (TOST).

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(readr)
  library(ggplot2)
  library(lmerTest)
})
source("/ngs/mllorens/aruiz/alba_tfm/scripts/lib/paths.R")

dataset <- get_dataset()
paths  <- load_paths(dataset)
params <- load_params(dataset)
set.seed(params$seed)
outdir <- step_dir(paths, "11_noise_inference")
pars   <- params$inference
n_cores <- pars$n_cores
alpha   <- pars$alpha

conditions <- params$dataset$conditions            # first = reference
covariates <- params$dataset$covariates
min_donors <- params$de$min_donors_per_group
metrics    <- c("scallop_noise", "gcl", "cor_dist", "man_dist")
quiet_ctrl <- lmerControl(check.conv.singular = .makeCC("ignore", tol = 1e-4))

data <- read_csv(file.path(paths$results_dir, "09_noise_models", "model_input_donor_celltype.csv"),
                 show_col_types = FALSE) |>
  mutate(condition = factor(condition, levels = conditions), cell_type = factor(cell_type),
         across(any_of("sex"), factor))

# Cell types with >= min_donors donors in every condition for a metric (as step 09).
metric_data <- function(metric) {
  d <- filter(data, !is.na(.data[[metric]]))
  ok <- count(d, cell_type, condition) |>
    complete(cell_type, condition, fill = list(n = 0)) |>
    group_by(cell_type) |>
    summarise(ok = min(n) >= min_donors, .groups = "drop") |>
    filter(ok) |>
    pull(cell_type)
  filter(d, cell_type %in% ok) |> droplevels()
}

# Nested parametrisation: one coefficient per cell type x non-reference
# condition, equal to the emmeans contrast of step 09, so no emmeans call is
# needed inside the permutation loop.
adjusted_formula <- function(metric) {
  as.formula(paste(metric, "~ cell_type + cell_type:condition +",
                   paste(c(covariates, "depth"), collapse = " + "), "+ (1 | donor)"))
}

condition_t <- function(fit) {
  cf <- coef(summary(fit))
  cf <- cf[grepl(":condition", rownames(cf)), , drop = FALSE]
  setNames(cf[, "t value"], rownames(cf))
}


# (A) PERMUTATION TEST

donor_cond <- distinct(data, donor, condition)
n_perm <- pars$n_permutations

# The same shuffles are used for every metric, so their results are comparable.
perms <- replicate(n_perm, sample(donor_cond$condition), simplify = FALSE)

permute_metric <- function(metric) {
  d <- metric_data(metric)
  f <- adjusted_formula(metric)
  t_obs <- condition_t(lme4::lmer(f, data = d, control = quiet_ctrl))

  t_null <- parallel::mclapply(perms, function(lab) {
    d$condition <- lab[match(d$donor, donor_cond$donor)]
    # A shuffle can leave a cell type without one condition; skip it.
    fit <- tryCatch(lme4::lmer(f, data = d, control = quiet_ctrl), error = function(e) NULL)
    if (is.null(fit)) return(rep(NA_real_, length(t_obs)))
    condition_t(fit)[names(t_obs)]
  }, mc.cores = n_cores) |> do.call(what = rbind)

  valid <- complete.cases(t_null)
  t_null <- t_null[valid, , drop = FALSE]
  max_null <- apply(abs(t_null), 1, max)

  tibble(metric = metric, term = names(t_obs), t_obs = unname(t_obs),
         p_perm = sapply(seq_along(t_obs), function(j)
           (1 + sum(abs(t_null[, j]) >= abs(t_obs[j]))) / (1 + nrow(t_null))),
         p_perm_fwer = sapply(abs(t_obs), function(t) (1 + sum(max_null >= t)) / (1 + nrow(t_null))),
         n_valid_permutations = nrow(t_null)) |>
    mutate(cell_type = sub("^cell_type(.*):condition.*$", "\\1", term),
           contrast = paste0(sub("^.*:condition", "", term), "-", conditions[1]),
           .after = metric)
}

perm <- bind_rows(lapply(metrics, permute_metric)) |> select(-term)

# Side by side with the parametric p-values of step 09.
step09 <- file.path(paths$results_dir, "09_noise_models", "contrasts.csv")
if (file.exists(step09)) {
  perm <- read_csv(step09, show_col_types = FALSE) |>
    filter(model == "adjusted") |>
    select(metric, contrast, cell_type, p_parametric = p, fdr_parametric = fdr) |>
    right_join(perm, by = c("metric", "contrast", "cell_type"))
}
perm <- perm |> group_by(metric) |> mutate(fdr_perm = p.adjust(p_perm, "BH")) |> ungroup()
write_csv(perm, file.path(outdir, "permutation_tests.csv"))
options(width = 200)
print(mutate(perm, across(where(is.numeric), ~ signif(.x, 3))), n = Inf)

if ("p_parametric" %in% names(perm)) {
  p <- ggplot(perm, aes(p_parametric, p_perm, colour = cell_type)) +
    geom_abline(linetype = "dashed") +
    geom_point(size = 2) +
    facet_wrap(~ metric) +
    coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
    labs(x = "Parametric p (step 09, Satterthwaite)", y = "Permutation p",
         colour = "Cell type") +
    theme_bw()
  ggsave(file.path(outdir, "permutation_vs_parametric.png"), p, width = 9, height = 7, dpi = 150)
}



# (C) CONVERGENCE AND STABILITY OF THE FIXED EFFECTS

check_convergence <- function(metric) {
  d <- metric_data(metric)
  f <- adjusted_formula(metric)
  # Default control here (not quiet_ctrl), so that the convergence and
  # singularity checks of lme4 run and allFit can rebuild the call.
  fit <- suppressMessages(suppressWarnings(lme4::lmer(f, data = d)))
  warn <- fit@optinfo$conv$lme4$messages
  singular <- lme4::isSingular(fit)
  beta <- lme4::fixef(fit)
  cond <- grepl(":condition", names(beta))

  # Refit with each optimiser of lme4 (the core of lme4::allFit, written out
  # so that it runs inside a function); the condition coefficients should agree.
  optimisers <- c("bobyqa", "Nelder_Mead", "nlminbwrap", "nloptwrap")
  all_fits <- lapply(setNames(optimisers, optimisers), function(o) tryCatch(
    suppressMessages(suppressWarnings(
      lme4::lmer(f, data = d, control = lme4::lmerControl(optimizer = o)))),
    error = function(e) NULL))
  ok <- !sapply(all_fits, is.null)
  betas <- sapply(all_fits[ok], lme4::fixef)[cond, , drop = FALSE]
  spread <- apply(betas, 1, function(b) diff(range(b)))
  opt_warn <- sapply(all_fits[ok], function(m) length(m@optinfo$conv$lme4$messages) > 0)

  # Without the donor term (ordinary least squares).
  ols <- coef(lm(reformulate(attr(terms(lme4::nobars(f)), "term.labels"), metric), data = d))

  estimates <- tibble(metric = metric, term = names(beta)[cond], beta_lmer = unname(beta[cond]),
                      beta_spread_optimisers = unname(spread),
                      beta_ols = unname(ols[names(beta)[cond]])) |>
    mutate(cell_type = sub("^cell_type(.*):condition.*$", "\\1", term),
           contrast = paste0(sub("^.*:condition", "", term), "-", conditions[1]),
           .after = metric) |>
    select(-term)

  summary <- tibble(metric = metric,
                    converged = length(warn) == 0,
                    convergence_messages = paste(warn, collapse = "; "),
                    singular = singular,
                    donor_sd = attr(lme4::VarCorr(fit)$donor, "stddev"),
                    residual_sd = sigma(fit),
                    n_optimisers = sum(ok),
                    n_optimisers_warning = sum(opt_warn),
                    max_beta_spread = max(spread),
                    max_diff_vs_ols = max(abs(estimates$beta_lmer - estimates$beta_ols)))
  list(summary = summary, estimates = estimates)
}

conv <- lapply(metrics, check_convergence)
conv_summary <- bind_rows(lapply(conv, `[[`, "summary"))
conv_estimates <- bind_rows(lapply(conv, `[[`, "estimates"))
write_csv(conv_summary, file.path(outdir, "convergence_check.csv"))
write_csv(conv_estimates, file.path(outdir, "convergence_estimates.csv"))
print(mutate(conv_summary, across(where(is.numeric), ~ signif(.x, 3))))


# (D) METRIC SELECTION: redundancy between all noise metrics

noise_dir <- file.path(paths$results_dir, "07_noise")
all_metrics <- c("scallop_noise", "gcl", "cor_dist", "euc_dist", "man_dist", "cor_dist_invar",
                 "euc_dist_invar", "man_dist_invar", "cor_dist_median", "pairwise_euc")

per_group_all <- read_csv(file.path(noise_dir, "noise_per_nucleus.csv"), show_col_types = FALSE) |>
  group_by(donor, cell_type) |>
  summarise(across(any_of(all_metrics), median), UMIs = median(sum), .groups = "drop") |>
  left_join(select(data, donor, cell_type, scallop_noise, gcl), by = c("donor", "cell_type")) |>
  left_join(read_csv(file.path(noise_dir, "pairwise_per_donor_celltype.csv"), show_col_types = FALSE) |>
              select(donor, cell_type, pairwise_euc = pairwise_euc_mean),
            by = c("donor", "cell_type"))
all_metrics <- intersect(all_metrics, names(per_group_all))
vars <- c(all_metrics, "UMIs")

# Within each cell type with enough donors, then averaged with Fisher's z.
by_type <- per_group_all |>
  group_by(cell_type) |>
  filter(n() >= 2 * min_donors) |>
  group_map(~ cor(select(.x, all_of(vars)), method = "spearman", use = "pairwise.complete.obs"))
z_mean <- Reduce(`+`, lapply(by_type, function(m) atanh(pmin(pmax(m, -0.999), 0.999)))) / length(by_type)
rho <- tanh(z_mean)
diag(rho) <- 1

thr <- pars$redundancy_rho
tree <- hclust(as.dist(1 - abs(rho[all_metrics, all_metrics])), method = "complete")
groups <- cutree(tree, h = 1 - thr)
metric_groups <- tibble(metric = all_metrics, group = groups[all_metrics],
                        rho_with_umis = rho[all_metrics, "UMIs"],
                        in_step09 = all_metrics %in% metrics) |>
  group_by(group) |>
  mutate(suggested = metric == metric[which.min(abs(rho_with_umis))],
         group_covered_by_step09 = any(in_step09)) |>
  ungroup() |>
  arrange(group, abs(rho_with_umis))

write_csv(as_tibble(round(rho, 3), rownames = "metric"), file.path(outdir, "metric_correlation_donor.csv"))
write_csv(metric_groups, file.path(outdir, "metric_groups.csv"))
print(mutate(metric_groups, across(where(is.numeric), ~ signif(.x, 3))), n = Inf)
uncovered <- unique(metric_groups$group[!metric_groups$group_covered_by_step09])
message(if (length(uncovered) == 0) "Step-09 metrics cover every group of redundant metrics."
        else paste("Groups without a step-09 metric:", paste(uncovered, collapse = ", ")))

ord <- vars[c(tree$order, length(vars))]
heat <- as.data.frame(as.table(rho[ord, ord]), responseName = "rho") |>
  mutate(Var1 = factor(Var1, levels = ord), Var2 = factor(Var2, levels = rev(ord)))
p <- ggplot(heat, aes(Var1, Var2, fill = rho)) +
  geom_tile(colour = "white") +
  geom_text(aes(label = sprintf("%.2f", rho)), size = 2.5) +
  scale_fill_gradient2(low = "#2a78d6", mid = "#f0efec", high = "#e34948", midpoint = 0,
                       limits = c(-1, 1), name = "Spearman rho") +
  labs(x = NULL, y = NULL,
       caption = sprintf("Between donors, within cell type, averaged (Fisher z). Groups cut at |rho| >= %s.", thr)) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1), panel.grid = element_blank())
ggsave(file.path(outdir, "metric_correlation_donor.png"), p, width = 8, height = 7, dpi = 150)


# (E) INFLUENCE OF EACH DONOR (leave one out) and (F) EQUIVALENCE (TOST)

# Condition effects with Satterthwaite df, in raw and SD units (as step 09).
condition_effects <- function(metric, d) {
  fit <- suppressMessages(suppressWarnings(
    lmerTest::lmer(adjusted_formula(metric), data = d, control = quiet_ctrl)))
  cf <- coef(summary(fit))
  cf <- cf[grepl(":condition", rownames(cf)), , drop = FALSE]
  sd_within <- sigma(lm(as.formula(paste(metric, "~ cell_type")), data = d))
  tibble(term = rownames(cf), estimate = cf[, "Estimate"], se = cf[, "Std. Error"],
         df = cf[, "df"], p = cf[, "Pr(>|t|)"], sd_within = sd_within) |>
    mutate(cell_type = sub("^cell_type(.*):condition.*$", "\\1", term),
           contrast = paste0(sub("^.*:condition", "", term), "-", conditions[1]),
           effect_sd = estimate / sd_within) |>
    select(-term)
}

loo <- bind_rows(lapply(metrics, function(m) {
  d <- metric_data(m)
  full <- condition_effects(m, d) |> select(cell_type, contrast, full_sd = effect_sd, full_p = p)
  bind_rows(parallel::mclapply(levels(factor(d$donor)), function(out) {
    dd <- droplevels(filter(d, donor != out))
    res <- tryCatch(condition_effects(m, dd), error = function(e) NULL)
    if (is.null(res)) return(NULL)
    mutate(res, metric = m, left_out = out)
  }, mc.cores = n_cores)) |>
    left_join(full, by = c("cell_type", "contrast"))
}))
write_csv(loo, file.path(outdir, "leave_one_donor_out.csv"))

loo_summary <- loo |>
  group_by(metric, contrast, cell_type) |>
  summarise(full_sd = first(full_sd), full_p = first(full_p),
            min_sd = min(effect_sd), max_sd = max(effect_sd),
            most_influential_donor = left_out[which.max(abs(effect_sd - full_sd))],
            shift_sd = max(abs(effect_sd - full_sd)),
            sign_changes = sum(sign(effect_sd) != sign(full_sd)),
            significance_changes = sum((p < alpha) != (full_p < alpha)),
            n_refits = n(), .groups = "drop")
write_csv(loo_summary, file.path(outdir, "leave_one_donor_out_summary.csv"))
print(mutate(loo_summary, across(where(is.numeric), ~ signif(.x, 3))), n = Inf)

p <- ggplot(loo, aes(x = effect_sd, y = cell_type)) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  geom_point(alpha = 0.4, size = 1) +
  geom_point(aes(x = full_sd), colour = "#e34948", size = 2.5, shape = 18) +
  facet_grid(contrast ~ metric) +
  labs(x = "Condition effect (within-cell-type SD) leaving out one donor", y = NULL,
       caption = "Grey: one refit per left-out donor. Red: all donors.") +
  theme_bw()
ggsave(file.path(outdir, "leave_one_donor_out.png"), p, width = 10, height = 5, dpi = 150)

# (F) TOST on the full fit, for every equivalence bound in params.
bounds <- unlist(pars$equivalence_sd)
tost <- bind_rows(lapply(metrics, function(m) mutate(condition_effects(m, metric_data(m)), metric = m))) |>
  mutate(lower90_sd = (estimate - qt(1 - alpha, df) * se) / sd_within,
         upper90_sd = (estimate + qt(1 - alpha, df) * se) / sd_within,
         # Smallest symmetric bound the 90 % CI excludes: equivalence holds for any delta above it.
         equivalent_above_sd = pmax(abs(lower90_sd), abs(upper90_sd))) |>
  crossing(delta_sd = bounds) |>
  mutate(p_lower = pt((estimate + delta_sd * sd_within) / se, df, lower.tail = FALSE),
         p_upper = pt((estimate - delta_sd * sd_within) / se, df),
         p_tost = pmax(p_lower, p_upper),
         equivalent = p_tost < alpha) |>
  select(metric, contrast, cell_type, delta_sd, effect_sd, lower90_sd, upper90_sd,
         equivalent_above_sd, p_tost, equivalent)
write_csv(tost, file.path(outdir, "equivalence_tost.csv"))
print(mutate(tost, across(where(is.numeric), ~ signif(.x, 3))), n = Inf)

p <- ggplot(distinct(tost, metric, contrast, cell_type, effect_sd, lower90_sd, upper90_sd),
            aes(x = effect_sd, y = cell_type)) +
  annotate("rect", xmin = -min(bounds), xmax = min(bounds), ymin = -Inf, ymax = Inf,
           fill = "#1baf7a", alpha = 0.12) +
  geom_vline(xintercept = c(-1, 1) * min(bounds), linetype = "dotted") +
  geom_vline(xintercept = 0, linetype = "dashed") +
  geom_pointrange(aes(xmin = lower90_sd, xmax = upper90_sd)) +
  facet_grid(contrast ~ metric) +
  labs(x = "Condition effect (within-cell-type SD, 90 % CI)", y = NULL,
       caption = sprintf("Shaded: equivalence region +/- %s SD. A CI inside it means equivalence (TOST, alpha = %s).",
                         min(bounds), alpha)) +
  theme_bw()
ggsave(file.path(outdir, "equivalence_tost.png"), p, width = 10, height = 5, dpi = 150)

# (B) POWER

effects   <- unlist(pars$effects_sd)
n_grid    <- unlist(pars$donors_per_group)
n_types   <- max(sapply(metrics, function(m) nlevels(metric_data(m)$cell_type)))

# Analytic: two-sample t-test per cell type.
analytic <- expand_grid(n_per_group = n_grid, effect_sd = effects,
                        level = c("nominal", "bonferroni")) |>
  mutate(power = mapply(function(n, d, lv) {
    if (d == 0) return(if (lv == "nominal") alpha else alpha / n_types)
    power.t.test(n = n, delta = d, sd = 1, type = "two.sample",
                 sig.level = if (lv == "nominal") alpha else alpha / n_types)$power
  }, n_per_group, effect_sd, level))

mde <- expand_grid(n_per_group = n_grid, level = c("nominal", "bonferroni")) |>
  mutate(mde_sd = mapply(function(n, lv) {
    power.t.test(n = n, power = pars$target_power, sd = 1, type = "two.sample",
                 sig.level = if (lv == "nominal") alpha else alpha / n_types)$delta
  }, n_per_group, level))

# MDE of the real design: for each metric, cell type and condition vs the
# reference, from the donors of both groups (harmonic mean of the two sizes,
# because power.t.test needs equal groups).
observed_design <- bind_rows(lapply(metrics, function(m) {
  n <- count(metric_data(m), cell_type, condition)
  ref <- filter(n, condition == conditions[1]) |> select(cell_type, n_ref = n)
  filter(n, condition != conditions[1]) |>
    transmute(cell_type, contrast = paste0(condition, "-", conditions[1]), n_cond = n) |>
    left_join(ref, by = "cell_type") |>
    mutate(metric = m, .before = 1)
})) |>
  mutate(mde_sd_nominal = mapply(function(a, b) {
    power.t.test(n = 2 / (1 / a + 1 / b), power = pars$target_power, sd = 1,
                 sig.level = alpha)$delta
  }, n_ref, n_cond))

# Simulated: variance components of each metric from the real data, in SD units.
var_components <- bind_rows(lapply(metrics, function(m) {
  d <- metric_data(m)
  vc <- as.data.frame(lme4::VarCorr(lme4::lmer(adjusted_formula(m), data = d, control = quiet_ctrl)))
  s_d <- vc$vcov[vc$grp == "donor"]
  s_e <- vc$vcov[vc$grp == "Residual"]
  tibble(metric = m, n_cell_types = nlevels(d$cell_type),
         donor_share = s_d / (s_d + s_e))          # intraclass correlation
}))

simulate_power <- function(metric, n, effect) {
  vcm <- filter(var_components, metric == !!metric)
  k <- vcm$n_cell_types
  donors <- tibble(donor = factor(seq_len(2 * n)),
                   condition = factor(rep(conditions[1:2], each = n), levels = conditions[1:2]))
  grid <- expand_grid(donor = donors$donor, cell_type = factor(paste0("t", seq_len(k)))) |>
    left_join(select(donors, donor, condition), by = "donor")
  hit <- unlist(parallel::mclapply(seq_len(pars$n_simulations), function(i) {
    u <- rnorm(2 * n, sd = sqrt(vcm$donor_share))
    g <- mutate(grid,
                y = u[as.integer(donor)] +
                  effect * (condition == conditions[2] & cell_type == "t1") +
                  rnorm(n(), sd = sqrt(1 - vcm$donor_share)))
    fit <- lmerTest::lmer(y ~ cell_type + cell_type:condition + (1 | donor), data = g,
                          control = quiet_ctrl)
    cf <- coef(summary(fit))
    cf[grep("^cell_typet1:condition", rownames(cf)), "Pr(>|t|)"] < alpha
  }, mc.cores = n_cores))
  mean(hit)
}

simulated <- expand_grid(metric = metrics, n_per_group = unlist(pars$simulation_donors_per_group),
                         effect_sd = effects) |>
  mutate(power = mapply(simulate_power, metric, n_per_group, effect_sd))

write_csv(analytic, file.path(outdir, "power_analytic.csv"))
write_csv(mde, file.path(outdir, "mde_by_donors.csv"))
write_csv(observed_design, file.path(outdir, "mde_observed_design.csv"))
write_csv(var_components, file.path(outdir, "variance_components.csv"))
write_csv(simulated, file.path(outdir, "power_simulated.csv"))
print(var_components)
print(mde, n = Inf)
print(observed_design, n = Inf)

# Power curves: analytic (lines) and simulated (points), nominal alpha.
p <- ggplot(filter(analytic, level == "nominal"),
            aes(n_per_group, power, colour = factor(effect_sd))) +
  geom_hline(yintercept = pars$target_power, linetype = "dashed") +
  geom_line() +
  geom_point(data = simulated, aes(shape = metric), size = 2) +
  scale_x_log10(breaks = n_grid) +
  labs(x = "Donors per group (log scale)", y = sprintf("Power (alpha = %s)", alpha),
       colour = "Effect (SD)", shape = "Simulated\n(metric)") +
  theme_bw()
ggsave(file.path(outdir, "power_curves.png"), p, width = 8, height = 5, dpi = 150)

sessionInfo()
