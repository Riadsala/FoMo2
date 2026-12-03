##########################################################################
# Multi-level cat model with groups of people (a between-person factor, as
# well as the within-person conditions): simulate data for two groups with
# known parameters, fit the model, check parameter recovery at the
# condition x group and per-person level, estimate the group differences,
# and run posterior predictive checks. groups.qmd renders this script; the
# "## ----" lines mark its chunks.
##########################################################################

## ---- load
# import packages and load our functions
source("../../../../functions/set_up_FoMo.R")

# sampler settings: warmup and sampling iterations per chain (the same in
# every example)
n_iter <- 500
n_post_draws <- 50   # posterior draws for posterior predictive simulation

## ---- stimuli
spec <- list(
  K = 2,
  nrow = 8, ncol = 8,
  prop_missing = 0.25,
  v_type = "cat",
  n_classes = 2)

# 16 people, the first 8 in group A and the rest in group B; everyone does
# both conditions
stim <- generate_stim(spec, n_trials = 10, n_people = 16, n_groups = 2)

distinct(stim, person, group) |> count(group)

## ---- simulate
# the values shared by both groups: as in the multi-level cat example
simparams_cat <- list(
  b_v_pr = list(matrix(c(0.85, 0.15,
                         0.45, 0.55),
                       nrow = spec$n_classes),
                matrix(c(0.50, 0.50,
                         0.20, 0.80),
                       nrow = spec$n_classes)))

simparams_spa <- list(
  rho_delta_mu = c(0.75, 1.50),
  rho_psi_mu = c(-1, 1),
  # absolute direction, Fourier-124 ({cos, sin} per harmonic, h4 cos only): condition
  # one prefers the four cardinal directions (h4), two rightwards (h1)
  #                       h1: a, b   h2: a, b   h4: a (cos only)
  fourier_coef_mu = rbind(c(0,   0,     0, 0,     0.8),
                          c(1.5, 0,     0, 0,     0)))

# random effects: each SD is drawn from exponential(sd_lambda), shared by
# the groups
simparams_sd <- list(
  sd_lambda = list(
    b_v = 2,
    rho_delta = c(5, 5),
    rho_psi = c(10, 10),
    fourier_coef = c(4, 4, 4)))

# what differs in group B (one list per group, in group order; group A
# has the shared values): stronger distance attraction in both conditions,
# and a weaker rightward preference in condition two
simparams_groups <- list(
  groups = list(
    A = list(),
    B = list(rho_delta_mu = c(1.25, 2.00),
             fourier_coef_mu = rbind(c(0,   0,     0, 0,     0.8),
                                     c(0.5, 0,     0, 0,     0)))))

simparams <- c(simparams_sd, simparams_spa, simparams_cat, simparams_groups)

sl_sim <- prep_stan_list(stim, simparams)

sim <- sim_fomo(sl_sim, iter = 1, chains = 1)

found <- extract_pred(sim, stim)

## ---- fig-trial
plot_trial(found, stim)

## ---- trial-stats
trial_stats <- compute_trial_stats(found)

head(trial_stats)

## ---- groundtruth
# the values the simulation used, per condition x group cell, and each
# person's values, read from its draw; and the true group differences
post_sim <- extract_post(sim, found)
groundtruth <- groundtruth_from_sim(simparams, post_sim)
true_differences <- group_differences(post_sim)

## ---- fit_prep
sl <- prep_stan_list(stim, found = found,
                     centred_params = "none",
                     save_selections = TRUE)

## ---- fit
# a fixed seed, so the chains are the same on every run
fit <- fit_fomo(sl, iter = n_iter, chains = 4, seed = FOMO_SEED)

## ---- fit-summary
# estimates and convergence, and parameter recovery: are the values used
# to simulate the data inside the posterior's 97% HPDIs?
fomo_summary(fit, sim, random_effects = TRUE, cond_labels = levels(stim$condition),
             group_labels = levels(stim$group))

## ---- fig-traces
plot_post_traces(fit)

## ---- loo
loo_result <- fit$loo()
loo_result

# the trials with a high Pareto k, worst first
check_high_pareto_k(loo_result, sl)

## ---- fig-post
post <- extract_post(fit, found, stim)
plot_post(post, groundtruth = groundtruth)

## ---- fig-differences
differences <- group_differences(post)
plot_group_differences(differences, true_differences,
                       parameters = c("rho_delta", "rho_psi", "h1 cos", "h1 sin", "h4 cos"))

## ---- differences-table
# each difference's median and 97% HPDI, and the true value
differences |>
  group_by(condition, parameter) |>
  median_hdci(value, .width = max(FOMO_HPDI_WIDTHS)) |>
  left_join(select(true_differences, condition, parameter, true = value),
            by = c("condition", "parameter")) |>
  select(parameter, condition, median = value, lower = .lower, upper = .upper, true) |>
  arrange(parameter, condition) |>
  knitr::kable(digits = 2)

## ---- fig-person-spatial
plot_post_per_person_spatial(post, groundtruth)

## ---- fig-accuracy
plot_post_accuracy(post$acc, stim, found)

## ---- sim-posterior
sim_post <- sim_fomo(sl, fit, iter = n_post_draws)

# the model doesn't predict when a trial stops: keep as many simulated
# selections per trial as the data have
extract_pred(sim_post, stim) |>
  semi_join(found, by = c("trial", "n")) -> found_post

## ---- fig-sim-stats
# compare per-trial foraging statistics between the training data and data
# simulated from the fitted posterior
sim_stats <- compute_trial_stats(found_post)
plot_trial_stats(trial_stats, sim_stats)
