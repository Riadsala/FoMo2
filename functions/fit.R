# =============================================================================
# FIT
#
# fit_fomo() fits the model a data list (prep_stan_list()) calls for; the
# model file is chosen from the data (see load_stan_model()).
# =============================================================================

fit_fomo <- function(sl, iter = 500, chains = 4, filename = "tmp",
                     save_dir = NULL, grainsize = 1, threads_per_chain = 2,
                     pathfinder_init = FALSE, seed = NULL, init = "prior",
                     iter_warmup = iter, ...) {

  # iter: sampling iterations per chain, and warmup too unless iter_warmup
  # is given (e.g. iter = 1000, iter_warmup = 500: warmup is most of a fit's
  # time, and ESS comes from the sampling draws).
  # the fit is saved as <save_dir>/<filename>.rds; save_dir defaults to
  # scratch/ at the repo root (gitignored), so fits don't land in whichever
  # folder the calling script runs from. seed = NULL: cmdstanr draws one
  # from R's generator, which set_up_FoMo.R seeds (FOMO_SEED), so the fit
  # still depends on the random draws made before it; set seed to fix it.

  sl <- complete_stan_list(sl)
  mod <- load_stan_model(sl, model_task = "fit")

  # all fit models (single_level and multi_level) are reduce_sum-parallel
  # (see load_stan_model)
  sl$grainsize <- grainsize

  # pathfinder_init: run pathfinder() first and initialise the sampler
  # from it, instead of the starting values below. Off by default: on 5
  # hughes2024rsos participants (single-level cat model) it didn't shorten
  # warmup, so the whole fit was ~40% slower. Use it when a chain starts
  # badly (it fixed one stuck in early warmup on a real dataset);
  # fit_fomo() suggests it after a fit where one chain was much slower.
  #
  # init: "prior" (default) starts near the priors
  # (init_near_prior()). NULL is cmdstan's default: every parameter uniform
  # on (-2, 2) on its unconstrained scale, so random-effect SDs up to e^2
  # and person offsets up to +-2, which in the multi-level models starts far
  # from the posterior. A number is cmdstan's radius instead
  # of 2. A list or function goes straight to cmdstan. pathfinder_init =
  # TRUE overrides it. `...` goes to $sample() (e.g. save_warmup = TRUE).
  # Caveat: init_near_prior()'s jitter is small, so chains start close
  # together and R-hat, which relies on spread-out starts, may miss some
  # non-convergence
  own_init <- pathfinder_init || identical(init, "prior")
  if (identical(init, "prior") && !pathfinder_init) init <- init_near_prior(mod, sl, chains, seed)
  if (pathfinder_init) {
    pf <- mod$pathfinder(data = sl, num_threads = threads_per_chain, seed = seed)
    init <- pathfinder_inits(pf, mod, chains, seed)
  }

  # our own starting values cover every parameter except size-0 ones (a
  # switched-off option's, e.g. the centred direction parameters when the
  # default sum-to-zero form is used), which need none: cmdstanr would
  # warn about those on every fit
  m <- withr::with_options(list(cmdstanr_warn_inits = if (own_init) FALSE else getOption("cmdstanr_warn_inits", TRUE)),
    mod$sample(data = sl,
               iter_warmup = iter_warmup,
               iter_sampling = iter,
               chains = chains,
               threads_per_chain = threads_per_chain,
               init = init,
               seed = seed,
               ...))

  # centring per-person effects (prep_stan_list(centred_params = ), the
  # default for multi-level fits) suits lots of data per person; with
  # little it makes a funnel, so point to the non-centred fit
  centred <- unlist(sl[startsWith(names(sl), "centre_")])
  n_divergent <- sum(m$diagnostic_summary(quiet = TRUE)$num_divergent)
  if (any(centred == 1) && n_divergent > 0) {
    message(n_divergent, " divergent transitions with centred person effects (",
            paste(sub("centre_", "", names(centred)[centred == 1]), collapse = ", "),
            "). With few trials per person, try prep_stan_list(..., centred_params = \"none\")")
  }

  # a chain much slower than the others usually started somewhere bad and
  # crawled through warmup (on one real-data fit, one chain was at warmup
  # iteration 100 when the others had finished); pathfinder initial
  # values fixed it
  chain_mins <- m$time()$chains$total / 60
  if (!pathfinder_init && length(chain_mins) > 1 && max(chain_mins) > 2 * median(chain_mins)) {
    message("Chain ", which.max(chain_mins), " took ", round(max(chain_mins)), " min, against a median of ",
            round(median(chain_mins)), " min: it probably started badly. Check its draws, ",
            "and try fit_fomo(..., pathfinder_init = TRUE)")
  }

  # the data list travels with the fit (attr(fit, "fomo_sl"), kept by
  # save_object()), so predict_fomo() and fomo_compare() can use it later
  attr(m, "fomo_sl") <- sl

  if (is.null(save_dir)) {
    save_dir <- file.path(rprojroot::find_root(rprojroot::has_dir("models")), "scratch")
  }
  dir.create(save_dir, showWarnings = FALSE, recursive = TRUE)
  m$save_object(file.path(save_dir, paste0(filename, ".rds")))

  m
}

# A fit's draws of mod's parameters only (not its generated quantities,
# e.g. a fit's stored P/W/loglik: up to 77,000 columns), as a draws matrix
# for mod$generate_quantities() (predict_fomo(), sim_fomo()). Skips size-0
# parameters (no draws, and left out of cmdstanr's metadata). Only
# parameters are passed: every simplex in the models is a transformed
# parameter, recomputed exactly from them
parameter_draws <- function(fit, mod, sl) {
  sizes <- fit$metadata()$stan_variable_sizes
  model_pars <- names(mod$variables()$parameters)
  pars <- keep(model_pars, \(p) prod(sizes[[p]] %||% 0) > 0)
  draws <- posterior::as_draws_matrix(fit$draws(variables = pars))
  # a multi-level fit from before the sum-to-zero form (Nov 2026), whose
  # direction parameters were rho_psi, u_psi and fourier_coef /
  # u_fourier_coef (Fourier) or log_theta / u_log_theta (von Mises): the
  # current model's parameters for them, from those
  old_direction <- !is.null(sizes$u_psi) && is.null(sizes$m_psi) && is.null(sizes$centred_rho_psi)
  if ("m_psi" %in% model_pars && old_direction) {
    draws <- posterior::bind_draws(draws, direction_parameters(fit, sl), along = "variable")
  }
  # a fit from before groups of people (Dec 2026), for a model that has
  # them: its population parameters are group 1 of G = 1
  renamed <- add_group_index(draws, mod)
  if (old_direction || !identical(posterior::variables(renamed), posterior::variables(draws))) {
    draws <- order_like_cmdstan(renamed, model_pars)
  }
  recentre_sum_to_zero(draws)
}

# draws' variables in CmdStan's order, which generated quantities check:
# parameters as declared (model_pars), each one's elements column-major
# (first index fastest)
order_like_cmdstan <- function(draws, model_pars) {
  vars <- posterior::variables(draws)
  base <- str_remove(vars, "\\[.*")
  idx <- str_split(coalesce(str_match(vars, "\\[(.*)\\]")[, 2], ""), ",")
  depth <- max(lengths(idx))
  keys <- map(rev(seq_len(depth)), \(j) map_int(idx, \(x) coalesce(as.integer(x[j]), 0L)))
  posterior::subset_draws(draws, variable = vars[do.call(order, c(list(match(base, model_pars)), keys))])
}

# Draws from a fit without groups of people, for a model with them (G =
# 1): the population parameters that are now per condition x group get a
# group index 1 after the condition (rho_delta[k] -> rho_delta[k,1],
# b_v_logodds[k,c,j] -> b_v_logodds[k,1,c,j], ...). Exact: G = 1 is the
# same model. Draws that already have it are returned unchanged
add_group_index <- function(draws, mod) {
  pars <- mod$variables()$parameters
  grouped <- c("rho_delta", "rho_psi", "fourier_coef", "b_v_logodds", "m_psi", "eta_psi",
               "centred_rho_psi", "m_fc", "eta_fc", "centred_fourier_coef")
  vars <- posterior::variables(draws)
  base <- str_remove(vars, "\\[.*")
  n_idx <- str_count(vars, ",") + 1
  add <- base %in% intersect(grouped, names(pars)) &
    n_idx == map_int(base, \(b) pars[[b]]$dimensions %||% NA_integer_) - 1
  if (!any(add, na.rm = TRUE)) return(draws)
  vars[which(add)] <- str_replace(vars[which(add)], "\\[(\\d+)", "[\\1,1")
  posterior::variables(draws) <- vars
  draws
}

# Sum-to-zero vectors (zt_*, the multi-level fits' direction
# parameters) re-centred to sum to zero to double precision. CmdStan writes
# draws to 6 significant figures, after which a vector can sum to 1e-7, and
# Stan refuses it (tolerance 1e-8) when generated quantities read it back.
# The change, about 1e-8, is the size of that rounding
recentre_sum_to_zero <- function(draws) {
  cols <- str_subset(posterior::variables(draws), "^zt_\\w+\\[")
  if (length(cols) == 0) return(draws)
  # one vector per index without its last (person) position
  vec <- str_remove(cols, ",\\d+\\]$")
  for (v in unique(vec)) {
    i <- cols[vec == v]
    x <- unclass(draws[, i])
    draws[, i] <- x - rowMeans(x)
  }
  draws
}

# The multi-level fit models' relative and absolute direction parameters
# (centred_* when centred, else the sum-to-zero m_*, eta_*, zt_*: see the
# models), from the draws of a fit that sampled rho_psi, u_psi and
# fourier_coef / u_fourier_coef (Fourier, before Nov 27 2026) or log_theta
# / u_log_theta (von Mises, before Dec 2026) directly. Exact:
# the people's mean m = mean(u), zt = (u - m) / sigma, eta = sqrt(L) *
# (m - mu) / sigma, which the models turn back into the same mu and u
direction_parameters <- function(fit, sl) {
  L <- sl$L
  one_group <- function(mu, u, sigma, short, centred) {
    d <- as_tibble(posterior::as_draws_df(fit$draws(variables = c(mu, u, sigma))))
    mu_cols <- str_subset(names(d), paste0("^", mu, "\\["))
    if (centred) {
      # sampled as they are, under the centred names
      out <- d[c(mu_cols, str_subset(names(d), paste0("^", u, "\\[")))]
      names(out) <- paste0("centred_", names(out))
      return(out)
    }
    out <- list()
    for (col in mu_cols) {
      idx <- str_match(col, "\\[(.*)\\]")[, 2]     # "k", or "k,d"
      U <- as.matrix(d[paste0(u, "[", idx, ",", seq_len(L), "]")])
      s <- d[[paste0(sigma, "[", idx, "]")]]
      m <- rowMeans(U)
      zt <- (U - m) / s
      zt <- zt - rowMeans(zt)                       # sums to zero to rounding
      out[[paste0("m_", short, "[", idx, "]")]] <- m
      out[[paste0("eta_", short, "[", idx, "]")]] <- sqrt(L) * (m - d[[col]]) / s
      for (l in seq_len(L)) out[[paste0("zt_", short, "[", idx, ",", l, "]")]] <- zt[, l]
    }
    as_tibble(out)
  }
  psi <- one_group("rho_psi", "u_psi", "sigma_u_psi", "psi", isTRUE(sl$centre_psi == 1))
  fc <- if (get_directional_model(sl) == "von_mises") {
    one_group("log_theta", "u_log_theta", "sigma_u_log_theta", "lt", isTRUE(sl$centre_direction == 1))
  } else {
    one_group("fourier_coef", "u_fourier_coef", "sigma_u_fourier_coef", "fc", isTRUE(sl$centre_direction == 1))
  }
  # the fit's chain, iteration and draw numbers, so bind_draws() lines them up
  ids <- as_tibble(posterior::as_draws_df(fit$draws(variables = "rho_psi")))[c(".chain", ".iteration", ".draw")]
  posterior::as_draws_matrix(posterior::as_draws_df(bind_cols(psi, fc, ids)))
}

# f() with its standard output captured (cmdstanr's progress lines);
# messages, warnings and errors still show
run_quietly <- function(f) {
  out <- NULL
  utils::capture.output(out <- f())
  out
}

# One-step-ahead predictions for every observed selection, given the
# selections before it: the item sampled from the model's probabilities
# (P), the most probable item (W) and the log-likelihood of the actual
# choice (loglik), on n_draws of the posterior draws. For accuracy, and for
# fits made with prep_stan_list(save_selections = FALSE), which don't store
# them. (sim_fomo(sl, fit) differs: it simulates whole new selection
# sequences.) Runs the fit model's generated quantities with the flag on,
# reading only the fit's parameters (the model recomputes the rest), so it
# stays small however big the dataset. sl: the data list the fit was made
# with (by default the one fit_fomo() stored with it). Returns a
# CmdStanGQ object, which extract_post(pred, found, stim)
# reads like a fit.
predict_fomo <- function(fit, sl = attr(fit, "fomo_sl"), n_draws = 500, threads_per_chain = 2,
                         seed = NULL, selections = TRUE) {

  stopifnot("no data list: pass sl (fits from fit_fomo() carry their own)" = !is.null(sl))

  sl <- complete_stan_list(sl)
  # selections = FALSE: only the per-trial log_lik (kfold_fomo())
  sl$save_selections <- as.integer(selections)
  sl$grainsize <- sl$grainsize %||% 1
  mod <- load_stan_model(sl, model_task = "fit", quiet = TRUE)
  draws <- parameter_draws(fit, mod, sl)
  # the seed only for choosing the draws: set.seed() here would reset R's
  # global random numbers, which cmdstanr also uses to name its output
  # files, so two calls within a minute could write (and later delete) the
  # same file
  pick <- function() sample(nrow(draws), min(n_draws, nrow(draws)))
  idx <- if (is.null(seed)) pick() else withr::with_seed(seed, pick())
  # cmdstanr prints its progress to standard output (not as messages):
  # captured, so it doesn't clutter pages and logs. Errors still show
  run_quietly(\() mod$generate_quantities(fitted_params = draws[idx, ], data = sl,
                                     threads_per_chain = threads_per_chain, seed = seed))
}

# The data entries of a data list (prep_stan_list()): everything sized by
# items, trials or selections. Everything else (K, L, the item classes or
# dimensions, priors, directional model, centring, ...) is a setting
STAN_LIST_DATA <- c("N", "T", "z", "s", "X", "x", "y", "v", "Y", "trial", "new_trl_flag", "Ns", "f")

# A data list for the data d (list(stim, found)) with the settings of sl, an
# existing data list: sl with its data entries replaced by d's. Used to
# refit or predict a model on part of its data (kfold_fomo()) without
# knowing the prep_stan_list() arguments that made it. d must hold the same
# conditions, and people numbered as in sl (K and L are kept): a person
# renumbered in d would point at the wrong person's effects. all_people =
# TRUE: d must hold every person of sl (a missing person usually means
# renumbered people); FALSE: d may leave people out, as long as the rest
# keep sl's numbers (subset_trials(renumber_people = FALSE); kfold_fomo()'s
# held-out trials). The models are fine with people who have no trials
prep_stan_list_like <- function(sl, d, all_people = TRUE) {
  stopifnot("sl has no data: make it with prep_stan_list(stim, found = )" = !is.null(sl$Y))
  people <- sort(unique(d$stim$person))
  stopifnot("d's people must be numbered within 1..L of sl" = all(people %in% seq_len(sl$L)),
            "d must hold every person of sl (people numbered 1..L as in sl)" =
              !all_people || length(people) == sl$L)
  # prep_stan_list() wants people 1..n with no gaps: number d's people
  # consecutively for it, then point the trials (z) back at sl's people
  consecutive <- \(x) mutate(x, person = match(person, people))
  new <- suppressMessages(prep_stan_list(consecutive(d$stim), found = consecutive(d$found),
                                         xy_scaling = sl$xy_scaling %||% 10))
  new$z <- people[new$z]
  stopifnot("d has other conditions than sl" = new$K == sl$K)
  data <- intersect(STAN_LIST_DATA, names(new))   # v only with item features
  sl[data] <- new[data]
  sl
}

# K-fold cross-validation: the fallback for comparing models when loo's
# Pareto k diagnostics are poor (fomo_compare(kfold_cv = K) runs it for
# every model). Each stratum's trials (by default each person x condition)
# are dealt round the K folds in turn (in trial order), and held-out trials
# are predicted with their person's own fitted effects (prediction of a
# known person's new trials). Each stratum needs at least 2 trials, so that
# every training set holds it. A stratum with fewer than K trials is held
# out in only some folds (e.g. K = 10 with 8 trials: none in folds 9 and
# 10); every trial is still held out exactly once. For each
# fold: fit_fomo() on the other folds (save_selections = FALSE), then
# predict_fomo() with every draw on the held-out trials, whose per-trial
# log_lik give each trial's elpd. So K folds cost K fits.
# d: list(stim, found) (import_data() or simulated). The model: sl, the
# data list of a fit to all of d (attr(fit, "fomo_sl")), or prep_args, the
# prep_stan_list() arguments (e.g. directional_model, harmonics,
# dir_offset). strata: "person" must be one, as held-out trials need their
# person's effects; c("person", "condition") (default) or "person". group:
# not yet supported (leaving out whole groups, e.g. people, needs
# predictions for new people, which the models don't make yet). quiet:
# no progress output. ...: fit_fomo() arguments (iter, chains,
# threads_per_chain, ...). Returns list(elpd, folds, fits): elpd a loo
# package elpd object, one value per trial in the order of
# sort(unique(d$stim$trial)), so loo::loo_compare() compares models fitted
# to the same data and folds; folds the fold of each trial; fits each
# fold's diagnostics.
kfold_fomo <- function(d, K = 3, sl = NULL, prep_args = list(), strata = c("person", "condition"),
                       group = NULL, quiet = FALSE, filename = "kfold", save_dir = NULL, ...) {

  if (!is.numeric(K) || length(K) != 1 || is.na(K) || K < 2 || K != round(K)) {
    stop("kfold_fomo(): K must be a whole number of at least 2 (K = 1 would leave no trials to ",
         "predict); got ", deparse(K), call. = FALSE)
  }
  if (!is.null(group)) {
    stop("kfold_fomo(): group (leaving out whole groups, e.g. people) isn't supported yet: it needs ",
         "predictions for new people, which the models don't make", call. = FALSE)
  }
  if (!("person" %in% strata) || !all(strata %in% c("person", "condition"))) {
    stop("kfold_fomo(): strata must be c(\"person\", \"condition\") or \"person\": held-out trials ",
         "are predicted with their person's effects, so every fold needs every person", call. = FALSE)
  }

  folds <- d$stim |>
    distinct(person, condition, trial) |>
    arrange(person, condition, trial) |>
    mutate(fold = (row_number() - 1) %% K + 1, .by = all_of(strata))
  cells <- folds |> count(across(all_of(strata)))
  cell_name <- paste(strata, collapse = " x ")
  if (any(cells$n < 2)) {
    stop("kfold_fomo(): ", sum(cells$n < 2), " ", cell_name, " cells have only 1 trial, so the ",
         "fold holding it would have none of it to fit; drop them or use strata = \"person\"",
         call. = FALSE)
  }
  if (max(cells$n) < K) {
    stop("kfold_fomo(): K = ", K, " but no ", cell_name, " cell has more than ", max(cells$n),
         " trials, so fold ", K, " would be empty; use a smaller K", call. = FALSE)
  }
  # people keep their numbers in every fold (held-out folds may miss some),
  # so they must be 1..L as import_data() gives
  n_people <- n_distinct(folds$person)
  if (!setequal(folds$person, seq_len(n_people))) {
    stop("kfold_fomo(): people must be numbered 1..", n_people, " (as import_data() does)",
         call. = FALSE)
  }
  # each held-out fold's people: a multi-level model needs at least 2 (with
  # 1, predict_fomo() would choose the single-level model)
  thin <- folds |> summarise(people = n_distinct(person), .by = fold) |> filter(people < 2)
  if (n_people > 1 && nrow(thin) > 0) {
    stop("kfold_fomo(): fold(s) ", paste(sort(thin$fold), collapse = ", "), " would hold out ",
         "trials of only 1 person; use a smaller K", call. = FALSE)
  }

  say <- function(...) if (!quiet) message(...)
  run <- function(f) if (quiet) suppressMessages(run_quietly(f)) else f()
  short <- cells |> filter(n < K)
  if (nrow(short) > 0) {
    say("kfold_fomo(): ", nrow(short), " of ", nrow(cells), " ", cell_name, " cells have fewer ",
        "than K = ", K, " trials (fewest ", min(short$n), "), so they are held out in only some folds")
  }

  # each fold's training data list: sl's settings (sl given) or prep_args;
  # only the held-out trials' log_lik is needed, not P, W and loglik
  prep <- function(x) {
    out <- if (!is.null(sl)) prep_stan_list_like(sl, x) else
      suppressMessages(do.call(prep_stan_list, c(list(x$stim, found = x$found), prep_args)))
    out$save_selections <- 0L
    out
  }

  ll <- list(); fits <- list()
  for (k in seq_len(K)) {
    say("kfold_fomo(): fold ", k, " of ", K, " (", format(Sys.time(), "%H:%M"), ")")
    held_out <- filter(folds, fold == k)
    # people keep their numbers: every training set holds every person (each
    # cell has 2+ trials), but a held-out fold may miss some
    train <- subset_trials(d, filter(folds, fold != k), renumber_people = FALSE)
    test  <- subset_trials(d, held_out, renumber_people = FALSE)

    t0 <- Sys.time()
    sl_train <- prep(train)
    stopifnot("a training set misses a person" = n_distinct(train$stim$person) == n_people)
    fit <- run(\() fit_fomo(sl_train, filename = paste0(filename, "_fold", k), save_dir = save_dir, ...))
    # the held-out trials with the training data list's settings and people
    sl_test <- prep_stan_list_like(sl_train, test, all_people = FALSE)
    pred <- run(\() predict_fomo(fit, sl_test, n_draws = .Machine$integer.max, selections = FALSE))

    # subset_trials() numbers the held-out trials in (person, condition,
    # trial) order, as held_out is sorted: map them back to the originals
    m <- unclass(pred$draws("log_lik", format = "matrix"))
    stopifnot("held-out log_lik doesn't match the held-out trials" = ncol(m) == nrow(held_out))
    colnames(m) <- held_out$trial
    ll[[k]] <- m

    diag <- fit$diagnostic_summary(quiet = TRUE)
    fits[[k]] <- tibble(fold = k, n_train_trials = n_distinct(train$stim$trial),
                        n_test_trials = nrow(held_out),
                        wall_mins = round(as.numeric(Sys.time() - t0, units = "mins"), 1),
                        max_rhat = round(max(fit$summary(fomo_variables(fit))$rhat, na.rm = TRUE), 3),
                        n_divergent = sum(diag$num_divergent))
  }

  # one column per trial, in trial order; each column's draws come from the
  # fit that held it out (every fit has the same number of draws)
  ll <- do.call(cbind, ll)
  ll <- ll[, order(as.numeric(colnames(ll))), drop = FALSE]
  list(elpd = loo::elpd(ll), folds = folds, fits = bind_rows(fits))
}

# one init list per chain, near the priors: population parameters at their
# prior means (sl's *_mu) with a little jitter, random-effect SDs small
# (0.1-0.3), class log-odds near 0
# (near-uniform transition probabilities). So every person starts close to the population
# value, as with weak data, and each chain gets its own jitter (R-hat
# needs dispersed starts). Works for any fit model: parameter shapes come
# from a zero-iteration run, and parameters not named here are left to
# cmdstan's random inits.
init_near_prior <- function(mod, sl, chains, seed = NULL) {

  sl <- complete_stan_list(sl)
  sizes <- fomo_parameter_sizes(mod, sl)
  # seeded locally (see predict_fomo())
  if (!is.null(seed)) withr::local_seed(seed)

  jitter <- function(base, dims, sd) array(rep_len(base, prod(dims)) + rnorm(prod(dims), 0, sd), dim = dims)
  # population means -> per-person starting values, in the u_* layout: with
  # groups of people (sl$G), each person's own group's (K x G -> K x L;
  # K x G x D -> K x D x L); without, the means are recycled over people
  pers <- function(mu) {
    if (is.null(sl$G)) return(mu)
    if (length(dim(mu)) == 3) aperm(mu[, sl$group, , drop = FALSE], c(1, 3, 2))
    else mu[, sl$group, drop = FALSE]
  }

  one_chain <- function() {
    out <- list()
    for (p in names(sizes)) {
      d <- sizes[[p]]
      out[[p]] <- switch(
        p,
        rho_delta = pmax(jitter(sl$rho_delta_mu, d, 0.1), 0.05),
        rho_psi = jitter(sl$rho_psi_mu, d, 0.1),
        log_theta = jitter(sl$log_theta_mu, d, 0.1),
        fourier_coef = jitter(sl$fourier_coef_mu, d, 0.05),
        # person values (multi-level models) start near the population's
        u_delta = pmax(jitter(pers(sl$rho_delta_mu), d, 0.1), 0.05),
        u_psi = jitter(pers(sl$rho_psi_mu), d, 0.1),
        u_log_theta = jitter(sl$log_theta_mu, d, 0.1),
        u_fourier_coef = jitter(pers(sl$fourier_coef_mu), d, 0.05),
        u_logit_v = jitter(0, d, 0.1),
        # multi-level fits: relative and absolute direction, centred
        # (centred_*) or in sum-to-zero form (m_*, eta_*, zt_*; Fourier fc,
        # von Mises lt). zt must sum to zero over people, so it starts at 0
        # (everyone at m)
        centred_rho_psi = jitter(sl$rho_psi_mu, d, 0.1),
        centred_u_psi = jitter(pers(sl$rho_psi_mu), d, 0.1),
        centred_fourier_coef = jitter(sl$fourier_coef_mu, d, 0.05),
        centred_u_fourier_coef = jitter(pers(sl$fourier_coef_mu), d, 0.05),
        m_psi = jitter(sl$rho_psi_mu, d, 0.1),
        m_fc = jitter(sl$fourier_coef_mu, d, 0.05),
        eta_psi = jitter(0, d, 0.1),
        eta_fc = jitter(0, d, 0.1),
        zt_psi = array(0, dim = d),
        zt_fc = array(0, dim = d),
        # with groups: zt's free values (sums to zero within each group)
        zt_raw_psi = array(0, dim = d),
        zt_raw_fc = array(0, dim = d),
        centred_log_theta = jitter(sl$log_theta_mu, d, 0.1),
        centred_u_log_theta = jitter(sl$log_theta_mu, d, 0.1),
        m_lt = jitter(sl$log_theta_mu, d, 0.1),
        eta_lt = jitter(0, d, 0.1),
        zt_lt = array(0, dim = d),
        # cat_sym.stan: the stay log-odds
        b_stay = jitter(0, d, 0.1),
        u_stay = jitter(0, d, 0.1),
        b_v_logodds = jitter(0, d, 0.1),
        eta_v = jitter(0, d, 0.1),
        if (str_starts(p, "sigma_")) array(runif(prod(d), 0.1, 0.3), dim = d)
        else if (str_detect(p, "^z")) jitter(0, d, 0.1)
        else NULL)
    }
    out <- out[!vapply(out, is.null, logical(1))]
    # scalars as plain numbers, not length-1 arrays
    scalar <- names(out)[vapply(names(out), \(p) mod$variables()$parameters[[p]]$dimensions == 0, logical(1))]
    out[scalar] <- lapply(out[scalar], as.numeric)
    out
  }

  lapply(seq_len(chains), function(i) one_chain())
}

# the declared size of every parameter of a fit model, from a one-iteration
# run with tree depth 1 (about two gradient evaluations, plus the model's
# transformed data), whose csv header cmdstanr reads the sizes from
fomo_parameter_sizes <- function(mod, sl) {
  sl$grainsize <- sl$grainsize %||% 1
  f <- mod$sample(data = sl, chains = 1, iter_warmup = 0, iter_sampling = 1, adapt_engaged = FALSE,
                  max_treedepth = 1, threads_per_chain = 1, refresh = 0,
                  show_messages = FALSE, show_exceptions = FALSE)
  # parameters of size 0 (e.g. a switched-off option's) are left out of
  # cmdstanr's metadata: skip them (they need no initial value)
  sizes <- f$metadata()$stan_variable_sizes
  sizes[intersect(names(mod$variables()$parameters), names(sizes))]
}

# one init list per chain from random pathfinder draws. Built by hand
# because cmdstanr's init = <pathfinder fit> drops size-1 dimensions (e.g.
# b_v with 2 classes is declared (K, 2, 1) but arrives as (K, 2), and every
# chain fails at initialisation). Stan's draw columns are column-major, as
# array() fills, so each parameter is reshaped to its declared sizes
pathfinder_inits <- function(pf, mod, chains, seed = NULL) {
  pars <- mod$variables()$parameters
  sizes <- pf$metadata()$stan_variable_sizes
  # parameters of size 0 have no draws and need no initial value
  params <- keep(names(pars), \(p) prod(sizes[[p]] %||% 0) > 0)
  # sum-to-zero vectors re-centred: CmdStan's 6 significant figures leave
  # them summing to about 1e-8, which Stan refuses as an initial value
  draws <- recentre_sum_to_zero(posterior::as_draws_matrix(pf$draws(variables = params)))
  # seeded locally (see predict_fomo())
  if (!is.null(seed)) withr::local_seed(seed)
  rows <- sample(nrow(draws), chains)
  lapply(rows, function(r) {
    setNames(lapply(params, function(p) {
      if (pars[[p]]$dimensions == 0) return(as.numeric(draws[r, p]))
      cols <- grep(paste0("^", p, "\\["), colnames(draws), value = TRUE)
      array(as.numeric(draws[r, cols]), dim = sizes[[p]])
    }), params)
  })
}

# quiet: no "Loading ... model" message (predict_fomo(), which runs inside
# fomo_compare() and kfold_fomo())
load_stan_model <- function(sl, model_task, quiet = FALSE) {

  root <- rprojroot::find_root(rprojroot::has_dir("models"))

  # chosen once, in prep_stan_list(directional_model = ...)
  directional_model <- get_directional_model(sl)

  # model file from the item features, and single- or multi-level from the
  # number of participants
  item_features <- if ("n_classes" %in% names(sl)) "cat" else "spatial"
  modfile <- paste0(item_features, ".stan")
  model_type <- if (length(unique(sl$z)) > 1) "multi_level" else "single_level"
  # the symmetric transition matrix (prep_stan_list(symmetric_v = TRUE)):
  # cat_sym.stan, a multi-level Fourier fit model only
  if (isTRUE(sl$symmetric_v == 1)) {
    if (model_task != "fit") stop("symmetric_v (cat_sym.stan) has no simulate model (so far)", call. = FALSE)
    modfile <- "cat_sym.stan"
  }

  if (!quiet) message("Loading ", model_type, " ", directional_model, " model: ", modfile)

  # fit models (single_level and multi_level) sum trial log-likelihoods via
  # reduce_sum and need STAN_THREADS=TRUE to compile; simulate models are
  # unchanged and don't need it. stanc's O1 optimizer gives a further ~10%
  # speedup on these same models (checked against baseline for the single_level
  # spatial fit model: identical log-lik, posterior means within
  # MCMC noise) with no downside, so it's on whenever we compile with
  # threading.
  is_threaded <- model_task == "fit"

  cmdstan_model(file.path(root, "models", model_type, model_task, directional_model, modfile),
                cpp_options = if (is_threaded) list(stan_threads = TRUE) else list(),
                stanc_options = if (is_threaded) list("O1") else list())
}

# A data list made before an entry was added to the models gets that
# entry's default, so saved fits' data lists (attr(fit, "fomo_sl")) still
# work with predict_fomo(), sim_fomo() and refits: Fourier lists from
# before cos_only (Nov 2026) have every harmonic's sine term
complete_stan_list <- function(sl) {
  if (!is.null(sl$n_harmonics) && is.null(sl$has_sin)) {
    sl$has_sin <- as.array(rep(1L, sl$n_harmonics))
    sl$n_coef <- 2L * sl$n_harmonics
  }
  # multi-level Fourier spatial and cat lists from before groups of people
  # (Dec 2026): one group, and the population priors in the per condition x
  # group shapes (as group_prior_list())
  grouped <- !is.null(sl$n_harmonics) && length(unique(sl$z)) > 1 &&
    !isTRUE(sl$symmetric_v == 1)
  if (grouped && is.null(sl$G)) {
    K <- sl$K
    sl$G <- 1L
    sl$group <- as.array(rep(1L, sl$L))
    sl$rho_delta_mu <- matrix(sl$rho_delta_mu, K, 1)
    sl$rho_psi_mu <- matrix(sl$rho_psi_mu, K, 1)
    sl$fourier_coef_mu <- array(as.numeric(sl$fourier_coef_mu), dim = c(K, 1, sl$n_coef))
    if (!is.null(sl$n_classes)) {
      n <- sl$n_classes
      bv <- array(0, dim = c(K, 1, n, n))
      for (k in seq_len(K)) bv[k, 1, , ] <- sl$b_v_pr[[k]]
      sl$b_v_pr <- bv
    }
  }
  sl
}

get_directional_model <- function(sl) {
  # prep_stan_list() adds n_harmonics for Fourier and n_dircomps for von Mises
  if ("n_harmonics" %in% names(sl)) return("fourier")
  if ("n_dircomps" %in% names(sl)) return("von_mises")
  stop("can't tell the directional model from sl - build it with prep_stan_list()")
}
