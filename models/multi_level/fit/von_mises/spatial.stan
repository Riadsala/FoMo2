// FoMo multi-level spatial model, von Mises directional model: fit.
//
// Each selection is a categorical choice among the items left, with
// log-weights from distance (rho_delta), absolute direction (theta:
// n_dircomps von Mises lobes, kappa fixed) and relative direction (rho_psi).
//
// Multi-level: per-person effects on every term, each group centred or
// not (centre_*: prep_stan_list(centred_params)). Not centred: distance
// non-centred (offset/multiplier); relative and absolute direction in
// sum-to-zero form (see the parameters block), as in the Fourier models.
//
// The likelihood uses the flat layout (../../../include/flat_functions.stan):
// every selection has one column per item left in two matrices of data, FL
// (rows: distance, turning angle) and DC (the n_dircomps von Mises lobes at
// the item's direction), so an item's log-weight is
//   beta . FL[, item] + log1p(theta . DC[, item])
// with beta = (-rho_delta, -rho_psi) and theta that person's in that
// condition: two matrix products per trial.
//
// Data-only quantities (FL, DC and their indices) are computed once in
// transformed data; trials are summed with reduce_sum. Generated
// quantities: prior draws, per-trial log_lik (loo) and, with
// save_selections = 1, per selection P (sampled item), W (most likely item)
// and loglik.
// Simulate model: ../../simulate/von_mises/spatial.stan (computes each
// selection separately: the readable reference for this likelihood).

functions {
  #include ../../../include/FoMo_functions.stan
  #include ../../../include/von_mises_functions.stan
  #include ../../../include/flat_functions.stan

  // unnormalised log-weights of trial t's block of FL and DC: every item
  // left at each of its selections. beta: the person's (-rho_delta,
  // -rho_psi); theta: their direction weights
  row_vector trial_weights(int t, array[] int flat_start, array[] int flat_len,
                           row_vector beta, row_vector theta, matrix FL, matrix DC) {
    int st = flat_start[t];
    int len = flat_len[t];
    return beta * block(FL, 1, st, 2, len)
           + compute_absdir_weights_fixed_kappa(theta, block(DC, 1, st, rows(DC), len));
  }

  // log-likelihood of a chunk of trials (reduce_sum)
  real partial_sum_lpmf(
      array[] int trial_slice, int start, int end,
      array[] int f, array[] int s, array[] int X, array[] int z,
      array[] int sel_start_idx,
      array[] int flat_start, array[] int flat_len,
      array[] int seg_rel, array[] int chosen_rel,
      array[] vector u_delta, array[,] vector u_theta, array[] vector u_psi,
      matrix FL, matrix DC) {
    real lp = 0;

    for (t in trial_slice) {
      int k = X[t];   // condition
      int l = z[t];   // person
      // every selection's log-weights at once
      row_vector[flat_len[t]] w = trial_weights(t, flat_start, flat_len,
        [-u_delta[k, l], -u_psi[k, l]], get_person_theta(u_theta, k, l), FL, DC);
      lp += flat_trial_loglik(w, sel_start_idx[t], s[t], f[t], 1, seg_rel, chosen_rel);
    }

    return lp;
  }
}

data {
  int <lower = 1> N; // items, over all trials
  int <lower = 1> K; // conditions
  int <lower = 1> T; // trials
  int <lower = 1> L; // people

  // person of each trial
  array[T] int<lower = 1, upper = L> z;

  int <lower = 1, upper = N> Ns; // selections, over all trials
  array[Ns] int<lower = 1> Y; // selected item (index within its trial)
  array[Ns] int<lower = 1, upper = T> trial; // trial of each selection
  array[T] int<lower = 1> f; // selections per trial

  array[Ns] int<lower = 0> new_trl_flag; // selection's position in its trial (not a 0/1 flag)
  array[T] int<lower = 1> s; // items per trial

  // condition
  array[T] int<lower = 1, upper = K> X;

  // item positions
  vector[N] x;
  vector[N] y;

  // priors: distance
  vector<lower = 0>[K] rho_delta_mu;
  vector<lower = 0>[K] rho_delta_sd;

  // priors: relative direction
  vector[K] rho_psi_mu;
  vector<lower = 0>[K] rho_psi_sd;

  // absolute direction
  real<lower = 0> kappa; // von Mises concentration (FOMO_KAPPA)
  int<lower = 1> n_dircomps; // directions (4: E, N, W, S)
  vector[K] dir_offset; // absolute-direction offset per condition (radians)

  // priors: absolute direction
  matrix[K, n_dircomps] log_theta_mu;
  real log_theta_sd;

  // priors: between-person SDs
  vector<lower = 0>[K] sd_delta_lambda;
  vector<lower = 0>[K] sd_psi_lambda;
  vector<lower = 0>[n_dircomps] sd_log_theta_lambda;

  // per-person effects centred (1) or not (0): prep_stan_list(centred_params)
  int<lower = 0, upper = 1> centre_delta;
  int<lower = 0, upper = 1> centre_psi;
  int<lower = 0, upper = 1> centre_direction;

  int<lower = 1> grainsize; // reduce_sum grainsize (1: let TBB decide)

  int<lower=0, upper=1> save_selections; // 1: output P, W and loglik per selection
}

transformed data {
  // P, W and loglik have size 0 unless save_selections
  int Ns_out = save_selections ? Ns : 0;

  // conditions with sum-to-zero psi / direction parameters (0: centred)
  int K_stz_psi = centre_psi ? 0 : K;
  int K_stz_dir = centre_direction ? 0 : K;

  // start of each trial's items (cumulative s) and selections (cumulative f)
  array[T] int trial_start_idx = create_trial_start_idx(s, T);
  array[T] int sel_start_idx = create_trial_start_idx(f, T);

  // items left at each selection, and the selected item's position among them
  array[Ns, max(s)] int avail_order = compute_availability_order(Ns, T, s, f, Y);
  array[Ns] int p_at_step = compute_selected_position(Ns, T, s, f, Y);

  // the flat layout (flat_functions.stan): every selection (first_sel = 1)
  int M = count_flat(s, f, T, 1);
  array[T] int flat_start = flat_trial_start(s, f, T, 1);
  array[T] int flat_len = flat_trial_len(s, f, T, 1);
  array[Ns] int seg_rel = flat_seg_rel(s, f, T, Ns, 1);
  array[Ns] int chosen_rel = flat_chosen_rel(seg_rel, p_at_step);
  matrix[2, M] FL;            // each column's distance and turning angle
  matrix[n_dircomps, M] DC;   // each column's von Mises lobes

  {
    // distance, direction and turning angle by item id: local to this
    // block, so they are freed once copied into FL and DC
    matrix[Ns, max(s)] delta = compute_delta(Ns, Y, s, trial, x, y, new_trl_flag, trial_start_idx);
    matrix[Ns, max(s)] phi   = compute_phi(Ns, Y, s, trial, x, y, new_trl_flag, trial_start_idx);
    matrix[Ns, max(s)] psi   = compute_psi(Ns, Y, s, trial, x, y, new_trl_flag, trial_start_idx);
    // direction components for every selection, once
    array[Ns] matrix[n_dircomps, max(s)] dircomps =
      compute_dir_components_by_cond(Ns, s, trial, X, phi, kappa, n_dircomps, dir_offset);

    // each column's selection and item
    array[M, 2] int cols = flat_cols(s, f, T, 1, avail_order, M);
    for (c in 1:M) {
      int sel = cols[c, 1];
      int item = cols[c, 2];
      FL[1, c] = delta[sel, item];
      FL[2, c] = psi[sel, item];
      DC[, c] = dircomps[sel][, item];
    }
  }

  // trial ids, for reduce_sum to partition
  array[T] int trial_ids;
  for (t in 1:T) trial_ids[t] = t;

}

parameters {
  // fixed effects
  array[K] real<lower = 0> rho_delta; // distance
  // relative direction (rho_psi) and absolute direction (log_theta): with
  // their per-person values below

  // random effects

  // between-person SDs
  vector<lower = 0>[K] sigma_u_delta;
  vector<lower = 0>[K] sigma_u_psi;
  matrix<lower = 0>[K, n_dircomps] sigma_u_log_theta;

  // per-person values
  array[K] vector<offset = person_offset(to_vector(rho_delta), L, centre_delta),
                  multiplier = person_multiplier(sigma_u_delta, L, centre_delta)>[L] u_delta;

  // relative and absolute direction, population and per-person values
  // (rho_psi, u_psi, log_theta, u_log_theta: transformed parameters).
  // Centred (centre_psi / centre_direction = 1): sampled as they are
  // (centred_*). Otherwise, the default, in sum-to-zero form: for each
  // condition (and lobe), with sigma the between-person SD,
  //   u_l = m + sigma * zt_l      mu = m - sigma * eta / sqrt(L)
  // zt a sum_to_zero_vector ~ normal(0, 1), eta ~ normal(0, 1). m is the
  // people's mean, which the data pin down, and eta how far the population
  // mean mu sits from it. The same model as non-centred u ~ normal(mu,
  // sigma), but without its ridge (mu trading off against the people's mean
  // standardised offset), so the population means mix far better; and
  // unlike centring, no funnel when sigma is small. As in the Fourier
  // models. Unused sets have size 0
  array[centre_psi ? K : 0] real centred_rho_psi;
  array[centre_psi ? K : 0] vector[L] centred_u_psi;
  array[K_stz_psi] real m_psi;
  array[K_stz_psi] real eta_psi;
  array[K_stz_psi] sum_to_zero_vector[L] zt_psi;
  matrix[centre_direction ? K : 0, n_dircomps] centred_log_theta;
  array[centre_direction ? K : 0, n_dircomps] vector[L] centred_u_log_theta;
  matrix[K_stz_dir, n_dircomps] m_lt;
  matrix[K_stz_dir, n_dircomps] eta_lt;
  array[K_stz_dir, n_dircomps] sum_to_zero_vector[L] zt_lt;

}

transformed parameters {
  // relative and absolute direction: population and per-person values
  // (see their parameters)
  array[K] real rho_psi;
  array[K] vector[L] u_psi;
  matrix[K, n_dircomps] log_theta;
  array[K, n_dircomps] vector[L] u_log_theta;
  for (k in 1:K) {
    if (centre_psi) {
      rho_psi[k] = centred_rho_psi[k];
      u_psi[k] = centred_u_psi[k];
    } else {
      rho_psi[k] = m_psi[k] - sigma_u_psi[k] * eta_psi[k] / sqrt(L);
      u_psi[k] = m_psi[k] + sigma_u_psi[k] * zt_psi[k];
    }
    for (d in 1:n_dircomps) {
      if (centre_direction) {
        log_theta[k, d] = centred_log_theta[k, d];
        u_log_theta[k, d] = centred_u_log_theta[k, d];
      } else {
        log_theta[k, d] = m_lt[k, d] - sigma_u_log_theta[k, d] * eta_lt[k, d] / sqrt(L);
        u_log_theta[k, d] = m_lt[k, d] + sigma_u_log_theta[k, d] * zt_lt[k, d];
      }
    }
  }

  matrix[K, n_dircomps] theta = exp(log_theta);

  array[K, n_dircomps] vector[L] u_theta;
  for (k in 1:K) {
    for (d in 1:n_dircomps) u_theta[k, d] = exp(u_log_theta[k, d]);
  }

}

model {
  rho_delta ~ normal(rho_delta_mu, rho_delta_sd);
  rho_psi   ~ normal(rho_psi_mu,   rho_psi_sd);

  to_vector(log_theta) ~ normal(to_vector(log_theta_mu), log_theta_sd);

  // priors: between-person SDs
  sigma_u_delta ~ exponential(sd_delta_lambda);
  sigma_u_psi   ~ exponential(sd_psi_lambda);

  for (k in 1:K) {
    for (d in 1:n_dircomps) {
      sigma_u_log_theta[k, d] ~ exponential(sd_log_theta_lambda[d]);
    }
  }

  // per-person values around the population values (centred or not: see their
  // offset/multiplier)
  for (k in 1:K) u_delta[k] ~ normal(rho_delta[k], sigma_u_delta[k]);
  // relative and absolute direction: centred, or in sum-to-zero form (the
  // same model: the change of variables from (mu, u) has a constant Jacobian)
  if (centre_psi) {
    for (k in 1:K) u_psi[k] ~ normal(rho_psi[k], sigma_u_psi[k]);
  } else {
    eta_psi ~ std_normal();
    for (k in 1:K) zt_psi[k] ~ std_normal();
  }
  if (centre_direction) {
    for (k in 1:K)
      for (d in 1:n_dircomps)
        u_log_theta[k, d] ~ normal(log_theta[k, d], sigma_u_log_theta[k, d]);
  } else {
    to_vector(eta_lt) ~ std_normal();
    for (k in 1:K)
      for (d in 1:n_dircomps) zt_lt[k, d] ~ std_normal();
  }

  // likelihood, summed over trials in parallel (reduce_sum)

  target += reduce_sum(partial_sum_lpmf, trial_ids, grainsize,
    f, s, X, z, sel_start_idx, flat_start, flat_len, seg_rel, chosen_rel,
    u_delta, u_theta, u_psi, FL, DC);

}

generated quantities {
  // prior draws

  array[K] real pr_rho_delta, pr_rho_psi;
  matrix[K, n_dircomps] pr_theta;
  array[K] real pr_u_delta, pr_u_psi;
  matrix[K, n_dircomps] pr_u_log_theta;

  for (k in 1:K) {
    pr_rho_delta[k] = normal_lower0_rng(rho_delta_mu[k], rho_delta_sd[k]);
    pr_rho_psi[k]   = normal_rng(rho_psi_mu[k], rho_psi_sd[k]);
    // between-person SDs
    pr_u_delta[k] = exponential_rng(sd_delta_lambda[k]);
    pr_u_psi[k] = exponential_rng(sd_psi_lambda[k]);
    for (d in 1:n_dircomps)
      pr_u_log_theta[k, d] = exponential_rng(sd_log_theta_lambda[d]);

    for (d in 1:n_dircomps)
      pr_theta[k, d] =
        lognormal_rng(log_theta_mu[k, d], log_theta_sd);
  }

  // for extract_post()
  vector[K] directional_offset = dir_offset;

  // log-likelihood and predictions

  array[Ns_out] int P, W;
  vector[Ns_out] loglik;
  vector[T] log_lik; // per-trial log-likelihood (loo)

  loglik = rep_vector(0, Ns_out);
  log_lik = rep_vector(0, T);

  for (t in 1:T) {
    int k = X[t]; // condition
    int l = z[t]; // person
    int idx = sel_start_idx[t];

    // log-weights of the trial's selections (unnormalised), once
    row_vector[flat_len[t]] w = trial_weights(t, flat_start, flat_len,
      [-u_delta[k, l], -u_psi[k, l]], get_person_theta(u_theta, k, l), FL, DC);

    for (ii in 1:f[t]) {
      int n_avail = s[t] - ii + 1; // items left
      int p = p_at_step[idx];
      row_vector[n_avail] weights = flat_selection_weights(w, seg_rel[idx], n_avail);

      if (save_selections) loglik[idx] = weights[p];
      log_lik[t] += weights[p];
      // P: an item sampled from the weights; W: the most likely item
      // (indices within the trial)
      if (save_selections) P[idx] = avail_order[idx, categorical_rng(exp(to_vector(weights)))];
      if (save_selections) W[idx] = avail_order[idx, which_max(weights)];

      idx += 1;
    }
  }
}
