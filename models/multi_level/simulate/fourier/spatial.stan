// FoMo multi-level spatial model, Fourier directional model: simulate.
//
// Each selection is a categorical choice among the items left, with
// log-weights from distance (rho_delta), absolute direction (fourier_coef:
// {cos, sin} per harmonic, or cos only) and relative direction (rho_psi).
//
// Multi-level: per-person effects on every term (always non-centred here).
// Groups of people (G; 1: none): population values per condition x group,
// each person's effects centred on their own group's; between-person SDs
// per condition, shared by the groups (as the fit model).
//
// Simulates selection sequences Q from the priors (model block), or from a
// fit's draws (generate_quantities()). Parameters are declared in the same
// order as in the fit model, which generate_quantities() relies on.

functions {
  #include ../../../include/FoMo_functions.stan
  #include ../../../include/fourier_functions.stan

}

data {
  int <lower = 1> N; // items, over all trials
  int <lower = 1> K; // conditions
  int <lower = 1> T; // trials
  int <lower = 1> L; // people

  array[T] int<lower = 1, upper = L> z; // person of each trial
  int<lower = 1> G; // groups of people (1: none)
  array[L] int<lower = 1, upper = G> group; // each person's group
  array[T] int<lower = 1, upper = K> X; // condition
  array[T] int<lower = 1> s; // items per trial

  // item positions
  vector[N] x;
  vector[N] y;

  // priors (or values to simulate from)

  // distance
  matrix<lower = 0>[K, G] rho_delta_mu; // means per condition x group
  vector<lower = 0>[K] rho_delta_sd;
  // relative direction
  matrix[K, G] rho_psi_mu;
  vector<lower = 0>[K] rho_psi_sd;

  // harmonics to fit, e.g. {1, 2, 4} (n_harmonics: Stan needs data array
  // sizes)
  int<lower = 1> n_harmonics;
  array[n_harmonics] int harmonics;
  // 1: the harmonic's sine term is fitted, 0: cosine only
  // (prep_stan_list(cos_only)); n_coef: the number of coefficients,
  // n_harmonics + sum(has_sin)
  array[n_harmonics] int<lower = 0, upper = 1> has_sin;
  int<lower = 1> n_coef;
  vector[K] dir_offset; // absolute-direction offset per condition (radians)

  // absolute direction
  array[K] matrix[G, n_coef] fourier_coef_mu;
  vector[n_coef] fourier_coef_sd;

  // priors: between-person SDs
  vector<lower = 0>[K] sd_delta_lambda;
  vector<lower = 0>[K] sd_psi_lambda;
  vector<lower = 0>[n_coef] sd_fourier_coef_lambda;
}

transformed data {
  int H2 = n_coef; // width of fourier_coef: cos (and sin) per harmonic
  if (n_coef != fourier_n_coef(has_sin)) reject("n_coef must be n_harmonics + sum(has_sin)");
  array[G] int n_in_group = group_sizes(group, G); // checks every group has people

}

parameters {
  // fixed effects
  // per condition x group
  array[K] row_vector<lower = 0>[G] rho_delta; // distance
  array[K] row_vector[G] rho_psi; // relative direction
  array[K] matrix[G, H2] fourier_coef; // absolute direction

  // random effects

  // between-person SDs
  vector<lower = 0>[K] sigma_u_delta;
  vector<lower = 0>[K] sigma_u_psi;
  matrix<lower = 0>[K, H2] sigma_u_fourier_coef;

  // per-person values
  array[K] vector<offset = person_offset(rho_delta, group, 0),
                  multiplier = person_multiplier(sigma_u_delta, L, 0)>[L] u_delta;
  array[K] vector<offset = person_offset(rho_psi, group, 0),
                  multiplier = person_multiplier(sigma_u_psi, L, 0)>[L] u_psi;
  array[K, H2] vector<offset = person_offset(fourier_coef, group, 0),
                      multiplier = person_multiplier(sigma_u_fourier_coef, L, 0)>[L] u_fourier_coef;
}

model {
  for (k in 1:K) {
    rho_delta[k] ~ normal(rho_delta_mu[k], rho_delta_sd[k]);
    rho_psi[k]   ~ normal(rho_psi_mu[k],   rho_psi_sd[k]);
    for (g in 1:G)
      fourier_coef[k][g] ~ normal(fourier_coef_mu[k][g], fourier_coef_sd');
  }

  // priors: between-person SDs
  sigma_u_delta ~ exponential(sd_delta_lambda);
  sigma_u_psi   ~ exponential(sd_psi_lambda);

  for (k in 1:K) {
    for (d in 1:H2) {
      sigma_u_fourier_coef[k, d] ~ exponential(sd_fourier_coef_lambda[d]);
    }
  }

  // per-person values around the population values (centred or not: see their
  // offset/multiplier)
  for (k in 1:K) u_delta[k] ~ normal(rho_delta[k, group], sigma_u_delta[k]);
  for (k in 1:K) u_psi[k] ~ normal(rho_psi[k, group], sigma_u_psi[k]);

  for (k in 1:K)
    for (d in 1:H2)
      u_fourier_coef[k, d] ~ normal(fourier_coef[k][group, d], sigma_u_fourier_coef[k, d]);

}

generated quantities {
  array[N] int Q = rep_array(0, N);

  // for extract_post()
  vector[K] directional_offset = dir_offset;
  // label fourier_coef's columns (extract_fourier())
  array[n_harmonics] int fourier_harmonics = harmonics;
  array[n_harmonics] int fourier_has_sin = has_sin;

  {
    int pos = 1;

    for (t in 1:T) {
      int nt = s[t];
      int k = X[t];
      row_vector[nt] item_available = rep_row_vector(1, nt);
      // this trial's items
      vector[nt] xt = segment(x, pos, nt);
      vector[nt] yt = segment(y, pos, nt);

      // item-by-item distance and direction
      matrix[nt, nt] delta; // distance
      matrix[nt, nt] phi; // absolute direction
      row_vector[nt] psi; // relative direction
      array[nt] matrix[H2, nt] basis;

      for (i in 1:nt) {
        delta[i,] = to_row_vector(sqrt((xt - xt[i])^2 + (yt - yt[i])^2));
        phi[i,] =   to_row_vector(atan2((yt - yt[i]), (xt - xt[i])));
        basis[i] = compute_fourier_basis_row(phi[i,], harmonics, has_sin, dir_offset[k], nt);
      }

      // this person's values
      row_vector[H2] person_coef = get_person_fourier_coef(u_fourier_coef, k, z[t]);

      for (ii in 1:nt) {
        row_vector[nt] weights = rep_row_vector(0, nt);

        if (ii > 1) {
          weights += -u_delta[k, z[t]] * delta[Q[pos+ii-2],];
          weights += compute_fourier_absdir_weights(person_coef, basis[Q[pos+ii-2]]);

        if (ii > 2) {
            // from the third: relative direction
            psi = compute_psi_from_phi(phi, Q[pos+ii-2], Q[pos+ii-3], nt);
            weights += -u_psi[k, z[t]] * psi;
        }
      }

      // log-probabilities over the items left
      weights = normalise_weights(weights, item_available);

      int q = categorical_rng(exp(to_vector(weights)));
      Q[pos+ii-1] = q;
      item_available[q] = 0;

    }

    pos = pos + s[t];

    }
  }
}
