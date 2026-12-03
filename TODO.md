# Longer-term to-do

Ideas worth doing, not yet scheduled. Each says why, and roughly how.

## Next: sampling efficiency

- **Sum-to-zero reparameterisation: done (Nov 2026).** The multi-level
  Fourier fit models sample `rho_psi` and direction as the people's mean
  plus a `sum_to_zero_vector` of deviations, with the population mean
  given that mean: the same model as non-centred, without its ridge
  (population mean against the people's average standardised offset,
  correlated -0.94 to -0.98). On K2014, H2024, C2022 and tagu2022cog (500
  + 500): direction means' minimum ESS about 100-200 -> 3000-4000,
  `rho_psi` similar, no divergences, same posteriors and loo, 10-15%
  faster. Old fits are converted for predict_fomo() (exact). Prototype
  and comparisons in scratch/fast/ (cat_stz.stan, compare_seeds2.csv).
  The von Mises models too (Dec 2026, ported from Fomo2-dev, where on
  simulated data it gave the same posterior with about 2x the
  population-mean ESS).
- **Are the direction SDs sampled well enough? Yes (Nov 2026).** The
  between-person direction SDs (`sigma_u_fourier_coef`, `sigma_u_psi`)
  are the slowest parameters. The bar: bulk and tail ESS of at least 400
  (100 per chain; Vehtari et al. 2021) and the median's Monte Carlo SE
  under 10% of the posterior SD. All 8 example fits (500 warmup + 1000
  sampling, now the examples' setting) pass: smallest SD bulk ESS 513
  (haggouch2026acta) to 1000, median SE at most 5% of the SD, no
  divergences, R-hat at most 1.005. The SE of the 97% HPDI ends isn't part
  of the bar (noisy at any sensible ESS: about 0.16 SD at ESS 400 for a
  normal posterior): 0.12-0.16 SD, 0.27 on hughes2024rsos scarcity.
  Diagnostics per fit: scratch/fast/refits_tonight.csv.
- **Per-coefficient centring** (for speed; the SDs pass without it). The slow
  SDs are the ones whose coefficients each person's data pin down well
  (person's posterior SD / between-person SD about 0.15-0.25: h1 and h2
  terms), where the non-centred form has its usual curved ridge between
  the SD and the offsets. Centring fixes those (H2024: 317 -> 1738, and the
  whole fit about twice as fast) but funnels where that ratio is high
  (K2014's harmonic 4 cosine, about 1.2: ESS 10). So centre each condition
  x coefficient whose ratio is below about 0.5 (a guess from 24 rows, two
  datasets, one seed) and keep sum-to-zero for the rest, choosing from a
  short pilot fit or a previous fit (e.g. centred_params = "auto"). Needs
  per-coefficient centring flags and index mapping in the 3 models, and
  matching changes to the inits and the old-fit conversion: about a day.
  The ratio and ESS table: scratch/fast/sd_ratio.R. The case for it:
  haggouch2026acta, about 3.5 h, of which warmup is 145 min (500
  iterations; sampling 1000 took 63).

## Low priority: gradient speed

- **Fold the class term into the matrix product.** Profiling (K2014, Nov
  2026, scratch/fast/cat_profile.stan) puts the likelihood at 99% of each
  gradient: the matrix product 32%, the class lookup (adding the log
  transition probabilities, lv[cls_flat]) 29%, the per-selection
  log_sum_exp 25%. The lookup is autodiff overhead (a new variable per
  item per selection), not arithmetic. Adding n_classes^2 one-hot rows to F
  (one per previous class x item class) and appending flat_log_v() to the
  coefficients would do it inside the matrix product: about 10% faster at
  a guess (the product grows from 7 to 11 rows). Needs the exactness
  check (scratch/fast/verify_ports.R).

## Checking the model

- **Simulation-based calibration (SBC).** Simulate many datasets from the
  priors, fit each, and check that posterior intervals cover the true
  values at their nominal rate (rank histograms). The standard check that
  the model's inference is calibrated; a methods paper will want it. Now
  affordable overnight with the faster likelihood (Nov 2026) and small
  simulated datasets.
- **Parameter recovery for `rho_psi` and the Fourier terms.** Relative
  direction (`rho_psi`) and absolute direction (`fourier_coef`) can partly
  stand in for each other (a left-to-right sweep looks like both a
  rightward preference and "keep going"). Simulate with known values,
  including ones where only one of them is non-zero, and check the fit
  separates them; this bounds how far their estimates can be interpreted.

## Model extensions

- **Lapse term.** A small mixture with a uniform choice,
  p = (1 - epsilon) softmax + epsilon / n, to absorb selections the model
  can't explain (slips, strategy changes). The best guess at the high
  Pareto k counts (about 35 of 449 trials on tagu2022cog, about 120 of
  2160 on hughes2024rsos scarcity), where a few very surprising
  selections dominate a trial. Cheap in the flat layout
  (models/include/flat_functions.stan): one log_mix per selection.
- **Longer class memory.** The transition matrix conditions on the
  previous selection's class only; priming may build up over a run (the
  fifth same-class target in a row stickier than the second). Check the
  run-length plots (`plot_runs()`) against simulations from the fit
  first; if the model misses long runs, add a run-length term.
