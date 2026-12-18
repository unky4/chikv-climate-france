# Output tables

`run_pipeline.R` writes the tables below to `outputs/raw/` as CSV. Conventions:

* Every result table has an `observation_model` column: `negbin` (NB2, primary) or `poisson` (comparison).
* Fractions and percentages are distinguished in column names (`*_fraction`, `*_percent`).
* Climate scenarios are `actual`, `detrend_T`, `detrend_H`, `detrend_TH` (principal counterfactual) and `fixed_2010`.
* Introduction schedules are `observed`, `common_equal_year` and `common_volume`.
* 2026 never appears; it is simulated only to complete the 2025 season.

## Calibration

| Table | Content |
|---|---|
| `calibration_comparison` | κ, θ, log-likelihood, AIC and 95% profile interval per observation model, with convergence and boundary flags |
| `kappa_likelihood_grid` | log-likelihood on the global κ search grid |
| `kappa_profile_curves` | profile deviance curves (θ re-optimised at each κ under NB) |
| `optimum_validation` | every reported optimum (main fits, leave-one-out, variants, ensemble) re-maximised at a tighter ODE tolerance |
| `annual_by_calibration` | per year: observed imports and local cases, G, expected local cases, peak R<sub>t</sub> and peak vector density |
| `occurrence_insample` | probability of ≥ 1 local case per year, Brier scores |
| `kappa_by_year_poisson` | descriptive per-year Poisson inversion κ<sub>y</sub> with exact count limits |
| `linearity_check` | unit-import scaling I<sub>y</sub> G<sub>y</sub> against full ODE runs with the actual imports |
| `weekly_2025_by_calibration` | modelled vs reconstructed weekly local cases in 2025 |

## Climate and introduction contrasts

| Table | Content |
|---|---|
| `counterfactual_annual` | annual G and expected local cases for every climate scenario and schedule |
| `counterfactual_summaries` | burden under actual vs counterfactual climate and the reduction, for 2010–2025 and 2025 alone |
| `common_schedule_annual` | annual G under the observed and the two common introduction schedules |
| `common_schedule_periods` | period means of G and ratios to 2010–2014 (2015–2019, 2020–2025, 2020–2025 excluding 2022) |
| `endpoint_ratio` | secondary endpoint G<sub>2025</sub> / G<sub>2010</sub> under the observed schedules |
| `factorial_by_calibration` | climate × introduction factorial allocation for several reference choices |

## Calibration influence and sensitivity

| Table | Content |
|---|---|
| `loo_influence` | leave-one-year-out refits: κ, θ, headline contrasts and their changes from the full fit |
| `loo_full_fit_reference` | the full-fit values the leave-one-out changes refer to |
| `loo_diagnostics` | omitted-year count diagnostics, with import-only comparators |
| `kappa_sensitivity_tidy`, `kappa_sensitivity_annual_G` | headline contrasts at every evaluated κ value and ODE tolerance, long format (Table S7); annual G |
| `kappa_sensitivity_verification_*` | tolerance re-solves (rtol 10⁻⁸, 10⁻¹⁰), deviance at the interval bounds, dense-sweep smoothness and unit-import scaling at the bounds |
| `variants_by_calibration` | the nine structural variants, each recalibrated: κ, θ, reductions, endpoint ratio and common equal-year ratio |
| `variants_common_profiles` | each variant's common introduction profile compared with the main analysis profile |
| `response_surface` | mean G 2020–2025 over a grid of temperature and humidity shifts |
| `ensemble_draws` | one row per ensemble draw and model: parameters, fit and outcomes |
| `ensemble_ranges`, `ensemble_counterfactual_summaries` | percentile ranges of the outcomes over the draws |
| `ensemble_annual_bands`, `ensemble_weekly_bands` | 5th–95th percentile bands by year and by week of 2025 |
| `ensemble_accounting`, `ensemble_failures` | attempted / succeeded draws, flagged fits, and failed draws with their error |
| `prcc` | partial rank correlation of each sampled parameter with each outcome |

## Bookkeeping

| Table | Content |
|---|---|
| `checks` | every verification check with status (PASS / WARN / FAIL), value and tolerance |
| `data_quality` | per-year coverage and flags of the input data |
| `parameters` | model parameters with values, units and sources |
| `run_info` | pipeline version, cache signature, code and data hashes, seed, R and deSolve versions, time of the run |

`outputs/session_info.txt` holds the full `sessionInfo()` of the run.
