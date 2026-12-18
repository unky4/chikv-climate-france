# =============================================================================
# 11_outputs.R -- tidy CSV outputs (outputs/raw)
#
# All tables carry an explicit `observation_model` column. Fractions and
# percentages are distinguished in column names (`*_fraction`, `*_percent`).
# 2026 never appears in these tables. The column dictionary is in docs/OUTPUTS.md.
# =============================================================================

write_csv_out <- function(x, name) {
  x <- dplyr::mutate(x, dplyr::across(dplyr::where(is.array), as.vector))   # tapply() leaves 1-d arrays
  readr::write_csv(x, file.path(DIR_TAB, paste0(name, ".csv")), na = "")
  invisible(x)
}

calibration_table <- function(RES) {
  dplyr::bind_rows(lapply(RES$FITS, function(f) {
    pr <- RES$PROFILES[[f$model]]
    fit_row(f) |> dplyr::mutate(
      observation_model_label = unname(OBS_MODEL_LABEL[f$model]),
      primary = f$model == PRIMARY_MODEL,
      profile_level = pr$level, kappa_profile_lo = pr$ci_lo, kappa_profile_hi = pr$ci_hi,
      profile_status_lo = pr$status_lo, profile_status_hi = pr$status_hi,
      profile_method = if (f$model == "negbin") "likelihood ratio; theta re-optimised at every kappa" else "likelihood ratio",
      .after = observation_model)
  })) |> dplyr::mutate(delta_aic_vs_best = aic - min(aic))
}

occurrence_insample <- function(RES) {
  ys <- as.character(YEARS_FIT)
  dplyr::bind_rows(lapply(RES$FITS, function(f) {
    mu <- unname(f$mu[ys]); obs <- as.integer(unname(RES$D$L_obs[ys]) > 0)
    p <- if (f$model == "poisson") 1 - exp(-mu) else 1 - stats::dnbinom(0, mu = mu, size = f$theta)
    tibble::tibble(observation_model = f$model, diagnostic = "in-sample (all 16 years used in the fit)",
                   year = YEARS_FIT, expected_local = mu, p_occurrence = p, observed_outbreak = obs,
                   law = if (f$model == "poisson") "Poisson" else "NB2 with fitted theta",
                   brier_insample = mean((p - obs)^2), brier_base_rate = mean((mean(obs) - obs)^2))
  }))
}

write_outputs <- function(RES) {
  T_ <- list(); ys <- as.character(YEARS_FIT)
  T_$calibration_comparison <- calibration_table(RES)
  T_$kappa_likelihood_grid <- dplyr::bind_rows(lapply(RES$FITS, function(f) f$grid |> dplyr::mutate(observation_model = f$model, .before = 1)))
  T_$kappa_profile_curves <- dplyr::bind_rows(lapply(RES$PROFILES, `[[`, "curve"))
  act <- RES$ANN |> dplyr::filter(scenario == "actual", schedule == "observed")
  T_$annual_by_calibration <- act |>
    dplyr::transmute(observation_model, kappa, theta, year, imported_observed = imported,
                     local_observed = unname(RES$D$L_obs[as.character(year)]), G,
                     expected_local, Rt_peak_frozen = Rt_peak, m_peak)
  T_$common_schedule_annual <- RES$ANN |> dplyr::filter(scenario == "actual") |>
    dplyr::transmute(observation_model, kappa, schedule, schedule_label = unname(SCHEDULES[schedule]), year, G)
  T_$common_schedule_periods <- period_summaries(RES$ANN)
  T_$endpoint_ratio <- endpoint_ratio(RES$ANN) |> dplyr::mutate(note = "secondary endpoint; observed schedule mixes weather and introduction timing")
  T_$counterfactual_annual <- RES$ANN |>
    dplyr::transmute(observation_model, kappa, theta, scenario, scenario_label = unname(CLIMATE_SCENARIOS[scenario]),
                     schedule, year, imported, G, expected_local, Rt_peak_frozen = Rt_peak)
  T_$counterfactual_summaries <- burden_summaries(RES$ANN)
  T_$factorial_by_calibration <- factorial_by_calibration(RES$ANN, RES$D$I_obs)
  if ("kappa" %in% names(RES$LOO)) {
    T_$loo_influence <- RES$LOO |> dplyr::select(omitted_year, observation_model, kappa, theta, loglik, converged,
      kappa_boundary, theta_boundary, competing_optimum, refine_ok, burden_actual, burden_detrended,
      reduction_fraction, reduction_2025_fraction, ratio_equal_year, ratio_volume, ratio_equal_year_excl2022,
      ratio_volume_excl2022, endpoint_ratio_2025_2010, dplyr::starts_with("delta_"), dplyr::starts_with("relchange_")) |>
      dplyr::mutate(reduction_percent = 100 * reduction_fraction,
                    design = "fixed evaluation design: 16-year reduction, full-fit profiles/trends/periods; only L_y withheld")
    T_$loo_full_fit_reference <- RES$FULL_IC |> dplyr::mutate(reduction_percent = 100 * reduction_fraction)
    T_$loo_diagnostics <- RES$LOO |> dplyr::select(omitted_year, observation_model, kappa, theta, imported,
      observed_local, predicted_local, ratio_pred_obs, diagnostic_law, p_exceedance, log_score, p_occurrence,
      import_only_label, import_only_prediction, import_only_log_score, import_only_theta)
  } else T_$loo_influence <- RES$LOO
  T_$occurrence_insample <- occurrence_insample(RES)
  T_$linearity_check <- RES$LIN
  # weekly 2025 reported local cases from a full actual-import run at each calibration
  T_$weekly_2025_by_calibration <- dplyr::bind_rows(lapply(RES$FITS, function(f) {
    w <- run_at_kappa(RES$ctx$setup, RES$ctx$P, f$kappa, rtol = RES$ctx$rtol)$weekly |> dplyr::filter(year == 2025)
    obs <- RES$D$wk_local |> dplyr::filter(year == 2025)
    tibble::tibble(observation_model = f$model, year = 2025L, week = w$week, local_modelled = w$loc,
                   local_reconstructed = obs$locally_acquired[match(w$week, obs$week)])
  }))
  T_$kappa_by_year_poisson <- RES$KY
  T_$variants_by_calibration <- variants_table(RES$VAR)
  T_$variants_common_profiles <- RES$VAR$profiles
  if (!is.null(RES$KSENS)) {
    vm <- if (!is.null(RES$VALIDATION)) RES$VALIDATION[RES$VALIDATION$tier == "main fit", ] else NULL
    T_ <- c(T_, kappa_sensitivity_tables(RES$KSENS, vm))
  }
  T_$response_surface <- RES$SURF
  if (!is.null(RES$ENS)) {
    eo <- ensemble_outputs(RES$ENS)
    T_$ensemble_draws <- eo |> dplyr::left_join(RES$ENS$fits |> dplyr::select(draw, observation_model, loglik,
      kappa_boundary, theta_boundary, competing_optimum), by = c("draw", "observation_model"))
    if (!is.null(RES$ENS$validation) && nrow(RES$ENS$validation))
      T_$ensemble_draws <- T_$ensemble_draws |> dplyr::left_join(RES$ENS$validation |>
        dplyr::select(draw, observation_model, validated, same_peak, shortfall, kappa_tight, kappa_rel_error),
        by = c("draw", "observation_model"))
    T_$ensemble_ranges <- ensemble_ranges(eo)
    T_$ensemble_counterfactual_summaries <- burden_summaries(RES$ENS$annual)
    T_$ensemble_annual_bands <- ensemble_annual_bands(RES$ENS)
    T_$ensemble_weekly_bands <- ensemble_weekly_bands(RES$ENS)
    T_$ensemble_failures <- RES$ENS$failures
    T_$ensemble_accounting <- RES$ENS$fits |> dplyr::group_by(observation_model) |>
      dplyr::summarise(attempted = RES$ENS$n_attempted, succeeded = RES$ENS$n_succeeded,
                       failed = RES$ENS$n_attempted - RES$ENS$n_succeeded, flagged_fits = sum(!converged),
                       kappa_boundary = sum(kappa_boundary), theta_boundary = sum(theta_boundary),
                       competing_optimum = sum(competing_optimum), .groups = "drop")
    T_$prcc <- prcc_all(RES$ENS, eo)
  }
  if (!is.null(RES$VALIDATION)) T_$optimum_validation <- RES$VALIDATION
  T_$checks <- RES$CHECKS
  T_$data_quality <- data_quality(RES$D)
  T_$parameters <- parameter_table()
  T_$run_info <- tibble::tibble(pipeline_version = PIPELINE_VERSION, cache_signature = CACHE_SIGNATURE, code_hash = CODE_HASH,
                                data_hash = DATA_HASH, primary_model = PRIMARY_MODEL,
                                ensemble_included = !is.null(RES$ENS), seed = SEED, R_version = R.version.string,
                                deSolve = as.character(utils::packageVersion("deSolve")),
                                generated = format(Sys.time(), tz = "Europe/Paris"))
  T_ <- lapply(T_, function(x) dplyr::mutate(x, dplyr::across(dplyr::where(is.array), as.vector)))
  for (nm in names(T_)) write_csv_out(T_[[nm]], nm)
  writeLines(utils::capture.output(print(utils::sessionInfo())), file.path(OUTPUT_DIR, "session_info.txt"))
  T_
}
