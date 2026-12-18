# =============================================================================
# 09_summaries.R -- post-processing of cached results (NOT part of the cache hash)
#
#  Pure functions of the cached stage results: burden contrasts, period ratios,
#  endpoint ratio, factorial allocation, ensemble summaries, PRCC, the variants
#  table and the kappa-interval sensitivity tables. Editing them never
#  invalidates the expensive cached simulation stages.
# =============================================================================

# ---- Validation of candidate optima at tighter ODE tolerances ------------------------------
#' One row per fit: main fits, leave-one-out refits, structural variants and ensemble draws.
optimum_validation_table <- function(RES) {
  out <- list()
  if (!is.null(RES$VAL_MAIN)) out$main <- RES$VAL_MAIN |>
    dplyr::mutate(tier = "main fit", fit_id = "2010-2025", rtol_working = 1e-6, .before = 1)
  if (!is.null(RES$LOO) && "val_validated" %in% names(RES$LOO)) out$loo <- RES$LOO |>
    dplyr::select(omitted_year, observation_model, kappa, theta, loglik, dplyr::starts_with("val_")) |>
    dplyr::rename_with(function(x) sub("^val_", "", x)) |> dplyr::rename(loglik_working = loglik) |>
    dplyr::mutate(tier = "leave-one-out", fit_id = paste("omit", omitted_year), rtol_working = 1e-6, .before = 1) |>
    dplyr::select(-omitted_year)
  if (!is.null(RES$VAR$validation)) out$var <- RES$VAR$validation |>
    dplyr::mutate(tier = "variant", fit_id = variant, rtol_working = 1e-5, .before = 1) |> dplyr::select(-variant)
  if (!is.null(RES$ENS$validation)) out$ens <- RES$ENS$validation |>
    dplyr::mutate(tier = "ensemble", fit_id = paste("draw", draw), rtol_working = 1e-4, .before = 1) |> dplyr::select(-draw)
  if (!length(out)) return(NULL)
  dplyr::bind_rows(out) |> dplyr::relocate(tier, fit_id, observation_model, rtol_working, rtol_tight)
}

# ---- Burden, period and factorial summaries ----------------------------------------------------
#' Burden contrasts for scopes E = 2010-2025 (cumulative) and E = {2025}
burden_summaries <- function(annual, scopes = list(`2010-2025 cumulative` = YEARS_FIT, `2025 only` = 2025L)) {
  act <- annual |> dplyr::filter(scenario == "actual", schedule == "observed")
  cfs <- annual |> dplyr::filter(scenario != "actual", schedule == "observed")
  grp <- intersect(c("observation_model", "draw", "variant"), names(annual))
  dplyr::bind_rows(lapply(names(scopes), function(sn) {
    E <- scopes[[sn]]
    a <- act |> dplyr::filter(year %in% E) |> dplyr::group_by(dplyr::across(dplyr::all_of(grp))) |>
      dplyr::summarise(kappa = dplyr::first(kappa), theta = dplyr::first(theta),
                       burden_actual = sum(expected_local), .groups = "drop")
    cfs |> dplyr::filter(year %in% E) |>
      dplyr::group_by(dplyr::across(dplyr::all_of(c(grp, "scenario")))) |>
      dplyr::summarise(kappa_cf = dplyr::first(kappa), burden_counterfactual = sum(expected_local),
                       n_years = dplyr::n(), .groups = "drop") |>
      dplyr::left_join(a, by = grp) |>
      dplyr::mutate(scope = sn, scope_years = paste(range(E), collapse = "-"),
                    difference = burden_actual - burden_counterfactual,
                    reduction_fraction = 1 - burden_counterfactual / burden_actual,
                    reduction_percent = 100 * reduction_fraction,
                    same_kappa = abs(kappa_cf - kappa) <= 1e-12 * kappa)
  })) |>
    dplyr::mutate(scenario_label = unname(CLIMATE_SCENARIOS[scenario])) |>
    dplyr::relocate(dplyr::all_of(grp), scenario, scenario_label, scope, scope_years, n_years, kappa, theta)
}

#' Period means of annual G and ratios to the 2010-2014 reference (unweighted means)
period_summaries <- function(annual, scenario_id = "actual") {
  grp <- intersect(c("observation_model", "draw", "variant"), names(annual))
  d <- annual |> dplyr::filter(scenario == scenario_id)
  dplyr::bind_rows(lapply(names(PERIODS), function(pn) {
    d |> dplyr::group_by(dplyr::across(dplyr::all_of(c(grp, "schedule")))) |>
      dplyr::summarise(mean_G = mean(G[year %in% PERIODS[[pn]]]),
                       reference_mean_G = mean(G[year %in% PERIODS[[REFERENCE_PERIOD]]]),
                       n_years = sum(year %in% PERIODS[[pn]]), .groups = "drop") |>
      dplyr::mutate(period = pn, reference_period = REFERENCE_PERIOD,
                    excluded_years = if (grepl("excluding", pn)) "2022" else "",
                    ratio = mean_G / reference_mean_G)
  })) |>
    dplyr::mutate(climate_scenario = scenario_id,
                  schedule_label = unname(SCHEDULES[schedule]),
                  principal = schedule != "observed" & period == PRINCIPAL_PERIOD) |>
    dplyr::relocate(dplyr::all_of(grp), schedule, schedule_label, period, n_years, excluded_years,
                    mean_G, reference_period, reference_mean_G, ratio)
}

#' Secondary endpoint: G2025 / G2010 under the observed schedule, actual climate
endpoint_ratio <- function(annual) {
  grp <- intersect(c("observation_model", "draw", "variant"), names(annual))
  annual |> dplyr::filter(scenario == "actual", schedule == "observed") |>
    dplyr::group_by(dplyr::across(dplyr::all_of(grp))) |>
    dplyr::summarise(G_2010 = G[year == 2010], G_2025 = G[year == 2025],
                     G_ratio_2025_2010 = G_2025 / G_2010, .groups = "drop")
}

#' Factorial climate x introduction allocation:
#'  v00 reference climate, reference imports (common shape x reference total)
#'  v10 actual climate,    reference imports
#'  v01 reference climate, actual imports (observed schedule and totals)
#'  v11 actual climate,    actual imports
#' climate = ((v10-v00)+(v11-v01))/2 ; introduction = ((v01-v00)+(v11-v10))/2 ;
#' interaction = v11-v10-v01+v00 (already split equally; not added again).
#' NB: the introduction allocation changes annual magnitude AND seasonal shape.
factorial_by_calibration <- function(annual, I_obs, common_schedule = "common_equal_year") {
  ys <- as.character(YEARS_FIT); Iv <- unname(I_obs[ys])
  refIs <- c(`mean 2010-2014`   = mean(unname(I_obs[as.character(2010:2014)])),
             `median 2010-2024` = stats::median(unname(I_obs[as.character(2010:2024)])),
             `mean 2015-2024`   = mean(unname(I_obs[as.character(2015:2024)])))
  clim_refs <- c(detrended = "detrend_TH", `fixed-2010` = "fixed_2010")
  getG <- function(a, s, sc) { x <- a[a$scenario == s & a$schedule == sc, ]; x$G[match(YEARS_FIT, x$year)] }
  dplyr::bind_rows(lapply(split(annual, annual$observation_model), function(a) {
    ga <- getG(a, "actual", "observed"); gr <- getG(a, "actual", common_schedule)
    dplyr::bind_rows(lapply(names(clim_refs), function(cr) {
      gc <- getG(a, clim_refs[[cr]], "observed"); grc <- getG(a, clim_refs[[cr]], common_schedule)
      dplyr::bind_rows(lapply(names(refIs), function(rn) {
        refI <- refIs[[rn]]
        v00 <- sum(refI * grc); v10 <- sum(refI * gr); v01 <- sum(Iv * gc); v11 <- sum(Iv * ga)
        tibble::tibble(observation_model = a$observation_model[1], kappa = a$kappa[1], theta = a$theta[1],
                       climate_reference = cr, climate_reference_scenario = clim_refs[[cr]],
                       import_reference = rn, reference_annual_imports = refI,
                       reference_schedule = common_schedule,
                       canonical = cr == "detrended" && rn == "mean 2010-2014",
                       v00_refclimate_refimports = v00, v10_actualclimate_refimports = v10,
                       v01_refclimate_actualimports = v01, v11_actualclimate_actualimports = v11,
                       climate_allocation = ((v10 - v00) + (v11 - v01)) / 2,
                       introduction_allocation = ((v01 - v00) + (v11 - v10)) / 2,
                       interaction = v11 - v10 - v01 + v00,
                       combined_difference = v11 - v00)
      }))
    }))
  })) |>
    dplyr::mutate(identity_error = climate_allocation + introduction_allocation - combined_difference)
}

# ---- Ensemble summaries ----------------------------------------------------------------
#' Per-draw scalar outputs (matched actual/counterfactual within draw)
ensemble_outputs <- function(ENS) {
  red <- burden_summaries(ENS$annual) |>
    dplyr::filter(scenario == PRINCIPAL_SCENARIO) |>
    dplyr::select(draw, observation_model, scope, reduction_fraction) |>
    tidyr::pivot_wider(names_from = scope, values_from = reduction_fraction) |>
    dplyr::rename(reduction_fraction_cumulative = `2010-2025 cumulative`, reduction_fraction_2025 = `2025 only`)
  per <- period_summaries(ENS$annual) |>
    dplyr::filter(period == PRINCIPAL_PERIOD) |>
    dplyr::select(draw, observation_model, schedule, ratio) |>
    tidyr::pivot_wider(names_from = schedule, values_from = ratio, names_prefix = "ratio_")
  rt <- ENS$annual |> dplyr::filter(scenario == "actual", schedule == "observed", year == 2025) |>
    dplyr::transmute(draw, observation_model, Rt_peak_2025 = as.numeric(Rt_peak))
  ENS$fits |> dplyr::select(draw, observation_model, kappa, theta, converged) |>
    dplyr::left_join(endpoint_ratio(ENS$annual), by = c("draw", "observation_model")) |>
    dplyr::left_join(red, by = c("draw", "observation_model")) |>
    dplyr::left_join(per, by = c("draw", "observation_model")) |>
    dplyr::left_join(rt, by = c("draw", "observation_model"))
}

ensemble_ranges <- function(out, probs = c(0.05, 0.5, 0.95)) {
  vars <- c("kappa", "theta", "G_ratio_2025_2010", "reduction_fraction_cumulative", "reduction_fraction_2025",
            "ratio_common_equal_year", "ratio_common_volume", "ratio_observed", "Rt_peak_2025")
  out |> tidyr::pivot_longer(dplyr::all_of(vars), names_to = "output", values_to = "value") |>
    dplyr::group_by(observation_model, output) |>
    dplyr::summarise(n_draws = sum(!is.na(value)), n_flagged = sum(!converged & !is.na(value)),
                     p05 = stats::quantile(value, probs[1], na.rm = TRUE, names = FALSE),
                     median = stats::quantile(value, probs[2], na.rm = TRUE, names = FALSE),
                     p95 = stats::quantile(value, probs[3], na.rm = TRUE, names = FALSE), .groups = "drop") |>
    dplyr::mutate(interpretation = "5th-95th percentile over parameter draws (sensitivity range; not a confidence/credible interval)")
}

#' Annual ensemble bands of expected local counts, G, Rt and trend-attributable difference
ensemble_annual_bands <- function(ENS) {
  a <- ENS$annual |> dplyr::filter(schedule == "observed", scenario %in% c("actual", PRINCIPAL_SCENARIO)) |>
    dplyr::select(draw, observation_model, scenario, year, expected_local, G, Rt_peak) |>
    tidyr::pivot_wider(names_from = scenario, values_from = c(expected_local, G, Rt_peak))
  a |> dplyr::mutate(difference = expected_local_actual - .data[[paste0("expected_local_", PRINCIPAL_SCENARIO)]]) |>
    dplyr::group_by(observation_model, year) |>
    dplyr::summarise(dplyr::across(c(expected_local_actual, G_actual, Rt_peak_actual, difference),
                                   list(p05 = ~stats::quantile(.x, .05, names = FALSE),
                                        median = ~stats::quantile(.x, .5, names = FALSE),
                                        p95 = ~stats::quantile(.x, .95, names = FALSE))), .groups = "drop")
}

ensemble_weekly_bands <- function(ENS) {
  # share_*: each draw's weekly curve as a share of its own annual total (seasonal shape only)
  ENS$weekly |> dplyr::group_by(draw, observation_model, year) |>
    dplyr::mutate(share = { s <- sum(local); if (s > 0) local / s else NA_real_ }) |>
    dplyr::group_by(observation_model, year, week) |>
    dplyr::summarise(local_p05 = stats::quantile(local, .05, names = FALSE),
                     local_median = stats::quantile(local, .5, names = FALSE),
                     local_p95 = stats::quantile(local, .95, names = FALSE),
                     share_p05 = stats::quantile(share, .05, names = FALSE, na.rm = TRUE),
                     share_median = stats::quantile(share, .5, names = FALSE, na.rm = TRUE),
                     share_p95 = stats::quantile(share, .95, names = FALSE, na.rm = TRUE), .groups = "drop")
}

# ---- PRCC ----------------------------------------------------------------------------------
prcc <- function(X, y) {
  ok <- is.finite(y); X <- X[ok, , drop = FALSE]; y <- y[ok]
  R <- apply(X, 2, rank); ry <- rank(y); k <- ncol(R); n <- nrow(R)
  r <- vapply(seq_len(k), function(j) {
    Z <- cbind(1, R[, -j, drop = FALSE])
    ex <- stats::resid(stats::lm.fit(Z, R[, j])); ey <- stats::resid(stats::lm.fit(Z, ry))
    stats::cor(ex, ey)
  }, numeric(1))
  t <- r * sqrt((n - 2 - (k - 1)) / (1 - r^2))
  tibble::tibble(param = colnames(X), prcc = r, p = 2 * stats::pt(-abs(t), n - 2 - (k - 1)))
}

prcc_all <- function(ENS, out = ensemble_outputs(ENS)) {
  outputs <- c("kappa", "G_ratio_2025_2010", "reduction_fraction_cumulative", "reduction_fraction_2025",
               "ratio_common_equal_year", "Rt_peak_2025")
  dplyr::bind_rows(lapply(unique(out$observation_model), function(m) {
    o <- out |> dplyr::filter(observation_model == m)
    X <- as.matrix(ENS$design[match(o$draw, ENS$design$draw), param_ranges$name])
    dplyr::bind_rows(lapply(outputs, function(nm) prcc(X, o[[nm]]) |> dplyr::mutate(output = nm)))|>
      dplyr::mutate(observation_model = m)
  })) |>
    dplyr::left_join(param_ranges |> dplyr::select(name, label), by = c("param" = "name"))
}


# ---- Variants table ----------------------------------------------------------------------
variants_table <- function(VAR) {
  bs <- burden_summaries(VAR$annual) |> dplyr::filter(scenario == PRINCIPAL_SCENARIO) |>
    dplyr::select(variant, observation_model, scope, burden_actual, burden_counterfactual, reduction_fraction) |>
    tidyr::pivot_wider(names_from = scope, values_from = c(burden_actual, burden_counterfactual, reduction_fraction))
  names(bs) <- gsub(" ", "_", gsub("2010-2025 cumulative", "cumulative", gsub("2025 only", "2025", names(bs))))
  # common equal-year period ratio, mean(G 2020-2025) / mean(G 2010-2014), at each variant's own fit
  cr <- period_summaries(VAR$annual) |>
    dplyr::filter(schedule == "common_equal_year", period == PRINCIPAL_PERIOD) |>
    dplyr::transmute(variant, observation_model, mean_G_2010_2014_common_equal_year = reference_mean_G,
                     mean_G_2020_2025_common_equal_year = mean_G, ratio_common_equal_year = ratio)
  VAR$fits |>
    dplyr::left_join(endpoint_ratio(VAR$annual), by = c("variant", "observation_model")) |>
    dplyr::left_join(bs, by = c("variant", "observation_model")) |>
    dplyr::left_join(cr, by = c("variant", "observation_model")) |>
    dplyr::mutate(reduction_percent_cumulative = 100 * reduction_fraction_cumulative,
                  reduction_percent_2025 = 100 * reduction_fraction_2025,
                  variant = factor(variant, levels = VAR$labels)) |>
    dplyr::arrange(variant, observation_model) |>
    dplyr::mutate(variant = as.character(variant))
}

# ---- kappa profile-interval sensitivity tables ----------------------------------------------
KSENS_CTX_WORK <- "working tolerance"
KSENS_CTX_T8   <- "re-simulated rtol 1e-08"
KSENS_CTX_T10  <- "re-simulated rtol 1e-10"

#' All tables of the kappa-interval sensitivity stage. `val_main` is the main-fit
#' optimum validation (for the tight-tolerance maximum of the profile deviance).
kappa_sensitivity_tables <- function(KS, val_main) {
  g <- KS$grids; model <- KS$model
  in_grid <- function(k) vapply(k, function(x) any(abs(log(x / g$grid)) < 1e-9), logical(1))
  Q_ALL <- dplyr::bind_rows(KS$work$q, unname(lapply(KS$check, `[[`, "q"))) |>
    dplyr::mutate(kappa_role = kappa_role(kappa, g), in_grid = in_grid(kappa), .after = kappa)
  A_ALL <- dplyr::bind_rows(KS$work$annual, unname(lapply(KS$check, `[[`, "annual")))
  T_ <- list()

  # 1. tidy: every grid kappa x quantity x tolerance
  T_$kappa_sensitivity_tidy <- Q_ALL |> dplyr::filter(in_grid) |>
    dplyr::mutate(log10_kappa = log10(kappa), kappa_hat = g$khat, profile_lo = g$klo, profile_hi = g$khi,
                  observation_model = model, counterfactual = ifelse(block == "detrending", PRINCIPAL_SCENARIO, NA_character_),
                  climate = ifelse(block == "period_contrast", "actual", NA_character_)) |>
    dplyr::select(observation_model, kappa, log10_kappa, kappa_role, rtol, context, block, climate, schedule,
                  later_period, scope, counterfactual, quantity, value, kappa_hat, profile_lo, profile_hi) |>
    dplyr::arrange(context, kappa, block, schedule, later_period, scope)
  T_$kappa_sensitivity_annual_G <- A_ALL |> dplyr::filter(in_grid(kappa)) |>
    dplyr::mutate(kappa_role = kappa_role(kappa, g), .after = kappa)

  # 3. numerical verification: tolerance comparison
  key <- c("kappa", "block", "schedule", "later_period", "scope", "quantity")
  wide_tol <- Q_ALL |> dplyr::filter(context %in% c(KSENS_CTX_WORK, KSENS_CTX_T8, KSENS_CTX_T10)) |>
    dplyr::select(dplyr::all_of(key), kappa_role, in_grid, context, value) |>
    tidyr::pivot_wider(names_from = context, values_from = value)
  for (cc in c(KSENS_CTX_T8, KSENS_CTX_T10)) if (!cc %in% names(wide_tol)) wide_tol[[cc]] <- NA_real_
  T_$kappa_sensitivity_verification_tolerance <- wide_tol |>
    dplyr::rename(v_work = !!KSENS_CTX_WORK, v_1e8 = !!KSENS_CTX_T8, v_1e10 = !!KSENS_CTX_T10) |>
    dplyr::mutate(rel_err_work_vs_1e8 = v_work / v_1e8 - 1, rel_err_1e8_vs_1e10 = v_1e8 / v_1e10 - 1,
                  abs_err_work_vs_1e8 = v_work - v_1e8)

  # 4. deviance at the interval bounds (qchisq(0.95, 1) = 3.841 at the working tolerance)
  ll_tight <- if (is.null(val_main)) NA_real_ else val_main$loglik_tight_max[val_main$observation_model == model][1]
  T_$kappa_sensitivity_verification_profile_bounds <- Q_ALL |>
    dplyr::filter(kappa_role %in% c("lower_bound", "upper_bound", "kappa_hat"), block == "likelihood",
                  quantity == "profile_loglik", context %in% c(KSENS_CTX_WORK, KSENS_CTX_T8, KSENS_CTX_T10)) |>
    dplyr::mutate(reference_max = ifelse(context == KSENS_CTX_WORK, KS$fit_loglik, ll_tight),
                  reference = ifelse(context == KSENS_CTX_WORK, "working-tolerance maximum", "rtol 1e-8 maximum (optimum_validation.csv)"),
                  deviance = 2 * (reference_max - value), target = stats::qchisq(0.95, 1)) |>
    dplyr::select(context, kappa_role, kappa, profile_loglik = value, reference, reference_max, deviance, target)

  # 5. dense sweep: direction changes and jumps between adjacent kappa values
  T_$kappa_sensitivity_verification_dense_sweep <- Q_ALL |>
    dplyr::filter(context %in% c(KSENS_CTX_WORK, KSENS_CTX_T8), block != "likelihood" | quantity == "theta_profiled") |>
    dplyr::group_by(context, block, schedule, later_period, scope, quantity) |> dplyr::arrange(kappa, .by_group = TRUE) |>
    dplyr::summarise(n_kappa = dplyr::n(), min = min(value), max = max(value),
                     sign_changes_in_slope = { d <- diff(value); d <- d[abs(d) > 1e-9 * max(abs(value))]; sum(diff(sign(d)) != 0) },
                     any_sign_reversal_of_value = any(sign(value) != sign(value[1])),
                     max_step_change = max(abs(diff(value))),
                     max_step_over_median_step = max(abs(diff(value))) / stats::median(abs(diff(value))),
                     max_second_diff_over_median_step = max(abs(diff(value, differences = 2))) / stats::median(abs(diff(value))),
                     .groups = "drop")
  T_$kappa_sensitivity_verification_dense_sweep_values <- Q_ALL |> dplyr::filter(context %in% c(KSENS_CTX_WORK, KSENS_CTX_T8)) |>
    dplyr::select(context, rtol, kappa, kappa_role, in_grid, block, schedule, later_period, scope, quantity, value)

  # 6. unit-import scaling at kappa-hat and the interval bounds
  lin <- KS$lin |> dplyr::mutate(deviation_pct = ifelse(local_unit_scaled > 1e-9, 100 * (local_full_run / local_unit_scaled - 1), NA_real_))
  T_$kappa_sensitivity_verification_unit_import_scaling_annual <- lin
  T_$kappa_sensitivity_verification_unit_import_scaling <- lin |> dplyr::group_by(kappa, kappa_role, scenario) |>
    dplyr::summarise(burden_unit_scaled_2010_2025 = sum(local_unit_scaled), burden_full_run_2010_2025 = sum(local_full_run),
                     burden_deviation_pct = 100 * (sum(local_full_run) / sum(local_unit_scaled) - 1),
                     max_abs_annual_deviation_pct = max(abs(deviation_pct), na.rm = TRUE),
                     local_2025_unit_scaled = local_unit_scaled[year == 2025], local_2025_full_run = local_full_run[year == 2025],
                     .groups = "drop")
  T_
}
