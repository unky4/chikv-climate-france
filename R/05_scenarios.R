# =============================================================================
# 05_scenarios.R -- climate counterfactuals, common introduction schedules,
#                   burden contrasts, period ratios and factorial allocation
#
#  Definitions:
#   * trend_slopes(): OLS slopes of ANNUAL MEAN temperature / RH over the
#     calibration years, excluding climatological tail-fill and 2026;
#   * modify_detrend(): continuous daily subtraction slope * (t - 2010-01-01)/365.25,
#     seasonal and daily variation retained;
#   * common profiles from 2010-2024 only: equal-year (normalise each year, average
#     shares, renormalise) and volume-weighted (pool weekly counts, normalise);
#   * period ratio = mean(G[2020:2025]) / mean(G[2010:2014]) (unweighted means of annual G);
#   * burden B(E) = sum_{y in E} I_y G_y; reduction(E) = 1 - B_cf(E) / B_actual(E),
#     same kappa (and theta) in both climates, no recalibration.
#  Evaluation is organised around a reusable "context" so that the same code
#  serves the main fits (both observation models), LOO, the kappa-interval
#  sensitivity, the structural variants and the parameter ensemble.
# =============================================================================

# ---- 1. Climate modifiers ------------------------------------------------------------
trend_slopes <- function(clim_daily) {
  d <- clim_daily[clim_daily$year %in% YEARS_FIT & !clim_daily$tail_fill, ]
  ann <- tibble::tibble(year = d$year, Tc = d$Tc, Hc = d$Hc) |>
    dplyr::group_by(year) |>
    dplyr::summarise(Tc = mean(Tc), Hc = mean(Hc), .groups = "drop")
  c(T = unname(stats::coef(stats::lm(ann$Tc ~ ann$year))[2]),
    H = unname(stats::coef(stats::lm(ann$Hc ~ ann$year))[2]))
}
modify_detrend <- function(slopes, which = c("T", "H")) {
  force(slopes); force(which)
  function(df) {
    x <- pmax(as.numeric(df$date - SIM_START) / 365.25, 0)
    if ("T" %in% which) df$Tc <- df$Tc - slopes["T"] * x
    if ("H" %in% which) df$Hc <- pmin(100, df$Hc - slopes["H"] * x)
    df
  }
}
modify_shift <- function(dT = 0, dH = 0) function(df) { df$Tc <- df$Tc + dT; df$Hc <- pmin(100, df$Hc + dH); df }
modify_fixed_year <- function(clim_daily, year0 = 2010) {
  ref <- clim_daily |> dplyr::filter(year == year0) |> dplyr::select(doy, Tc0 = Tc, Hc0 = Hc)
  function(df) {
    m <- match(df$doy, ref$doy)
    m[is.na(m)] <- match(365, ref$doy)
    df$Tc <- ref$Tc0[m]; df$Hc <- ref$Hc0[m]
    df
  }
}
scenario_modifier <- function(id, clim_daily, slopes) {
  switch(id,
         actual = NULL,
         detrend_T = modify_detrend(slopes, "T"),
         detrend_H = modify_detrend(slopes, "H"),
         detrend_TH = modify_detrend(slopes, c("T", "H")),
         fixed_2010 = modify_fixed_year(clim_daily, 2010),
         stop("unknown climate scenario: ", id))
}

# ---- 2. Common introduction schedules -------------------------------------------------
common_profiles <- function(imp, years = YEARS_PROFILE) {
  stopifnot(!any(years >= 2025))
  eq <- imp |>
    dplyr::filter(year %in% years) |>
    dplyr::group_by(year) |>
    dplyr::mutate(share = imported / sum(imported)) |>
    dplyr::ungroup() |>
    dplyr::group_by(week) |>
    dplyr::summarise(share = mean(share), .groups = "drop") |>
    dplyr::mutate(share = share / sum(share)) |>
    dplyr::select(week, share)
  vol <- imp |>
    dplyr::filter(year %in% years) |>
    dplyr::group_by(week) |>
    dplyr::summarise(imported = sum(imported), .groups = "drop") |>
    dplyr::mutate(share = imported / sum(imported)) |>
    dplyr::select(week, share)
  list(common_equal_year = eq, common_volume = vol)
}

#' Weekly import table with the common shape at each year's observed annual total
#' (2026: horizon-only total, simulated but never summarised). Weekly-only.
common_schedule_table <- function(imp, shp, I_obs) {
  out <- imp |>
    dplyr::select(-imported) |>
    dplyr::left_join(shp, by = "week") |>
    dplyr::mutate(imported = share * ifelse(year == 2026, attr(imp, "total_2026_scenario"),
                                            unname(I_obs[as.character(year)])))
  attr(out, "total_2026_scenario") <- attr(imp, "total_2026_scenario")
  attr(out, "daily_2025") <- NULL
  out
}

# ---- 3. Evaluation context -------------------------------------------------------------
#' Everything needed to evaluate G for any (climate scenario, schedule, kappa) under
#' one biological parameter set. Vector trajectories are simulated once per
#' climate at kappa = 1 (exactly linear in kappa).
build_context <- function(D, P = default_params(), rtol_v = 1e-6, rtol = 1e-6,
                          scenarios = names(CLIMATE_SCENARIOS), schedules = names(SCHEDULES),
                          imp = D$imp) {
  setup <- base_setup(D$clim, imp, P, rtol_v = rtol_v)
  slopes <- trend_slopes(D$clim)
  forcings <- list()
  for (s in scenarios) {
    forcings[[s]] <- if (s == "actual") list(fc = setup$fc, M1 = setup$sv1$M) else {
      fc <- daily_forcing(D$clim, P, modify = scenario_modifier(s, D$clim, slopes))
      list(fc = fc, M1 = simulate_vector(fc, 1, rtol = rtol_v)$M)
    }
  }
  profiles <- common_profiles(D$imp)
  imp1 <- list(observed = setup$imp1); lks <- list(observed = setup$lk)
  for (sc in setdiff(schedules, "observed")) {
    tab <- common_schedule_table(D$imp, profiles[[sc]], D$I_obs)
    lks[[sc]] <- import_lookup(tab, setup$fc$df)
    imp1[[sc]] <- import_daily(setup$fc, lks[[sc]], P, scale_year = setup$unit)
  }
  list(setup = setup, P = P, rtol = rtol, rtol_v = rtol_v, slopes = slopes,
       forcings = forcings, imp1 = imp1, lks = lks, profiles = profiles,
       I_obs = D$I_obs, L_obs = D$L_obs, evals = new.env())
}

#' Memoised G evaluator for one (climate scenario, schedule) in a context
get_G <- function(ctx, scenario = "actual", schedule = "observed") {
  key <- paste(scenario, schedule, sep = "|")
  if (is.null(ctx$evals[[key]])) {
    fo <- ctx$forcings[[scenario]]
    if (is.null(fo) || is.null(ctx$imp1[[schedule]])) stop("context lacks ", key)
    ctx$evals[[key]] <- make_G_evaluator(fo$fc, fo$M1, ctx$imp1[[schedule]], ctx$P, ctx$rtol)
  }
  ctx$evals[[key]]
}

# ---- 4. Evaluate one calibration across scenarios ------------------------------------------
#' Annual table (2010-2025 only) for one fitted calibration: G, expected local
#' counts, peak frozen-time Rt and peak vector density, for every climate scenario
#' (observed schedule) and for the common schedules under `common_scenarios`.
evaluate_fit <- function(ctx, fit, scenarios = names(ctx$forcings),
                         common_scenarios = intersect(c("actual", "detrend_TH", "fixed_2010"), names(ctx$forcings)),
                         schedules = names(ctx$imp1)) {
  k <- fit$kappa; ys <- as.character(YEARS_FIT); P <- ctx$P
  combos <- rbind(data.frame(scenario = scenarios, schedule = "observed"),
                  expand.grid(scenario = common_scenarios, schedule = setdiff(schedules, "observed"),
                              stringsAsFactors = FALSE))
  rows <- lapply(seq_len(nrow(combos)), function(i) {
    s <- combos$scenario[i]; sc <- combos$schedule[i]
    g_y <- unname(get_G(ctx, s, sc)(k)[ys])
    i_y <- unname(ctx$I_obs[ys])
    fo <- ctx$forcings[[s]]
    keep <- fo$fc$df$year %in% YEARS_FIT
    rt <- rt_frozen(fo$fc$tr, k * fo$M1, P)
    rt_y <- unname(tapply(rt[keep], fo$fc$df$year[keep], max)[ys])
    m_y <- unname(tapply(k * fo$M1[keep], fo$fc$df$year[keep], max)[ys])
    # (vectors are computed first: inside tibble() a column named G would mask a local G)
    tibble::tibble(observation_model = fit$model, kappa = k, theta = fit$theta,
                   scenario = s, schedule = sc, year = YEARS_FIT,
                   imported = i_y, G = g_y, expected_local = i_y * g_y,
                   Rt_peak = rt_y, m_peak = m_y)
  })
  dplyr::bind_rows(rows)
}

