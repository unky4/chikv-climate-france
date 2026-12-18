# =============================================================================
# 08_kappa_sensitivity.R -- headline contrasts across the kappa profile-likelihood
#                           interval (primary NB calibration)
#
#  The parameter ensemble recalibrates kappa for every biological draw; this stage
#  shows instead how the headline contrasts move across the pooled NB kappa
#  95% profile-likelihood interval. kappa is set to KSENS_N_GRID log-spaced values
#  spanning the exact profile bounds, plus kappa-hat. Biology, climate inputs,
#  introduction profiles, periods and counterfactual definitions are those of the
#  main analysis, and kappa is held fixed within each actual/counterfactual
#  comparison (no recalibration under the counterfactual climate).
#
#  These are SENSITIVITY RANGES ACROSS THE KAPPA PROFILE-LIKELIHOOD INTERVAL, not
#  confidence intervals for the outcomes, and they describe the evaluated grid.
#
#  Numerical verification (reported in the kappa_sensitivity_verification_* tables):
#   * every grid value is evaluated at the working tolerance (rtol 1e-6, the main
#     evaluation context) and re-simulated from scratch at rtol 1e-8 and 1e-10;
#   * a dense sweep (KSENS_N_DENSE values) at rtol 1e-6 and 1e-8 checks for
#     reversals and abrupt jumps between grid points;
#   * the unit-import scaling (I_y * G_y) is checked against full ODE runs with
#     the actual imports at kappa-hat and at both interval bounds.
# =============================================================================

KSENS_COMMON <- c("common_equal_year", "common_volume")
KSENS_LATER  <- c("2020-2025", "2020-2025 excluding 2022")
KSENS_SCOPES <- list(`2010-2025 cumulative` = YEARS_FIT, `2025 only` = 2025L)

#' The kappa grids and the role of each value (kappa_hat, lower_bound, upper_bound, grid)
kappa_sensitivity_grids <- function(fit, prof, n_grid = KSENS_N_GRID, n_dense = KSENS_N_DENSE) {
  stopifnot(prof$status_lo == "ok", prof$status_hi == "ok", isTRUE(fit$converged))
  dedup <- function(k) { k <- sort(k); k[c(TRUE, diff(log(k)) > 1e-9)] }
  list(khat = fit$kappa, klo = prof$ci_lo, khi = prof$ci_hi,
       grid  = dedup(c(exp(seq(log(prof$ci_lo), log(prof$ci_hi), length.out = n_grid)), fit$kappa)),
       dense = dedup(c(exp(seq(log(prof$ci_lo), log(prof$ci_hi), length.out = n_dense)), fit$kappa)))
}
kappa_role <- function(k, g) dplyr::case_when(abs(log(k / g$khat)) < 1e-9 ~ "kappa_hat",
                                              abs(log(k / g$klo)) < 1e-9 ~ "lower_bound",
                                              abs(log(k / g$khi)) < 1e-9 ~ "upper_bound", TRUE ~ "grid")

#' Period contrasts, detrending contrasts and the profile likelihood at one kappa
ksens_eval_kappa <- function(ctx, k, fit, L, I, scen_cf = PRINCIPAL_SCENARIO) {
  ys <- as.character(YEARS_FIT); early <- PERIODS[[REFERENCE_PERIOD]]
  Ga <- unname(get_G(ctx, "actual", "observed")(k)[ys])
  Gc <- unname(get_G(ctx, scen_cf, "observed")(k)[ys])
  Gs <- lapply(stats::setNames(KSENS_COMMON, KSENS_COMMON), function(s) unname(get_G(ctx, "actual", s)(k)[ys]))
  rows <- list()
  add <- function(...) rows[[length(rows) + 1L]] <<- tibble::tibble(...)
  for (s in KSENS_COMMON) for (pn in KSENS_LATER) {
    g <- Gs[[s]]; e <- mean(g[YEARS_FIT %in% early]); l <- mean(g[YEARS_FIT %in% PERIODS[[pn]]])
    q <- c(mean_G_2010_2014 = e, mean_G_later = l, difference = l - e, ratio = l / e)
    add(block = "period_contrast", schedule = s, later_period = pn, scope = NA_character_,
        quantity = names(q), value = unname(q))
  }
  for (sn in names(KSENS_SCOPES)) {
    w <- YEARS_FIT %in% KSENS_SCOPES[[sn]]
    ba <- sum(I[w] * Ga[w]); bc <- sum(I[w] * Gc[w])
    q <- c(burden_actual = ba, burden_detrended = bc, burden_difference = ba - bc,
           reduction_percent = 100 * (1 - bc / ba))
    add(block = "detrending", schedule = "observed", later_period = NA_character_, scope = sn,
        quantity = names(q), value = unname(q))
  }
  # theta profiled with the observed-data likelihood (does not enter the contrasts)
  pl <- profile_loglik(fit$model, L, I * Ga)
  add(block = "likelihood", schedule = "observed", later_period = NA_character_, scope = "2010-2025 fit",
      quantity = c("profile_loglik", "theta_profiled", "deviance_vs_working_mle", "theta_at_boundary"),
      value = c(pl$loglik, pl$theta, 2 * (fit$loglik - pl$loglik), as.numeric(pl$theta_boundary)))
  annual <- tibble::tibble(year = YEARS_FIT, imported = I, observed_local = L, G_actual_observed = Ga,
                           G_detrended_observed = Gc, G_actual_common_equal_year = Gs$common_equal_year,
                           G_actual_common_volume = Gs$common_volume)
  list(q = dplyr::bind_rows(rows) |> dplyr::mutate(kappa = k, .before = 1),
       annual = annual |> dplyr::mutate(kappa = k, .before = 1))
}

ksens_run_set <- function(ctx, ks, rtol, label, fit, L, I) {
  t0 <- Sys.time()
  r <- lapply(ks, function(k) ksens_eval_kappa(ctx, k, fit, L, I))
  message(sprintf("    %-28s %2d kappa values  %.1f min", label, length(ks),
                  as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  list(q = dplyr::bind_rows(lapply(r, `[[`, "q")) |> dplyr::mutate(rtol = rtol, context = label),
       annual = dplyr::bind_rows(lapply(r, `[[`, "annual")) |> dplyr::mutate(rtol = rtol, context = label))
}

#' Full stage: working tolerance on the main evaluation context, re-simulation at
#' tighter tolerances, and unit-import scaling at kappa-hat and the bounds.
kappa_sensitivity <- function(D, ctx, fit, prof, rtol_check = KSENS_RTOL_CHECK) {
  stopifnot(fit$model == PRIMARY_MODEL, identical(ctx$P, default_params()))
  g <- kappa_sensitivity_grids(fit, prof)
  ys <- as.character(YEARS_FIT); L <- unname(D$L_obs[ys]); I <- unname(D$I_obs[ys])
  message(sprintf("    kappa-hat %.6g, 95%% profile interval [%.6g, %.6g] (%s)", g$khat, g$klo, g$khi, fit$model))
  R <- list(grids = g, model = fit$model, rtol_work = ctx$rtol, fit_loglik = fit$loglik, fit_theta = fit$theta)
  R$work <- ksens_run_set(ctx, sort(unique(c(g$grid, g$dense))), ctx$rtol, "working tolerance", fit, L, I)
  R$check <- list()
  for (rt in rtol_check) {
    ctx_t <- tryCatch(build_context(D, default_params(), rtol_v = rt, rtol = rt, scenarios = c("actual", PRINCIPAL_SCENARIO)),
                      error = function(e) { message("    re-simulation at rtol ", rt, " FAILED: ", conditionMessage(e)); NULL })
    if (is.null(ctx_t)) next
    ks <- if (rt == rtol_check[1]) sort(unique(c(g$grid, g$dense))) else g$grid
    R$check[[format(rt)]] <- ksens_run_set(ctx_t, ks, rt, sprintf("re-simulated rtol %g", rt), fit, L, I)
    rm(ctx_t); gc(verbose = FALSE)
  }
  R$lin <- dplyr::bind_rows(lapply(c(g$klo, g$khat, g$khi), function(k) dplyr::bind_rows(lapply(c("actual", PRINCIPAL_SCENARIO), function(s) {
    fo <- ctx$forcings[[s]]
    full <- full_import_run(fo$fc, fo$M1, ctx$lks$observed, ctx$P, k, rtol = ctx$rtol)
    G <- get_G(ctx, s, "observed")(k)
    tibble::tibble(kappa = k, kappa_role = kappa_role(k, g), scenario = s, year = YEARS_FIT, imported = I,
                   local_unit_scaled = I * unname(G[ys]),
                   local_full_run = full$local_full[match(YEARS_FIT, full$year)])
  }))))
  R
}
