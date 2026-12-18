# =============================================================================
# 06_loo.R -- leave-one-year-out as CALIBRATION INFLUENCE
#
#  For each omitted year y in 2010-2025:
#   1. refit on the other 15 years (NB: kappa AND theta; Poisson: kappa);
#   2. at the refitted values, recompute with a FIXED evaluation design:
#        - joint-detrending reduction over all 16 years (all observed imports,
#          including the omitted year's, are exposure inputs);
#        - both common-schedule period ratios (2020-2025 vs 2010-2014), with the
#          profiles, climate trends and period membership of the full fit;
#        - the secondary endpoint ratio G2025/G2010;
#   3. report absolute (and relative) changes from the full-data fit evaluated
#      with the identical function (influence_contrasts()).
#  Only the omitted year's LOCAL count is withheld. This measures calibration
#  influence; it is not out-of-sample prediction.
#
#  Omitted-year count diagnostics are reported alongside, each
#  under its own observation law (Poisson law for the Poisson calibration, NB
#  law with the training-data theta for NB). Import-only comparators: Poisson
#  (constant ratio) and NB (ratio and theta both fitted on the training years).
# =============================================================================

#' Fixed-design contrasts at a given kappa (shared by the full fit and every omission)
influence_contrasts <- function(ctx, kappa) {
  ys <- as.character(YEARS_FIT); I <- unname(ctx$I_obs[ys])
  Ga  <- unname(get_G(ctx, "actual", "observed")(kappa)[ys])
  Gd  <- unname(get_G(ctx, PRINCIPAL_SCENARIO, "observed")(kappa)[ys])
  Geq <- unname(get_G(ctx, "actual", "common_equal_year")(kappa)[ys])
  Gvo <- unname(get_G(ctx, "actual", "common_volume")(kappa)[ys])
  pr <- function(G, p) mean(G[YEARS_FIT %in% PERIODS[[p]]]) / mean(G[YEARS_FIT %in% PERIODS[[REFERENCE_PERIOD]]])
  i25 <- which(YEARS_FIT == 2025); i10 <- which(YEARS_FIT == 2010)
  tibble::tibble(
    burden_actual = sum(I * Ga), burden_detrended = sum(I * Gd),
    reduction_fraction = 1 - sum(I * Gd) / sum(I * Ga),
    reduction_2025_fraction = 1 - Gd[i25] / Ga[i25],
    ratio_equal_year = pr(Geq, PRINCIPAL_PERIOD), ratio_volume = pr(Gvo, PRINCIPAL_PERIOD),
    ratio_equal_year_excl2022 = pr(Geq, "2020-2025 excluding 2022"),
    ratio_volume_excl2022 = pr(Gvo, "2020-2025 excluding 2022"),
    endpoint_ratio_2025_2010 = Ga[i25] / Ga[i10])
}

#' Import-only NB comparator: L ~ NB(mu = r * I, size = theta), r and theta fitted by ML
fit_import_only_nb <- function(L, I) {
  nll <- function(p) -sum(stats::dnbinom(L, mu = pmax(exp(p[1]) * I, MU_FLOOR), size = exp(p[2]), log = TRUE))
  r0 <- log(max(sum(L) / sum(I), 1e-6))
  starts <- expand.grid(lr = r0 + c(-1, 0, 1), lt = c(-3, 0, 3))
  fits <- lapply(seq_len(nrow(starts)), function(i)
    stats::optim(c(starts$lr[i], starts$lt[i]), nll, method = "Nelder-Mead",
                 control = list(maxit = 2000, reltol = 1e-12)))
  b <- fits[[which.min(vapply(fits, `[[`, numeric(1), "value"))]]
  list(ratio = exp(b$par[1]), theta = exp(b$par[2]), loglik = -b$value,
       theta_boundary = b$par[2] < LOG_THETA_BOUNDS[1] || b$par[2] > LOG_THETA_BOUNDS[2])
}

#' One omitted year, both observation models
loo_one <- function(ctx, y, full_contrasts, models = OBS_MODELS, tol = 1e-5) {
  ys_all <- as.character(YEARS_FIT); y <- as.integer(y); yc <- as.character(y)
  train <- setdiff(YEARS_FIT, y); tc <- as.character(train)
  L <- ctx$L_obs; I <- ctx$I_obs
  obs <- unname(L[yc]); Iy <- unname(I[yc])
  # import-only comparators (fitted on the training years only)
  r_pois <- sum(L[tc]) / sum(I[tc])
  io_nb <- fit_import_only_nb(unname(L[tc]), unname(I[tc]))
  Gt <- tight_G(ctx, MAIN_RTOL_TIGHT)     # validation of the candidate optima at rtol 1e-8
  dplyr::bind_rows(lapply(models, function(m) {
    fit <- fit_calibration(get_G(ctx), L, I, years = train, model = m, tol = tol)
    val <- validate_fit(Gt, fit, L, I, MAIN_RTOL_TIGHT) |>
      dplyr::select(-observation_model, -kappa, -theta, -loglik_working) |>
      dplyr::rename_with(function(x) paste0("val_", x))
    ic <- influence_contrasts(ctx, fit$kappa)
    fc0 <- full_contrasts[full_contrasts$observation_model == m, ]
    mu <- Iy * unname(fit$G[yc])
    if (m == "poisson") {
      p_exc <- stats::ppois(obs - 1, mu, lower.tail = FALSE)
      ls_mech <- stats::dpois(obs, mu, log = TRUE)
      p_occ <- 1 - exp(-mu)
      io_mu <- r_pois * Iy; io_ls <- stats::dpois(obs, io_mu, log = TRUE)
      io_label <- "Import-only Poisson: mu = (sum L_train / sum I_train) * I_y"
      law <- "Poisson"
    } else {
      p_exc <- stats::pnbinom(obs - 1, mu = mu, size = fit$theta, lower.tail = FALSE)
      ls_mech <- stats::dnbinom(obs, mu = max(mu, MU_FLOOR), size = fit$theta, log = TRUE)
      p_occ <- 1 - stats::dnbinom(0, mu = mu, size = fit$theta)
      io_mu <- io_nb$ratio * Iy
      io_ls <- stats::dnbinom(obs, mu = max(io_mu, MU_FLOOR), size = io_nb$theta, log = TRUE)
      io_label <- "Import-only NB: mu = r * I_y; r and theta fitted by ML on the training years"
      law <- "NB2 with training-data theta"
    }
    dplyr::bind_cols(
      tibble::tibble(omitted_year = y, observation_model = m),
      fit_row(fit) |> dplyr::select(-observation_model),
      ic,
      tibble::tibble(
        # changes from the full-data fit (identical evaluation definitions)
        delta_kappa = fit$kappa - fc0$kappa, delta_theta = fit$theta - fc0$theta,
        delta_reduction_fraction = ic$reduction_fraction - fc0$reduction_fraction,
        delta_reduction_percent_points = 100 * (ic$reduction_fraction - fc0$reduction_fraction),
        delta_reduction_2025_fraction = ic$reduction_2025_fraction - fc0$reduction_2025_fraction,
        delta_ratio_equal_year = ic$ratio_equal_year - fc0$ratio_equal_year,
        delta_ratio_volume = ic$ratio_volume - fc0$ratio_volume,
        delta_endpoint_ratio = ic$endpoint_ratio_2025_2010 - fc0$endpoint_ratio_2025_2010,
        relchange_kappa = fit$kappa / fc0$kappa - 1,
        relchange_ratio_equal_year = ic$ratio_equal_year / fc0$ratio_equal_year - 1,
        relchange_ratio_volume = ic$ratio_volume / fc0$ratio_volume - 1,
        # omitted-year count diagnostics (retrospective model checks)
        observed_local = obs, imported = Iy, predicted_local = mu,
        ratio_pred_obs = ifelse(obs > 0, mu / obs, NA_real_),
        diagnostic_law = law, p_exceedance = p_exc, log_score = ls_mech,
        p_occurrence = p_occ,
        import_only_label = io_label, import_only_prediction = io_mu, import_only_log_score = io_ls,
        import_only_theta = if (m == "negbin") io_nb$theta else NA_real_),
      val)
  }))
}

#' Full-fit reference contrasts (same function as every omission)
full_fit_contrasts <- function(ctx, fits) {
  dplyr::bind_rows(lapply(fits, function(f)
    dplyr::bind_cols(tibble::tibble(observation_model = f$model, kappa = f$kappa, theta = f$theta),
                     influence_contrasts(ctx, f$kappa))))
}
