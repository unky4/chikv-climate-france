# =============================================================================
# 04_calibration.R -- calibration of the habitat scale kappa
#
#  Observation models (one pooled kappa; NB adds one pooled size theta):
#     Poisson : L_y ~ Poisson(mu_y)
#     NB2     : L_y ~ NegBin(mu = mu_y, size = theta), Var = mu + mu^2 / theta
#     mu_y(kappa) = I_y * G_y(kappa)
#  G_y(kappa) = local / imported cases in a unit-import run (1 reported import
#  per year with that year's introduction shape). G is NOT linear in kappa, so
#  the likelihood is maximised numerically on log(kappa). Under NB, theta is
#  profiled out (maximised on log(theta)) at every candidate kappa.
#
#  * fit_calibration(): one fitting function for both observation models. The
#    likelihood is first evaluated on a log-spaced kappa grid that is expanded
#    outward while the best point is on its edge; every local grid maximum (up
#    to n_refine) is refined by a noise-robust search (dense scan, quadratic
#    vertex, safeguarded golden section); competing optima, unresolved
#    kappa/theta boundaries and failed refinements are flagged;
#  * validate_fit(): re-maximises every candidate optimum with a 100x tighter
#    ODE tolerance;
#  * profile_interval(): likelihood-ratio interval for kappa that re-optimises
#    theta at each kappa (NB) and flags bounds not reached within the limits;
#  * linearity_check(): unit-import scaling vs full actual-import ODE runs;
#  * kappa_by_year_one(): descriptive per-year Poisson inversion of kappa.
#  G(kappa) evaluations are memoised, so the grid is shared between the two
#  observation models and across leave-one-out refits.
# =============================================================================

# ---- 0. Shared base objects ----------------------------------------------------------
base_setup <- function(clim_daily, imp, P, rtol_v = 1e-6) {
  fc <- daily_forcing(clim_daily, P)
  sv1 <- simulate_vector(fc, 1, rtol = rtol_v)          # M scales exactly linearly with kappa
  lk  <- import_lookup(imp, fc$df)
  yrs <- as.character(2010:2026)
  unit <- stats::setNames(rep(1, length(yrs)), yrs)
  imp1 <- import_daily(fc, lk, P, scale_year = unit)    # 1 imported case/yr, given shape
  list(fc = fc, sv1 = sv1, lk = lk, unit = unit, imp1 = imp1, P = P)
}

host_G <- function(fc, M, imp1, P, rtol = 1e-6) {
  sh <- simulate_hosts(fc, M, imp1, rtol = rtol)
  annual_G(sh, fc$df, P)
}

# ---- 1. Memoised G(kappa) evaluator ---------------------------------------------------
#' Returns function(kappa) -> named vector of annual G (2010-2026).
#' `M1` is the adult-vector trajectory at kappa = 1.
make_G_evaluator <- function(fc, M1, imp1, P, rtol) {
  force(fc); force(M1); force(imp1); force(P); force(rtol)
  memo <- new.env(hash = TRUE)
  f <- function(k) {
    key <- sprintf("%.13g", k)
    g <- memo[[key]]
    if (is.null(g)) { g <- host_G(fc, k * M1, imp1, P, rtol); assign(key, g, envir = memo) }
    g
  }
  attr(f, "memo") <- memo
  f
}
n_G_evaluations <- function(Gfun) length(ls(attr(Gfun, "memo")))

# ---- 2. Observation-model likelihoods ------------------------------------------------
#' NB log-likelihood with theta profiled out (maximised on log theta).
#' Coarse grid + optimize() around the best grid point; a boundary optimum is
#' retried on wider bounds and flagged if it remains on the boundary.
nb_theta_profile <- function(L, mu, bounds = LOG_THETA_BOUNDS, wide = LOG_THETA_BOUNDS_WIDE) {
  mu <- pmax(mu, MU_FLOOR)
  nll <- function(ls) -sum(stats::dnbinom(L, mu = mu, size = exp(ls), log = TRUE))
  one <- function(b) {
    g <- seq(b[1], b[2], length.out = 61)
    v <- vapply(g, nll, numeric(1))
    v[!is.finite(v)] <- Inf
    i <- which.min(v)
    o <- stats::optimize(nll, g[c(max(1, i - 1), min(length(g), i + 1))], tol = 1e-7)
    if (!is.finite(o$objective) || v[i] < o$objective) o <- list(minimum = g[i], objective = v[i])
    list(ls = o$minimum, nll = o$objective,
         boundary = o$minimum <= b[1] + 0.05 || o$minimum >= b[2] - 0.05,
         upper = o$minimum >= b[2] - 0.05)
  }
  r <- one(bounds); widened <- FALSE
  if (r$boundary) {
    r <- one(wide); widened <- TRUE
    # beyond the primary range the likelihood is numerically flat (Poisson limit):
    # an "interior" optimum there is not an identified theta -> keep it flagged
    if (r$ls >= bounds[2] - 0.05) { r$boundary <- TRUE; r$upper <- TRUE }
  }
  list(loglik = -r$nll, theta = exp(r$ls), theta_boundary = r$boundary,
       theta_at_upper = r$upper, theta_widened = widened)
}

#' Profile log-likelihood of one observation model at given expected counts.
profile_loglik <- function(model, L, mu) {
  switch(model,
         poisson = list(loglik = sum(stats::dpois(L, pmax(mu, MU_FLOOR), log = TRUE)),
                        theta = NA_real_, theta_boundary = FALSE, theta_at_upper = FALSE,
                        theta_widened = FALSE),
         negbin = nb_theta_profile(L, mu),
         stop("unknown observation model: ", model))
}
n_params <- function(model) c(poisson = 1L, negbin = 2L)[[model]]

# ---- 3. Pooled calibration ---------------------------------------------------------------
#' @param Gfun   memoised evaluator from make_G_evaluator() (actual climate, observed schedule)
#' @param years  training years (subset of YEARS_FIT)
#' @param model  "negbin" or "poisson"
#' @return list with kappa, theta, loglik, AIC, annual G, training means, flags and the grid
fit_calibration <- function(Gfun, L_obs, I_obs, years = YEARS_FIT, model = c("negbin", "poisson"),
                            grid = KAPPA_GRID, limits = KAPPA_LIMITS, tol = 1e-5, n_refine = 3L,
                            n_dense = 13L) {
  model <- match.arg(model)
  ys <- as.character(years)
  L <- unname(L_obs[ys]); I <- unname(I_obs[ys])
  stopifnot(!anyNA(L), !anyNA(I))
  pl <- function(z) profile_loglik(model, L, I * unname(Gfun(exp(z))[ys]))
  llz <- function(z) { v <- pl(z)$loglik; if (is.finite(v)) v else -Inf }

  # (a) grid, expanded outward while the maximum is on an edge
  z <- log(grid); ll <- vapply(z, llz, numeric(1))
  step <- mean(diff(z)); zl <- log(limits); expanded <- FALSE
  repeat {
    i <- which.max(ll)
    if (i == 1L && z[1] > zl[1] + 1e-9) {
      zn <- max(z[1] - step, zl[1]); z <- c(zn, z); ll <- c(llz(zn), ll); expanded <- TRUE
    } else if (i == length(z) && z[length(z)] < zl[2] - 1e-9) {
      zn <- min(z[length(z)] + step, zl[2]); z <- c(z, zn); ll <- c(ll, llz(zn)); expanded <- TRUE
    } else break
  }
  i_best <- which.max(ll)
  kappa_boundary <- i_best == 1L || i_best == length(z)

  # (b) refine every local grid maximum (best n_refine) and keep the overall best.
  #     A single golden-section search over a whole grid bracket can be led off the
  #     peak by ODE-solver noise in the likelihood (at coarse tolerances such as rtol
  #     1e-4). Each bracket is therefore (i) scanned densely, (ii) a quadratic is fitted
  #     through the best scan point and its neighbours (its vertex is a noise-smoothed
  #     candidate), and (iii) golden-section search polishes within one scan step of the
  #     best point so far. The result is the best of all evaluated points, so it can
  #     never be worse than the best scan point.
  n <- length(ll)
  is_peak <- vapply(seq_len(n), function(j)
    (j == 1L || ll[j] >= ll[j - 1L]) && (j == n || ll[j] >= ll[j + 1L]), logical(1))
  peaks <- which(is_peak)
  peaks <- peaks[order(-ll[peaks])][seq_len(min(n_refine, length(peaks)))]
  refined <- lapply(peaks, function(j) {
    br <- z[c(max(1L, j - 1L), min(n, j + 1L))]
    if (diff(br) <= 0) return(list(z = z[j], ll = ll[j]))
    zd <- seq(br[1], br[2], length.out = n_dense)            # (i) dense scan (endpoints are grid points)
    ld <- vapply(zd, llz, numeric(1)); h <- zd[2] - zd[1]
    cz <- zd; cl <- ld; b <- which.max(ld)
    nb <- max(1L, b - 2L):min(n_dense, b + 2L); nb <- nb[is.finite(ld[nb])]
    if (length(nb) >= 3L) {                                   # (ii) quadratic vertex
      zq <- zd[nb]; cf <- stats::coef(stats::lm(ld[nb] ~ zq + base::I(zq^2)))
      if (all(is.finite(cf)) && cf[3] < 0) {
        zv <- -cf[2] / (2 * cf[3])
        if (zv > zd[max(1L, b - 1L)] && zv < zd[min(n_dense, b + 1L)]) { cz <- c(cz, zv); cl <- c(cl, llz(zv)) }
      }
    }
    zb <- cz[which.max(cl)]                                   # (iii) safeguarded golden-section polish
    o <- stats::optimize(function(zz) -llz(zz), c(max(br[1], zb - h), min(br[2], zb + h)), tol = tol)
    cz <- c(cz, o$minimum); cl <- c(cl, -o$objective)
    k <- which.max(cl)
    list(z = cz[k], ll = cl[k])
  })
  lls <- vapply(refined, `[[`, numeric(1), "ll")
  best <- refined[[which.max(lls)]]
  # competing optimum: another refined peak within 2 log-lik units at a kappa >10% away
  zs <- vapply(refined, `[[`, numeric(1), "z")
  competing <- any(abs(zs - best$z) > log(1.1) & lls > best$ll - 2)
  refine_ok <- best$ll >= max(ll) - 1e-8

  kappa <- exp(best$z)
  res <- pl(best$z)
  G <- Gfun(kappa)
  k_par <- n_params(model)
  list(model = model, years = as.integer(ys), n_obs = length(ys),
       kappa = kappa, theta = res$theta, loglik = res$loglik, n_par = k_par,
       aic = -2 * res$loglik + 2 * k_par,
       G = G, mu = stats::setNames(I * unname(G[ys]), ys),
       converged = !kappa_boundary && !res$theta_boundary && refine_ok,
       kappa_boundary = kappa_boundary, theta_boundary = res$theta_boundary,
       theta_at_upper = res$theta_at_upper, theta_widened = res$theta_widened,
       grid_expanded = expanded, n_grid_peaks = length(which(is_peak)),
       competing_optimum = competing, refine_ok = refine_ok,
       candidates = tibble::tibble(kappa = exp(zs), loglik = lls, chosen = seq_along(zs) == which.max(lls)),
       grid = tibble::tibble(kappa = exp(z), loglik = ll))
}

# ---- 3b. Validation of candidate optima at a tighter ODE tolerance -----------------------
#' Memoised G evaluator for the actual climate / observed schedule of `ctx`,
#' re-simulated at a tighter relative tolerance (vector and host runs).
tight_G <- function(ctx, rtol) {
  fc <- ctx$forcings$actual$fc
  make_G_evaluator(fc, simulate_vector(fc, 1, rtol = rtol)$M, ctx$imp1$observed, ctx$P, rtol)
}

#' Re-maximise the likelihood around every candidate optimum of `fit` (refined peaks
#' within `within` log-lik units of the best, so NB competing peaks are included)
#' using a tighter-tolerance evaluator, and compare with the reported optimum.
#'   same_peak       : the reported candidate is also the best peak at the tight tolerance
#'   shortfall       : tight max log-lik minus tight log-lik at the reported kappa
#'   kappa_rel_error : reported kappa / tight-tolerance optimum - 1
#'   validated       : same_peak, shortfall <= shortfall_tol and an interior tight optimum
validate_fit <- function(Gtight, fit, L_obs, I_obs, rtol_tight, window = 0.1, tol = 1e-5,
                         within = 10, shortfall_tol = VALIDATION_SHORTFALL_TOL, max_moves = 3L) {
  ys <- as.character(fit$years); L <- unname(L_obs[ys]); I <- unname(I_obs[ys])
  pl <- function(z) profile_loglik(fit$model, L, I * unname(Gtight(exp(z))[ys]))
  llz <- function(z) { v <- pl(z)$loglik; if (is.finite(v)) v else -Inf }
  local_max <- function(z0) {                     # golden section in a +/-10% window, re-centred if at an edge
    zc <- z0; l0 <- llz(z0); edge <- TRUE
    for (m in 0:max_moves) {
      o <- stats::optimize(function(z) -llz(z), c(zc - window, zc + window), tol = tol)
      zo <- o$minimum; lo <- -o$objective
      edge <- abs(zo - zc) > window - 10 * tol
      if (!edge) break
      zc <- zo
    }
    if (l0 > lo) { zo <- z0; lo <- l0 }
    list(z = zo, ll = lo, ll_at = l0, edge = edge)
  }
  cand <- fit$candidates
  cand <- cand[cand$loglik >= max(cand$loglik) - within, , drop = FALSE]
  lm_c <- lapply(log(cand$kappa), local_max)
  tz <- vapply(lm_c, `[[`, numeric(1), "z"); tl <- vapply(lm_c, `[[`, numeric(1), "ll")
  ic <- which(cand$chosen); ib <- which.max(tl)
  same <- ib == ic || abs(tz[ib] - tz[ic]) < log(1.1)
  other <- setdiff(seq_along(tz), ic)
  other <- other[abs(tz[other] - tz[ic]) >= log(1.1)]
  shortfall <- tl[ib] - lm_c[[ic]]$ll_at
  tibble::tibble(observation_model = fit$model, rtol_tight = rtol_tight, n_candidates_checked = nrow(cand),
                 kappa = fit$kappa, kappa_tight = exp(tz[ib]), kappa_rel_error = fit$kappa / exp(tz[ib]) - 1,
                 theta = fit$theta, theta_tight = pl(tz[ib])$theta,
                 loglik_working = fit$loglik, loglik_tight_at_kappa = lm_c[[ic]]$ll_at, loglik_tight_max = tl[ib],
                 shortfall = shortfall, same_peak = same, tight_optimum_at_edge = lm_c[[ib]]$edge,
                 competing_kappa_tight = if (length(other)) exp(tz[other[which.max(tl[other])]]) else NA_real_,
                 competing_gap_tight = if (length(other)) max(tl[other]) - tl[ic] else NA_real_,
                 validated = same && shortfall <= shortfall_tol && !lm_c[[ib]]$edge)
}

#' One-row summary of a fit (for tables)
fit_row <- function(fit) {
  tibble::tibble(observation_model = fit$model, n_obs = fit$n_obs,
                 training_years = paste0(paste(range(fit$years), collapse = "-"),
                                         if (length(setdiff(YEARS_FIT, fit$years)))
                                           paste0(" excluding ", paste(setdiff(YEARS_FIT, fit$years), collapse = ",")) else ""),
                 omitted_years = paste(setdiff(YEARS_FIT, fit$years), collapse = ";"),
                 kappa = fit$kappa, theta = fit$theta, loglik = fit$loglik, n_par = fit$n_par,
                 aic = fit$aic, converged = fit$converged, kappa_boundary = fit$kappa_boundary,
                 theta_boundary = fit$theta_boundary, theta_widened = fit$theta_widened,
                 grid_expanded = fit$grid_expanded, n_grid_peaks = fit$n_grid_peaks,
                 competing_optimum = fit$competing_optimum, refine_ok = fit$refine_ok)
}

# ---- 4. Profile-likelihood interval for kappa ---------------------------------------------
#' Likelihood-ratio interval: {kappa : 2 (ll_hat - pl(kappa)) <= qchisq(level, 1)}, where
#' pl() re-optimises theta at every kappa under NB. Each bound is found by walking
#' outward from kappa_hat until the deviance crosses the threshold (handles
#' non-monotone responses); a bound not reached within `limits` is NA and flagged.
profile_interval <- function(Gfun, fit, L_obs, I_obs, level = 0.95, step0 = 0.1,
                             limits = KAPPA_LIMITS, tol = 1e-5, n_curve = 25L) {
  ys <- as.character(fit$years); L <- unname(L_obs[ys]); I <- unname(I_obs[ys])
  pl <- function(z) profile_loglik(fit$model, L, I * unname(Gfun(exp(z))[ys]))
  thr <- stats::qchisq(level, 1); z0 <- log(fit$kappa); peak <- fit$loglik
  dev <- function(z) 2 * (peak - pl(z)$loglik) - thr
  side <- function(s) {
    za <- z0; step <- step0
    repeat {
      zb <- za + s * step
      if (zb < log(limits[1]) || zb > log(limits[2]))
        return(list(bound = NA_real_, status = "unbounded within search limits"))
      d <- dev(zb)
      if (!is.finite(d)) return(list(bound = NA_real_, status = "non-finite likelihood"))
      if (d < -thr - 1e-6)
        return(list(bound = NA_real_, status = "not identified: higher likelihood than the fitted optimum"))
      if (d >= 0) {
        r <- stats::uniroot(dev, sort(c(za, zb)), tol = tol)
        return(list(bound = exp(r$root), status = "ok"))
      }
      za <- zb; step <- step * 1.5
    }
  }
  lo <- side(-1); hi <- side(1)
  a <- if (is.na(lo$bound)) fit$kappa / 3 else lo$bound
  b <- if (is.na(hi$bound)) fit$kappa * 3 else hi$bound
  kk <- sort(unique(c(exp(seq(log(a * 0.9), log(b * 1.1), length.out = n_curve)), fit$kappa)))
  cur <- vapply(kk, function(k) { r <- pl(log(k)); c(r$loglik, r$theta) }, numeric(2))
  list(level = level, ci_lo = lo$bound, ci_hi = hi$bound,
       status_lo = lo$status, status_hi = hi$status,
       curve = tibble::tibble(observation_model = fit$model, kappa = kk, profile_loglik = cur[1, ],
                              theta_at_kappa = cur[2, ], deviance = 2 * (peak - cur[1, ])))
}

# ---- 5. Full run at a fitted kappa with the measured imports ------------------------------
run_at_kappa <- function(setup, P, kappa, rtol = 1e-6) {
  fc <- setup$fc
  sv <- tibble::tibble(t = setup$sv1$t, A = kappa * setup$sv1$A, M = kappa * setup$sv1$M)
  imp_real <- import_daily(fc, setup$lk, P)
  sh <- simulate_hosts(fc, sv$M, imp_real, rtol = rtol)
  rt <- rt_frozen(fc$tr, sv$M, P)
  rt_peak <- as.numeric(tapply(rt[fc$df$year >= 2010], fc$df$year[fc$df$year >= 2010], max))
  names(rt_peak) <- sort(unique(fc$df$year[fc$df$year >= 2010]))
  list(weekly = aggregate_weekly(fc, sv$M, sh, P), G = annual_G(sh, fc$df, P), rt_peak = rt_peak)
}

#' Full (actual-import) ODE run on an arbitrary forcing; annual reported local cases.
full_import_run <- function(fc, M1, lk, P, kappa, rtol = 1e-6) {
  imp_real <- import_daily(fc, lk, P)
  sh <- simulate_hosts(fc, kappa * M1, imp_real, rtol = rtol)
  w <- unit_weekly(fc, sh, P)
  w |> dplyr::group_by(year) |> dplyr::summarise(local_full = sum(loc), imported_full = sum(imp), .groups = "drop")
}

# ---- 6. Unit-import scaling check --------------------------------------------------------
#' Compare I_y * G_y(kappa) (unit-import runs) with a full ODE run driven by the
#' actual imports, at both pooled calibrations, under actual and detrended
#' climate, under the common schedule, and at a stress case (4x the larger kappa).
linearity_check <- function(ctx, fits) {
  ys <- as.character(YEARS_FIT); I <- unname(ctx$I_obs[ys])
  kmax <- max(vapply(fits, `[[`, numeric(1), "kappa"))
  cases <- list()
  for (f in fits) {
    cases[[length(cases) + 1]] <- list(model = f$model, kappa = f$kappa, scenario = "actual", schedule = "observed", case = "fitted")
    cases[[length(cases) + 1]] <- list(model = f$model, kappa = f$kappa, scenario = PRINCIPAL_SCENARIO, schedule = "observed", case = "fitted")
    cases[[length(cases) + 1]] <- list(model = f$model, kappa = f$kappa, scenario = "actual", schedule = "common_equal_year", case = "fitted")
  }
  cases[[length(cases) + 1]] <- list(model = "stress", kappa = 4 * kmax, scenario = "actual", schedule = "observed",
                                     case = "stress: 4 x larger fitted kappa")
  dplyr::bind_rows(lapply(cases, function(cs) {
    fo <- ctx$forcings[[cs$scenario]]
    full <- full_import_run(fo$fc, fo$M1, ctx$lks[[cs$schedule]], ctx$P, cs$kappa, rtol = ctx$rtol)
    G <- get_G(ctx, cs$scenario, cs$schedule)(cs$kappa)
    tibble::tibble(observation_model = cs$model, case = cs$case, kappa = cs$kappa,
                   scenario = cs$scenario, schedule = cs$schedule, year = YEARS_FIT,
                   imported_obs = I, imported_full_run = full$imported_full[match(YEARS_FIT, full$year)],
                   local_unit_scaled = I * unname(G[ys]),
                   local_full_run = full$local_full[match(YEARS_FIT, full$year)]) |>
      dplyr::mutate(deviation = local_full_run - local_unit_scaled,
                    deviation_pct = ifelse(local_unit_scaled > 1e-9, 100 * (local_full_run / local_unit_scaled - 1), NA_real_))
  }))
}

# ---- 7. Per-year kappa (descriptive Poisson diagnostic) ------------------------------------
#' Year-specific Poisson inversion I_y G_y(kappa_y) = L_y with exact Poisson count
#' limits inverted through the nonlinear response. These are descriptive
#' heterogeneity diagnostics under the POISSON law (an NB dispersion cannot be
#' estimated from a single count), computed with a single bracketed optimize()
#' per year on log kappa in [1e-8, 4] (one widened retry at a boundary).
fit_kappa_poisson <- function(setup, L_obs, I_obs, years = YEARS_FIT, rtol = 1e-5,
                              tol = 1e-4, maxit = 100, bracket = c(1e-8, 4)) {
  force(setup); force(L_obs); force(I_obs); force(years); force(rtol)
  ys <- as.character(years)
  objective <- function(z) {
    g <- host_G(setup$fc, exp(z) * setup$sv1$M, setup$imp1, setup$P, rtol)
    -sum(dpois(L_obs[ys], pmax(I_obs[ys] * g[ys], 1e-15), log = TRUE))
  }
  o <- stats::optimize(objective, log(bracket), tol = min(tol, 1e-4))
  k <- exp(o$minimum)
  boundary <- k <= bracket[1] * 1.05 || k >= bracket[2] / 1.05
  if (boundary) {
    bracket2 <- c(bracket[1] / 100, bracket[2] * 100)
    o2 <- stats::optimize(objective, log(bracket2), tol = min(tol, 1e-4))
    k2 <- exp(o2$minimum)
    if (k2 > bracket2[1] * 1.05 && k2 < bracket2[2] / 1.05) {
      o <- o2; k <- k2; boundary <- FALSE
    }
  }
  list(kappa = k,
       G = host_G(setup$fc, k * setup$sv1$M, setup$imp1, setup$P, rtol),
       converged = !boundary, boundary = boundary, loglik = -o$objective)
}

kappa_by_year_one <- function(setup, L_obs, I_obs, khat, y, rtol = 1e-6) {
  force(setup); force(L_obs); force(I_obs); force(khat); force(y); force(rtol)
  s <- fit_kappa_poisson(setup, L_obs, I_obs, as.integer(y), rtol = rtol)
  L <- unname(L_obs[y]); targets <- c(qchisq(.025, 2 * L) / 2, qchisq(.975, 2 * (L + 1)) / 2)
  Iy <- unname(I_obs[y])
  f <- function(z, target) {
    g <- host_G(setup$fc, exp(z) * setup$sv1$M, setup$imp1, setup$P, rtol)
    log(pmax(unname(Iy * g[y]), 1e-15) / target)
  }
  z0 <- log(s$kappa)
  invert <- function(target) {
    f0 <- f(z0, target)
    if (abs(f0) < 1e-6) return(list(bound = exp(z0), identifiable = TRUE))
    dirn <- if (f0 > 0) -1 else 1
    z1 <- z0
    repeat {
      z1 <- z1 + dirn * 0.25
      if (z1 < log(1e-8) || z1 > log(8)) return(list(bound = NA_real_, identifiable = FALSE))
      f1 <- f(z1, target)
      if (f1 == 0 || sign(f1) != sign(f0))
        return(list(bound = exp(stats::uniroot(function(z) f(z, target), c(z0, z1), tol = 1e-4)$root),
                    identifiable = TRUE))
    }
  }
  lo <- invert(targets[1]); hi <- invert(targets[2])
  tibble::tibble(diagnostic = "per-year Poisson inversion (descriptive; not an NB interval)",
                 year = as.integer(y), kappa_y = s$kappa, converged = s$converged,
                 local_obs = L, imported_obs = Iy,
                 ratio_vs_poisson_khat = s$kappa / khat, ci_lo = lo$bound, ci_hi = hi$bound,
                 ci_note = if (lo$identifiable && hi$identifiable) "" else
                   "bound unidentifiable within kappa in [1e-8, 8] (response non-monotone in kappa)")
}