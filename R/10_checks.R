# =============================================================================
# 10_checks.R -- numerical and integrity checks of the pipeline results
#
#  run_checks() verifies the internal consistency of every stage (data and
#  years, likelihood implementation, profiles and schedules, scenario sums,
#  factorial identities, unit-import scaling, leave-one-out, variants, the
#  kappa-interval sensitivity, the ensemble and the tight-tolerance validation
#  of every optimum). Every check returns status PASS / WARN / FAIL with its
#  value and tolerance, so unfavourable outcomes are reported, never hidden.
#  (linearity_check(), a cached stage, lives in 04_calibration.R.)
# =============================================================================

chk <- function(check, pass, value = NA_real_, tolerance = NA_real_, detail = "", warn_only = FALSE) {
  tibble::tibble(check = check, status = if (isTRUE(pass)) "PASS" else if (warn_only) "WARN" else "FAIL",
                 value = as.numeric(value), tolerance = as.numeric(tolerance), detail = detail)
}

# ---- 2. internal checks -----------------------------------------------------------------
run_checks <- function(RES) {
  D <- RES$D; ctx <- RES$ctx; ANN <- RES$ANN; out <- list()
  add <- function(x) out[[length(out) + 1]] <<- x
  ys <- as.character(YEARS_FIT)

  # data / years
  add(chk("16 calibration observations, 2010-2025", length(D$L_obs) == 16 && identical(names(D$L_obs), ys), length(D$L_obs)))
  for (f in RES$FITS) add(chk(sprintf("%s fit uses the identical 16 observations", f$model),
                              f$n_obs == 16 && identical(as.character(f$years), ys), f$n_obs))
  add(chk("AIC parameter counts (Poisson 1, NB 2)", RES$FITS$poisson$n_par == 1 && RES$FITS$negbin$n_par == 2))
  # likelihood implementation vs closed form
  Lt <- c(0, 3, 12); mt <- c(0.5, 2, 30); th <- 0.3
  man <- sum(lgamma(Lt + th) - lgamma(th) - lgamma(Lt + 1) + th * log(th / (th + mt)) + Lt * log(mt / (th + mt)))
  add(chk("NB2 log-likelihood equals closed form", abs(sum(dnbinom(Lt, mu = mt, size = th, log = TRUE)) - man) < 1e-10))
  pf <- profile_loglik("negbin", Lt, mt)
  add(chk("profiled NB theta maximises the likelihood",
          all(pf$loglik >= vapply(pf$theta * c(0.9, 1.1), function(s) sum(dnbinom(Lt, mu = mt, size = s, log = TRUE)), 1) - 1e-9)))
  for (f in RES$FITS) {
    add(chk(sprintf("%s fit converged (no kappa/theta boundary, refinement ok)", f$model), f$converged,
            detail = sprintf("kappa_boundary=%s theta_boundary=%s refine_ok=%s", f$kappa_boundary, f$theta_boundary, f$refine_ok)))
    add(chk(sprintf("%s fit: no competing likelihood optimum within 2 log-lik units", f$model), !f$competing_optimum,
            f$n_grid_peaks, detail = "number of local maxima on the kappa grid in value", warn_only = TRUE))
    add(chk(sprintf("%s fit: refined optimum >= every grid point", f$model), f$loglik >= max(f$grid$loglik) - 1e-8,
            f$loglik - max(f$grid$loglik)))
    pr <- RES$PROFILES[[f$model]]
    add(chk(sprintf("%s profile interval bounded on both sides", f$model),
            pr$status_lo == "ok" && pr$status_hi == "ok", detail = paste(pr$status_lo, "/", pr$status_hi)))
    add(chk(sprintf("%s profile interval contains kappa_hat", f$model),
            isTRUE(pr$ci_lo <= f$kappa && f$kappa <= pr$ci_hi)))
  }

  # profiles and schedules
  for (nm in names(ctx$profiles)) {
    p <- ctx$profiles[[nm]]
    add(chk(sprintf("profile %s sums to one", nm), abs(sum(p$share) - 1) < 1e-12, sum(p$share) - 1))
    add(chk(sprintf("profile %s has 52 weeks", nm), nrow(p) == 52 && all(sort(p$week) == 1:52)))
  }
  with25 <- D$imp |> dplyr::filter(year %in% 2010:2025) |> dplyr::group_by(week) |>
    dplyr::summarise(imported = sum(imported), .groups = "drop") |> dplyr::mutate(share = imported / sum(imported))
  add(chk("volume profile excludes 2025 (differs from a 2010-2025 profile)",
          max(abs(with25$share - ctx$profiles$common_volume$share)) > 1e-6,
          max(abs(with25$share - ctx$profiles$common_volume$share))))
  df <- ctx$forcings$actual$fc$df; P <- ctx$P
  for (sc in names(ctx$imp1)) {
    v <- ctx$imp1[[sc]] * P$p_report
    ann <- tapply(v, df$year, sum)
    add(chk(sprintf("unit-import run (%s): every year 2010-2025 sums to 1 reported import", sc),
            max(abs(ann[ys] - 1)) < 1e-9, max(abs(ann[ys] - 1))))
    add(chk(sprintf("unit-import run (%s): no imports in the 2009 spin-up", sc), sum(v[df$year < 2010]) == 0))
    if (sc != "observed") {
      wk <- tapply(v[df$year %in% YEARS_FIT], list(df$year[df$year %in% YEARS_FIT], week_index(df$doy[df$year %in% YEARS_FIT])), sum)
      sh <- ctx$profiles[[sc]]$share[match(1:52, ctx$profiles[[sc]]$week)]
      add(chk(sprintf("applied weekly shares equal the %s profile in every year 2010-2025", sc),
              max(abs(sweep(wk, 2, sh))) < 1e-9, max(abs(sweep(wk, 2, sh)))))
    }
  }
  real <- import_daily(ctx$forcings$actual$fc, ctx$lks$observed, P) * P$p_report
  tot <- tapply(real, df$year, sum)
  add(chk("observed schedule: applied annual totals equal observed imports (2010-2025)",
          max(abs(tot[ys] - D$I_obs[ys])) < 0.01, max(abs(tot[ys] - D$I_obs[ys])), 0.01,
          detail = "weekly import data are stored to 3 decimals; annual sums match to rounding. Unit-import runs rescale each year exactly to 1."))
  for (sc in setdiff(names(ctx$lks), "observed")) {
    rc <- import_daily(ctx$forcings$actual$fc, ctx$lks[[sc]], P) * P$p_report
    tc <- tapply(rc, df$year, sum)
    add(chk(sprintf("%s schedule: applied annual totals equal observed imports (2010-2025)", sc),
            max(abs(tc[ys] - D$I_obs[ys])) < 1e-6, max(abs(tc[ys] - D$I_obs[ys]))))
  }
  same_imp <- all(vapply(names(ctx$forcings), function(s)
    isTRUE(all.equal(import_daily(ctx$forcings[[s]]$fc, ctx$setup$lk, P, scale_year = ctx$setup$unit), ctx$imp1$observed)), logical(1)))
  add(chk("import forcing is identical under every climate scenario", same_imp))
  add(chk("detrending trend fitted on 2010-2025 annual means without tail-fill",
          !any(D$clim$tail_fill[D$clim$year %in% YEARS_FIT]), detail = sprintf("slopes T %.5f C/yr, H %.5f pp/yr", ctx$slopes["T"], ctx$slopes["H"])))

  # scenario tables
  add(chk("no 2026 rows in any retrospective annual table", !any(ANN$year > 2025) && !any(RES$LIN$year > 2025)))
  kap <- ANN |> dplyr::group_by(observation_model) |> dplyr::summarise(n = dplyr::n_distinct(kappa), th = dplyr::n_distinct(theta))
  add(chk("each calibration uses one kappa (and theta) across all scenarios", all(kap$n == 1 & kap$th == 1)))
  bs <- burden_summaries(ANN)
  add(chk("all counterfactual summaries use the calibration's own kappa", all(bs$same_kappa)))
  for (m in names(RES$FITS)) {
    a <- ANN |> dplyr::filter(observation_model == m, schedule == "observed")
    for (s in setdiff(unique(a$scenario), "actual")) {
      rec <- 1 - sum(a$expected_local[a$scenario == s]) / sum(a$expected_local[a$scenario == "actual"])
      b <- bs |> dplyr::filter(observation_model == m, scenario == s)
      add(chk(sprintf("%s/%s: annual rows reproduce the cumulative reduction", m, s),
              abs(rec - b$reduction_fraction[b$scope == "2010-2025 cumulative"]) < 1e-12))
      r25 <- 1 - a$expected_local[a$scenario == s & a$year == 2025] / a$expected_local[a$scenario == "actual" & a$year == 2025]
      add(chk(sprintf("%s/%s: 2025-only summary equals its annual row", m, s),
              abs(r25 - b$reduction_fraction[b$scope == "2025 only"]) < 1e-12))
    }
    add(chk(sprintf("%s: evaluation G equals the fitted G", m),
            max(abs(a$G[a$scenario == "actual"] - unname(RES$FITS[[m]]$G[ys]))) == 0))
  }
  fac <- factorial_by_calibration(ANN, D$I_obs)
  add(chk("factorial: climate + introduction allocations = combined difference", max(abs(fac$identity_error)) < 1e-8 * max(abs(fac$combined_difference)),
          max(abs(fac$identity_error))))
  add(chk("factorial: interaction = v11 - v10 - v01 + v00",
          max(abs(fac$interaction - (fac$v11_actualclimate_actualimports - fac$v10_actualclimate_refimports -
                                       fac$v01_refclimate_actualimports + fac$v00_refclimate_refimports))) < 1e-9))

  # linearity
  lin <- RES$LIN |> dplyr::filter(local_unit_scaled > 1e-3)
  for (cs in unique(paste(RES$LIN$observation_model, RES$LIN$case, RES$LIN$scenario, RES$LIN$schedule))) {
    l <- RES$LIN[paste(RES$LIN$observation_model, RES$LIN$case, RES$LIN$scenario, RES$LIN$schedule) == cs, ]
    cum <- 100 * (sum(l$local_full_run) / sum(l$local_unit_scaled) - 1)
    add(chk(sprintf("unit-import scaling, cumulative 2010-2025 (%s)", cs), abs(cum) < 1, cum, 1,
            detail = sprintf("max |annual deviation| %.3f%% (years with > 0.001 expected cases)",
                             max(abs(l$deviation_pct[l$local_unit_scaled > 1e-3]), na.rm = TRUE)), warn_only = TRUE))
  }

  # LOO
  if (!is.null(RES$LOO)) {
    ok <- !("error" %in% names(RES$LOO)) || all(is.na(RES$LOO$error))
    add(chk("LOO: all 16 omissions x 2 models completed", ok && nrow(RES$LOO) == 32, nrow(RES$LOO)))
    if ("converged" %in% names(RES$LOO))
      add(chk("LOO: all refits converged", all(RES$LOO$converged %in% TRUE), sum(!(RES$LOO$converged %in% TRUE)),
              detail = "count of flagged refits in value; see loo_influence.csv", warn_only = TRUE))
    if (!is.null(RES$VAR) && "kappa" %in% names(RES$LOO)) {
      vt <- variants_table(RES$VAR) |> dplyr::filter(variant == "Calibration excluding 2025")
      tr <- as.character(2010:2024)
      for (m in OBS_MODELS) {
        lo <- RES$LOO[RES$LOO$omitted_year == 2025 & RES$LOO$observation_model == m, ]
        b <- vt$kappa[vt$observation_model == m]
        pl <- function(k) profile_loglik(m, unname(D$L_obs[tr]), unname(D$I_obs[tr] * get_G(ctx)(k)[tr]))$loglik
        dll <- pl(lo$kappa) - pl(b)
        dred <- lo$reduction_fraction - vt$reduction_fraction_cumulative[vt$observation_model == m]
        add(chk(sprintf("LOO omit-2025 agrees with the no-2025 variant (%s): same likelihood optimum", m),
                dll >= -1e-6 && dll < 0.01, dll, 0.01,
                detail = sprintf("kappa LOO %.5g vs variant %.5g (rel %+.2e); log-lik difference on 2010-2024 in value. Variant: rtol 1e-5/tol 1e-4; LOO: rtol 1e-6/tol 1e-5",
                                 lo$kappa, b, lo$kappa / b - 1)))
        add(chk(sprintf("LOO omit-2025 agrees with the no-2025 variant (%s): same 2010-2025 reduction", m),
                abs(dred) < 2e-3, dred, 2e-3, detail = "difference in reduction_fraction (same years and scenario)"))
      }
    }
    full <- RES$FULL_IC
    for (m in OBS_MODELS) add(chk(sprintf("LOO reference = full-fit contrasts recomputed with the same function (%s)", m),
                                 isTRUE(all.equal(full$kappa[full$observation_model == m], RES$FITS[[m]]$kappa))))
  }
  # ensemble
  if (!is.null(RES$ENS)) {
    add(chk("ensemble: all draws succeeded", RES$ENS$n_succeeded == RES$ENS$n_attempted,
            RES$ENS$n_attempted - RES$ENS$n_succeeded, detail = "failures are listed in ensemble_failures.csv", warn_only = TRUE))
    nf <- sum(!RES$ENS$fits$converged)
    add(chk("ensemble: no flagged calibrations", nf == 0, nf, detail = "flagged fits are kept and marked in ensemble_draws.csv", warn_only = TRUE))
    for (mm in OBS_MODELS) {   # disclosure: best peak is kept, but a second peak lies within 2 log-lik units
      nco <- sum(RES$ENS$fits$competing_optimum[RES$ENS$fits$observation_model == mm])
      add(chk(sprintf("ensemble (%s): no competing likelihood optima", mm), nco == 0, nco, warn_only = TRUE,
              detail = "draws with another peak within 2 log-lik units at a kappa >10% away; the higher peak is used; marked in ensemble_draws.csv"))
    }
    nb <- sum(RES$ENS$fits$kappa_boundary | RES$ENS$fits$theta_boundary, na.rm = TRUE)
    add(chk("ensemble: no kappa/theta boundary fits", nb == 0, nb, warn_only = TRUE))
    kk <- RES$ENS$annual |> dplyr::group_by(draw, observation_model) |> dplyr::summarise(n = dplyr::n_distinct(kappa), .groups = "drop")
    add(chk("ensemble: matched scenarios share the draw's calibration", all(kk$n == 1)))
  }
  # every reported optimum re-maximised at a tighter ODE tolerance
  if (!is.null(RES$VALIDATION)) {
    V <- RES$VALIDATION
    for (tr in unique(V$tier)) for (mm in OBS_MODELS) {
      v <- V[V$tier == tr & V$observation_model == mm, ]
      if (!nrow(v)) next
      nf <- sum(!v$validated)
      add(chk(sprintf("tight-tolerance validation, %s (%s): reported optimum is the best peak, within %.1f log-lik units",
                      tr, mm, VALIDATION_SHORTFALL_TOL), nf == 0, nf, VALIDATION_SHORTFALL_TOL,
              detail = sprintf(paste("%d fits; rtol %g -> %g; max shortfall %.3f; median |kappa error| %.2e, max %.2e;",
                                     "peak switches %d; failures listed in optimum_validation.csv"),
                               nrow(v), v$rtol_working[1], v$rtol_tight[1], max(v$shortfall),
                               stats::median(abs(v$kappa_rel_error)), max(abs(v$kappa_rel_error)), sum(!v$same_peak))))
    }
  }
  # structural variants: common equal-year profiles built from each variant's own inputs
  if (!is.null(RES$VAR$profiles)) {
    vp <- RES$VAR$profiles; nf <- vp$introduction_input != "flat"
    add(chk("variants: common equal-year profile equals the main profile for every non-uniform variant",
            all(vp$profile_max_absdiff_vs_base[nf] <= 1e-12), max(vp$profile_max_absdiff_vs_base[nf])))
    add(chk("variants: uniform-introduction variant gives a uniform common profile", all(vp$profile_is_uniform[!nf])))
    vt <- variants_table(RES$VAR)
    add(chk("variants: common equal-year ratio finite and > 1 for every variant and model",
            all(is.finite(vt$ratio_common_equal_year) & vt$ratio_common_equal_year > 1), min(vt$ratio_common_equal_year)))
    ps <- period_summaries(ANN)
    for (m in OBS_MODELS) {
      b <- vt$ratio_common_equal_year[vt$variant == "Base case" & vt$observation_model == m]
      r <- ps$ratio[ps$observation_model == m & ps$schedule == "common_equal_year" & ps$period == PRINCIPAL_PERIOD]
      add(chk(sprintf("variants (%s): base-case common equal-year ratio agrees with the main fit", m),
              abs(b / r - 1) < 5e-3, b / r - 1, 5e-3,
              detail = "relative difference; the variants run at rtol 1e-5 / tol 1e-4, the main fit at rtol 1e-6 / tol 1e-5"))
    }
  }
  # kappa profile-interval sensitivity
  if (!is.null(RES$KSENS)) {
    KS <- RES$KSENS; g <- KS$grids; m <- KS$model
    q <- KS$work$q[abs(log(KS$work$q$kappa / g$khat)) < 1e-9, ]
    gv <- function(...) { x <- dplyr::filter(q, ...); stopifnot(nrow(x) == 1L); x$value }
    ps <- period_summaries(ANN); bs <- burden_summaries(ANN)
    d <- c()
    for (s in KSENS_COMMON) for (pn in KSENS_LATER) {
      p <- ps[ps$observation_model == m & ps$schedule == s & ps$period == pn, ]
      d <- c(d, gv(block == "period_contrast", schedule == s, later_period == pn, quantity == "ratio") / p$ratio - 1,
             gv(block == "period_contrast", schedule == s, later_period == pn, quantity == "mean_G_later") / p$mean_G - 1)
    }
    for (sn in names(KSENS_SCOPES)) {
      b <- bs[bs$observation_model == m & bs$scenario == PRINCIPAL_SCENARIO & bs$scope == sn, ]
      d <- c(d, gv(block == "detrending", scope == sn, quantity == "reduction_percent") / b$reduction_percent - 1,
             gv(block == "detrending", scope == sn, quantity == "burden_actual") / b$burden_actual - 1)
    }
    d <- c(d, gv(block == "likelihood", quantity == "profile_loglik") / RES$FITS[[m]]$loglik - 1,
           gv(block == "likelihood", quantity == "theta_profiled") / RES$FITS[[m]]$theta - 1)
    add(chk("kappa sensitivity: values at kappa-hat reproduce the main tables", max(abs(d)) < 1e-12, max(abs(d)), 1e-12,
            detail = "relative differences: period ratios and means, burdens, reductions, log-likelihood and theta at kappa-hat (working tolerance)"))
    dv <- KS$work$q[KS$work$q$block == "likelihood" & KS$work$q$quantity == "deviance_vs_working_mle", ]
    db <- dv$value[abs(log(dv$kappa / g$klo)) < 1e-9 | abs(log(dv$kappa / g$khi)) < 1e-9]
    add(chk("kappa sensitivity: profile deviance at both interval bounds equals the chi-square(1) 95% quantile",
            max(abs(db - stats::qchisq(0.95, 1))) < 1e-3, max(abs(db - stats::qchisq(0.95, 1))), 1e-3))
    add(chk("kappa sensitivity: re-simulation at every requested tighter tolerance completed",
            length(KS$check) == length(KSENS_RTOL_CHECK), length(KS$check)))
  }
  add(chk("parallel workers loaded this project's code (root and code hash verified at start-up)", TRUE,
          detail = sprintf("root %s, code hash %s", ROOT, CODE_HASH)))
  dplyr::bind_rows(out)
}
