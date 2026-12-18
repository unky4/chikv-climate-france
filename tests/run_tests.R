# =============================================================================
# tests/run_tests.R -- fast unit tests (no long ODE runs; < 1 minute)
#
# Usage (from the project root):  Rscript tests/run_tests.R
# Uses only base R (no testthat dependency). Exits with status 1 on failure.
# The full numerical/integration checks run inside the pipeline (R/10_checks.R)
# and are written to outputs/raw/checks.csv.
# =============================================================================

ROOT <- local({
  d <- normalizePath(getwd(), winslash = "/")
  while (!file.exists(file.path(d, "DESCRIPTION"))) {
    p <- dirname(d); if (p == d) stop("run from inside the project folder"); d <- p
  }
  d
})
Sys.setenv(CHIKV_OUTPUT_DIR = file.path(tempdir(), "chikv_test_outputs"))
suppressMessages(source(file.path(ROOT, "R", "_source_all.R")))

.results <- list()
test <- function(name, expr) {
  ok <- tryCatch({ isTRUE(expr) }, error = function(e) { message("  error: ", conditionMessage(e)); FALSE })
  .results[[name]] <<- ok
  cat(sprintf("[%s] %s\n", if (ok) "PASS" else "FAIL", name))
}

# synthetic "model": G_y(kappa) = a_y * kappa^2 (nonlinear in kappa, as in the ODE)
yrs <- as.character(YEARS_FIT)
a <- stats::setNames(seq(0.5, 3, length.out = 16), yrs)
I <- stats::setNames(c(42, 12, 10, 12, 775, 68, 42, 18, 16, 107, 13, 3, 23, 39, 34, 2398), yrs)
fake_G <- function(a) { f <- function(k) a * k^2; attr(f, "memo") <- new.env(); f }

# ---- likelihoods ----------------------------------------------------------------
test("NB2 density matches the closed form", {
  L <- c(0, 3, 12); mu <- c(0.5, 2, 30); th <- 0.3
  man <- sum(lgamma(L + th) - lgamma(th) - lgamma(L + 1) + th * log(th / (th + mu)) + L * log(mu / (th + mu)))
  abs(sum(dnbinom(L, mu = mu, size = th, log = TRUE)) - man) < 1e-10
})
test("profiled theta is a maximum", {
  L <- c(0, 0, 5, 40, 0, 2); mu <- c(1, 2, 3, 4, 5, 6)
  p <- nb_theta_profile(L, mu)
  ll <- function(s) sum(dnbinom(L, mu = mu, size = s, log = TRUE))
  !p$theta_boundary && p$loglik >= ll(p$theta * 0.95) && p$loglik >= ll(p$theta * 1.05)
})
test("under-dispersed data push theta to the upper boundary and are flagged", {
  p <- nb_theta_profile(c(5, 5, 5, 5), c(5, 5, 5, 5))
  p$theta_boundary && p$theta_at_upper && p$theta_widened
})

# ---- calibration on an analytic model ---------------------------------------------------
L <- stats::setNames(round(I * a * 0.17^2 * c(1.3, 0.7)), yrs)
test("Poisson fit recovers the analytic MLE  kappa = sqrt(sum L / sum I a)", {
  f <- fit_calibration(fake_G(a), L, I, model = "poisson")
  abs(f$kappa / sqrt(sum(L) / sum(I * a)) - 1) < 1e-4 && f$converged && f$n_obs == 16 && f$n_par == 1
})
test("Poisson profile interval matches a direct root solve", {
  f <- fit_calibration(fake_G(a), L, I, model = "poisson")
  pr <- profile_interval(fake_G(a), f, L, I, n_curve = 5)
  ll <- function(k) sum(dpois(L, I * a * k^2, log = TRUE))
  dev <- function(k) 2 * (ll(f$kappa) - ll(k)) - qchisq(.95, 1)
  lo <- uniroot(dev, c(f$kappa / 2, f$kappa))$root; hi <- uniroot(dev, c(f$kappa, 2 * f$kappa))$root
  abs(pr$ci_lo / lo - 1) < 1e-3 && abs(pr$ci_hi / hi - 1) < 1e-3
})
test("NB fit: theta re-optimised along the profile, AIC uses 2 parameters", {
  Lnb <- L; Lnb[c("2011", "2016", "2019")] <- c(30, 0, 60)
  f <- fit_calibration(fake_G(a), Lnb, I, model = "negbin")
  pr <- profile_interval(fake_G(a), f, Lnb, I, n_curve = 7)
  f$n_par == 2 && abs(f$aic - (-2 * f$loglik + 4)) < 1e-12 && length(unique(round(pr$curve$theta_at_kappa, 6))) > 1
})
test("a kappa optimum beyond the search limits is flagged, not accepted", {
  f <- fit_calibration(fake_G(a * 1e-6), L, I, model = "poisson", limits = c(1e-8, 10))
  f$kappa_boundary && !f$converged
})
test("competing optima are detected (non-monotone response)", {
  # G rises, falls, rises again: two kappas give similar fits
  bim <- function(k) a * (exp(-((log(k) - log(0.02))^2)) + exp(-((log(k) - log(2))^2))) * 0.01
  attr(bim, "memo") <- new.env()
  Lb <- stats::setNames(round(I * a * 0.01), yrs)
  f <- fit_calibration(bim, Lb, I, model = "poisson")
  f$n_grid_peaks >= 2 && f$competing_optimum
})
test("refinement stays on the peak when the likelihood is jagged (solver-noise model)", {
  # deterministic high-frequency jitter in G mimics coarse-rtol ODE noise
  noisy <- function(k) a * k^2 * exp(0.003 * sin(4000 * log(k)) + 0.002 * cos(9137 * log(k)))
  attr(noisy, "memo") <- new.env()
  f <- fit_calibration(noisy, L, I, model = "poisson", tol = 1e-4)
  k_true <- sqrt(sum(L) / sum(I * a))
  ll <- function(k) sum(dpois(L, I * noisy(k), log = TRUE))
  scan <- exp(seq(log(k_true) - 0.05, log(k_true) + 0.05, length.out = 401))
  best_scan <- max(vapply(scan, ll, 1))
  # within 1% of the smooth MLE and within the jitter's likelihood amplitude of the best of 401 scan points
  abs(f$kappa / k_true - 1) < 0.01 && f$loglik >= best_scan - 0.25 * sum(L) * 0.005
})
test("validate_fit confirms a correct optimum and catches a peak switch", {
  f <- fit_calibration(fake_G(a), L, I, model = "poisson")
  v_ok <- validate_fit(fake_G(a), f, L, I, rtol_tight = 0)
  bim <- function(k) a * (exp(-((log(k) - log(0.02))^2)) + exp(-((log(k) - log(2))^2))) * 0.01
  attr(bim, "memo") <- new.env()
  Lb <- stats::setNames(round(I * a * 0.01), yrs)
  fb <- fit_calibration(bim, Lb, I, model = "poisson")
  # "tight" model in which the peak NOT chosen at working tolerance is the better one
  kc <- fb$kappa; ko <- fb$candidates$kappa[!fb$candidates$chosen][1]
  bim2 <- function(k) bim(k) * (1 + 0.03 * exp(-((log(k) - log(ko))^2) / 0.5) - 0.03 * exp(-((log(k) - log(kc))^2) / 0.5))
  attr(bim2, "memo") <- new.env()
  v_sw <- validate_fit(bim2, fb, Lb, I, rtol_tight = 0)
  v_ok$validated && abs(v_ok$kappa_rel_error) < 1e-4 && v_ok$shortfall < 1e-6 &&
    !v_sw$same_peak && !v_sw$validated && v_sw$competing_gap_tight > 0
})
test("training years exclude the omitted year", {
  f <- fit_calibration(fake_G(a), L, I, years = setdiff(YEARS_FIT, 2017), model = "poisson")
  f$n_obs == 15 && !(2017 %in% f$years) && grepl("excluding 2017", fit_row(f)$training_years)
})

# ---- summaries ---------------------------------------------------------------------------
mk_ann <- function() {
  set.seed(1)
  g <- expand.grid(year = YEARS_FIT, scenario = c("actual", "detrend_TH", "fixed_2010"),
                   schedule = c("observed", "common_equal_year"), stringsAsFactors = FALSE)
  tibble::as_tibble(g) |> dplyr::mutate(observation_model = "negbin", kappa = 0.1, theta = 0.2,
    imported = unname(I[as.character(year)]), G = stats::runif(dplyr::n(), 0.01, 5), expected_local = imported * G)
}
ann <- mk_ann()
test("burden reduction = 1 - sum(I G_cf) / sum(I G_actual); 2025 scope = annual row", {
  b <- burden_summaries(ann)
  act <- ann |> dplyr::filter(scenario == "actual", schedule == "observed")
  cf <- ann |> dplyr::filter(scenario == "detrend_TH", schedule == "observed")
  r_cum <- 1 - sum(cf$expected_local) / sum(act$expected_local)
  r25 <- 1 - cf$G[cf$year == 2025] / act$G[act$year == 2025]
  bb <- b[b$scenario == "detrend_TH", ]
  abs(bb$reduction_fraction[bb$scope == "2010-2025 cumulative"] - r_cum) < 1e-12 &&
    abs(bb$reduction_fraction[bb$scope == "2025 only"] - r25) < 1e-12 &&
    all(abs(b$reduction_percent - 100 * b$reduction_fraction) < 1e-12)
})
test("period ratio = ratio of UNWEIGHTED means of annual G; excl-2022 period labelled", {
  p <- period_summaries(ann)
  x <- ann |> dplyr::filter(scenario == "actual", schedule == "common_equal_year")
  want <- mean(x$G[x$year %in% 2020:2025]) / mean(x$G[x$year %in% 2010:2014])
  got <- p$ratio[p$schedule == "common_equal_year" & p$period == "2020-2025"]
  ex <- p[p$period == "2020-2025 excluding 2022", ]
  abs(got - want) < 1e-12 && all(ex$excluded_years == "2022") && all(ex$n_years == 5)
})
test("factorial identities hold and allocations are not truncated", {
  f <- factorial_by_calibration(ann, I)
  all(abs(f$identity_error) < 1e-9 * max(abs(f$combined_difference))) &&
    all(abs(f$interaction - (f$v11_actualclimate_actualimports - f$v10_actualclimate_refimports -
                               f$v01_refclimate_actualimports + f$v00_refclimate_refimports)) < 1e-9) &&
    nrow(f) == 6 && sum(f$canonical) == 1
})

# ---- data-dependent definitions (fast) --------------------------------------------------------
D <- load_all_data()
test("common profiles sum to one, have 52 weeks and exclude 2025/2026", {
  pr <- common_profiles(D$imp)
  ok_sum <- all(vapply(pr, function(p) abs(sum(p$share) - 1) < 1e-12 && nrow(p) == 52, logical(1)))
  bad <- tryCatch({ common_profiles(D$imp, 2010:2025); FALSE }, error = function(e) TRUE)
  ok_sum && bad
})
test("detrending is anchored at 2010-01-01 and linear in time", {
  sl <- c(T = 0.1, H = -0.2)
  df <- data.frame(date = as.Date(c("2009-06-01", "2010-01-01", "2020-01-01")), Tc = 20, Hc = 70)
  out <- modify_detrend(sl, c("T", "H"))(df)
  x <- as.numeric(as.Date("2020-01-01") - SIM_START) / 365.25
  out$Tc[1] == 20 && out$Tc[2] == 20 && abs(out$Tc[3] - (20 - 0.1 * x)) < 1e-12 && abs(out$Hc[3] - (70 + 0.2 * x)) < 1e-12
})
test("trend slopes use annual means of 2010-2025 only (no tail-fill, no 2026)", {
  s <- trend_slopes(D$clim)
  d <- D$clim[D$clim$year %in% 2010:2025 & !D$clim$tail_fill, ]
  am <- tapply(d$Tc, d$year, mean)
  abs(s[["T"]] - unname(coef(lm(am ~ as.numeric(names(am))))[2])) < 1e-12
})
test("unit-import forcing: each year sums to one reported import, observed totals preserved", {
  P <- default_params(); fc <- daily_forcing(D$clim, P)
  lk <- import_lookup(D$imp, fc$df)
  unit <- stats::setNames(rep(1, 17), as.character(2010:2026))
  u <- tapply(import_daily(fc, lk, P, scale_year = unit) * P$p_report, fc$df$year, sum)
  r <- tapply(import_daily(fc, lk, P) * P$p_report, fc$df$year, sum)
  # observed weekly imports are stored to 3 decimals, so annual sums match the
  # annual totals to within rounding (<= 0.01 case); the 2025 daily profile is exact
  max(abs(u[yrs] - 1)) < 1e-9 && max(abs(r[yrs] - D$I_obs[yrs])) < 0.01 &&
    abs(r[["2025"]] - D$I_obs[["2025"]]) < 1e-6 && u[["2009"]] == 0
})

n_fail <- sum(!unlist(.results))
cat(sprintf("\n%d tests, %d failed\n", length(.results), n_fail))
if (n_fail > 0) quit(status = 1)
