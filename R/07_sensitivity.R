# =============================================================================
# 07_sensitivity.R -- parameter ensemble, structural variants, response surface
#
#  Every ensemble draw and every structural variant is recalibrated under BOTH
#  observation models (NB: kappa and theta; Poisson: kappa) with
#  fit_calibration(); the fitted values are held fixed across the climate
#  scenarios and introduction schedules within that draw/variant (matched
#  actual/counterfactual runs). Each variant is also evaluated under the common
#  equal-year introduction profile, built from that variant's own 2010-2024
#  introduction inputs. Failed draws are recorded with their parameter values
#  and error, never silently dropped.
#  Percentile ranges describe sensitivity to the specified parameter sampling;
#  they are not confidence or posterior intervals and do not include count noise.
# =============================================================================

param_ranges <- tibble::tribble(
  ~name,        ~lo,  ~hi,  ~label,
  "IIP",        2,    7,    "Intrinsic incubation period (d)",
  "IP",         3,    8,    "Viraemic period (d)",
  "p_report",   0.15, 0.6,  "Reported fraction of infections",
  "T_offset",   0,    2.5,  "Temperature bias correction (C)",
  "H_offset",   -5,   5,    "Humidity bias correction (pp)",
  "kappa_mu",   0,    4,    "Desiccation strength (mortality)",
  "fK_min",     0.2,  1,    "Habitat floor at low humidity",
  "muM_mult",   0.7,  1.4,  "Adult mortality multiplier",
  "eip_mult",   0.7,  1.4,  "Extrinsic incubation rate multiplier",
  "comp_mult",  0.6,  1.15, "Vector competence multiplier",
  "a_mult",     0.8,  1.2,  "Biting rate multiplier",
  "fec_mult",   0.5,  1.5,  "Fecundity multiplier",
  "imp_amp",    0,    4,    "(sampled but unused: negative control)",
  "imp_peak",   170,  230,  "(sampled but unused: negative control)",
  "P_crit",     12.5, 13.5, "Critical photoperiod for diapause (h)"
)

lhs_design <- function(n, k, seed) {              # Latin hypercube on [0,1]^k
  set.seed(seed)
  sapply(seq_len(k), function(j) (sample.int(n) - stats::runif(n)) / n)
}

theta_to_params <- function(theta, P0) {
  P <- P0
  for (nm in names(theta)) {
    if (nm == "IIP") P$sigma_h <- 1 / theta[[nm]]
    else if (nm == "IP") P$gamma_h <- 1 / theta[[nm]]
    else P[[nm]] <- theta[[nm]]
  }
  P
}

ensemble_thetas <- function(n = N_ENSEMBLE, seed = SEED) {
  X <- lhs_design(n, nrow(param_ranges), seed)
  lapply(seq_len(n), function(i)
    stats::setNames(as.list(param_ranges$lo + X[i, ] * (param_ranges$hi - param_ranges$lo)), param_ranges$name))
}

# ---- 1. One ensemble draw ------------------------------------------------------------
ensemble_draw <- function(th, D, P0 = default_params(), models = OBS_MODELS) {
  P <- theta_to_params(th, P0)
  ctx <- build_context(D, P, rtol_v = 1e-4, rtol = 1e-4)
  ys <- as.character(YEARS_FIT)
  fits <- lapply(models, function(m) fit_calibration(get_G(ctx), D$L_obs, D$I_obs, model = m, tol = 1e-4))
  names(fits) <- models
  annual <- dplyr::bind_rows(lapply(fits, function(f) evaluate_fit(ctx, f, common_scenarios = "actual")))
  # weekly reported local history (unit-import weekly run at kappa, scaled by I_y)
  weekly <- dplyr::bind_rows(lapply(fits, function(f) {
    fo <- ctx$forcings$actual
    sh1 <- simulate_hosts(fo$fc, f$kappa * fo$M1, ctx$imp1$observed, rtol = ctx$rtol)
    wk1 <- unit_weekly(fo$fc, sh1, P) |> dplyr::filter(year %in% YEARS_FIT)
    tibble::tibble(observation_model = f$model, year = wk1$year, week = wk1$week,
                   local = wk1$loc * unname(D$I_obs[as.character(wk1$year)]))
  }))
  # every candidate optimum re-maximised at rtol 1e-6 (fits stay at the ensemble's rtol 1e-4)
  Gt <- tight_G(ctx, ENS_RTOL_TIGHT)
  validation <- dplyr::bind_rows(lapply(fits, function(f) validate_fit(Gt, f, D$L_obs, D$I_obs, ENS_RTOL_TIGHT)))
  list(fits = dplyr::bind_rows(lapply(fits, fit_row)), annual = annual, weekly = weekly,
       validation = validation, n_G_evaluations = n_G_evaluations(get_G(ctx)))
}

#' Worker factory: keeps the closure environment small (only thetas and D are
#' serialised to the parallel workers with each task).
make_ensemble_worker <- function(thetas, D) {
  force(thetas); force(D)
  function(i) {
    t0 <- Sys.time()
    r <- tryCatch(list(ok = TRUE, result = ensemble_draw(thetas[[i]], D)),
                  error = function(e) list(ok = FALSE, err = conditionMessage(e)))
    r$draw <- i; r$theta <- unlist(thetas[[i]])
    r$seconds <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
    r
  }
}

#' Ensemble with per-chunk resumable caches. Returns retained draws, failures and accounting.
run_ensemble <- function(D, n = N_ENSEMBLE, seed = SEED, chunk = 14L, cores = N_CORES, spec = list()) {
  thetas <- ensemble_thetas(n, seed)
  chunk_dir <- file.path(CACHE_DIR, sprintf("ensemble_chunks__%s", substr(md5_object(spec), 1, 8)))
  dir.create(chunk_dir, recursive = TRUE, showWarnings = FALSE)
  idx <- split(seq_len(n), ceiling(seq_len(n) / chunk))
  worker <- make_ensemble_worker(thetas, D)
  cl <- NULL
  on.exit(if (!is.null(cl)) try(parallel::stopCluster(cl), silent = TRUE), add = TRUE)
  res <- vector("list", n)
  for (ci in seq_along(idx)) {
    cf <- file.path(chunk_dir, sprintf("chunk_%03d.rds", ci))
    if (file.exists(cf)) { res[idx[[ci]]] <- readRDS(cf); next }
    message(sprintf("  ensemble chunk %d/%d (%d draws) ...", ci, length(idx), length(idx[[ci]])))
    t0 <- Sys.time()
    if (cores > 1) {
      if (is.null(cl)) cl <- start_cluster(cores)
      out <- parallel::parLapplyLB(cl, idx[[ci]], worker, chunk.size = 1)
    } else out <- lapply(idx[[ci]], worker)
    saveRDS(out, cf)
    res[idx[[ci]]] <- out
    message(sprintf("  chunk %d done in %.0f s", ci, as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  }
  ok <- vapply(res, function(r) isTRUE(r$ok), logical(1))
  failures <- if (any(!ok)) dplyr::bind_rows(lapply(res[!ok], function(r)
    tibble::as_tibble(c(list(draw = r$draw), as.list(r$theta), list(error = r$err))))) else tibble::tibble()
  tag <- function(r, nm) r$result[[nm]] |> dplyr::mutate(draw = r$draw, .before = 1)
  fits <- dplyr::bind_rows(lapply(res[ok], tag, "fits"))
  list(design = dplyr::bind_rows(lapply(res, function(r) tibble::as_tibble(c(list(draw = r$draw), as.list(r$theta))))),
       fits = fits,
       annual = dplyr::bind_rows(lapply(res[ok], tag, "annual")),
       weekly = dplyr::bind_rows(lapply(res[ok], tag, "weekly")),
       validation = dplyr::bind_rows(lapply(res[ok], tag, "validation")),
       n_G_evaluations = vapply(res, function(r) r$result$n_G_evaluations %||% NA_real_, numeric(1)),
       failures = failures,
       seconds = vapply(res, function(r) r$seconds %||% NA_real_, numeric(1)),
       n_attempted = n, n_succeeded = sum(ok))
}

# ---- 3. Structural / calibration variants ----------------------------------------------------
variant_jobs <- function(D) {
  flat_imp <- D$imp |> dplyr::group_by(year) |> dplyr::mutate(imported = sum(imported) / 52) |> dplyr::ungroup()
  attr(flat_imp, "total_2026_scenario") <- attr(D$imp, "total_2026_scenario")
  attr(flat_imp, "daily_2025") <- NULL
  list(
    list(th = list(), imp = "base", years = YEARS_FIT, label = "Base case"),
    list(th = list(T_offset = 2), imp = "base", years = YEARS_FIT, label = "Southern-France bias correction (+2 C)"),
    list(th = list(kappa_mu = 0, fK_min = 1), imp = "base", years = YEARS_FIT, label = "Temperature-only vector (no humidity effect)"),
    list(th = list(precip_mode = 1), imp = "base", years = YEARS_FIT, label = "Precipitation-driven habitat (real ERA5 precip)"),
    list(th = list(), imp = "flat", years = YEARS_FIT, label = "Flat importation season"),
    list(th = list(), imp = "histavg", years = YEARS_FIT, label = "2025 historical-average import profile (sensitivity)"),
    list(th = list(), imp = "base", years = 2010:2024, label = "Calibration excluding 2025"),
    list(th = list(eip_mult = 1.4), imp = "base", years = YEARS_FIT, label = "Faster extrinsic incubation (+40%)"),
    list(th = list(muM_mult = 1.4), imp = "base", years = YEARS_FIT, label = "Shorter adult lifespan (mortality +40%)")) |>
    lapply(function(j) { j$imp_tab <- switch(j$imp, base = D$imp, flat = flat_imp, histavg = attr(D$imp, "imp_2025_histavg")); j })
}

#' One variant: own context (biology, introduction table), both calibrations,
#' evaluation under the actual and jointly detrended climates (observed schedule)
#' and under the common equal-year profile (actual climate). The common profile is
#' built by common_profiles() from the variant's own 2010-2024 introduction inputs
#' and applied with each year's observed annual import total, as in the main analysis.
run_variant <- function(job, D, P0 = default_params(), models = OBS_MODELS) {
  P <- theta_to_params(job$th, P0)
  Dv <- D; Dv$imp <- job$imp_tab
  ctx <- build_context(Dv, P, rtol_v = 1e-5, rtol = 1e-5, scenarios = c("actual", PRINCIPAL_SCENARIO),
                       schedules = c("observed", "common_equal_year"), imp = job$imp_tab)
  fits <- lapply(models, function(m) fit_calibration(get_G(ctx), D$L_obs, D$I_obs, years = job$years, model = m, tol = 1e-4))
  annual <- dplyr::bind_rows(lapply(fits, function(f) evaluate_fit(ctx, f, common_scenarios = "actual"))) |>
    dplyr::mutate(variant = job$label, .before = 1)
  Gt <- tight_G(ctx, VAR_RTOL_TIGHT)        # candidate optima re-maximised at rtol 1e-7
  validation <- dplyr::bind_rows(lapply(fits, function(f) validate_fit(Gt, f, D$L_obs, D$I_obs, VAR_RTOL_TIGHT))) |>
    dplyr::mutate(variant = job$label, .before = 1)
  eq <- ctx$profiles$common_equal_year; base_eq <- common_profiles(D$imp)$common_equal_year
  profile <- tibble::tibble(variant = job$label, introduction_input = job$imp,
                            profile_max_absdiff_vs_base = max(abs(eq$share - base_eq$share[match(eq$week, base_eq$week)])),
                            profile_is_uniform = diff(range(eq$share)) < 1e-12)
  list(fits = dplyr::bind_rows(lapply(fits, fit_row)) |> dplyr::mutate(variant = job$label, .before = 1),
       annual = annual, validation = validation, profile = profile)
}

run_variants <- function(D) {
  jobs <- variant_jobs(D)
  res <- parallel_map(jobs, (function(D) { force(D); function(j) run_variant(j, D) })(D))
  list(fits = dplyr::bind_rows(lapply(res, `[[`, "fits")),
       annual = dplyr::bind_rows(lapply(res, `[[`, "annual")),
       validation = dplyr::bind_rows(lapply(res, `[[`, "validation")),
       profiles = dplyr::bind_rows(lapply(res, `[[`, "profile")),
       labels = vapply(jobs, `[[`, "", "label"))
}

# ---- 4. Temperature x humidity response surface ------------------------------------------------
response_surface <- function(D, ctx, fits, dT = seq(-2, 2, by = 0.5), dH = seq(-10, 10, by = 5),
                             years = 2020:2025) {
  grid <- expand.grid(dT = dT, dH = dH)
  kap <- vapply(fits, `[[`, numeric(1), "kappa"); mods <- vapply(fits, `[[`, "", "model")
  one <- make_surface_worker(D$clim, ctx$P, ctx$setup$lk, ctx$setup$unit, grid, kap, mods, years)
  dplyr::bind_rows(parallel_map(seq_len(nrow(grid)), one)) |>
    dplyr::mutate(years = paste(range(years), collapse = "-"))
}

make_surface_worker <- function(clim, P, lk, unit, grid, kap, mods, years) {
  force(clim); force(P); force(lk); force(unit); force(grid); force(kap); force(mods); force(years)
  function(i) {
    D <- list(clim = clim)
    fc <- daily_forcing(D$clim, P, modify = modify_shift(grid$dT[i], grid$dH[i]))
    sv1 <- simulate_vector(fc, 1, rtol = 1e-5)
    imp1 <- import_daily(fc, lk, P, scale_year = unit)
    ok <- fc$df$year %in% years
    dplyr::bind_rows(lapply(seq_along(kap), function(j) {
      G <- host_G(fc, kap[j] * sv1$M, imp1, P, rtol = 1e-5)
      rt <- rt_frozen(fc$tr, kap[j] * sv1$M, P)
      tibble::tibble(dT = grid$dT[i], dH = grid$dH[i], observation_model = mods[j], kappa = kap[j],
                     mean_G = mean(G[as.character(years)]),
                     mean_Rt_peak = mean(tapply(rt[ok], fc$df$year[ok], max)),
                     mean_m_peak = kap[j] * mean(tapply(sv1$M[ok], fc$df$year[ok], max)))
    }))
  }
}
