# =============================================================================
# run_pipeline.R -- runs the complete analysis, from input data to manuscript displays
#
# Usage (from the repository root, or anywhere inside it):
#     Rscript run_pipeline.R                  # everything (several hours; see README)
#     Rscript run_pipeline.R --no-ensemble    # skip the 150-draw parameter ensemble
#
# Parallel workers: set the environment variable CHIKV_CORES (default: cores - 1).
#
# Input data: any file missing from data/ is rebuilt first from its public source
# (data-raw/download_data.R); files already present are used as they are.
#
# Every expensive stage is cached under outputs/cache/v<version>_<signature>/;
# the signature hashes the computation code, the input data and the
# configuration, and each stage file name carries a hash of its own
# specification. Re-running resumes from the last completed stage; the
# leave-one-out refits are cached per omitted year and the ensemble per chunk.
#
# Stages
#    1  data                      load and validate the four input tables
#    2  calibration               NB2 (primary) and Poisson fits of kappa, profile
#                                 intervals, tight-tolerance validation
#    3  scenario evaluation       counterfactual climates x introduction schedules
#    4  unit-import scaling       I_y * G_y vs full actual-import ODE runs
#    5  leave-one-year-out        calibration influence of every year
#    6  per-year kappa            descriptive Poisson inversion of kappa_y
#    7  kappa sensitivity         headline contrasts across the NB profile interval
#    8  structural variants       9 alternative model structures, each recalibrated
#    9  response surface          mean G over temperature x humidity shifts
#   10  parameter ensemble        150 Latin-hypercube draws, each recalibrated
#   11  checks                    numerical and integrity checks (PASS/WARN/FAIL)
#   12  tables                    outputs/raw/*.csv
#   13  manuscript displays       outputs/ (figures, tables, quoted values)
# =============================================================================

ROOT <- local({
  d <- normalizePath(getwd(), winslash = "/")
  while (!file.exists(file.path(d, "run_pipeline.R")) || !dir.exists(file.path(d, "R"))) {
    p <- dirname(d); if (p == d) stop("run this script from inside the repository"); d <- p
  }
  d
})
source(file.path(ROOT, "R", "_source_all.R"))
args <- commandArgs(trailingOnly = TRUE)
RUN_ENSEMBLE <- !("--no-ensemble" %in% args)

t_start <- Sys.time()
message("pipeline version ", PIPELINE_VERSION)
message("repository:  ", ROOT)
message("cache dir:   ", CACHE_DIR)
message("workers:     ", N_CORES)

# ---- 1. data -------------------------------------------------------------------
message("== 1. data ==")
D <- cache_stage("data", load_all_data, spec = list(data_hash = DATA_HASH))

# ---- 2. main calibrations (NB primary, Poisson comparison) ------------------------
message("== 2. calibration: NB and Poisson ==")
MAIN_SPEC <- list(models = OBS_MODELS, years = YEARS_FIT, rtol_v = 1e-6, rtol = 1e-6, tol = 1e-5,
                  grid = KAPPA_GRID, limits = KAPPA_LIMITS, theta_bounds = LOG_THETA_BOUNDS)
MAIN <- cache_stage("main_fits", function() {
  ctx <- build_context(D, default_params(), rtol_v = 1e-6, rtol = 1e-6)
  fits <- lapply(OBS_MODELS, function(m) {
    message("    fitting ", m, " ...")
    fit_calibration(get_G(ctx), D$L_obs, D$I_obs, years = YEARS_FIT, model = m, tol = 1e-5)
  })
  names(fits) <- OBS_MODELS
  prof <- lapply(fits, function(f) {
    message("    profile interval ", f$model, " ...")
    profile_interval(get_G(ctx), f, D$L_obs, D$I_obs)
  })
  message("    validating candidate optima at rtol ", MAIN_RTOL_TIGHT, " ...")
  Gt <- tight_G(ctx, MAIN_RTOL_TIGHT)
  val <- dplyr::bind_rows(lapply(fits, function(f) validate_fit(Gt, f, D$L_obs, D$I_obs, MAIN_RTOL_TIGHT)))
  list(ctx = ctx, fits = fits, profiles = prof, validation = val)
}, spec = MAIN_SPEC)
ctx <- MAIN$ctx; FITS <- MAIN$fits
for (f in FITS) message(sprintf("    %-8s kappa = %.6g  theta = %s  loglik = %.4f  converged = %s",
                                f$model, f$kappa, format(signif(f$theta, 6)), f$loglik, f$converged))

# ---- 3. scenario evaluation at the fitted values ----------------------------------
message("== 3. counterfactual climates and common schedules ==")
ANN <- cache_stage("evaluation", function()
  dplyr::bind_rows(lapply(FITS, function(f) evaluate_fit(ctx, f))),
  spec = c(MAIN_SPEC, list(scen = names(CLIMATE_SCENARIOS), sched = names(SCHEDULES))))

# ---- 4. unit-import scaling check (full actual-import ODE runs) -------------------
message("== 4. unit-import scaling check ==")
LIN <- cache_stage("linearity", function() linearity_check(ctx, FITS), spec = MAIN_SPEC)

# ---- 5. leave-one-year-out: calibration influence ---------------------------------
message("== 5. leave-one-year-out (calibration influence) ==")
FULL_IC <- full_fit_contrasts(ctx, FITS)
LOO_SPEC <- c(MAIN_SPEC, list(stage = "loo_influence", periods = PERIODS, principal = PRINCIPAL_SCENARIO))
loo_key <- substr(md5_object(LOO_SPEC), 1, 8)
loo_file <- function(y) file.path(CACHE_DIR, sprintf("loo_%d__%s.rds", y, loo_key))
todo <- YEARS_FIT[!file.exists(vapply(YEARS_FIT, loo_file, ""))]
if (length(todo)) {
  message("  refitting omissions: ", paste(todo, collapse = ", "))
  worker <- (function(ctx, full_ic, loo_key) {
    force(ctx); force(full_ic); force(loo_key)
    function(y) {
      r <- tryCatch(loo_one(ctx, y, full_ic), error = function(e)
        tibble::tibble(omitted_year = y, observation_model = OBS_MODELS, error = conditionMessage(e)))
      if (!"error" %in% names(r))
        saveRDS(r, file.path(CACHE_DIR, sprintf("loo_%d__%s.rds", y, loo_key)))
      r
    }
  })(ctx, FULL_IC, loo_key)
  invisible(parallel_map(as.list(todo), worker))
}
LOO <- dplyr::bind_rows(lapply(YEARS_FIT, function(y) if (file.exists(loo_file(y))) readRDS(loo_file(y)) else
  tibble::tibble(omitted_year = y, observation_model = OBS_MODELS, error = "omission failed; see log")))

# ---- 6. per-year Poisson kappa_y diagnostic -----------------------------------------
message("== 6. per-year Poisson kappa_y ==")
KY <- cache_stage("kappa_by_year", function() {
  setup <- ctx$setup
  yrs <- as.character(YEARS_FIT)[D$L_obs[as.character(YEARS_FIT)] > 0]
  dplyr::bind_rows(parallel_map(as.list(yrs), (function(setup, L, I, k) {
    force(setup); force(L); force(I); force(k)
    function(y) kappa_by_year_one(setup, L, I, k, y, rtol = 1e-5)
  })(setup, D$L_obs, D$I_obs, FITS$poisson$kappa)))
}, spec = c(MAIN_SPEC, list(stage = "kappa_y", rtol_ky = 1e-5)))

# ---- 7. sensitivity across the NB kappa profile-likelihood interval -------------------
message("== 7. kappa profile-interval sensitivity ==")
KSENS <- cache_stage("kappa_sensitivity", function()
  kappa_sensitivity(D, ctx, FITS[[PRIMARY_MODEL]], MAIN$profiles[[PRIMARY_MODEL]]),
  spec = c(MAIN_SPEC, list(stage = "kappa_sensitivity", model = PRIMARY_MODEL, n_grid = KSENS_N_GRID,
                           n_dense = KSENS_N_DENSE, rtol_check = KSENS_RTOL_CHECK, scen = PRINCIPAL_SCENARIO)))

# ---- 8. structural variants (each recalibrated under both models) -------------------
message("== 8. structural variants ==")
VAR <- cache_stage("variants", function() run_variants(D),
                   spec = list(models = OBS_MODELS, rtol = 1e-5, tol = 1e-4, grid = KAPPA_GRID,
                               jobs = vapply(variant_jobs(D), `[[`, "", "label"),
                               schedules = c("observed", "common_equal_year")))

# ---- 9. response surface (both calibrations) ----------------------------------------
message("== 9. response surface ==")
SURF <- cache_stage("surface", function() response_surface(D, ctx, FITS),
                    spec = c(MAIN_SPEC, list(stage = "surface", rtol_s = 1e-5)))

# ---- 10. parameter ensemble (both calibrations per draw) ------------------------------
ENS <- NULL
if (RUN_ENSEMBLE) {
  message("== 10. parameter ensemble (", N_ENSEMBLE, " draws) ==")
  ENS_SPEC <- list(models = OBS_MODELS, n = N_ENSEMBLE, seed = SEED, ranges = param_ranges,
                   rtol = 1e-4, tol = 1e-4, grid = KAPPA_GRID, scen = names(CLIMATE_SCENARIOS),
                   sched = names(SCHEDULES))
  ENS <- cache_stage("ensemble", function() run_ensemble(D, spec = ENS_SPEC), spec = ENS_SPEC)
  message(sprintf("  ensemble: %d / %d draws succeeded", ENS$n_succeeded, ENS$n_attempted))
} else message("== 10. ensemble skipped (--no-ensemble) ==")

# ---- 11. checks ------------------------------------------------------------------------
message("== 11. verification checks ==")
RES <- list(D = D, ctx = ctx, FITS = FITS, PROFILES = MAIN$profiles, ANN = ANN, LIN = LIN,
            FULL_IC = FULL_IC, LOO = LOO, KY = KY, KSENS = KSENS, VAR = VAR, SURF = SURF, ENS = ENS,
            VAL_MAIN = MAIN$validation)
RES$VALIDATION <- optimum_validation_table(RES)
RES$CHECKS <- run_checks(RES)
print(table(RES$CHECKS$status))
bad <- RES$CHECKS[RES$CHECKS$status != "PASS", c("check", "status", "value")]
if (nrow(bad)) print(as.data.frame(bad), right = FALSE)

# ---- 12-13. outputs ---------------------------------------------------------------------
message("== 12. tables ==")
RES$TABLES <- write_outputs(RES)
message("== 13. manuscript displays ==")
make_manuscript_displays()
message(sprintf("total time %.1f min", as.numeric(difftime(Sys.time(), t_start, units = "mins"))))
