# =============================================================================
# 00_config.R -- packages, paths, study constants, caching and parallel helpers
#
# Expects `ROOT` (the project root, i.e. the folder containing DESCRIPTION) to be
# defined before it is sourced; run_pipeline.R, the tests and the parallel
# workers all do this through R/_source_all.R. Paths can be overridden with
# environment variables (CHIKV_*) or with an untracked `config_local.R` in the
# project root (see config_local_example.R).
# =============================================================================

suppressPackageStartupMessages({
  library(deSolve); library(dplyr); library(tidyr); library(readr)
  library(lubridate); library(tibble); library(purrr); library(ggplot2); library(patchwork)
})

stopifnot("ROOT must be defined before sourcing R/00_config.R" = exists("ROOT"))
ROOT <- normalizePath(ROOT, winslash = "/", mustWork = TRUE)

# ---- optional machine-specific settings (never committed) ---------------------
# config_local.R may set: DATA_DIR, OUTPUT_DIR, N_CORES
if (file.exists(file.path(ROOT, "config_local.R"))) source(file.path(ROOT, "config_local.R"))

env_or <- function(var, default) { v <- Sys.getenv(var, ""); if (nzchar(v)) v else default }
`%||%` <- function(a, b) if (is.null(a)) b else a

PIPELINE_VERSION <- "1.0.0"

# ---- paths ----------------------------------------------------------------------
DATA_DIR   <- env_or("CHIKV_DATA_DIR", get0("DATA_DIR", ifnotfound = file.path(ROOT, "data")))
dir.create(DATA_DIR, recursive = TRUE, showWarnings = FALSE)
DATA_DIR   <- normalizePath(DATA_DIR, winslash = "/", mustWork = TRUE)
OUTPUT_DIR <- env_or("CHIKV_OUTPUT_DIR", get0("OUTPUT_DIR", ifnotfound = file.path(ROOT, "outputs")))
DIR_MS     <- OUTPUT_DIR                        # manuscript figures, tables, quoted values
DIR_TAB    <- file.path(OUTPUT_DIR, "raw")      # every result as tidy CSV (read by the displays)
for (d in c(DIR_TAB, DIR_MS)) dir.create(d, recursive = TRUE, showWarnings = FALSE)

# ---- input data (downloaded by data-raw/download_data.R if missing) --------------
DATA_FILES <- file.path(DATA_DIR, c("climate_daily_real_2010_2026.csv", "cases_annual_france_2010_2026.csv",
                                    "cases_weekly_france_2010_2026.csv", "imports_2025_profile.csv"))
if (!all(file.exists(DATA_FILES))) {
  message("input data missing in ", DATA_DIR, ": ", paste(basename(DATA_FILES[!file.exists(DATA_FILES)]), collapse = ", "))
  source(file.path(ROOT, "data-raw", "download_data.R"), local = TRUE)
  ensure_data(DATA_DIR)
}

# ---- study constants -------------------------------------------------------------
SIM_START <- as.Date("2010-01-01")
SIM_END   <- as.Date("2026-12-30")   # the simulation horizon runs to the end of 2026 so that every
                                     # 2025 season is complete; 2026 never enters any calibration,
                                     # trend, profile or summary
YEARS_FIT <- 2010:2025               # calibration and retrospective evaluation years
YEARS_PROFILE <- 2010:2024           # years used to build the common seasonal import profiles
N_ENSEMBLE <- 150
SEED <- 20261110                     # seed of the Latin-hypercube parameter design (the only random step)
MU_FLOOR <- 1e-15                    # floor on expected counts inside likelihoods

# observation models: NB is the primary calibration, Poisson the comparison
OBS_MODELS <- c("negbin", "poisson")
PRIMARY_MODEL <- "negbin"
OBS_MODEL_LABEL <- c(negbin = "Negative binomial (NB2)", poisson = "Poisson")

# calibration search settings
KAPPA_GRID <- exp(seq(log(1e-4), log(4), length.out = 15))  # initial log-spaced grid
KAPPA_LIMITS <- c(1e-8, 400)                                # hard limits for grid expansion
LOG_THETA_BOUNDS <- c(-10, 14)                              # NB size search (log scale)
LOG_THETA_BOUNDS_WIDE <- c(-20, 25)                         # retry when a theta boundary is hit
# validation of candidate optima at a tighter ODE tolerance (fits keep their working rtol)
MAIN_RTOL_TIGHT <- 1e-8   # main fits and leave-one-out (fitted at rtol 1e-6)
VAR_RTOL_TIGHT  <- 1e-7   # structural variants (fitted at rtol 1e-5)
ENS_RTOL_TIGHT  <- 1e-6   # parameter ensemble (fitted at rtol 1e-4)
VALIDATION_SHORTFALL_TOL <- 0.5   # log-lik units: reported optimum may fall short of the tight maximum by at most this

# sensitivity of the headline contrasts across the NB kappa profile-likelihood interval
KSENS_N_GRID  <- 10L               # log-spaced kappa values spanning both profile bounds (plus kappa-hat)
KSENS_N_DENSE <- 41L               # dense verification sweep over the same interval
KSENS_RTOL_CHECK <- c(1e-8, 1e-10) # re-simulation tolerances for the numerical verification

# evaluation periods for the common-schedule comparison (unweighted means of annual G)
PERIODS <- list(`2010-2014` = 2010:2014,
                `2015-2019` = 2015:2019,
                `2020-2025` = 2020:2025,
                `2020-2025 excluding 2022` = setdiff(2020:2025, 2022))
REFERENCE_PERIOD <- "2010-2014"
PRINCIPAL_PERIOD <- "2020-2025"

# climate scenarios (ids are used in every exported table)
CLIMATE_SCENARIOS <- c(
  actual     = "Actual climate",
  detrend_T  = "Temperature trend removed (temperature-only detrending)",
  detrend_H  = "Humidity trend removed (humidity-only detrending)",
  detrend_TH = "Temperature and humidity trends removed (joint detrending; principal contrast)",
  fixed_2010 = "2010 climate repeated every year")
PRINCIPAL_SCENARIO <- "detrend_TH"

SCHEDULES <- c(observed = "Observed introduction schedule",
               common_equal_year = "Common profile, equal-year weighting (2010-2024)",
               common_volume = "Common profile, volume-weighted (2010-2024)")

# ---- parallel workers -----------------------------------------------------------
N_CORES <- as.integer(env_or("CHIKV_CORES", get0("N_CORES", ifnotfound = max(1L, min(7L, parallel::detectCores() - 1L)))))

# ---- cache keys -----------------------------------------------------------------
# Computation code only: editing the post-processing files (09-13) never
# invalidates the cached simulations.
COMPUTE_FILES <- file.path(ROOT, "R", c("00_config.R", "01_data.R", "02_biology.R", "03_model.R",
                                        "04_calibration.R", "05_scenarios.R", "06_loo.R",
                                        "07_sensitivity.R", "08_kappa_sensitivity.R"))

md5_object <- function(x) {
  f <- tempfile(); on.exit(unlink(f))
  saveRDS(x, f, compress = FALSE, version = 3)
  unname(tools::md5sum(f))
}
md5_files <- function(files) md5_object(unname(tools::md5sum(files)))

CODE_HASH <- md5_files(COMPUTE_FILES)
DATA_HASH <- md5_files(DATA_FILES)
CONFIG_SPEC <- list(version = PIPELINE_VERSION, SIM_START = SIM_START, SIM_END = SIM_END,
                    YEARS_FIT = YEARS_FIT, YEARS_PROFILE = YEARS_PROFILE, N_ENSEMBLE = N_ENSEMBLE,
                    SEED = SEED, MU_FLOOR = MU_FLOOR, OBS_MODELS = OBS_MODELS,
                    KAPPA_GRID = KAPPA_GRID, KAPPA_LIMITS = KAPPA_LIMITS,
                    LOG_THETA_BOUNDS = LOG_THETA_BOUNDS, LOG_THETA_BOUNDS_WIDE = LOG_THETA_BOUNDS_WIDE,
                    PERIODS = PERIODS, CLIMATE_SCENARIOS = names(CLIMATE_SCENARIOS),
                    SCHEDULES = names(SCHEDULES), RTOL_TIGHT = c(MAIN_RTOL_TIGHT, VAR_RTOL_TIGHT, ENS_RTOL_TIGHT),
                    VALIDATION_SHORTFALL_TOL = VALIDATION_SHORTFALL_TOL,
                    KSENS = list(KSENS_N_GRID, KSENS_N_DENSE, KSENS_RTOL_CHECK))
CACHE_SIGNATURE <- substr(md5_object(list(CODE_HASH, DATA_HASH, CONFIG_SPEC)), 1, 16)
CACHE_DIR <- file.path(OUTPUT_DIR, "cache", paste0("v", PIPELINE_VERSION, "_", CACHE_SIGNATURE))

#' Cached stage. The file name carries the stage name and a hash of `spec`
#' (observation model, fitting years, scenario/profile definitions, solver
#' settings ...); the directory carries code + data + configuration hashes.
cache_stage <- function(name, fun, spec = list()) {
  dir.create(CACHE_DIR, recursive = TRUE, showWarnings = FALSE)
  key <- substr(md5_object(spec), 1, 8)
  f <- file.path(CACHE_DIR, sprintf("%s__%s.rds", name, key))
  if (file.exists(f)) { message("  cache hit: ", name); return(readRDS(f)) }
  message("  computing: ", name, " ...")
  t0 <- Sys.time()
  x <- fun()
  attr(x, "cache_info") <- list(name = name, spec = spec, code_hash = CODE_HASH, data_hash = DATA_HASH,
                                seconds = as.numeric(difftime(Sys.time(), t0, units = "secs")))
  saveRDS(x, f)
  x
}

#' Start a PSOCK cluster whose workers source THIS project's R/ files, and
#' verify that they did (root path and code hash must match the main session).
start_cluster <- function(n) {
  cl <- parallel::makeCluster(n)
  parallel::clusterExport(cl, "ROOT", envir = environment())
  ids <- parallel::clusterEvalQ(cl, {
    suppressMessages(source(file.path(ROOT, "R", "_source_all.R")))
    c(root = ROOT, code = CODE_HASH)
  })
  ok <- vapply(ids, function(x) identical(unname(x["root"]), ROOT) && identical(unname(x["code"]), CODE_HASH), logical(1))
  if (!all(ok)) { parallel::stopCluster(cl); stop("parallel workers did not load this project's code") }
  cl
}

parallel_map <- function(X, FUN, cores = N_CORES) {
  if (cores <= 1L || length(X) <= 1L) return(lapply(X, FUN))
  cl <- start_cluster(min(cores, length(X)))
  on.exit(parallel::stopCluster(cl))
  parallel::parLapplyLB(cl, X, FUN, chunk.size = 1)
}

theme_set(theme_bw(base_size = 11))
