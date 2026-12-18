# =============================================================================
# 01_data.R -- load the analysis datasets (data/ or CHIKV_DATA_DIR)
#
#  * climate is DAILY national (mainland France) ERA5 via Open-Meteo
#  * cases carry the imported / locally-acquired split (ECDC Surveillance Atlas,
#    Sante publique France, ECDC seasonal surveillance)
#  * 2025 imported cases: documented temporal profile (Odisse monthly records,
#    mainland France) used for TIMING, rescaled to the SpF bulletin annual total
#    (2398) for VOLUME. The historical-average profile is retained as a
#    sensitivity variant (attr "imp_2025_histavg").
#  * 2026 imported: not yet published. 2026 is simulated only to complete the
#    simulation horizon (median 2015-2024 annual total, mean seasonal shape) and
#    is never used in calibration or in any retrospective summary.
#
# How the four input files were obtained: data-raw/download_data.R.
# =============================================================================

# ---- 1. Daily climate --------------------------------------------------------
load_climate_daily <- function(path = file.path(DATA_DIR, "climate_daily_real_2010_2026.csv")) {
  raw <- readr::read_csv(path, show_col_types = FALSE)
  tibble::tibble(
    date   = as.Date(raw$date),
    year   = lubridate::year(as.Date(raw$date)),
    doy    = lubridate::yday(as.Date(raw$date)),
    Tc     = raw$temp_c,
    Hc     = raw$rh_pct,
    precip = raw$precip_mm,
    tail_fill = if ("era5_tail_fill" %in% names(raw)) raw$era5_tail_fill else FALSE
  )
}

# ---- 2. Case data -------------------------------------------------------------
load_cases_annual <- function(path = file.path(DATA_DIR, "cases_annual_france_2010_2026.csv")) {
  readr::read_csv(path, show_col_types = FALSE)
}

load_cases_weekly <- function(path = file.path(DATA_DIR, "cases_weekly_france_2010_2026.csv")) {
  readr::read_csv(path, show_col_types = FALSE)
}

# ---- 3. Importation forcing table --------------------------------------------
#' Complete (year, week) table of REPORTED imported cases, 2010-2026.
#' 2010-2024: observed (ECDC Atlas monthly, uniformly spread within month).
#' 2025:      annual total observed (2398, SpF bulletin); temporal profile from
#'            the documented Odisse monthly series, distributed uniformly over
#'            calendar days and rescaled to 2398. The exact daily profile drives
#'            the model (attr "daily_2025"); weekly rows are a rendering.
#' 2026:      simulation horizon only (median 2015-2024 total x mean shape).
build_import_weekly <- function(wk, annual,
                                profile_2025_path = file.path(DATA_DIR, "imports_2025_profile.csv")) {
  cal <- wk |> dplyr::filter(year <= 2024)
  shp <- cal |>
    dplyr::group_by(year) |>
    dplyr::mutate(share = imported / sum(imported)) |>
    dplyr::group_by(week) |>
    dplyr::summarise(share = mean(share), .groups = "drop")
  shp$share <- shp$share / sum(shp$share)

  tot2025 <- annual$imported[annual$year == 2025]
  tot2026 <- stats::median(annual$imported[annual$year %in% 2015:2024])

  if (!file.exists(profile_2025_path))
    stop("Required 2025 importation profile missing: ", profile_2025_path,
         "\nRefusing to silently substitute the historical-average assumption.")
  prof25 <- readr::read_csv(profile_2025_path, show_col_types = FALSE)
  stopifnot("2025 profile: expected 12 monthly rows" = nrow(prof25) == 12L)
  days25 <- purrr::map_dfr(seq_len(nrow(prof25)), function(i) {
    d0 <- as.Date(prof25$period_start[i]); d1 <- as.Date(prof25$period_end[i])
    nd <- as.integer(d1 - d0) + 1L
    tibble::tibble(date = seq(d0, d1, by = "day"), imported = prof25$imported[i] / nd)
  })
  stopifnot("2025 profile: must cover 2025-01-01..2025-12-31 without gaps" =
              nrow(days25) == 365L && min(days25$date) == as.Date("2025-01-01") &&
              max(days25$date) == as.Date("2025-12-31"))
  scale25 <- tot2025 / sum(days25$imported)
  days25$imported <- days25$imported * scale25
  chk <- days25 |>
    dplyr::mutate(month = format(date, "%Y-%m")) |>
    dplyr::group_by(month) |> dplyr::summarise(got = sum(imported), .groups = "drop")
  want <- stats::setNames(prof25$imported * scale25, format(as.Date(prof25$period_start), "%Y-%m"))
  stopifnot("2025 daily profile does not reproduce the monthly source profile" =
              all(abs(chk$got - unname(want[chk$month])) < 1e-6))
  stopifnot("2025 daily importation must sum to the bulletin annual total" =
              abs(sum(days25$imported) - tot2025) < 1e-6)

  wk25 <- days25 |>
    dplyr::mutate(doy = lubridate::yday(date), week = pmin(52L, (doy - 1L) %/% 7L + 1L)) |>
    dplyr::group_by(week) |>
    dplyr::summarise(imported = sum(imported), .groups = "drop") |>
    dplyr::mutate(year = 2025L, .before = 1)

  est26 <- tidyr::expand_grid(year = 2026L, week = 1:52L) |>
    dplyr::left_join(shp, by = "week") |>
    dplyr::mutate(imported = tot2026 * share) |>
    dplyr::select(year, week, imported)

  out <- wk |> dplyr::select(year, week, imported, locally_acquired, local_basis)
  out <- out |>
    dplyr::rows_update(wk25, by = c("year", "week"), unmatched = "ignore") |>
    dplyr::rows_update(est26, by = c("year", "week"), unmatched = "ignore") |>
    dplyr::mutate(imported_flag = dplyr::case_when(
      year <= 2024 ~ "observed (ECDC Atlas)",
      year == 2025 ~ "annual total observed (SpF bulletin); monthly timing Odisse; daily profile in model",
      TRUE         ~ sprintf("simulation horizon only: median 2015-2024 total (%.1f) x mean shape", tot2026)))
  attr(out, "total_2026_scenario") <- tot2026
  attr(out, "daily_2025") <- days25

  hist25 <- tidyr::expand_grid(year = 2025L, week = 1:52L) |>
    dplyr::left_join(shp, by = "week") |>
    dplyr::mutate(imported = tot2025 * share) |>
    dplyr::select(year, week, imported)
  imp_histavg <- out |>
    dplyr::rows_update(hist25, by = c("year", "week"), unmatched = "ignore") |>
    dplyr::mutate(imported_flag = dplyr::if_else(
      year == 2025L,
      "sensitivity: historical-average 2025 profile (mean 2010-2024 shape x 2398)",
      imported_flag))
  attr(imp_histavg, "total_2026_scenario") <- tot2026
  attr(imp_histavg, "daily_2025") <- NULL
  attr(out, "imp_2025_histavg") <- imp_histavg
  out
}

# ---- 4. Everything in one list ------------------------------------------------
load_all_data <- function() {
  clim   <- load_climate_daily()
  annual <- load_cases_annual()
  wk     <- load_cases_weekly()
  imp    <- build_import_weekly(wk, annual)

  yrs_fit <- YEARS_FIT
  L_obs <- stats::setNames(annual$locally_acquired[annual$year %in% yrs_fit], annual$year[annual$year %in% yrs_fit])
  I_obs <- stats::setNames(annual$imported[annual$year %in% yrs_fit],         annual$year[annual$year %in% yrs_fit])
  stopifnot(!anyNA(L_obs), !anyNA(I_obs), length(L_obs) == length(YEARS_FIT),
            identical(names(L_obs), as.character(YEARS_FIT)))
  wk_local <- wk |> dplyr::select(year, week, locally_acquired)
  list(clim = clim, annual = annual, wk = wk, imp = imp,
       L_obs = L_obs, I_obs = I_obs, wk_local = wk_local)
}

# ---- 5. Quality-control notes --------------------------------------------------
data_quality <- function(D) {
  clim <- D$clim; annual <- D$annual
  notes <- list()
  add <- function(item, status, detail) notes[[length(notes) + 1]] <<- tibble::tibble(item = item, status = status, detail = detail)
  add("Climate: rows", "OK", sprintf("%d daily records, %s to %s", nrow(clim), min(clim$date), max(clim$date)))
  add("Climate: provenance", "OK",
      "Open-Meteo archive (ERA5/ERA5-Land) daily 2 m temperature, RH and precipitation, France mainland, 2010-01-01 to 2026-11-05. 2026-11-06 to 2026-12-30 = 2010-2025 day-of-year climatology (off-season tail, flagged; never used in trends or summaries).")
  add("Cases: annual totals", "OK",
      sprintf("2010-2024 ECDC Surveillance Atlas; 2025 = %d imported (SpF bulletin) + %d local (SpF; ECDC vintage 788).",
              annual$imported[annual$year == 2025], annual$locally_acquired[annual$year == 2025]))
  add("Cases: mainland France only", "OK", "Overseas territories excluded.")
  add("Importation 2025: profile", "OK",
      "Odisse monthly records (mainland departments; sum 2383) rescaled to the SpF bulletin annual total (2398): Odisse for timing, bulletin for volume.")
  add("Importation 2025: definition discrepancy", "WARN",
      "Odisse 2025 totals differ slightly from the bulletin (imported 2383 vs 2398; local 790 vs 809). Unresolved; bulletin annual totals are kept for calibration.")
  add("Importation 2025: sensitivity", "OK", "Historical-average 2025 profile retained as a structural sensitivity variant.")
  add("2026", "INFO", "Simulated only to complete the simulation horizon; excluded from calibration, trends, common profiles and every retrospective summary.")
  dplyr::bind_rows(notes)
}
