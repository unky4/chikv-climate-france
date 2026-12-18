# =============================================================================
# data-raw/download_data.R -- rebuilds the four input tables in data/ from their
#                             public sources
#
# Usage (from the repository root):
#     Rscript data-raw/download_data.R            # build only the files missing from data/
#     Rscript data-raw/download_data.R --force    # rebuild all four files
#     Rscript data-raw/download_data.R --out DIR  # write to DIR instead of data/
#
# run_pipeline.R calls ensure_data() automatically when a file is missing.
# Dependencies: base R and jsonlite.
#
# Sources (details, licences and attribution in data/README.md):
#   climate_daily_real_2010_2026.csv   Open-Meteo historical weather API (ERA5), 0.5-degree
#                                      land grid over mainland France and Corsica,
#                                      cos(latitude)-weighted national daily means,
#                                      2010-01-01..2026-11-05; 2026-11-06..2026-12-30 filled
#                                      with the 2010-2025 day-of-year climatology (flagged)
#   cases_annual_france_2010_2026.csv  ECDC Surveillance Atlas (2010-2024), Sante publique
#                                      France 2025 bulletin (2025), ECDC seasonal surveillance
#                                      clusters (2026 locally acquired)
#   cases_weekly_france_2010_2026.csv  ECDC Atlas monthly travel-associated cases spread
#                                      uniformly within each month; locally acquired cases
#                                      spread over ECDC cluster onset windows (2025-2026)
#                                      or published outbreak windows (2010, 2014, 2017, 2024)
#   imports_2025_profile.csv           Odisse (Sante publique France) monthly notifiable-
#                                      disease counts, mainland departments, 2025
#
# ECDC no longer serves the 2025 seasonal cluster table, so the France rows of the
# 2025 and 2026 tables are kept in data-raw/ecdc_clusters_france_2025_2026.csv.
#
# Each builder reproduces the committed file byte for byte when it is given the
# same source data and labels (see the *_label arguments). Re-downloads can
# differ where a source has since been revised.
# =============================================================================

DL_RAW_DIR <- local({
  f <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (exists("ROOT")) file.path(ROOT, "data-raw")
  else if (length(f) == 1L && basename(f) == "download_data.R") dirname(normalizePath(f, winslash = "/"))
  else "data-raw"
})
DL_UA <- "chikvfrance-pipeline (R)"
DL_SIM_END <- as.Date("2026-12-30")
DL_CLIMATE_END <- as.Date("2026-11-05")            # last day of the ERA5 series used in the analysis
DL_SPF_2025 <- c(total = 3207L, imported = 2398L, local = 809L)   # SpF 2025 annual bulletin

# ---- helpers ----------------------------------------------------------------------
#' Shortest round-trip representation of doubles, as Python's repr() (and pandas'
#' to_csv) writes them: "44.0", "0.226", "2.1391875000000002"; NA -> "".
py_float <- function(x) {
  out <- rep("", length(x)); ok <- !is.na(x)
  for (i in which(ok)) {
    v <- x[i]
    if (v == 0) { out[i] <- if (1 / v < 0) "-0.0" else "0.0"; next }
    for (d in 1:17) if (as.numeric(sprintf("%.*e", d - 1L, v)) == v) break
    e <- as.integer(sub(".*e", "", sprintf("%.*e", d - 1L, v)))
    s <- if (e < -4 || e >= 16) {
      m <- sub("e.*", "", sprintf("%.*e", d - 1L, v)); m <- sub("\\.?0+$", "", m)
      if (!grepl("\\.", m)) m <- paste0(m, ".0")
      sprintf("%se%s%02d", m, if (e < 0) "-" else "+", abs(e))
    } else sprintf("%.*f", max(0L, d - 1L - e), v)
    if (!grepl("[.e]", s)) s <- paste0(s, ".0")
    out[i] <- s
  }
  out
}

#' numpy.round(x, 3): scale, round half to even, unscale
np_round3 <- function(x) round(x * 1000) / 1000

#' CSV writer matching Python's csv/pandas defaults: minimal quoting, CRLF line ends
write_csv_py <- function(df, file, encoding = "UTF-8") {
  q <- function(s) ifelse(is.na(s), "", ifelse(grepl("[\",\r\n]", s), paste0("\"", gsub("\"", "\"\"", s), "\""), s))
  lines <- c(paste(q(names(df)), collapse = ","),
             do.call(paste, c(lapply(df, function(col) q(as.character(col))), sep = ",")))
  con <- file(file, open = "wb")
  on.exit(close(con))
  txt <- paste0(paste(lines, collapse = "\r\n"), "\r\n")
  writeBin(if (toupper(encoding) == "UTF-8") charToRaw(enc2utf8(txt)) else iconv(txt, "UTF-8", encoding, toRaw = TRUE)[[1]], con)
  invisible(file)
}

#' GET a JSON document, retrying on HTTP 429 / server / network errors.
#' Returns the parsed document, or the response text with as_text = TRUE.
get_json <- function(base, query = list(), tries = 6, wait = 60, as_text = FALSE) {
  enc <- vapply(query, function(v) utils::URLencode(as.character(v), reserved = TRUE), "")
  url <- if (length(query)) paste0(base, "?", paste(names(query), enc, sep = "=", collapse = "&")) else base
  for (k in seq_len(tries)) {
    res <- tryCatch({
      con <- url(url, headers = c(`User-Agent` = DL_UA), method = "libcurl")
      txt <- tryCatch(paste(readLines(con, warn = FALSE, encoding = "UTF-8"), collapse = "\n"), finally = close(con))
      if (as_text) { jsonlite::validate(txt) || stop("response is not JSON"); txt }
      else jsonlite::fromJSON(txt, simplifyVector = FALSE)
    }, error = function(e) e)
    if (!inherits(res, "error")) return(res)
    if (k < tries) {
      message(sprintf("    request failed (%s); retrying in %d s", conditionMessage(res), wait * k))
      Sys.sleep(wait * k)
    }
  }
  stop("download failed after ", tries, " attempts: ", url, "\n  ", conditionMessage(res))
}

week_of <- function(d) pmin(52L, as.integer(d - as.Date(sprintf("%s-01-01", format(d, "%Y")))) %/% 7L + 1L)

# ---- 1. ECDC Surveillance Atlas -----------------------------------------------------
ATLAS_BASE <- "https://atlas.ecdc.europa.eu/public/AtlasService/rest/"
ATLAS_POPULATIONS <- c("All cases", "Locally acquired cases", "Travel-associated cases")

#' Yearly and monthly reported chikungunya cases, France, three populations.
#' Returns population, unit, geo, time, cases (as the Atlas export).
fetch_atlas_fr <- function() {
  message("  ECDC Surveillance Atlas (chikungunya, France) ...")
  rows <- list()
  for (pop in ATLAS_POPULATIONS) {
    m <- get_json(paste0(ATLAS_BASE, "GetIndicatorMeasuresForHealthTopicDatasetAndPopulation"),
                  list(datasetId = 27, healthtopicId = 11, measurePopulation = pop))
    ids <- Filter(function(x) grepl("\\.COUNT$", x$Code), m$Measures)
    if (!length(ids)) stop("no 'Reported cases' measure for population ", pop)
    for (unit in c("Y", "M")) {
      r <- get_json(paste0(ATLAS_BASE, "GetMeasureResultsForTimeUnitAndGeoRegion"),
                    list(measureId = ids[[1]]$Id, timeUnit = unit, geoCode = "FR"))
      mr <- r$MeasureResults
      if (length(mr)) rows[[length(rows) + 1L]] <- data.frame(
        population = pop, unit = unit, geo = "FR",
        time = vapply(mr, function(x) as.character(x$TimeCode), ""),
        cases = vapply(mr, function(x) if (is.null(x$YValue)) NA_real_ else as.numeric(x$YValue), 0),
        stringsAsFactors = FALSE)
      Sys.sleep(0.3)
    }
  }
  do.call(rbind, rows)
}

read_clusters <- function(file = file.path(DL_RAW_DIR, "ecdc_clusters_france_2025_2026.csv")) {
  x <- utils::read.csv(file, stringsAsFactors = FALSE, encoding = "UTF-8")
  x$DateOfOnsetFirst <- as.Date(x$DateOfOnsetFirst); x$DateOfOnsetLast <- as.Date(x$DateOfOnsetLast)
  x
}

atlas_value <- function(atlas, pop, unit, time) {
  v <- atlas$cases[atlas$population == pop & atlas$unit == unit & atlas$geo == "FR" & atlas$time == time]
  if (length(v) != 1L || is.na(v)) { if (unit == "Y") warning("Atlas: no ", pop, " value for ", time, "; using 0"); return(0) }
  v
}

build_cases_annual <- function(atlas, clusters, file, atlas_label = format(Sys.Date())) {
  yrs <- 2010:2024
  tot <- vapply(yrs, function(y) atlas_value(atlas, "All cases", "Y", as.character(y)), 0)
  imp <- vapply(yrs, function(y) atlas_value(atlas, "Travel-associated cases", "Y", as.character(y)), 0)
  loc <- vapply(yrs, function(y) atlas_value(atlas, "Locally acquired cases", "Y", as.character(y)), 0)
  ecdc25 <- sum(clusters$NCases[clusters$season == 2025]); ecdc26 <- sum(clusters$NCases[clusters$season == 2026])
  out <- data.frame(
    year = c(yrs, 2025L, 2026L),
    total_reported = py_float(c(tot, DL_SPF_2025[["total"]], NA)),
    imported = py_float(c(imp, DL_SPF_2025[["imported"]], NA)),
    locally_acquired = as.character(as.integer(c(loc, DL_SPF_2025[["local"]], ecdc26))),
    source = c(rep(sprintf("ECDC Surveillance Atlas (API export %s)", atlas_label), length(yrs)),
               sprintf("Sante publique France 2025 bulletin (imported %d, local %d); ECDC seasonal surveillance final 2025 (local %d)",
                       DL_SPF_2025[["imported"]], DL_SPF_2025[["local"]], as.integer(ecdc25)),
               "ECDC seasonal surveillance 2026 case_summary.csv (local, YTD); imported 2026 not yet published"),
    stringsAsFactors = FALSE)
  write_csv_py(out, file)
}

build_cases_weekly <- function(atlas, clusters, file) {
  years <- 2010:2026
  wk <- data.frame(year = rep(years, each = 52), week = rep(1:52, length(years)))
  key <- function(d) (as.integer(format(d, "%Y")) - 2010L) * 52L + week_of(d)
  imp <- numeric(nrow(wk)); loc <- numeric(nrow(wk))
  # imported: monthly Atlas travel-associated counts 2010-2024, uniform daily rate within month
  mon <- atlas[atlas$population == "Travel-associated cases" & atlas$unit == "M" & !is.na(atlas$cases) &
                 substr(atlas$time, 1, 4) %in% as.character(2010:2024), ]
  mon <- mon[order(mon$time), ]
  for (i in seq_len(nrow(mon))) {
    d0 <- as.Date(paste0(mon$time[i], "-01")); d1 <- seq(d0, by = "month", length.out = 2)[2]
    days <- seq(d0, d1 - 1, by = "day"); daily <- mon$cases[i] / length(days)
    for (d in as.list(days)) { k <- key(d); imp[k] <- imp[k] + daily }
  }
  # locally acquired: cluster onset windows (2025, 2026), then published outbreak windows
  spread <- function(n, d0, d1) {
    days <- seq(d0, d1, by = "day")
    for (d in as.list(days)) { k <- key(d); loc[k] <<- loc[k] + n / length(days) }
  }
  local_basis <- rep("", nrow(wk))
  for (s in c(2025L, 2026L)) {
    cl <- clusters[clusters$season == s, ]
    for (i in seq_len(nrow(cl))) spread(cl$NCases[i], cl$DateOfOnsetFirst[i], cl$DateOfOnsetLast[i])
    local_basis[wk$year == s] <- sprintf("ECDC %d clusters, spread over onset windows", s)
  }
  older <- data.frame(year = c(2010L, 2014L, 2017L, 2024L), cases = c(2, 12, 17, 1),
                      start = as.Date(c("2010-09-01", "2014-09-01", "2017-07-15", "2024-07-01")),
                      end = as.Date(c("2010-09-30", "2014-10-31", "2017-09-15", "2024-07-31")))
  for (i in seq_len(nrow(older))) {
    spread(older$cases[i], older$start[i], older$end[i])
    local_basis[wk$year == older$year[i]] <- "ECDC historical table window, uniform spread (approximate)"
  }
  local_basis[local_basis == ""] <- "no autochthonous transmission reported (ECDC)"
  imp[wk$year >= 2025] <- NA
  out <- data.frame(year = wk$year, week = wk$week, imported = py_float(np_round3(imp)),
                    locally_acquired = py_float(np_round3(loc)),
                    imported_basis = ifelse(wk$year <= 2024, "ECDC Atlas monthly, spread uniformly within month",
                                            "NOT AVAILABLE yet (SpF bulletin pending)"),
                    local_basis = local_basis, stringsAsFactors = FALSE)
  write_csv_py(out, file)
}

# ---- 2. Odisse (Sante publique France): 2025 monthly imported cases ------------------
ODISSE_DATASET <- "https://odisse.santepubliquefrance.fr/api/explore/v2.1/catalog/datasets/arboviroses-donnees-declaration-obligatoire"

fetch_odisse_2025 <- function() {
  message("  Odisse (Sante publique France), 2025 monthly imported cases ...")
  where <- paste('arbo = "Chikungunya" and mois >= "2025-01" and mois < "2026-01" and',
                 paste(sprintf('dep != "%d"', 971:976), collapse = " and "))
  r <- get_json(paste0(ODISSE_DATASET, "/records"),
                list(select = "mois, surveillance, sum(nbcas_imp) as imp, sum(nbcas_autoch) as auto",
                     where = where, group_by = "mois, surveillance", order_by = "mois", limit = "100"))
  meta <- tryCatch(get_json(ODISSE_DATASET), error = function(e) NULL)
  modified <- tryCatch(meta$metas$default$modified, error = function(e) NULL)
  list(rows = data.frame(mois = vapply(r$results, function(x) substr(x$mois, 1, 7), ""),
                         surveillance = vapply(r$results, function(x) x$surveillance, ""),
                         imp = vapply(r$results, function(x) as.numeric(x$imp), 0), stringsAsFactors = FALSE),
       updated = if (!is.null(modified)) substr(modified, 1, 7) else format(Sys.Date(), "%Y-%m"))
}

build_imports_2025 <- function(od, file, updated_label = od$updated) {
  x <- od$rows
  if (nrow(x) != 12L) stop("Odisse: expected 12 monthly rows for 2025, got ", nrow(x))
  start <- as.Date(paste0(x$mois, "-01")); end <- vapply(start, function(d) format(seq(d, by = "month", length.out = 2)[2] - 1), "")
  out <- data.frame(period_start = format(start), period_end = end, imported = as.character(as.integer(x$imp)),
                    source = sprintf("Odisse (Sante publique France), dataset arboviroses-donnees-declaration-obligatoire, updated %s", updated_label),
                    date_definition = "month of case record (mois); exact date definition per Odisse documentation",
                    basis = "monthly sums over mainland departments (01-95 incl 2A/2B; overseas 971-976 excluded)",
                    surveillance_period = x$surveillance, stringsAsFactors = FALSE)
  write_csv_py(out, file, encoding = "latin1")
}

# ---- 3. Open-Meteo historical weather API (ERA5) ----------------------------------------
OM_PERIODS <- list(c("2010-01-01", "2013-12-31"), c("2014-01-01", "2017-12-31"),
                   c("2018-01-01", "2021-12-31"), c("2022-01-01", format(DL_CLIMATE_END)))
OM_MAINLAND <- matrix(c(
  -1.74, 49.38, -1.2, 49.4, 0.2, 49.4, 1.2, 49.9, 1.6, 50.9, 2.5, 51.05, 3.4, 50.7, 4.2, 50.15, 4.8, 49.95,
  5.5, 49.7, 6.15, 49.45, 6.5, 49.5, 7.1, 49.1, 7.6, 48.95, 8.23, 48.95, 8.23, 48.2, 7.85, 47.85, 7.6, 47.6,
  6.95, 47.5, 6.85, 47.1, 6.8, 46.45, 6.3, 46.2, 5.95, 46.15, 5.9, 45.85, 6.65, 45.85, 7.0, 45.55, 6.85, 45.0,
  7.2, 44.6, 7.55, 44.15, 7.5, 43.85, 6.95, 43.55, 6.25, 43.35, 5.65, 43.25, 5.15, 43.2, 4.6, 43.4, 4.15, 43.5,
  3.7, 43.4, 3.2, 43.25, 3.05, 42.9, 3.05, 42.45, 2.6, 42.4, 2.1, 42.45, 1.4, 42.6, 0.6, 42.85, -0.3, 43.1,
  -1.3, 43.4, -1.8, 43.9, -1.55, 44.3, -1.1, 44.5, -1.15, 45.3, -1.25, 45.9, -1.05, 46.3, -1.9, 46.5,
  -2.25, 47.05, -2.1, 47.2, -2.9, 47.6, -3.4, 47.7, -4.35, 47.8, -4.75, 48.15, -4.55, 48.4, -3.9, 48.6,
  -3.0, 48.85, -1.9, 48.65, -1.6, 48.65, -1.0, 48.8, -1.6, 49.2), ncol = 2, byrow = TRUE)
OM_CORSICA <- matrix(c(8.55, 43.02, 9.55, 42.95, 9.5, 41.38, 8.6, 41.38, 8.55, 42.2), ncol = 2, byrow = TRUE)

#' Crossing-number point-in-polygon test, as matplotlib.path.Path.contains_points
point_in_poly <- function(px, py, poly) {
  n <- nrow(poly); inside <- logical(length(px))
  for (p in seq_along(px)) {
    tx <- px[p]; ty <- py[p]; flag <- FALSE
    x0 <- poly[n, 1]; y0 <- poly[n, 2]; yflag0 <- y0 >= ty
    for (i in seq_len(n)) {
      x1 <- poly[i, 1]; y1 <- poly[i, 2]; yflag1 <- y1 >= ty
      if (yflag0 != yflag1 && ((y1 - ty) * (x0 - x1) >= (x1 - tx) * (y0 - y1)) == yflag1) flag <- !flag
      x0 <- x1; y0 <- y1; yflag0 <- yflag1
    }
    inside[p] <- flag
  }
  inside
}

#' 0.5-degree land points of mainland France and Corsica (row-major: latitude, then longitude)
om_grid <- function() {
  lats <- seq(41.25, 51.25, by = 0.5); lons <- seq(-5.25, 9.75, by = 0.5)
  g <- expand.grid(lon = lons, lat = lats)                 # lon varies fastest, as numpy meshgrid().ravel()
  keep <- point_in_poly(g$lon, g$lat, OM_MAINLAND) | point_in_poly(g$lon, g$lat, OM_CORSICA)
  g[keep, c("lat", "lon")]
}

#' Download (or read from cache_dir) the 12 Open-Meteo requests: chunks of 100 grid points x 4 periods
fetch_openmeteo <- function(cache_dir = file.path(DL_RAW_DIR, "cache_openmeteo")) {
  dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
  g <- om_grid(); chunks <- split(seq_len(nrow(g)), (seq_len(nrow(g)) - 1L) %/% 100L)
  message(sprintf("  Open-Meteo (ERA5): %d grid points, %d requests ...", nrow(g), length(chunks) * length(OM_PERIODS)))
  files <- list()
  for (ci in seq_along(chunks)) for (pj in seq_along(OM_PERIODS)) {
    f <- file.path(cache_dir, sprintf("chunk_%03d_%d.json", ci - 1L, pj - 1L))
    if (!file.exists(f)) {
      pts <- g[chunks[[ci]], ]
      q <- list(latitude = paste(pts$lat, collapse = ","), longitude = paste(pts$lon, collapse = ","),
                start_date = OM_PERIODS[[pj]][1], end_date = OM_PERIODS[[pj]][2],
                daily = "temperature_2m_mean,relative_humidity_2m_mean,precipitation_sum",
                models = "era5", timezone = "Europe/Paris")
      message(sprintf("    request %d/%d", (ci - 1L) * length(OM_PERIODS) + pj, length(chunks) * length(OM_PERIODS)))
      txt <- get_json("https://archive-api.open-meteo.com/v1/archive", q, tries = 8, wait = 120, as_text = TRUE)
      d <- jsonlite::fromJSON(txt, simplifyVector = FALSE)
      if (is.list(d) && isTRUE(d$error)) stop("Open-Meteo: ", d$reason)
      writeLines(txt, f, useBytes = TRUE)
    }
    files[[sprintf("%d_%d", ci, pj)]] <- f
  }
  list(grid = g, chunks = chunks, files = files)
}

#' cos(latitude)-weighted national daily means. Contributions are accumulated
#' point by point in the request order, so the floating-point sums are formed in
#' the same order as in the original aggregation.
aggregate_openmeteo <- function(om) {
  dates <- format(seq(as.Date("2010-01-01"), DL_CLIMATE_END, by = "day"))
  acc <- matrix(0, length(dates), 4)
  num <- function(v) vapply(v, function(z) if (is.null(z)) NA_real_ else as.numeric(z), 0)
  for (ci in seq_along(om$chunks)) {
    pts <- om$grid[om$chunks[[ci]], ]
    for (pj in seq_along(OM_PERIODS)) {
      d <- jsonlite::fromJSON(om$files[[sprintf("%d_%d", ci, pj)]], simplifyVector = FALSE)
      if (!is.null(d$daily)) d <- list(d)
      stopifnot(length(d) == nrow(pts))
      for (j in seq_along(d)) {
        w <- cos(pts$lat[j] * (pi / 180))
        dd <- d[[j]]$daily
        t <- num(dd$temperature_2m_mean); h <- num(dd$relative_humidity_2m_mean); p <- num(dd$precipitation_sum)
        ok <- !is.na(t) & !is.na(h) & !is.na(p)
        k <- match(unlist(dd$time)[ok], dates)
        if (anyNA(k)) stop("Open-Meteo: unexpected dates in ", om$files[[sprintf("%d_%d", ci, pj)]])
        acc[k, 1] <- acc[k, 1] + t[ok] * w; acc[k, 2] <- acc[k, 2] + h[ok] * w
        acc[k, 3] <- acc[k, 3] + p[ok] * w; acc[k, 4] <- acc[k, 4] + w
      }
    }
  }
  keep <- acc[, 4] > 0
  data.frame(date = dates[keep], temp_c = as.numeric(sprintf("%.3f", acc[keep, 1] / acc[keep, 4])),
             rh_pct = as.numeric(sprintf("%.3f", acc[keep, 2] / acc[keep, 4])),
             precip_mm = as.numeric(sprintf("%.3f", acc[keep, 3] / acc[keep, 4])), stringsAsFactors = FALSE)
}

#' Daily table to the simulation horizon: tail filled with the 2010-2025 day-of-year means
build_climate_daily <- function(daily, file) {
  daily$date <- as.Date(daily$date)
  daily <- daily[daily$date <= DL_CLIMATE_END, ]
  if (anyNA(daily) || max(daily$date) != DL_CLIMATE_END) stop("climate series incomplete (ends ", max(daily$date), ")")
  cal <- daily[as.integer(format(daily$date, "%Y")) <= 2025, ]
  doy <- as.integer(format(cal$date, "%j"))
  tail_dates <- seq(DL_CLIMATE_END + 1, DL_SIM_END, by = "day")
  tdoy <- as.integer(format(tail_dates, "%j")); tdoy[tdoy == 366L] <- 365L
  # Kahan-compensated double-precision sums, as pandas' groupby mean (not R's extended-precision mean())
  kahan_mean <- function(v) {
    s <- 0; comp <- 0
    for (x in v) { y <- x - comp; t <- s + y; comp <- (t - s) - y; s <- t }
    s / length(v)
  }
  clim <- function(col) vapply(tdoy, function(k) kahan_mean(cal[[col]][doy == k]), 0)
  full <- data.frame(date = c(format(daily$date), format(tail_dates)),
                     temp_c = c(daily$temp_c, clim("temp_c")), rh_pct = c(daily$rh_pct, clim("rh_pct")),
                     precip_mm = c(daily$precip_mm, clim("precip_mm")),
                     tail = c(rep(FALSE, nrow(daily)), rep(TRUE, length(tail_dates))))
  out <- data.frame(date = full$date, temp_c = py_float(full$temp_c), rh_pct = py_float(full$rh_pct),
                    precip_mm = py_float(full$precip_mm), precip_synthetic = "False",
                    temp_rh_source = "Open-Meteo archive (ERA5/ERA5-Land), daily; tail 2026-11-06+ = 2010-2025 doy climatology",
                    era5_tail_fill = ifelse(full$tail, "True", "False"), stringsAsFactors = FALSE)
  write_csv_py(out, file)
}

# ---- driver ------------------------------------------------------------------------------
DL_FILES <- c(climate = "climate_daily_real_2010_2026.csv", annual = "cases_annual_france_2010_2026.csv",
              weekly = "cases_weekly_france_2010_2026.csv", imports = "imports_2025_profile.csv")

#' Build every input table missing from data_dir (all of them with force = TRUE)
ensure_data <- function(data_dir, force = FALSE) {
  if (!requireNamespace("jsonlite", quietly = TRUE)) stop("package 'jsonlite' is needed to download the input data")
  dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)
  need <- force | !file.exists(file.path(data_dir, DL_FILES))
  names(need) <- names(DL_FILES)
  if (!any(need)) { message("all input data present in ", data_dir); return(invisible(character(0))) }
  message("building input data in ", data_dir, ": ", paste(DL_FILES[need], collapse = ", "))
  if (need[["annual"]] || need[["weekly"]]) {
    atlas <- fetch_atlas_fr(); clusters <- read_clusters()
    if (need[["annual"]]) build_cases_annual(atlas, clusters, file.path(data_dir, DL_FILES[["annual"]]))
    if (need[["weekly"]]) build_cases_weekly(atlas, clusters, file.path(data_dir, DL_FILES[["weekly"]]))
  }
  if (need[["imports"]]) build_imports_2025(fetch_odisse_2025(), file.path(data_dir, DL_FILES[["imports"]]))
  if (need[["climate"]]) build_climate_daily(aggregate_openmeteo(fetch_openmeteo()), file.path(data_dir, DL_FILES[["climate"]]))
  message("done: ", paste(DL_FILES[need], collapse = ", "))
  invisible(file.path(data_dir, DL_FILES[need]))
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  out <- if ("--out" %in% args) args[which(args == "--out") + 1L] else
    file.path(dirname(DL_RAW_DIR), "data")
  ensure_data(out, force = "--force" %in% args)
}
