# =============================================================================
# 03_model.R  --  non-autonomous SEIR (humans) - SEI (Aedes albopictus) model
#
#  Vector (per human, driven by DAILY temperature T(t), humidity H(t), photoperiod)
#     dA/dt  = phi(t) M + nu(t) K(t) - [ delta(t) + mu_A(t) (1 + A/K(t)) ] A
#     dM/dt  = delta(t) A - mu_M(t) M                       (M = S_v + E_v + I_v)
#     dE_v/dt = a cv I_h/N S_v - (sigma_v + mu_M) E_v ;  dI_v/dt = sigma_v E_v - mu_M I_v
#  Humans (fractions of the population)
#     dS/dt = -a b_h I_v S - iota(t) ;   dE/dt = a b_h I_v S - sigma_h E
#     dI/dt = sigma_h E - gamma_h I + iota(t) ;   dR/dt = gamma_h I
#
#  The climate forcing is DAILY (national ERA5 means) and the importation
#  forcing iota(t) is DATA-DRIVEN (observed imported cases), not a parametric
#  season.
# =============================================================================

# ---- 1. Daily forcing ---------------------------------------------------------
#' The daily climate table is used as is. 2009 is a spin-up year (copy of 2010) so
#' that the mosquito population is at its seasonal attractor on 1 Jan 2010.
daily_forcing <- function(clim_daily, P, modify = NULL, end = SIM_END) {
  origin <- as.Date("2009-01-01")
  first_year <- min(clim_daily$year)
  spin <- clim_daily |> dplyr::filter(year == first_year)
  spin$date <- spin$date - 365L                            # 2009 and 2010 both have 365 days
  spin$year <- spin$year - 1L
  spin$doy  <- lubridate::yday(spin$date)
  cl <- dplyr::bind_rows(spin, clim_daily) |> dplyr::arrange(date)
  days <- seq(origin, end, by = "day")
  df <- tibble::tibble(
    date = days, t = as.numeric(days - origin),
    year = lubridate::year(days), doy = lubridate::yday(days)
  ) |>
    dplyr::left_join(cl |> dplyr::select(date, Tc, Hc, precip), by = "date")
  stopifnot("daily forcing: climate table does not cover the simulation window" = !anyNA(df$Tc))
  if (!is.null(modify)) df <- modify(df)
  tr <- thermal_traits(df$Tc + P$T_offset, df$Hc + P$H_offset, df$doy, P, precip = df$precip)
  list(df = df, tr = tr, P = P)
}

.interp_row <- function(tab, t) {          # linear interpolation of a daily table at time t
  n <- nrow(tab); k <- floor(t) + 1L; f <- t - floor(t)
  k2 <- if (k < n) k + 1L else n
  tab[k, ] + f * (tab[k2, ] - tab[k, ])
}

# ---- 2. Mosquito population (A, M) -------------------------------------------
simulate_vector <- function(fc, kappa, rtol = 1e-6) {
  tr <- fc$tr; n <- nrow(tr)
  rhs <- function(t, y, parms) {
    r <- .interp_row(tr, t)
    K <- kappa * r[10]
    A <- y[1]; M <- y[2]
    list(c(r[8] * M + r[9] * K - (r[6] + r[7] * (1 + A / K)) * A,
           r[6] * A - r[5] * M))
  }
  out <- deSolve::ode(y = c(A = 0.1 * kappa, M = 0), times = seq(0, n - 1), func = rhs,
                      parms = NULL, method = "lsoda", rtol = rtol, atol = 1e-10)
  tibble::tibble(t = out[, 1], A = out[, 2], M = out[, 3])
}

# ---- 3. Reproduction numbers ---------------------------------------------------
#' Frozen-time (instantaneous) reproduction number of the human-vector system
#' R(t)^2 = [a cv m / gamma_h] [sigma_v/(sigma_v+mu_M)] [a b_h / mu_M],  m = M/N
rt_frozen <- function(tr, m, P) {
  a <- tr[, "a"]; cv <- tr[, "cv"]; bh <- tr[, "bh"]; sv <- tr[, "sigv"]; mu <- tr[, "muM"]
  sqrt(pmax((a * cv * m / P$gamma_h) * (sv / (sv + mu)) * (a * bh / mu), 0))
}

# ---- 4. Importation forcing (DATA-DRIVEN) ----------------------------------------
#' Build a lookup: (year, week) -> imported REPORTED cases per day.
#' imp: tibble(year, week, imported) covering every simulated year (complete, no NA).
#' attr(imp, "daily_2025") (optional): tibble(date, imported) giving the exact DAILY
#' 2025 profile; it overrides the weekly rendering for 2025 so that monthly source
#' counts are never smeared across calendar-month boundaries by model weeks.
import_lookup <- function(imp, df) {
  days_per_week <- df |>
    dplyr::filter(year >= 2010) |>
    dplyr::mutate(week = week_index(doy)) |>
    dplyr::count(year, week, name = "ndays")
  wk <- imp |>
    dplyr::left_join(days_per_week, by = c("year", "week")) |>
    dplyr::mutate(key = year * 100L + week, per_day = imported / ndays)
  list(wk = wk, daily = attr(imp, "daily_2025"))
}

#' @param lk output of import_lookup()
#' @param scale_year named numeric: rescale the daily values of those years
#'        (e.g. unit-import runs: each year's total = 1 reported case).
#'        Normalisation is applied to the FINAL daily profile (weekly + daily
#'        override combined), so each scaled year sums exactly to the target.
#' @return imported INFECTIONS per day (persons), aligned with fc$df
import_daily <- function(fc, lk, P, scale_year = NULL) {
  df <- fc$df
  key <- df$year * 100L + week_index(df$doy)
  v <- lk$wk$per_day[match(key, lk$wk$key)]
  v[df$year < 2010] <- 0                                     # spin-up year: no importation
  if (!is.null(lk$daily)) {                                  # exact daily profile (2025)
    m <- match(df$date, lk$daily$date)
    has <- !is.na(m)
    v[has] <- lk$daily$imported[m[has]]
  }
  v[is.na(v)] <- 0
  if (!is.null(scale_year)) {
    yrs <- names(scale_year)
    for (y in yrs) {
      sel <- df$year == as.integer(y)
      cur <- sum(v[sel])
      if (cur > 0) v[sel] <- v[sel] / cur * unname(scale_year[y])
    }
  }
  v / P$p_report                                             # reported cases -> infections
}

# ---- 5. Hosts (SEIR) + infected vectors -----------------------------------------
# States are expressed per million humans (numerical scaling): Ev, Iv, e, i, r, Cloc, Cimp, Cexp
simulate_hosts <- function(fc, Mv, imp_persons, rtol = 1e-6) {
  P <- fc$P; tr <- fc$tr; n <- nrow(tr)
  U <- 1e6
  imp_u <- imp_persons / P$N_h * U                      # imported infections per million per day
  tab <- cbind(tr[, c("a", "cv", "bh", "sigv", "muM")], M = Mv, imp = imp_u)
  sg <- P$sigma_h; gm <- P$gamma_h
  rhs <- function(t, y, parms) {
    r <- .interp_row(tab, t)
    a <- r[1]; cv <- r[2]; bh <- r[3]; sv <- r[4]; mu <- r[5]; M <- r[6]; imp <- r[7]
    Ev <- y[1]; Iv <- y[2]; e <- y[3]; i <- y[4]
    s    <- 1 - (y[7] + y[8]) / U                        # susceptible fraction (lifelong immunity)
    Sv   <- max(M - (Ev + Iv) / U, 0)
    lamv <- a * cv * i
    lamh <- a * bh * Iv * s
    list(c(lamv * Sv - (sv + mu) * Ev,                   # Ev
           sv * Ev - mu * Iv,                            # Iv
           lamh - sg * e,                                # e   (exposed humans)
           sg * e - gm * i + imp,                        # i   (infectious humans)
           gm * i,                                       # r   (recovered humans)
           sg * e,                                       # Cloc: cumulative local onsets
           imp,                                          # Cimp: cumulative imported infections
           lamh))                                        # Cexp: cumulative local infections
  }
  y0 <- c(Ev = 0, Iv = 0, e = 0, i = 0, r = 0, Cloc = 0, Cimp = 0, Cexp = 0)
  out <- deSolve::ode(y = y0, times = seq(0, n - 1), func = rhs, parms = NULL, method = "lsoda",
                      rtol = rtol, atol = 1e-9)
  sc <- P$N_h / U                                         # per-million -> persons
  tibble::tibble(t = out[, 1], Ev = out[, "Ev"] * sc, Iv = out[, "Iv"] * sc,
                 E = out[, "e"] * sc, I = out[, "i"] * sc, R = out[, "r"] * sc,
                 Cloc = out[, "Cloc"] * sc, Cimp = out[, "Cimp"] * sc, Cexp = out[, "Cexp"] * sc)
}

# ---- 6. Annual amplification G ------------------------------------------------
#' Local infections per imported infection, by calendar year of symptom onset.
#' (p_report cancels: same ratio in reported-case units.)
annual_G <- function(sim, df, P) {
  d <- tibble::tibble(year = df$year, loc = c(0, diff(sim$Cloc)), imp = c(0, diff(sim$Cimp)))
  a <- d |> dplyr::filter(year >= 2010) |> dplyr::group_by(year) |>
    dplyr::summarise(loc = sum(loc), imp = sum(imp), .groups = "drop")
  stats::setNames(a$loc / pmax(a$imp, 1e-12), a$year)
}

# ---- 7. Weekly aggregation ------------------------------------------------------
week_index <- function(doy) pmin(52L, as.integer((doy - 1) %/% 7) + 1L)

#' Weekly (year, week) sums of reported local / imported cases from a host simulation
unit_weekly <- function(fc, sh, P) {
  df <- fc$df; keep <- df$year >= 2010
  key <- df$year[keep] * 100L + week_index(df$doy[keep])
  loc <- P$p_report * c(0, diff(sh$Cloc))[keep]
  imp <- P$p_report * c(0, diff(sh$Cimp))[keep]
  m <- cbind(loc = rowsum(loc, key)[, 1], imp = rowsum(imp, key)[, 1])
  tibble::tibble(year = as.integer(rownames(m)) %/% 100L, week = as.integer(rownames(m)) %% 100L,
                 loc = m[, "loc"], imp = m[, "imp"])
}

aggregate_weekly <- function(fc, Mv, sim, P) {
  df <- fc$df
  rt <- rt_frozen(fc$tr, Mv, P)
  d <- tibble::tibble(
    date = df$date, year = df$year, week = week_index(df$doy),
    Tc = df$Tc, Hc = df$Hc, m = Mv, Rt = rt,
    loc = P$p_report * c(0, diff(sim$Cloc)),          # reported local cases / day
    imp = P$p_report * c(0, diff(sim$Cimp)),          # reported imported cases / day
    inf_loc = c(0, diff(sim$Cexp)),                   # true local infections / day
    E = sim$E, I = sim$I, R = sim$R, Ev = sim$Ev, Iv = sim$Iv
  ) |> dplyr::filter(year >= 2010)
  d |> dplyr::group_by(year, week) |>
    dplyr::summarise(date = min(date), Tc = mean(Tc), Hc = mean(Hc), m = mean(m), Rt = mean(Rt),
                     loc = sum(loc), imp = sum(imp), inf_loc = sum(inf_loc),
                     E = mean(E), I = mean(I), R = dplyr::last(R), Ev = mean(Ev), Iv = mean(Iv), .groups = "drop") |>
    dplyr::mutate(total = loc + imp, date_mid = date + 3)
}
