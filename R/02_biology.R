# =============================================================================
# 02_biology.R  --  parameters and climate-dependent traits of Aedes albopictus / CHIKV
#
#  Functional forms: Briere functions for rates, concave quadratics for
#  survival/competence (Mordecai et al. 2017 PLoS NTD; Delatte et al. 2009;
#  Tran et al. 2013; Dumont & Chiroleu 2010). Numerical values are
#  LITERATURE-INFORMED APPROXIMATIONS tuned so that the thermal-suitability curve
#  reproduces the published thermal limits (about 18-34 C, optimum 26-29 C).
#
#  The habitat scale kappa is not set to reach an assumed reproduction number: it
#  is ESTIMATED from the observed imported/locally acquired case split
#  (04_calibration.R), and the implied peak R_t is a model OUTPUT. The imp_*
#  parameters are not used by the main analysis (importation is data-driven);
#  they are sampled in the parameter ensemble as negative controls.
# =============================================================================

default_params <- function() {
  list(
    # --- humans (SEIR) --------------------------------------------------------
    sigma_h  = 1 / 4,      # 1/intrinsic incubation period (d): 2-7 d (slides), mean ~4
    gamma_h  = 1 / 5,      # 1/viraemic (RT-PCR positive) period (d): D0-D7 window, mean ~5
    N_h      = 66e6,       # mainland France population
    p_report = 0.30,       # fraction of infections that end up as reported cases (symptomatic x tested x notified)
    # --- vector traits: temperature (deg C) -----------------------------------
    a_c = 2.2e-4, a_T0 = 10.25, a_Tm = 36.5,       # biting rate a(T): Briere
    dev_c = 5.7e-5, dev_T0 = 10, dev_Tm = 40,      # aquatic -> adult development rate: Briere
    muA_min = 0.02, muA_k = 0.0012, muA_Topt = 26, # aquatic mortality: U-shaped
    fec_max = 6, fec_T0 = 10, fec_Tm = 38,         # female eggs per female per day (peak): Briere shape
    muM_min = 0.07, muM_k = 0.0009, muM_Topt = 24, # adult mortality: U-shaped ...
    muM_hot = 0.003, muM_hotT = 30,                # ... plus extra heat stress above 30 C
    eip_c = 1.57e-4, eip_T0 = 11, eip_Tm = 42,     # extrinsic incubation rate 1/EIP: Briere
    comp_max = 0.85, comp_T0 = 12, comp_Tm = 37,   # vector competence b = c: concave quadratic
    a_mult = 1, muM_mult = 1, eip_mult = 1, comp_mult = 1, fec_mult = 1,  # multipliers (sensitivity)
    # --- climate bias correction -------------------------------------------------
    T_offset = 0,          # deg C added to the national mean (south of France is warmer): 0 = use data as is
    H_offset = 0,          # percentage points added to relative humidity
    # --- humidity effects (RH is used as a proxy of moisture; no rainfall data) --
    use_hum = 1,           # 1 = humidity acts on the vector, 0 = temperature-only model
    H_crit = 70, kappa_mu = 2,      # desiccation: adult mortality x (1 + kappa_mu * max(0, (H_crit - RH)/H_crit))
    fK_min = 0.5, H_lo = 50, H_hi = 80,  # breeding-habitat capacity: fK from fK_min (RH <= H_lo) to 1 (RH >= H_hi)
    # --- precipitation-driven habitat (alternative moisture driver) ----------------
    precip_mode = 0,       # 0 = fK from RH (humidity proxy); 1 = fK from rolling rainfall
    Pp_win = 14,           # rolling window (days) for accumulated precipitation
    Pp_lo = 2, Pp_hi = 40, # fK from fK_min (rolling sum <= Pp_lo mm) to 1 (>= Pp_hi mm)
    # --- photoperiod / diapause (France, centre of the colonised area) ------------
    lat = 44, P_crit = 13.0, P_w = 0.4,  # diapause eggs laid when day length (h) < P_crit after the solstice
    nu0 = 0.002, T_hatch = 10,           # spring hatching of the overwintering egg bank (per day, x habitat)
    # --- importation seasonality (UNUSED by the simulations: importation is data-driven;
    #     imp_amp and imp_peak are sampled in the ensemble as negative controls) -------
    imp_amp = 1.5, imp_peak = 200, imp_sd = 30,
    imp_win_amp = 0.5, imp_win_peak = 360, imp_win_sd = 12
  )
}

# ---- elementary response functions ------------------------------------------
briere <- function(T, c, T0, Tm) {
  o <- c * T * (T - T0) * sqrt(pmax(Tm - T, 0))
  o[T <= T0 | T >= Tm] <- 0
  o
}
quad_conc <- function(T, T0, Tm) pmax(0, (T - T0) * (Tm - T) / ((Tm - T0) / 2)^2)  # =1 at the mid-point

daylength <- function(doy, lat) {          # hours of daylight, standard astronomical formula
  dec <- 0.409 * sin(2 * pi * (doy - 81) / 365)
  x   <- pmin(pmax(-tan(lat * pi / 180) * tan(dec), -1), 1)
  24 / pi * acos(x)
}

# Trait matrix ---------------------------------------------------------------
TR <- c(a = 1, cv = 2, bh = 3, sigv = 4, muM = 5, delta = 6, muA = 7, phi = 8, nu = 9, fK = 10)

#' @param T  temperature (deg C), already bias-corrected
#' @param H  relative humidity (%)
#' @param doy day of year
#' @param precip daily precipitation (mm); only used when P$precip_mode == 1
thermal_traits <- function(T, H, doy, P, precip = NULL) {
  H <- pmin(pmax(H, 0), 100)
  P_day <- daylength(doy, P$lat)

  a     <- P$a_mult * briere(T, P$a_c, P$a_T0, P$a_Tm)
  comp  <- P$comp_mult * P$comp_max * quad_conc(T, P$comp_T0, P$comp_Tm)
  sigv  <- P$eip_mult * briere(T, P$eip_c, P$eip_T0, P$eip_Tm)
  delta <- briere(T, P$dev_c, P$dev_T0, P$dev_Tm)
  muA   <- pmin(1, P$muA_min + P$muA_k * (T - P$muA_Topt)^2)

  # adult mortality: temperature U-shape + heat stress, then desiccation at low humidity
  muM_T <- P$muM_min + P$muM_k * (T - P$muM_Topt)^2 + P$muM_hot * pmax(T - P$muM_hotT, 0)^2
  desic <- 1 + P$use_hum * P$kappa_mu * pmax(0, (P$H_crit - H) / P$H_crit)
  muM   <- pmin(1, P$muM_mult * muM_T * desic)

  # fecundity (Briere shape normalised to its maximum) x (1 - diapause)
  fgrid <- briere(seq(0, 45, 0.1), 1, P$fec_T0, P$fec_Tm)
  fec   <- P$fec_mult * P$fec_max * briere(T, 1, P$fec_T0, P$fec_Tm) / max(fgrid)
  diap  <- as.numeric(doy > 172) * plogis(-(P_day - P$P_crit) / P$P_w)
  phi   <- fec * (1 - diap)

  # hatching of the overwintering (diapausing) egg bank: spring, warm enough, long days
  nu <- P$nu0 * plogis((T - P$T_hatch) / 1.5) * plogis((P_day - 11.5) / 0.4) * as.numeric(doy <= 200)

  # breeding-habitat capacity multiplier: driven by rainfall (precip_mode = 1)
  # or by humidity (precip_mode = 0, RH as a moisture proxy; main analysis)
  fK <- if (isTRUE(P$precip_mode == 1) && !is.null(precip) && length(precip) == length(T)) {
    n <- length(precip)
    cs <- c(0, cumsum(precip))                              # cs[k] = sum of first k-1 days
    roll <- cs[1:n + 1] - cs[pmax(1:n - P$Pp_win + 1, 1)]   # rolling Pp_win-day sum (partial at start)
    P$fK_min + (1 - P$fK_min) * pmin(1, pmax(0, (roll - P$Pp_lo) / (P$Pp_hi - P$Pp_lo)))
  } else if (P$use_hum == 1) P$fK_min + (1 - P$fK_min) * pmin(1, pmax(0, (H - P$H_lo) / (P$H_hi - P$H_lo))) else rep(1, length(T))

  cbind(a = a, cv = comp, bh = comp, sigv = sigv, muM = muM, delta = delta,
        muA = muA, phi = phi, nu = nu, fK = fK)
}

# Parameter documentation table (written to outputs/raw) ---------------------
parameter_table <- function(P = default_params()) {
  tibble::tribble(
    ~symbol, ~description, ~value, ~unit, ~source_or_assumption,
    "sigma_h", "Rate of leaving the exposed class (1/intrinsic incubation)", sprintf("1/%.1f", 1 / P$sigma_h), "per day", "Incubation 2-7 d (published literature); mean ~4 d",
    "gamma_h", "Recovery rate (1/viraemic period)", sprintf("1/%.1f", 1 / P$gamma_h), "per day", "RT-PCR window D0-D7 (published literature); mean ~5 d",
    "N_h", "Human population (mainland France)", format(P$N_h, big.mark = " ", scientific = FALSE), "persons", "INSEE order of magnitude",
    "p_report", "Share of infections that become reported cases", as.character(P$p_report), "-", "Assumption (symptomatic ~0.8 x tested/notified ~0.4); cancels out of all REPORTED-case quantities (G ratios, kappa fit)",
    "a(T)", "Biting rate", "Briere(c=2.2e-4, T0=10.25, Tm=36.5)", "per day", "Form: Mordecai 2017; values tuned (see header)",
    "delta(T)", "Aquatic-to-adult development rate", "Briere(c=5.7e-5, T0=10, Tm=40)", "per day", "Delatte 2009 / Tran 2013 order of magnitude",
    "mu_A(T)", "Aquatic-stage mortality", "0.02 + 0.0012 (T-26)^2", "per day", "U-shaped, assumption",
    "phi(T)", "Female eggs per adult female", "6 x Briere shape (T0=10, Tm=38), x (1 - diapause)", "per day", "Assumption; diapause from photoperiod (France 44 N)",
    "mu_M(T,H)", "Adult mortality", "[0.07 + 0.0009 (T-24)^2 + 0.003 (T-30)+^2] x [1 + 2 (70-RH)+/70]", "per day", "Field-like lifespan ~10-14 d; desiccation term = assumption",
    "sigma_v(T)", "Extrinsic incubation rate (1/EIP)", "Briere(c=1.57e-4, T0=11, Tm=42)", "per day", "EIP ~3.5 d at 28 C, ~7.5 d at 20 C",
    "b = c (T)", "Vector competence (mosquito<->human)", "0.85 x concave quadratic (12-37 C)", "-", "Assumption; peak at 24.5 C",
    "f_K(H)", "Breeding-habitat capacity vs humidity", "0.5 + 0.5 x clamp((RH-50)/30, 0, 1)", "-", "Assumption (RH as moisture proxy)",
    "nu0", "Hatching of overwintering egg bank", as.character(P$nu0), "per day", "Assumption; ensures spring re-colonisation",
    "kappa_A", "Effective habitat scale (scales aquatic capacity K(t))", "estimated", "-", "ESTIMATED from the observed imported/autochthonous split by maximum likelihood (negative binomial primary; Poisson comparison)",
    "iota_y", "Annual importation of viraemic travellers (reported units)", "observed", "cases/yr", "ECDC Atlas (2010-2024), SpF bulletin (2025); observed, not back-calculated",
    "G_y", "Local amplification factor (local cases per imported case)", "model output", "-", "Depends on the year's climate"
  )
}
