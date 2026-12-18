# =============================================================================
# 12_manuscript_displays.R -- manuscript figures and tables (PLOTTING ONLY)
#
# make_manuscript_displays() reads the CSV tables written by write_outputs()
# (outputs/raw/) and never re-simulates. Results shown are from the PRIMARY
# calibration (negative binomial) unless a panel explicitly compares observation
# models. Writes to outputs/.
#
# Style: no titles; panels lettered A, B, C; grayscale unless colour
# distinguishes groups; 2026 never shown. PNGs (300 dpi) are rasterised from the
# vector PDFs with pdftoppm when available, so both are identical.
# =============================================================================

make_manuscript_displays <- function() {
  OUT <- DIR_MS
  dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
  tb <- function(nm) {
    f <- file.path(DIR_TAB, paste0(nm, ".csv"))
    if (!file.exists(f)) stop("missing ", f, " -- run run_pipeline.R first")
    readr::read_csv(f, show_col_types = FALSE)
  }
  M <- PRIMARY_MODEL
  pm <- function(df) df[df$observation_model == M, ]

  ANNC <- tb("annual_by_calibration"); CSA <- tb("common_schedule_annual"); CSP <- tb("common_schedule_periods")
  CFA  <- tb("counterfactual_annual"); VAR <- tb("variants_by_calibration"); CAL <- tb("calibration_comparison")
  # ensemble tables are optional (pipeline run with --no-ensemble): bands are then omitted
  HAS_ENS <- file.exists(file.path(DIR_TAB, "ensemble_annual_bands.csv"))
  if (!HAS_ENS) message("NOTE: no ensemble tables found; ensemble bands and PRCC panels are left empty")
  na_band <- function(cols) { x <- tidyr::expand_grid(observation_model = OBS_MODELS, year = YEARS_FIT)
    for (cc in cols) x[[cc]] <- NA_real_; x }
  EAB <- if (HAS_ENS) tb("ensemble_annual_bands") else na_band(c("Rt_peak_actual_p05", "Rt_peak_actual_p95",
    "difference_p05", "difference_p95", "expected_local_actual_p05", "expected_local_actual_median", "expected_local_actual_p95"))
  EWB <- if (HAS_ENS) tb("ensemble_weekly_bands") else
    tidyr::expand_grid(observation_model = OBS_MODELS, year = 2025L, week = 1:52) |> dplyr::mutate(local_p05 = NA_real_, local_p95 = NA_real_,
                                                                              share_p05 = NA_real_, share_p95 = NA_real_)
  PRC  <- if (HAS_ENS) tb("prcc") else NULL
  PROF <- tb("kappa_profile_curves"); KY <- tb("kappa_by_year_poisson"); LOOD <- tb("loo_diagnostics")
  LOOI <- tb("loo_influence"); OCC <- tb("occurrence_insample"); SURF <- tb("response_surface")
  LIN  <- tb("linearity_check"); FAC <- tb("factorial_by_calibration"); W25 <- tb("weekly_2025_by_calibration")
  clim <- load_climate_daily()
  SLOPE <- trend_slopes(clim)

  theme_set(theme_bw(base_size = 8.5))
  thm <- theme(plot.title = element_blank(), plot.subtitle = element_blank(),
               legend.position = "bottom", legend.title = element_blank(),
               legend.text = element_text(size = 7.5), legend.key.size = unit(3, "mm"),
               axis.title = element_text(size = 8.5), axis.text = element_text(size = 7.5),
               plot.margin = margin(4, 6, 2, 4))
  TAG <- theme(plot.tag = element_text(face = "bold", size = 11), plot.tag.position = c(0.005, 0.995))
  leg_tl <- theme(legend.position = c(0.02, 0.98), legend.justification = c("left", "top"),
                  legend.background = element_rect(fill = "white", colour = NA))
  psave <- function(plot, name, w_mm, h_mm) {
    f <- file.path(OUT, paste0(name, ".png"))
    # vector PDF; cairo embeds the Unicode glyphs (kappa, minus, times) that pdf() cannot
    fp <- file.path(OUT, paste0(name, ".pdf"))
    pdf_dev <- if (capabilities("cairo")) grDevices::cairo_pdf else grDevices::pdf
    ggplot2::ggsave(fp, plot, width = w_mm, height = h_mm, units = "mm", device = pdf_dev, bg = "white")
    # 300-dpi PNG rasterised FROM the PDF, so it is identical to the vector figure. R's raster devices
    # here (windows, cairo, cairo-png; no ragg) mis-measure text and collide plotmath subscripts (R_t).
    # Fallback when pdftoppm (poppler / MiKTeX) is absent: direct cairo PNG.
    pdftoppm <- Sys.which("pdftoppm")
    ok <- nzchar(pdftoppm) && {
      if (file.exists(f)) file.remove(f)
      system2(pdftoppm, c("-png", "-r", "300", "-singlefile", shQuote(fp), shQuote(sub("\\.png$", "", f))),
              stdout = FALSE, stderr = FALSE) == 0 && file.exists(f)
    }
    if (!ok) ggplot2::ggsave(f, plot, width = w_mm, height = h_mm, units = "mm", dpi = 300, bg = "white",
                             type = if (capabilities("cairo")) "cairo" else getOption("bitmapType"))
    message("wrote ", f, " (+ .pdf)")
  }
  ann <- function(label, x = -Inf, y = Inf)
    annotate("text", x = x, y = y, label = label, hjust = -0.05, vjust = 1.4, size = 2.6, colour = "grey20")
  mod_cols <- c("Negative binomial" = "black", "Poisson" = "grey60")
  mod_lab <- function(x) ifelse(x == "negbin", "Negative binomial", "Poisson")
  pretty <- c(IIP = "Intrinsic incubation\nperiod", IP = "Viraemic period",
    p_report = "Reporting fraction", T_offset = "Temperature\noffset",
    H_offset = "Relative humidity\noffset", kappa_mu = "Desiccation\nstrength",
    fK_min = "Habitat floor at\nlow humidity", muM_mult = "Adult mortality\nmultiplier",
    eip_mult = "Extrinsic incubation\nrate multiplier", comp_mult = "Vector competence\nmultiplier",
    a_mult = "Biting rate\nmultiplier", fec_mult = "Fecundity\nmultiplier",
    imp_amp = "Introduction-season\namplitude (neg. control)",
    imp_peak = "Introduction-season\npeak timing (neg. control)", P_crit = "Critical photoperiod\nfor diapause")

  # ---- Figure 1: importation (A) + temperature record (B) ------------------------------
  imp_a <- pm(ANNC) |> dplyr::mutate(src = ifelse(year <= 2024, "ECDC Atlas", "SpF bulletin (2025)"))
  p1a <- ggplot(imp_a, aes(year, imported_observed, fill = src)) + geom_col(width = .72) +
    scale_fill_manual(values = c("ECDC Atlas" = "grey55", "SpF bulletin (2025)" = "steelblue")) +
    scale_x_continuous(breaks = seq(2010, 2025, 5)) + labs(x = NULL, y = "Imported cases / yr") + thm + leg_tl
  cl <- clim |> dplyr::filter(year <= 2025)
  am <- clim |> dplyr::filter(year %in% YEARS_FIT, !tail_fill) |> dplyr::group_by(year) |> dplyr::summarise(y = mean(Tc), .groups = "drop")
  cf <- coef(lm(am$y ~ am$year))
  tr_line <- tibble::tibble(date = range(cl$date), y = cf[1] + cf[2] * lubridate::year(range(cl$date)))
  p1b <- ggplot(cl, aes(date, Tc)) + geom_line(alpha = .3, colour = "grey60", linewidth = .25) +
    geom_line(data = tr_line, aes(date, y), colour = "black", linewidth = .6) +
    ann(sprintf("%+.3f °C/yr (annual means 2010–2025)", SLOPE["T"])) +
    labs(x = NULL, y = "Temperature (°C)") + thm
  psave((p1a | p1b) + plot_layout(widths = c(1, 1.35)) + plot_annotation(tag_levels = "A") & TAG, "Figure_1", 174, 62)

  # ---- Figure 2: amplification (A annual G; B period ratios; C peak Rt) -----------------
  sched_lab <- c(observed = "Observed introduction schedule", common_equal_year = "Common schedule (equal-year)",
                 common_volume = "Common schedule (volume-weighted)")
  sched_cols <- c("Observed introduction schedule" = "grey60", "Common schedule (equal-year)" = "steelblue",
                  "Common schedule (volume-weighted)" = "firebrick")
  sched_shp <- c("Observed introduction schedule" = 16, "Common schedule (equal-year)" = 4, "Common schedule (volume-weighted)" = 18)
  cs <- pm(CSA) |> dplyr::mutate(schedule = factor(sched_lab[schedule], levels = sched_lab))
  stopifnot(all(cs$G > 0))
  # true log10 axis; breaks 0.01 ... 3, extended by 1-3 steps while data exceed the top break
  g_br <- c(0.01, 0.03, 0.1, 0.3, 1, 3)
  while (max(cs$G) > max(g_br)) g_br <- c(g_br, max(g_br) * ifelse(max(g_br) / 10^floor(log10(max(g_br))) == 1, 3, 10 / 3))
  p2a <- ggplot(cs, aes(year, G, colour = schedule, shape = schedule)) + geom_line(linewidth = .6) + geom_point(size = 1.4) +
    scale_colour_manual(values = sched_cols) + scale_shape_manual(values = sched_shp) +
    scale_y_log10(breaks = g_br, labels = as.character(g_br)) +
    labs(x = NULL, y = "Amplification G (log scale)") +
    thm + leg_tl + guides(colour = guide_legend(ncol = 1))
  sm <- pm(CSP) |> dplyr::filter(period != REFERENCE_PERIOD) |>
    dplyr::mutate(schedule = factor(sched_lab[schedule], levels = sched_lab),
                  period = factor(period, levels = c("2015-2019", "2020-2025", "2020-2025 excluding 2022"),
                                  labels = c("2015–19", "2020–25", "2020–25\nexcl 2022")))
  # points spread within each period; each value is written to the RIGHT of its own point, so labels
  # of neighbouring series cannot collide (spacing exceeds label width at this panel size)
  off <- c("Common schedule (equal-year)" = -0.34, "Common schedule (volume-weighted)" = 0, "Observed introduction schedule" = 0.34)
  sm$xnum <- as.numeric(sm$period) + unname(off[as.character(sm$schedule)])
  key_lab <- c("Observed introduction schedule" = "Observed", "Common schedule (equal-year)" = "Common, equal-year",
               "Common schedule (volume-weighted)" = "Common, volume-weighted")
  p2b <- ggplot(sm, aes(xnum, ratio, colour = schedule, shape = schedule)) +
    geom_hline(yintercept = 1, linetype = 2, colour = "grey70", linewidth = .4) + geom_point(size = 1.6) +
    geom_text(aes(label = sprintf("%.1f×", ratio)), hjust = 0, nudge_x = 0.055, size = 2.0, show.legend = FALSE) +
    scale_colour_manual(values = sched_cols, labels = key_lab) + scale_shape_manual(values = sched_shp, labels = key_lab) +
    scale_x_continuous(breaks = 1:3, labels = levels(sm$period), expand = expansion(add = c(0.4, 0.55))) +
    scale_y_continuous(trans = "log10", expand = expansion(mult = c(0.05, 0.08))) + labs(x = NULL, y = "Period mean vs 2010–14") + thm +
    theme(legend.position = c(0.98, 0.02), legend.justification = c("right", "bottom"), legend.text = element_text(size = 6.5),
          legend.background = element_rect(fill = "white", colour = NA), legend.key.size = unit(2.6, "mm")) +
    guides(colour = guide_legend(ncol = 1))
  rt <- pm(ANNC) |> dplyr::left_join(pm(EAB) |> dplyr::select(year, Rt_peak_actual_p05, Rt_peak_actual_p95), by = "year")
  p2c <- ggplot(rt, aes(year, Rt_peak_frozen)) +
    geom_ribbon(aes(ymin = Rt_peak_actual_p05, ymax = Rt_peak_actual_p95), fill = "grey80", alpha = .8) +
    geom_hline(yintercept = 1, linetype = 2, colour = "grey45", linewidth = .4) +
    geom_line(linewidth = .55) + geom_point(size = 1.1) + labs(x = NULL, y = expression("Annual peak daily R"[t])) + thm
  psave((p2a / (p2b | p2c)) + plot_layout(heights = c(1.05, 1)) + plot_annotation(tag_levels = "A") & TAG, "Figure_2", 174, 118)

  # ---- Figure 3: counterfactual climates (A annual counts; B cases removed + band) ----------
  cf_lab <- c(actual = "Actual climate", detrend_TH = "Detrended climate", fixed_2010 = "2010 climate repeated")
  cf3 <- pm(CFA) |> dplyr::filter(schedule == "observed", scenario %in% names(cf_lab)) |>
    dplyr::mutate(scenario = factor(cf_lab[scenario], levels = cf_lab))
  p3a <- ggplot(cf3, aes(year, expected_local, colour = scenario, shape = scenario)) + geom_line(linewidth = .6) + geom_point(size = 1.4) +
    scale_colour_manual(values = c("grey60", "steelblue", "firebrick") |> stats::setNames(cf_lab)) +
    scale_shape_manual(values = c(16, 4, 18) |> stats::setNames(cf_lab)) +
    scale_y_continuous(trans = "pseudo_log", breaks = c(0, 1, 10, 100, 400)) +
    labs(x = NULL, y = "Modelled local cases / yr") + thm + leg_tl + guides(colour = guide_legend(ncol = 1))
  at <- pm(CFA) |> dplyr::filter(schedule == "observed", scenario %in% c("actual", "detrend_TH")) |>
    dplyr::select(year, scenario, expected_local) |> tidyr::pivot_wider(names_from = scenario, values_from = expected_local) |>
    dplyr::mutate(diff = actual - detrend_TH) |> dplyr::left_join(pm(EAB) |> dplyr::select(year, difference_p05, difference_p95), by = "year")
  p3b <- ggplot(at, aes(year)) + geom_col(aes(y = diff), fill = "grey45", width = .72) +
    geom_ribbon(aes(ymin = difference_p05, ymax = difference_p95), fill = "steelblue", alpha = .35) + labs(x = NULL, y = "Cases removed (actual − detrended)") + thm
  psave((p3a | p3b) + plot_layout(widths = c(1.15, 1)) + plot_annotation(tag_levels = "A") & TAG, "Figure_3", 174, 70)

  # ---- Figure 4: robustness (A G ratio; B reduction; C PRCC), primary calibration -------------
  var_lab <- c("Southern-France bias correction (+2 C)" = "+2 °C temperature offset",
               "Precipitation-driven habitat (real ERA5 precip)" = "Precipitation-driven habitat (ERA5)",
               "2025 historical-average import profile (sensitivity)" = "Historical-average 2025 introduction profile",
               "Flat importation season" = "Uniform within-year introductions")
  relabel_variant <- function(v) ifelse(v %in% names(var_lab), unname(var_lab[v]), v)
  VARd <- pm(VAR) |> dplyr::mutate(kind = ifelse(grepl("excluding 2025", variant), "calibration check", "structural variant"),
                                   variant = relabel_variant(variant),
                                   variant = factor(variant, levels = rev(unique(variant))))
  # Panel A: common equal-year period ratio mean(G 2020-25) / mean(G 2010-14) per configuration at its own
  # fitted kappa (the profile is built from that configuration's own 2010-2024 introduction inputs)
  xA_title <- "Amplification ratio,\n2020–2025 vs 2010–2014\n(log scale)"
  p4a <- ggplot(VARd, aes(ratio_common_equal_year, variant, shape = kind)) +
    geom_vline(xintercept = 1, linetype = 2, colour = "grey60", linewidth = .4) + geom_point(size = 1.8) +
    scale_shape_manual(values = c("structural variant" = 16, "calibration check" = 1), guide = "none") +
    scale_x_continuous(trans = "log10") + labs(x = xA_title, y = NULL) + thm +
    theme(axis.text.y = element_text(size = 6.6))
  p4b <- ggplot(VARd, aes(reduction_percent_cumulative, variant, shape = kind)) + geom_point(size = 1.8) +
    scale_shape_manual(values = c("structural variant" = 16, "calibration check" = 1), guide = "none") +
    labs(x = "Reduction (%)", y = NULL) + thm + theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(),
                                                      plot.margin = margin(4, 6, 2, 12))  # wider gutter for the B tag
  p4c <- if (is.null(PRC)) patchwork::plot_spacer() else {
    pr <- pm(PRC) |> dplyr::filter(output == "ratio_common_equal_year") |>
      dplyr::mutate(param = stats::reorder(factor(pretty[param]), prcc))
    ggplot(pr, aes(prcc, param, fill = p < 0.05)) + geom_col(width = .7) +
      scale_fill_manual(values = c("TRUE" = "black", "FALSE" = "grey72"), guide = "none") +
      labs(x = "PRCC", y = NULL) + thm + theme(axis.text.y = element_text(size = 6.6))
  }
  # tag positions are per panel (x, y in npc of each panel's full area): B has no y-axis text, so its tag
  # is pushed left into the gutter between the panel-A and panel-B plotting boxes
  TAG4_X <- c(A = 0.005, B = -0.127, C = 0.005)
  fig4 <- (p4a | p4b | p4c) + plot_layout(widths = c(1.25, 1, 1)) + plot_annotation(tag_levels = "A") & TAG
  for (i in 1:3) fig4[[i]] <- fig4[[i]] + theme(plot.tag.position = c(TAG4_X[[i]], 0.995))
  psave(fig4, "Figure_4", 174, 92)

  # ---- Figure S1: relative humidity record --------------------------------------------------
  amh <- clim |> dplyr::filter(year %in% YEARS_FIT, !tail_fill) |> dplyr::group_by(year) |> dplyr::summarise(y = mean(Hc), .groups = "drop")
  cfh <- coef(lm(amh$y ~ amh$year))
  psave(ggplot(cl, aes(date, Hc)) + geom_line(alpha = .3, colour = "grey60", linewidth = .25) +
          geom_line(data = tibble::tibble(date = range(cl$date), y = cfh[1] + cfh[2] * lubridate::year(range(cl$date))), aes(date, y), linewidth = .6) +
          ann(sprintf("%+.3f pp/yr (annual means 2010–2025)", SLOPE["H"])) + labs(x = NULL, y = "Relative humidity (%)") + thm,
        "Figure_S1", 120, 62)

  # ---- Figure S2: calibration (A profile likelihoods, both models; B per-year Poisson kappa_y) -----
  p_s2a <- ggplot(PROF |> dplyr::mutate(model = mod_lab(observation_model)), aes(kappa, deviance, linetype = model)) +
    geom_line(linewidth = .55) + geom_hline(yintercept = qchisq(.95, 1), linetype = 3, colour = "grey45") +
    coord_cartesian(ylim = c(0, 12)) + scale_x_log10() +
    labs(x = "κ (log scale)", y = "2 × Δ profile log-likelihood") + thm + leg_tl
  kp <- CAL[CAL$observation_model == "poisson", ]
  p_s2b <- ggplot(KY, aes(factor(year), kappa_y)) +
    annotate("rect", xmin = -Inf, xmax = Inf, ymin = kp$kappa_profile_lo, ymax = kp$kappa_profile_hi, fill = "grey88") +
    geom_hline(yintercept = kp$kappa, linetype = 2, colour = "grey40", linewidth = .4) +
    geom_linerange(data = KY[!is.na(KY$ci_lo) & !is.na(KY$ci_hi), ], aes(ymin = ci_lo, ymax = ci_hi), linewidth = .55) +
    geom_point(size = 1.6) +
    geom_text(aes(label = sprintf("%.2f", kappa_y)), size = 2.2, position = position_nudge(x = 0.22), hjust = 0) +
    scale_x_discrete(expand = expansion(add = c(0.6, 1.6))) + scale_y_log10() + labs(x = NULL, y = expression(kappa[y]*" (Poisson, log)")) + thm
  psave((p_s2a | p_s2b) + plot_annotation(tag_levels = "A") & TAG, "Figure_S2", 150, 66)

  # ---- Figure S3: annual (A) and 2025 weekly (B) agreement, primary calibration ---------------
  ft <- pm(ANNC) |> dplyr::left_join(pm(EAB) |> dplyr::select(year, expected_local_actual_p05, expected_local_actual_median, expected_local_actual_p95), by = "year")
  p_s3a <- ggplot(ft, aes(year)) +
    geom_ribbon(aes(ymin = expected_local_actual_p05, ymax = expected_local_actual_p95), fill = "grey84", alpha = .85) +
    geom_line(aes(y = expected_local_actual_median), linewidth = .5) +
    geom_line(aes(y = expected_local), colour = "grey45", linewidth = .5, linetype = 2) +
    geom_point(aes(y = local_observed), size = 1.3) +
    scale_y_continuous(trans = "pseudo_log", breaks = c(0, 1, 10, 100, 800)) + labs(x = NULL, y = "Local cases / yr") + thm
  w <- pm(W25) |> dplyr::left_join(pm(EWB) |> dplyr::filter(year == 2025) |> dplyr::select(week, local_p05, local_p95), by = "week")
  # Panel B compares seasonal timing only (the caption's stated purpose; magnitude is shown in A):
  # each curve is scaled to its own season total; the band is the 5th-95th percentile of each
  # ensemble draw's weekly share of its own 2025 total.
  w <- w |> dplyr::left_join(pm(EWB) |> dplyr::filter(year == 2025) |> dplyr::select(week, share_p05, share_p95), by = "week") |>
    dplyr::mutate(obs_share = 100 * local_reconstructed / sum(local_reconstructed, na.rm = TRUE),
                  mod_share = 100 * local_modelled / sum(local_modelled, na.rm = TRUE))
  p_s3b <- ggplot(w, aes(week)) + geom_col(aes(y = obs_share), fill = "grey65", width = .8) +
    geom_ribbon(aes(ymin = 100 * share_p05, ymax = 100 * share_p95), fill = "steelblue", alpha = .35) +
    geom_line(aes(y = mod_share), colour = "steelblue", linewidth = .55) +
    labs(x = "Week of 2025", y = "Share of season's local cases (%/wk)") + thm
  psave((p_s3a | p_s3b) + plot_layout(widths = c(1.15, 1)) + plot_annotation(tag_levels = "A") & TAG, "Figure_S3", 174, 66)

  # ---- Figure S4: PRCC heatmap (A) and response surface (B), primary calibration ----------------
  p_s4a <- if (is.null(PRC)) patchwork::plot_spacer() else {
  heat <- pm(PRC) |> dplyr::mutate(param = factor(pretty[param], levels = rev(pretty[param_ranges$name])),
    output = factor(output, levels = c("kappa", "G_ratio_2025_2010", "ratio_common_equal_year", "reduction_fraction_cumulative",
                                       "reduction_fraction_2025", "Rt_peak_2025"),
                    labels = c("κ", "G ratio\n2025/\n2010", "common\nprofile\nratio", "reduction\n2010–25",
                               "reduction\n2025", "peak Rt\n2025")),
    lab = sprintf("%.2f%s", prcc, ifelse(p < 0.05, "*", "")))
  ggplot(heat, aes(output, param, fill = prcc)) + geom_tile(colour = "white", linewidth = .3) +
    geom_text(aes(label = lab, colour = abs(prcc) > 0.55), size = 1.8) +
    scale_fill_gradient2(low = "#2166ac", mid = "white", high = "#b2182b", midpoint = 0, limits = c(-1, 1)) +
    scale_colour_manual(values = c("TRUE" = "white", "FALSE" = "black"), guide = "none") +
    labs(x = NULL, y = NULL, fill = "PRCC") + thm + theme(axis.text = element_text(size = 6.2), legend.position = "right")
  }
  p_s4b <- ggplot(pm(SURF), aes(dT, dH, fill = mean_G)) + geom_tile() +
    scale_fill_viridis_c(option = "cividis", trans = "log10") +
    labs(x = "Temperature shift (°C)", y = "Humidity shift (pp)", fill = "G (log)") + thm + theme(legend.position = "right")
  psave((p_s4a | p_s4b) + plot_layout(widths = c(1.75, 1)) + plot_annotation(tag_levels = "A") & TAG, "Figure_S4", 174, 92)

  # ---- Tables ---------------------------------------------------------------------------------
  # Each CSV reproduces a table of the article or its supplement: same rows, columns, headers and
  # rounding. Numbers are written as formatted text (exact digits as printed). UTF-8 with BOM so
  # that Excel shows κ, θ, °C and dashes correctly. Equations are written in LaTeX ($...$).
  # Tables with sub-tables (S5, S7) stack them in one CSV: a title row ("A. ..."), then the
  # sub-table's header and rows, then directly the next title row.
  sf  <- function(x, d) ifelse(is.na(x), NA_character_, formatC(signif(x, d), digits = d, format = "fg", flag = "#"))
  sfz <- function(x, d) ifelse(is.na(x), NA_character_, formatC(signif(x, d), digits = d, format = "fg"))  # drops trailing zeros
  dp  <- function(x, d, big = "") ifelse(is.na(x), NA_character_, formatC(x, format = "f", digits = d, big.mark = big))
  rng <- function(v, lo, hi) paste0(v, " [", lo, "–", hi, "]")        # value [min–max]
  tab <- function(df, name) { readr::write_excel_csv(df, file.path(OUT, paste0(name, ".csv")), na = ""); message("wrote ", name, ".csv") }
  # several titled sub-tables in one CSV; gap = TRUE leaves an empty row between them
  tab_blocks <- function(blocks, name, gap = FALSE) {
    w <- max(vapply(blocks, function(b) ncol(b$df), 1L))
    pad <- function(x) c(x, rep("", w - length(x)))
    rows <- list()
    for (i in seq_along(blocks)) {
      b <- blocks[[i]]
      if (gap && i > 1) rows[[length(rows) + 1]] <- pad(character(0))
      rows[[length(rows) + 1]] <- pad(b$title)
      rows[[length(rows) + 1]] <- pad(names(b$df))
      m <- as.matrix(dplyr::mutate(b$df, dplyr::across(dplyr::everything(), as.character))); m[is.na(m)] <- ""  # no padding
      for (r in seq_len(nrow(m))) rows[[length(rows) + 1]] <- pad(unname(m[r, ]))
    }
    out <- as.data.frame(do.call(rbind, rows), stringsAsFactors = FALSE)
    readr::write_excel_csv(out, file.path(OUT, paste0(name, ".csv")), na = "", col_names = FALSE)
    message("wrote ", name, ".csv")
  }

  # -- Table 1: cases and estimated transmission, NB2 ----------------------------------------------
  fit1 <- function(x) ifelse(round(x, 1) == 0, sfz(x, 1), dp(x, 1))      # 0.03 rather than 0.0
  t1 <- pm(ANNC) |> dplyr::arrange(year) |>
    dplyr::left_join(pm(CSA) |> dplyr::filter(schedule == "common_equal_year") |> dplyr::select(year, G_common = G), by = "year")
  tab(tibble::tibble(`Year` = t1$year,
                     `Imported cases (observed)` = t1$imported_observed,
                     `Local cases (observed)` = t1$local_observed,
                     `Fitted mean (NB2)` = fit1(t1$expected_local),
                     `Amplification G, observed schedule` = sf(t1$G, 3),
                     `Amplification G, common equal-year profile` = sf(t1$G_common, 3),
                     `Peak daily $R_t$` = dp(t1$Rt_peak_frozen, 2)), "Table_1")

  # -- Table S1: baseline parameters and functions (fixed text; values checked against the code) ---
  P0 <- default_params()
  stopifnot(P0$sigma_h == 1 / 4, P0$gamma_h == 1 / 5, P0$N_h == 66e6, P0$p_report == 0.3,
            P0$a_c == 2.2e-4, P0$a_T0 == 10.25, P0$a_Tm == 36.5, P0$dev_c == 5.7e-5, P0$dev_T0 == 10, P0$dev_Tm == 40,
            P0$muA_min == 0.02, P0$muA_k == 0.0012, P0$muA_Topt == 26, P0$fec_max == 6, P0$fec_T0 == 10, P0$fec_Tm == 38,
            P0$muM_min == 0.07, P0$muM_k == 0.0009, P0$muM_Topt == 24, P0$muM_hot == 0.003, P0$muM_hotT == 30,
            P0$H_crit == 70, P0$kappa_mu == 2, P0$eip_c == 1.57e-4, P0$eip_T0 == 11, P0$eip_Tm == 42,
            P0$comp_max == 0.85, P0$comp_T0 == 12, P0$comp_Tm == 37, P0$fK_min == 0.5, P0$H_lo == 50, P0$H_hi == 80,
            P0$nu0 == 0.002)
  REF <- c(r1  = "https://odisse.santepubliquefrance.fr/explore/assets/arboviroses-donnees-declaration-obligatoire/",
           r2  = "https://www.santepubliquefrance.fr/maladies-a-transmission-vectorielle/chikungunya/bulletin-national/chikungunya-dengue-et-zika-en-france-hexagonale-bilan-2025",
           r5  = "doi:10.1186/1756-3305-6-351",      r6  = "doi:10.1371/journal.pntd.0005568",
           r7  = "doi:10.1603/033.046.0105",         r8  = "doi:10.3390/ijerph10051698",
           r9  = "doi:10.1128/JVI.00370-14",         r10 = "doi:10.1371/journal.pone.0145311",
           r15 = "doi:10.4269/ajtmh.13-0403",        r16 = "https://www.ecdc.europa.eu/en/chikungunya/facts/factsheet",
           r17 = "doi:10.1371/journal.pone.0104915", r18 = "doi:10.1111/j.1537-2995.2012.03960.x",
           r19 = "https://www.insee.fr/fr/statistiques/8612506?sommaire=8612596",
           r20 = "doi:10.1186/s13071-018-2808-6",
           r21 = "https://atlas.ecdc.europa.eu/public/index.aspx?Dataset=27&HealthTopic=11")
  cite <- function(...) paste0("[", paste(REF[paste0("r", c(...))], collapse = "; "), "]")
  per_day <- "day$^{-1}$"
  s1 <- tibble::tribble(
    ~Symbol, ~Description, ~Value, ~Unit, ~`Source & parameterisation`,
    "$\\sigma_h$", "Human exposed-to-infectious progression rate", "1/4.0", per_day, paste("Assumed four-day mean", cite(15, 16)),
    "$\\gamma_h$", "Human recovery rate", "1/5.0", per_day, paste("Five-day mean infectious period", cite(17, 18)),
    "$N_h$", "Fixed human population, mainland France", "66 million", "persons", paste("Fixed, rounded population approximation", cite(19)),
    "$p_{\\mathrm{report}}$", "Proportion of infections reported", "0.3", "-", "Study assumption, varied in the uncertainty ensemble",
    "$a(T)$", "Biting rate per adult female", "$B(T; 2.2 \\times 10^{-4}, 10.25, 36.5)$", per_day, paste("Study-selected coefficients, informed by", cite(6, 7)),
    "$\\delta(T)$", "Aquatic-to-adult development rate", "$B(T; 5.7 \\times 10^{-5}, 10, 40)$", per_day, paste("Study-selected coefficients, informed by", cite(6, 7, 8)),
    "$\\mu_A(T)$", "Aquatic-stage mortality rate", "$\\min[1,\\ 0.02 + 0.0012(T - 26)^2]$", per_day, paste("Assumed quadratic, informed by", cite(7, 8)),
    "$\\varphi(T,t)$", "Female egg production per adult female", "$6\\tilde{B}(T; 10, 38)[1 - d(t)]$", per_day, paste("Assumed fecundity curve and seasonal gate, informed by", cite(6, 7, 10)),
    "$\\mu_M(T,H)$", "Adult female mortality rate", "$\\min\\left[1,\\ \\mu_T(T)\\left(1 + 2\\frac{(70 - H)_+}{70}\\right)\\right]$", per_day, paste("Assumed mortality function, informed by", cite(5, 7, 20)),
    "$\\mu_T(T)$", "Temperature-dependent adult mortality component", "$0.07 + 0.0009(T - 24)^2 + 0.003(T - 30)_+^2$", per_day, paste("Assumed temperature response, informed by", cite(5, 7)),
    "$\\sigma_v(T)$", "Extrinsic incubation rate", "$B(T; 1.57 \\times 10^{-4}, 11, 42)$", per_day, paste("Assumed thermal curve, informed by", cite(6, 17)),
    "$b_h(T) = c(T)$", "Mosquito-to-human and human-to-mosquito transmission probabilities", "$0.85\\,Q(T; 12, 37)$", "-", paste("Assumed equal transmission probabilities and quadratic response, informed by", cite(6, 9)),
    "$f_K(H)$", "Humidity-dependent habitat multiplier", "$0.5 + 0.5\\,\\mathrm{clamp}\\left(\\frac{H - 50}{30}, 0, 1\\right)$", "-", paste("Study-defined humidity proxy, informed by weather-dependent habitat modelling", cite(8)),
    "$\\nu_0$", "Baseline spring recruitment coefficient", "0.002", per_day, paste("Assumed spring recruitment coefficient, informed by", cite(8, 10)),
    "$\\kappa$", "Effective aquatic habitat scale", "Estimated", "-", "Estimated from surveillance counts by NB2 maximum likelihood; Poisson retained for comparison",
    "$\\iota_y$", "Annual reported imported cases", "Observed", "cases/yr", paste("Observed totals from", cite(2, 21), "with 2025 timing from Odissé", cite(1)),
    "$G_y$", "Modelled local reported cases per imported reported case", "Model output", "-", "Model output: local reported cases per imported reported case")
  s1_notes <- c(paste0("$B(T; c, T_0, T_m) = cT(T - T_0)\\sqrt{T_m - T}$ for $T_0 \\le T \\le T_m$, else 0; ",
                       "$\\tilde{B}$ denotes the Brière curve normalised to a maximum of one; ",
                       "$Q(T; L, U) = \\max\\left[0, \\frac{4(T - L)(U - T)}{(U - L)^2}\\right]$; ",
                       "the diapause gate $d(t)$ is defined in the Supplementary Methods; ",
                       "$x_+ = \\max(x, 0)$; $\\mathrm{clamp}(x, 0, 1) = \\min[1, \\max(0, x)]$"),
                "Citations identify empirical evidence or modelling precedents informing each component. Parameter values and functional forms selected for this study are identified as assumptions.")
  tab(dplyr::bind_rows(s1, tibble::tibble(Symbol = s1_notes)), "Table_S1")

  # -- Table S2: ensemble sampling ranges (intervals taken from param_ranges) ----------------------
  s2 <- tibble::tribble(
    ~name,       ~Parameter,                                          ~Unit,               ~d_lo, ~d_hi,
    "IIP",       "Intrinsic incubation period",                       "days",              0, 0,
    "IP",        "Viraemic period",                                   "days",              0, 0,
    "p_report",  "Reporting fraction",                                "Proportion",        2, 2,
    "T_offset",  "Temperature offset",                                "°C",           0, 1,
    "H_offset",  "Relative humidity offset",                          "Percentage points", 0, 0,
    "kappa_mu",  "Desiccation strength",                              "Dimensionless",     0, 0,
    "fK_min",    "Habitat floor at low humidity",                     "Dimensionless",     1, 1,
    "muM_mult",  "Adult mortality multiplier",                        "Dimensionless",     1, 1,
    "eip_mult",  "Extrinsic incubation rate multiplier",              "Dimensionless",     1, 1,
    "comp_mult", "Vector competence multiplier",                      "Dimensionless",     1, 2,
    "a_mult",    "Biting rate multiplier",                            "Dimensionless",     1, 1,
    "fec_mult",  "Fecundity multiplier",                              "Dimensionless",     1, 1,
    "imp_amp",   "Introduction-season amplitude, negative control",   "Dimensionless",     0, 0,
    "imp_peak",  "Introduction-season peak timing, negative control", "Day of year",       0, 0,
    "P_crit",    "Critical photoperiod for diapause",                 "hours",             1, 1)
  stopifnot(setequal(s2$name, param_ranges$name))
  s2 <- dplyr::left_join(s2, param_ranges[, c("name", "lo", "hi")], by = "name") |>
    dplyr::mutate(lo_txt = sprintf("%.*f", as.integer(d_lo), lo), hi_txt = sprintf("%.*f", as.integer(d_hi), hi),
                  `Sampling interval` = ifelse(lo < 0, paste0(lo_txt, " to +", hi_txt), paste0(lo_txt, "-", hi_txt)))
  tab(s2 |> dplyr::transmute(Parameter, Unit, `Sampling interval`, Distribution = "Uniform"), "Table_S2")
  PLAB <- stats::setNames(s2$Parameter, s2$name)        # manuscript parameter names (also used below)

  # -- Table S3: unit-import scaling check, NB2 fit, observed introductions ------------------------
  s3 <- LIN |> dplyr::filter(observation_model == M, case == "fitted", scenario == "actual", schedule == "observed") |> dplyr::arrange(year)
  tab(tibble::tibble(Year = s3$year, `Local cases (unit-import)` = dp(s3$local_unit_scaled, 4),
                     `Local cases (full ODE)` = dp(s3$local_full_run, 4), `Deviation (%)` = dp(s3$deviation_pct, 3)), "Table_S3")

  # -- Table S4: calibration-year omission (influence), NB2 ----------------------------------------
  s4 <- pm(LOOI) |> dplyr::arrange(omitted_year)
  tab(tibble::tibble(Year = s4$omitted_year, `κ̂ (refit)` = dp(s4$kappa, 3), `θ (refit)` = dp(s4$theta, 3),
                     `Reduction (%)` = dp(s4$reduction_percent, 2), `Δ reduction (pp)` = dp(s4$delta_reduction_percent_points, 2),
                     `Equal-year ratio` = dp(s4$ratio_equal_year, 2), `Volume-weighted ratio` = dp(s4$ratio_volume, 2)), "Table_S4")

  # -- Table S5: factorial comparison, NB2 ---------------------------------------------------------
  f5 <- pm(FAC)
  can <- f5 |> dplyr::filter(climate_reference == "detrended", import_reference == "mean 2010-2014")
  stopifnot(nrow(can) == 1)
  tab_blocks(list(
    list(title = "A. Canonical four-cell comparison",
         df = tibble::tibble(`Climate and introduction inputs` = c("Reference climate, reference imports", "Actual climate, reference imports",
                                                                   "Reference climate, actual imports", "Actual climate, actual imports"),
                             `Modelled cases` = dp(c(can$v00_refclimate_refimports, can$v10_actualclimate_refimports,
                                                     can$v01_refclimate_actualimports, can$v11_actualclimate_actualimports), 1))),
    list(title = "B. Contributions across reference combinations",
         df = tibble::tibble(`Climate reference` = f5$climate_reference, `Introduction reference` = f5$import_reference,
                             `Climate contribution` = dp(f5$climate_allocation, 1), `Introduction contribution` = dp(f5$introduction_allocation, 1),
                             `Interaction` = dp(f5$interaction, 1), `Total difference` = dp(f5$combined_difference, 1)))), "Table_S5")

  # -- Table S6: pooled calibration comparison -----------------------------------------------------
  c6 <- CAL |> dplyr::arrange(dplyr::desc(primary))
  tab(tibble::tibble(`Observation model` = ifelse(c6$observation_model == "negbin", "NB2 (primary)", "Poisson"),
                     `κ̂` = dp(c6$kappa, 3),
                     `95% profile interval` = paste0(dp(c6$kappa_profile_lo, 3), "–", dp(c6$kappa_profile_hi, 3)),
                     `θ` = ifelse(is.na(c6$theta), "—", dp(c6$theta, 3)),
                     `Log likelihood` = dp(c6$loglik, 2), `AIC` = dp(c6$aic, 2)), "Table_S6")

  # -- Table S7: calibration sensitivity across the NB2 kappa profile interval ---------------------
  # value at kappa-hat [min-max over the 11 evaluated kappa values], working ODE tolerance
  HAS_KS <- file.exists(file.path(DIR_TAB, "kappa_sensitivity_tidy.csv"))
  if (HAS_KS) {
    K7 <- tb("kappa_sensitivity_tidy") |> dplyr::filter(context == KSENS_CTX_WORK, observation_model == M)
    stopifnot(dplyr::n_distinct(K7$kappa) == 11, sum(K7$kappa_role == "kappa_hat" & K7$quantity == "ratio") == 4)
    cell <- function(d, q, fmt) { v <- d$value[d$quantity == q]; k <- d$kappa_role[d$quantity == q]
      rng(fmt(v[k == "kappa_hat"]), fmt(min(v)), fmt(max(v))) }
    pcs <- tibble::tribble(~schedule, ~later_period, ~label,
      "common_equal_year", "2020-2025",                "Equal-year; 2020–2025",
      "common_equal_year", "2020-2025 excluding 2022", "Equal-year; 2020–2025, excluding 2022",
      "common_volume",     "2020-2025",                "Volume-weighted; 2020–2025",
      "common_volume",     "2020-2025 excluding 2022", "Volume-weighted; 2020–2025, excluding 2022")
    a7 <- purrr::pmap_dfr(pcs, function(schedule, later_period, label) {
      d <- K7[K7$block == "period_contrast" & K7$schedule %in% schedule & K7$later_period %in% later_period, ]
      tibble::tibble(`Common profile; later period` = label,
                     `2010–2014 mean G` = cell(d, "mean_G_2010_2014", function(x) sfz(x, 4)),
                     `Later-period mean G` = cell(d, "mean_G_later", function(x) sfz(x, 4)),
                     `Difference in mean G` = cell(d, "difference", function(x) sfz(x, 4)),
                     `Ratio` = cell(d, "ratio", function(x) dp(x, 2)))
    })
    b7 <- purrr::map_dfr(c("2010-2025 cumulative", "2025 only"), function(sc) {
      d <- K7[K7$block == "detrending" & K7$scope %in% sc, ]
      tibble::tibble(`Scope` = sub("-", "–", sc),
                     `Actual-climate burden` = cell(d, "burden_actual", function(x) dp(x, 1, ",")),
                     `Detrended burden` = cell(d, "burden_detrended", function(x) dp(x, 1, ",")),
                     `Reduction (%)` = cell(d, "reduction_percent", function(x) dp(x, 1)))
    })
    tab_blocks(list(list(title = "A. Common-schedule amplification", df = a7),
                    list(title = "B. Detrending under observed introductions", df = b7)), "Table_S7")
  }

  # ---- Values quoted in the text that are not in a table (one CSV, titled sub-tables) -------------
  # Every number the article or supplement quotes from the analysis and that no table above shows,
  # in the order the text uses them. Values are given to more digits than quoted where useful.
  pv  <- function(p) formatC(p, digits = 2, format = "g", flag = "#")
  kv  <- function(q, v) tibble::tibble(Quantity = q, Value = v)      # two-column quantity/value block
  blocks <- list()
  add <- function(title, df) blocks[[length(blocks) + 1]] <<- list(title = title, df = df)
  a0 <- pm(ANNC) |> dplyr::arrange(year)
  ce <- pm(CSA) |> dplyr::filter(schedule == "common_equal_year") |> dplyr::arrange(year)
  stopifnot(identical(a0$year, ce$year))

  # surveillance and climate records
  imp25 <- readr::read_csv(file.path(DATA_DIR, "imports_2025_profile.csv"), show_col_types = FALSE)
  am_th <- clim |> dplyr::filter(year %in% YEARS_FIT, !tail_fill) |> dplyr::group_by(year) |>
    dplyr::summarise(T = mean(Tc), H = mean(Hc), .groups = "drop")
  pT <- summary(lm(T ~ year, am_th))$coefficients["year", 4]; pH <- summary(lm(H ~ year, am_th))$coefficients["year", 4]
  adj <- function(d) SLOPE[["T"]] * as.numeric(as.Date(d) - as.Date("2010-01-01")) / 365.25
  add("Surveillance and climate records, mainland France, 2010-2025", kv(
    c("Imported cases, 2010-2025", "Local cases, 2010-2025", "Local cases, 2010-2024", "Share of 2010-2025 local cases reported in 2025 (%)",
      "2025 imported cases in the Odissé monthly records, before rescaling", "2025 imported cases in the Odissé monthly records, May-November",
      "2025 local cases reconstructed from ECDC cluster onset windows (Figure S3B)",
      "Trend in annual mean temperature (°C per year)", "p-value, temperature trend",
      "Trend in annual mean relative humidity (percentage points per year)", "p-value, humidity trend",
      "Temperature removed by detrending on 1 January 2025 (°C)", "Temperature removed by detrending on 31 December 2025 (°C)"),
    c(format(sum(a0$imported_observed), big.mark = ","), sum(a0$local_observed), sum(a0$local_observed[a0$year <= 2024]),
      dp(100 * a0$local_observed[a0$year == 2025] / sum(a0$local_observed), 1),
      format(sum(imp25$imported), big.mark = ","), sum(imp25$imported[as.integer(format(imp25$period_start, "%m")) %in% 5:11]),
      dp(sum(pm(W25)$local_reconstructed, na.rm = TRUE), 0),
      dp(SLOPE[["T"]], 3), pv(pT), dp(SLOPE[["H"]], 3), pv(pH), dp(adj("2025-01-01"), 2), dp(adj("2025-12-31"), 2))))

  # calibration at full precision, and the per-year Poisson diagnostic
  cN <- CAL[CAL$observation_model == M, ]; cP <- CAL[CAL$observation_model == "poisson", ]
  add("Pooled NB2 calibration at full precision (Supplementary Methods)", kv(
    c("κ̂", "95% profile-likelihood interval, lower bound", "95% profile-likelihood interval, upper bound", "θ",
      "Likelihood peaks on the κ grid"),
    c(sf(cN$kappa, 6), sf(cN$kappa_profile_lo, 6), sf(cN$kappa_profile_hi, 6), sf(cN$theta, 6), cN$n_grid_peaks)))
  add("Separate annual Poisson estimates for outbreak years (Figure S2B)",
      KY |> dplyr::arrange(year) |> dplyr::transmute(Year = year, `κ_y` = sf(kappa_y, 3),
        `Counting interval` = paste0(sf(ci_lo, 3), "–", sf(ci_hi, 3)),
        `Interval excludes pooled Poisson κ̂ (0.169)` = ifelse(ci_hi < cP$kappa | ci_lo > cP$kappa,
                                                               ifelse(ci_lo > cP$kappa, "yes, above", "yes, below"), "no")))

  # amplification
  sched_txt <- c(observed = "Observed introduction schedule", common_equal_year = "Common equal-year profile",
                 common_volume = "Common volume-weighted profile")
  add("Annual amplification G at the pooled NB2 fit, by introduction schedule (Figure 2A)",
      pm(CSA) |> dplyr::transmute(Year = year, schedule = unname(sched_txt[schedule]), G = sf(G, 4)) |>
        tidyr::pivot_wider(names_from = schedule, values_from = G) |> dplyr::arrange(Year))
  g <- function(d, y) d$G[d$year == y]
  rt1 <- mean(a0$Rt_peak_frozen[a0$year %in% 2010:2014]); rt2 <- mean(a0$Rt_peak_frozen[a0$year %in% 2020:2025])
  add("Comparisons drawn from Table 1, NB2", kv(
    c("G 2025 / G 2014, observed schedule", "Rank of 2025 among 16 years, observed schedule",
      "G 2025 common equal-year / G 2025 observed schedule", "Rank of 2025 among 16 years, common equal-year profile",
      "2025 modelled cases under the common equal-year profile (2,398 imports)",
      "Mean peak daily Rt, 2010-2014", "Mean peak daily Rt, 2020-2025", "Increase in mean peak daily Rt (%)"),
    c(dp(g(a0, 2025) / g(a0, 2014), 2), rank(-a0$G)[a0$year == 2025], dp(g(ce, 2025) / g(a0, 2025), 2),
      rank(-ce$G)[ce$year == 2025], dp(g(ce, 2025) * a0$imported_observed[a0$year == 2025], 1),
      dp(rt1, 3), dp(rt2, 3), dp(100 * (rt2 / rt1 - 1), 1))))
  per_lab <- c("2015-2019" = "2015-2019", "2020-2025" = "2020-2025", "2020-2025 excluding 2022" = "2020-2025 excluding 2022")
  add("Ratio of period-mean G to 2010-2014, by calibration and introduction schedule (Figure 2B)",
      CSP |> dplyr::filter(period %in% names(per_lab)) |>
        dplyr::mutate(Calibration = ifelse(observation_model == "negbin", "NB2", "Poisson"),
                      Schedule = unname(sched_txt[schedule]), ratio = dp(ratio, 2)) |>
        dplyr::select(Calibration, Schedule, period, ratio) |> tidyr::pivot_wider(names_from = period, values_from = ratio) |>
        dplyr::arrange(dplyr::desc(Calibration == "NB2"), match(Schedule, sched_txt)))

  # counterfactual climates
  cf_txt <- c(detrend_TH = "Temperature and humidity detrended", detrend_T = "Temperature detrended only",
              detrend_H = "Humidity detrended only", fixed_2010 = "2010 climate repeated")
  add("Counterfactual climates under observed introductions, by calibration (Figure 3)",
      tb("counterfactual_summaries") |>
        dplyr::mutate(Calibration = ifelse(observation_model == "negbin", "NB2", "Poisson")) |>
        dplyr::arrange(dplyr::desc(Calibration == "NB2"), match(scenario, names(cf_txt)), scope) |>
        dplyr::transmute(Calibration, `Climate` = unname(cf_txt[scenario]), Scope = scope,
                         `Actual-climate burden` = dp(burden_actual, 1), `Counterfactual burden` = dp(burden_counterfactual, 1),
                         `Reduction (%)` = dp(reduction_percent, 1)))

  # annual consistency under the fitted NB2 law
  add("Observed annual counts under the fitted NB2 distribution (Discussion)",
      a0 |> dplyr::transmute(Year = year, `Local cases (observed)` = local_observed, `Fitted mean (NB2)` = dp(expected_local, 2),
        `P(no reported cases)` = dp(stats::dnbinom(0, size = theta, mu = expected_local), 3),
        `P(at least the observed count)` = dp(stats::pnbinom(local_observed - 1, size = theta, mu = expected_local, lower.tail = FALSE), 3)))

  # uncertainty ensemble
  if (HAS_ENS) {
    ER <- pm(tb("ensemble_ranges")); ED <- pm(tb("ensemble_draws")); EA <- pm(tb("ensemble_accounting"))
    e_out <- c(G_ratio_2025_2010 = "Observed-schedule endpoint ratio G 2025 / G 2010", ratio_common_equal_year = "Common equal-year period ratio",
               ratio_common_volume = "Common volume-weighted period ratio", ratio_observed = "Observed-schedule period ratio",
               reduction_fraction_cumulative = "Cumulative detrending reduction (%)", reduction_fraction_2025 = "2025 detrending reduction (%)",
               Rt_peak_2025 = "Peak daily Rt in 2025", kappa = "κ", theta = "θ")
    pct <- function(o, x) if (grepl("^reduction", o)) 100 * x else x
    fmt_e <- function(o, x) if (o %in% c("kappa", "theta")) sf(x, 3) else dp(pct(o, x), ifelse(grepl("^reduction", o), 1, 2))
    er <- purrr::map_dfr(names(e_out), function(o) { r <- ER[ER$output == o, ]
      tibble::tibble(Output = unname(e_out[o]), Median = fmt_e(o, r$median), `5th percentile` = fmt_e(o, r$p05),
                     `95th percentile` = fmt_e(o, r$p95), Minimum = if (o %in% names(ED)) fmt_e(o, min(ED[[o]])) else "") })
    b25 <- pm(EAB)[pm(EAB)$year == 2025, ]
    er <- dplyr::bind_rows(er, tibble::tibble(Output = "2025 modelled mean (cases)", Median = dp(b25$expected_local_actual_median, 1),
                                              `5th percentile` = dp(b25$expected_local_actual_p05, 1), `95th percentile` = dp(b25$expected_local_actual_p95, 1), Minimum = ""))
    add(sprintf("Uncertainty ensemble, NB2, %d of %d draws completed (Results; Figure S3A)", EA$succeeded, EA$attempted), er)
    add("Draws in which the hypotheses held, NB2", kv(
      c("Draws with common equal-year period ratio > 1", "Draws with common volume-weighted period ratio > 1", "Draws with positive cumulative detrending reduction"),
      c(sum(ED$ratio_common_equal_year > 1), sum(ED$ratio_common_volume > 1), sum(ED$reduction_fraction_cumulative > 0))))
    add("PRCC with the common equal-year period ratio, NB2 (Figure 4C)",
        pm(PRC) |> dplyr::filter(output == "ratio_common_equal_year") |> dplyr::arrange(dplyr::desc(abs(prcc))) |>
          dplyr::transmute(Parameter = unname(PLAB[param]), PRCC = dp(prcc, 3), `p-value` = formatC(p, digits = 3, format = "g")))
    o_txt <- c(kappa = "κ", G_ratio_2025_2010 = "Observed-schedule G 2025 / G 2010", ratio_common_equal_year = "Common equal-year period ratio",
               reduction_fraction_cumulative = "Cumulative detrending reduction", reduction_fraction_2025 = "2025 detrending reduction",
               Rt_peak_2025 = "Peak daily Rt in 2025")
    add("Negative-control PRCC across the six outputs, NB2 (Figure S4A)",
        pm(PRC) |> dplyr::filter(param %in% c("imp_amp", "imp_peak")) |>
          dplyr::arrange(match(output, names(o_txt)), param) |>
          dplyr::transmute(Output = unname(o_txt[output]), Parameter = unname(PLAB[param]), PRCC = dp(prcc, 3), `p-value` = dp(p, 3)))
  }

  # structural variants
  add("Structural variants and calibration excluding 2025, NB2, each at its own fit (Figure 4A-B)",
      VARd |> dplyr::transmute(Configuration = as.character(variant),
                               `Common equal-year period ratio` = dp(ratio_common_equal_year, 2),
                               `Cumulative detrending reduction (%)` = dp(reduction_percent_cumulative, 1),
                               `Observed-schedule G 2025 / G 2010` = dp(G_ratio_2025_2010, 1),
                               `Fitted 2025 cases` = dp(burden_actual_2025, 0)))

  # calibration sensitivity: upper profile bound and numerical checks
  if (HAS_KS) {
    KA <- tb("kappa_sensitivity_annual_G") |> dplyr::filter(context == KSENS_CTX_WORK, kappa_role == "upper_bound")
    th_up <- K7$value[K7$block == "likelihood" & K7$quantity == "theta_profiled" & K7$kappa_role == "upper_bound"]
    TOL <- tb("kappa_sensitivity_verification_tolerance")
    UIS <- tb("kappa_sensitivity_verification_unit_import_scaling")
   DS  <- tb("kappa_sensitivity_verification_dense_sweep")
    mx  <- function(b, q) max(abs(TOL$rel_err_work_vs_1e8[TOL$block == b & TOL$quantity == q]), na.rm = TRUE)
    add("Calibration sensitivity: upper profile bound and numerical checks (Supplementary Results)", kv(
      c("Modelled cases in 2022 at the upper κ bound", "Profiled θ at the upper κ bound",
        "Log-spaced κ values in the dense verification sweep", "Sign reversals of any contrast across the dense sweep",
        "Maximum relative change, working to 1e-8 tolerance: period ratios", "Maximum relative change, working to 1e-8 tolerance: detrending reductions",
        "Maximum deviation of full runs from unit-import scaling, cumulative (%)", "Maximum deviation of full runs from unit-import scaling, annual (%)"),
      c(dp(sum(KA$imported[KA$year == 2022] * KA$G_actual_observed[KA$year == 2022]), 0, ","), sf(th_up, 3),
        KSENS_N_DENSE, sum(DS$any_sign_reversal_of_value),
        formatC(mx("period_contrast", "ratio"), digits = 2, format = "e"), formatC(mx("detrending", "reduction_percent"), digits = 2, format = "e"),
        dp(max(abs(UIS$burden_deviation_pct)), 3), dp(max(abs(UIS$max_abs_annual_deviation_pct)), 3))))
  }

  # numerical optimisation checks (tight-tolerance re-validation of every fit)
  OV <- tb("optimum_validation")
  ovn <- function(t) sum(OV$tier == t)
  add("Tight-tolerance validation of the likelihood optima (Supplementary Methods)", kv(
    c("Fits checked", "Main fits", "Omitted-year fits", "Variant fits", "Ensemble fits", "Fits validated",
      "Largest log-likelihood shortfall", "Refined optima at the edge of the search window",
      "NB2 ensemble draws with a lower secondary high-κ mode", "NB2 variants with a lower secondary high-κ mode",
      "NB2 ensemble draws with a competing peak within two log-likelihood units"),
    c(nrow(OV), ovn("main fit"), ovn("leave-one-out"), ovn("variant"), ovn("ensemble"), sum(OV$validated),
      dp(max(OV$shortfall), 3), sum(OV$tight_optimum_at_edge),
      sum(OV$tier == "ensemble" & OV$observation_model == M & !is.na(OV$competing_kappa_tight)),
      sum(OV$tier == "variant" & OV$observation_model == M & !is.na(OV$competing_kappa_tight)),
      if (HAS_ENS) sum(ED$competing_optimum) else "")))

  tab_blocks(blocks, "values_for_text", gap = TRUE)

  message("all displays written to ", OUT)
  invisible(OUT)
}
