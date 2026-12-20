# ==============================================================================
# Zebiak & Cane (1987) Coupled Ocean-Atmosphere Model
# Diagnostic Plotting Functions (ncr + RNetCDF)
# ==============================================================================

#' Check that ncr is installed
zc_require_ncr <- function() {
  if (!requireNamespace("ncr", quietly = TRUE)) {
    stop("Package 'ncr' is required for NetCDF visualization. Please install it first.",
         call. = FALSE)
  }
}

#' Diverging blue-white-red palette for anomaly fields
zc_diverging_palette <- function(n = 64L) {
  grDevices::colorRampPalette(c(
    "#08306B", "#2171B5", "#6BAED6", "#DEEBF7",
    "#FFFFFF",
    "#FEE0D2", "#FC9272", "#DE2D26", "#67000D"
  ))(n)
}

#' Warm sequential palette for mean SST fields
zc_warm_palette <- function(n = 64L) {
  grDevices::colorRampPalette(c(
    "#2C7BB6", "#ABD9E9", "#FFFFBF", "#FDAE61", "#D7191C"
  ))(n)
}

#' Resolve a simulation list or NetCDF path into an open ncr handle
#'
#' If given an in-memory simulation list without a NetCDF file, writes a
#' temporary CF-1.8 NetCDF file via zc_write_nc_output() and marks it for cleanup.
zc_open_for_ncr <- function(sim_or_file, spinup_drop_yr = 3.0) {
  zc_require_ncr()
  if (is.character(sim_or_file) && length(sim_or_file) == 1L) {
    nc <- ncr::nc_open(sim_or_file)
    return(list(nc = nc, path = sim_or_file, temp = FALSE))
  }
  if (is.list(sim_or_file)) {
    if (!is.null(sim_or_file$nc_file) && file.exists(sim_or_file$nc_file)) {
      nc <- ncr::nc_open(sim_or_file$nc_file)
      return(list(nc = nc, path = sim_or_file$nc_file, temp = FALSE))
    }
    tmp <- tempfile(pattern = "zc_plot_", fileext = ".nc")
    zc_write_nc_output(sim_or_file, file = tmp, spinup_drop_yr = spinup_drop_yr)
    nc <- ncr::nc_open(tmp)
    return(list(nc = nc, path = tmp, temp = TRUE))
  }
  stop("'sim_or_file' must be a NetCDF file path or a result list from zc_run().",
       call. = FALSE)
}

#' Close ncr handle and delete temporary file if created
zc_close_for_ncr <- function(handle) {
  try(ncr::nc_close(handle$nc), silent = TRUE)
  if (isTRUE(handle$temp) && file.exists(handle$path)) {
    unlink(handle$path)
  }
}

#' Extract 1D ENSO index table from either a NetCDF file or a sim list
zc_read_indices_source <- function(sim_or_file) {
  if (is.list(sim_or_file) && !is.null(sim_or_file$indices)) {
    return(list(
      indices = sim_or_file$indices,
      title_suffix = if (!is.null(sim_or_file$model$params$clim_source)) {
        sprintf(" (%s climatology)", sim_or_file$model$params$clim_source)
      } else {
        ""
      }
    ))
  }
  if (is.character(sim_or_file) && length(sim_or_file) == 1L) {
    zc_require_rnetcdf()
    nc <- RNetCDF::open.nc(sim_or_file)
    on.exit(RNetCDF::close.nc(nc), add = TRUE)
    t_days <- as.numeric(RNetCDF::var.get.nc(nc, "time", unpack = TRUE))
    cal    <- zc_nc_att_or(nc, "NC_GLOBAL", "calendar", "standard")
    dy_yr  <- if (identical(cal, "360_day")) 360.0 else 365.0
    clim_s <- zc_nc_att_or(nc, "NC_GLOBAL", "clim_source", "")
    df <- data.frame(
      time_yr = t_days / dy_yr,
      nino3   = as.numeric(RNetCDF::var.get.nc(nc, "nino3",   unpack = TRUE)),
      nino34  = as.numeric(RNetCDF::var.get.nc(nc, "nino34",  unpack = TRUE)),
      nino4   = as.numeric(RNetCDF::var.get.nc(nc, "nino4",   unpack = TRUE)),
      nino12  = as.numeric(RNetCDF::var.get.nc(nc, "nino12",  unpack = TRUE)),
      wwv     = as.numeric(RNetCDF::var.get.nc(nc, "wwv",     unpack = TRUE)),
      h_west  = as.numeric(RNetCDF::var.get.nc(nc, "h_west",  unpack = TRUE)),
      h_east  = as.numeric(RNetCDF::var.get.nc(nc, "h_east",  unpack = TRUE)),
      taux_cp = as.numeric(RNetCDF::var.get.nc(nc, "taux_cp", unpack = TRUE))
    )
    return(list(
      indices = df,
      title_suffix = if (nzchar(clim_s)) sprintf(" (%s climatology)", clim_s) else ""
    ))
  }
  stop("'sim_or_file' must be a NetCDF file path or a result list from zc_run().",
       call. = FALSE)
}

#' Compute symmetric pretty contour levels centered at zero covering full data range
zc_sym_levels <- function(vals, min_lim = 2.0, nlevels = 12L) {
  mx <- suppressWarnings(max(abs(vals), na.rm = TRUE))
  lim <- max(min_lim, if (is.finite(mx)) mx else min_lim)
  # Use pretty() on [0, lim] so step sizes are clean round numbers and max(lev) >= lim
  pos <- pretty(c(0.0, lim), n = max(3L, as.integer(nlevels %/% 2L)))
  pos <- pos[pos > 0.0]
  if (length(pos) == 0L) pos <- lim
  if (max(pos) < lim) {
    step <- if (length(pos) >= 2L) pos[2L] - pos[1L] else pos[1L]
    pos <- c(pos, max(pos) + step)
  }
  c(-rev(pos), 0.0, pos)
}

#' Plot ENSO time series, recharge-discharge index, power spectrum, and phase-locking
#'
#' Accepts either a simulation list from zc_run() or a CF-1.8 NetCDF output path.
#'
#' @param sim_or_file Simulation output list from zc_run() or NetCDF file path.
#' @param spinup_drop_yr Initial years to exclude from spectral/phase statistics (default 3).
#' @param file Optional PNG file path; if NULL, draws to active graphics device.
#' @param width PNG width in inches (default 11).
#' @param height PNG height in inches (default 8.5).
zc_plot_timeseries <- function(sim_or_file, spinup_drop_yr = 3.0, file = NULL,
                               width = 11, height = 8.5) {
  if (!is.null(file)) {
    grDevices::png(file, width = width, height = height, units = "in", res = 150)
    on.exit(grDevices::dev.off(), add = TRUE)
  }

  src  <- zc_read_indices_source(sim_or_file)
  idx  <- src$indices
  t_yr <- idx$time_yr
  n3   <- idx$nino3
  n34  <- idx$nino34
  wwv  <- idx$wwv

  keep <- which(t_yr > spinup_drop_yr)
  if (length(keep) < 24L) keep <- seq_along(t_yr)

  if (is.null(file)) {
    op <- graphics::par(no.readonly = TRUE)
    on.exit(graphics::par(op), add = TRUE)
  }

  graphics::layout(matrix(c(1, 1, 2, 2, 3, 4), nrow = 3, byrow = TRUE),
                   heights = c(1.15, 0.95, 1.0))

  # --- Panel 1: Nino 3 & Nino 3.4 SST anomalies ---
  graphics::par(mar = c(3.2, 4.5, 2.5, 1.5))
  ylim1 <- range(c(n3, n34, -2.5, 2.5), na.rm = TRUE) * 1.1
  graphics::plot(t_yr, n3, type = "n", ylim = ylim1,
                 xlab = "", ylab = "SST Anomaly (deg C)",
                 main = paste0("Zebiak-Cane (1987) Coupled Model: ENSO Indices", src$title_suffix))
  graphics::grid(col = "gray88")
  graphics::abline(h = c(-0.5, 0, 0.5), lty = c(3, 1, 3), col = c("steelblue", "gray40", "firebrick"))

  graphics::polygon(c(t_yr, rev(t_yr)), c(pmax(n3, 0.0), rep(0.0, length(t_yr))),
                    col = grDevices::adjustcolor("#DE2D26", alpha.f = 0.25), border = NA)
  graphics::polygon(c(t_yr, rev(t_yr)), c(pmin(n3, 0.0), rep(0.0, length(t_yr))),
                    col = grDevices::adjustcolor("#2171B5", alpha.f = 0.25), border = NA)

  graphics::lines(t_yr, n3,  col = "#B2182B", lwd = 1.8)
  graphics::lines(t_yr, n34, col = "#252525", lwd = 1.2, lty = 2)
  graphics::legend("topright", legend = c("Nino 3 (150W-90W)", "Nino 3.4 (170W-120W)"),
                   col = c("#B2182B", "#252525"), lwd = c(1.8, 1.2), lty = c(1, 2),
                   bg = "white", cex = 0.85)

  # --- Panel 2: Warm Water Volume (Recharge-Discharge Oscillator) ---
  graphics::par(mar = c(4.2, 4.5, 2.2, 1.5))
  ylim2 <- range(c(wwv, idx$h_west, idx$h_east, -30, 30), na.rm = TRUE) * 1.08
  graphics::plot(t_yr, wwv, type = "l", col = "#1B7837", lwd = 1.8, ylim = ylim2,
                 xlab = "Model Year", ylab = "Equatorial h' (m)",
                 main = "Equatorial Warm Water Volume (5S-5N Mean Thermocline Anomaly)")
  graphics::grid(col = "gray88")
  graphics::abline(h = 0, col = "gray40")
  graphics::lines(t_yr, idx$h_west, col = grDevices::adjustcolor("#762A83", 0.75), lwd = 1.0, lty = 2)
  graphics::lines(t_yr, idx$h_east, col = grDevices::adjustcolor("#E66101", 0.75), lwd = 1.0, lty = 3)
  graphics::lines(t_yr, wwv, col = "#1B7837", lwd = 1.9)
  graphics::legend("topright",
                   legend = c("Basin WWV", "West Pac h' (130E-180)", "East Pac h' (150W-90W)"),
                   col = c("#1B7837", "#762A83", "#E66101"),
                   lwd = c(1.9, 1.0, 1.0), lty = c(1, 2, 3), bg = "white", cex = 0.82)

  # --- Panel 3: Nino 3 Power Spectrum ---
  graphics::par(mar = c(4.2, 4.5, 2.2, 1.2))
  n3_sub <- n3[keep] - mean(n3[keep], na.rm = TRUE)
  n_len  <- length(n3_sub)
  dt_yr  <- stats::median(diff(t_yr))
  hann   <- 0.5 * (1.0 - cos(2.0 * pi * (seq_len(n_len) - 1L) / (n_len - 1L)))
  psd    <- (Mod(stats::fft(n3_sub * hann))^2) / sum(hann^2)
  freqs  <- (0:(n_len - 1L)) / (n_len * dt_yr)
  valid  <- which(freqs >= (1.0 / 12.0) & freqs <= 1.2)
  periods <- 1.0 / freqs[valid]
  pwr     <- psd[valid]

  graphics::plot(periods, pwr, type = "l", lwd = 2.0, col = "#08519C",
                 xlim = c(0.8, 10.0), log = "x",
                 xlab = "Period (years, log scale)", ylab = "Spectral Power",
                 main = "Nino 3 Power Spectrum")
  graphics::rect(2.0, graphics::par("usr")[3L], 7.0, graphics::par("usr")[4L],
                 col = grDevices::adjustcolor("gold", alpha.f = 0.18), border = NA)
  graphics::lines(periods, pwr, lwd = 2.0, col = "#08519C")
  dom_p <- periods[which.max(pwr)]
  graphics::abline(v = dom_p, col = "#B2182B", lty = 2)
  graphics::mtext(sprintf("Peak = %.2f yr", dom_p), side = 3, line = -1.4,
                  adj = 0.96, col = "#B2182B", cex = 0.85, font = 2)
  graphics::grid(col = "gray88")

  # --- Panel 4: Lagged Cross-Correlation WWV -> Nino 3 ---
  graphics::par(mar = c(4.2, 4.5, 2.2, 1.5))
  cc <- stats::ccf(wwv[keep], n3[keep], lag.max = 24L, plot = FALSE, na.action = stats::na.pass)
  lags_m <- as.numeric(cc$lag) * (dt_yr * 12.0)
  graphics::plot(lags_m, as.numeric(cc$acf), type = "h", lwd = 2.5,
                 col = ifelse(cc$acf >= 0, "#1B7837", "#762A83"),
                 ylim = c(-1, 1),
                 xlab = "Lag (months; negative = WWV leads Nino 3)",
                 ylab = "Correlation r",
                 main = "Recharge Oscillator Lag Correlation (WWV vs Nino 3)")
  graphics::grid(col = "gray88")
  graphics::abline(h = 0, v = 0, col = c("gray40", "gray40"), lty = c(1, 2))
  best <- which.max(cc$acf)
  graphics::points(lags_m[best], cc$acf[best], pch = 19, col = "#B2182B", cex = 1.1)
  graphics::mtext(sprintf("Max r = %.2f at %+.0f mo", cc$acf[best], lags_m[best]),
                  side = 3, line = -1.4, adj = 0.04, col = "#B2182B", cex = 0.85, font = 2)
}

#' Plot equatorial Hovmoller diagrams of SST', h', and tau_x' using ncr::nc_hovmoeller
#'
#' @param sim_or_file NetCDF file path or simulation output list from zc_run().
#' @param year_range Length-2 numeric vector c(y_start, y_end) in model years;
#'   defaults to last 15 years.
#' @param lat Equatorial latitude slice (default 0 deg).
#' @param file Optional PNG file path.
#' @param width PNG width in inches (default 13).
#' @param height PNG height in inches (default 7.0).
zc_plot_hovmoller <- function(sim_or_file, year_range = NULL, lat = 0.0,
                              file = NULL, width = NULL, height = 7.0) {
  h <- zc_open_for_ncr(sim_or_file)
  on.exit(zc_close_for_ncr(h), add = TRUE)
  nc <- h$nc

  # Determine whether thermocline anomaly h' is present (omitted in forced_atm runs)
  run_mode <- zc_nc_att_or(nc$env$handle, "NC_GLOBAL", "run_mode", "coupled")
  has_h <- ("h_anom" %in% names(nc$meta$vars)) && !identical(run_mode, "forced_atm")
  if (is.null(width)) width <- if (has_h) 13.0 else 9.5

  if (!is.null(file)) {
    grDevices::png(file, width = width, height = height, units = "in", res = 150)
    on.exit(grDevices::dev.off(), add = TRUE)
  } else {
    op <- graphics::par(no.readonly = TRUE)
    on.exit(graphics::par(op), add = TRUE)
  }

  # Resolve time subset indices from NetCDF time coordinate
  t_vals <- nc$meta$dims$time$vals
  cal    <- zc_nc_att_or(nc$env$handle, "NC_GLOBAL", "calendar", "standard")
  dy_yr  <- if (identical(cal, "360_day")) 360.0 else 365.0
  t_yr   <- t_vals / dy_yr
  if (is.null(year_range)) {
    y_end   <- max(t_yr)
    y_start <- max(min(t_yr), y_end - 15.0)
    year_range <- c(y_start, y_end)
  }
  sel <- which(t_yr >= year_range[1L] & t_yr <= year_range[2L])
  if (length(sel) < 2L) sel <- seq_along(t_yr)
  t_spec <- I(sel)

  # Precompute symmetric levels per variable for balanced blue-white-red shading
  sT   <- ncr::nc_slice(nc, var = "ssta", lat = lat, time = t_spec)
  st   <- ncr::nc_slice(nc, var = "taux", lat = lat, time = t_spec)
  levT <- zc_sym_levels(sT$z, min_lim = 2.5,  nlevels = 15L)
  levt <- zc_sym_levels(st$z, min_lim = 0.03, nlevels = 15L)

  if (has_h) {
    sh   <- ncr::nc_slice(nc, var = "h_anom", lat = lat, time = t_spec)
    levh <- zc_sym_levels(sh$z, min_lim = 25.0, nlevels = 15L)
    graphics::par(mfrow = c(1L, 3L), mar = c(4.2, 4.5, 2.8, 5.5))
  } else {
    graphics::par(mfrow = c(1L, 2L), mar = c(4.2, 4.5, 2.8, 5.5))
  }

  ncr::nc_hovmoeller(
    nc, var = "ssta", lat = lat, time = t_spec,
    time_axis = "y", filled = TRUE, contour = TRUE,
    levels = levT, col = zc_diverging_palette,
    main = "Equatorial SST' (deg C)", xlab = "Longitude", ylab = "Time"
  )
  if (has_h) {
    ncr::nc_hovmoeller(
      nc, var = "h_anom", lat = lat, time = t_spec,
      time_axis = "y", filled = TRUE, contour = TRUE,
      levels = levh, col = zc_diverging_palette,
      main = "Equatorial Thermocline h' (m)", xlab = "Longitude", ylab = ""
    )
  }
  ncr::nc_hovmoeller(
    nc, var = "taux", lat = lat, time = t_spec,
    time_axis = "y", filled = TRUE, contour = TRUE,
    levels = levt, col = zc_diverging_palette,
    main = "Equatorial Wind Stress tau_x' (N/m^2)", xlab = "Longitude", ylab = ""
  )
}

#' Plot El Nino / La Nina spatial composites (SST + winds, h') and mean state using ncr
#'
#' Reads 2D composite and climatological fields directly from the CF-1.8 NetCDF
#' file and plots them with ncr (filled contours, contour lines, coastlines,
#' colorbars, and wind vector overlays).
#'
#' @param sim_or_file NetCDF file path or simulation output list from zc_run(save_2d = TRUE).
#' @param spinup_drop_yr Initial years excluded when building composites (if in-memory sim).
#' @param lat_range Latitude display bounds (default c(-22, 22)).
#' @param map Logical; overlay coastline map via ncr (default TRUE).
#' @param file Optional PNG file path.
#' @param width PNG width in inches (default 12.5).
#' @param height PNG height in inches (default 8.0).
zc_plot_composites <- function(sim_or_file, spinup_drop_yr = 3.0,
                               lat_range = c(-22.0, 22.0), map = TRUE,
                               file = NULL, width = 12.5, height = 8.0) {
  h <- zc_open_for_ncr(sim_or_file, spinup_drop_yr = spinup_drop_yr)
  on.exit(zc_close_for_ncr(h), add = TRUE)
  nc <- h$nc

  if (!("ssta_en" %in% names(nc$meta$vars))) {
    stop("Composite variables ('ssta_en', etc.) not found in NetCDF file; rerun with save_2d = TRUE.",
         call. = FALSE)
  }

  if (!is.null(file)) {
    grDevices::png(file, width = width, height = height, units = "in", res = 150)
    on.exit(grDevices::dev.off(), add = TRUE)
  } else {
    op <- graphics::par(no.readonly = TRUE)
    on.exit(graphics::par(op), add = TRUE)
  }

  run_mode <- zc_nc_att_or(nc$env$handle, "NC_GLOBAL", "run_mode", "coupled")
  has_h <- ("h_en" %in% names(nc$meta$vars)) && !identical(run_mode, "forced_atm")

  # Read composite slices for shared symmetric contour scales
  s_en <- ncr::nc_slice(nc, var = "ssta_en", uv = c("ua_en", "va_en"), lat = lat_range)
  s_ln <- ncr::nc_slice(nc, var = "ssta_ln", uv = c("ua_ln", "va_ln"), lat = lat_range)
  s_tm <- ncr::nc_slice(nc, var = "sst_mean", lat = lat_range)
  s_hb <- ncr::nc_slice(nc, var = "h_bar", lat = lat_range)

  levT <- zc_sym_levels(c(s_en$z, s_ln$z), min_lim = 2.0, nlevels = 13L)
  levM <- seq(20.0, 30.0, by = 1.0)
  levH <- seq(50.0, 190.0, by = 20.0)

  n_en <- zc_nc_att_or(nc$env$handle, "NC_GLOBAL", "n_elnino_samples", NA_integer_)
  n_ln <- zc_nc_att_or(nc$env$handle, "NC_GLOBAL", "n_lanina_samples", NA_integer_)
  t_en <- if (is.finite(n_en)) sprintf("El Nino Composite SST' & Winds (n=%d mo)", n_en) else "El Nino Composite SST' & Winds"
  t_ln <- if (is.finite(n_ln)) sprintf("La Nina Composite SST' & Winds (n=%d mo)", n_ln) else "La Nina Composite SST' & Winds"

  if (has_h) {
    s_he <- ncr::nc_slice(nc, var = "h_en", lat = lat_range)
    levh <- zc_sym_levels(s_he$z, min_lim = 20.0, nlevels = 13L)

    graphics::par(mfrow = c(2L, 2L), mar = c(4.0, 4.2, 2.8, 5.5))

    # Panel 1: El Nino SST' + wind vectors
    plot(s_en, filled = TRUE, contour = TRUE, map = map,
         levels = levT, col = zc_diverging_palette,
         skip = 3L, length = 0.045, main = t_en,
         xlab = "Longitude", ylab = "Latitude")
    graphics::abline(h = 0, lty = 3, col = "gray40")

    # Panel 2: El Nino thermocline depth anomaly h'
    plot(s_he, filled = TRUE, contour = TRUE, map = map,
         levels = levh, col = zc_diverging_palette,
         main = "El Nino Composite Thermocline h' (m)",
         xlab = "Longitude", ylab = "Latitude")
    graphics::abline(h = 0, lty = 3, col = "gray40")

    # Panel 3: La Nina SST' + wind vectors
    plot(s_ln, filled = TRUE, contour = TRUE, map = map,
         levels = levT, col = zc_diverging_palette,
         skip = 3L, length = 0.045, main = t_ln,
         xlab = "Longitude", ylab = "Latitude")
    graphics::abline(h = 0, lty = 3, col = "gray40")

    # Panel 4: Mean state SST (shaded) + h_bar (contours)
    plot(s_tm, filled = TRUE, contour = FALSE, map = map,
         levels = levM, col = zc_warm_palette,
         main = "Prescribed Mean State: SST (C) & h_bar (m)",
         xlab = "Longitude", ylab = "Latitude")
    plot(s_hb, filled = FALSE, contour = TRUE, add = TRUE,
         levels = levH, col = "black", lwd = 1.1)
    graphics::abline(h = 0, lty = 3, col = "gray35")
  } else {
    # Standalone forced_atm mode: omit unstepped h' panel
    graphics::par(mfrow = c(2L, 1L), mar = c(4.2, 4.4, 2.8, 5.6))

    plot(s_en, filled = TRUE, contour = TRUE, map = map,
         levels = levT, col = zc_diverging_palette,
         skip = 3L, length = 0.045, main = t_en,
         xlab = "Longitude", ylab = "Latitude")
    graphics::abline(h = 0, lty = 3, col = "gray40")

    plot(s_ln, filled = TRUE, contour = TRUE, map = map,
         levels = levT, col = zc_diverging_palette,
         skip = 3L, length = 0.045, main = t_ln,
         xlab = "Longitude", ylab = "Latitude")
    graphics::abline(h = 0, lty = 3, col = "gray40")
  }
}

#' Plot global tropical atmospheric responses for El Nino and La Nina composites using ncr
#'
#' Visualizes the global Gill (1980) + Zebiak (1986) first-baroclinic-mode
#' atmospheric response across the full tropical belt (0-360 E, 40 S-40 N):
#' surface geopotential anomaly p_a' (m^2/s^2, shaded + contours) overlaid with
#' global surface wind vectors (u_a', v_a') and coastlines.
#'
#' @param sim_or_file NetCDF file path or simulation output list from zc_run(save_2d = TRUE).
#' @param spinup_drop_yr Initial years excluded when building composites (if in-memory sim).
#' @param lat_range Latitude display bounds (default c(-36, 36)).
#' @param map Logical; overlay global coastlines via ncr (default TRUE).
#' @param file Optional PNG file path.
#' @param width PNG width in inches (default 12.5).
#' @param height PNG height in inches (default 7.8).
zc_plot_global_atm_composites <- function(sim_or_file, spinup_drop_yr = 3.0,
                                          lat_range = c(-36.0, 36.0), map = TRUE,
                                          file = NULL, width = 12.5, height = 7.8) {
  h <- zc_open_for_ncr(sim_or_file, spinup_drop_yr = spinup_drop_yr)
  on.exit(zc_close_for_ncr(h), add = TRUE)
  nc <- h$nc

  if (!("pa_atm_en" %in% names(nc$meta$vars)) || !("ua_atm_en" %in% names(nc$meta$vars))) {
    stop("Global atmospheric composite variables ('pa_atm_en', 'ua_atm_en', ...) not found in NetCDF file.",
         call. = FALSE)
  }

  if (!is.null(file)) {
    grDevices::png(file, width = width, height = height, units = "in", res = 150)
    on.exit(grDevices::dev.off(), add = TRUE)
  } else {
    op <- graphics::par(no.readonly = TRUE)
    on.exit(graphics::par(op), add = TRUE)
  }

  s_en <- ncr::nc_slice(nc, var = "pa_atm_en", uv = c("ua_atm_en", "va_atm_en"), lat = lat_range)
  s_ln <- ncr::nc_slice(nc, var = "pa_atm_ln", uv = c("ua_atm_ln", "va_atm_ln"), lat = lat_range)

  levP <- zc_sym_levels(c(s_en$z, s_ln$z), min_lim = 50.0, nlevels = 15L)

  n_en <- zc_nc_att_or(nc$env$handle, "NC_GLOBAL", "n_elnino_samples", NA_integer_)
  n_ln <- zc_nc_att_or(nc$env$handle, "NC_GLOBAL", "n_lanina_samples", NA_integer_)
  t_en <- if (is.finite(n_en)) {
    sprintf("El Nino Global Atmospheric Response: Geopotential p_a' (m^2/s^2) & Winds (n=%d mo)", n_en)
  } else {
    "El Nino Global Atmospheric Response: Geopotential p_a' (m^2/s^2) & Winds"
  }
  t_ln <- if (is.finite(n_ln)) {
    sprintf("La Nina Global Atmospheric Response: Geopotential p_a' (m^2/s^2) & Winds (n=%d mo)", n_ln)
  } else {
    "La Nina Global Atmospheric Response: Geopotential p_a' (m^2/s^2) & Winds"
  }

  graphics::par(mfrow = c(2L, 1L), mar = c(4.3, 4.4, 2.8, 5.8))

  plot(s_en, filled = TRUE, contour = TRUE, map = map,
       levels = levP, col = zc_diverging_palette,
       skip = 2L, length = 0.045, main = t_en,
       xlab = "Longitude", ylab = "Latitude")
  graphics::abline(h = 0, lty = 3, col = "gray35")

  plot(s_ln, filled = TRUE, contour = TRUE, map = map,
       levels = levP, col = zc_diverging_palette,
       skip = 2L, length = 0.045, main = t_ln,
       xlab = "Longitude", ylab = "Latitude")
  graphics::abline(h = 0, lty = 3, col = "gray35")
}

#' Plot an arbitrary 2D time slice from any CF NetCDF file (simulation or forcing) using ncr
#'
#' @param nc_file Path to NetCDF file (e.g. output/zc_sim.nc or ERSST_v5_atm_256_clm.nc).
#' @param var Scalar variable name (e.g. "ssta", "sst", "h_anom").
#' @param time Time index or value passed to ncr::nc_slice (default I(1L)).
#' @param uv Optional length-2 character vector of vector variables c("ua", "va").
#' @param lon Optional longitude range (e.g. c(120, 285)).
#' @param lat Optional latitude range (e.g. c(-30, 30)).
#' @param map Logical; overlay coastlines via ncr (default TRUE).
#' @param col Color palette function or hcl palette name.
#' @param file Optional PNG file path.
#' @param width PNG width in inches.
#' @param height PNG height in inches.
#' @param ... Additional arguments passed to plot.ncr_slice().
zc_plot_snapshot <- function(nc_file, var = "ssta", time = I(1L), uv = NULL,
                             lon = NULL, lat = NULL, map = TRUE,
                             col = zc_diverging_palette,
                             file = NULL, width = 9.5, height = 5.5, ...) {
  zc_require_ncr()
  nc <- ncr::nc_open(nc_file)
  on.exit(ncr::nc_close(nc), add = TRUE)

  if (!is.null(file)) {
    grDevices::png(file, width = width, height = height, units = "in", res = 150)
    on.exit(grDevices::dev.off(), add = TRUE)
  }

  s <- ncr::nc_slice(nc, var = var, uv = uv, lon = lon, lat = lat, time = time)
  plot(s, filled = TRUE, contour = TRUE, map = map, col = col, ...)
  invisible(s)
}
