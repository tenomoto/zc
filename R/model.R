# ==============================================================================
# Zebiak & Cane (1987) Coupled Ocean-Atmosphere Model
# High-Level Coupled Model Driver & ENSO Diagnostics (Base R)
# ==============================================================================

#' Initialize a complete Zebiak-Cane (1987) coupled ocean-atmosphere model
#'
#' Builds grids, pre-factors the Gill (1980) atmospheric solver, initializes the
#' Cane-Patton (1984) long-wave ocean solver, and spins up the 12-month seasonal
#' climatology.
#'
#' @param params Parameter list from zc_parameters().
#' @param spinup_years Years to spin up climatological mean ocean circulation.
#' @param verbose Logical; print initialization progress.
#' @return A model list ready to pass to zc_run().
zc_init <- function(params = zc_parameters(), spinup_years = 4L, verbose = TRUE) {
  if (verbose) message("Initializing Zebiak-Cane (1987) model...")
  t0 <- proc.time()[3L]

  grid       <- zc_grid(params)
  atm_solver <- zc_init_atmosphere(params, grid)
  oc_init    <- zc_init_ocean(params, grid)
  clim       <- zc_climatology(params, grid, oc_init$solver, spinup_years = spinup_years)

  elapsed <- proc.time()[3L] - t0
  if (verbose) {
    message(sprintf(
      "Initialized in %.2f s (clim=%s, cal=%s, mask=%s | Ocean: %dx%d, SST: %dx%d, Atmos: %dx%d, dt=%.1fd)",
      elapsed, params$clim_source, params$calendar,
      if (is.null(grid$mask_sst)) "rect" else "nc",
      grid$nx_o, grid$ny_o, grid$nx_s, grid$ny_s,
      grid$nx_a, grid$ny_a, params$dt_days
    ))
  }

  list(
    params       = params,
    grid         = grid,
    atm_solver   = atm_solver,
    ocean_solver = oc_init$solver,
    clim         = clim
  )
}

#' Compute standard ENSO indices from current model fields
#'
#' @param T_anom SST anomaly matrix (ny_s x nx_s), deg C.
#' @param h_s Thermocline depth anomaly matrix (ny_s x nx_s), m.
#' @param tau_x_o Zonal wind stress anomaly on ocean grid (ny_o x nx_o), N m^-2.
#' @param grid Grid list from zc_grid().
#' @return Named numeric vector of ENSO indices.
zc_nino_indices <- function(T_anom, h_s, tau_x_o, grid) {
  tau_x_s <- tau_x_o[grid$idx_y_s_in_o, , drop = FALSE]
  lon_mat <- matrix(rep(grid$lon_s, each = grid$ny_s), nrow = grid$ny_s, ncol = grid$nx_s)
  lat_mat <- matrix(rep(grid$lat_s, times = grid$nx_s), nrow = grid$ny_s, ncol = grid$nx_s)
  sea_s   <- if (!is.null(grid$mask_sst)) (grid$mask_sst >= 0.5) else TRUE

  eq5       <- sea_s & (abs(lat_mat) <= 5.0)
  mask_west <- eq5 & (lon_mat >= 130.0 & lon_mat <= 180.0)
  mask_east <- eq5 & (lon_mat >= 210.0 & lon_mat <= 270.0)
  mask_cp   <- eq5 & (lon_mat >= 160.0 & lon_mat <= 220.0)

  safe_mean <- function(x) if (length(x) > 0L) mean(x, na.rm = TRUE) else NA_real_

  c(
    nino3   = safe_mean(T_anom[grid$mask_nino3]),
    nino34  = safe_mean(T_anom[grid$mask_nino34]),
    nino4   = safe_mean(T_anom[grid$mask_nino4]),
    nino12  = safe_mean(T_anom[grid$mask_nino12]),
    wwv     = safe_mean(h_s[eq5]),
    h_west  = safe_mean(h_s[mask_west]),
    h_east  = safe_mean(h_s[mask_east]),
    taux_cp = safe_mean(tau_x_s[mask_cp])
  )
}

#' Run a coupled or forced Zebiak-Cane (1987) simulation
#'
#' Supports coupled ENSO runs ("coupled"), observed-SST forced atmosphere runs
#' ("forced_atm"), and observed-wind forced ocean runs ("forced_ocn"), with
#' optional CF-1.8 NetCDF output and restart files via RNetCDF.
#'
#' @param model Initialized model object from zc_init().
#' @param n_years Duration of simulation in model years.
#' @param init_pert Initial perturbation type: "wwb", "sst", or "none".
#' @param pert_amp Amplitude of initial perturbation (N m^-2 for "wwb", deg C for "sst").
#' @param pert_months Duration in months of initial "wwb" forcing (default 4).
#' @param save_every_days Output sampling interval in days (default 30 = monthly).
#' @param save_2d Logical; if TRUE, store full 2D snapshots of T, h, u_a, v_a, tau_x, tau_y.
#' @param seed Optional RNG seed for reproducible stochastic wind noise.
#' @param run_mode Optional override for params$run_mode ("coupled", "forced_atm", "forced_ocn").
#' @param out_nc_file Optional path to write CF-1.8 NetCDF output (defaults to params$out_nc_file).
#' @param restart_in Optional NetCDF restart file path to initialize state.
#' @param restart_out Optional NetCDF restart file path to save final state.
#' @param spinup_drop_yr Initial years dropped when computing NetCDF composites (default 3).
#' @param verbose Logical; print progress updates.
#' @return A list containing time series, Hovmoller arrays, optional 2D histories,
#'         optional nc_file path, and final model state.
zc_run <- function(model,
                   n_years = 40,
                   init_pert = c("wwb", "sst", "none"),
                   pert_amp = 0.03,
                   pert_months = 4,
                   save_every_days = 30.0,
                   save_2d = TRUE,
                   seed = 42L,
                   run_mode = NULL,
                   out_nc_file = NULL,
                   restart_in = NULL,
                   restart_out = NULL,
                   spinup_drop_yr = 3.0,
                   verbose = TRUE) {
  init_pert <- match.arg(init_pert)
  if (!is.null(seed)) set.seed(seed)

  params <- model$params
  grid   <- model$grid
  clim   <- model$clim

  mode <- if (!is.null(run_mode)) run_mode else params$run_mode
  mode <- match.arg(mode, c("coupled", "forced_atm", "forced_ocn"))
  nc_out <- if (!is.null(out_nc_file)) out_nc_file else params$out_nc_file

  n_steps <- as.integer(round(n_years * params$days_year / params$dt_days))
  save_stride <- max(1L, as.integer(round(save_every_days / params$dt_days)))
  n_save <- n_steps %/% save_stride

  # Real calendar origin (for standard calendar & CF NetCDF time axis)
  start_str   <- if (!is.null(params$start_date) && nzchar(params$start_date)) params$start_date else "1970-01-01"
  start_posix <- as.POSIXct(paste0(start_str, " 00:00:00"), tz = "UTC")
  use_greg    <- identical(params$calendar, "standard")

  # Initialize anomaly states (optionally from NetCDF restart)
  oc_state <- zc_init_ocean(params, grid)$state
  T_anom   <- matrix(0.0, nrow = grid$ny_s, ncol = grid$nx_s)
  if (!is.null(restart_in)) {
    rst <- zc_read_restart_nc(restart_in)
    oc_state$h_o <- rst$h_o
    oc_state$u_c <- rst$u_c
    oc_state$v_c <- rst$v_c
    oc_state$h_s <- rst$h_o[grid$idx_y_s_in_o, , drop = FALSE]
    T_anom       <- rst$T_anom
  }

  # Optional time-varying observed forcing for forced_atm / forced_ocn modes
  obs_sst_a <- NULL; obs_sst_s <- NULL
  obs_u_a   <- NULL; obs_v_a   <- NULL
  if (mode == "forced_atm") {
    if (is.null(params$sst_obs_file) || !file.exists(params$sst_obs_file)) {
      stop("run_mode = 'forced_atm' requires a valid params$sst_obs_file.", call. = FALSE)
    }
    obs_sst_a <- zc_load_forcing_nc(params$sst_obs_file, params$sst_obs_var,
                                    grid$lon_a, grid$lat_a, periodic_lon = TRUE,
                                    coord_file = params$grid_nc_file, fill_na = "zero")
    obs_sst_s <- zc_load_forcing_nc(params$sst_obs_file, params$sst_obs_var,
                                    grid$lon_s, grid$lat_s, periodic_lon = FALSE,
                                    coord_file = params$grid_nc_file, fill_na = "zero")
  } else if (mode == "forced_ocn") {
    if (is.null(params$u_obs_file) || !file.exists(params$u_obs_file) ||
        is.null(params$v_obs_file) || !file.exists(params$v_obs_file)) {
      stop("run_mode = 'forced_ocn' requires valid params$u_obs_file and params$v_obs_file.",
           call. = FALSE)
    }
    obs_u_a <- zc_load_forcing_nc(params$u_obs_file, params$u_obs_var,
                                  grid$lon_a, grid$lat_a, periodic_lon = TRUE,
                                  coord_file = params$grid_nc_file, fill_na = "zero")
    obs_v_a <- zc_load_forcing_nc(params$v_obs_file, params$v_obs_var,
                                  grid$lon_a, grid$lat_a, periodic_lon = TRUE,
                                  coord_file = params$grid_nc_file, fill_na = "zero")
  }

  # Precompute spatial patterns for initial perturbation & optional wind noise
  LON_o <- matrix(rep(grid$lon_o, each = grid$ny_o), nrow = grid$ny_o, ncol = grid$nx_o)
  LAT_o <- matrix(rep(grid$lat_o, times = grid$nx_o), nrow = grid$ny_o, ncol = grid$nx_o)
  wwb_pat_o <- exp(-((LON_o - 175.0) / 28.0)^2 - (LAT_o / 7.0)^2)
  pert_steps <- as.integer(round(pert_months * 30.0 / params$dt_days))

  if (mode == "coupled" && init_pert == "sst" && is.null(restart_in)) {
    LON_s <- matrix(rep(grid$lon_s, each = grid$ny_s), nrow = grid$ny_s, ncol = grid$nx_s)
    LAT_s <- matrix(rep(grid$lat_s, times = grid$nx_s), nrow = grid$ny_s, ncol = grid$nx_s)
    T_anom <- pert_amp * exp(-((LON_s - 235.0) / 30.0)^2 - (LAT_s / 5.0)^2)
    if (!is.null(grid$mask_sst)) T_anom <- T_anom * grid$mask_sst
  }

  # Optional AR(1) red-noise westerly wind burst state
  noise_val <- 0.0
  noise_phi <- if (params$noise_tau_days > 0.0) {
    exp(-params$dt_days / params$noise_tau_days)
  } else {
    0.0
  }
  noise_sd_innov <- params$noise_amp * sqrt(max(0.0, 1.0 - noise_phi^2))

  # Preallocate diagnostics
  time_yr   <- numeric(n_save)
  time_days <- numeric(n_save)
  month_cal <- integer(n_save)
  idx_mat   <- matrix(0.0, nrow = n_save, ncol = 8L)
  colnames(idx_mat) <- c("nino3", "nino34", "nino4", "nino12",
                         "wwv", "h_west", "h_east", "taux_cp")

  hov_T    <- matrix(0.0, nrow = n_save, ncol = grid$nx_s)
  hov_h    <- matrix(0.0, nrow = n_save, ncol = grid$nx_s)
  hov_taux <- matrix(0.0, nrow = n_save, ncol = grid$nx_s)

  T_hist        <- if (save_2d) array(0.0, dim = c(grid$ny_s, grid$nx_s, n_save)) else NULL
  h_hist        <- if (save_2d) array(0.0, dim = c(grid$ny_s, grid$nx_s, n_save)) else NULL
  ua_hist       <- if (save_2d) array(0.0, dim = c(grid$ny_s, grid$nx_s, n_save)) else NULL
  va_hist       <- if (save_2d) array(0.0, dim = c(grid$ny_s, grid$nx_s, n_save)) else NULL
  taux_hist     <- if (save_2d) array(0.0, dim = c(grid$ny_s, grid$nx_s, n_save)) else NULL
  tauy_hist     <- if (save_2d) array(0.0, dim = c(grid$ny_s, grid$nx_s, n_save)) else NULL
  ua_atm_hist   <- if (save_2d) array(0.0, dim = c(grid$ny_a, grid$nx_a, n_save)) else NULL
  va_atm_hist   <- if (save_2d) array(0.0, dim = c(grid$ny_a, grid$nx_a, n_save)) else NULL
  pa_atm_hist   <- if (save_2d && mode != "forced_ocn") array(0.0, dim = c(grid$ny_a, grid$nx_a, n_save)) else NULL
  conv_atm_hist <- if (save_2d && mode != "forced_ocn") array(0.0, dim = c(grid$ny_a, grid$nx_a, n_save)) else NULL

  eq_rows_s <- which(abs(grid$lat_s) <= 2.0)

  t0 <- proc.time()[3L]
  save_idx <- 0L
  atm <- NULL

  for (step in seq_len(n_steps)) {
    day_total <- (step - 0.5) * params$dt_days
    cur_posix <- start_posix + day_total * params$sec_day
    if (use_greg) {
      lt <- as.POSIXlt(cur_posix, tz = "UTC")
      day_yr  <- as.numeric(lt$yday) + (lt$hour + lt$min / 60.0) / 24.0
      mon_now <- as.integer(lt$mon + 1L)
    } else {
      day_yr  <- day_total %% params$days_year
      mon_now <- min(12L, as.integer(floor(day_yr / 30.0)) + 1L)
    }
    clim_now <- zc_interp_clim(clim, day_yr, params)

    if (mode == "forced_atm") {
      # Prescribed observed SST anomalies -> Gill atmosphere response
      T_anom_a <- zc_interp_forcing(obs_sst_a, cur_posix)
      T_anom   <- zc_interp_forcing(obs_sst_s, cur_posix)
      if (!is.null(grid$mask_sst)) T_anom <- T_anom * grid$mask_sst
      atm <- zc_step_atmosphere(
        T_anom     = T_anom,
        T_bar_s    = clim_now$T_bar_s,
        u_a_bar    = clim_now$u_a_bar,
        v_a_bar    = clim_now$v_a_bar,
        c_bar      = clim_now$c_bar_a,
        atm_solver = model$atm_solver,
        grid       = grid,
        params     = params,
        T_anom_a   = T_anom_a,
        T_bar_a    = clim_now$T_bar_a
      )
      tau_x_o <- atm$tau_x_o
      tau_y_o <- atm$tau_y_o
    } else if (mode == "forced_ocn") {
      # Prescribed observed wind anomalies -> bulk wind stress -> ocean + SST
      u_a <- zc_interp_forcing(obs_u_a, cur_posix)
      v_a <- zc_interp_forcing(obs_v_a, cur_posix)
      spd_bar <- sqrt(clim_now$u_a_bar^2 + clim_now$v_a_bar^2)
      u_tot   <- clim_now$u_a_bar + u_a
      v_tot   <- clim_now$v_a_bar + v_a
      spd_tot <- sqrt(u_tot^2 + v_tot^2)
      coef_tau <- params$coupling_mu * params$rho_a * params$c_drag
      tau_x_a  <- coef_tau * (spd_tot * u_tot - spd_bar * clim_now$u_a_bar)
      tau_y_a  <- coef_tau * (spd_tot * v_tot - spd_bar * clim_now$v_a_bar)
      tau_x_o  <- (grid$W_y_a2o %*% tau_x_a) %*% t(grid$W_x_a2o)
      tau_y_o  <- (grid$W_y_a2o %*% tau_y_a) %*% t(grid$W_x_a2o)
      atm <- list(u_a = u_a, v_a = v_a, tau_x_o = tau_x_o, tau_y_o = tau_y_o)

      oc_state <- zc_step_ocean(oc_state, tau_x_o, tau_y_o, model$ocean_solver, grid, params)
      T_anom   <- zc_step_sst(T_anom, oc_state$h_s, oc_state$u1_s, oc_state$v1_s,
                              oc_state$w1_s, clim_now, grid, params)
    } else {
      # 1. Atmospheric response to current SST anomaly
      atm <- zc_step_atmosphere(
        T_anom     = T_anom,
        T_bar_s    = clim_now$T_bar_s,
        u_a_bar    = clim_now$u_a_bar,
        v_a_bar    = clim_now$v_a_bar,
        c_bar      = clim_now$c_bar_a,
        atm_solver = model$atm_solver,
        grid       = grid,
        params     = params
      )

      tau_x_o <- atm$tau_x_o
      tau_y_o <- atm$tau_y_o

      # Add initial westerly wind burst perturbation during first pert_months
      if (init_pert == "wwb" && step <= pert_steps && is.null(restart_in)) {
        tau_x_o <- tau_x_o + pert_amp * wwb_pat_o
      }

      # Add optional stochastic wind stress noise
      if (params$noise_amp > 0.0) {
        noise_val <- noise_phi * noise_val + rnorm(1L, mean = 0.0, sd = noise_sd_innov)
        tau_x_o <- tau_x_o + noise_val * wwb_pat_o
      }

      # 2. Ocean dynamics + surface Ekman layer response to wind stress anomaly
      oc_state <- zc_step_ocean(
        state   = oc_state,
        tau_x_o = tau_x_o,
        tau_y_o = tau_y_o,
        solver  = model$ocean_solver,
        grid    = grid,
        params  = params
      )

      # 3. Nonlinear SST anomaly equation
      T_anom <- zc_step_sst(
        T_anom   = T_anom,
        h_s      = oc_state$h_s,
        u1_s     = oc_state$u1_s,
        v1_s     = oc_state$v1_s,
        w1_s     = oc_state$w1_s,
        clim_now = clim_now,
        grid     = grid,
        params   = params
      )
    }

    # Guard against numerical blow-up
    if (!all(is.finite(T_anom))) {
      stop(sprintf("Numerical instability detected at step %d (year %.2f).",
                   step, day_total / params$days_year))
    }

    # 4. Save diagnostics
    if (step %% save_stride == 0L) {
      save_idx <- save_idx + 1L
      time_days[save_idx] <- step * params$dt_days
      time_yr[save_idx]   <- time_days[save_idx] / params$days_year
      month_cal[save_idx] <- mon_now

      idx_mat[save_idx, ] <- zc_nino_indices(T_anom, oc_state$h_s, tau_x_o, grid)

      tau_x_s <- tau_x_o[grid$idx_y_s_in_o, , drop = FALSE]
      tau_y_s <- tau_y_o[grid$idx_y_s_in_o, , drop = FALSE]
      hov_T[save_idx, ]    <- colMeans(T_anom[eq_rows_s, , drop = FALSE], na.rm = TRUE)
      hov_h[save_idx, ]    <- colMeans(oc_state$h_s[eq_rows_s, , drop = FALSE], na.rm = TRUE)
      hov_taux[save_idx, ] <- colMeans(tau_x_s[eq_rows_s, , drop = FALSE], na.rm = TRUE)

      if (save_2d) {
        T_hist[, , save_idx]    <- T_anom
        h_hist[, , save_idx]    <- oc_state$h_s
        taux_hist[, , save_idx] <- tau_x_s
        tauy_hist[, , save_idx] <- tau_y_s
        # Interpolate atmospheric winds onto SST grid for plotting & NetCDF output
        ua_s <- atm$u_a[grid$idx_y_s_in_a, , drop = FALSE] %*% t(grid$W_x_a2o)
        va_s <- atm$v_a[grid$idx_y_s_in_a, , drop = FALSE] %*% t(grid$W_x_a2o)
        ua_hist[, , save_idx] <- ua_s
        va_hist[, , save_idx] <- va_s
        # Global atmospheric grid fields (0..360, 40S..40N)
        ua_atm_hist[, , save_idx] <- atm$u_a
        va_atm_hist[, , save_idx] <- atm$v_a
        if (!is.null(pa_atm_hist) && !is.null(atm$p_a)) {
          pa_atm_hist[, , save_idx] <- atm$p_a
        }
        if (!is.null(conv_atm_hist) && !is.null(atm$conv)) {
          conv_atm_hist[, , save_idx] <- atm$conv
        }
      }

      if (verbose && (save_idx %% 120L == 0L || save_idx == n_save)) {
        message(sprintf(
          "Year %5.1f / %5.1f | Nino3 = %+5.2f C | Nino3.4 = %+5.2f C | WWV = %+5.1f m",
          time_yr[save_idx], n_years,
          idx_mat[save_idx, "nino3"], idx_mat[save_idx, "nino34"],
          idx_mat[save_idx, "wwv"]
        ))
      }
    }
  }

  elapsed <- proc.time()[3L] - t0
  if (verbose) {
    message(sprintf("Simulation complete (%s): %.1f years in %.2f s (%.1f yr/s)",
                    mode, n_years, elapsed, n_years / max(elapsed, 1e-6)))
  }

  indices <- as.data.frame(idx_mat)
  indices$time_yr   <- time_yr
  indices$time_days <- time_days
  indices$month     <- month_cal

  final_state <- list(
    T_anom   = T_anom,
    oc_state = oc_state,
    atm      = atm
  )

  res <- list(
    run_mode    = mode,
    time_yr     = time_yr,
    time_days   = time_days,
    month       = month_cal,
    indices     = indices,
    hov_T       = hov_T,
    hov_h       = hov_h,
    hov_taux    = hov_taux,
    T_hist        = T_hist,
    h_hist        = h_hist,
    ua_hist       = ua_hist,
    va_hist       = va_hist,
    taux_hist     = taux_hist,
    tauy_hist     = tauy_hist,
    ua_atm_hist   = ua_atm_hist,
    va_atm_hist   = va_atm_hist,
    pa_atm_hist   = pa_atm_hist,
    conv_atm_hist = conv_atm_hist,
    final_state = final_state,
    model       = model,
    nc_file     = NULL
  )

  if (!is.null(nc_out) && nzchar(nc_out)) {
    res$nc_file <- zc_write_nc_output(res, file = nc_out,
                                      format = params$nc_format,
                                      spinup_drop_yr = spinup_drop_yr)
    if (verbose) message("NetCDF output written to: ", res$nc_file)
  }

  if (!is.null(restart_out) && nzchar(restart_out)) {
    zc_write_restart_nc(final_state, grid, file = restart_out,
                        time_days = n_steps * params$dt_days,
                        start_date = start_str)
    if (verbose) message("Restart file written to: ", restart_out)
  }

  res
}
