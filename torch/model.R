# ==============================================================================
# Zebiak & Cane (1987) Coupled Ocean-Atmosphere Model (torch for R Backend)
# High-Level Coupled/Forced Driver, Climatology Lifting & Diagnostics
# ==============================================================================

#' Lift a climatology object (from zc_climatology) onto a torch device
zc_torch_lift_clim <- function(clim, device, dtype) {
  list(
    source     = clim$source,
    n_mon      = clim$n_mon,
    doy        = clim$doy,
    cycle_days = clim$cycle_days,
    h_bar_s    = zc_to_tensor(clim$h_bar_s, device, dtype),
    T_bar      = zc_to_tensor(clim$T_bar,   device, dtype),
    T_bar_a    = if (!is.null(clim$T_bar_a)) zc_to_tensor(clim$T_bar_a, device, dtype) else NULL,
    T_z_bar    = zc_to_tensor(clim$T_z_bar, device, dtype),
    u_a_bar    = zc_to_tensor(clim$u_a_bar, device, dtype),
    v_a_bar    = zc_to_tensor(clim$v_a_bar, device, dtype),
    c_bar_a    = zc_to_tensor(clim$c_bar_a, device, dtype),
    u1_bar     = zc_to_tensor(clim$u1_bar,  device, dtype),
    v1_bar     = zc_to_tensor(clim$v1_bar,  device, dtype),
    w1_bar     = zc_to_tensor(clim$w1_bar,  device, dtype)
  )
}

#' Interpolate torch climatology tensors to day_of_year on device
zc_torch_interp_clim <- function(tclim, day_of_year, params) {
  cyc <- if (!is.null(tclim$cycle_days)) tclim$cycle_days else params$days_year
  doy <- if (!is.null(tclim$doy)) {
    tclim$doy
  } else {
    (seq_len(tclim$n_mon) - 0.5) * (cyc / tclim$n_mon)
  }
  tw <- zc_cyclic_time_weights(doy, day_of_year, cyc)
  m1 <- tw$i1; m2 <- tw$i2
  w1 <- tw$w1; w2 <- tw$w2

  interp3 <- function(arr) w1 * arr[, , m1] + w2 * arr[, , m2]

  out <- list(
    h_bar_s   = tclim$h_bar_s,
    T_bar_s   = interp3(tclim$T_bar),
    T_z_bar_s = interp3(tclim$T_z_bar),
    u_a_bar   = interp3(tclim$u_a_bar),
    v_a_bar   = interp3(tclim$v_a_bar),
    c_bar_a   = interp3(tclim$c_bar_a),
    u1_bar_s  = interp3(tclim$u1_bar),
    v1_bar_s  = interp3(tclim$v1_bar),
    w1_bar_s  = interp3(tclim$w1_bar)
  )
  if (!is.null(tclim$T_bar_a)) {
    out$T_bar_a <- interp3(tclim$T_bar_a)
  }
  out
}

#' Initialize a torch-backed Zebiak-Cane (1987) model
#'
#' Reuses zc_grid() and zc_climatology() (supporting both analytic and observed
#' NetCDF climatologies) and lifts all operators, masks, and climatologies onto
#' the requested torch device and floating-point precision.
#'
#' @param params Parameter list from zc_parameters().
#' @param spinup_years Years to spin up climatological mean ocean circulation.
#' @param device Target device: "auto", "cpu", "cuda", or "mps".
#' @param dtype Target dtype: "auto", "float64", or "float32".
#' @param verbose Logical; print initialization summary.
#' @return A torch-backed model object ready to pass to zc_torch_run().
zc_torch_init <- function(params = zc_parameters(), spinup_years = 4L,
                          device = "auto", dtype = "auto", verbose = TRUE) {
  zc_require_torch()
  if (verbose) message("Initializing Zebiak-Cane (1987) model (torch backend)...")
  t0 <- proc.time()[3L]

  dev <- zc_torch_device(device = device, dtype = dtype)
  dtp <- zc_torch_dtype(dtype = dtype, device = dev)

  grid         <- zc_grid(params)
  tgrid        <- zc_torch_grid(grid, dev, dtp)
  atm_solver   <- zc_torch_init_atmosphere(params, grid, dev, dtp)
  oc_init      <- zc_torch_init_ocean(params, grid, dev, dtp)
  r_oc_solver  <- zc_init_ocean(params, grid)$solver
  clim         <- zc_climatology(params, grid, r_oc_solver, spinup_years = spinup_years)
  tclim        <- zc_torch_lift_clim(clim, dev, dtp)

  elapsed <- proc.time()[3L] - t0
  if (verbose) {
    message(sprintf(
      "Initialized torch backend in %.2f s (device=%s, dtype=%s, clim=%s, cal=%s, mask=%s)",
      elapsed, dev$type, as.character(dtp), params$clim_source, params$calendar,
      if (is.null(grid$mask_sst)) "rect" else "nc"
    ))
  }

  list(
    backend      = "torch",
    device       = dev,
    dtype        = dtp,
    params       = params,
    grid         = grid,
    tgrid        = tgrid,
    atm_solver   = atm_solver,
    ocean_solver = oc_init$solver,
    clim         = clim,
    tclim        = tclim
  )
}

#' Run a coupled or forced Zebiak-Cane simulation on the torch backend
#'
#' Produces the exact same output structure and CF-1.8 NetCDF files as zc_run(),
#' so all diagnostic and `ncr` plotting functions work identically across backends.
#' Set `grad = TRUE` to retain the PyTorch computation graph for adjoint/gradient work.
zc_torch_run <- function(model,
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
                         grad = FALSE,
                         verbose = TRUE) {
  zc_require_torch()
  init_pert <- match.arg(init_pert)
  if (!is.null(seed)) {
    set.seed(seed)
    torch::torch_manual_seed(as.integer(seed))
  }

  params <- model$params
  grid   <- model$grid
  tgrid  <- model$tgrid
  tclim  <- model$tclim
  dev    <- model$device
  dtp    <- model$dtype

  mode <- if (!is.null(run_mode)) run_mode else params$run_mode
  mode <- match.arg(mode, c("coupled", "forced_atm", "forced_ocn"))
  nc_out <- if (!is.null(out_nc_file)) out_nc_file else params$out_nc_file

  n_steps     <- as.integer(round(n_years * params$days_year / params$dt_days))
  save_stride <- max(1L, as.integer(round(save_every_days / params$dt_days)))
  n_save      <- n_steps %/% save_stride

  start_str   <- if (!is.null(params$start_date) && nzchar(params$start_date)) params$start_date else "1970-01-01"
  start_posix <- as.POSIXct(paste0(start_str, " 00:00:00"), tz = "UTC")
  use_greg    <- identical(params$calendar, "standard")

  # Initialize anomaly state tensors on device
  oc_state <- zc_torch_init_ocean(params, grid, dev, dtp)$state
  T_anom   <- torch::torch_zeros(c(grid$ny_s, grid$nx_s), dtype = dtp, device = dev)
  if (!is.null(restart_in)) {
    rst <- zc_read_restart_nc(restart_in)
    oc_state$h_o <- zc_to_tensor(rst$h_o, dev, dtp)
    oc_state$u_c <- zc_to_tensor(rst$u_c, dev, dtp)
    oc_state$v_c <- zc_to_tensor(rst$v_c, dev, dtp)
    oc_state$h_s <- oc_state$h_o$index_select(1L, tgrid$idx_y_s_in_o_t)
    T_anom       <- zc_to_tensor(rst$T_anom, dev, dtp)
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

  # Spatial perturbation patterns on device
  LON_o <- matrix(rep(grid$lon_o, each = grid$ny_o), nrow = grid$ny_o, ncol = grid$nx_o)
  LAT_o <- matrix(rep(grid$lat_o, times = grid$nx_o), nrow = grid$ny_o, ncol = grid$nx_o)
  wwb_pat_o <- zc_to_tensor(exp(-((LON_o - 175.0) / 28.0)^2 - (LAT_o / 7.0)^2), dev, dtp)
  pert_steps <- as.integer(round(pert_months * 30.0 / params$dt_days))

  if (mode == "coupled" && init_pert == "sst" && is.null(restart_in)) {
    LON_s <- matrix(rep(grid$lon_s, each = grid$ny_s), nrow = grid$ny_s, ncol = grid$nx_s)
    LAT_s <- matrix(rep(grid$lat_s, times = grid$nx_s), nrow = grid$ny_s, ncol = grid$nx_s)
    T_init <- pert_amp * exp(-((LON_s - 235.0) / 30.0)^2 - (LAT_s / 5.0)^2)
    if (!is.null(grid$mask_sst)) T_init <- T_init * grid$mask_sst
    T_anom <- zc_to_tensor(T_init, dev, dtp)
  }

  # AR(1) stochastic wind noise state
  noise_val <- 0.0
  noise_phi <- if (params$noise_tau_days > 0.0) exp(-params$dt_days / params$noise_tau_days) else 0.0
  noise_sd_innov <- params$noise_amp * sqrt(max(0.0, 1.0 - noise_phi^2))

  # Preallocate CPU diagnostic outputs
  time_yr   <- numeric(n_save)
  time_days <- numeric(n_save)
  month_cal <- integer(n_save)
  idx_mat   <- matrix(0.0, nrow = n_save, ncol = 8L)
  colnames(idx_mat) <- c("nino3", "nino34", "nino4", "nino12",
                         "wwv", "h_west", "h_east", "taux_cp")

  hov_T     <- matrix(0.0, nrow = n_save, ncol = grid$nx_s)
  hov_h     <- matrix(0.0, nrow = n_save, ncol = grid$nx_s)
  hov_taux  <- matrix(0.0, nrow = n_save, ncol = grid$nx_s)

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

  run_body <- function() {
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
      clim_now <- zc_torch_interp_clim(tclim, day_yr, params)

      if (mode == "forced_atm") {
        T_anom_a <- zc_to_tensor(zc_interp_forcing(obs_sst_a, cur_posix), dev, dtp)
        T_anom   <<- zc_to_tensor(zc_interp_forcing(obs_sst_s, cur_posix), dev, dtp)
        if (!is.null(tgrid$mask_sst)) T_anom <<- T_anom * tgrid$mask_sst
        atm <<- zc_torch_step_atmosphere(
          T_anom     = T_anom,
          T_bar_s    = clim_now$T_bar_s,
          u_a_bar    = clim_now$u_a_bar,
          v_a_bar    = clim_now$v_a_bar,
          c_bar      = clim_now$c_bar_a,
          atm_solver = model$atm_solver,
          tgrid      = tgrid,
          params     = params,
          T_anom_a   = T_anom_a,
          T_bar_a    = clim_now$T_bar_a
        )
        tau_x_o <- atm$tau_x_o
        tau_y_o <- atm$tau_y_o
      } else if (mode == "forced_ocn") {
        u_a <- zc_to_tensor(zc_interp_forcing(obs_u_a, cur_posix), dev, dtp)
        v_a <- zc_to_tensor(zc_interp_forcing(obs_v_a, cur_posix), dev, dtp)
        spd_bar  <- torch::torch_sqrt(clim_now$u_a_bar^2 + clim_now$v_a_bar^2 + 1e-30)
        u_tot    <- clim_now$u_a_bar + u_a
        v_tot    <- clim_now$v_a_bar + v_a
        spd_tot  <- torch::torch_sqrt(u_tot^2 + v_tot^2 + 1e-30)
        coef_tau <- params$coupling_mu * params$rho_a * params$c_drag
        tau_x_a  <- coef_tau * (spd_tot * u_tot - spd_bar * clim_now$u_a_bar)
        tau_y_a  <- coef_tau * (spd_tot * v_tot - spd_bar * clim_now$v_a_bar)
        tau_x_o  <- torch::torch_matmul(torch::torch_matmul(tgrid$W_y_a2o, tau_x_a), tgrid$W_x_a2o_T)
        tau_y_o  <- torch::torch_matmul(torch::torch_matmul(tgrid$W_y_a2o, tau_y_a), tgrid$W_x_a2o_T)
        atm <<- list(u_a = u_a, v_a = v_a, tau_x_o = tau_x_o, tau_y_o = tau_y_o)

        oc_state <<- zc_torch_step_ocean(oc_state, tau_x_o, tau_y_o, model$ocean_solver, tgrid, params)
        T_anom   <<- zc_torch_step_sst(T_anom, oc_state$h_s, oc_state$u1_s, oc_state$v1_s,
                                       oc_state$w1_s, clim_now, tgrid, params)
      } else {
        atm <<- zc_torch_step_atmosphere(
          T_anom     = T_anom,
          T_bar_s    = clim_now$T_bar_s,
          u_a_bar    = clim_now$u_a_bar,
          v_a_bar    = clim_now$v_a_bar,
          c_bar      = clim_now$c_bar_a,
          atm_solver = model$atm_solver,
          tgrid      = tgrid,
          params     = params
        )
        tau_x_o <- atm$tau_x_o
        tau_y_o <- atm$tau_y_o

        if (init_pert == "wwb" && step <= pert_steps && is.null(restart_in)) {
          tau_x_o <- tau_x_o + pert_amp * wwb_pat_o
        }
        if (params$noise_amp > 0.0) {
          noise_val <<- noise_phi * noise_val + rnorm(1L, mean = 0.0, sd = noise_sd_innov)
          tau_x_o <- tau_x_o + noise_val * wwb_pat_o
        }

        oc_state <<- zc_torch_step_ocean(oc_state, tau_x_o, tau_y_o, model$ocean_solver, tgrid, params)
        T_anom   <<- zc_torch_step_sst(T_anom, oc_state$h_s, oc_state$u1_s, oc_state$v1_s,
                                       oc_state$w1_s, clim_now, tgrid, params)
      }

      if (step %% save_stride == 0L) {
        T_r    <- zc_to_r(T_anom)
        if (!all(is.finite(T_r))) {
          stop(sprintf("Numerical instability detected at step %d (year %.2f).",
                       step, day_total / params$days_year))
        }
        h_s_r  <- zc_to_r(oc_state$h_s)
        tx_o_r <- zc_to_r(tau_x_o)
        ty_o_r <- zc_to_r(tau_y_o)

        save_idx <<- save_idx + 1L
        time_days[save_idx] <<- step * params$dt_days
        time_yr[save_idx]   <<- time_days[save_idx] / params$days_year
        month_cal[save_idx] <<- mon_now

        idx_mat[save_idx, ] <<- zc_nino_indices(T_r, h_s_r, tx_o_r, grid)

        tau_x_s <- tx_o_r[grid$idx_y_s_in_o, , drop = FALSE]
        tau_y_s <- ty_o_r[grid$idx_y_s_in_o, , drop = FALSE]
        hov_T[save_idx, ]    <<- colMeans(T_r[eq_rows_s, , drop = FALSE], na.rm = TRUE)
        hov_h[save_idx, ]    <<- colMeans(h_s_r[eq_rows_s, , drop = FALSE], na.rm = TRUE)
        hov_taux[save_idx, ] <<- colMeans(tau_x_s[eq_rows_s, , drop = FALSE], na.rm = TRUE)

        if (save_2d) {
          T_hist[, , save_idx]    <<- T_r
          h_hist[, , save_idx]    <<- h_s_r
          taux_hist[, , save_idx] <<- tau_x_s
          tauy_hist[, , save_idx] <<- tau_y_s
          ua_s <- zc_to_r(torch::torch_matmul(atm$u_a$index_select(1L, tgrid$idx_y_s_in_a_t), tgrid$W_x_a2o_T))
          va_s <- zc_to_r(torch::torch_matmul(atm$v_a$index_select(1L, tgrid$idx_y_s_in_a_t), tgrid$W_x_a2o_T))
          ua_hist[, , save_idx] <<- ua_s
          va_hist[, , save_idx] <<- va_s
          ua_atm_hist[, , save_idx] <<- zc_to_r(atm$u_a)
          va_atm_hist[, , save_idx] <<- zc_to_r(atm$v_a)
          if (!is.null(pa_atm_hist) && !is.null(atm$p_a)) {
            pa_atm_hist[, , save_idx] <<- zc_to_r(atm$p_a)
          }
          if (!is.null(conv_atm_hist) && !is.null(atm$conv)) {
            conv_atm_hist[, , save_idx] <<- zc_to_r(atm$conv)
          }
        }

        if (verbose && (save_idx %% 120L == 0L || save_idx == n_save)) {
          message(sprintf(
            "[torch:%s] Year %5.1f / %5.1f | Nino3 = %+5.2f C | Nino3.4 = %+5.2f C | WWV = %+5.1f m",
            dev$type, time_yr[save_idx], n_years,
            idx_mat[save_idx, "nino3"], idx_mat[save_idx, "nino34"],
            idx_mat[save_idx, "wwv"]
          ))
        }
      }
    }
  }

  if (isTRUE(grad)) {
    run_body()
  } else {
    torch::with_no_grad(run_body())
  }

  elapsed <- proc.time()[3L] - t0
  if (verbose) {
    message(sprintf("Simulation complete (torch:%s, %s): %.1f years in %.2f s (%.1f yr/s)",
                    dev$type, mode, n_years, elapsed, n_years / max(elapsed, 1e-6)))
  }

  indices <- as.data.frame(idx_mat)
  indices$time_yr   <- time_yr
  indices$time_days <- time_days
  indices$month     <- month_cal

  final_state_r <- list(
    T_anom   = zc_to_r(T_anom),
    oc_state = list(
      h_o = zc_to_r(oc_state$h_o),
      u_c = zc_to_r(oc_state$u_c),
      v_c = zc_to_r(oc_state$v_c),
      h_s = zc_to_r(oc_state$h_s)
    ),
    atm = list(
      u_a = zc_to_r(atm$u_a),
      v_a = zc_to_r(atm$v_a)
    ),
    tensors = list(T_anom = T_anom, oc_state = oc_state, atm = atm)
  )

  res <- list(
    backend     = "torch",
    device      = dev$type,
    dtype       = as.character(dtp),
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
    final_state = final_state_r,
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
    zc_write_restart_nc(final_state_r, grid, file = restart_out,
                        time_days = n_steps * params$dt_days,
                        start_date = start_str)
    if (verbose) message("Restart file written to: ", restart_out)
  }

  res
}
