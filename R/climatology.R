# ==============================================================================
# Zebiak & Cane (1987) Coupled Ocean-Atmosphere Model
# Monthly Seasonal Climatology & Spin-Up of Mean Ocean Circulation (Base R)
# ==============================================================================

#' Compute periodic zonal derivative on the atmospheric grid (ny_a x nx_a)
zc_d_dx_periodic <- function(M, dx) {
  nx <- ncol(M)
  idx_p <- c(2L:nx, 1L)
  idx_m <- c(nx, 1L:(nx - 1L))
  (M[, idx_p, drop = FALSE] - M[, idx_m, drop = FALSE]) / (2.0 * dx)
}

#' Evaluate analytic monthly climatological SST, winds, convergence, and wind stress
#' at a given day of year (0 .. days_year)
zc_eval_analytic_clim <- function(day_of_year, grid, params) {
  phase <- 2.0 * pi * day_of_year / params$days_year
  # Cold tongue / trades seasonal cycle:
  #   peaks (strongest trades, coldest east Pacific) in Sep-Oct (day ~ 270, -sin(phase) = +1)
  #   weakest (warmest east Pacific) in Mar-Apr (day ~ 90, -sin(phase) = -1)
  seas_ct <- -sin(phase)          # -1 in early Apr, +1 in early Oct
  seas_sh <- -cos(phase)          # +1 in Jul (NH summer), -1 in Jan (SH summer)

  # --- 1. Mean thermocline depth h_bar(y, x) on SST grid (ny_s x nx_s) ---
  lon_s <- grid$lon_s
  lat_s <- grid$lat_s
  LON_s <- matrix(rep(lon_s, each = grid$ny_s), nrow = grid$ny_s, ncol = grid$nx_s)
  LAT_s <- matrix(rep(lat_s, times = grid$nx_s), nrow = grid$ny_s, ncol = grid$nx_s)

  # Smooth west-to-east shoaling from h_bar_west (~165 m) to h_bar_east (~50 m)
  # following Zebiak & Cane (1987, Fig. 2): deep warm pool in W/central, shoaling east of ~145W
  frac_east <- 0.5 * (1.0 + tanh((LON_s - 225.0) / 30.0))
  h_bar_eq  <- params$h_bar_west + (params$h_bar_east - params$h_bar_west) * frac_east
  # Slight off-equatorial deepening (subtropical gyres)
  h_bar_s   <- h_bar_eq + 25.0 * (1.0 - exp(-(LAT_s / 12.0)^2))

  # --- 2. Climatological SST T_bar(y, x, t) on SST grid ---
  # Warm pool baseline with meridional subtropical cooling
  T_base <- 29.3 - 0.0105 * (LAT_s^2)
  # Asymmetric ITCZ warmth near 5-8 N
  T_itcz <- 0.6 * exp(-((LAT_s - 6.0) / 5.0)^2)
  # Eastern Pacific equatorial cold tongue
  ct_x   <- 0.5 * (1.0 + tanh((LON_s - 210.0) / 32.0))
  ct_y   <- exp(-((LAT_s + 0.5) / 5.5)^2)
  ct_amp <- 5.2 + 1.8 * seas_ct # ~3.4 C in Apr (warm), ~7.0 C in Oct (cold)
  T_cold <- -ct_amp * ct_x * ct_y
  # Subtropical solar seasonal cycle
  T_sol  <- 1.6 * seas_sh * tanh(LAT_s / 14.0) * (1.0 - exp(-(LAT_s / 10.0)^2))

  T_bar_s <- pmax(15.0, T_base + T_itcz + T_cold + T_sol)

  # --- 3. Mean vertical temperature gradient T_z_bar(y, x, t) on SST grid ---
  # Typical ZC87 values ~ 0.015-0.025 K/m (larger where eastern thermocline is shallow)
  T_z_bar_s <- 0.165 * pmax(T_bar_s - 14.0, 2.0) / (h_bar_s + 40.0)

  # --- 4. Climatological surface winds on global atmosphere grid (ny_a x nx_a) ---
  LON_a <- matrix(rep(grid$lon_a, each = grid$ny_a), nrow = grid$ny_a, ncol = grid$nx_a)
  LAT_a <- matrix(rep(grid$lat_a, times = grid$nx_a), nrow = grid$ny_a, ncol = grid$nx_a)

  # Pacific zonal envelope for trade winds (strongest across 155 E - 255 E)
  pac_env <- 0.5 * (tanh((LON_a - 135.0) / 20.0) - tanh((LON_a - 275.0) / 18.0))
  # Baseline global tropical easterlies + stronger Pacific trades (~ -4.0 m/s => tau_x ~ -0.05 Pa)
  lat_env <- exp(-(LAT_a / 16.0)^2)
  u_amp   <- -(3.95 + 0.75 * seas_ct) # strongest in boreal fall, weakest in spring
  u_a_bar <- (0.35 + 0.65 * pac_env) * u_amp * lat_env

  # Meridional trade winds converging into seasonally migrating ITCZ
  y_itcz  <- 6.0 + 3.0 * seas_sh # 3 N in Jan/Mar -> 9 N in Jul/Sep
  v_a_bar <- -1.8 * (0.4 + 0.6 * pac_env) *
    ((LAT_a - y_itcz) / 8.0) * exp(-((LAT_a - y_itcz) / 12.0)^2) *
    exp(-(LAT_a / 26.0)^2)

  # Climatological surface convergence c_bar = -(du_bar/dx + dv_bar/dy)
  c_bar_a <- -(zc_d_dx_periodic(u_a_bar, grid$dx_a_m) + zc_d_dy(v_a_bar, grid$dy_a_m))

  # Climatological bulk wind stress interpolated to ocean dynamics grid
  spd_bar <- sqrt(u_a_bar^2 + v_a_bar^2)
  coef_t  <- params$rho_a * params$c_drag
  tau_x_bar_a <- coef_t * spd_bar * u_a_bar
  tau_y_bar_a <- coef_t * spd_bar * v_a_bar

  tau_x_bar_o <- (grid$W_y_a2o %*% tau_x_bar_a) %*% t(grid$W_x_a2o)
  tau_y_bar_o <- (grid$W_y_a2o %*% tau_y_bar_a) %*% t(grid$W_x_a2o)

  list(
    h_bar_s     = h_bar_s,
    T_bar_s     = T_bar_s,
    T_z_bar_s   = T_z_bar_s,
    u_a_bar     = u_a_bar,
    v_a_bar     = v_a_bar,
    c_bar_a     = c_bar_a,
    tau_x_bar_o = tau_x_bar_o,
    tau_y_bar_o = tau_y_bar_o
  )
}

#' Compute cyclic linear interpolation indices and weights for day_of_year
zc_cyclic_time_weights <- function(doy_vec, day_of_year, cycle_days) {
  n <- length(doy_vec)
  if (n <= 1L) {
    return(list(i1 = 1L, i2 = 1L, w1 = 1.0, w2 = 0.0))
  }
  d <- day_of_year %% cycle_days
  if (d >= doy_vec[1L] && d <= doy_vec[n]) {
    i1 <- max(which(doy_vec <= d))
    i2 <- min(i1 + 1L, n)
    if (i1 == i2 || abs(doy_vec[i2] - doy_vec[i1]) < 1e-12) {
      w1 <- 1.0; w2 <- 0.0
    } else {
      w2 <- (d - doy_vec[i1]) / (doy_vec[i2] - doy_vec[i1])
      w1 <- 1.0 - w2
    }
  } else {
    i1 <- n
    i2 <- 1L
    d_adj <- if (d < doy_vec[1L]) d + cycle_days else d
    span  <- (cycle_days - doy_vec[n]) + doy_vec[1L]
    w2    <- if (span > 1e-12) (d_adj - doy_vec[n]) / span else 0.0
    w1    <- 1.0 - w2
  }
  list(i1 = i1, i2 = i2, w1 = w1, w2 = w2)
}

#' Build seasonal climatology from observed/analysed NetCDF datasets via RNetCDF
#'
#' Reads observed SST climatology (e.g., ERSST v5), surface wind climatology
#' (e.g., JRA55-do), and prescribed thermocline depth / vertical temperature
#' gradient (e.g., ZC87 2D profile), remaps them onto the R model grids, and
#' either spins up dynamically consistent mean surface currents (u1_bar, v1_bar,
#' w1_bar) from the observed winds or loads pre-spun-up ocean climatology.
zc_climatology_from_nc <- function(params, grid, ocean_solver, spinup_years = 4L) {
  zc_require_rnetcdf()
  fill_pol <- if (identical(params$land_fill, "none")) "nearest" else params$land_fill
  coord_f  <- params$grid_nc_file

  # 1. Observed climatological SST (on SST grid and global atmosphere grid)
  sst_nc <- zc_read_nc_field(params$sst_clim_file, params$sst_clim_var,
                             coord_file = coord_f, convert_kelvin = TRUE)
  is_glob_sst <- (max(sst_nc$lon) - min(sst_nc$lon)) > 300.0
  T_bar <- zc_remap_2d(sst_nc$data, sst_nc$lon, sst_nc$lat,
                       grid$lon_s, grid$lat_s,
                       periodic_lon = is_glob_sst, zero_outside = FALSE,
                       fill_na = fill_pol)
  T_bar_a <- zc_remap_2d(sst_nc$data, sst_nc$lon, sst_nc$lat,
                         grid$lon_a, grid$lat_a,
                         periodic_lon = is_glob_sst, zero_outside = FALSE,
                         fill_na = fill_pol)
  if (length(dim(T_bar)) == 2L) {
    T_bar   <- array(T_bar,   dim = c(grid$ny_s, grid$nx_s, 1L))
    T_bar_a <- array(T_bar_a, dim = c(grid$ny_a, grid$nx_a, 1L))
  }
  n_mon <- dim(T_bar)[3L]
  doy_vec <- if (!is.null(sst_nc$time) && length(sst_nc$time$doy) == n_mon) {
    as.numeric(sst_nc$time$doy)
  } else {
    (seq_len(n_mon) - 0.5) * (params$days_year / n_mon)
  }
  # Ensure ascending doy ordering
  if (n_mon > 1L && is.unsorted(doy_vec)) {
    ord <- order(doy_vec)
    doy_vec <- doy_vec[ord]
    T_bar   <- T_bar[, , ord, drop = FALSE]
    T_bar_a <- T_bar_a[, , ord, drop = FALSE]
  } else {
    ord <- seq_len(n_mon)
  }

  # 2. Observed/reanalysis climatological surface winds (on global atm grid)
  u_nc <- zc_read_nc_field(params$u_clim_file, params$u_clim_var,
                           coord_file = coord_f, convert_kelvin = FALSE)
  v_nc <- zc_read_nc_field(params$v_clim_file, params$v_clim_var,
                           coord_file = coord_f, convert_kelvin = FALSE)
  is_glob_w <- (max(u_nc$lon) - min(u_nc$lon)) > 300.0
  u_a_bar <- zc_remap_2d(u_nc$data, u_nc$lon, u_nc$lat,
                         grid$lon_a, grid$lat_a,
                         periodic_lon = is_glob_w, zero_outside = !is_glob_w,
                         fill_na = fill_pol)
  v_a_bar <- zc_remap_2d(v_nc$data, v_nc$lon, v_nc$lat,
                         grid$lon_a, grid$lat_a,
                         periodic_lon = is_glob_w, zero_outside = !is_glob_w,
                         fill_na = fill_pol)
  if (length(dim(u_a_bar)) == 2L) {
    u_a_bar <- array(u_a_bar, dim = c(grid$ny_a, grid$nx_a, 1L))
    v_a_bar <- array(v_a_bar, dim = c(grid$ny_a, grid$nx_a, 1L))
  }
  if (dim(u_a_bar)[3L] == 1L && n_mon > 1L) {
    u_a_bar <- array(rep(u_a_bar[, , 1L], n_mon), dim = c(grid$ny_a, grid$nx_a, n_mon))
    v_a_bar <- array(rep(v_a_bar[, , 1L], n_mon), dim = c(grid$ny_a, grid$nx_a, n_mon))
  } else if (dim(u_a_bar)[3L] == n_mon) {
    u_a_bar <- u_a_bar[, , ord, drop = FALSE]
    v_a_bar <- v_a_bar[, , ord, drop = FALSE]
  } else {
    stop(sprintf("Wind climatology has %d time records vs %d in SST climatology.",
                 dim(u_a_bar)[3L], n_mon), call. = FALSE)
  }

  # Surface convergence c_bar_a and climatological bulk wind stress on ocean grid
  c_bar_a     <- array(0.0, dim = c(grid$ny_a, grid$nx_a, n_mon))
  tau_x_bar_o <- array(0.0, dim = c(grid$ny_o, grid$nx_o, n_mon))
  tau_y_bar_o <- array(0.0, dim = c(grid$ny_o, grid$nx_o, n_mon))
  coef_t <- params$rho_a * params$c_drag
  for (m in seq_len(n_mon)) {
    ua_m <- u_a_bar[, , m]
    va_m <- v_a_bar[, , m]
    c_bar_a[, , m] <- -(zc_d_dx_periodic(ua_m, grid$dx_a_m) + zc_d_dy(va_m, grid$dy_a_m))
    spd_m  <- sqrt(ua_m^2 + va_m^2)
    tx_a   <- coef_t * spd_m * ua_m
    ty_a   <- coef_t * spd_m * va_m
    tau_x_bar_o[, , m] <- (grid$W_y_a2o %*% tx_a) %*% t(grid$W_x_a2o)
    tau_y_bar_o[, , m] <- (grid$W_y_a2o %*% ty_a) %*% t(grid$W_x_a2o)
  }

  # 3. Mean thermocline depth h_bar_s and vertical temperature gradient T_z_bar
  if (!is.null(params$hbar_file) && file.exists(params$hbar_file)) {
    hb_nc <- zc_read_nc_field(params$hbar_file, params$hbar_var,
                              coord_file = coord_f, convert_kelvin = FALSE)
    hb_2d <- if (length(dim(hb_nc$data)) == 3L) {
      apply(hb_nc$data, c(1L, 2L), mean, na.rm = TRUE)
    } else {
      hb_nc$data
    }
    h_bar_s <- zc_remap_2d(hb_2d, hb_nc$lon, hb_nc$lat,
                           grid$lon_s, grid$lat_s,
                           periodic_lon = FALSE, zero_outside = FALSE,
                           fill_na = fill_pol)
  } else {
    h_bar_s <- zc_eval_analytic_clim(15.0, grid, params)$h_bar_s
  }

  if (!is.null(params$tzbar_file) && file.exists(params$tzbar_file)) {
    tz_nc <- zc_read_nc_field(params$tzbar_file, params$tzbar_var,
                              coord_file = coord_f, convert_kelvin = FALSE)
    tz_rem <- zc_remap_2d(tz_nc$data, tz_nc$lon, tz_nc$lat,
                          grid$lon_s, grid$lat_s,
                          periodic_lon = FALSE, zero_outside = FALSE,
                          fill_na = fill_pol)
    if (length(dim(tz_rem)) == 2L || dim(tz_rem)[3L] == 1L) {
      tz_2d <- if (length(dim(tz_rem)) == 3L) tz_rem[, , 1L] else tz_rem
      T_z_bar <- array(rep(tz_2d, n_mon), dim = c(grid$ny_s, grid$nx_s, n_mon))
    } else {
      T_z_bar <- tz_rem[, , ord, drop = FALSE]
    }
  } else {
    T_z_bar <- array(0.0, dim = c(grid$ny_s, grid$nx_s, n_mon))
    for (m in seq_len(n_mon)) {
      T_z_bar[, , m] <- 0.165 * pmax(T_bar[, , m] - 14.0, 2.0) / (h_bar_s + 40.0)
    }
  }

  # 4. Mean mixed-layer currents (u1_bar, v1_bar) and upwelling (w1_bar)
  if (!is.null(params$ocn_clim_file) && file.exists(params$ocn_clim_file)) {
    u1_nc <- zc_read_nc_field(params$ocn_clim_file, "u_ocn",
                              coord_file = coord_f, convert_kelvin = FALSE)
    v1_nc <- zc_read_nc_field(params$ocn_clim_file, "v_ocn",
                              coord_file = coord_f, convert_kelvin = FALSE)
    w1_nc <- zc_read_nc_field(params$ocn_clim_file, "w_ocn",
                              coord_file = coord_f, convert_kelvin = FALSE)
    u1_bar <- zc_remap_2d(u1_nc$data, u1_nc$lon, u1_nc$lat,
                          grid$lon_s, grid$lat_s,
                          periodic_lon = FALSE, zero_outside = FALSE, fill_na = "zero")
    v1_bar <- zc_remap_2d(v1_nc$data, v1_nc$lon, v1_nc$lat,
                          grid$lon_s, grid$lat_s,
                          periodic_lon = FALSE, zero_outside = FALSE, fill_na = "zero")
    w1_bar <- zc_remap_2d(w1_nc$data, w1_nc$lon, w1_nc$lat,
                          grid$lon_s, grid$lat_s,
                          periodic_lon = FALSE, zero_outside = FALSE, fill_na = "zero")
    if (length(dim(u1_bar)) == 2L) {
      u1_bar <- array(u1_bar, dim = c(grid$ny_s, grid$nx_s, 1L))
      v1_bar <- array(v1_bar, dim = c(grid$ny_s, grid$nx_s, 1L))
      w1_bar <- array(w1_bar, dim = c(grid$ny_s, grid$nx_s, 1L))
    }
    if (dim(u1_bar)[3L] == 1L && n_mon > 1L) {
      u1_bar <- array(rep(u1_bar[, , 1L], n_mon), dim = c(grid$ny_s, grid$nx_s, n_mon))
      v1_bar <- array(rep(v1_bar[, , 1L], n_mon), dim = c(grid$ny_s, grid$nx_s, n_mon))
      w1_bar <- array(rep(w1_bar[, , 1L], n_mon), dim = c(grid$ny_s, grid$nx_s, n_mon))
    } else if (dim(u1_bar)[3L] == n_mon) {
      u1_bar <- u1_bar[, , ord, drop = FALSE]
      v1_bar <- v1_bar[, , ord, drop = FALSE]
      w1_bar <- w1_bar[, , ord, drop = FALSE]
    }
  } else {
    # Spin up mean ocean circulation dynamically forced by observed wind climatology
    oc_init <- zc_init_ocean(params, grid)
    oc_st   <- oc_init$state

    steps_per_year <- as.integer(round(params$days_year / params$dt_days))
    total_steps    <- as.integer(spinup_years) * steps_per_year

    u1_bar_acc <- array(0.0, dim = c(grid$ny_s, grid$nx_s, n_mon))
    v1_bar_acc <- array(0.0, dim = c(grid$ny_s, grid$nx_s, n_mon))
    w1_bar_acc <- array(0.0, dim = c(grid$ny_s, grid$nx_s, n_mon))
    mon_cnt    <- integer(n_mon)

    last_year_start <- total_steps - steps_per_year + 1L
    for (step in seq_len(total_steps)) {
      day_now <- ((step - 0.5) * params$dt_days) %% params$days_year
      tw <- zc_cyclic_time_weights(doy_vec, day_now, params$days_year)
      tx_now <- tw$w1 * tau_x_bar_o[, , tw$i1] + tw$w2 * tau_x_bar_o[, , tw$i2]
      ty_now <- tw$w1 * tau_y_bar_o[, , tw$i1] + tw$w2 * tau_y_bar_o[, , tw$i2]
      oc_st  <- zc_step_ocean(oc_st, tx_now, ty_now, ocean_solver, grid, params)
      if (step >= last_year_start) {
        mon_idx <- if (n_mon == 1L) {
          1L
        } else {
          min(n_mon, as.integer(floor(day_now / (params$days_year / n_mon))) + 1L)
        }
        u1_bar_acc[, , mon_idx] <- u1_bar_acc[, , mon_idx] + oc_st$u1_s
        v1_bar_acc[, , mon_idx] <- v1_bar_acc[, , mon_idx] + oc_st$v1_s
        w1_bar_acc[, , mon_idx] <- w1_bar_acc[, , mon_idx] + oc_st$w1_s
        mon_cnt[mon_idx] <- mon_cnt[mon_idx] + 1L
      }
    }

    u1_bar <- array(0.0, dim = c(grid$ny_s, grid$nx_s, n_mon))
    v1_bar <- array(0.0, dim = c(grid$ny_s, grid$nx_s, n_mon))
    w1_bar <- array(0.0, dim = c(grid$ny_s, grid$nx_s, n_mon))
    for (m in seq_len(n_mon)) {
      cnt <- max(1L, mon_cnt[m])
      u1_bar[, , m] <- u1_bar_acc[, , m] / cnt
      v1_bar[, , m] <- v1_bar_acc[, , m] / cnt
      w1_bar[, , m] <- w1_bar_acc[, , m] / cnt
    }
  }

  list(
    source     = "netcdf",
    n_mon      = n_mon,
    doy        = doy_vec,
    cycle_days = params$days_year,
    h_bar_s    = h_bar_s,
    T_bar      = T_bar,
    T_bar_a    = T_bar_a,
    T_z_bar    = T_z_bar,
    u_a_bar    = u_a_bar,
    v_a_bar    = v_a_bar,
    c_bar_a    = c_bar_a,
    u1_bar     = u1_bar,
    v1_bar     = v1_bar,
    w1_bar     = w1_bar
  )
}

#' Build the 12-month seasonal climatology including dynamically spun-up mean ocean
#'
#' Dispatches to analytic ZC87 climatology (clim_source == "analytic") or
#' observed/analysed NetCDF climatology (clim_source == "netcdf").
#'
#' @param params Parameter list from zc_parameters().
#' @param grid Grid list from zc_grid().
#' @param ocean_solver Ocean solver from zc_init_ocean()$solver.
#' @param spinup_years Number of years to spin up mean ocean circulation (default 4).
#' @return A climatology object containing monthly arrays and h_bar_s.
zc_climatology <- function(params, grid, ocean_solver, spinup_years = 4L) {
  if (identical(params$clim_source, "netcdf")) {
    return(zc_climatology_from_nc(params, grid, ocean_solver, spinup_years = spinup_years))
  }

  n_mon <- 12L
  mon_days <- (seq_len(n_mon) - 0.5) * (params$days_year / n_mon) # mid-month days: 15, 45, ..., 345

  ny_s <- grid$ny_s; nx_s <- grid$nx_s
  ny_a <- grid$ny_a; nx_a <- grid$nx_a

  T_bar   <- array(0.0, dim = c(ny_s, nx_s, n_mon))
  T_z_bar <- array(0.0, dim = c(ny_s, nx_s, n_mon))
  u_a_bar <- array(0.0, dim = c(ny_a, nx_a, n_mon))
  v_a_bar <- array(0.0, dim = c(ny_a, nx_a, n_mon))
  c_bar_a <- array(0.0, dim = c(ny_a, nx_a, n_mon))

  h_bar_s <- NULL
  for (m in seq_len(n_mon)) {
    cm <- zc_eval_analytic_clim(mon_days[m], grid, params)
    T_bar[, , m]   <- cm$T_bar_s
    T_z_bar[, , m] <- cm$T_z_bar_s
    u_a_bar[, , m] <- cm$u_a_bar
    v_a_bar[, , m] <- cm$v_a_bar
    c_bar_a[, , m] <- cm$c_bar_a
    if (is.null(h_bar_s)) h_bar_s <- cm$h_bar_s
  }

  # Spin up mean ocean mixed-layer currents (u1_bar, v1_bar) and upwelling (w1_bar)
  oc_init <- zc_init_ocean(params, grid)
  oc_st   <- oc_init$state

  steps_per_year <- as.integer(round(params$days_year / params$dt_days))
  total_steps    <- as.integer(spinup_years) * steps_per_year

  u1_bar_acc <- array(0.0, dim = c(ny_s, nx_s, n_mon))
  v1_bar_acc <- array(0.0, dim = c(ny_s, nx_s, n_mon))
  w1_bar_acc <- array(0.0, dim = c(ny_s, nx_s, n_mon))
  mon_cnt    <- integer(n_mon)

  last_year_start <- total_steps - steps_per_year + 1L
  for (step in seq_len(total_steps)) {
    day_now <- ((step - 0.5) * params$dt_days) %% params$days_year
    cm <- zc_eval_analytic_clim(day_now, grid, params)
    oc_st <- zc_step_ocean(oc_st, cm$tau_x_bar_o, cm$tau_y_bar_o,
                           ocean_solver, grid, params)
    if (step >= last_year_start) {
      mon_idx <- min(n_mon, as.integer(floor(day_now / (params$days_year / n_mon))) + 1L)
      u1_bar_acc[, , mon_idx] <- u1_bar_acc[, , mon_idx] + oc_st$u1_s
      v1_bar_acc[, , mon_idx] <- v1_bar_acc[, , mon_idx] + oc_st$v1_s
      w1_bar_acc[, , mon_idx] <- w1_bar_acc[, , mon_idx] + oc_st$w1_s
      mon_cnt[mon_idx] <- mon_cnt[mon_idx] + 1L
    }
  }

  u1_bar <- array(0.0, dim = c(ny_s, nx_s, n_mon))
  v1_bar <- array(0.0, dim = c(ny_s, nx_s, n_mon))
  w1_bar <- array(0.0, dim = c(ny_s, nx_s, n_mon))
  for (m in seq_len(n_mon)) {
    u1_bar[, , m] <- u1_bar_acc[, , m] / mon_cnt[m]
    v1_bar[, , m] <- v1_bar_acc[, , m] / mon_cnt[m]
    w1_bar[, , m] <- w1_bar_acc[, , m] / mon_cnt[m]
  }

  list(
    source     = "analytic",
    n_mon      = n_mon,
    doy        = mon_days,
    cycle_days = params$days_year,
    h_bar_s    = h_bar_s,
    T_bar      = T_bar,
    T_bar_a    = NULL,
    T_z_bar    = T_z_bar,
    u_a_bar    = u_a_bar,
    v_a_bar    = v_a_bar,
    c_bar_a    = c_bar_a,
    u1_bar     = u1_bar,
    v1_bar     = v1_bar,
    w1_bar     = w1_bar
  )
}

#' Linearly interpolate the climatology to a given day of year
#'
#' Supports both uniform 12-month (360-day) and non-uniform (365-day / NetCDF)
#' day-of-year timestamps, as well as single-record annual-mean climatologies.
#'
#' @param clim Climatology list from zc_climatology().
#' @param day_of_year Day of year in [0, cycle_days).
#' @param params Parameter list from zc_parameters().
#' @return List of interpolated 2D climatological fields for the current day.
zc_interp_clim <- function(clim, day_of_year, params) {
  cyc <- if (!is.null(clim$cycle_days)) clim$cycle_days else params$days_year
  doy <- if (!is.null(clim$doy)) {
    clim$doy
  } else {
    (seq_len(clim$n_mon) - 0.5) * (cyc / clim$n_mon)
  }
  tw <- zc_cyclic_time_weights(doy, day_of_year, cyc)
  m1 <- tw$i1; m2 <- tw$i2
  w1 <- tw$w1; w2 <- tw$w2

  out <- list(
    h_bar_s   = clim$h_bar_s,
    T_bar_s   = w1 * clim$T_bar[, , m1]   + w2 * clim$T_bar[, , m2],
    T_z_bar_s = w1 * clim$T_z_bar[, , m1] + w2 * clim$T_z_bar[, , m2],
    u_a_bar   = w1 * clim$u_a_bar[, , m1] + w2 * clim$u_a_bar[, , m2],
    v_a_bar   = w1 * clim$v_a_bar[, , m1] + w2 * clim$v_a_bar[, , m2],
    c_bar_a   = w1 * clim$c_bar_a[, , m1] + w2 * clim$c_bar_a[, , m2],
    u1_bar_s  = w1 * clim$u1_bar[, , m1]  + w2 * clim$u1_bar[, , m2],
    v1_bar_s  = w1 * clim$v1_bar[, , m1]  + w2 * clim$v1_bar[, , m2],
    w1_bar_s  = w1 * clim$w1_bar[, , m1]  + w2 * clim$w1_bar[, , m2]
  )
  if (!is.null(clim$T_bar_a)) {
    out$T_bar_a <- w1 * clim$T_bar_a[, , m1] + w2 * clim$T_bar_a[, , m2]
  }
  out
}

#' Load a time-varying (non-cyclic) observed NetCDF forcing field onto a target grid
zc_load_forcing_nc <- function(file, varname, lon_dst, lat_dst,
                               periodic_lon = FALSE, coord_file = NULL,
                               fill_na = "zero", convert_kelvin = FALSE) {
  nc_obj <- zc_read_nc_field(file, varname, coord_file = coord_file,
                             convert_kelvin = convert_kelvin)
  is_glob <- (max(nc_obj$lon) - min(nc_obj$lon)) > 300.0
  rem <- zc_remap_2d(nc_obj$data, nc_obj$lon, nc_obj$lat,
                     lon_dst, lat_dst,
                     periodic_lon = periodic_lon && is_glob,
                     zero_outside = !is_glob,
                     fill_na = fill_na)
  if (length(dim(rem)) == 2L) {
    rem <- array(rem, dim = c(length(lat_dst), length(lon_dst), 1L))
  }
  t_sec <- if (!is.null(nc_obj$time) && !is.null(nc_obj$time$posix)) {
    as.numeric(nc_obj$time$posix)
  } else {
    as.numeric(seq_len(dim(rem)[3L])) * 30.0 * 86400.0
  }
  list(
    data  = rem,
    t_sec = t_sec,
    posix = if (!is.null(nc_obj$time)) nc_obj$time$posix else NULL,
    file  = file,
    varname = varname
  )
}

#' Linearly interpolate a non-cyclic time-varying forcing object to target POSIXct time
zc_interp_forcing <- function(forcing, target_posix) {
  ts <- forcing$t_sec
  nt <- length(ts)
  if (nt <= 1L) return(forcing$data[, , 1L])
  t_now <- as.numeric(target_posix)
  if (t_now <= ts[1L]) return(forcing$data[, , 1L])
  if (t_now >= ts[nt]) return(forcing$data[, , nt])
  i1 <- max(which(ts <= t_now))
  i2 <- i1 + 1L
  w2 <- (t_now - ts[i1]) / (ts[i2] - ts[i1])
  (1.0 - w2) * forcing$data[, , i1] + w2 * forcing$data[, , i2]
}
