# ==============================================================================
# Zebiak & Cane (1987) Coupled Ocean-Atmosphere Model of Intermediate Complexity
# Parameters Module (Base R)
# ==============================================================================

#' Create a parameter list for the Zebiak-Cane (1987) model
#'
#' Returns a named list of physical, numerical, and coupling parameters based on
#' Zebiak and Cane (1987, Mon. Wea. Rev., 115, 2262-2278). Any parameter can be
#' overridden by passing named arguments to this function.
#'
#' @param ... Optional named parameter overrides.
#' @return A named list of model parameters.
zc_parameters <- function(...) {
  p <- list(
    # --- Planetary / coordinate constants ---
    beta      = 2.28e-11,        # Meridional gradient of Coriolis parameter (m^-1 s^-1)
    deg_to_m  = 111195.0,        # Meters per degree latitude/longitude at equator (m/deg)
    sec_day   = 86400.0,         # Seconds per day (s)
    calendar  = "360_day",       # Calendar type: "360_day" or "standard" (Gregorian)
    days_year = 360.0,           # Model days per year (360 for 360_day, 365 for standard)
    start_date = "1970-01-01",   # Simulation start date (YYYY-MM-DD, used for CF time & obs forcing)

    # --- Domain geometry ---
    lon_w     = 124.0,           # Western ocean boundary (deg E)
    lon_e     = 280.0,           # Eastern ocean boundary (deg E, i.e., 80 W)
    lat_o_max = 29.0,            # Ocean dynamics meridional extent (+/- deg)
    lat_s_max = 28.0,            # SST grid meridional extent (+/- deg)
    lat_a_max = 40.0,            # Atmosphere meridional extent (+/- deg)
    dx_o      = 2.0,             # Ocean & SST zonal grid spacing (deg)
    dy_o      = 1.0,             # Ocean dynamics meridional grid spacing (deg)
    dy_s      = 2.0,             # SST & atmosphere meridional grid spacing (deg)
    nx_a      = 64L,             # Global periodic atmosphere zonal points (5.625 deg)

    # --- Time stepping ---
    dt_days        = 5.0,        # Coupled model time step (days)
    ocean_substeps = 20L,        # Ocean C-grid substeps per coupled step (0.25 days)

    # --- Atmospheric model (Gill 1980 + Zebiak 1986 convergence feedback) ---
    c_a            = 60.0,       # Atmospheric first-baroclinic gravity wave speed (m s^-1)
    eps_a          = 1.0 / (2.0 * 86400.0), # Atmospheric Rayleigh/Newtonian damping (s^-1)
    alpha_q        = 7.35e-3,    # Local SST-to-heating sensitivity (m^2 s^-3 K^-1)
    t_ref_q        = 30.0,       # Reference SST in exponential heating factor (deg C)
    t_scale_q      = 16.7,       # Scale SST in exponential heating factor (deg C)
    beta_conv      = 0.15 * 60.0^2, # Convective convergence feedback coeff (m^2 s^-2)
    conv_iters     = 3L,         # Iterations for Zebiak (1986) convergence feedback
    conv_relax     = 0.8,        # Under-relaxation factor for convergence iterations
    rho_a          = 1.2,        # Surface air density (kg m^-3)
    c_drag         = 2.73e-3,    # Surface drag coeff (ZC87: rho_a*C_D/rho_0 = 3.2e-6)
    coupling_mu    = 1.0,        # Relative coupling strength multiplier (1.0 = standard)

    # --- Ocean dynamics model (1.5-layer reduced-gravity + surface Ekman layer) ---
    c_o            = 2.9,        # Ocean first-baroclinic gravity wave speed (m s^-1)
    H              = 150.0,      # Mean upper-ocean active layer depth (m)
    H1             = 50.0,       # Fixed surface mixed-layer depth (m)
    rho_0          = 1025.0,     # Seawater reference density (kg m^-3)
    r_o            = 1.0 / (2.5 * 360.0 * 86400.0), # Ocean linear damping (~(2.5 yr)^-1)
    A_h            = 1.5e4,      # Lateral eddy viscosity for western boundary layer (m^2 s^-1)
    sponge_lat     = 23.0,       # Poleward sponge start latitude (deg) to absorb coastal Kelvin waves
    sponge_tau_d   = 5.0,        # Sponge damping timescale at +/- lat_o_max (days)
    r_s            = 1.0 / (1.0 * 86400.0),         # Surface layer Ekman friction ((1 d)^-1)

    # --- SST & subsurface temperature parameterization (Zebiak & Cane 1987) ---
    alpha_s        = 1.0 / (125.0 * 86400.0), # Surface thermal damping (~(125 d)^-1)
    gamma_ent      = 0.75,       # Subsurface entrainment mixing efficiency
    kappa_h        = 2.5e3,      # Weak horizontal eddy diffusivity for SST (m^2 s^-1)
    T1_sub         = 28.0,       # T_sub amplitude for h > 0 (deg C)
    b1_sub         = 1.0 / 80.0, # T_sub depth scale for h > 0 (m^-1)
    T2_sub         = -40.0,      # T_sub amplitude for h < 0 (deg C)
    b2_sub         = 1.0 / 33.0, # T_sub depth scale for h < 0 (m^-1)
    h_bar_west     = 165.0,      # Mean western Pacific thermocline depth (m)
    h_bar_east     = 50.0,       # Mean eastern Pacific thermocline depth (m)

    # --- Optional stochastic forcing (westerly wind bursts / weather noise) ---
    noise_amp      = 0.0,        # Std dev of red-noise zonal wind stress patch (N m^-2)
    noise_tau_days = 15.0,       # Decorrelation timescale of wind noise (days)

    # --- Observed/analysed NetCDF forcing & I/O configuration ---
    clim_source    = "analytic", # Background climatology source: "analytic" or "netcdf"
    run_mode       = "coupled",  # Run mode: "coupled", "forced_atm", or "forced_ocn"
    use_land_mask  = FALSE,      # Apply NetCDF ocean/SST land-sea masks (from grid_nc_file)
    land_fill      = "nearest",  # Missing-value fill on remap: "nearest", "zero", or "none"
    grid_nc_file   = "ZC_model/INPUT/OCN/grid_eqpac_30.nc",
    sst_clim_file  = "ZC_model/Forcing/SST/ERSST_v5_atm_256_clm.nc",
    sst_clim_var   = "sst",
    u_clim_file    = "ZC_model/Forcing/WIND/jra55do_v1.3_u10_clm_atm_256.nc",
    u_clim_var     = "u10",
    v_clim_file    = "ZC_model/Forcing/WIND/jra55do_v1.3_v10_clm_atm_256.nc",
    v_clim_var     = "v10",
    hbar_file      = "ZC_model/Forcing/Tzm/basic_2D_eqpac_30_ZC87.nc",
    hbar_var       = "h_ocn",
    tzbar_file     = "ZC_model/Forcing/Tzm/basic_2D_eqpac_30_ZC87.nc",
    tzbar_var      = "t_an",
    ocn_clim_file  = NULL,       # Optional pre-spun-up mean ocean file (NULL => spin up in R)
    sst_obs_file   = NULL,       # Optional interannual observed SSTA NetCDF (forced_atm mode)
    sst_obs_var    = "sst",
    u_obs_file     = NULL,       # Optional interannual observed zonal wind anomaly (forced_ocn)
    u_obs_var      = "u10",
    v_obs_file     = NULL,       # Optional interannual observed meridional wind anomaly (forced_ocn)
    v_obs_var      = "v10",
    out_nc_file    = NULL,       # Optional CF-1.8 NetCDF output path
    nc_format      = "netcdf4"   # RNetCDF file format ("netcdf4" or "classic")
  )

  # Apply user overrides
  overrides <- list(...)
  if (length(overrides) > 0L) {
    unknown <- setdiff(names(overrides), names(p))
    if (length(unknown) > 0L) {
      stop("Unknown parameter(s): ", paste(unknown, collapse = ", "))
    }
    for (nm in names(overrides)) {
      p[[nm]] <- overrides[[nm]]
    }
  }

  # Align default days_year with calendar unless explicitly overridden
  if (identical(p$calendar, "standard") && !("days_year" %in% names(overrides))) {
    p$days_year <- 365.0
  }
  if (identical(p$clim_source, "netcdf")) {
    if (!("calendar" %in% names(overrides))) {
      p$calendar <- "standard"
    }
    if (!("days_year" %in% names(overrides))) {
      p$days_year <- 365.0
    }
    # Standard 10 m bulk drag coefficient for JRA55-do winds (matches ZC_model cd_bulk = 0.0014)
    if (!("c_drag" %in% names(overrides))) {
      p$c_drag <- 1.4e-3
    }
  }

  # Derived parameters
  p$H2     <- p$H - p$H1
  p$g_p    <- p$c_o^2 / p$H
  p$L_o    <- sqrt(p$c_o / p$beta)
  p$T_o    <- 1.0 / sqrt(p$c_o * p$beta)
  p$L_a    <- sqrt(p$c_a / p$beta)
  p$dt     <- p$dt_days * p$sec_day
  p$dt_dyn <- p$dt / p$ocean_substeps

  p
}
