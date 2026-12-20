# ==============================================================================
# Zebiak & Cane (1987) Coupled Ocean-Atmosphere Model (R / torch + RNetCDF + ncr)
# Main Simulation & Diagnostic Driver Script with CLI Options
#
# Run `Rscript run_zc.R --help` for full option documentation.
# ==============================================================================

zc_print_usage <- function() {
  cat(paste(
    "Usage: Rscript run_zc.R [MODE] [OPTIONS]",
    "",
    "Positional shortcut (optional):",
    "  MODE                  One of: auto, netcdf, analytic, forced_atm, forced_ocn",
    "",
    "Backend & Compute Options:",
    "  --backend=NAME        Execution backend: r (default) or torch",
    "  --device=DEV          Torch device: auto (default), cpu, mps, cuda",
    "  --dtype=TYPE          Torch precision: auto (default), float64, float32",
    "",
    "Run Mode & Time Options:",
    "  --mode=MODE           Run configuration: auto (default), netcdf, analytic,",
    "                        coupled, forced_atm, forced_ocn",
    "  --clim-source=SRC     Climatology source: auto, netcdf, analytic",
    "  --years=N             Simulation length in years (default: 40; 6 for forced_atm)",
    "  --spinup-years=N      Ocean climatology spin-up years (default: 4)",
    "  --start-date=DATE     Start date YYYY-MM-DD (default: 1970-01-01; 2010-01-01 forced_atm)",
    "  --calendar=CAL        Calendar: standard or 360_day",
    "  --dt-days=D           Coupled time step in days (default: 5)",
    "  --save-days=D         Output sampling interval in days (default: 30)",
    "  --seed=INT            Random seed (default: 42)",
    "",
    "Initial Condition Options:",
    "  --init-pert=TYPE      Initial perturbation: wwb (default), sst, none",
    "  --pert-amp=VAL        Initial perturbation amplitude (default: 0.03)",
    "  --pert-months=N       Duration in months of initial WWB (default: 4)",
    "  --restart-in=PATH     NetCDF restart file for initial ocean/SST state",
    "  --restart-out=PATH    NetCDF restart file to write final state",
    "",
    "Forcing & Grid File Options (NetCDF via RNetCDF):",
    "  --sst-clim=PATH       Climatological SST NetCDF file",
    "  --sst-clim-var=VAR    SST climatology variable name (default: sst)",
    "  --u-clim=PATH         Climatological zonal wind NetCDF file",
    "  --u-clim-var=VAR      Zonal wind climatology variable (default: u10)",
    "  --v-clim=PATH         Climatological meridional wind NetCDF file",
    "  --v-clim-var=VAR      Meridional wind climatology variable (default: v10)",
    "  --hbar-file=PATH      Mean thermocline depth NetCDF file",
    "  --hbar-var=VAR        Mean thermocline depth variable (default: h_ocn)",
    "  --tzbar-file=PATH     Mean vertical temperature gradient NetCDF file",
    "  --tzbar-var=VAR       Vertical temperature gradient variable (default: t_an)",
    "  --ocn-clim=PATH       Optional pre-spun-up mean ocean NetCDF (u_ocn, v_ocn, w_ocn)",
    "  --sst-obs=PATH        Observed interannual SSTA NetCDF (for forced_atm)",
    "  --sst-obs-var=VAR     Observed SSTA variable name (default: sst)",
    "  --u-obs=PATH          Observed interannual zonal wind NetCDF (for forced_ocn)",
    "  --u-obs-var=VAR       Observed zonal wind variable name (default: u10)",
    "  --v-obs=PATH          Observed interannual meridional wind NetCDF (for forced_ocn)",
    "  --v-obs-var=VAR       Observed meridional wind variable name (default: v10)",
    "  --grid-nc=PATH        Companion NetCDF grid/mask file (default: ZC_model/INPUT/OCN/grid_eqpac_30.nc)",
    "  --land-mask           Enable topography-derived ocean/SST land-sea masks",
    "  --no-land-mask        Use rectangular ocean basin without land masks (default)",
    "",
    "Physics & Output Options:",
    "  --c-drag=VAL          Surface bulk drag coefficient override",
    "  --coupling-mu=VAL     Relative coupling strength multiplier (default: 1.0)",
    "  --noise-amp=VAL       Stochastic AR(1) wind-stress noise std dev in Pa (default: 0)",
    "  --out-dir=DIR         Output directory (default: output)",
    "  --out-nc=PATH         CF-1.8 NetCDF output path (default: <out-dir>/zc_sim.nc)",
    "  --no-plots            Skip PNG diagnostic plotting",
    "  -h, --help            Print this help message and exit",
    "",
    "Examples:",
    "  Rscript run_zc.R --backend=r --mode=netcdf --years=40",
    "  Rscript run_zc.R --backend=torch --device=cpu --dtype=float64 --years=20",
    "  Rscript run_zc.R --backend=torch --device=mps --mode=netcdf --land-mask",
    "  Rscript run_zc.R --mode=forced_atm --start-date=2010-01-01 --years=6 \\",
    "    --sst-obs=ZC_model/Forcing/SST/ERSST_v5_atm_256_anm_2010_2015.nc \\",
    "    --out-dir=output/hindcast_2010_2015",
    "  Rscript run_zc.R --mode=forced_ocn --start-date=2010-01-01 --years=6 \\",
    "    --u-obs=output/hindcast_2010_2015/zc_forced_atm.nc --u-obs-var=ua \\",
    "    --v-obs=output/hindcast_2010_2015/zc_forced_atm.nc --v-obs-var=va \\",
    "    --out-dir=output/forced_ocn_2010_2015",
    "  Rscript run_zc.R --restart-in=output/rst.nc --init-pert=none --years=10",
    sep = "\n"
  ), "\n")
}

zc_parse_cli <- function(args) {
  opts <- list(
    backend      = "r",
    device       = "auto",
    dtype        = "auto",
    mode         = "auto",
    clim_source  = "auto",
    years        = NULL,
    spinup_years = 4L,
    start_date   = NULL,
    calendar     = NULL,
    dt_days      = NULL,
    save_days    = 30.0,
    seed         = 42L,
    init_pert    = NULL,
    pert_amp     = 0.03,
    pert_months  = 4.0,
    restart_in   = NULL,
    restart_out  = NULL,
    sst_clim     = NULL,
    sst_clim_var = NULL,
    u_clim       = NULL,
    u_clim_var   = NULL,
    v_clim       = NULL,
    v_clim_var   = NULL,
    hbar_file    = NULL,
    hbar_var     = NULL,
    tzbar_file   = NULL,
    tzbar_var    = NULL,
    ocn_clim     = NULL,
    sst_obs      = NULL,
    sst_obs_var  = NULL,
    u_obs        = NULL,
    u_obs_var    = NULL,
    v_obs        = NULL,
    v_obs_var    = NULL,
    grid_nc      = NULL,
    land_mask    = FALSE,
    c_drag       = NULL,
    coupling_mu  = NULL,
    noise_amp    = NULL,
    out_dir      = "output",
    out_nc       = NULL,
    no_plots     = FALSE,
    help         = FALSE
  )

  val_flags <- c(
    "backend", "device", "dtype", "mode", "clim-source", "years", "spinup-years",
    "start-date", "calendar", "dt-days", "save-days", "seed", "init-pert",
    "pert-amp", "pert-months", "restart-in", "restart-out", "sst-clim",
    "sst-clim-var", "u-clim", "u-clim-var", "v-clim", "v-clim-var",
    "hbar-file", "hbar-var", "tzbar-file", "tzbar-var", "ocn-clim",
    "sst-obs", "sst-obs-var", "u-obs", "u-obs-var", "v-obs", "v-obs-var",
    "grid-nc", "c-drag", "coupling-mu", "noise-amp", "out-dir", "out-nc"
  )
  num_keys <- c("years", "dt_days", "save_days", "pert_amp", "pert_months",
                "c_drag", "coupling_mu", "noise_amp")
  int_keys <- c("spinup_years", "seed")

  i <- 1L
  n <- length(args)
  while (i <= n) {
    a <- args[i]
    if (a %in% c("-h", "--help")) {
      opts$help <- TRUE
      return(opts)
    } else if (a == "--land-mask") {
      opts$land_mask <- TRUE
    } else if (a == "--no-land-mask") {
      opts$land_mask <- FALSE
    } else if (a == "--no-plots") {
      opts$no_plots <- TRUE
    } else if (startsWith(a, "--")) {
      body <- substring(a, 3L)
      eq   <- regexpr("=", body, fixed = TRUE)
      if (eq > 0L) {
        flag <- substring(body, 1L, eq - 1L)
        val  <- substring(body, eq + 1L)
      } else {
        flag <- body
        if (i == n) stop(sprintf("Option '--%s' requires a value.", flag), call. = FALSE)
        i <- i + 1L
        val <- args[i]
      }
      if (!(flag %in% val_flags)) {
        stop(sprintf("Unknown option '--%s'. Run with --help to list valid options.", flag),
             call. = FALSE)
      }
      key <- gsub("-", "_", flag, fixed = TRUE)
      if (key %in% num_keys) {
        opts[[key]] <- as.numeric(val)
      } else if (key %in% int_keys) {
        opts[[key]] <- as.integer(val)
      } else {
        opts[[key]] <- val
      }
    } else if (opts$mode == "auto") {
      opts$mode <- tolower(a)
    } else {
      stop(sprintf("Unexpected positional argument '%s'. Run with --help.", a), call. = FALSE)
    }
    i <- i + 1L
  }

  opts$backend <- tolower(opts$backend)
  if (!(opts$backend %in% c("r", "torch"))) {
    stop("--backend must be 'r' or 'torch'.", call. = FALSE)
  }
  opts
}

# Only execute driver when invoked as a script (allows sourcing parser in tests)
if (sys.nframe() == 0L) {
  opts <- zc_parse_cli(commandArgs(trailingOnly = TRUE))
  if (isTRUE(opts$help)) {
    zc_print_usage()
    quit(save = "no", status = 0L)
  }

  source("R/parameters.R")
  source("R/netcdf_io.R")
  source("R/grid.R")
  source("R/atmosphere.R")
  source("R/ocean.R")
  source("R/climatology.R")
  source("R/sst.R")
  source("R/model.R")
  source("R/plots.R")

  if (opts$backend == "torch") {
    source("torch/utils.R")
    source("torch/atmosphere.R")
    source("torch/ocean.R")
    source("torch/sst.R")
    source("torch/model.R")
  }

  has_nc_pkg <- requireNamespace("RNetCDF", quietly = TRUE)
  has_obs_nc <- file.exists("ZC_model/Forcing/SST/ERSST_v5_atm_256_clm.nc") &&
    file.exists("ZC_model/Forcing/WIND/jra55do_v1.3_u10_clm_atm_256.nc") &&
    file.exists("ZC_model/Forcing/WIND/jra55do_v1.3_v10_clm_atm_256.nc")

  # Resolve run_mode and clim_source from CLI flags
  mode_arg <- tolower(opts$mode)
  if (mode_arg == "auto") {
    mode_arg <- if (has_nc_pkg && has_obs_nc) "netcdf" else "analytic"
  }
  run_mode <- if (mode_arg %in% c("forced_atm", "forced_ocn")) mode_arg else "coupled"
  clim_src <- tolower(opts$clim_source)
  if (clim_src == "auto") {
    clim_src <- if (mode_arg == "analytic") {
      "analytic"
    } else if (mode_arg %in% c("netcdf", "forced_atm", "forced_ocn") ||
               !is.null(opts$sst_clim) || (has_nc_pkg && has_obs_nc)) {
      "netcdf"
    } else {
      "analytic"
    }
  }

  if (!dir.exists(opts$out_dir)) dir.create(opts$out_dir, recursive = TRUE)

  # Build parameter override list from CLI options
  p_args <- list(
    clim_source   = clim_src,
    run_mode      = run_mode,
    use_land_mask = isTRUE(opts$land_mask)
  )
  if (!is.null(opts$start_date)) {
    p_args$start_date <- opts$start_date
  } else if (run_mode == "forced_atm") {
    p_args$start_date <- "2010-01-01"
  }
  if (!is.null(opts$calendar))     p_args$calendar      <- opts$calendar
  if (!is.null(opts$dt_days))      p_args$dt_days       <- opts$dt_days
  if (!is.null(opts$sst_clim))     p_args$sst_clim_file <- opts$sst_clim
  if (!is.null(opts$sst_clim_var)) p_args$sst_clim_var  <- opts$sst_clim_var
  if (!is.null(opts$u_clim))       p_args$u_clim_file   <- opts$u_clim
  if (!is.null(opts$u_clim_var))   p_args$u_clim_var    <- opts$u_clim_var
  if (!is.null(opts$v_clim))       p_args$v_clim_file   <- opts$v_clim
  if (!is.null(opts$v_clim_var))   p_args$v_clim_var    <- opts$v_clim_var
  if (!is.null(opts$hbar_file))    p_args$hbar_file     <- opts$hbar_file
  if (!is.null(opts$hbar_var))     p_args$hbar_var      <- opts$hbar_var
  if (!is.null(opts$tzbar_file))   p_args$tzbar_file    <- opts$tzbar_file
  if (!is.null(opts$tzbar_var))    p_args$tzbar_var     <- opts$tzbar_var
  if (!is.null(opts$ocn_clim))     p_args$ocn_clim_file <- opts$ocn_clim
  if (!is.null(opts$grid_nc))      p_args$grid_nc_file  <- opts$grid_nc
  if (!is.null(opts$c_drag))       p_args$c_drag        <- opts$c_drag
  if (!is.null(opts$coupling_mu))  p_args$coupling_mu   <- opts$coupling_mu
  if (!is.null(opts$noise_amp))    p_args$noise_amp     <- opts$noise_amp

  if (!is.null(opts$sst_obs)) {
    p_args$sst_obs_file <- opts$sst_obs
  } else if (run_mode == "forced_atm") {
    p_args$sst_obs_file <- "ZC_model/Forcing/SST/ERSST_v5_atm_256_anm_2010_2015.nc"
  }
  if (!is.null(opts$sst_obs_var)) p_args$sst_obs_var <- opts$sst_obs_var
  if (!is.null(opts$u_obs))       p_args$u_obs_file  <- opts$u_obs
  if (!is.null(opts$u_obs_var))   p_args$u_obs_var   <- opts$u_obs_var
  if (!is.null(opts$v_obs))       p_args$v_obs_file  <- opts$v_obs
  if (!is.null(opts$v_obs_var))   p_args$v_obs_var   <- opts$v_obs_var

  default_nc <- if (run_mode == "forced_atm") {
    file.path(opts$out_dir, "zc_forced_atm.nc")
  } else if (run_mode == "forced_ocn") {
    file.path(opts$out_dir, "zc_forced_ocn.nc")
  } else {
    file.path(opts$out_dir, "zc_sim.nc")
  }
  p_args$out_nc_file <- if (!is.null(opts$out_nc)) {
    opts$out_nc
  } else if (has_nc_pkg) {
    default_nc
  } else {
    NULL
  }

  n_years   <- if (!is.null(opts$years)) opts$years else if (run_mode == "forced_atm") 6 else 40
  init_pert <- if (!is.null(opts$init_pert)) opts$init_pert else if (run_mode == "coupled") "wwb" else "none"
  drop_yr   <- if (run_mode == "coupled") min(4.0, 0.25 * n_years) else 0.0

  cat("=================================================================\n")
  cat(" Zebiak & Cane (1987) Intermediate Coupled Model\n")
  cat(sprintf(" Backend: %s | Mode: %s | Climatology: %s | Years: %.1f\n",
              opts$backend, run_mode, clim_src, n_years))
  if (!is.null(opts$restart_in)) cat(sprintf(" Restart in : %s\n", opts$restart_in))
  cat("=================================================================\n\n")

  params <- do.call(zc_parameters, p_args)

  if (opts$backend == "torch") {
    model <- zc_torch_init(params, spinup_years = opts$spinup_years,
                           device = opts$device, dtype = opts$dtype, verbose = TRUE)
    sim <- zc_torch_run(
      model           = model,
      n_years         = n_years,
      init_pert       = init_pert,
      pert_amp        = opts$pert_amp,
      pert_months     = opts$pert_months,
      save_every_days = opts$save_days,
      save_2d         = TRUE,
      seed            = opts$seed,
      restart_in      = opts$restart_in,
      restart_out     = opts$restart_out,
      spinup_drop_yr  = drop_yr,
      verbose         = TRUE
    )
  } else {
    model <- zc_init(params, spinup_years = opts$spinup_years, verbose = TRUE)
    sim <- zc_run(
      model           = model,
      n_years         = n_years,
      init_pert       = init_pert,
      pert_amp        = opts$pert_amp,
      pert_months     = opts$pert_months,
      save_every_days = opts$save_days,
      save_2d         = TRUE,
      seed            = opts$seed,
      restart_in      = opts$restart_in,
      restart_out     = opts$restart_out,
      spinup_drop_yr  = drop_yr,
      verbose         = TRUE
    )
  }

  # Summary diagnostics
  idx <- which(sim$time_yr > drop_yr)
  if (length(idx) < 12L) idx <- seq_along(sim$time_yr)
  n3  <- sim$indices$nino3[idx]
  n34 <- sim$indices$nino34[idx]
  wwv <- sim$indices$wwv[idx]

  cat(sprintf("\n--- ENSO Summary Diagnostics (Years %.1f-%.1f) ---\n",
              min(sim$time_yr[idx]), max(sim$time_yr[idx])))
  cat(sprintf("  Nino 3   range : [%+5.2f, %+5.2f] deg C | std = %.2f deg C\n",
              min(n3, na.rm = TRUE), max(n3, na.rm = TRUE), sd(n3, na.rm = TRUE)))
  cat(sprintf("  Nino 3.4 range : [%+5.2f, %+5.2f] deg C | std = %.2f deg C\n",
              min(n34, na.rm = TRUE), max(n34, na.rm = TRUE), sd(n34, na.rm = TRUE)))
  if (run_mode != "forced_atm") {
    n3_detr <- n3 - mean(n3, na.rm = TRUE)
    hann    <- 0.5 * (1.0 - cos(2.0 * pi * (seq_along(n3_detr) - 1L) / max(1L, length(n3_detr) - 1L)))
    psd     <- Mod(fft(n3_detr * hann))^2
    freqs   <- (0:(length(n3_detr) - 1L)) / (length(n3_detr) / 12.0)
    half    <- which(freqs >= 0.1 & freqs <= 1.2)
    dom_per <- if (length(half) > 0L) 1.0 / freqs[half[which.max(psd[half])]] else NA_real_
    cc      <- ccf(wwv, n3, lag.max = min(24L, length(n3) - 2L), plot = FALSE)
    best    <- which.max(cc$acf)
    skew_n3 <- mean((n3 - mean(n3))^3) / (sd(n3)^3)
    cat(sprintf("  WWV      range : [%+5.1f, %+5.1f] m     | std = %.1f m\n",
                min(wwv), max(wwv), sd(wwv)))
    cat(sprintf("  Nino 3 skewness            : %+.2f\n", skew_n3))
    cat(sprintf("  Dominant ENSO period       : %.2f years\n", dom_per))
    cat(sprintf("  Recharge lag (WWV -> N3)   : r = %.2f at lag %+d months (WWV leads)\n",
                cc$acf[best], cc$lag[best]))
  }

  csv_path <- file.path(opts$out_dir, "enso_indices.csv")
  utils::write.csv(sim$indices, file = csv_path, row.names = FALSE)

  saved_files <- c(if (!is.null(sim$nc_file)) sim$nc_file else NULL, csv_path)

  if (!isTRUE(opts$no_plots) && requireNamespace("ncr", quietly = TRUE)) {
    plot_src <- if (!is.null(sim$nc_file) && file.exists(sim$nc_file)) sim$nc_file else sim
    f_ts   <- file.path(opts$out_dir, "enso_timeseries.png")
    f_hov  <- file.path(opts$out_dir, "enso_hovmoller.png")
    f_comp <- file.path(opts$out_dir, "enso_composites.png")
    f_gatm <- file.path(opts$out_dir, "enso_atm_global_composites.png")
    hov_yr <- if (n_years >= 20) c(n_years - 20, n_years) else c(0, n_years)

    if (run_mode != "forced_atm") {
      zc_plot_timeseries(plot_src, spinup_drop_yr = drop_yr, file = f_ts)
      saved_files <- c(saved_files, f_ts)
    }
    zc_plot_hovmoller(plot_src, year_range = hov_yr, file = f_hov)
    zc_plot_composites(plot_src, spinup_drop_yr = drop_yr, file = f_comp)
    saved_files <- c(saved_files, f_hov, f_comp)
    if (run_mode != "forced_ocn") {
      zc_plot_global_atm_composites(plot_src, spinup_drop_yr = drop_yr, file = f_gatm)
      saved_files <- c(saved_files, f_gatm)
    }
  }

  cat("\nOutputs saved:\n")
  for (sf in saved_files) cat(sprintf("  - %s\n", sf))
}
