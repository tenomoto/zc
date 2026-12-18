# ==============================================================================
# Zebiak & Cane (1987) Coupled Ocean-Atmosphere Model (R + RNetCDF + ncr)
# Main Simulation & Diagnostic Driver Script
#
# Usage:
#   Rscript run_zc.R                  # Observed/analysed NetCDF climatology (if available)
#   Rscript run_zc.R netcdf           # Observed/analysed NetCDF climatology (ERSSTv5 + JRA55-do)
#   Rscript run_zc.R analytic         # Idealized analytic ZC87 climatology
#   Rscript run_zc.R forced_atm       # Observed 2010-2015 ERSSTv5 forced atmosphere hindcast
# ==============================================================================

source("R/parameters.R")
source("R/netcdf_io.R")
source("R/grid.R")
source("R/atmosphere.R")
source("R/ocean.R")
source("R/climatology.R")
source("R/sst.R")
source("R/model.R")
source("R/plots.R")

args <- commandArgs(trailingOnly = TRUE)
mode_arg <- if (length(args) >= 1L) tolower(args[1L]) else "auto"

has_nc_pkg <- requireNamespace("RNetCDF", quietly = TRUE)
has_obs_nc <- file.exists("ZC_model/Forcing/SST/ERSST_v5_atm_256_clm.nc") &&
  file.exists("ZC_model/Forcing/WIND/jra55do_v1.3_u10_clm_atm_256.nc") &&
  file.exists("ZC_model/Forcing/WIND/jra55do_v1.3_v10_clm_atm_256.nc")

if (mode_arg == "auto") {
  mode_arg <- if (has_nc_pkg && has_obs_nc) "netcdf" else "analytic"
}

cat("=================================================================\n")
cat(" Zebiak & Cane (1987) Intermediate Coupled Model (R / RNetCDF / ncr)\n")
cat(sprintf(" Configuration mode: %s\n", mode_arg))
cat("=================================================================\n\n")

if (!dir.exists("output")) dir.create("output", recursive = TRUE)

if (mode_arg == "forced_atm") {
  params <- zc_parameters(
    clim_source  = "netcdf",
    run_mode     = "forced_atm",
    start_date   = "2010-01-01",
    sst_obs_file = "ZC_model/Forcing/SST/ERSST_v5_atm_256_anm_2010_2015.nc",
    sst_obs_var  = "sst",
    out_nc_file  = "output/zc_forced_atm_2010_2015.nc"
  )
  model <- zc_init(params, spinup_years = 2L, verbose = TRUE)
  sim <- zc_run(
    model           = model,
    n_years         = 6,
    init_pert       = "none",
    save_every_days = 30.0,
    save_2d         = TRUE,
    spinup_drop_yr  = 0.0,
    verbose         = TRUE
  )
  utils::write.csv(sim$indices, file = "output/enso_indices_forced_atm.csv", row.names = FALSE)
  zc_plot_hovmoller(sim$nc_file, year_range = c(0, 6),
                    file = "output/forced_atm_hovmoller.png")
  zc_plot_composites(sim$nc_file, file = "output/forced_atm_composites.png")
  cat("\nForced-atmosphere outputs saved to output/:\n")
  cat("  - output/zc_forced_atm_2010_2015.nc\n")
  cat("  - output/enso_indices_forced_atm.csv\n")
  cat("  - output/forced_atm_hovmoller.png\n")
  cat("  - output/forced_atm_composites.png\n")
  quit(save = "no", status = 0L)
}

# 1. Configure and initialize coupled model (4-year ocean climatology spin-up)
if (mode_arg == "netcdf") {
  params <- zc_parameters(
    clim_source = "netcdf",
    out_nc_file = "output/zc_sim.nc"
  )
} else {
  params <- zc_parameters(
    clim_source = "analytic",
    out_nc_file = if (has_nc_pkg) "output/zc_sim.nc" else NULL
  )
}
model <- zc_init(params, spinup_years = 4L, verbose = TRUE)

# 2. Run a 40-year coupled simulation initialized with a 4-month westerly wind burst
sim <- zc_run(
  model           = model,
  n_years         = 40,
  init_pert       = "wwb",
  pert_amp        = 0.03,
  pert_months     = 4,
  save_every_days = 30.0,
  save_2d         = TRUE,
  seed            = 42L,
  spinup_drop_yr  = 4.0,
  verbose         = TRUE
)

# 3. Compute post-spinup ENSO summary statistics (years 5..40)
idx <- which(sim$time_yr > 4.0)
n3  <- sim$indices$nino3[idx]
n34 <- sim$indices$nino34[idx]
wwv <- sim$indices$wwv[idx]

n3_detr <- n3 - mean(n3, na.rm = TRUE)
hann    <- 0.5 * (1.0 - cos(2.0 * pi * (seq_along(n3_detr) - 1L) / (length(n3_detr) - 1L)))
psd     <- Mod(fft(n3_detr * hann))^2
freqs   <- (0:(length(n3_detr) - 1L)) / (length(n3_detr) / 12.0)
half    <- which(freqs >= 0.1 & freqs <= 1.2)
dom_per <- 1.0 / freqs[half[which.max(psd[half])]]

cc   <- ccf(wwv, n3, lag.max = 24L, plot = FALSE)
best <- which.max(cc$acf)

skew_n3 <- mean((n3 - mean(n3))^3) / (sd(n3)^3)
mon_sd  <- tapply(n3, sim$month[idx], sd)
pk_mon  <- month.abb[as.integer(names(which.max(mon_sd)))]

cat("\n--- ENSO Summary Diagnostics (Years 5-40) ---\n")
cat(sprintf("  Nino 3   range : [%+5.2f, %+5.2f] deg C | std = %.2f deg C | skewness = %+.2f\n",
            min(n3), max(n3), sd(n3), skew_n3))
cat(sprintf("  Nino 3.4 range : [%+5.2f, %+5.2f] deg C | std = %.2f deg C\n",
            min(n34), max(n34), sd(n34)))
cat(sprintf("  WWV      range : [%+5.1f, %+5.1f] m     | std = %.1f m\n",
            min(wwv), max(wwv), sd(wwv)))
cat(sprintf("  Dominant ENSO period       : %.2f years\n", dom_per))
cat(sprintf("  Recharge lag (WWV -> N3)   : r = %.2f at lag %+d months (WWV leads)\n",
            cc$acf[best], cc$lag[best]))
cat(sprintf("  Peak variability month     : %s (std = %.2f deg C)\n", pk_mon, max(mon_sd)))

# 4. Save CSV indices and generate diagnostic figures via ncr from NetCDF output
utils::write.csv(sim$indices, file = "output/enso_indices.csv", row.names = FALSE)

plot_src <- if (!is.null(sim$nc_file) && file.exists(sim$nc_file)) sim$nc_file else sim
zc_plot_timeseries(plot_src, spinup_drop_yr = 4.0, file = "output/enso_timeseries.png")
zc_plot_hovmoller(plot_src, year_range = c(20, 40), file = "output/enso_hovmoller.png")
zc_plot_composites(plot_src, spinup_drop_yr = 4.0, file = "output/enso_composites.png")

cat("\nOutputs saved to output/:\n")
if (!is.null(sim$nc_file)) cat(sprintf("  - %s\n", sim$nc_file))
cat("  - output/enso_indices.csv\n")
cat("  - output/enso_timeseries.png\n")
cat("  - output/enso_hovmoller.png\n")
cat("  - output/enso_composites.png\n")
