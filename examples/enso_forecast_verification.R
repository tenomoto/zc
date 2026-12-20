# ==============================================================================
# Example 3: Retrospective ENSO Coupled Forecast & Verification (2010-2015)
#
# Demonstrates an operational-style coupled ENSO forecast & verification suite
# using ONLY the observed NetCDF datasets bundled in ZC_model/Forcing/:
#   1. Initialization: Every 2 months from Jun 2010 through Jun 2015 (31 start
#      dates), write an observed ERSST v5 SST anomaly field from
#      ZC_model/Forcing/SST/ERSST_v5_atm_256_anm_2010_2015.nc into a NetCDF
#      restart file (neutral ocean initial state, since no interannual observed
#      subsurface or wind-stress reanalysis is bundled in ZC_model/Forcing/).
#   2. Free Coupled Forecasts: Run a 6-month free coupled ZC87 integration
#      (run_mode = "coupled", init_pert = "none") from each restart file.
#   3. Verification: Evaluate Niño 3.4 and Niño 3 Anomaly Correlation (ACC) and
#      RMSE across 1-6 month lead times against ERSST v5 observations and
#      persistence, and produce an ncr spatial verification map comparing the
#      5-month lead forecast for Nov 2015 (initialized Jun 2015) against ERSST v5.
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

out_dir <- "output/examples"
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

obs_sst_file <- "ZC_model/Forcing/SST/ERSST_v5_atm_256_anm_2010_2015.nc"
if (!file.exists(obs_sst_file)) {
  stop("Observed ERSST v5 anomaly file not found: ", obs_sst_file, call. = FALSE)
}

# 1. Initialize observed-climatology coupled model
p <- zc_parameters(
  clim_source = "netcdf",
  start_date  = "2010-01-01"
)
model <- zc_init(p, spinup_years = 4L, verbose = TRUE)
grid  <- model$grid

# 2. Load 2010-2015 observed ERSST v5 anomalies onto the model SST grid
obs_s <- zc_load_forcing_nc(obs_sst_file, "sst", grid$lon_s, grid$lat_s,
                            periodic_lon = FALSE, fill_na = "zero")
obs_dates <- obs_s$posix
n_obs     <- length(obs_dates)
obs_n3    <- apply(obs_s$data, 3L, function(m) mean(m[grid$mask_nino3],  na.rm = TRUE))
obs_n34   <- apply(obs_s$data, 3L, function(m) mean(m[grid$mask_nino34], na.rm = TRUE))

# 3. Launch 31 retrospective 6-month free coupled forecasts (Jun 2010 .. Jun 2015)
init_indices <- seq(6L, 66L, by = 2L) # every 2 months: Jun 2010 -> Jun 2015
max_lead     <- 6L
n_fcst       <- length(init_indices)

fcst_n34  <- matrix(NA_real_, nrow = n_fcst, ncol = max_lead + 1L)
fcst_n3   <- matrix(NA_real_, nrow = n_fcst, ncol = max_lead + 1L)
fcst_time <- matrix(NA_real_, nrow = n_fcst, ncol = max_lead + 1L)
obs_m_n34 <- matrix(NA_real_, nrow = n_fcst, ncol = max_lead + 1L)
obs_m_n3  <- matrix(NA_real_, nrow = n_fcst, ncol = max_lead + 1L)

# Featured case study: Jun 2015 init (idx 66) -> 5-month lead Nov 2015 El Nino peak
case_init_idx <- 66L
case_lead     <- 5L
case_fcst_T   <- NULL
case_fcst_ua  <- NULL
case_fcst_va  <- NULL

oc_zero <- zc_init_ocean(p, grid)$state
tmp_rst <- tempfile(pattern = "zc_fcst_rst_", fileext = ".nc")
on.exit(unlink(tmp_rst), add = TRUE)

cat(sprintf("\nRunning %d retrospective %d-month coupled forecasts (2010-2015)...\n",
            n_fcst, max_lead))
for (k in seq_len(n_fcst)) {
  idx0 <- init_indices[k]
  d0   <- format(obs_dates[idx0], "%Y-%m-%d")

  # Write observed SST initial condition (+ neutral ocean) to NetCDF restart file
  zc_write_restart_nc(
    state      = list(oc_state = oc_zero, T_anom = obs_s$data[, , idx0]),
    grid       = grid,
    file       = tmp_rst,
    time_days  = 0.0,
    start_date = d0
  )

  # Run 6-month free coupled forecast from the restart file
  m_k <- model
  m_k$params$start_date <- d0
  sim_k <- zc_run(
    m_k,
    n_years         = 0.52,
    init_pert       = "none",
    save_every_days = 30.0,
    save_2d         = (idx0 == case_init_idx),
    restart_in      = tmp_rst,
    out_nc_file     = NULL,
    verbose         = FALSE
  )

  fcst_n34[k, 1L]  <- obs_n34[idx0]
  fcst_n3[k, 1L]   <- obs_n3[idx0]
  obs_m_n34[k, 1L] <- obs_n34[idx0]
  obs_m_n3[k, 1L]  <- obs_n3[idx0]
  fcst_time[k, 1L] <- as.numeric(obs_dates[idx0])

  n_avail <- min(max_lead, nrow(sim_k$indices))
  for (L in seq_len(n_avail)) {
    fcst_n34[k, L + 1L]  <- sim_k$indices$nino34[L]
    fcst_n3[k, L + 1L]   <- sim_k$indices$nino3[L]
    fcst_time[k, L + 1L] <- as.numeric(obs_dates[idx0]) + sim_k$time_days[L] * 86400.0
    if (idx0 + L <= n_obs) {
      obs_m_n34[k, L + 1L] <- obs_n34[idx0 + L]
      obs_m_n3[k, L + 1L]  <- obs_n3[idx0 + L]
    }
  }

  if (idx0 == case_init_idx) {
    case_fcst_T  <- sim_k$T_hist[, , case_lead]
    case_fcst_ua <- sim_k$ua_hist[, , case_lead]
    case_fcst_va <- sim_k$va_hist[, , case_lead]
  }
}

# 4. Compute ACC & RMSE vs lead time (1..6 months) compared with Persistence
leads     <- seq_len(max_lead)
acc_n34   <- numeric(max_lead); rmse_n34  <- numeric(max_lead)
acc_pers  <- numeric(max_lead); rmse_pers <- numeric(max_lead)
acc_n3    <- numeric(max_lead); rmse_n3   <- numeric(max_lead)
n_pairs   <- integer(max_lead)

for (L in leads) {
  ok <- is.finite(fcst_n34[, L + 1L]) & is.finite(obs_m_n34[, L + 1L])
  n_pairs[L]   <- sum(ok)
  f_v <- fcst_n34[ok, L + 1L]
  o_v <- obs_m_n34[ok, L + 1L]
  p_v <- obs_m_n34[ok, 1L]

  acc_n34[L]   <- stats::cor(f_v, o_v)
  rmse_n34[L]  <- sqrt(mean((f_v - o_v)^2))
  acc_pers[L]  <- stats::cor(p_v, o_v)
  rmse_pers[L] <- sqrt(mean((p_v - o_v)^2))

  acc_n3[L]    <- stats::cor(fcst_n3[ok, L + 1L], obs_m_n3[ok, L + 1L])
  rmse_n3[L]   <- sqrt(mean((fcst_n3[ok, L + 1L] - obs_m_n3[ok, L + 1L])^2))
}

skill_df <- data.frame(
  lead_months = leads,
  n_cases     = n_pairs,
  acc_nino34  = round(acc_n34, 3),
  acc_pers34  = round(acc_pers, 3),
  rmse_nino34 = round(rmse_n34, 3),
  rmse_pers34 = round(rmse_pers, 3),
  acc_nino3   = round(acc_n3, 3),
  rmse_nino3  = round(rmse_n3, 3)
)
cat("\n--- 2010-2015 Retrospective Forecast Skill (verified vs ERSST v5) ---\n")
print(skill_df, row.names = FALSE)
utils::write.csv(skill_df, file.path(out_dir, "enso_forecast_skill.csv"), row.names = FALSE)

# 5. Plot forecast verification summary (Plumes + ACC + RMSE)
start_posix <- as.POSIXct("2010-01-01 00:00:00", tz = "UTC")
png_verif <- file.path(out_dir, "enso_forecast_verification.png")
grDevices::png(png_verif, width = 12.0, height = 8.2, units = "in", res = 150)
graphics::layout(matrix(c(1, 1, 2, 3), nrow = 2L, byrow = TRUE), heights = c(1.25, 1.0))

# Panel 1: Forecast Plumes vs Observed ERSST v5
graphics::par(mar = c(4.0, 4.6, 2.8, 1.8))
t_yr_obs <- 2010.0 + as.numeric(difftime(obs_dates, start_posix, units = "days")) / 365.25
ylim_p   <- range(c(obs_n34, fcst_n34, -2.5, 3.3), na.rm = TRUE) * 1.05

graphics::plot(t_yr_obs, obs_n34, type = "n",
               xlim = c(2010.0, 2016.2), ylim = ylim_p,
               xlab = "Year", ylab = "Nino 3.4 SST Anomaly (deg C)",
               main = "Retrospective 6-Month Coupled ZC87 Forecasts vs ERSST v5 (2010-2015)")
graphics::grid(col = "gray88")
graphics::abline(h = c(-0.5, 0, 0.5), lty = c(3, 1, 3),
                 col = c("steelblue", "gray45", "firebrick"))

plume_cols <- grDevices::colorRampPalette(c("#2B83BA", "#008837", "#FDAE61", "#D7191C"))(n_fcst)
for (k in seq_len(n_fcst)) {
  tx <- 2010.0 + (fcst_time[k, ] - as.numeric(start_posix)) / (365.25 * 86400.0)
  ok <- is.finite(tx) & is.finite(fcst_n34[k, ])
  is_case <- (init_indices[k] == case_init_idx)
  graphics::lines(tx[ok], fcst_n34[k, ok],
                  col = if (is_case) "#D7191C" else grDevices::adjustcolor(plume_cols[k], 0.65),
                  lwd = if (is_case) 2.8 else 1.25)
  graphics::points(tx[1L], fcst_n34[k, 1L], pch = 21,
                   bg = if (is_case) "#D7191C" else plume_cols[k], col = "white", cex = 0.85)
}
graphics::lines(t_yr_obs, obs_n34, col = "black", lwd = 2.6)
graphics::legend("topleft",
                 legend = c("Observed ERSST v5",
                            "6-mo Coupled Forecasts (bi-monthly, SST-init)",
                            "Jun 2015 Forecast (2015 El Nino case)"),
                 col = c("black", "#2B83BA", "#D7191C"),
                 lwd = c(2.6, 1.5, 2.8), bg = "white", cex = 0.86)

# Panel 2: Anomaly Correlation (ACC) vs Lead Time
graphics::par(mar = c(4.4, 4.6, 2.6, 1.4))
graphics::plot(leads, acc_n34, type = "b", pch = 19, lwd = 2.2, col = "#B2182B",
               ylim = c(-0.2, 1.02), xaxt = "n",
               xlab = "Forecast Lead Time (months)", ylab = "Anomaly Correlation (ACC)",
               main = "Nino 3.4 & Nino 3 Forecast Skill (ACC)")
graphics::axis(1, at = leads)
graphics::grid(col = "gray88")
graphics::abline(h = c(0.0, 0.5), lty = c(1, 2), col = c("gray45", "gray55"))
graphics::lines(leads, acc_pers, type = "b", pch = 17, lwd = 1.8, lty = 2, col = "#4D4D4D")
graphics::lines(leads, acc_n3,   type = "b", pch = 15, lwd = 1.6, lty = 3, col = "#2166AC")
graphics::legend("bottomleft",
                 legend = c("ZC87 Nino 3.4", "ZC87 Nino 3", "Persistence (Nino 3.4)"),
                 col = c("#B2182B", "#2166AC", "#4D4D4D"),
                 pch = c(19, 15, 17), lty = c(1, 3, 2), lwd = c(2.2, 1.6, 1.8),
                 bg = "white", cex = 0.85)

# Panel 3: RMSE vs Lead Time
graphics::par(mar = c(4.4, 4.6, 2.6, 1.8))
ymax_r <- max(c(rmse_n34, rmse_pers, rmse_n3), na.rm = TRUE) * 1.15
graphics::plot(leads, rmse_n34, type = "b", pch = 19, lwd = 2.2, col = "#B2182B",
               ylim = c(0.0, ymax_r), xaxt = "n",
               xlab = "Forecast Lead Time (months)", ylab = "RMSE (deg C)",
               main = "Nino 3.4 & Nino 3 Forecast Error (RMSE)")
graphics::axis(1, at = leads)
graphics::grid(col = "gray88")
graphics::lines(leads, rmse_pers, type = "b", pch = 17, lwd = 1.8, lty = 2, col = "#4D4D4D")
graphics::lines(leads, rmse_n3,   type = "b", pch = 15, lwd = 1.6, lty = 3, col = "#2166AC")
graphics::legend("topleft",
                 legend = c("ZC87 Nino 3.4", "ZC87 Nino 3", "Persistence (Nino 3.4)"),
                 col = c("#B2182B", "#2166AC", "#4D4D4D"),
                 pch = c(19, 15, 17), lty = c(1, 3, 2), lwd = c(2.2, 1.6, 1.8),
                 bg = "white", cex = 0.85)

grDevices::dev.off()
cat("Saved forecast verification figure:", png_verif, "\n")

# 6. Spatial verification of the 5-month lead forecast for Nov 2015 El Nino via ncr
nc_case <- file.path(out_dir, "enso_forecast_2015_verif.nc")
if (file.exists(nc_case)) unlink(nc_case)
nc <- RNetCDF::create.nc(nc_case, format = "netcdf4")
RNetCDF::dim.def.nc(nc, "lon", grid$nx_s)
RNetCDF::dim.def.nc(nc, "lat", grid$ny_s)

RNetCDF::var.def.nc(nc, "lon", "NC_DOUBLE", "lon")
RNetCDF::att.put.nc(nc, "lon", "units", "NC_CHAR", "degrees_east")
RNetCDF::att.put.nc(nc, "lon", "axis",  "NC_CHAR", "X")
RNetCDF::var.put.nc(nc, "lon", as.numeric(grid$lon_s))

RNetCDF::var.def.nc(nc, "lat", "NC_DOUBLE", "lat")
RNetCDF::att.put.nc(nc, "lat", "units", "NC_CHAR", "degrees_north")
RNetCDF::att.put.nc(nc, "lat", "axis",  "NC_CHAR", "Y")
RNetCDF::var.put.nc(nc, "lat", as.numeric(grid$lat_s))

obs_nov2015 <- obs_s$data[, , 71L] # 2015-11-15
RNetCDF::var.def.nc(nc, "ssta_fcst", "NC_DOUBLE", c("lon", "lat"))
RNetCDF::att.put.nc(nc, "ssta_fcst", "units", "NC_CHAR", "degC")
RNetCDF::var.put.nc(nc, "ssta_fcst", t(case_fcst_T))

RNetCDF::var.def.nc(nc, "ua_fcst", "NC_DOUBLE", c("lon", "lat"))
RNetCDF::att.put.nc(nc, "ua_fcst", "units", "NC_CHAR", "m s-1")
RNetCDF::var.put.nc(nc, "ua_fcst", t(case_fcst_ua))

RNetCDF::var.def.nc(nc, "va_fcst", "NC_DOUBLE", c("lon", "lat"))
RNetCDF::att.put.nc(nc, "va_fcst", "units", "NC_CHAR", "m s-1")
RNetCDF::var.put.nc(nc, "va_fcst", t(case_fcst_va))

RNetCDF::var.def.nc(nc, "ssta_obs", "NC_DOUBLE", c("lon", "lat"))
RNetCDF::att.put.nc(nc, "ssta_obs", "units", "NC_CHAR", "degC")
RNetCDF::var.put.nc(nc, "ssta_obs", t(obs_nov2015))
RNetCDF::close.nc(nc)

png_map <- file.path(out_dir, "enso_forecast_2015_map.png")
ncr_h <- ncr::nc_open(nc_case)
s_f <- ncr::nc_slice(ncr_h, var = "ssta_fcst", uv = c("ua_fcst", "va_fcst"), lat = c(-22, 22))
s_o <- ncr::nc_slice(ncr_h, var = "ssta_obs", lat = c(-22, 22))
lev_m <- zc_sym_levels(c(s_f$z, s_o$z), min_lim = 3.5, nlevels = 15L)

n34_fcst_nov <- mean(case_fcst_T[grid$mask_nino34], na.rm = TRUE)
n34_obs_nov  <- obs_n34[71L]
pat_cor      <- stats::cor(as.numeric(case_fcst_T[abs(grid$lat_s) <= 15, ]),
                           as.numeric(obs_nov2015[abs(grid$lat_s) <= 15, ]),
                           use = "complete.obs")
cat(sprintf("Nov 2015 5-mo Forecast: Nino 3.4 = %+.2f C vs Obs %+.2f C (15S-15N pattern r = %.2f)\n",
            n34_fcst_nov, n34_obs_nov, pat_cor))

grDevices::png(png_map, width = 11.5, height = 7.6, units = "in", res = 150)
graphics::par(mfrow = c(2L, 1L), mar = c(4.2, 4.4, 2.8, 5.8))

plot(s_f, filled = TRUE, contour = TRUE, map = TRUE,
     levels = lev_m, col = zc_diverging_palette,
     skip = 3L, length = 0.045,
     main = sprintf("5-Month Lead Coupled Forecast for Nov 2015 (Init Jun 2015 | Nino 3.4 = %+.2f C, r = %.2f)",
                    n34_fcst_nov, pat_cor),
     xlab = "Longitude", ylab = "Latitude")
graphics::abline(h = 0, lty = 3, col = "gray35")

plot(s_o, filled = TRUE, contour = TRUE, map = TRUE,
     levels = lev_m, col = zc_diverging_palette,
     main = sprintf("Observed ERSST v5 SST Anomaly for Nov 2015 (Nino 3.4 = %+.2f C)",
                    n34_obs_nov),
     xlab = "Longitude", ylab = "Latitude")
graphics::abline(h = 0, lty = 3, col = "gray35")

grDevices::dev.off()
ncr::nc_close(ncr_h)
cat("Saved Nov 2015 spatial verification figure:", png_map, "\n")
