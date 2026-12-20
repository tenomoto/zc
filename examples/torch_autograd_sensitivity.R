# ==============================================================================
# Example 2: Differentiable Modeling & Adjoint Sensitivity with torch for R
#
# Uses reverse-mode automatic differentiation (autograd) through the coupled
# Zebiak-Cane (1987) atmosphere -> ocean -> SST solver to compute exact spatial
# sensitivities of a 30-day Nino 3 SST forecast with respect to:
#   1) Initial SST anomaly field T0(x, y)
#   2) Initial thermocline depth anomaly field h0(x, y)
# Verifies the adjoint gradients against finite differences and plots both
# sensitivity maps via ncr.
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

source("torch/utils.R")
source("torch/atmosphere.R")
source("torch/ocean.R")
source("torch/sst.R")
source("torch/model.R")

out_dir <- "output/examples"
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

# 1. Initialize torch-backed model in double precision on CPU
p <- zc_parameters(clim_source = "netcdf")
m <- zc_torch_init(p, spinup_years = 4L, device = "cpu", dtype = "float64", verbose = TRUE)

grid <- m$grid
dev  <- m$device
dtp  <- m$dtype

# Helper: differentiable N-step coupled rollout from (T_init, h_init_o) -> Nino 3 mean
rollout_nino3 <- function(T_init, h_init_o, n_steps = 6L, start_doy = 150.0) {
  T_cur <- T_init
  oc    <- zc_torch_init_ocean(p, grid, dev, dtp)$state
  oc$h_o <- h_init_o
  oc$h_s <- h_init_o$index_select(1L, m$tgrid$idx_y_s_in_o_t)

  for (k in seq_len(n_steps)) {
    doy_k <- (start_doy + (k - 0.5) * p$dt_days) %% p$days_year
    cl    <- zc_torch_interp_clim(m$tclim, day_of_year = doy_k, params = p)
    atm   <- zc_torch_step_atmosphere(
      T_cur, cl$T_bar_s, cl$u_a_bar, cl$v_a_bar, cl$c_bar_a,
      m$atm_solver, m$tgrid, p
    )
    oc    <- zc_torch_step_ocean(oc, atm$tau_x_o, atm$tau_y_o, m$ocean_solver, m$tgrid, p)
    T_cur <- zc_torch_step_sst(T_cur, oc$h_s, oc$u1_s, oc$v1_s, oc$w1_s, cl, m$tgrid, p)
  }

  nino3_mask <- zc_to_tensor(grid$mask_nino3 * 1.0, dev, dtp)
  (T_cur * nino3_mask)$sum() / nino3_mask$sum()
}

# 2. Differentiate a 30-day (6 x 5-day) boreal-summer coupled rollout starting June 1
n_steps   <- 6L
start_doy <- 150.0

T0 <- torch::torch_zeros(c(grid$ny_s, grid$nx_s), dtype = dtp, device = dev, requires_grad = TRUE)
h0 <- torch::torch_zeros(c(grid$ny_o, grid$nx_o), dtype = dtp, device = dev, requires_grad = TRUE)

J <- rollout_nino3(T0, h0, n_steps = n_steps, start_doy = start_doy)
J$backward()

dJ_dT0 <- zc_to_r(T0$grad)                                       # degC per degC at grid cell
dJ_dh0 <- zc_to_r(h0$grad)[grid$idx_y_s_in_o, , drop = FALSE]    # degC per m at SST grid cell

# 3. Finite-difference verification at an equatorial central/eastern Pacific point
j_eq <- which(grid$lat_s == 0.0)
i_cp <- which.min(abs(grid$lon_s - 220.0))
j_eq_o <- grid$idx_y_s_in_o[j_eq]

eps_T <- 1e-5
T_p <- matrix(0.0, grid$ny_s, grid$nx_s); T_p[j_eq, i_cp] <- eps_T
T_m <- matrix(0.0, grid$ny_s, grid$nx_s); T_m[j_eq, i_cp] <- -eps_T
h_z <- torch::torch_zeros(c(grid$ny_o, grid$nx_o), dtype = dtp, device = dev)

torch::with_no_grad({
  J_Tp <- as.numeric(rollout_nino3(zc_to_tensor(T_p, dev, dtp), h_z, n_steps, start_doy)$to(device = "cpu"))
  J_Tm <- as.numeric(rollout_nino3(zc_to_tensor(T_m, dev, dtp), h_z, n_steps, start_doy)$to(device = "cpu"))
})
fd_T <- (J_Tp - J_Tm) / (2.0 * eps_T)
ag_T <- dJ_dT0[j_eq, i_cp]

eps_h <- 1e-3
h_p <- matrix(0.0, grid$ny_o, grid$nx_o); h_p[j_eq_o, i_cp] <- eps_h
h_m <- matrix(0.0, grid$ny_o, grid$nx_o); h_m[j_eq_o, i_cp] <- -eps_h
T_z <- torch::torch_zeros(c(grid$ny_s, grid$nx_s), dtype = dtp, device = dev)

torch::with_no_grad({
  J_hp <- as.numeric(rollout_nino3(T_z, zc_to_tensor(h_p, dev, dtp), n_steps, start_doy)$to(device = "cpu"))
  J_hm <- as.numeric(rollout_nino3(T_z, zc_to_tensor(h_m, dev, dtp), n_steps, start_doy)$to(device = "cpu"))
})
fd_h <- (J_hp - J_hm) / (2.0 * eps_h)
ag_h <- dJ_dh0[j_eq, i_cp]

cat(sprintf("\n--- Adjoint Gradient Verification (30-day rollout, 0N, %.0fE) ---\n", grid$lon_s[i_cp]))
cat(sprintf("  d(Nino3)/dT0 : autograd = %+.6e | FD = %+.6e | rel err = %.2e\n",
            ag_T, fd_T, abs(ag_T - fd_T) / max(abs(fd_T), 1e-12)))
cat(sprintf("  d(Nino3)/dh0 : autograd = %+.6e | FD = %+.6e | rel err = %.2e\n",
            ag_h, fd_h, abs(ag_h - fd_h) / max(abs(fd_h), 1e-12)))
cat(sprintf("  Max |d(Nino3)/dT0| = %.4e C/C  | Max |d(Nino3)/dh0| = %.4e C/m\n",
            max(abs(dJ_dT0)), max(abs(dJ_dh0))))

# 4. Save sensitivity fields to CF-1.8 NetCDF and visualize with ncr
nc_sens <- file.path(out_dir, "torch_adjoint_sensitivity.nc")
if (file.exists(nc_sens)) unlink(nc_sens)
nc <- RNetCDF::create.nc(nc_sens, format = "netcdf4")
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

# Scale by 1e3 for readable contour labels (milli-degC per unit perturbation per grid cell)
RNetCDF::var.def.nc(nc, "dNino3_dT0", "NC_DOUBLE", c("lon", "lat"))
RNetCDF::att.put.nc(nc, "dNino3_dT0", "units", "NC_CHAR", "1e-3 degC / degC")
RNetCDF::att.put.nc(nc, "dNino3_dT0", "long_name", "NC_CHAR", "Adjoint Sensitivity d(Nino3_30d)/dT0 (x10^3)")
RNetCDF::var.put.nc(nc, "dNino3_dT0", t(dJ_dT0 * 1e3))

RNetCDF::var.def.nc(nc, "dNino3_dh0", "NC_DOUBLE", c("lon", "lat"))
RNetCDF::att.put.nc(nc, "dNino3_dh0", "units", "NC_CHAR", "1e-3 degC / m")
RNetCDF::att.put.nc(nc, "dNino3_dh0", "long_name", "NC_CHAR", "Adjoint Sensitivity d(Nino3_30d)/dh0 (x10^3)")
RNetCDF::var.put.nc(nc, "dNino3_dh0", t(dJ_dh0 * 1e3))
RNetCDF::close.nc(nc)

png_path <- file.path(out_dir, "torch_adjoint_sensitivity.png")
ncr_h <- ncr::nc_open(nc_sens)
s_T <- ncr::nc_slice(ncr_h, var = "dNino3_dT0", lat = c(-18, 18))
s_h <- ncr::nc_slice(ncr_h, var = "dNino3_dh0", lat = c(-18, 18))

lev_T <- zc_sym_levels(s_T$z, min_lim = 1.0,  nlevels = 13L)
lev_h <- zc_sym_levels(s_h$z, min_lim = 0.05, nlevels = 13L)

grDevices::png(png_path, width = 11.5, height = 7.4, units = "in", res = 150)
graphics::par(mfrow = c(2L, 1L), mar = c(4.0, 4.4, 2.8, 5.8))

plot(s_T, filled = TRUE, contour = TRUE, map = TRUE,
     levels = lev_T, col = zc_diverging_palette,
     main = "torch Autograd Adjoint: d(Nino 3 at +30d) / d(T0) [x10^-3 deg C / deg C]",
     xlab = "Longitude", ylab = "Latitude")
graphics::rect(210, -5, 270, 5, border = "black", lwd = 1.4, lty = 2)
graphics::abline(h = 0, lty = 3, col = "gray35")

plot(s_h, filled = TRUE, contour = TRUE, map = TRUE,
     levels = lev_h, col = zc_diverging_palette,
     main = "torch Autograd Adjoint: d(Nino 3 at +30d) / d(h0) [x10^-3 deg C / m]",
     xlab = "Longitude", ylab = "Latitude")
graphics::rect(210, -5, 270, 5, border = "black", lwd = 1.4, lty = 2)
graphics::abline(h = 0, lty = 3, col = "gray35")

grDevices::dev.off()
ncr::nc_close(ncr_h)
cat("Saved adjoint sensitivity figure:", png_path, "\n")
