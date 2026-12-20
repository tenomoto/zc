# ==============================================================================
# Zebiak & Cane (1987) Model Verification Suite (Pure Base R)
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

assert_true <- function(cond, msg) {
  if (!isTRUE(cond)) {
    stop("FAILED: ", msg, call. = FALSE)
  }
  cat(sprintf("  [PASS] %s\n", msg))
}

cat("==========================================================\n")
cat("Zebiak & Cane (1987) Base R Verification Suite\n")
cat("==========================================================\n")

params <- zc_parameters()
grid   <- zc_grid(params)

# ------------------------------------------------------------------------------
# 1. Grid & Interpolation Operators
# ------------------------------------------------------------------------------
cat("\n1. Testing grid alignment and interpolation conservation...\n")
assert_true(all(grid$lat_o[grid$idx_y_s_in_o] == grid$lat_s),
            "SST latitudes are an exact subset of ocean C-grid latitudes")
assert_true(all(grid$lat_a[grid$idx_y_s_in_a] == grid$lat_s),
            "SST latitudes are an exact subset of atmospheric latitudes")
row_err_a2o <- max(abs(rowSums(grid$W_x_a2o) - 1.0))
row_err_y   <- max(abs(rowSums(grid$W_y_a2o) - 1.0))
assert_true(row_err_a2o < 1e-14 && row_err_y < 1e-14,
            sprintf("Interpolation weights partition unity (max err = %.1e)", max(row_err_a2o, row_err_y)))

# ------------------------------------------------------------------------------
# 2. Gill (1980) Matsuno-Gill Atmospheric Response
# ------------------------------------------------------------------------------
cat("\n2. Testing Gill (1980) steady tropical atmosphere solver...\n")
atm_solver <- zc_init_atmosphere(params, grid)

LON_a <- matrix(rep(grid$lon_a, each = grid$ny_a), nrow = grid$ny_a, ncol = grid$nx_a)
LAT_a <- matrix(rep(grid$lat_a, times = grid$nx_a), nrow = grid$ny_a, ncol = grid$nx_a)
T_patch <- 1.0 * exp(-((LON_a - 180.0) / 25.0)^2 - (LAT_a / 6.0)^2)
Q_test  <- params$alpha_q * T_patch * exp((28.0 - params$t_ref_q) / params$t_scale_q)

gill <- zc_solve_gill(Q_test, atm_solver)
eq_j <- which(grid$lat_a == 0.0)
i_west <- which.min(abs(grid$lon_a - 155.0))
i_cent <- which.min(abs(grid$lon_a - 180.0))
i_east <- which.min(abs(grid$lon_a - 220.0))

assert_true(gill$p[eq_j, i_cent] < 0.0,
            sprintf("Low surface pressure at heating center: p = %.2f m^2/s^2", gill$p[eq_j, i_cent]))
assert_true(gill$conv[eq_j, i_cent] > 0.0,
            sprintf("Surface convergence at heating center: c = %.2e s^-1", gill$conv[eq_j, i_cent]))
assert_true(gill$u[eq_j, i_west] > 0.0,
            sprintf("Westerly wind west of heating (155 E): u = %+.3f m/s", gill$u[eq_j, i_west]))
assert_true(gill$u[eq_j, i_east] < 0.0,
            sprintf("Easterly wind east of heating (220 E): u = %+.3f m/s", gill$u[eq_j, i_east]))
sym_err_u <- max(abs(gill$u - gill$u[rev(seq_len(grid$ny_a)), ]))
sym_err_v <- max(abs(gill$v + gill$v[rev(seq_len(grid$ny_a)), ]))
assert_true(sym_err_u < 1e-10 && sym_err_v < 1e-10,
            sprintf("Equatorial symmetry preserved (u err=%.1e, v err=%.1e)", sym_err_u, sym_err_v))

# ------------------------------------------------------------------------------
# 3. Free Ocean Equatorial Kelvin Wave Propagation Speed & Sverdrup Balance
# ------------------------------------------------------------------------------
cat("\n3. Testing C-grid ocean Kelvin wave speed and Sverdrup thermocline tilt...\n")
params_undamp <- zc_parameters(r_o = 0.0, A_h = 0.0)
oc_u <- zc_init_ocean(params_undamp, grid)
st_u <- oc_u$state

# Initialize exact equatorial Kelvin wave packet: h(x,y) = A*exp(-((x-x0)/L)^2)*exp(-y^2/(2*Lo^2)),
# u(x,y) = (c_o / H) * h(x,y), v = 0
LON_o <- matrix(rep(grid$lon_o, each = grid$ny_o), nrow = grid$ny_o, ncol = grid$nx_o)
LAT_o <- matrix(rep(grid$lat_o, times = grid$nx_o), nrow = grid$ny_o, ncol = grid$nx_o)
Y_o   <- LAT_o * params$deg_to_m
h_init <- 10.0 * exp(-((LON_o - 160.0) / 10.0)^2) * exp(-0.5 * (Y_o / params$L_o)^2)
st_u$h_o <- h_init
st_u$u_c <- (params$c_o / params$H) * 0.5 * (h_init[, -grid$nx_o] + h_init[, -1L])

zero_tau <- matrix(0.0, nrow = grid$ny_o, ncol = grid$nx_o)
# Propagate 25 days (5 coupled steps)
for (k in 1L:5L) {
  st_u <- zc_step_ocean(st_u, zero_tau, zero_tau, oc_u$solver, grid, params_undamp)
}
eq_o <- which(grid$lat_o == 0.0)
peak_lon <- grid$lon_o[which.max(st_u$h_o[eq_o, ])]
expected_lon <- 160.0 + params$c_o * (25.0 * params$sec_day) / params$deg_to_m
err_lon <- abs(peak_lon - expected_lon)
assert_true(err_lon <= 3.0,
            sprintf("Kelvin wave peak after 25d: %.1f E (expected %.1f E, err=%.1f deg)",
                    peak_lon, expected_lon, err_lon))

# Verify equatorial Sverdrup tilt under uniform -0.05 Pa easterly wind stress
oc_sv <- zc_init_ocean(params, grid)
st_sv <- oc_sv$state
tau_sv <- -0.05 * exp(-(LAT_o / 16.0)^2)
for (k in 1L:144L) { # 2 years spin-up
  st_sv <- zc_step_ocean(st_sv, tau_sv, zero_tau, oc_sv$solver, grid, params)
}
dh_sim <- st_sv$h_o[eq_o, grid$nx_o] - st_sv$h_o[eq_o, 1L]
dh_exact <- -0.05 * (grid$x_o[grid$nx_o] - grid$x_o[1L]) / (params$rho_0 * params$c_o^2)
rel_err_sv <- abs(dh_sim - dh_exact) / abs(dh_exact)
assert_true(rel_err_sv < 0.12,
            sprintf("Sverdrup tilt dh = %.1f m vs analytic %.1f m (rel err = %.1f%%)",
                    dh_sim, dh_exact, 100 * rel_err_sv))

# ------------------------------------------------------------------------------
# 4. Surface Ekman Divergence, Upwelling Sign, and Exact Mass Conservation
# ------------------------------------------------------------------------------
cat("\n4. Testing surface Ekman upwelling and conservative divergence...\n")
oc_ek <- zc_init_ocean(params, grid)
tau_east <- matrix(-0.04, nrow = grid$ny_o, ncol = grid$nx_o)
st_ek <- zc_step_ocean(oc_ek$state, tau_east, zero_tau, oc_ek$solver, grid, params)
mid_x <- grid$nx_o %/% 2L
assert_true(st_ek$w1_o[eq_o, mid_x] > 0.0,
            sprintf("Equatorial upwelling under -0.04 Pa easterlies: w1 = %+.2e m/s (%.2f m/day)",
                    st_ek$w1_o[eq_o, mid_x], st_ek$w1_o[eq_o, mid_x] * 86400))
assert_true(st_ek$v1_o[eq_o + 2L, mid_x] > 0.0 && st_ek$v1_o[eq_o - 2L, mid_x] < 0.0,
            "Poleward Ekman divergence north/south of equator under easterlies")
mass_err <- abs(sum(st_ek$w1_o)) / sum(abs(st_ek$w1_o))
assert_true(mass_err < 1e-14,
            sprintf("Exact basin-integrated mixed-layer upwelling conservation (err = %.1e)", mass_err))

# ------------------------------------------------------------------------------
# 5. Subsurface Temperature Parameterization T_sub(h)
# ------------------------------------------------------------------------------
cat("\n5. Testing T_sub(h) nonlinearity & east-west sensitivity...\n")
h_vec <- matrix(c(-40, -20, 0, 20, 40), nrow = 1L)
ts_east <- zc_tsub(h_vec, matrix(50.0,  nrow = 1L, ncol = 5L), params)
ts_west <- zc_tsub(h_vec, matrix(165.0, nrow = 1L, ncol = 5L), params)
assert_true(all(diff(as.numeric(ts_east)) > 0.0),
            "T_sub(h) is strictly monotonically increasing with h")
assert_true(abs(ts_east[1L, 3L]) < 1e-12,
            "T_sub(0) = 0 identically")
assert_true(ts_east[1L, 5L] > 5.0 * ts_west[1L, 5L],
            sprintf("Eastern sensitivity (+40m: %.2f C) >> Western (+40m: %.2f C)",
                    ts_east[1L, 5L], ts_west[1L, 5L]))

# ------------------------------------------------------------------------------
# 6. Coupled Ocean-Atmosphere Integration Sanity Check (25 years)
# ------------------------------------------------------------------------------
cat("\n6. Testing 25-year coupled Zebiak-Cane ENSO simulation...\n")
model <- zc_init(params, spinup_years = 3L, verbose = FALSE)
sim   <- zc_run(model, n_years = 25, init_pert = "wwb", pert_amp = 0.03,
                save_2d = FALSE, verbose = FALSE)
idx_post <- 61L:nrow(sim$indices) # years 6..25
n3  <- sim$indices$nino3[idx_post]
wwv <- sim$indices$wwv[idx_post]

assert_true(all(is.finite(n3)) && max(abs(n3)) < 6.0,
            sprintf("Bounded coupled Nino 3 SST anomalies: [%+.2f, %+.2f] C", min(n3), max(n3)))
assert_true(sd(n3) > 0.4,
            sprintf("Self-sustained ENSO variability: Nino 3 sd = %.2f C", sd(n3)))
cc <- ccf(wwv, n3, lag.max = 20L, plot = FALSE)
best <- which.max(cc$acf)
assert_true(cc$lag[best] <= -2 && cc$acf[best] > 0.4,
            sprintf("Recharge oscillator: WWV leads Nino 3 by %d months (r = %.2f)",
                    -cc$lag[best], cc$acf[best]))

# ------------------------------------------------------------------------------
# 7. NetCDF I/O (RNetCDF), Observed Climatology, Land Mask, Forced Mode & ncr
# ------------------------------------------------------------------------------
if (requireNamespace("RNetCDF", quietly = TRUE)) {
  cat("\n7. Testing RNetCDF I/O, coordinate normalization, and restart round-trip...\n")

  # 7a. Write & read back CF-1.8 NetCDF output + restart round-trip
  tmp_nc  <- tempfile(pattern = "zc_test_out_", fileext = ".nc")
  tmp_rst <- tempfile(pattern = "zc_test_rst_", fileext = ".nc")
  on.exit(unlink(c(tmp_nc, tmp_rst)), add = TRUE)

  sim_nc <- zc_run(model, n_years = 4, init_pert = "wwb", pert_amp = 0.03,
                   save_2d = TRUE, out_nc_file = tmp_nc,
                   restart_out = tmp_rst, spinup_drop_yr = 1.0, verbose = FALSE)
  assert_true(file.exists(tmp_nc), "CF-1.8 NetCDF simulation output created")
  assert_true(file.exists(tmp_rst), "NetCDF restart file created")

  ssta_back <- zc_read_nc_field(tmp_nc, "ssta", convert_kelvin = FALSE)
  err_rt <- max(abs(ssta_back$data - sim_nc$T_hist), na.rm = TRUE)
  assert_true(err_rt < 1e-12,
              sprintf("NetCDF write/read (ny,nx,nt) round-trip exact (max err = %.1e)", err_rt))
  assert_true(all(diff(ssta_back$lat) > 0.0) && all(diff(ssta_back$lon) > 0.0),
              "NetCDF coordinates strictly ascending on read")

  rst_back <- zc_read_restart_nc(tmp_rst)
  rst_err <- max(abs(rst_back$T_anom - sim_nc$final_state$T_anom),
                 abs(rst_back$h_o - sim_nc$final_state$oc_state$h_o))
  assert_true(rst_err < 1e-12,
              sprintf("NetCDF restart round-trip exact (max err = %.1e)", rst_err))

  # 7b. Observed/analysed climatology (ERSST v5 + JRA55-do + ZC87 h_bar/T_z)
  obs_sst_f <- "ZC_model/Forcing/SST/ERSST_v5_atm_256_clm.nc"
  obs_u_f   <- "ZC_model/Forcing/WIND/jra55do_v1.3_u10_clm_atm_256.nc"
  obs_v_f   <- "ZC_model/Forcing/WIND/jra55do_v1.3_v10_clm_atm_256.nc"
  obs_anm_f <- "ZC_model/Forcing/SST/ERSST_v5_atm_256_anm_2010_2015.nc"

  if (file.exists(obs_sst_f) && file.exists(obs_u_f) && file.exists(obs_v_f)) {
    cat("\n8. Testing observed NetCDF climatology (ERSSTv5 + JRA55-do), land masks & forced_atm...\n")
    p_obs <- zc_parameters(clim_source = "netcdf", use_land_mask = TRUE)
    m_obs <- zc_init(p_obs, spinup_years = 2L, verbose = FALSE)

    assert_true(m_obs$clim$source == "netcdf" && m_obs$clim$n_mon == 12L,
                "Loaded 12-month observed NetCDF climatology")
    assert_true(all(is.finite(m_obs$clim$T_bar)) &&
                  min(m_obs$clim$T_bar) > 10.0 && max(m_obs$clim$T_bar) < 33.0,
                sprintf("Remapped ERSST v5 T_bar range realistic: [%.1f, %.1f] C",
                        min(m_obs$clim$T_bar), max(m_obs$clim$T_bar)))
    assert_true(!is.null(m_obs$grid$mask_sst) &&
                  any(m_obs$grid$mask_sst == 0.0) && any(m_obs$grid$mask_sst == 1.0),
                "Loaded ocean/SST land-sea masks from grid_eqpac_30.nc")

    tmp_obs_nc <- tempfile(pattern = "zc_obs_sim_", fileext = ".nc")
    on.exit(unlink(tmp_obs_nc), add = TRUE)
    sim_obs <- zc_run(m_obs, n_years = 3, init_pert = "wwb", pert_amp = 0.03,
                      save_2d = TRUE, out_nc_file = tmp_obs_nc,
                      spinup_drop_yr = 0.5, verbose = FALSE)
    assert_true(all(is.finite(sim_obs$indices$nino3)),
                sprintf("Observed-climatology masked coupled run stable (Nino3 range [%.2f, %.2f] C)",
                        min(sim_obs$indices$nino3), max(sim_obs$indices$nino3)))

    if (file.exists(obs_anm_f)) {
      p_fa <- zc_parameters(clim_source = "netcdf", run_mode = "forced_atm",
                            start_date = "2010-01-01",
                            sst_obs_file = obs_anm_f, sst_obs_var = "sst")
      m_fa <- zc_init(p_fa, spinup_years = 1L, verbose = FALSE)
      sim_fa <- zc_run(m_fa, n_years = 2, init_pert = "none", save_2d = TRUE, verbose = FALSE)
      assert_true(all(is.finite(sim_fa$indices$nino34)) && sd(sim_fa$indices$nino34) > 0.2,
                  sprintf("Forced-atmosphere ERSSTv5 hindcast ran cleanly (Nino3.4 sd = %.2f C)",
                          sd(sim_fa$indices$nino34)))
    }

    # 7c. ncr visualization smoke tests
    if (requireNamespace("ncr", quietly = TRUE)) {
      cat("\n9. Testing ncr visualization (timeseries, Hovmoller, composites, global atm, snapshot)...\n")
      p1 <- tempfile(fileext = ".png")
      p2 <- tempfile(fileext = ".png")
      p3 <- tempfile(fileext = ".png")
      p4 <- tempfile(fileext = ".png")
      p5 <- tempfile(fileext = ".png")
      on.exit(unlink(c(p1, p2, p3, p4, p5)), add = TRUE)

      zc_plot_timeseries(tmp_obs_nc, spinup_drop_yr = 0.5, file = p1)
      zc_plot_hovmoller(tmp_obs_nc, year_range = c(0, 3), file = p2)
      zc_plot_composites(tmp_obs_nc, file = p3)
      zc_plot_global_atm_composites(tmp_obs_nc, file = p4)
      zc_plot_snapshot(tmp_obs_nc, var = "ssta", time = I(12L), uv = c("ua", "va"), file = p5)

      assert_true(all(file.exists(c(p1, p2, p3, p4, p5))) &&
                    all(file.info(c(p1, p2, p3, p4, p5))$size > 1000),
                  "All five ncr diagnostic PNGs generated successfully from CF-1.8 NetCDF")
    }
  }
}

# ------------------------------------------------------------------------------
# 10. Driver CLI Parser & torch Backend Syntax / Numerical Parity / Autograd
# ------------------------------------------------------------------------------
cat("\n10. Testing run_zc.R CLI option parser and torch/ backend files...\n")
source("run_zc.R")
cli_opts <- zc_parse_cli(c(
  "--backend=torch", "--device=cpu", "--dtype=float64",
  "--mode=forced_atm", "--years=6", "--start-date=2010-01-01",
  "--sst-clim=ZC_model/Forcing/SST/ERSST_v5_atm_256_clm.nc",
  "--sst-obs=ZC_model/Forcing/SST/ERSST_v5_atm_256_anm_2010_2015.nc",
  "--restart-in=output/rst_in.nc", "--restart-out=output/rst_out.nc",
  "--land-mask", "--no-plots"
))
assert_true(cli_opts$backend == "torch" && cli_opts$device == "cpu" &&
              cli_opts$dtype == "float64" && cli_opts$mode == "forced_atm" &&
              cli_opts$years == 6 && cli_opts$land_mask && cli_opts$no_plots &&
              cli_opts$restart_in == "output/rst_in.nc" &&
              cli_opts$sst_obs == "ZC_model/Forcing/SST/ERSST_v5_atm_256_anm_2010_2015.nc",
            "CLI parser handles backend, device, forcing, restart, and flag options")

torch_files <- c("torch/utils.R", "torch/atmosphere.R", "torch/ocean.R",
                 "torch/sst.R", "torch/model.R")
for (tf in torch_files) {
  parse(file = tf)
  source(tf)
}
assert_true(all(file.exists(torch_files)),
            "All five torch/ backend modules parse and source cleanly")

if (requireNamespace("torch", quietly = TRUE) && isTRUE(torch::torch_is_installed())) {
  cat("    torch is installed: running float64 numerical parity & autograd checks...\n")
  p_t  <- zc_parameters()
  m_r  <- zc_init(p_t, spinup_years = 2L, verbose = FALSE)
  m_t  <- zc_torch_init(p_t, spinup_years = 2L, device = "cpu", dtype = "float64", verbose = FALSE)

  sim_r <- zc_run(m_r, n_years = 2, init_pert = "wwb", pert_amp = 0.03,
                  save_2d = TRUE, verbose = FALSE)
  sim_t <- zc_torch_run(m_t, n_years = 2, init_pert = "wwb", pert_amp = 0.03,
                        save_2d = TRUE, verbose = FALSE)

  diff_T <- max(abs(sim_r$T_hist - sim_t$T_hist))
  diff_h <- max(abs(sim_r$h_hist - sim_t$h_hist))
  # Note: torch for R wraps R numeric scalars in binary ops via float32 (~1e-7),
  # so 2-year (2,880-substep) float64 parity agrees to ~1e-6 C / ~1e-5 m.
  assert_true(diff_T < 1e-5 && diff_h < 1e-4,
              sprintf("torch vs R 2-year coupled parity (max dT=%.1e, dh=%.1e)", diff_T, diff_h))

  # Verify end-to-end autograd differentiability through atmosphere -> ocean -> SST
  T0 <- torch::torch_zeros(c(m_t$grid$ny_s, m_t$grid$nx_s),
                           dtype = m_t$dtype, device = m_t$device, requires_grad = TRUE)
  clim0 <- zc_torch_interp_clim(m_t$tclim, 15.0, p_t)
  atm0  <- zc_torch_step_atmosphere(T0, clim0$T_bar_s, clim0$u_a_bar, clim0$v_a_bar,
                                    clim0$c_bar_a, m_t$atm_solver, m_t$tgrid, p_t)
  oc0   <- zc_torch_init_ocean(p_t, m_t$grid, m_t$device, m_t$dtype)$state
  oc1   <- zc_torch_step_ocean(oc0, atm0$tau_x_o, atm0$tau_y_o, m_t$ocean_solver, m_t$tgrid, p_t)
  T1    <- zc_torch_step_sst(T0, oc1$h_s, oc1$u1_s, oc1$v1_s, oc1$w1_s, clim0, m_t$tgrid, p_t)
  loss  <- T1$sum()
  loss$backward()
  grad_norm <- as.numeric(T0$grad$abs()$sum()$to(device = "cpu"))
  assert_true(is.finite(grad_norm) && grad_norm > 0.0,
              sprintf("torch autograd d(SST_1)/d(SST_0) finite & non-zero (L1 norm = %.2e)", grad_norm))
} else {
  cat("  [SKIP] torch package not installed in this R environment (parity & autograd skipped)\n")
}

cat("\nALL VERIFICATION TESTS PASSED!\n")
