source("R/parameters.R"); source("R/netcdf_io.R"); source("R/grid.R")
source("R/atmosphere.R"); source("R/ocean.R");     source("R/climatology.R")
source("R/sst.R");        source("R/model.R");     source("R/plots.R")
source("torch/utils.R"); source("torch/atmosphere.R"); source("torch/ocean.R")
source("torch/sst.R");   source("torch/model.R")

p <- zc_parameters(clim_source = "netcdf")
m <- zc_torch_init(p, spinup_years = 4L, device = "cpu", dtype = "float64")

T0 <- torch::torch_zeros(c(m$grid$ny_s, m$grid$nx_s),
                         dtype = m$dtype, device = m$device, requires_grad = TRUE)
clim0 <- zc_torch_interp_clim(m$tclim, day_of_year = 15.0, params = p)
atm0  <- zc_torch_step_atmosphere(T0, clim0$T_bar_s, clim0$u_a_bar, clim0$v_a_bar,
                                  clim0$c_bar_a, m$atm_solver, m$tgrid, p)
oc0   <- zc_torch_init_ocean(p, m$grid, m$device, m$dtype)$state
oc1   <- zc_torch_step_ocean(oc0, atm0$tau_x_o, atm0$tau_y_o, m$ocean_solver, m$tgrid, p)
T1    <- zc_torch_step_sst(T0, oc1$h_s, oc1$u1_s, oc1$v1_s, oc1$w1_s, clim0, m$tgrid, p)

# Compute gradient of Niño 3 SST after one coupled step w.r.t. initial SST field T0
nino3_mask <- zc_to_tensor(m$grid$mask_nino3 * 1.0, m$device, m$dtype)
nino3_1    <- (T1 * nino3_mask)$sum() / nino3_mask$sum()
nino3_1$backward()
dNino3_dT0 <- zc_to_r(T0$grad)
