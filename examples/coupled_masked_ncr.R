# ==============================================================================
# Example 1: Programmatic Coupled Simulation with Coastline Masks & ncr Plots
#
# Demonstrates running the Zebiak-Cane (1987) coupled model programmatically in
# base R around observed ERSST v5 + JRA55-do climatology with topography-derived
# Pacific land-sea masks (use_land_mask = TRUE), writing CF-1.8 NetCDF output,
# and plotting composites and a peak El Nino 2D snapshot directly with ncr.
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
nc_path <- file.path(out_dir, "zc_obs_masked.nc")

# 1. Configure observed NetCDF climatology with realistic Pacific land-sea masks
p <- zc_parameters(
  clim_source   = "netcdf",
  use_land_mask = TRUE,
  out_nc_file   = nc_path
)

# 2. Initialize grids, Gill atmosphere, ocean solver, and spun-up climatology
m <- zc_init(p, spinup_years = 4L, verbose = TRUE)

# 3. Integrate 30-year coupled ENSO simulation
sim <- zc_run(
  m,
  n_years        = 30,
  init_pert      = "wwb",
  pert_amp       = 0.03,
  pert_months    = 4,
  save_2d        = TRUE,
  spinup_drop_yr = 4.0,
  seed           = 42L,
  verbose        = TRUE
)

# 4. Identify strongest post-spin-up El Nino month for a 2D snapshot
post_idx <- which(sim$time_yr > 4.0)
peak_i   <- post_idx[which.max(sim$indices$nino3[post_idx])]
cat(sprintf(
  "Peak masked El Nino snapshot: record %d (Year %.2f, Nino 3 = %+.2f C, Nino 3.4 = %+.2f C)\n",
  peak_i, sim$time_yr[peak_i], sim$indices$nino3[peak_i], sim$indices$nino34[peak_i]
))

# 5. Render diagnostic figures directly from CF-1.8 NetCDF output via ncr
zc_plot_composites(
  nc_path,
  file = file.path(out_dir, "coupled_masked_composites.png")
)

nc_tmp <- ncr::nc_open(nc_path)
s_peak <- ncr::nc_slice(nc_tmp, var = "ssta", time = I(peak_i), lat = c(-22, 22))
lev_snap <- zc_sym_levels(s_peak$z, min_lim = 3.5, nlevels = 15L)
ncr::nc_close(nc_tmp)

zc_plot_snapshot(
  nc_path,
  var  = "ssta",
  time = I(peak_i),
  uv   = c("ua", "va"),
  lat  = c(-22, 22),
  skip = 3L,
  length = 0.045,
  levels = lev_snap,
  main = sprintf("Peak El Nino Snapshot (Masked Basin, Year %.1f | Nino 3 = %+.2f C)",
                 sim$time_yr[peak_i], sim$indices$nino3[peak_i]),
  xlab = "Longitude",
  ylab = "Latitude",
  file = file.path(out_dir, "coupled_masked_snapshot.png"),
  width = 10.5,
  height = 5.2
)

cat("Saved outputs in:", out_dir, "\n")
