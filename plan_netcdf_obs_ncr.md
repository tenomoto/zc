# Required Changes to R Scripts for Observed/Analysed SST & Forcing (`RNetCDF`) and Visualization (`ncr`)

This checklist details the changes needed across the R codebase (`R/`, `run_zc.R`, `tests/test_zc.R`) to:
1. Ingest observed/analysed SST and atmospheric/oceanic forcing from NetCDF files via **`RNetCDF`**,
2. Write CF-compliant NetCDF simulation outputs via **`RNetCDF`**, and
3. Replace or extend the base-R graphics routines with **`ncr`**-based visualization.

> **Note:** No R scripts have been modified. Because `ncr` is not a CRAN-indexed package and was not accessible inside the sandbox, exact `ncr` function names and arguments should be verified against `ls("package:ncr")` in your local R session before implementing Step 8.

---

## 1. Add a New NetCDF I/O Module (`R/netcdf_io.R`)

Create a dedicated module isolating all `RNetCDF` calls so the core solvers stay clean and easy to test.

* **Dependency check**: Guard NetCDF routines with `requireNamespace("RNetCDF", quietly = TRUE)`.
* **Generic CF-aware NetCDF reader (`zc_read_nc_field()`)**:
  * Open and safely close files with `RNetCDF::open.nc()` and `on.exit(RNetCDF::close.nc(nc), add = TRUE)`.
  * Read dimension coordinates (`lon`/`lon_p`, `lat`/`lat_p`, `time`) and variable arrays using `RNetCDF::var.get.nc(..., unpack = TRUE)` so `scale_factor`, `add_offset`, and `_FillValue` / `missing_value` are converted to numeric values and `NA`.
  * **Dimension transpose**: NetCDF arrays read by `RNetCDF` are column-major `(nx, ny)` or `(nx, ny, nt)`, whereas the current R model stores matrices as `(ny, nx)` and `(ny, nx, nt)`. Permute with `aperm(..., c(2L, 1L))` / `aperm(..., c(2L, 1L, 3L))`.
  * **Coordinate normalization**:
    * Flip latitude axis (and data) if `lat` is stored north-to-south (descending), ensuring strictly increasing `lat`.
    * Wrap longitudes from `[-180, 180]` to `[0, 360)` and reorder if needed.
    * Check `units` attribute (e.g., convert SST from Kelvin to °C if `units` is `"K"` / `"kelvin"`).
  * **Time decoding**: Parse CF `time:units` (e.g., `"days since 1900-01-01 00:00:00"`) via `RNetCDF::utcal.nc()` into calendar dates and day-of-year (`doy`) values for cyclic 12-month climatologies and non-cyclic interannual time series.
* **CF-compliant NetCDF writer (`zc_write_nc_output()`)**:
  * Create output files with `RNetCDF::create.nc()` (NetCDF-4 or classic format), define `lon`, `lat`, and `time` (`unlim = TRUE` for streaming writes) via `dim.def.nc()` and `var.def.nc()`.
  * Transpose model fields from `(ny, nx, nt)` back to `(nx, ny, nt)` on write.
  * Write 3D fields (`ssta`, `sst`, `h_anom`, `u1`, `v1`, `w1`, `ua`, `va`, `taux`, `tauy`, plus optional climatology fields and SST tendency diagnostics) and 1D ENSO indices (`nino3`, `nino34`, `nino4`, `nino12`, `wwv`, `h_west`, `h_east`, `taux_cp`).
  * Attach CF-1.8 metadata (`Conventions = "CF-1.8"`, `units`, `long_name`, `standard_name`, `axis`, `_FillValue`, `calendar`) so `ncr` can automatically resolve axes, labels, missing values, and timestamps.
* **Optional restart I/O (`zc_write_restart_nc()`, `zc_read_restart_nc()`)**: Save and reload `h_o`, `u_c`, `v_c`, `T_anom`, and model date.

---

## 2. Configuration & Forcing Paths (`R/parameters.R`)

Extend `zc_parameters()` to configure external NetCDF inputs, calendar behavior, and NetCDF outputs while preserving backward compatibility with the analytic setup:

* **Forcing mode switches**:
  * `clim_source = "analytic"` (or `"netcdf"`).
  * `run_mode = "coupled"` (or `"forced_atm"` / `"forced_ocn"` for observed-SST or observed-wind hindcasts).
* **Input NetCDF file & variable mappings** (matching files such as those in `ZC_model/Forcing/`):
  * Climatological SST: `sst_clim_file`, `sst_clim_var` (e.g., `ERSST_v5_atm_256_clm.nc` / `ERSST_v5_eqpac_30_clm.nc`, var `"sst"`).
  * Climatological winds: `u_clim_file`, `v_clim_file`, `u_clim_var`, `v_clim_var` (e.g., JRA55-do `u10`, `v10`).
  * Mean thermocline depth & vertical gradient: `hbar_file`, `hbar_var` (`"h_ocn"`), `tzbar_file`, `tzbar_var` (`"t_an"`, e.g., `basic_2D_eqpac_30_ZC87.nc`).
  * Optional pre-spun-up mean ocean circulation (`ocn_clim_file` for `u_ocn`, `v_ocn`, `w_ocn`) vs. internal ocean spin-up from observed winds (`spinup_mean_ocean = TRUE`).
  * Optional interannual observed forcing files for hindcasts: `sst_obs_file`, `sst_obs_var` (e.g., `ERSST_v5_atm_256_anm_2010_2015.nc`) and `u_obs_file`, `v_obs_file`.
* **Calendar & mask options**:
  * `calendar = "360_day"` vs. `"standard"` (Gregorian, `days_year = 365.0` for cyclic forcing), `start_date = "1970-01-01"`.
  * `use_land_mask = FALSE` and optional `grid_nc_file` (to read `mask_p`, `mask_sst`, e.g., `grid_eqpac_30.nc`), plus coastal fill policy (`land_fill = c("mask", "nearest")`).
* **Output NetCDF options**:
  * `write_nc = TRUE`, `out_nc_file = "output/zc_output.nc"`, `nc_format = "netcdf4"`.

---

## 3. Grids, Remapping & Land–Sea Masks (`R/grid.R`)

* **2D mask-aware bilinear remapping (`zc_remap_2d()` / `zc_build_remap_2d()`)**:
  * Generalize `zc_interp_matrix_1d()` so arbitrary external NetCDF grids (e.g., `256×81` ERSST/JRA55-do atmosphere grid, `2.5°×1°` `eqpac_30` ocean grid, or native observational grids) can be remapped accurately onto the R ocean (`ny_o × nx_o`), SST (`ny_s × nx_s`), and atmosphere (`ny_a × nx_a`) grids.
  * Handle periodic longitudes `[0, 360)` for global datasets and non-periodic regional domains without extrapolation.
  * Support mask-aware weight renormalization over valid ocean corners (preventing land `NA`s from bleeding into coastal ocean points) and optional nearest-valid-ocean filling (matching `cdo setmisstonn` in `ZC_model/Forcing/SST/remap_msst.py`).
* **Land–sea mask support**:
  * Optionally load/remap `mask_p` and `mask_sst` onto the ocean and SST grids, and derive staggered C-grid velocity masks `mask_u` (`ny_o × (nx_o - 1)`) and `mask_v` (`(ny_o - 1) × nx_o`).
  * Restrict ENSO diagnostic masks (`mask_nino3`, `mask_nino34`, `mask_nino4`, `mask_nino12`, `mask_eq_s`) to valid ocean points (`& mask_sst == 1L`).

---

## 4. Climatology & Forcing Interpolation (`R/climatology.R`)

* **NetCDF climatology loader (`zc_climatology_from_nc()`)**:
  * Refactor `zc_climatology()` to dispatch to `zc_climatology_from_nc()` when `params$clim_source == "netcdf"`.
  * Read and remap observed $\bar{T}$ onto the SST grid (and atmosphere grid if needed), observed $\bar{u}_a, \bar{v}_a$ onto the atmosphere grid (and compute $\bar{c}$ and ocean-grid bulk wind stress $\bar{\tau}_x, \bar{\tau}_y$), and $\bar{h}, \partial\bar{T}/\partial z$ onto the SST grid (with optional analytic fallback if `hbar_file`/`tzbar_file` is `NULL`).
  * Spin up $(\bar{u}_1, \bar{v}_1, \bar{w}_1)$ using `zc_step_ocean()` forced by the interpolated NetCDF wind-stress climatology (replacing the hard-coded `zc_eval_analytic_clim()` call inside the spin-up loop), OR load pre-spun-up $(\bar{u}_1, \bar{v}_1, \bar{w}_1)$ directly from NetCDF.
* **Flexible temporal interpolation**:
  * Update `zc_interp_clim()` to interpolate using actual day-of-year timestamps (`clim$doy`, e.g., mid-month dates in a 365-day year) rather than assuming fixed 30-day months, and handle single-record annual-mean climatologies (`n_mon == 1L`) cleanly.
  * Add `zc_load_forcing_nc()` and `zc_interp_forcing()` for non-cyclic, time-varying interannual observed SST or wind forcing (linear interpolation between bracketing timestamps, clamping or stopping cleanly outside the file's time range).

---

## 5. Land-Mask & Missing-Value Handling in Solvers (`R/atmosphere.R`, `R/ocean.R`, `R/sst.R`)

Two design options exist for coastal land points present in observed SST/forcing datasets:

* **Option A (Simplest — keep rectangular R basin)**: Fill coastal land `NA`s in remapped observed SST/winds via nearest-ocean-cell extrapolation during NetCDF ingest (as in `ZC_model/Forcing/SST/remap_msst.py`). In this case:
  * `R/atmosphere.R`: Zero out any `NA`s in `Q_s` outside the ocean domain before `zc_solve_gill()`; optionally allow passing global observed `T_anom` / `T_bar` directly on the atmosphere grid for standalone `"forced_atm"` runs.
  * `R/ocean.R` & `R/sst.R`: Add finite-value assertions only; solver stencils remain unchanged.
* **Option B (Realistic coastlines via `mask_p` / `mask_sst`)**:
  * **`R/ocean.R`**: Mask `u_c`, `v_c`, `h_o`, Ekman face velocities `u_s_c`/`v_s_c`, and divergence/Laplacian stencils by `mask_u`, `mask_v`, `mask_p` so normal flow vanishes on coastal faces and land cells remain `0`.
  * **`R/sst.R`**: Zero advective and diffusive fluxes across land–sea faces (only difference pairs where both cells have `mask_sst == 1`), multiply SST tendencies by `mask_sst`, and guard CFL `max()` calculations against `NA`s.
  * **`R/atmosphere.R`**: Set `Q_s_s[mask_sst == 0] <- 0.0` before mapping to the atmosphere grid.

---

## 6. Coupled & Forced Model Driver (`R/model.R`)

* **`zc_init()`**:
  * Pass NetCDF forcing configuration to `zc_grid()` and `zc_climatology()`.
  * Record provenance metadata (input file names, calendar type, `start_date`) on the returned `model` object for NetCDF global attributes.
* **`zc_nino_indices()`**:
  * Use `mean(..., na.rm = TRUE)` (or masked ocean indices) so land `NA`s never propagate into Niño 1+2 / Niño 3 / WWV indices.
* **`zc_run()`**:
  * Support real calendar time tracking (`start_date` + elapsed days) alongside `time_yr` when `params$calendar == "standard"`.
  * Branch inside the main time loop for `run_mode`:
    * `"coupled"`: standard coupled loop around observed climatology.
    * `"forced_atm"`: read/interpolate observed `T_anom` from NetCDF at each step and run `zc_step_atmosphere()` (skipping ocean/SST integration).
    * `"forced_ocn"`: read/interpolate observed wind/wind-stress anomalies from NetCDF at each step and run `zc_step_ocean()` + `zc_step_sst()` (skipping atmosphere solver).
  * Write saved fields and indices to NetCDF via `zc_write_nc_output()` (ideally incrementally at each `save_stride` when `out_nc_file` is set, keeping memory bounded for long runs) and return the output NetCDF path in the simulation result list (`sim$nc_file`).

---

## 7. Visualization Updates (`R/plots.R`)

* **Accept NetCDF files directly**: Update plotting entry points (`zc_plot_timeseries()`, `zc_plot_hovmoller()`, `zc_plot_composites()`, plus a new `zc_plot_climatology()` for inspecting ingested observed SST/wind forcing) to accept either a NetCDF filename (`nc_file`) or the `sim` list (using `sim$nc_file`).
* **Integrate `ncr` for spatial & Hovmöller plots**:
  * Replace manual base-R `graphics::image()`, `graphics::contour()`, `zc_colorbar()`, and `zc_format_lon()` calls in 2D map panels (El Niño / La Niña SST' composites, thermocline $h'$ composites, observed mean state $\bar{T}$ & $\bar{h}$, and wind vector overlays) and longitude–time Hovmöller panels with `ncr` plotting functions reading directly from the CF-compliant NetCDF output (or `ncr` objects created from `RNetCDF`).
  * Ensure land masks (`_FillValue` / `NA`) render cleanly with coastline overlays provided by `ncr`.
  * Keep 1D spectral (`fft`), WWV recharge-lag (`ccf`), and Niño time-series panels reading 1D variables from the NetCDF output via `RNetCDF` (or `ncr` time-series helpers if provided).
* **API confirmation step**: Before editing `R/plots.R`, inspect `ls("package:ncr")` and help pages in your local R environment to match exact `ncr` function names, argument conventions (e.g., color scales, vector overlays, coastline flags, multi-panel layouts), and input object types (file path vs. `RNetCDF` handle vs. array + coordinate list).

---

## 8. Driver Script, Tests & Documentation (`run_zc.R`, `tests/test_zc.R`, `README.md`)

* **`run_zc.R`**:
  * `source("R/netcdf_io.R")`, load `RNetCDF` and `ncr`.
  * Configure observed climatology paths (e.g., pointing to `ZC_model/Forcing/SST/ERSST_v5_*` and `ZC_model/Forcing/WIND/jra55do_*`, or via command-line arguments).
  * Write simulation output to `output/zc_sim.nc` in addition to (or instead of) CSV, and call the `ncr`-based plotting functions on `output/zc_sim.nc`.
* **`tests/test_zc.R`**:
  * Add conditional tests (run when `RNetCDF` is installed) verifying:
    1. NetCDF write/read round-trip fidelity (exact values, `(nx, ny, nt) <-> (ny, nx, nt)` transpose, `_FillValue`/`NA`, and CF time attributes).
    2. Coordinate normalization (descending latitude flip, `[-180, 180]` to `[0, 360)` wrap, Kelvin-to-°C conversion).
    3. 2D bilinear remapping conservation and land-mask handling against sample files in `ZC_model/Forcing/`.
    4. Cyclic 365-day climatology interpolation and non-cyclic interannual forcing interpolation.
    5. Plotting smoke test with `ncr` to a temporary PNG device (when `ncr` is available).
* **`README.md`**:
  * Update dependency list (`RNetCDF`, `ncr`), document the expected NetCDF forcing schema and CF conventions, and add usage examples for observed-climatology coupled runs, forced hindcasts, and `ncr` plotting.
