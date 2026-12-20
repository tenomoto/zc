# Zebiak & Cane (1987) Coupled Ocean–Atmosphere Model in R (`RNetCDF` + `ncr`)

A modular R implementation of the **Zebiak and Cane (1987)** intermediate-complexity coupled ocean–atmosphere model of the El Niño–Southern Oscillation (ENSO) on an equatorial $\beta$-plane, supporting both an idealized analytic seasonal climatology (zero external dependencies) and **observed/analysed NetCDF climatology & forcing** via **`RNetCDF`** with CF-1.8 NetCDF output and **`ncr`** visualization.

---

## Model Physics & Architecture

The model is an anomaly model perturbed around a prescribed 12-month tropical Pacific seasonal climatology ($\bar{T}, \bar{h}, \bar{T}_z, \bar{\mathbf{u}}_a, \bar{c}, \bar{\mathbf{u}}_1, \bar{w}_1$). Background fields can be either analytically prescribed or ingested from NetCDF datasets (such as ERSST v5 SST, JRA55-do surface winds, and ZC87 $\bar{h}$/$\bar{T}_z$ profiles in `ZC_model/Forcing/`), with climatological mean ocean currents $(\bar{\mathbf{u}}_1, \bar{w}_1)$ dynamically spun up from the seasonal winds (or loaded from NetCDF).

| Component | File | Numerical Method & Physics |
|---|---|---|
| **Parameters** | `R/parameters.R` | Physical constants, grid dimensions, coupling & damping rates, optional red-noise westerly wind bursts, calendar (`360_day` / `standard`), NetCDF forcing & output configuration |
| **NetCDF I/O** | `R/netcdf_io.R` | CF-1.8 NetCDF read/write via `RNetCDF` (`zc_read_nc_field()`, `zc_write_nc_output()`, restart I/O), automatic `(nx, ny, nt) <-> (ny, nx, nt)` transposition, coordinate normalization, `utcal.nc()` time decoding |
| **Grids & Remapping** | `R/grid.R` | Ocean Arakawa C-grid ($2^\circ \times 1^\circ$, $124^\circ\text{E}$–$80^\circ\text{W}$, $29^\circ\text{S}$–$29^\circ\text{N}$), SST grid ($2^\circ \times 2^\circ$, exact subset of ocean grid), global periodic atmosphere ($5.625^\circ \times 2^\circ$, $40^\circ\text{S}$–$40^\circ\text{N}$), mask-aware 2D bilinear remapping (`zc_remap_2d()`), optional land–sea masks |
| **Atmosphere** | `R/atmosphere.R` | Exact steady-state Gill (1980) linear shallow-water solver via zonal `mvfft` + pre-inverted staggered meridional tridiagonal operators; Zebiak (1986) iterative convective convergence feedback; nonlinear bulk wind stress; optional global observed-SST forcing |
| **Ocean Dynamics** | `R/ocean.R` | 1.5-layer linear reduced-gravity shallow-water equations on an Arakawa C-grid (forward–backward gravity/Coriolis + poleward sponge absorbing coastal Kelvin waves + lateral eddy viscosity + optional coastline masking) coupled to a $50\text{ m}$ damped Ekman surface shear layer and conservative mixed-layer upwelling $w_1 = H_1 \nabla \cdot \mathbf{u}_1$ |
| **SST & $T_{\text{sub}}$** | `R/sst.R` | Full nonlinear ZC87 SST anomaly budget (mean & anomalous horizontal upwind advection, Ekman upwelling feedback, thermocline/entrainment feedback with $\gamma = 0.75$, thermal damping $\alpha_s = (125\text{ d})^{-1}$) + nonlinear hyperbolic-tangent $T_{\text{sub}}(h, \bar{h})$ parameterization; adaptive CFL-safe RK2 substepping with optional land-mask zero-flux boundaries |
| **Climatology** | `R/climatology.R` | Analytic 12-month tropical Pacific climatology OR observed/analysed NetCDF climatology (`ERSST v5`, `JRA55-do`, `ZC87`), dynamical ocean spin-up of $(\bar{u}_1, \bar{v}_1, \bar{w}_1)$, cyclic day-of-year and non-cyclic interannual forcing interpolation |
| **Driver** | `R/model.R` | `zc_init()`, `zc_run()` (`"coupled"`, `"forced_atm"`, `"forced_ocn"` modes, real Gregorian dates, NetCDF output & restarts), and ENSO indices (Niño 3, Niño 3.4, Niño 4, Niño 1+2, WWV, central Pacific $\tau_x'$) |
| **Diagnostics** | `R/plots.R` | `ncr`-based visualization reading CF-1.8 NetCDF outputs directly (`nc_hovmoeller()`, `plot.ncr_slice()` with coastlines & wind vectors) plus ENSO time-series, spectral, and recharge-lag plots |

### Governing Equations

1. **Steady Tropical Atmosphere (Gill 1980 + Zebiak 1986):**
   $$\epsilon_a u_a - \beta y v_a = -\frac{\partial p_a}{\partial x}, \quad \epsilon_a v_a + \beta y u_a = -\frac{\partial p_a}{\partial y}, \quad \epsilon_a p_a + c_a^2 \left(\frac{\partial u_a}{\partial x} + \frac{\partial v_a}{\partial y}\right) = -(\dot{Q}_s + \dot{Q}_1)$$
   with local SST heating $\dot{Q}_s = \alpha_q T \exp\left(\frac{\bar{T} - 30^\circ\text{C}}{16.7^\circ\text{C}}\right)$ and iterative moisture convergence feedback $\dot{Q}_1^{(n)} = \beta_c [M(\bar{c} + c^{(n-1)}) - M(\bar{c})]$, where $M(x) = \max(x, 0)$.

2. **Upper-Ocean Reduced-Gravity + Ekman Mixed Layer:**
   $$\frac{\partial \mathbf{u}}{\partial t} + \beta y \hat{\mathbf{k}} \times \mathbf{u} = -g' \nabla h + \frac{\boldsymbol{\tau}}{\rho_0 H} - r_o \mathbf{u} + A_h \nabla^2 \mathbf{u}, \qquad \frac{\partial h}{\partial t} + H \nabla \cdot \mathbf{u} = -r_o h$$
   $$r_s \mathbf{u}_s + \beta y \hat{\mathbf{k}} \times \mathbf{u}_s = \frac{\boldsymbol{\tau}}{\rho_0 H_1}, \qquad \mathbf{u}_1 = \mathbf{u} + \frac{H_2}{H}\mathbf{u}_s, \qquad w_1 = H_1 \nabla \cdot \mathbf{u}_1$$

3. **Nonlinear Mixed-Layer SST Anomaly Equation:**
   $$\frac{\partial T}{\partial t} = -\mathbf{u}_1 \cdot \nabla \bar{T} - (\bar{\mathbf{u}}_1 + \mathbf{u}_1) \cdot \nabla T - \left[M(\bar{w}_1 + w_1) - M(\bar{w}_1)\right] \frac{\partial \bar{T}}{\partial z} - M(\bar{w}_1 + w_1)\frac{\gamma (T - T_{\text{sub}})}{H_1} - \alpha_s T + \kappa_H \nabla^2 T$$
   with subsurface temperature anomaly:
   $$T_{\text{sub}}(h) = \begin{cases} T_1 \left[\tanh(b_1(\bar{h} + h)) - \tanh(b_1 \bar{h})\right], & h \ge 0 \\ T_2 \left[\tanh(b_2(\bar{h} - h)) - \tanh(b_2 \bar{h})\right], & h < 0 \end{cases}$$

---

## Requirements

* **Core analytic mode**: Base R only (zero external packages or forcing files required).
* **Observed NetCDF forcing, CF-1.8 NetCDF output & visualization**:
  * `RNetCDF` (NetCDF-3/4 I/O and UDUNITS calendar conversion)
  * `ncr` (NetCDF slicing, map/vector plotting, and top-to-bottom Hovmöller diagrams; install via `remotes::install_github("tenomoto/ncr")`)
  * `torch` *(optional)*: `torch` for R backend (`torch::install_torch()`) for tensor acceleration and reverse-mode automatic differentiation.
* **Observed forcing & grid NetCDF files (`ZC_model/`)**:
  * Observed/analysed climatologies, interannual ERSST v5 anomalies, and grid/mask NetCDF files under `ZC_model/Forcing/` and `ZC_model/INPUT/` are sourced from the [`shokido/ZC_model`](https://github.com/shokido/ZC_model) repository (`git clone https://github.com/shokido/ZC_model`).
  * **Independent implementation**: Only the NetCDF forcing/grid input datasets are borrowed from `shokido/ZC_model`; the R and `torch` model code in `R/` and `torch/` is implemented independently from the Zebiak & Cane (1987) and Gill (1980) equations and is **not** a translation of `shokido/ZC_model`'s Fortran source code.

---

## Quick Start

Run a 40-year coupled simulation or forced hindcast and write CF-1.8 NetCDF output + `ncr` diagnostic figures to `output/`:

```bash
Rscript run_zc.R             # Auto-selects observed NetCDF climatology if available
Rscript run_zc.R netcdf      # 40-year coupled run (ERSSTv5 + JRA55-do climatology)
Rscript run_zc.R analytic    # 40-year coupled run (idealized analytic ZC87 climatology)

# 2010-2015 observed ERSSTv5 forced-atmosphere hindcast (writes ua, va to zc_forced_atm.nc)
Rscript run_zc.R --mode=forced_atm --start-date=2010-01-01 --years=6 \
  --sst-obs=ZC_model/Forcing/SST/ERSST_v5_atm_256_anm_2010_2015.nc \
  --out-dir=output/hindcast_2010_2015

# 2010-2015 forced-ocean hindcast driven by wind anomalies (e.g., from forced_atm or reanalysis)
Rscript run_zc.R --mode=forced_ocn --start-date=2010-01-01 --years=6 \
  --u-obs=output/hindcast_2010_2015/zc_forced_atm.nc --u-obs-var=ua \
  --v-obs=output/hindcast_2010_2015/zc_forced_atm.nc --v-obs-var=va \
  --out-dir=output/forced_ocn_2010_2015
```

Run the component, coupled, NetCDF I/O, `ncr` visualization, and `torch` verification suite:

```bash
Rscript tests/test_zc.R
```

### Examples (`examples/`)

Self-contained programmatic, differentiable-modeling, and forecast-verification scripts are provided in `examples/`:

| Script | Description |
|---|---|
| `examples/coupled_masked_ncr.R` | Programmatic 30-year coupled run around ERSST v5 + JRA55-do climatology with Pacific coastline masks (`use_land_mask = TRUE`) and `ncr` composite/snapshot plots |
| `examples/torch_autograd_sensitivity.R` | Differentiable 30-day coupled rollout in `torch` for R computing spatial adjoint sensitivities $\partial(\text{Niño 3})/\partial T_0$ and $\partial(\text{Niño 3})/\partial h_0$ via `backward()`, verified against finite differences |
| `examples/enso_forecast_verification.R` | 2011–2015 retrospective 12-month coupled ENSO forecasts initialized from `ERSST_v5_atm_256_anm_2010_2015.nc` and verified against ERSST v5 observations (ACC, RMSE vs persistence, and Nov 2015 El Niño spatial map) |

See [doc/zc_model.qmd](doc/zc_model.qmd) (rendered to `doc/zc_model.html`) for full model documentation, CLI reference, and sample figures.

### Custom Experiments in R

```r
source("R/parameters.R")
source("R/netcdf_io.R")
source("R/grid.R")
source("R/atmosphere.R")
source("R/ocean.R")
source("R/climatology.R")
source("R/sst.R")
source("R/model.R")
source("R/plots.R")

# 1. Coupled run around observed ERSSTv5 + JRA55-do climatology with coastline mask
p <- zc_parameters(
  clim_source   = "netcdf",
  use_land_mask = TRUE,
  out_nc_file   = "output/zc_obs_coupled.nc"
)
m   <- zc_init(p, spinup_years = 4L)
sim <- zc_run(m, n_years = 40, init_pert = "wwb")

# Visualize directly from the CF-1.8 NetCDF output using ncr
zc_plot_timeseries("output/zc_obs_coupled.nc", file = "output/ts.png")
zc_plot_hovmoller("output/zc_obs_coupled.nc", year_range = c(20, 40), file = "output/hov.png")
zc_plot_composites("output/zc_obs_coupled.nc", file = "output/comp.png")
zc_plot_snapshot("output/zc_obs_coupled.nc", var = "ssta", time = I(120L),
                 uv = c("ua", "va"), file = "output/snap.png")

# 2. Forced-atmosphere hindcast driven by 2010-2015 observed ERSSTv5 anomalies
p_fa <- zc_parameters(
  clim_source  = "netcdf",
  run_mode     = "forced_atm",
  start_date   = "2010-01-01",
  sst_obs_file = "ZC_model/Forcing/SST/ERSST_v5_atm_256_anm_2010_2015.nc",
  out_nc_file  = "output/zc_forced_atm.nc"
)
m_fa   <- zc_init(p_fa, spinup_years = 2L)
sim_fa <- zc_run(m_fa, n_years = 6, init_pert = "none")
```

## Reference

- Zebiak, S. E., & Cane, M. A. (1987). A model El Niño–Southern Oscillation. *Monthly Weather Review*, 115(10), 2262–2278.
- Gill, A. E. (1980). Some simple solutions for heat-induced tropical circulation. *Quarterly Journal of the Royal Meteorological Society*, 106(449), 447–462.
- Jin, F.-F. (1997). An equatorial ocean recharge paradigm for ENSO. Part I: Conceptual model. *Journal of the Atmospheric Sciences*, 54(7), 811–829.
