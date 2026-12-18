# Comparison of Zebiak–Cane Model Implementations: Fortran (`ZC_model` by `shokido`) vs. R (`zc-agy`)

This document summarizes the architectural, numerical, physical, and parameter differences between the Fortran implementation ([ZC_model/README.md](ZC_model/README.md)) and the pure base-R implementation ([README.md](README.md)).

---

## 1. Architecture, Workflow, Calendar & I/O

* **Executables & configuration**:
  * **Fortran**: Split into four compiled drivers controlled by Fortran namelists (e.g., [do_cgcm_eqpac_30_clm_c1.4H120_dt3600_c10day.nml](ZC_model/RUN/CGCM/do_cgcm_eqpac_30_clm_c1.4H120_dt3600_c10day.nml)) and NetCDF I/O:
    * Standalone ocean dynamics: [zc_ogcm_dyn.f90](ZC_model/CODES/zc_ogcm_dyn.f90)
    * Standalone ocean + SST: [zc_ogcm_full.f90](ZC_model/CODES/zc_ogcm_full.f90)
    * Standalone atmosphere: [zc_agcm.f90](ZC_model/CODES/zc_agcm.f90)
    * Fully coupled CGCM: [zc_cgcm_full.f90](ZC_model/CODES/zc_cgcm_full.f90)
    * Supports NetCDF restart files and full monthly SST heat-budget tendency diagnostics (`dSSTdt`, `uaTm`, `umTa`, `uaTa`, `vaTm`, `vmTa`, `vaTa`, `waTm`, `wmTa`, `waTa`, `qh`, `Tsub`, `Te` in [mod_io_diag.f90](ZC_model/CODES/mod_io_diag.f90)).
  * **R**: Single pure-base-R coupled driver ([R/model.R](R/model.R), [run_zc.R](run_zc.R)) with zero external dependencies, in-memory output, CSV ENSO indices, and base-R plots ([R/plots.R](R/plots.R)).
* **Calendar**:
  * **Fortran**: Real Gregorian calendar with leap years ([calendar_sub.f90](ZC_model/CODES/calendar_sub.f90)) and `Tcycle = 365` days.
  * **R**: Idealized 360-day calendar (`12 × 30`-day months; [R/parameters.R](R/parameters.R#L20)).

---

## 2. Grids, Geometry, Land–Sea Masks & Coupling

* **Ocean / SST grid & geometry**:
  * **Fortran** ([mod_ocn_grid.f90](ZC_model/CODES/mod_ocn_grid.f90), [define_grid.py](ZC_model/INPUT/OCN/define_grid.py)): Single ocean/SST Arakawa C-grid (`110°E–300°E`, `30°S–30°N`, `2.5° × 1.0°` with ghost cells `0:nx_p+1, 0:ny_p+1`). Uses **spherical great-circle distances** (`x_p_2d`, `y_p_2d`, etc., so $\Delta x$ varies with latitude), **spherical Coriolis** $f = 2\Omega\sin\phi$, and realistic topography-derived **land–sea masks** (`mask_p`, `mask_sst`, `mask_u`, `mask_v`, `mask_phi_u`, `mask_phi_v`). SST is solved on the same `p`-grid as ocean dynamics.
  * **R** ([R/grid.R](R/grid.R#L64-L90)): Rectangular closed basin (`124°E–280°E`, `29°S–29°N`, no interior land mask) at `2.0° × 1.0°` for ocean dynamics, plus a separate coarser `2.0° × 2.0°` SST grid (`28°S–28°N`, exact subset of the ocean grid). Uses uniform Cartesian spacing (`111195 m/deg`) and equatorial $\beta$-plane Coriolis $f = \beta y$.
* **Atmosphere grid**:
  * **Fortran** ([make_atmgrid_lon256lat40.py](ZC_model/INPUT/ATM/make_atmgrid_lon256lat40.py)): `256 × 81` (`~1.41° × 1.0°`, `0°–360°` inclusive of endpoints, `40°S–40°N`).
  * **R** ([R/grid.R](R/grid.R#L92-L101)): `64 × 41` (`5.625° × 2.0°`, `0°–354.375°`, `40°S–40°N`).
* **Coupler & coupling frequency**:
  * **Fortran** ([mod_coupler_dta.f90](ZC_model/CODES/mod_coupler_dta.f90), [generate_coupler.py](ZC_model/INPUT/COUPLER/generate_coupler.py), [zc_cgcm_full.f90](ZC_model/CODES/zc_cgcm_full.f90#L296-L315)): Exchanges **SSTA** ($O \to A$) and **surface wind anomalies** $(u_a, v_a)$ ($A \to O$) via precomputed 4-point mask-aware bilinear weights read from a NetCDF coupler file. The atmosphere is updated every `time_couple` (default `10 days` = `864000 s`), while the ocean advances at `dt = 3600 s` (`1 hour`).
  * **R** ([R/atmosphere.R](R/atmosphere.R#L185-L221), [R/model.R](R/model.R#L152-L203)): Exchanges **heating** $Q_s$ ($O \to A$) and **wind stress anomalies** $(\tau_x', \tau_y')$ ($A \to O$) via 1D linear interpolation matrices every coupled step (`5 days`).

---

## 3. Background Climatology

* **Fortran**: Externally supplied NetCDF climatologies (annual-mean or 12-month seasonal cycle, linearly interpolated in time via `TLL_dta`), combining:
  * Observational/reanalysis **ERSST v5** ($\bar{T}$) and **JRA55-do v1.3** ($\bar{u}_{10}, \bar{v}_{10}$).
  * Offline 20-year standalone `zc_ogcm_dyn` spin-up for $(\bar{u}_1, \bar{v}_1, \bar{w}_1)$ ([make_meanfield_clm.py](ZC_model/Forcing/OCN/make_meanfield_clm.py)).
  * Classic 1D ZC87 27-point zonal table for $\bar{h}(x)$ (`165–50 m`) and $\partial\bar{T}/\partial z(x)$ (`0.02–0.055 K/m`), uniform in latitude and constant in time ([make_ana_basic.py](ZC_model/Forcing/Tzm/make_ana_basic.py)).
* **R** ([R/climatology.R](R/climatology.R)): Self-contained analytic 12-month tropical Pacific climatology ($\bar{T}, \bar{h}, \partial\bar{T}/\partial z, \bar{u}_a, \bar{v}_a, \bar{c}$ — with $\bar{h}$ deepening off-equator and $\partial\bar{T}/\partial z$ varying seasonally with $\bar{T}$) plus an automatic 4-year ocean spin-up inside `zc_init()`.

---

## 4. Atmospheric Gill Model

* **Discretization & linear solver**:
  * **Fortran** ([mod_atm_solver_gill.f90](ZC_model/CODES/mod_atm_solver_gill.f90#L41-L80)): Nondimensionalized with $L^* = \sqrt{c_a / (2\beta)}$ and $T^* = 1/\sqrt{2\beta c_a}$ ([mod_atm_grid.f90](ZC_model/CODES/mod_atm_grid.f90#L62-L68)). Eliminates $u_k, p_k$ to solve a **collocated meridional tridiagonal system for $v_k$** (`solve_tri_cmp`) with $v_k = u_k = p_k = 0$ at $\pm 40^\circ$, solving fresh for all $k = 1 \dots n_x$ at every coupling step using `fftpack5.1`. *(Note: `qk`, `uk`, `vk`, `pk`, and `solve_tri_cmp` use single-precision `complex`.)*
  * **R** ([R/atmosphere.R](R/atmosphere.R#L21-L159)): Dimensional formulation on a **staggered meridional grid** ($p$ on full points, $v$ on half points), eliminating $v$ to form a tridiagonal system for $p_k$. Pre-inverts dense $(n_y \times n_y)$ operators once at initialization for $k \ge 0$ (using conjugate symmetry and $k = 0$ at Nyquist) and transforms in double precision via `mvfft`.
* **Heating schemes & convergence feedback**:
  * **Fortran** ([mod_atm_solver_gill.f90](ZC_model/CODES/mod_atm_solver_gill.f90#L81-L315)): Supports three namelist-selected modes (`aset%heating_type`):
    1. `"ZC87"` (**default** in standard CGCM namelists): local SST heating only, **no convergence feedback**.
    2. `"ZC87_conv"`: 3-iteration convergence feedback (`niter = 3`, no under-relaxation), using physical-space centered finite differences for divergence and gating feedback to grid cells where `q0 /= 0`.
    3. `"GJ22"`: Geng & Jin (2022) cubic-Taylor nonlinear exponential heating (`get_heatsource_GJ2022`).
  * **R** ([R/atmosphere.R](R/atmosphere.R#L179-L203)): ZC87 local heating + Zebiak (1986) convergence feedback enabled by default (`conv_iters = 3`, under-relaxation `conv_relax = 0.8`), with convergence computed spectrally via `C_op` ($c_k = (Q_k + \epsilon_a p_k)/c_a^2$) and not masked by `Q_s != 0`.

---

## 5. Wind Stress, Initial Perturbation & Stochastic WWB

* **Wind stress calculation**:
  * **Fortran** ([mod_wstress.f90](ZC_model/CODES/mod_wstress.f90)): Computed on the **ocean grid** using `rhoa = 1.275` and `cd_bulk = 0.0018` default (`0.0014` in example namelists). Standalone OGCM also supports bypassing the bulk formula if `-DWSTRESS_BULK` is unset.
  * **R** ([R/atmosphere.R](R/atmosphere.R#L207-L221)): Computed on the **atmosphere grid** using `rho_a = 1.2`, `c_drag = 2.73e-3`, and a `coupling_mu` scaling factor, then interpolated to the ocean grid.
* **Initial kick**:
  * **Fortran** ([zc_cgcm_full.f90](ZC_model/CODES/zc_cgcm_full.f90#L317-L329)): When `kick_ini = "T"`, **overwrites** `ua_ocn` to $2.0\exp(-(\text{lat}/20^\circ)^2)\text{ m/s}$ over `145°E–190°E` for the first 120 days before stress conversion.
  * **R** ([R/model.R](R/model.R#L113-L120)): Adds a Gaussian zonal **wind stress** patch (`0.03 N/m²`, centered at `175°E`, widths `28° × 7°`) for 4 months (or optional initial SST perturbation / `"none"`).
* **Stochastic Westerly Wind Bursts (WWB)**:
  * **Fortran** ([mod_wstress.f90](ZC_model/CODES/mod_wstress.f90#L52-L102)): State-dependent Poisson-triggered discrete WWB events added to **wind speed** $u_a$, with trigger rate $\lambda = \max(0, G_0 + G_1 \cdot \text{Niño3.4})$ and Gaussian space–time profile (`us0_wwb = 6.5 m/s`, `dur_wwb = 20 d`, centered at `160°E, 0°`).
  * **R** ([R/model.R](R/model.R#L122-L181)): State-independent continuous AR(1) red-noise patch added to **wind stress** (`noise_amp`, `noise_tau_days = 15`).

---

## 6. Ocean Shallow-Water Dynamics & Ekman Layer

* **Time stepping**:
  * **Fortran** ([mod_ocn_solver_zc.f90](ZC_model/CODES/mod_ocn_solver_zc.f90#L422-L580), [Makefile](ZC_model/CODES/Makefile)): Two compile-time schemes at `dt = 3600 s` (`1 h`) with explicit damping and viscosity:
    * Default (no `-DLEAPFLOG` in `Makefile`): **Explicit RK2 (Heun)** (`solve_rg_vgeo_ocn_rk2`).
    * Optional (`-DLEAPFLOG`): **Leapfrog + Robert–Asselin filter** ($\gamma_{\text{RA}} = 0.2$; `solve_rg_vgeo_ocn`).
  * **R** ([R/ocean.R](R/ocean.R#L186-L213)): **Forward–backward (symplectic)** stepping (`20` substeps per 5-day step $\Rightarrow$ `dt_dyn = 6 h`) with **semi-implicit** Rayleigh/sponge damping and operator-split viscosity every 4 substeps.
* **Coriolis, viscosity, BCs & sponge**:
  * **Fortran** ([mod_ocn_solver_zc.f90](ZC_model/CODES/mod_ocn_solver_zc.f90#L295-L421), [add_damper.py](ZC_model/INPUT/OCN/add_damper.py)): Energy-conserving $f$-weighted Coriolis stencil (`cory` averages $f \cdot u$); stress-divergence form with 2D viscosity `visc_2D` (default `nu = 1.0e5 m²/s`); selectable free-slip (`slip_ind = 0`) vs no-slip (`slip_ind = 1`) and `Clo`/`Gra`/`Per` boundary flags; sponge read from grid file (`add_damper.py` applies a linear 1-day sponge within `150–300 km` of N/S edges to **`damp_u` only**, with `damp_v = damp_p = 0`).
  * **R** ([R/ocean.R](R/ocean.R#L69-L92)): Simple 4-point velocity averaging multiplied by local $f_h / f_v$; constant `A_h = 1.5e4 m²/s` with free-slip rectangular boundaries; smooth quadratic sponge poleward of `23°` (`sponge_tau_d = 5 d`) applied to **`h`, `u`, and `v`**.
* **Ekman layer & step ordering**:
  * **Fortran** ([mod_ocn_solver_zc.f90](ZC_model/CODES/mod_ocn_solver_zc.f90#L9-L54), [zc_cgcm_full.f90](ZC_model/CODES/zc_cgcm_full.f90#L336-L348)): Diagnoses Ekman currents at **`p`-centers first** then averages to `u`/`v` faces (without masking `u_ek`/`v_ek` on land boundaries before computing `w_ocn_1`). In the main loop, `solve_totalcurrent_ocn` and `solve_sst_ocn_ZC` are called **before** `update_rg_vgeo`, so SST uses `u_sw, v_sw, h_sw` from step $n$ combined with Ekman currents from the current forcing.
  * **R** ([R/ocean.R](R/ocean.R#L215-L240), [R/model.R](R/model.R#L184-L203)): Diagnoses Ekman currents directly on interior C-grid `u`/`v` faces (preserving exact zero normal flow at walls), updates ocean dynamics first, and passes the newly updated `(h, u1, v1, w1)` into the SST step.

---

## 7. SST & Subsurface Temperature Equation

* **Time stepping**:
  * **Fortran** ([mod_ocn_solver_zc.f90](ZC_model/CODES/mod_ocn_solver_zc.f90#L841-L842)): Single **Forward Euler** step at `dt = 3600 s`.
  * **R** ([R/sst.R](R/sst.R#L142-L171)): Adaptive CFL-safe **RK2 (Heun)** substepping (`≥ 4` substeps per 5-day coupled step).
* **Horizontal advection scheme**:
  * **Fortran** ([mod_ocn_solver_zc.f90](ZC_model/CODES/mod_ocn_solver_zc.f90#L669-L813)): Applies upwind differencing on the **staggered C-grid** separately for the **mean current** ($\bar{u}, \bar{v} \to \text{umTa}, \text{vmTa}$) and for the **anomalous current** ($u', v' \to \text{uaTm}, \text{uaTa}, \text{vaTm}, \text{vaTa}$), using upstream face velocities and `mask_sst`/`mask_u`/`mask_v`. *(Note: lines 762 and 795 check `mask_v(ix,iy) /= 0` in the downstream `else if` branch instead of `mask_v(ix,iy+1) /= 0`.)*
  * **R** ([R/sst.R](R/sst.R#L43-L103)): Uses **centered differences** on the collocated SST grid for $-\mathbf{u}_1' \cdot \nabla\bar{T}$, and **upwind differences** driven by the **total current** $(\bar{\mathbf{u}}_1 + \mathbf{u}_1')$ for $-(\bar{\mathbf{u}}_1 + \mathbf{u}_1') \cdot \nabla T'$.
* **SST diffusion, boundary sponge & $T_{\text{sub}}$**:
  * **Fortran**: **No** explicit horizontal SST diffusion and **no** meridional SST boundary sponge. Uses the same ZC87 $\tanh$ formula for $T_{\text{sub}}$ and $T_e = \gamma T_{\text{sub}} + (1 - \gamma)T'$ (`get_tsub_ZC`, algebraically identical to R's entrainment term), plus an optional unused `get_tsub_GJ2022` routine and a commented-out `30°C` total SST cap (`limit_total_SST`).
  * **R**: Includes explicit horizontal SST diffusivity (`kappa_h = 2.5e3 m²/s`) and a two-row meridional sponge at $\pm 28^\circ, \pm 26^\circ$ (`15 d / 45 d` timescales).

---

## 8. Summary of Key Parameter Differences

| Parameter | Fortran (`ZC_model` default / CGCM namelist) | R (`zc_parameters()`) |
|---|---|---|
| Ocean layer depths $H_1, H_2$ ($H$) | `50 m`, `80 m` (`130 m`) / namelist `50 m`, `70 m` (`120 m`) | `50 m`, `100 m` (`150 m`) |
| Seawater density $\rho_0$ | `1024.0 kg m⁻³` | `1025.0 kg m⁻³` |
| Air density $\rho_a$, drag $C_D$ | `1.275 kg m⁻³`, `1.8e-3` (namelist `1.4e-3`) | `1.2 kg m⁻³`, `2.73e-3` |
| Ocean linear damping $r_o^{-1}$ | `912.5 d` (`2.5 × 365 d`; OGCM spinup `730 d`) | `900 d` (`2.5 × 360 d`) |
| Ocean eddy viscosity $\nu / A_h$ | `1.0e5 m² s⁻¹` | `1.5e4 m² s⁻¹` |
| Ekman friction $r_s^{-1}$ | `2.0 d` | `1.0 d` |
| Atm. damping $\epsilon_a^{-1}$ | `1.1064 d` (nondim $\epsilon \approx 0.2$) | `2.0 d` |
| Atm. heating sensitivity | `alpha_gill_atm = 0.031` $\times \frac{g\alpha_0}{m_0 c_{p2}}$ ($\approx 5.06\times 10^{-3}\text{ m}^2\text{ s}^{-3}\text{ K}^{-1}$) | `alpha_q = 7.35e-3 m² s⁻³ K⁻¹` |
| Convergence feedback coeff | `beta_cnv_atm = 1.6e4` $\times \frac{g\alpha_0}{m_0 c_{p2}}$ ($\approx 2613\text{ m}^2\text{ s}^{-2}$, off by default) | `beta_conv = 540 m² s⁻²` (on by default) |
| SST diffusivity $\kappa_H$ | `0` (none) | `2.5e3 m² s⁻¹` |
| Time steps (`dt` / coupling) | `dt = 1 h`, `time_couple = 10 d` | `dt = 5 d` (`dt_dyn = 6 h`, SST RK2 substepped) |
