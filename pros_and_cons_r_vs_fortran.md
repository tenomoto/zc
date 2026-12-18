# Pros and Cons of the R Implementation (`zc-agy`) vs. Fortran (`ZC_model` by `shokido`)

This document outlines the advantages and disadvantages of the pure base-R Zebiak–Cane model ([R/](R/model.R)) compared to the Fortran implementation ([ZC_model/README.md](ZC_model/README.md)).

---

## Advantages (Pros) of the R Implementation

1. **Zero dependencies & instant reproducibility**
   * Runs in pure base R with a single command (`Rscript run_zc.R`).
   * Avoids Fortran's build and preprocessing stack: `gfortran`, machine-specific NetCDF C/Fortran library paths in [Makefile](ZC_model/CODES/Makefile), `CDO`, Python grid/coupler scripts, and large external NetCDF forcing datasets.

2. **Automatic, dynamically consistent climatology spin-up**
   * `zc_init()` ([R/model.R](R/model.R#L16-L41), [R/climatology.R](R/climatology.R#L109-L181)) generates the seasonal background state and spins up consistent mean surface currents $(\bar{u}_1, \bar{v}_1, \bar{w}_1)$ automatically whenever parameters are overridden via `zc_parameters(...)`.
   * In Fortran, changing ocean depth $H$, drag $C_D$, or wind forcing requires manually running an offline 20-year standalone `zc_ogcm_dyn` spin-up and regenerating mean-field NetCDF files ([make_meanfield_clm.py](ZC_model/Forcing/OCN/make_meanfield_clm.py)).

3. **Cleaner numerical schemes and fewer subtle bugs**
   * **Atmosphere ([R/atmosphere.R](R/atmosphere.R))**: Pre-inverts the meridional operators once at initialization in full double precision on a staggered meridional grid, uses exact spectral convergence (`C_op`), and applies under-relaxation (`conv_relax = 0.8`) to convergence feedback. Fortran re-solves tridiagonal systems every coupling step using single-precision `complex` arrays in [mod_atm_solver_gill.f90](ZC_model/CODES/mod_atm_solver_gill.f90#L41-L80) and finite-difference convergence.
   * **Ocean dynamics ([R/ocean.R](R/ocean.R))**: Symplectic forward–backward stepping with semi-implicit damping allows a 6-hour dynamical step with much lower lateral eddy viscosity (`1.5e4` vs. `1.0e5 m²/s` in Fortran), damps `h`, `u`, and `v` consistently in the poleward sponge (Fortran only damps `u`), and diagnoses Ekman flow directly on interior C-grid faces so normal wall flow is identically zero.
   * **SST & coupling consistency ([R/sst.R](R/sst.R))**: Uses adaptive CFL-safe **RK2** substepping and upwinds $\nabla T'$ using the **total** velocity $(\bar{\mathbf{u}}_1 + \mathbf{u}_1')$ with current-step ocean fields, coupled every 5 days. Fortran uses Forward Euler, splits upwinding artificially between $\bar{\mathbf{u}}_1$ and $\mathbf{u}_1'$ (and has a meridional mask-index bug on lines 762 & 795 of [mod_ocn_solver_zc.f90](ZC_model/CODES/mod_ocn_solver_zc.f90#L762-L798)), mixes step-$n$ geostrophic currents with step-$(n+1)$ Ekman currents in the SST step, and holds atmospheric winds constant for 10 days.

4. **Built-in tests, diagnostics, and interactive exploration**
   * Includes an automated verification suite ([tests/test_zc.R](tests/test_zc.R)), standard ENSO index calculations, spectral/recharge-lag diagnostics, and base-R visualization ([R/plots.R](R/plots.R)).
   * Compact, interactive, and easy to sweep parameters inside R without recompiling. `ZC_model` has no automated test suite and relies on external Jupyter notebooks.

---

## Disadvantages (Cons) of the R Implementation

1. **Idealized basin geometry & $\beta$-plane approximation**
   * Uses a closed rectangular basin (`124°E–280°E`) with uniform Cartesian spacing and $f = \beta y$.
   * Fortran supports realistic topography-derived Pacific coastlines (`mask_p`, `mask_sst`, free-slip/no-slip boundary flags), spherical great-circle grid metrics ($\Delta x$ varying with latitude), and spherical Coriolis $f = 2\Omega\sin\phi$ ([define_grid.py](ZC_model/INPUT/OCN/define_grid.py)).

2. **Analytic climatology rather than observations/reanalysis**
   * Background $\bar{T}$, $\bar{u}_a$, $\bar{v}_a$, $\bar{h}$, and $\partial\bar{T}/\partial z$ are hand-tuned analytic functions rather than observed climatologies.
   * Fortran directly ingests observational/reanalysis datasets (ERSST v5, JRA55-do v1.3, plus the classic ZC87 27-point $\bar{h}, \bar{T}_z$ profile) and can be forced with historical interannual anomalies for hindcast validation.

3. **No standalone ocean-only or atmosphere-only drivers**
   * R only provides a coupled driver (`zc_run()`). Fortran ships dedicated standalone executables ([zc_ogcm_dyn.f90](ZC_model/CODES/zc_ogcm_dyn.f90), [zc_ogcm_full.f90](ZC_model/CODES/zc_ogcm_full.f90), [zc_agcm.f90](ZC_model/CODES/zc_agcm.f90)) for isolated component validation and forced experiments.

4. **Fewer physical parameterization options**
   * Fortran provides selectable heating schemes (`"ZC87"`, `"ZC87_conv"`, and Geng & Jin 2022 nonlinear `"GJ22"`), an alternative `GJ22` $T_{\text{sub}}$ routine, configurable boundary conditions (`Clo`/`Gra`/`Per`, free-slip vs. no-slip), and **state-dependent** Poisson-triggered Westerly Wind Bursts whose probability scales with Niño 3.4 ([mod_wstress.f90](ZC_model/CODES/mod_wstress.f90#L52-L102)).
   * R currently supports only ZC87 heating/convergence, ZC87 $T_{\text{sub}}$, closed free-slip walls, and state-independent AR(1) wind-stress noise.

5. **Limited climate-science I/O, restart, and heat-budget diagnostics**
   * No NetCDF output (standard for interoperability with xarray, CDO, Panoply), no restart/checkpoint files, and an idealized 360-day calendar instead of real Gregorian calendar dates.
   * Does not output the full term-by-term mixed-layer SST heat budget (`uaTm`, `umTa`, `uaTa`, `vaTm`, `vmTa`, `vaTa`, `waTm`, `wmTa`, `waTa`, `qh`, `Tsub`, `Te`) that Fortran writes to `diag_*.nc` ([mod_io_diag.f90](ZC_model/CODES/mod_io_diag.f90)).

6. **Coarser resolution & scalability ceiling**
   * R is fast at its current coarse grid (`79×59` ocean, `79×29` SST, `64×41` atm, `dt = 5 d`), but as an interpreted language it scales much worse than compiled `gfortran -O3` if refined to Fortran's resolution (`256×81` atm, `dt = 1 h`), extended with complex masked stencils, or used for large multi-century ensembles.

7. **Extra numerical regularizations in the SST equation**
   * R includes explicit horizontal SST diffusion (`kappa_h = 2.5e3 m²/s`) and a meridional SST sponge at $\pm 26^\circ$–$28^\circ$ ([R/sst.R](R/sst.R#L116-L161)), which help keep the coarse rectangular grid smooth but are absent from the Fortran code and original ZC87 formulation.

---

## Summary

The R implementation is stronger for **rapid prototyping, teaching, clean numerical baseline experiments, and reproducible parameter sweeps**, while the Fortran implementation is stronger for **realistic Pacific geometry, observationally forced hindcasts, detailed SST heat-budget process studies, state-dependent WWB / nonlinear-heating research, and high-resolution long runs**.
