Gemini 4 Neon · high
Write a Zebiak and Cane atmospheric-ocean model of intermediate complexity in base R.

I have implemented a modular Zebiak and Cane (1987) intermediate-complexity coupled
ocean–atmosphere model in pure base R (zero external package dependencies).
### Project Structure
• parameters.R — zc_parameters(): Physical, grid, damping, coupling, and optional
stochastic wind-noise parameters with overrides and derived equatorial scales (Lₒ, Tₒ,
Lₐ, g').
• grid.R — zc_grid(): Tropical Pacific ocean Arakawa C-grid (2° × 1°, 124°E–80°W,
29°S–29°N), SST grid (2° × 2°, exact subset of ocean grid), global periodic
atmospheric grid (5.625° × 2°, 40°S–40°N), interpolation matrices, and Niño region
masks.
• atmosphere.R — zc_init_atmosphere(), zc_solve_gill(), zc_step_atmosphere(): Exact
steady-state Gill (1980) linear shallow-water solver via zonal stats::mvfft() + pre-
inverted staggered meridional tridiagonal operators, Zebiak (1986) iterative
convective convergence feedback, and nonlinear bulk wind stress.
• ocean.R — zc_init_ocean(), zc_step_ocean(): 1.5-layer reduced-gravity equatorial
shallow-water solver on an Arakawa C-grid (forward–backward gravity/Coriolis stepping,
poleward sponge absorbing coastal Kelvin waves, lateral eddy viscosity) coupled to a
50 m damped surface Ekman shear layer and exact conservative mixed-layer upwelling w₁
= H₁∇ · 𝐮₁.
• sst.R — zc_tsub(), zc_sst_tendency(), zc_step_sst(): Nonlinear ZC87 hyperbolic-
tangent subsurface temperature parameterization T_{sub}(h, h̄) and full nonlinear SST
anomaly equation (upwind horizontal advection by mean and anomalous currents, Ekman
upwelling feedback, thermocline/entrainment feedback with γ = 0.75, thermal damping
αₛ = (125 d)⁻¹) integrated with adaptive CFL-safe RK2 substeps.
• climatology.R — zc_climatology(), zc_interp_clim(): 12-month tropical Pacific cold-
tongue & ITCZ seasonal cycle with multi-year dynamical ocean spin-up of
climatological surface currents (ū₁, v̄₁) and upwelling w̄₁.
• model.R — zc_init(), zc_run(), zc_nino_indices(): High-level coupled driver and
ENSO diagnostics (Niño 3, Niño 3.4, Niño 4, Niño 1+2, equatorial Warm Water Volume,
Hovmöller arrays, and 2D snapshots).
• plots.R — zc_plot_timeseries(), zc_plot_hovmoller(), zc_plot_composites(): Pure
base R diagnostic figures.
• run_zc.R — Ready-to-run 40-year coupled simulation script.
• test_zc.R — Component and coupled verification test suite.
• README.md — Documentation of equations, architecture, and usage.
──────
### Verification & 40-Year Simulation Results

All 6 component and coupled verification checks in test_zc.R passed:

• Gill (1980) atmosphere: Low surface pressure and convergence at the heating center,
westerlies west (+2.08 m/s) and easterlies east (-1.08 m/s), equatorial symmetry
preserved to 3.8 × 10⁻¹⁵.
• Ocean dynamics: Free Kelvin wave reaches 216.0°E after 25 days (analytic 216.3°E,
error 0.3°); steady Sverdrup thermocline tilt Δh = -98.8 m vs analytic -100.6 m (1.
8%); basin-integrated Ekman upwelling mass conservation error 3.5 × 10⁻¹⁶.
• 40-year coupled run (run_zc.R, completed in ~35 s):
    • Niño 3: [-1.29, +2.10]°C, σ = 0.92°C, skewness +0.16 (positive El Niño
    asymmetry)
    • Niño 3.4: [-1.48, +2.46]°C, σ = 0.95°C
    • Equatorial Warm Water Volume (WWV): [-19.1, +26.4] m, leading Niño 3 by 7
    months (r = 0.75)
    • Generated outputs: enso_indices.csv, enso_timeseries.png, enso_hovmoller.png,
    and enso_composites.png.


### Running

  Rscript tests/test_zc.R   # Run verification tests
  Rscript run_zc.R          # Run 40-year simulation and generate plots in output
