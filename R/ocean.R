# ==============================================================================
# Zebiak & Cane (1987) Coupled Ocean-Atmosphere Model
# 1.5-Layer Reduced-Gravity Arakawa C-Grid Ocean + Surface Ekman Layer (Base R)
# ==============================================================================

#' Compute zonal derivative of a matrix (rows = y, cols = x)
zc_d_dx <- function(M, dx) {
  nx <- ncol(M)
  out <- matrix(0.0, nrow = nrow(M), ncol = nx)
  if (nx >= 3L) {
    out[, 2L:(nx - 1L)] <- (M[, 3L:nx] - M[, 1L:(nx - 2L)]) / (2.0 * dx)
  }
  out[, 1L] <- (M[, 2L] - M[, 1L]) / dx
  out[, nx] <- (M[, nx] - M[, nx - 1L]) / dx
  out
}

#' Compute meridional derivative of a matrix (rows = y, cols = x)
zc_d_dy <- function(M, dy) {
  ny <- nrow(M)
  out <- matrix(0.0, nrow = ny, ncol = ncol(M))
  if (ny >= 3L) {
    out[2L:(ny - 1L), ] <- (M[3L:ny, ] - M[1L:(ny - 2L), ]) / (2.0 * dy)
  }
  out[1L, ] <- (M[2L, ] - M[1L, ]) / dy
  out[ny, ] <- (M[ny, ] - M[ny - 1L, ]) / dy
  out
}

#' Five-point Laplacian with free-slip / zero-normal-gradient boundary handling
zc_laplacian_cgrid <- function(M, inv_dx2, inv_dy2, zero_ew = FALSE, zero_ns = FALSE) {
  ny <- nrow(M)
  nx <- ncol(M)

  M_w <- if (zero_ew) cbind(0.0, M[, 1L:(nx - 1L)]) else cbind(M[, 1L], M[, 1L:(nx - 1L)])
  M_e <- if (zero_ew) cbind(M[, 2L:nx], 0.0)        else cbind(M[, 2L:nx], M[, nx])
  M_s <- if (zero_ns) rbind(0.0, M[1L:(ny - 1L), ]) else rbind(M[1L, ], M[1L:(ny - 1L), ])
  M_n <- if (zero_ns) rbind(M[2L:ny, ], 0.0)        else rbind(M[2L:ny, ], M[ny, ])

  (M_w - 2.0 * M + M_e) * inv_dx2 + (M_s - 2.0 * M + M_n) * inv_dy2
}

#' Initialize the Arakawa C-grid 1.5-layer ocean solver and zero state
#'
#' Solves the linear reduced-gravity shallow-water equations on an equatorial
#' beta-plane:
#'   du/dt - beta*y*v = -g' * dh/dx + tau_x/(rho_0*H) - r*u + A_h * lap(u)
#'   dv/dt + beta*y*u = -g' * dh/dy + tau_y/(rho_0*H) - r*v + A_h * lap(v)
#'   dh/dt + H * (du/dx + dv/dy) = -r*h
#' with no normal flow on all walls and poleward sponge layers (|lat| > sponge_lat)
#' to absorb poleward-propagating eastern coastal Kelvin waves.
#'
#' Staggered C-grid layout:
#'   h : ny_o x nx_o       (cell centers)
#'   u : ny_o x (nx_o - 1) (interior zonal faces; u = 0 on E/W walls)
#'   v : (ny_o - 1) x nx_o (interior meridional faces; v = 0 on N/S walls)
#'
#' @param params Parameter list from zc_parameters().
#' @param grid Grid list from zc_grid().
#' @return List with solver constants and initial zero state.
zc_init_ocean <- function(params, grid) {
  nx <- grid$nx_o
  ny <- grid$ny_o
  dt <- params$dt_dyn

  dx <- grid$dx_o_m
  dy <- grid$dy_o_m

  # Coriolis parameter at h/u latitudes (y_o) and v latitudes (y_v)
  f_h <- params$beta * grid$y_o
  f_v <- params$beta * grid$y_v

  # Linear Rayleigh damping + smooth quadratic poleward sponge for coastal Kelvin waves
  sp_width <- max(1.0, params$lat_o_max - params$sponge_lat)
  sp_rate  <- 1.0 / (params$sponge_tau_d * params$sec_day)

  r_h <- params$r_o + ifelse(
    abs(grid$lat_o) > params$sponge_lat,
    sp_rate * ((abs(grid$lat_o) - params$sponge_lat) / sp_width)^2,
    0.0
  )
  r_v <- params$r_o + ifelse(
    abs(grid$lat_v) > params$sponge_lat,
    sp_rate * ((abs(grid$lat_v) - params$sponge_lat) / sp_width)^2,
    0.0
  )

  # Semi-implicit Rayleigh/sponge damping factors
  damp_h <- 1.0 / (1.0 + dt * r_h)
  damp_u <- 1.0 / (1.0 + dt * r_h)
  damp_v <- 1.0 / (1.0 + dt * r_v)

  # Ekman surface shear coefficients at u-latitudes (y_o) and v-latitudes (y_v)
  ek_den_u <- params$r_s^2 + f_h^2
  ek_rs_u  <- params$r_s / ek_den_u
  ek_f_u   <- f_h / ek_den_u

  ek_den_v <- params$r_s^2 + f_v^2
  ek_rs_v  <- params$r_s / ek_den_v
  ek_f_v   <- f_v / ek_den_v

  solver <- list(
    nx       = nx,
    ny       = ny,
    dt       = dt,
    inv_dx   = 1.0 / dx,
    inv_dy   = 1.0 / dy,
    inv_dx2  = 1.0 / (dx^2),
    inv_dy2  = 1.0 / (dy^2),
    f_h      = f_h,
    f_v      = f_v,
    damp_h   = damp_h,
    damp_u   = damp_u,
    damp_v   = damp_v,
    ek_rs_u  = ek_rs_u,
    ek_f_u   = ek_f_u,
    ek_rs_v  = ek_rs_v,
    ek_f_v   = ek_f_v,
    inv_rH   = 1.0 / (params$rho_0 * params$H),
    inv_rH1  = 1.0 / (params$rho_0 * params$H1),
    h_frac   = params$H2 / params$H
  )

  state <- list(
    h_o  = matrix(0.0, nrow = ny, ncol = nx),
    u_c  = matrix(0.0, nrow = ny, ncol = nx - 1L),
    v_c  = matrix(0.0, nrow = ny - 1L, ncol = nx),
    u_o  = matrix(0.0, nrow = ny, ncol = nx),
    v_o  = matrix(0.0, nrow = ny, ncol = nx),
    u1_o = matrix(0.0, nrow = ny, ncol = nx),
    v1_o = matrix(0.0, nrow = ny, ncol = nx),
    w1_o = matrix(0.0, nrow = ny, ncol = nx),
    h_s  = matrix(0.0, nrow = grid$ny_s, ncol = grid$nx_s),
    u1_s = matrix(0.0, nrow = grid$ny_s, ncol = grid$nx_s),
    v1_s = matrix(0.0, nrow = grid$ny_s, ncol = grid$nx_s),
    w1_s = matrix(0.0, nrow = grid$ny_s, ncol = grid$nx_s)
  )

  list(solver = solver, state = state)
}

#' Advance the 1.5-layer ocean dynamics + surface Ekman layer by one coupled step dt
#'
#' Uses a symmetric alternating forward-backward scheme on the Arakawa C-grid
#' (energy-conserving for gravity waves and inertial oscillations) with
#' semi-implicit Rayleigh/sponge damping and lateral eddy viscosity.
#'
#' @param state Ocean state list from zc_init_ocean()$state or previous step.
#' @param tau_x_o Zonal wind stress anomaly on ocean h-grid (ny_o x nx_o), N m^-2.
#' @param tau_y_o Meridional wind stress anomaly on ocean h-grid (ny_o x nx_o), N m^-2.
#' @param solver Ocean solver list from zc_init_ocean()$solver.
#' @param grid Grid list from zc_grid().
#' @param params Parameter list from zc_parameters().
#' @return Updated ocean state list.
zc_step_ocean <- function(state, tau_x_o, tau_y_o, solver, grid, params) {
  nx      <- solver$nx
  ny      <- solver$ny
  dt      <- solver$dt
  inv_dx  <- solver$inv_dx
  inv_dy  <- solver$inv_dy
  inv_dx2 <- solver$inv_dx2
  inv_dy2 <- solver$inv_dy2
  H       <- params$H
  g_p     <- params$g_p
  A_h     <- params$A_h

  f_h    <- solver$f_h
  f_v    <- solver$f_v
  damp_h <- solver$damp_h
  damp_u <- solver$damp_u
  damp_v <- solver$damp_v

  # Interpolate wind stress to C-grid u-faces and v-faces
  taux_u <- 0.5 * (tau_x_o[, -nx, drop = FALSE] + tau_x_o[, -1L, drop = FALSE])
  tauy_u <- 0.5 * (tau_y_o[, -nx, drop = FALSE] + tau_y_o[, -1L, drop = FALSE])
  taux_v <- 0.5 * (tau_x_o[-ny, , drop = FALSE] + tau_x_o[-1L, , drop = FALSE])
  tauy_v <- 0.5 * (tau_y_o[-ny, , drop = FALSE] + tau_y_o[-1L, , drop = FALSE])

  Fx_u <- taux_u * solver$inv_rH
  Fy_v <- tauy_v * solver$inv_rH

  h <- state$h_o
  u <- state$u_c
  v <- state$v_c

  n_sub <- as.integer(params$ocean_substeps)
  visc_stride <- max(1L, min(4L, n_sub))
  dt_visc <- dt * visc_stride

  use_mask <- !is.null(grid$mask_p)
  mask_p <- grid$mask_p
  mask_u <- grid$mask_u
  mask_v <- grid$mask_v

  for (sub in seq_len(n_sub)) {
    # 1. Continuity: update thermocline depth anomaly h^{n+1}
    div_u <- cbind(u[, 1L], u[, -1L, drop = FALSE] - u[, -(nx - 1L), drop = FALSE], -u[, nx - 1L]) * inv_dx
    div_v <- rbind(v[1L, ], v[-1L, , drop = FALSE] - v[-(ny - 1L), , drop = FALSE], -v[ny - 1L, ]) * inv_dy
    h <- (h - dt * H * (div_u + div_v)) * damp_h
    if (use_mask) h <- h * mask_p

    # 2. Zonal momentum: forward-backward gravity wave + Coriolis using v^n
    v_at_h <- rbind(0.5 * v[1L, ], 0.5 * (v[-1L, , drop = FALSE] + v[-(ny - 1L), , drop = FALSE]), 0.5 * v[ny - 1L, ])
    v_at_u <- 0.5 * (v_at_h[, -nx, drop = FALSE] + v_at_h[, -1L, drop = FALSE])
    dh_dx  <- (h[, -1L, drop = FALSE] - h[, -nx, drop = FALSE]) * inv_dx
    u <- (u + dt * (f_h * v_at_u - g_p * dh_dx + Fx_u)) * damp_u
    if (use_mask) u <- u * mask_u

    # 3. Meridional momentum: symplectic Coriolis using updated u^{n+1}
    u_at_h <- cbind(0.5 * u[, 1L], 0.5 * (u[, -1L, drop = FALSE] + u[, -(nx - 1L), drop = FALSE]), 0.5 * u[, nx - 1L])
    u_at_v <- 0.5 * (u_at_h[-ny, , drop = FALSE] + u_at_h[-1L, , drop = FALSE])
    dh_dy  <- (h[-1L, , drop = FALSE] - h[-ny, , drop = FALSE]) * inv_dy
    v <- (v + dt * (-f_v * u_at_v - g_p * dh_dy + Fy_v)) * damp_v
    if (use_mask) v <- v * mask_v

    # 4. Operator-split lateral eddy viscosity (applied every visc_stride substeps)
    if (A_h > 0.0 && (sub %% visc_stride == 0L)) {
      u <- u + (dt_visc * A_h) * zc_laplacian_cgrid(u, inv_dx2, inv_dy2, zero_ew = TRUE, zero_ns = FALSE)
      v <- v + (dt_visc * A_h) * zc_laplacian_cgrid(v, inv_dx2, inv_dy2, zero_ew = FALSE, zero_ns = TRUE)
      if (use_mask) {
        u <- u * mask_u
        v <- v * mask_v
      }
    }
  }

  # 2. Surface Ekman shear layer on C-grid faces:
  #    r_s * u_s - beta*y * v_s = tau_x / (rho_0 * H1)
  #    r_s * v_s + beta*y * u_s = tau_y / (rho_0 * H1)
  fx_su <- taux_u * solver$inv_rH1
  fy_su <- tauy_u * solver$inv_rH1
  u_s_c <- solver$ek_rs_u * fx_su + solver$ek_f_u * fy_su

  fx_sv <- taux_v * solver$inv_rH1
  fy_sv <- tauy_v * solver$inv_rH1
  v_s_c <- solver$ek_rs_v * fy_sv - solver$ek_f_v * fx_sv

  if (use_mask) {
    u_s_c <- u_s_c * mask_u
    v_s_c <- v_s_c * mask_v
  }

  # Mixed-layer face velocities (exact zero normal flow at walls & coastlines)
  u1_c <- u + solver$h_frac * u_s_c
  v1_c <- v + solver$h_frac * v_s_c

  # 3. Exact conservative mixed-layer upwelling anomaly w1 = H1 * div(u1) on h-grid
  div_u1 <- cbind(u1_c[, 1L], u1_c[, -1L, drop = FALSE] - u1_c[, -(nx - 1L), drop = FALSE], -u1_c[, nx - 1L]) * inv_dx
  div_v1 <- rbind(v1_c[1L, ], v1_c[-1L, , drop = FALSE] - v1_c[-(ny - 1L), , drop = FALSE], -v1_c[ny - 1L, ]) * inv_dy
  w1_o   <- params$H1 * (div_u1 + div_v1)
  if (use_mask) w1_o <- w1_o * mask_p

  # 4. Interpolate velocities to h-grid centers
  u_o  <- cbind(0.5 * u[, 1L],    0.5 * (u[, -1L, drop = FALSE]    + u[, -(nx - 1L), drop = FALSE]),    0.5 * u[, nx - 1L])
  v_o  <- rbind(0.5 * v[1L, ],    0.5 * (v[-1L, , drop = FALSE]    + v[-(ny - 1L), , drop = FALSE]),    0.5 * v[ny - 1L, ])
  u1_o <- cbind(0.5 * u1_c[, 1L], 0.5 * (u1_c[, -1L, drop = FALSE] + u1_c[, -(nx - 1L), drop = FALSE]), 0.5 * u1_c[, nx - 1L])
  v1_o <- rbind(0.5 * v1_c[1L, ], 0.5 * (v1_c[-1L, , drop = FALSE] + v1_c[-(ny - 1L), , drop = FALSE]), 0.5 * v1_c[ny - 1L, ])

  # 5. Extract exact subset on SST grid
  iy <- grid$idx_y_s_in_o
  list(
    h_o  = h,
    u_c  = u,
    v_c  = v,
    u_o  = u_o,
    v_o  = v_o,
    u1_o = u1_o,
    v1_o = v1_o,
    w1_o = w1_o,
    h_s  = h[iy, , drop = FALSE],
    u1_s = u1_o[iy, , drop = FALSE],
    v1_s = v1_o[iy, , drop = FALSE],
    w1_s = w1_o[iy, , drop = FALSE]
  )
}
