# ==============================================================================
# Zebiak & Cane (1987) Coupled Ocean-Atmosphere Model
# Nonlinear SST Anomaly Equation & Subsurface Temperature T_sub(h) (Base R)
# ==============================================================================

#' Zebiak & Cane (1987) nonlinear subsurface temperature parameterization T_sub(h)
#'
#' Computes subsurface temperature anomaly (deg C) from thermocline depth anomaly h
#' and climatological mean thermocline depth h_bar:
#'   h >= 0: T_sub = T1 * (tanh(b1 * (h_bar + h)) - tanh(b1 * h_bar))
#'   h <  0: T_sub = T2 * (tanh(b2 * (h_bar - h)) - tanh(b2 * h_bar))
#'
#' @param h_anom Thermocline depth anomaly matrix (m).
#' @param h_bar Mean thermocline depth matrix (m), same dimensions as h_anom.
#' @param params Parameter list from zc_parameters().
#' @return Matrix of subsurface temperature anomalies T_sub (deg C).
zc_tsub <- function(h_anom, h_bar, params) {
  pos <- (h_anom >= 0.0)
  out <- matrix(0.0, nrow = nrow(h_anom), ncol = ncol(h_anom))

  if (any(pos)) {
    hb <- h_bar[pos]
    ha <- h_anom[pos]
    out[pos] <- params$T1_sub * (tanh(params$b1_sub * (hb + ha)) - tanh(params$b1_sub * hb))
  }
  if (any(!pos)) {
    hb <- h_bar[!pos]
    ha <- h_anom[!pos]
    out[!pos] <- params$T2_sub * (tanh(params$b2_sub * (hb - ha)) - tanh(params$b2_sub * hb))
  }
  out
}

#' Upwind horizontal advection operator: -(u * dT/dx + v * dT/dy)
#' Zero-gradient boundary conditions at all domain edges.
#'
#' @param T_mat Scalar field matrix (ny x nx).
#' @param u Zonal velocity matrix (ny x nx), m/s.
#' @param v Meridional velocity matrix (ny x nx), m/s.
#' @param dx Grid spacing in x (m).
#' @param dy Grid spacing in y (m).
#' @return Advective tendency matrix (ny x nx).
zc_upwind_advect <- function(T_mat, u, v, dx, dy, mask = NULL) {
  ny <- nrow(T_mat)
  nx <- ncol(T_mat)

  # Zonal backward & forward differences (zero gradient outside domain / across land)
  dT_dx_bwd <- matrix(0.0, nrow = ny, ncol = nx)
  dT_dx_fwd <- matrix(0.0, nrow = ny, ncol = nx)
  dx_diff <- (T_mat[, 2L:nx] - T_mat[, 1L:(nx - 1L)]) / dx
  if (!is.null(mask)) {
    mx <- mask[, 2L:nx] * mask[, 1L:(nx - 1L)]
    dx_diff <- dx_diff * mx
  }
  dT_dx_bwd[, 2L:nx]       <- dx_diff
  dT_dx_fwd[, 1L:(nx - 1L)] <- dx_diff

  # Meridional backward & forward differences
  dT_dy_bwd <- matrix(0.0, nrow = ny, ncol = nx)
  dT_dy_fwd <- matrix(0.0, nrow = ny, ncol = nx)
  dy_diff <- (T_mat[2L:ny, ] - T_mat[1L:(ny - 1L), ]) / dy
  if (!is.null(mask)) {
    my <- mask[2L:ny, ] * mask[1L:(ny - 1L), ]
    dy_diff <- dy_diff * my
  }
  dT_dy_bwd[2L:ny, ]       <- dy_diff
  dT_dy_fwd[1L:(ny - 1L), ] <- dy_diff

  adv_x <- ifelse(u >= 0.0, u * dT_dx_bwd, u * dT_dx_fwd)
  adv_y <- ifelse(v >= 0.0, v * dT_dy_bwd, v * dT_dy_fwd)
  -(adv_x + adv_y)
}

#' Five-point Laplacian with zero-flux (Neumann) boundary & coastline conditions
zc_laplacian <- function(T_mat, dx, dy, mask = NULL) {
  ny <- nrow(T_mat)
  nx <- ncol(T_mat)

  if (is.null(mask)) {
    # Pad with edge copies for zero-flux boundaries
    T_w <- cbind(T_mat[, 1L], T_mat[, 1L:(nx - 1L)])
    T_e <- cbind(T_mat[, 2L:nx], T_mat[, nx])
    T_s <- rbind(T_mat[1L, ], T_mat[1L:(ny - 1L), ])
    T_n <- rbind(T_mat[2L:ny, ], T_mat[ny, ])
    return((T_w - 2.0 * T_mat + T_e) / (dx^2) + (T_s - 2.0 * T_mat + T_n) / (dy^2))
  }

  # Zero-flux across interior coastlines
  fx <- (T_mat[, 2L:nx] - T_mat[, 1L:(nx - 1L)]) * (mask[, 2L:nx] * mask[, 1L:(nx - 1L)])
  fy <- (T_mat[2L:ny, ] - T_mat[1L:(ny - 1L), ]) * (mask[2L:ny, ] * mask[1L:(ny - 1L), ])
  div_x <- (cbind(fx, 0.0) - cbind(0.0, fx)) / (dx^2)
  div_y <- (rbind(fy, 0.0) - rbind(0.0, fy)) / (dy^2)
  (div_x + div_y) * mask
}

#' Compute full Zebiak & Cane (1987) SST anomaly tendency dT/dt
#'
#' @param T_anom Current SST anomaly (ny_s x nx_s), deg C.
#' @param h_s Thermocline depth anomaly on SST grid (ny_s x nx_s), m.
#' @param u1_s Zonal surface current anomaly on SST grid (ny_s x nx_s), m/s.
#' @param v1_s Meridional surface current anomaly on SST grid (ny_s x nx_s), m/s.
#' @param w1_s Upwelling velocity anomaly on SST grid (ny_s x nx_s), m/s.
#' @param clim_now Interpolated climatology list from zc_interp_clim().
#' @param grid Grid object from zc_grid().
#' @param params Parameter list from zc_parameters().
#' @return Matrix of dT/dt (deg C s^-1).
zc_sst_tendency <- function(T_anom, h_s, u1_s, v1_s, w1_s,
                            clim_now, grid, params) {
  dx <- grid$dx_s_m
  dy <- grid$dy_s_m
  mask_s <- grid$mask_sst

  # 1. Advection of climatological SST by anomalous currents: -u1' . grad(T_bar)
  dTbar_dx <- zc_d_dx(clim_now$T_bar_s, dx)
  dTbar_dy <- zc_d_dy(clim_now$T_bar_s, dy)
  adv_mean <- -(u1_s * dTbar_dx + v1_s * dTbar_dy)

  # 2. Advection of anomalous SST by total currents: -(u1_bar + u1') . grad(T')
  u1_tot  <- clim_now$u1_bar_s + u1_s
  v1_tot  <- clim_now$v1_bar_s + v1_s
  adv_tot <- zc_upwind_advect(T_anom, u1_tot, v1_tot, dx, dy, mask = mask_s)

  # 3. Upwelling (Ekman) feedback: -[M(w_bar + w') - M(w_bar)] * dT_bar/dz
  M_wbar <- pmax(clim_now$w1_bar_s, 0.0)
  M_wtot <- pmax(clim_now$w1_bar_s + w1_s, 0.0)
  upw_mean <- -(M_wtot - M_wbar) * clim_now$T_z_bar_s

  # 4. Thermocline / entrainment feedback: -M(w_bar + w') * gamma * (T' - T_sub) / H1
  T_sub    <- zc_tsub(h_s, clim_now$h_bar_s, params)
  upw_anom <- -M_wtot * (params$gamma_ent * (T_anom - T_sub) / params$H1)

  # 5. Surface thermal damping: -alpha_s * T'
  damp <- -params$alpha_s * T_anom

  # 6. Weak horizontal eddy diffusion for grid-scale smoothness
  diff_term <- if (params$kappa_h > 0.0) {
    params$kappa_h * zc_laplacian(T_anom, dx, dy, mask = mask_s)
  } else {
    0.0
  }

  tend <- adv_mean + adv_tot + upw_mean + upw_anom + damp + diff_term
  if (!is.null(mask_s)) tend <- tend * mask_s
  tend
}

#' Advance the SST anomaly field by one coupled time step dt using CFL-safe RK2 substeps
#'
#' Automatically computes the required number of substeps so that horizontal
#' advective CFL, vertical entrainment damping, and diffusive CFL all remain
#' strictly within stability bounds.
#'
#' @param T_anom Current SST anomaly (ny_s x nx_s), deg C.
#' @param h_s Thermocline depth anomaly on SST grid (ny_s x nx_s), m.
#' @param u1_s Zonal surface current anomaly on SST grid (ny_s x nx_s), m/s.
#' @param v1_s Meridional surface current anomaly on SST grid (ny_s x nx_s), m/s.
#' @param w1_s Upwelling velocity anomaly on SST grid (ny_s x nx_s), m/s.
#' @param clim_now Interpolated climatology list from zc_interp_clim().
#' @param grid Grid object from zc_grid().
#' @param params Parameter list from zc_parameters().
#' @param n_sub_min Minimum number of RK2 substeps per coupled time step (default 4).
#' @return Updated SST anomaly matrix (ny_s x nx_s), deg C.
zc_step_sst <- function(T_anom, h_s, u1_s, v1_s, w1_s,
                        clim_now, grid, params, n_sub_min = 4L) {
  # Determine CFL-safe substep count from maximum total advection, entrainment, diffusion
  u_max <- max(abs(clim_now$u1_bar_s + u1_s), 0.0, na.rm = TRUE)
  v_max <- max(abs(clim_now$v1_bar_s + v1_s), 0.0, na.rm = TRUE)
  w_max <- max(pmax(clim_now$w1_bar_s + w1_s, 0.0), 0.0, na.rm = TRUE)
  rate_max <- u_max / grid$dx_s_m + v_max / grid$dy_s_m +
    params$gamma_ent * w_max / params$H1 +
    2.0 * params$kappa_h * (1.0 / grid$dx_s_m^2 + 1.0 / grid$dy_s_m^2) +
    params$alpha_s
  n_sub  <- max(as.integer(n_sub_min), as.integer(ceiling(rate_max * params$dt / 0.4)))
  dt_sub <- params$dt / n_sub
  T_cur  <- T_anom
  mask_s <- grid$mask_sst
  if (!is.null(mask_s)) T_cur <- T_cur * mask_s

  # Gentle sponge damping at outermost +/-28 deg boundaries so boundary anomalies stay clean
  ny <- grid$ny_s
  sponge <- rep(0.0, ny)
  sponge[c(1L, ny)]      <- 1.0 / (15.0 * params$sec_day)
  sponge[c(2L, ny - 1L)] <- 1.0 / (45.0 * params$sec_day)

  for (s in seq_len(n_sub)) {
    k1 <- zc_sst_tendency(T_cur, h_s, u1_s, v1_s, w1_s, clim_now, grid, params) -
      sweep(T_cur, 1L, sponge, "*")
    if (!is.null(mask_s)) k1 <- k1 * mask_s
    T_pred <- T_cur + dt_sub * k1
    k2 <- zc_sst_tendency(T_pred, h_s, u1_s, v1_s, w1_s, clim_now, grid, params) -
      sweep(T_pred, 1L, sponge, "*")
    if (!is.null(mask_s)) k2 <- k2 * mask_s
    T_cur <- T_cur + 0.5 * dt_sub * (k1 + k2)
  }

  T_cur
}
