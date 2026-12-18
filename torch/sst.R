# ==============================================================================
# Zebiak & Cane (1987) Coupled Ocean-Atmosphere Model (torch for R Backend)
# Nonlinear SST Anomaly Equation & Subsurface Temperature T_sub(h)
# ==============================================================================

#' Centered zonal derivative on a 2D torch tensor (ny x nx)
zc_torch_d_dx <- function(M, dx) {
  nx <- M$size(2L)
  left  <- (M[, 2L:2L] - M[, 1L:1L]) / dx
  right <- (M[, nx:nx] - M[, (nx - 1L):(nx - 1L)]) / dx
  if (nx >= 3L) {
    mid <- (M[, 3L:nx] - M[, 1L:(nx - 2L)]) / (2.0 * dx)
    torch::torch_cat(list(left, mid, right), dim = 2L)
  } else {
    torch::torch_cat(list(left, right), dim = 2L)
  }
}

#' Centered meridional derivative on a 2D torch tensor (ny x nx)
zc_torch_d_dy <- function(M, dy) {
  ny <- M$size(1L)
  bot <- (M[2L:2L, ] - M[1L:1L, ]) / dy
  top <- (M[ny:ny, ] - M[(ny - 1L):(ny - 1L), ]) / dy
  if (ny >= 3L) {
    mid <- (M[3L:ny, ] - M[1L:(ny - 2L), ]) / (2.0 * dy)
    torch::torch_cat(list(bot, mid, top), dim = 1L)
  } else {
    torch::torch_cat(list(bot, top), dim = 1L)
  }
}

#' Zebiak & Cane (1987) nonlinear subsurface temperature parameterization T_sub(h)
zc_torch_tsub <- function(h_anom, h_bar, params) {
  t_pos <- params$T1_sub * (torch::torch_tanh(params$b1_sub * (h_bar + h_anom)) -
                              torch::torch_tanh(params$b1_sub * h_bar))
  t_neg <- params$T2_sub * (torch::torch_tanh(params$b2_sub * (h_bar - h_anom)) -
                              torch::torch_tanh(params$b2_sub * h_bar))
  torch::torch_where(h_anom >= 0.0, t_pos, t_neg)
}

#' Upwind horizontal advection operator: -(u * dT/dx + v * dT/dy) (torch)
zc_torch_upwind_advect <- function(T_mat, u, v, dx, dy, mask = NULL) {
  ny <- T_mat$size(1L)
  nx <- T_mat$size(2L)
  z_col <- torch::torch_zeros(c(ny, 1L), dtype = T_mat$dtype, device = T_mat$device)
  z_row <- torch::torch_zeros(c(1L, nx), dtype = T_mat$dtype, device = T_mat$device)

  dx_diff <- (T_mat[, 2L:nx] - T_mat[, 1L:(nx - 1L)]) / dx
  if (!is.null(mask)) {
    dx_diff <- dx_diff * (mask[, 2L:nx] * mask[, 1L:(nx - 1L)])
  }
  dT_dx_bwd <- torch::torch_cat(list(z_col, dx_diff), dim = 2L)
  dT_dx_fwd <- torch::torch_cat(list(dx_diff, z_col), dim = 2L)

  dy_diff <- (T_mat[2L:ny, ] - T_mat[1L:(ny - 1L), ]) / dy
  if (!is.null(mask)) {
    dy_diff <- dy_diff * (mask[2L:ny, ] * mask[1L:(ny - 1L), ])
  }
  dT_dy_bwd <- torch::torch_cat(list(z_row, dy_diff), dim = 1L)
  dT_dy_fwd <- torch::torch_cat(list(dy_diff, z_row), dim = 1L)

  adv_x <- torch::torch_where(u >= 0.0, u * dT_dx_bwd, u * dT_dx_fwd)
  adv_y <- torch::torch_where(v >= 0.0, v * dT_dy_bwd, v * dT_dy_fwd)
  -(adv_x + adv_y)
}

#' Five-point Laplacian with zero-flux boundary & coastline conditions (torch)
zc_torch_laplacian <- function(T_mat, dx, dy, mask = NULL) {
  ny <- T_mat$size(1L)
  nx <- T_mat$size(2L)

  if (is.null(mask)) {
    T_w <- torch::torch_cat(list(T_mat[, 1L:1L], T_mat[, 1L:(nx - 1L)]), dim = 2L)
    T_e <- torch::torch_cat(list(T_mat[, 2L:nx], T_mat[, nx:nx]), dim = 2L)
    T_s <- torch::torch_cat(list(T_mat[1L:1L, ], T_mat[1L:(ny - 1L), ]), dim = 1L)
    T_n <- torch::torch_cat(list(T_mat[2L:ny, ], T_mat[ny:ny, ]), dim = 1L)
    return((T_w - 2.0 * T_mat + T_e) / (dx^2) + (T_s - 2.0 * T_mat + T_n) / (dy^2))
  }

  z_col <- torch::torch_zeros(c(ny, 1L), dtype = T_mat$dtype, device = T_mat$device)
  z_row <- torch::torch_zeros(c(1L, nx), dtype = T_mat$dtype, device = T_mat$device)
  fx <- (T_mat[, 2L:nx] - T_mat[, 1L:(nx - 1L)]) * (mask[, 2L:nx] * mask[, 1L:(nx - 1L)])
  fy <- (T_mat[2L:ny, ] - T_mat[1L:(ny - 1L), ]) * (mask[2L:ny, ] * mask[1L:(ny - 1L), ])
  div_x <- (torch::torch_cat(list(fx, z_col), dim = 2L) -
              torch::torch_cat(list(z_col, fx), dim = 2L)) / (dx^2)
  div_y <- (torch::torch_cat(list(fy, z_row), dim = 1L) -
              torch::torch_cat(list(z_row, fy), dim = 1L)) / (dy^2)
  (div_x + div_y) * mask
}

#' Compute full Zebiak & Cane (1987) SST anomaly tendency dT/dt (torch)
zc_torch_sst_tendency <- function(T_anom, h_s, u1_s, v1_s, w1_s,
                                  clim_now, tgrid, params) {
  dx     <- tgrid$dx_s_m
  dy     <- tgrid$dy_s_m
  mask_s <- tgrid$mask_sst

  # 1. Advection of climatological SST by anomalous currents
  dTbar_dx <- zc_torch_d_dx(clim_now$T_bar_s, dx)
  dTbar_dy <- zc_torch_d_dy(clim_now$T_bar_s, dy)
  adv_mean <- -(u1_s * dTbar_dx + v1_s * dTbar_dy)

  # 2. Advection of anomalous SST by total currents
  u1_tot  <- clim_now$u1_bar_s + u1_s
  v1_tot  <- clim_now$v1_bar_s + v1_s
  adv_tot <- zc_torch_upwind_advect(T_anom, u1_tot, v1_tot, dx, dy, mask = mask_s)

  # 3. Upwelling (Ekman) feedback
  M_wbar   <- torch::torch_clamp(clim_now$w1_bar_s, min = 0.0)
  M_wtot   <- torch::torch_clamp(clim_now$w1_bar_s + w1_s, min = 0.0)
  upw_mean <- -(M_wtot - M_wbar) * clim_now$T_z_bar_s

  # 4. Thermocline / entrainment feedback
  T_sub    <- zc_torch_tsub(h_s, clim_now$h_bar_s, params)
  upw_anom <- -M_wtot * (params$gamma_ent * (T_anom - T_sub) / params$H1)

  # 5. Surface thermal damping
  damp <- -params$alpha_s * T_anom

  # 6. Weak horizontal eddy diffusion
  tend <- adv_mean + adv_tot + upw_mean + upw_anom + damp
  if (params$kappa_h > 0.0) {
    tend <- tend + params$kappa_h * zc_torch_laplacian(T_anom, dx, dy, mask = mask_s)
  }
  if (!is.null(mask_s)) tend <- tend * mask_s
  tend
}

#' Advance the SST anomaly tensor by one coupled step dt using CFL-safe RK2 substeps (torch)
zc_torch_step_sst <- function(T_anom, h_s, u1_s, v1_s, w1_s,
                              clim_now, tgrid, params, n_sub_min = 4L) {
  # Determine CFL-safe substep count (detached scalar check so autograd stays clean)
  u_max <- as.numeric((clim_now$u1_bar_s + u1_s)$detach()$abs()$max()$to(device = "cpu"))
  v_max <- as.numeric((clim_now$v1_bar_s + v1_s)$detach()$abs()$max()$to(device = "cpu"))
  w_max <- as.numeric(torch::torch_clamp((clim_now$w1_bar_s + w1_s)$detach(), min = 0.0)$max()$to(device = "cpu"))
  rate_max <- u_max / tgrid$dx_s_m + v_max / tgrid$dy_s_m +
    params$gamma_ent * w_max / params$H1 +
    2.0 * params$kappa_h * (1.0 / tgrid$dx_s_m^2 + 1.0 / tgrid$dy_s_m^2) +
    params$alpha_s
  n_sub  <- max(as.integer(n_sub_min), as.integer(ceiling(rate_max * params$dt / 0.4)))
  dt_sub <- params$dt / n_sub

  T_cur  <- T_anom
  mask_s <- tgrid$mask_sst
  if (!is.null(mask_s)) T_cur <- T_cur * mask_s

  # Meridional sponge at outermost +/-28 and +/-26 deg boundaries
  ny <- tgrid$ny_s
  sp_r <- rep(0.0, ny)
  sp_r[c(1L, ny)]      <- 1.0 / (15.0 * params$sec_day)
  sp_r[c(2L, ny - 1L)] <- 1.0 / (45.0 * params$sec_day)
  sponge <- zc_to_tensor(matrix(sp_r, ncol = 1L), tgrid$device, tgrid$dtype)

  for (s in seq_len(n_sub)) {
    k1 <- zc_torch_sst_tendency(T_cur, h_s, u1_s, v1_s, w1_s, clim_now, tgrid, params) -
      T_cur * sponge
    if (!is.null(mask_s)) k1 <- k1 * mask_s
    T_pred <- T_cur + dt_sub * k1
    k2 <- zc_torch_sst_tendency(T_pred, h_s, u1_s, v1_s, w1_s, clim_now, tgrid, params) -
      T_pred * sponge
    if (!is.null(mask_s)) k2 <- k2 * mask_s
    T_cur <- T_cur + 0.5 * dt_sub * (k1 + k2)
  }

  T_cur
}
