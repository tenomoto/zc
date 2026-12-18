# ==============================================================================
# Zebiak & Cane (1987) Coupled Ocean-Atmosphere Model (torch for R Backend)
# 1.5-Layer Reduced-Gravity Arakawa C-Grid Ocean + Surface Ekman Layer
# ==============================================================================

#' Five-point Laplacian on a 2D torch tensor with free-slip / zero-normal BCs
zc_torch_laplacian_cgrid <- function(M, inv_dx2, inv_dy2, zero_ew = FALSE, zero_ns = FALSE) {
  ny <- M$size(1L)
  nx <- M$size(2L)

  if (zero_ew) {
    z_col <- torch::torch_zeros(c(ny, 1L), dtype = M$dtype, device = M$device)
    M_w <- torch::torch_cat(list(z_col, M[, 1L:(nx - 1L), drop = FALSE]), dim = 2L)
    M_e <- torch::torch_cat(list(M[, 2L:nx, drop = FALSE], z_col), dim = 2L)
  } else {
    M_w <- torch::torch_cat(list(M[, 1L:1L, drop = FALSE], M[, 1L:(nx - 1L), drop = FALSE]), dim = 2L)
    M_e <- torch::torch_cat(list(M[, 2L:nx, drop = FALSE], M[, nx:nx, drop = FALSE]), dim = 2L)
  }

  if (zero_ns) {
    z_row <- torch::torch_zeros(c(1L, nx), dtype = M$dtype, device = M$device)
    M_s <- torch::torch_cat(list(z_row, M[1L:(ny - 1L), , drop = FALSE]), dim = 1L)
    M_n <- torch::torch_cat(list(M[2L:ny, , drop = FALSE], z_row), dim = 1L)
  } else {
    M_s <- torch::torch_cat(list(M[1L:1L, , drop = FALSE], M[1L:(ny - 1L), , drop = FALSE]), dim = 1L)
    M_n <- torch::torch_cat(list(M[2L:ny, , drop = FALSE], M[ny:ny, , drop = FALSE]), dim = 1L)
  }

  (M_w - 2.0 * M + M_e) * inv_dx2 + (M_s - 2.0 * M + M_n) * inv_dy2
}

#' Initialize the torch C-grid ocean solver constants and zero state tensors
zc_torch_init_ocean <- function(params, grid, device, dtype) {
  base_oc <- zc_init_ocean(params, grid)
  sv <- base_oc$solver
  ny <- sv$ny
  nx <- sv$nx

  col_vec <- function(v) zc_to_tensor(matrix(v, ncol = 1L), device, dtype)

  solver <- list(
    nx      = nx,
    ny      = ny,
    dt      = sv$dt,
    inv_dx  = sv$inv_dx,
    inv_dy  = sv$inv_dy,
    inv_dx2 = sv$inv_dx2,
    inv_dy2 = sv$inv_dy2,
    f_h     = col_vec(sv$f_h),
    f_v     = col_vec(sv$f_v),
    damp_h  = col_vec(sv$damp_h),
    damp_u  = col_vec(sv$damp_u),
    damp_v  = col_vec(sv$damp_v),
    ek_rs_u = col_vec(sv$ek_rs_u),
    ek_f_u  = col_vec(sv$ek_f_u),
    ek_rs_v = col_vec(sv$ek_rs_v),
    ek_f_v  = col_vec(sv$ek_f_v),
    inv_rH  = sv$inv_rH,
    inv_rH1 = sv$inv_rH1,
    h_frac  = sv$h_frac,
    device  = device,
    dtype   = dtype
  )

  zeros <- function(nr, nc) torch::torch_zeros(c(nr, nc), dtype = dtype, device = device)

  state <- list(
    h_o  = zeros(ny, nx),
    u_c  = zeros(ny, nx - 1L),
    v_c  = zeros(ny - 1L, nx),
    u_o  = zeros(ny, nx),
    v_o  = zeros(ny, nx),
    u1_o = zeros(ny, nx),
    v1_o = zeros(ny, nx),
    w1_o = zeros(ny, nx),
    h_s  = zeros(grid$ny_s, grid$nx_s),
    u1_s = zeros(grid$ny_s, grid$nx_s),
    v1_s = zeros(grid$ny_s, grid$nx_s),
    w1_s = zeros(grid$ny_s, grid$nx_s)
  )

  list(solver = solver, state = state)
}

#' Advance the 1.5-layer ocean dynamics + surface Ekman layer by one coupled step (torch)
zc_torch_step_ocean <- function(state, tau_x_o, tau_y_o, solver, tgrid, params) {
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
  taux_u <- 0.5 * (tau_x_o[, 1L:(nx - 1L)] + tau_x_o[, 2L:nx])
  tauy_u <- 0.5 * (tau_y_o[, 1L:(nx - 1L)] + tau_y_o[, 2L:nx])
  taux_v <- 0.5 * (tau_x_o[1L:(ny - 1L), ] + tau_x_o[2L:ny, ])
  tauy_v <- 0.5 * (tau_y_o[1L:(ny - 1L), ] + tau_y_o[2L:ny, ])

  Fx_u <- taux_u * solver$inv_rH
  Fy_v <- tauy_v * solver$inv_rH

  h <- state$h_o
  u <- state$u_c
  v <- state$v_c

  n_sub <- as.integer(params$ocean_substeps)
  visc_stride <- max(1L, min(4L, n_sub))
  dt_visc <- dt * visc_stride

  use_mask <- !is.null(tgrid$mask_p)
  mask_p <- tgrid$mask_p
  mask_u <- tgrid$mask_u
  mask_v <- tgrid$mask_v

  for (sub in seq_len(n_sub)) {
    # 1. Continuity: update thermocline depth anomaly h^{n+1}
    div_u <- torch::torch_cat(list(
      u[, 1L:1L],
      u[, 2L:(nx - 1L)] - u[, 1L:(nx - 2L)],
      -u[, (nx - 1L):(nx - 1L)]
    ), dim = 2L) * inv_dx
    div_v <- torch::torch_cat(list(
      v[1L:1L, ],
      v[2L:(ny - 1L), ] - v[1L:(ny - 2L), ],
      -v[(ny - 1L):(ny - 1L), ]
    ), dim = 1L) * inv_dy
    h <- (h - dt * H * (div_u + div_v)) * damp_h
    if (use_mask) h <- h * mask_p

    # 2. Zonal momentum: forward-backward gravity wave + Coriolis using v^n
    v_at_h <- torch::torch_cat(list(
      0.5 * v[1L:1L, ],
      0.5 * (v[2L:(ny - 1L), ] + v[1L:(ny - 2L), ]),
      0.5 * v[(ny - 1L):(ny - 1L), ]
    ), dim = 1L)
    v_at_u <- 0.5 * (v_at_h[, 1L:(nx - 1L)] + v_at_h[, 2L:nx])
    dh_dx  <- (h[, 2L:nx] - h[, 1L:(nx - 1L)]) * inv_dx
    u <- (u + dt * (f_h * v_at_u - g_p * dh_dx + Fx_u)) * damp_u
    if (use_mask) u <- u * mask_u

    # 3. Meridional momentum: symplectic Coriolis using updated u^{n+1}
    u_at_h <- torch::torch_cat(list(
      0.5 * u[, 1L:1L],
      0.5 * (u[, 2L:(nx - 1L)] + u[, 1L:(nx - 2L)]),
      0.5 * u[, (nx - 1L):(nx - 1L)]
    ), dim = 2L)
    u_at_v <- 0.5 * (u_at_h[1L:(ny - 1L), ] + u_at_h[2L:ny, ])
    dh_dy  <- (h[2L:ny, ] - h[1L:(ny - 1L), ]) * inv_dy
    v <- (v + dt * (-f_v * u_at_v - g_p * dh_dy + Fy_v)) * damp_v
    if (use_mask) v <- v * mask_v

    # 4. Operator-split lateral eddy viscosity
    if (A_h > 0.0 && (sub %% visc_stride == 0L)) {
      u <- u + (dt_visc * A_h) * zc_torch_laplacian_cgrid(u, inv_dx2, inv_dy2, zero_ew = TRUE, zero_ns = FALSE)
      v <- v + (dt_visc * A_h) * zc_torch_laplacian_cgrid(v, inv_dx2, inv_dy2, zero_ew = FALSE, zero_ns = TRUE)
      if (use_mask) {
        u <- u * mask_u
        v <- v * mask_v
      }
    }
  }

  # 2. Surface Ekman shear layer on C-grid faces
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

  u1_c <- u + solver$h_frac * u_s_c
  v1_c <- v + solver$h_frac * v_s_c

  # 3. Exact conservative mixed-layer upwelling anomaly w1 = H1 * div(u1)
  div_u1 <- torch::torch_cat(list(
    u1_c[, 1L:1L],
    u1_c[, 2L:(nx - 1L)] - u1_c[, 1L:(nx - 2L)],
    -u1_c[, (nx - 1L):(nx - 1L)]
  ), dim = 2L) * inv_dx
  div_v1 <- torch::torch_cat(list(
    v1_c[1L:1L, ],
    v1_c[2L:(ny - 1L), ] - v1_c[1L:(ny - 2L), ],
    -v1_c[(ny - 1L):(ny - 1L), ]
  ), dim = 1L) * inv_dy
  w1_o <- params$H1 * (div_u1 + div_v1)
  if (use_mask) w1_o <- w1_o * mask_p

  # 4. Interpolate face velocities to h-grid centers
  avg_x <- function(U) {
    torch::torch_cat(list(
      0.5 * U[, 1L:1L],
      0.5 * (U[, 2L:(nx - 1L)] + U[, 1L:(nx - 2L)]),
      0.5 * U[, (nx - 1L):(nx - 1L)]
    ), dim = 2L)
  }
  avg_y <- function(V) {
    torch::torch_cat(list(
      0.5 * V[1L:1L, ],
      0.5 * (V[2L:(ny - 1L), ] + V[1L:(ny - 2L), ]),
      0.5 * V[(ny - 1L):(ny - 1L), ]
    ), dim = 1L)
  }

  u_o  <- avg_x(u)
  v_o  <- avg_y(v)
  u1_o <- avg_x(u1_c)
  v1_o <- avg_y(v1_c)

  # 5. Extract exact subset on SST grid
  iy <- tgrid$idx_y_s_in_o_t
  list(
    h_o  = h,
    u_c  = u,
    v_c  = v,
    u_o  = u_o,
    v_o  = v_o,
    u1_o = u1_o,
    v1_o = v1_o,
    w1_o = w1_o,
    h_s  = h$index_select(1L, iy),
    u1_s = u1_o$index_select(1L, iy),
    v1_s = v1_o$index_select(1L, iy),
    w1_s = w1_o$index_select(1L, iy)
  )
}
