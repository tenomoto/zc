# ==============================================================================
# Zebiak & Cane (1987) Coupled Ocean-Atmosphere Model (torch for R Backend)
# Gill (1980) + Zebiak (1986) Steady Tropical Atmosphere Module
# ==============================================================================

#' Precompute real-valued batched torch operators for the Gill (1980) atmosphere
#'
#' Reuses zc_init_atmosphere() to build the exact staggered meridional operators,
#' packs their real and imaginary parts into batched (nhalf, ny_a, ny_a) tensors,
#' and precomputes real DFT/IDFT basis matrices so the entire Gill solve runs
#' with zero R loops, full CPU/CUDA/MPS compatibility, and end-to-end autograd.
#'
#' @param params Parameter list from zc_parameters().
#' @param grid Grid list from zc_grid().
#' @param device Target torch_device.
#' @param dtype Target torch_dtype.
#' @return Precomputed torch atmosphere solver object.
zc_torch_init_atmosphere <- function(params, grid, device, dtype) {
  base_atm <- zc_init_atmosphere(params, grid)
  nx    <- base_atm$nx
  ny    <- base_atm$ny
  nhalf <- base_atm$nhalf

  pack_ops <- function(op_list) {
    re <- array(0.0, dim = c(nhalf, ny, ny))
    im <- array(0.0, dim = c(nhalf, ny, ny))
    for (k in seq_len(nhalf)) {
      re[k, , ] <- Re(op_list[[k]])
      im[k, , ] <- Im(op_list[[k]])
    }
    list(
      re = zc_to_tensor(re, device, dtype),
      im = zc_to_tensor(im, device, dtype)
    )
  }

  # Real-valued one-sided DFT / IDFT matrices (nx x nhalf and nhalf x nx)
  j_idx <- 0:(nx - 1L)
  m_idx <- 0:(nhalf - 1L)
  ang   <- outer(j_idx, m_idx, function(j, m) 2.0 * pi * m * j / nx) # nx x nhalf

  # Forward DFT: Q_hat_re = Q %*% F_cos, Q_hat_im = Q %*% F_sin
  F_cos <- cos(ang)
  F_sin <- -sin(ang)

  # Inverse DFT weights: 1/nx for DC (m=0) and Nyquist (m=nx/2), 2/nx for interior modes
  w_inv <- rep(2.0 / nx, nhalf)
  w_inv[1L] <- 1.0 / nx
  if (nx %% 2L == 0L) w_inv[nhalf] <- 1.0 / nx

  # Inverse DFT: u = U_hat_re %*% I_cos + U_hat_im %*% I_sin
  # Since Re((a + i b) * (cos + i sin)) = a * cos - b * sin
  I_cos <- t(sweep(cos(ang), 2L, w_inv, "*"))   # nhalf x nx
  I_sin <- t(sweep(-sin(ang), 2L, w_inv, "*"))  # nhalf x nx

  list(
    nx     = nx,
    ny     = ny,
    nhalf  = nhalf,
    P_op   = pack_ops(base_atm$P_op),
    U_op   = pack_ops(base_atm$U_op),
    V_op   = pack_ops(base_atm$V_op),
    C_op   = pack_ops(base_atm$C_op),
    F_cos  = zc_to_tensor(F_cos, device, dtype),
    F_sin  = zc_to_tensor(F_sin, device, dtype),
    I_cos  = zc_to_tensor(I_cos, device, dtype),
    I_sin  = zc_to_tensor(I_sin, device, dtype),
    device = device,
    dtype  = dtype
  )
}

#' Solve the Gill (1980) atmosphere on a torch tensor Q (ny_a x nx_a)
#'
#' Fully vectorized across all wavenumbers using batched matrix multiplication
#' (`torch_bmm`), preserving exact machine-precision parity with zc_solve_gill().
zc_torch_solve_gill <- function(Q, atm_solver) {
  # 1. Row-wise forward one-sided DFT: (ny x nx) %*% (nx x nhalf) -> (ny x nhalf)
  Q_re <- torch::torch_matmul(Q, atm_solver$F_cos)
  Q_im <- torch::torch_matmul(Q, atm_solver$F_sin)

  # Reshape to batched column vectors: (nhalf, ny, 1)
  q_re_b <- Q_re$transpose(1L, 2L)$unsqueeze(3L)
  q_im_b <- Q_im$transpose(1L, 2L)$unsqueeze(3L)

  apply_and_ifft <- function(op) {
    # (nhalf, ny, ny) bmm (nhalf, ny, 1) -> (nhalf, ny, 1) -> (ny, nhalf)
    h_re <- (torch::torch_bmm(op$re, q_re_b) - torch::torch_bmm(op$im, q_im_b))$squeeze(3L)$transpose(1L, 2L)
    h_im <- (torch::torch_bmm(op$re, q_im_b) + torch::torch_bmm(op$im, q_re_b))$squeeze(3L)$transpose(1L, 2L)
    torch::torch_matmul(h_re, atm_solver$I_cos) + torch::torch_matmul(h_im, atm_solver$I_sin)
  }

  list(
    u    = apply_and_ifft(atm_solver$U_op),
    v    = apply_and_ifft(atm_solver$V_op),
    p    = apply_and_ifft(atm_solver$P_op),
    conv = apply_and_ifft(atm_solver$C_op)
  )
}

#' Compute steady atmospheric wind & wind-stress anomalies from SST anomaly (torch)
zc_torch_step_atmosphere <- function(T_anom, T_bar_s, u_a_bar, v_a_bar, c_bar,
                                     atm_solver, tgrid, params,
                                     T_anom_a = NULL, T_bar_a = NULL) {
  # 1. Local SST heating on SST grid (or directly on global atmosphere grid)
  if (!is.null(T_anom_a)) {
    Tb_a <- if (!is.null(T_bar_a)) T_bar_a else {
      torch::torch_matmul(tgrid$W_y_s2a, torch::torch_matmul(T_bar_s, tgrid$W_x_s2a_T))
    }
    Q_s <- params$alpha_q * T_anom_a *
      torch::torch_exp((Tb_a - params$t_ref_q) / params$t_scale_q)
  } else {
    Q_s_s <- params$alpha_q * T_anom *
      torch::torch_exp((T_bar_s - params$t_ref_q) / params$t_scale_q)
    if (!is.null(tgrid$mask_sst)) {
      Q_s_s <- Q_s_s * tgrid$mask_sst
    }
    # Pure differentiable matmul: (ny_a x ny_s) @ (ny_s x nx_s) @ (nx_s x nx_a)
    Q_s <- torch::torch_matmul(tgrid$W_y_s2a, torch::torch_matmul(Q_s_s, tgrid$W_x_s2a_T))
  }

  # 2. Iterative Gill solve with Zebiak (1986) moisture-convergence feedback
  sol   <- zc_torch_solve_gill(Q_s, atm_solver)
  Q_tot <- Q_s

  if (params$conv_iters > 0L && params$beta_conv > 0.0) {
    M_cbar <- torch::torch_clamp(c_bar, min = 0.0)
    Q_1    <- torch::torch_zeros_like(Q_s)
    for (iter in seq_len(params$conv_iters)) {
      Q_1_new <- params$beta_conv * (torch::torch_clamp(c_bar + sol$conv, min = 0.0) - M_cbar)
      Q_1     <- (1.0 - params$conv_relax) * Q_1 + params$conv_relax * Q_1_new
      Q_tot   <- Q_s + Q_1
      sol     <- zc_torch_solve_gill(Q_tot, atm_solver)
    }
  }

  u_a <- sol$u
  v_a <- sol$v

  # 3. Nonlinear bulk wind stress anomaly on atmospheric grid (autograd-safe sqrt)
  eps_spd <- 1e-30
  spd_bar <- torch::torch_sqrt(u_a_bar * u_a_bar + v_a_bar * v_a_bar + eps_spd)
  u_tot   <- u_a_bar + u_a
  v_tot   <- v_a_bar + v_a
  spd_tot <- torch::torch_sqrt(u_tot * u_tot + v_tot * v_tot + eps_spd)

  coef_tau <- params$coupling_mu * params$rho_a * params$c_drag
  tau_x_a  <- coef_tau * (spd_tot * u_tot - spd_bar * u_a_bar)
  tau_y_a  <- coef_tau * (spd_tot * v_tot - spd_bar * v_a_bar)

  # 4. Interpolate wind stress anomaly onto ocean dynamics grid (ny_o x nx_o)
  tau_x_o <- torch::torch_matmul(torch::torch_matmul(tgrid$W_y_a2o, tau_x_a), tgrid$W_x_a2o_T)
  tau_y_o <- torch::torch_matmul(torch::torch_matmul(tgrid$W_y_a2o, tau_y_a), tgrid$W_x_a2o_T)

  list(
    u_a     = u_a,
    v_a     = v_a,
    p_a     = sol$p,
    conv    = sol$conv,
    Q       = Q_tot,
    tau_x_a = tau_x_a,
    tau_y_a = tau_y_a,
    tau_x_o = tau_x_o,
    tau_y_o = tau_y_o
  )
}
