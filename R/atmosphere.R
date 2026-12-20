# ==============================================================================
# Zebiak & Cane (1987) Coupled Ocean-Atmosphere Model
# Gill (1980) + Zebiak (1986) Steady Tropical Atmosphere Module (Base R)
# ==============================================================================

#' Precompute exact Fourier-staggered linear operators for the Gill (1980) atmosphere
#'
#' Solves the steady-state linear shallow-water equations on an equatorial beta-plane:
#'   eps_a * u - beta * y * v = -dp/dx
#'   eps_a * v + beta * y * u = -dp/dy
#'   eps_a * p + c_a^2 * (du/dx + dv/dy) = -Q
#' on a zonally periodic global belt (0..360 deg) with v = 0 at +/- lat_a_max.
#'
#' For each zonal wavenumber k_m (m = 0..nx_a/2), v is eliminated algebraically on
#' the staggered meridional half-grid to form a strictly diagonally dominant
#' tridiagonal system for p, which is inverted once at initialization.
#'
#' @param params Parameter list from zc_parameters().
#' @param grid Grid list from zc_grid().
#' @return Precomputed atmosphere solver object.
zc_init_atmosphere <- function(params, grid) {
  nx <- grid$nx_a
  ny <- grid$ny_a
  dy <- grid$dy_a_m
  y  <- grid$y_a
  y_half <- 0.5 * (y[-ny] + y[-1L])

  eps   <- params$eps_a
  beta  <- params$beta
  c2    <- params$c_a^2
  L_glb <- grid$L_glob

  nhalf <- nx %/% 2L + 1L  # indices 1 .. nx/2 + 1 correspond to m = 0 .. nx/2
  U_op <- vector("list", nhalf)
  V_op <- vector("list", nhalf)
  P_op <- vector("list", nhalf)
  C_op <- vector("list", nhalf)

  D_half <- eps + (beta * y_half)^2 / eps  # strictly positive (ny - 1)

  # Build matrix mapping p (ny) -> v_half (ny - 1), and v_half -> v_full (ny)
  I_ny <- diag(ny)

  for (idx in seq_len(nhalf)) {
    m <- idx - 1L
    # Zero out the unresolvable 2*dx Nyquist mode (m == nx/2): setting k = 0 here
    # would drop the k^2/eps damping term and spuriously amplify 2*dx checkerboard
    # waves by ~80x across the global tropical belt.
    if (m == nx %/% 2L) {
      Z_ny <- matrix(0.0 + 0.0i, nrow = ny, ncol = ny)
      P_op[[idx]] <- Z_ny
      U_op[[idx]] <- Z_ny
      V_op[[idx]] <- Z_ny
      C_op[[idx]] <- Z_ny
      next
    }
    k <- 2.0 * pi * m / L_glb
    ik <- complex(real = 0.0, imaginary = k)

    # M_vp: (ny - 1) x ny matrix such that v_half = M_vp %*% p
    M_vp <- matrix(0.0 + 0.0i, nrow = ny - 1L, ncol = ny)
    C_half <- ik * beta * y_half / (2.0 * eps)
    inv_dy <- 1.0 / dy
    for (j in seq_len(ny - 1L)) {
      M_vp[j, j]      <- (inv_dy + C_half[j]) / D_half[j]
      M_vp[j, j + 1L] <- -(inv_dy - C_half[j]) / D_half[j]
    }

    # Continuity matrix A such that A %*% p = -Q / c_a^2
    # At row j: (1/dy + ik*beta*y_j/(2*eps)) * v_{j+1/2}
    #         - (1/dy - ik*beta*y_j/(2*eps)) * v_{j-1/2}
    #         + (eps/c^2 + k^2/eps) * p_j = -Q_j / c^2
    M_div_v <- matrix(0.0 + 0.0i, nrow = ny, ncol = ny - 1L)
    C_full  <- ik * beta * y / (2.0 * eps)
    for (j in seq_len(ny)) {
      if (j < ny) {
        M_div_v[j, j] <- inv_dy + C_full[j]
      }
      if (j > 1L) {
        M_div_v[j, j - 1L] <- -(inv_dy - C_full[j])
      }
    }

    A <- M_div_v %*% M_vp + (eps / c2 + (k^2) / eps) * I_ny

    # Solve A %*% P_op = -(1 / c^2) * I_ny
    P_k <- solve(A, -(1.0 / c2) * I_ny)
    Vh_k <- M_vp %*% P_k

    # Interpolate v_half to full y_j points (v = 0 at boundaries)
    V_k <- matrix(0.0 + 0.0i, nrow = ny, ncol = ny)
    V_k[1L, ] <- 0.5 * Vh_k[1L, ]
    V_k[ny, ] <- 0.5 * Vh_k[ny - 1L, ]
    if (ny > 2L) {
      V_k[2L:(ny - 1L), ] <- 0.5 * (Vh_k[1L:(ny - 2L), ] + Vh_k[2L:(ny - 1L), ])
    }

    # u_k = (beta * y * v_k - i * k * p_k) / eps
    U_k <- (sweep(V_k, 1L, beta * y, "*") - ik * P_k) / eps

    # Convergence c_k = -(i * k * u_k + dv/dy) = (Q_k + eps * p_k) / c^2
    C_k <- (I_ny + eps * P_k) / c2

    P_op[[idx]] <- P_k
    U_op[[idx]] <- U_k
    V_op[[idx]] <- V_k
    C_op[[idx]] <- C_k
  }

  list(
    nx = nx,
    ny = ny,
    nhalf = nhalf,
    P_op = P_op,
    U_op = U_op,
    V_op = V_op,
    C_op = C_op
  )
}

#' Solve the Gill (1980) atmosphere for a given 2D heating anomaly Q(y, x)
#'
#' @param Q Numeric matrix (ny_a x nx_a) of atmospheric heating anomaly (m^2 s^-3).
#' @param atm_solver Precomputed solver from zc_init_atmosphere().
#' @return List with matrices u, v, p, conv (all ny_a x nx_a).
zc_solve_gill <- function(Q, atm_solver) {
  nx    <- atm_solver$nx
  ny    <- atm_solver$ny
  nhalf <- atm_solver$nhalf

  # Row-wise zonal FFT (each latitude row transformed along longitude)
  Q_hat <- t(mvfft(t(Q)))

  U_hat <- matrix(0.0 + 0.0i, nrow = ny, ncol = nx)
  V_hat <- matrix(0.0 + 0.0i, nrow = ny, ncol = nx)
  P_hat <- matrix(0.0 + 0.0i, nrow = ny, ncol = nx)
  C_hat <- matrix(0.0 + 0.0i, nrow = ny, ncol = nx)

  for (idx in seq_len(nhalf)) {
    q_col <- Q_hat[, idx]
    u_col <- atm_solver$U_op[[idx]] %*% q_col
    v_col <- atm_solver$V_op[[idx]] %*% q_col
    p_col <- atm_solver$P_op[[idx]] %*% q_col
    c_col <- atm_solver$C_op[[idx]] %*% q_col

    U_hat[, idx] <- u_col
    V_hat[, idx] <- v_col
    P_hat[, idx] <- p_col
    C_hat[, idx] <- c_col

    # Fill conjugate symmetric negative wavenumbers
    if (idx > 1L && idx < nhalf) {
      mirror <- nx - idx + 2L
      U_hat[, mirror] <- Conj(u_col)
      V_hat[, mirror] <- Conj(v_col)
      P_hat[, mirror] <- Conj(p_col)
      C_hat[, mirror] <- Conj(c_col)
    }
  }

  # Inverse row-wise FFT
  inv_n <- 1.0 / nx
  u    <- Re(t(mvfft(t(U_hat), inverse = TRUE))) * inv_n
  v    <- Re(t(mvfft(t(V_hat), inverse = TRUE))) * inv_n
  p    <- Re(t(mvfft(t(P_hat), inverse = TRUE))) * inv_n
  conv <- Re(t(mvfft(t(C_hat), inverse = TRUE))) * inv_n

  list(u = u, v = v, p = p, conv = conv)
}

#' Compute steady atmospheric wind & wind-stress anomalies from SST anomaly
#'
#' Implements Zebiak & Cane (1987) / Zebiak (1986) heating with iterative
#' moisture-convergence feedback:
#'   Q_s = alpha_q * T * exp((T_bar - 30) / 16.7)
#'   Q_1^(n) = beta_conv * [ M(c_bar + c^(n-1)) - M(c_bar) ]
#' followed by nonlinear bulk wind stress around climatological mean winds.
#'
#' @param T_anom SST anomaly matrix on SST grid (ny_s x nx_s), deg C.
#' @param T_bar_s Climatological SST on SST grid (ny_s x nx_s), deg C.
#' @param u_a_bar Climatological surface zonal wind on atmosphere grid (ny_a x nx_a), m/s.
#' @param v_a_bar Climatological surface meridional wind on atmosphere grid (ny_a x nx_a), m/s.
#' @param c_bar Climatological surface convergence on atmosphere grid (ny_a x nx_a), s^-1.
#' @param atm_solver Solver from zc_init_atmosphere().
#' @param grid Grid object from zc_grid().
#' @param params Parameter list from zc_parameters().
#' @return List with atmospheric winds (u_a, v_a, conv, Q on atm grid) and
#'         ocean-grid wind stress anomalies (tau_x_o, tau_y_o on ny_o x nx_o).
zc_step_atmosphere <- function(T_anom, T_bar_s, u_a_bar, v_a_bar, c_bar,
                               atm_solver, grid, params,
                               T_anom_a = NULL, T_bar_a = NULL) {
  # 1. Local SST heating on SST grid (or directly on global atmosphere grid)
  if (!is.null(T_anom_a)) {
    Tb_a <- if (!is.null(T_bar_a)) T_bar_a else {
      tmp <- matrix(26.0, nrow = grid$ny_a, ncol = grid$nx_a)
      tmp[grid$idx_y_s_in_a, ] <- T_bar_s %*% t(grid$W_x_s2a)
      tmp
    }
    Q_s <- params$alpha_q * T_anom_a *
      exp((Tb_a - params$t_ref_q) / params$t_scale_q)
    Q_s[!is.finite(Q_s)] <- 0.0
  } else {
    Q_s_s <- params$alpha_q * T_anom *
      exp((T_bar_s - params$t_ref_q) / params$t_scale_q)
    if (!is.null(grid$mask_sst)) {
      Q_s_s[grid$mask_sst < 0.5] <- 0.0
    }
    Q_s_s[!is.finite(Q_s_s)] <- 0.0

    Q_s <- matrix(0.0, nrow = grid$ny_a, ncol = grid$nx_a)
    # Zonal interpolation: (ny_s x nx_s) %*% t(nx_a x nx_s) -> (ny_s x nx_a)
    Q_s[grid$idx_y_s_in_a, ] <- Q_s_s %*% t(grid$W_x_s2a)
  }

  # 2. Iterative Gill solve with Zebiak (1986) convergence feedback
  sol <- zc_solve_gill(Q_s, atm_solver)
  Q_tot <- Q_s

  if (params$conv_iters > 0L && params$beta_conv > 0.0) {
    M_cbar <- pmax(c_bar, 0.0)
    Q_1 <- matrix(0.0, nrow = grid$ny_a, ncol = grid$nx_a)
    for (iter in seq_len(params$conv_iters)) {
      Q_1_new <- params$beta_conv * (pmax(c_bar + sol$conv, 0.0) - M_cbar)
      Q_1 <- (1.0 - params$conv_relax) * Q_1 + params$conv_relax * Q_1_new
      Q_tot <- Q_s + Q_1
      sol <- zc_solve_gill(Q_tot, atm_solver)
    }
  }

  u_a <- sol$u
  v_a <- sol$v

  # 3. Nonlinear bulk wind stress anomaly on atmospheric grid
  #    tau' = mu * rho_a * C_D * (|U_bar + u'| (U_bar + u') - |U_bar| U_bar)
  spd_bar <- sqrt(u_a_bar^2 + v_a_bar^2)
  u_tot   <- u_a_bar + u_a
  v_tot   <- v_a_bar + v_a
  spd_tot <- sqrt(u_tot^2 + v_tot^2)

  coef_tau <- params$coupling_mu * params$rho_a * params$c_drag
  tau_x_a  <- coef_tau * (spd_tot * u_tot - spd_bar * u_a_bar)
  tau_y_a  <- coef_tau * (spd_tot * v_tot - spd_bar * v_a_bar)

  # 4. Interpolate wind stress anomaly onto ocean dynamics grid (ny_o x nx_o)
  #    (ny_o x ny_a) %*% (ny_a x nx_a) %*% t(nx_o x nx_a)
  tau_x_o <- (grid$W_y_a2o %*% tau_x_a) %*% t(grid$W_x_a2o)
  tau_y_o <- (grid$W_y_a2o %*% tau_y_a) %*% t(grid$W_x_a2o)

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
