# ==============================================================================
# Zebiak & Cane (1987) Coupled Ocean-Atmosphere Model
# Grids and Ocean-Atmosphere Interpolation Operators (Base R)
# ==============================================================================

#' Build 1D linear interpolation matrix W such that y_dst = W %*% y_src
#'
#' @param x_src Source coordinate vector (strictly increasing).
#' @param x_dst Destination coordinate vector.
#' @param periodic Logical; if TRUE, wrap x_src periodically on [0, period).
#' @param period Domain period when periodic = TRUE (default 360).
#' @param zero_outside Logical; if TRUE and not periodic, out-of-range targets get 0.
#' @return Matrix of dimension length(x_dst) x length(x_src).
zc_interp_matrix_1d <- function(x_src, x_dst, periodic = FALSE,
                                period = 360.0, zero_outside = TRUE) {
  ns <- length(x_src)
  nd <- length(x_dst)
  W <- matrix(0.0, nrow = nd, ncol = ns)

  if (periodic) {
    x_ext <- c(x_src, x_src[1L] + period)
    for (j in seq_len(nd)) {
      xd <- x_dst[j] %% period
      if (xd < x_src[1L]) xd <- xd + period
      idx <- findInterval(xd, x_ext)
      idx <- max(1L, min(ns, idx))
      i1 <- idx
      i2 <- if (idx == ns) 1L else idx + 1L
      dx <- x_ext[idx + 1L] - x_ext[idx]
      w2 <- (xd - x_ext[idx]) / dx
      W[j, i1] <- 1.0 - w2
      W[j, i2] <- w2
    }
  } else {
    xmin <- x_src[1L]
    xmax <- x_src[ns]
    for (j in seq_len(nd)) {
      xd <- x_dst[j]
      if (xd < xmin || xd > xmax) {
        if (!zero_outside) {
          W[j, if (xd < xmin) 1L else ns] <- 1.0
        }
        next
      }
      if (xd == xmax) {
        W[j, ns] <- 1.0
      } else {
        i1 <- findInterval(xd, x_src)
        i1 <- max(1L, min(ns - 1L, i1))
        i2 <- i1 + 1L
        w2 <- (xd - x_src[i1]) / (x_src[i2] - x_src[i1])
        W[j, i1] <- 1.0 - w2
        W[j, i2] <- w2
      }
    }
  }
  W
}

#' Build conservative 1D cell-overlap remapping matrix W (y_dst = W %*% y_src)
#'
#' Maps from a finer uniform grid (x_src) to a coarser uniform grid (x_dst) by
#' integrating the exact overlap fraction of each source cell with each target
#' cell. Preserves integral heating conservation, prevents aliasing of fine SST
#' structure onto coarse atmospheric grids, and gives smooth adjoint gradients
#' without skipped columns.
zc_conservative_matrix_1d <- function(x_src, x_dst) {
  ns <- length(x_src)
  nd <- length(x_dst)
  dx_s <- if (ns > 1L) stats::median(diff(x_src)) else 1.0
  dx_d <- if (nd > 1L) stats::median(diff(x_dst)) else 1.0
  s_lo <- x_src - 0.5 * dx_s
  s_hi <- x_src + 0.5 * dx_s
  d_lo <- x_dst - 0.5 * dx_d
  d_hi <- x_dst + 0.5 * dx_d

  W <- matrix(0.0, nrow = nd, ncol = ns)
  for (j in seq_len(nd)) {
    ov <- pmax(0.0, pmin(d_hi[j], s_hi) - pmax(d_lo[j], s_lo))
    W[j, ] <- ov / dx_d
  }
  W
}

#' Mask-aware 2D bilinear remapping from a rectilinear source grid to a target grid
#'
#' Handles both 2D (ny_src x nx_src) matrices and 3D (ny_src x nx_src x nt) arrays.
#' Deduplicates periodic endpoints (e.g. 0 and 360 deg), renormalizes bilinear
#' weights across valid finite corners when NA land values are present, and
#' optionally fills remaining NA cells from the nearest valid ocean cell.
#'
#' @param field Numeric matrix (ny_src x nx_src) or 3D array (ny_src x nx_src x nt).
#' @param lon_src Source longitude vector (length nx_src, increasing).
#' @param lat_src Source latitude vector (length ny_src, increasing).
#' @param lon_dst Target longitude vector (length nx_dst).
#' @param lat_dst Target latitude vector (length ny_dst).
#' @param periodic_lon Logical; wrap longitude periodically over [0, period).
#' @param period Period in degrees when periodic_lon = TRUE (default 360).
#' @param zero_outside Logical; if TRUE and not periodic, out-of-range targets get 0.
#' @param fill_na Policy for remaining NA points: "nearest", "zero", or "none".
#' @return Remapped matrix (ny_dst x nx_dst) or array (ny_dst x nx_dst x nt).
zc_remap_2d <- function(field, lon_src, lat_src, lon_dst, lat_dst,
                        periodic_lon = FALSE, period = 360.0,
                        zero_outside = FALSE,
                        fill_na = c("nearest", "zero", "none")) {
  fill_na <- match.arg(fill_na)
  is_3d <- length(dim(field)) == 3L
  if (!is_3d) {
    arr <- array(field, dim = c(nrow(field), ncol(field), 1L))
  } else {
    arr <- field
  }
  nt <- dim(arr)[3L]

  # Deduplicate periodic wrap endpoint (e.g. lon = 0 and lon = 360 in grid_256.nc)
  if (periodic_lon && length(lon_src) > 1L &&
      abs((lon_src[length(lon_src)] - lon_src[1L]) - period) < 1e-3) {
    keep_x <- seq_len(length(lon_src) - 1L)
    lon_src <- lon_src[keep_x]
    arr <- arr[, keep_x, , drop = FALSE]
  }

  W_x <- zc_interp_matrix_1d(lon_src, lon_dst, periodic = periodic_lon,
                             period = period, zero_outside = zero_outside)
  W_y <- zc_interp_matrix_1d(lat_src, lat_dst, periodic = FALSE,
                             zero_outside = zero_outside)

  ny_d <- length(lat_dst)
  nx_d <- length(lon_dst)
  out  <- array(NA_real_, dim = c(ny_d, nx_d, nt))

  for (k in seq_len(nt)) {
    M <- arr[, , k]
    if (!anyNA(M)) {
      res <- (W_y %*% M) %*% t(W_x)
    } else {
      valid <- ifelse(is.finite(M), 1.0, 0.0)
      M0    <- ifelse(is.finite(M), M, 0.0)
      num   <- (W_y %*% M0) %*% t(W_x)
      den   <- (W_y %*% valid) %*% t(W_x)
      res   <- matrix(NA_real_, nrow = ny_d, ncol = nx_d)
      ok    <- den > 1e-12
      res[ok] <- num[ok] / den[ok]
      if (fill_na == "nearest" && anyNA(res)) {
        res <- zc_fill_nearest_2d(res)
      } else if (fill_na == "zero" && anyNA(res)) {
        res[is.na(res)] <- 0.0
      }
    }
    out[, , k] <- res
  }

  if (!is_3d) out[, , 1L] else out
}

#' Load and remap ocean/SST land-sea masks from a NetCDF grid file
zc_load_land_masks <- function(params, lon_o, lat_o, lon_s, lat_s) {
  if (!isTRUE(params$use_land_mask) || is.null(params$grid_nc_file) ||
      !file.exists(params$grid_nc_file)) {
    return(list(mask_p = NULL, mask_u = NULL, mask_v = NULL, mask_sst = NULL))
  }

  mp_raw <- zc_read_nc_field(params$grid_nc_file, "mask_p", convert_kelvin = FALSE)
  ms_raw <- tryCatch(
    zc_read_nc_field(params$grid_nc_file, "mask_sst", convert_kelvin = FALSE),
    error = function(e) mp_raw
  )

  mp_rem <- zc_remap_2d(mp_raw$data, mp_raw$lon, mp_raw$lat, lon_o, lat_o,
                        periodic_lon = FALSE, zero_outside = TRUE, fill_na = "zero")
  ms_rem <- zc_remap_2d(ms_raw$data, ms_raw$lon, ms_raw$lat, lon_s, lat_s,
                        periodic_lon = FALSE, zero_outside = TRUE, fill_na = "zero")

  mask_p   <- ifelse(mp_rem >= 0.5, 1.0, 0.0)
  mask_sst <- ifelse(ms_rem >= 0.5, 1.0, 0.0)
  nx_o <- length(lon_o)
  ny_o <- length(lat_o)
  mask_u <- mask_p[, -nx_o, drop = FALSE] * mask_p[, -1L, drop = FALSE]
  mask_v <- mask_p[-ny_o, , drop = FALSE] * mask_p[-1L, , drop = FALSE]

  list(mask_p = mask_p, mask_u = mask_u, mask_v = mask_v, mask_sst = mask_sst)
}

#' Construct all grids (ocean C-grid, SST grid, global atmosphere grid) and mappings
#'
#' @param params Parameter list from zc_parameters().
#' @return A list containing ocean, SST, and atmosphere grids and operators.
zc_grid <- function(params) {
  # --- Ocean dynamics grid (Arakawa C-grid: 2.0 deg x 1.0 deg) ---
  lon_o  <- seq(params$lon_w, params$lon_e, by = params$dx_o)
  lat_o  <- seq(-params$lat_o_max, params$lat_o_max, by = params$dy_o)
  nx_o   <- length(lon_o)
  ny_o   <- length(lat_o)
  x_o    <- (lon_o - params$lon_w) * params$deg_to_m
  y_o    <- lat_o * params$deg_to_m
  lat_v  <- 0.5 * (lat_o[-ny_o] + lat_o[-1L])
  y_v    <- lat_v * params$deg_to_m
  dx_o_m <- params$dx_o * params$deg_to_m
  dy_o_m <- params$dy_o * params$deg_to_m

  # --- SST grid (2.0 deg x 2.0 deg, exact subset of ocean grid) ---
  lon_s  <- lon_o
  lat_s  <- seq(-params$lat_s_max, params$lat_s_max, by = params$dy_s)
  nx_s   <- length(lon_s)
  ny_s   <- length(lat_s)
  x_s    <- x_o
  y_s    <- lat_s * params$deg_to_m
  dx_s_m <- dx_o_m
  dy_s_m <- params$dy_s * params$deg_to_m

  idx_y_s_in_o <- match(lat_s, lat_o)
  if (any(is.na(idx_y_s_in_o))) {
    stop("SST latitudes must be an exact subset of ocean dynamics latitudes.")
  }

  # --- Global periodic atmospheric grid (5.625 deg x 2.0 deg) ---
  nx_a   <- as.integer(params$nx_a)
  dx_a   <- 360.0 / nx_a
  lon_a  <- seq(0.0, by = dx_a, length.out = nx_a)
  lat_a  <- seq(-params$lat_a_max, params$lat_a_max, by = params$dy_s)
  ny_a   <- length(lat_a)
  y_a    <- lat_a * params$deg_to_m
  dx_a_m <- dx_a * params$deg_to_m
  dy_a_m <- params$dy_s * params$deg_to_m
  L_glob <- 360.0 * params$deg_to_m

  idx_y_s_in_a <- match(lat_s, lat_a)
  if (any(is.na(idx_y_s_in_a))) {
    stop("SST latitudes must be an exact subset of atmosphere latitudes.")
  }

  # --- Interpolation matrices between ocean/SST and atmosphere ---
  # Conservative box-overlap remapping from fine SST (2 deg) to coarse atm (5.625 deg)
  # prevents skipping intermediate SST columns (forward aliasing & adjoint striping).
  W_x_s2a <- if (dx_a > params$dx_o) {
    zc_conservative_matrix_1d(lon_s, lon_a)
  } else {
    zc_interp_matrix_1d(lon_s, lon_a, periodic = FALSE, zero_outside = TRUE)
  }
  W_x_a2o <- zc_interp_matrix_1d(lon_a, lon_o, periodic = TRUE, period = 360.0)
  W_y_a2o <- zc_interp_matrix_1d(lat_a, lat_o, periodic = FALSE, zero_outside = FALSE)

  # --- Optional land-sea masks from NetCDF grid file ---
  masks <- zc_load_land_masks(params, lon_o, lat_o, lon_s, lat_s)
  sea_s <- if (!is.null(masks$mask_sst)) (masks$mask_sst >= 0.5) else TRUE

  # --- Standard ENSO region masks on SST grid (ny_s x nx_s) ---
  lon_mat_s <- matrix(rep(lon_s, each = ny_s), nrow = ny_s, ncol = nx_s)
  lat_mat_s <- matrix(rep(lat_s, times = nx_s), nrow = ny_s, ncol = nx_s)

  mask_nino3  <- sea_s & (lon_mat_s >= 210.0 & lon_mat_s <= 270.0 & abs(lat_mat_s) <= 5.0)
  mask_nino34 <- sea_s & (lon_mat_s >= 190.0 & lon_mat_s <= 240.0 & abs(lat_mat_s) <= 5.0)
  mask_nino4  <- sea_s & (lon_mat_s >= 160.0 & lon_mat_s <= 210.0 & abs(lat_mat_s) <= 5.0)
  mask_nino12 <- sea_s & (lon_mat_s >= 270.0 & lon_mat_s <= 280.0 & lat_mat_s >= -10.0 & lat_mat_s <= 0.0)
  mask_eq_s   <- sea_s & (abs(lat_mat_s) <= 2.0)

  list(
    # Ocean dynamics grid
    lon_o = lon_o, lat_o = lat_o, lat_v = lat_v,
    nx_o = nx_o, ny_o = ny_o,
    x_o = x_o, y_o = y_o, y_v = y_v,
    dx_o_m = dx_o_m, dy_o_m = dy_o_m,

    # SST grid
    lon_s = lon_s, lat_s = lat_s, nx_s = nx_s, ny_s = ny_s,
    x_s = x_s, y_s = y_s, dx_s_m = dx_s_m, dy_s_m = dy_s_m,
    idx_y_s_in_o = idx_y_s_in_o,
    idx_y_s_in_a = idx_y_s_in_a,

    # Atmospheric grid
    lon_a = lon_a, lat_a = lat_a, nx_a = nx_a, ny_a = ny_a,
    y_a = y_a, dx_a = dx_a, dx_a_m = dx_a_m, dy_a_m = dy_a_m,
    L_glob = L_glob,

    # Interpolation matrices
    W_x_s2a = W_x_s2a,
    W_x_a2o = W_x_a2o,
    W_y_a2o = W_y_a2o,

    # Optional land-sea masks (NULL when use_land_mask = FALSE)
    mask_p   = masks$mask_p,
    mask_u   = masks$mask_u,
    mask_v   = masks$mask_v,
    mask_sst = masks$mask_sst,

    # Diagnostic masks (on ny_s x nx_s grid)
    mask_nino3  = mask_nino3,
    mask_nino34 = mask_nino34,
    mask_nino4  = mask_nino4,
    mask_nino12 = mask_nino12,
    mask_eq_s   = mask_eq_s
  )
}
