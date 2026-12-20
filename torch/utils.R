# ==============================================================================
# Zebiak & Cane (1987) Coupled Ocean-Atmosphere Model (torch for R Backend)
# Device, Dtype, Tensor Conversion & Grid-Lifting Utilities
# ==============================================================================

#' Verify that the torch R package and its libtorch backend are installed
zc_require_torch <- function() {
  if (!requireNamespace("torch", quietly = TRUE)) {
    stop(
      "Package 'torch' is required for --backend=torch.\n",
      "Install it in R with: install.packages('torch'); torch::install_torch()",
      call. = FALSE
    )
  }
  if (!isTRUE(torch::torch_is_installed())) {
    stop(
      "The 'torch' R package is installed, but libtorch/lantern binaries are missing.\n",
      "Run torch::install_torch() in R to complete installation.",
      call. = FALSE
    )
  }
}

#' Resolve target torch device ("auto", "cpu", "cuda", "mps")
#'
#' Note: Apple MPS supports float32 only; when device == "auto" and dtype == "float64",
#' CPU is selected if CUDA is unavailable so double-precision parity is preserved.
zc_torch_device <- function(device = "auto", dtype = "auto") {
  zc_require_torch()
  dev <- tolower(trimws(as.character(device)[1L]))
  dt  <- tolower(trimws(as.character(dtype)[1L]))

  if (dev == "auto") {
    if (isTRUE(torch::cuda_is_available())) {
      dev <- "cuda"
    } else if (dt == "float32" &&
               isTRUE(tryCatch(torch::backends_mps_is_available(), error = function(e) FALSE))) {
      dev <- "mps"
    } else {
      dev <- "cpu"
    }
  } else if (dev == "cuda" && !isTRUE(torch::cuda_is_available())) {
    warning("CUDA requested but not available; falling back to CPU.", call. = FALSE)
    dev <- "cpu"
  } else if (dev == "mps" &&
             !isTRUE(tryCatch(torch::backends_mps_is_available(), error = function(e) FALSE))) {
    warning("MPS requested but not available; falling back to CPU.", call. = FALSE)
    dev <- "cpu"
  }

  torch::torch_device(dev)
}

#' Resolve target torch floating-point dtype ("auto", "float64", "float32")
zc_torch_dtype <- function(dtype = "auto", device = torch::torch_device("cpu")) {
  zc_require_torch()
  dt <- tolower(trimws(as.character(dtype)[1L]))
  dev_type <- tryCatch(device$type, error = function(e) as.character(device))

  if (dev_type == "mps") {
    if (dt == "float64") {
      warning("Apple MPS does not support float64; using float32 on MPS.", call. = FALSE)
    }
    return(torch::torch_float32())
  }
  if (dt %in% c("float32", "single", "f32")) {
    return(torch::torch_float32())
  }
  torch::torch_float64()
}

#' Convert an R numeric vector/matrix/array to a torch_tensor on (device, dtype)
#'
#' Clones the tensor buffer so libtorch owns its memory independently of R's
#' garbage collector (prevents zero-copy aliasing corruption on CPU float64).
zc_to_tensor <- function(x, device, dtype, requires_grad = FALSE) {
  if (inherits(x, "torch_tensor")) {
    out <- x$to(device = device, dtype = dtype)
    if (isTRUE(requires_grad) && !isTRUE(out$requires_grad)) {
      out <- out$detach()$clone()$requires_grad_(TRUE)
    }
    return(out)
  }
  out <- torch::torch_tensor(x, dtype = dtype, device = device)$clone()
  if (isTRUE(requires_grad)) {
    out <- out$detach()$requires_grad_(TRUE)
  }
  out
}

#' Convert a torch_tensor back to a base R numeric array/matrix/vector on CPU
zc_to_r <- function(x) {
  if (!inherits(x, "torch_tensor")) return(x)
  as.array(x$detach()$to(device = "cpu"))
}

#' Lift grid interpolation operators and optional land masks onto a torch device
zc_torch_grid <- function(grid, device, dtype) {
  # Dense meridional embed matrix W_y_s2a (ny_a x ny_s) so SST -> atm mapping
  # is a pure differentiable matmul with no in-place mutations
  W_y_s2a_r <- matrix(0.0, nrow = grid$ny_a, ncol = grid$ny_s)
  for (j in seq_len(grid$ny_s)) {
    W_y_s2a_r[grid$idx_y_s_in_a[j], j] <- 1.0
  }

  # Meridional extraction matrix W_y_o2s (ny_s x ny_o) and W_y_a2s (ny_s x ny_a)
  W_y_o2s_r <- matrix(0.0, nrow = grid$ny_s, ncol = grid$ny_o)
  for (j in seq_len(grid$ny_s)) {
    W_y_o2s_r[j, grid$idx_y_s_in_o[j]] <- 1.0
  }
  W_y_a2s_r <- t(W_y_s2a_r)

  list(
    nx_o = grid$nx_o, ny_o = grid$ny_o,
    nx_s = grid$nx_s, ny_s = grid$ny_s,
    nx_a = grid$nx_a, ny_a = grid$ny_a,
    dx_o_m = grid$dx_o_m, dy_o_m = grid$dy_o_m,
    dx_s_m = grid$dx_s_m, dy_s_m = grid$dy_s_m,
    dx_a_m = grid$dx_a_m, dy_a_m = grid$dy_a_m,
    idx_y_s_in_o_t = torch::torch_tensor(as.integer(grid$idx_y_s_in_o),
                                         dtype = torch::torch_long(), device = device)$clone(),
    idx_y_s_in_a_t = torch::torch_tensor(as.integer(grid$idx_y_s_in_a),
                                         dtype = torch::torch_long(), device = device)$clone(),
    W_x_s2a_T = zc_to_tensor(t(grid$W_x_s2a), device, dtype),
    W_y_s2a   = zc_to_tensor(W_y_s2a_r, device, dtype),
    W_y_o2s   = zc_to_tensor(W_y_o2s_r, device, dtype),
    W_y_a2s   = zc_to_tensor(W_y_a2s_r, device, dtype),
    W_x_a2o_T = zc_to_tensor(t(grid$W_x_a2o), device, dtype),
    W_y_a2o   = zc_to_tensor(grid$W_y_a2o, device, dtype),
    mask_p    = if (!is.null(grid$mask_p))   zc_to_tensor(grid$mask_p,   device, dtype) else NULL,
    mask_u    = if (!is.null(grid$mask_u))   zc_to_tensor(grid$mask_u,   device, dtype) else NULL,
    mask_v    = if (!is.null(grid$mask_v))   zc_to_tensor(grid$mask_v,   device, dtype) else NULL,
    mask_sst  = if (!is.null(grid$mask_sst)) zc_to_tensor(grid$mask_sst, device, dtype) else NULL,
    device    = device,
    dtype     = dtype
  )
}
