# ==============================================================================
# Zebiak & Cane (1987) Coupled Ocean-Atmosphere Model
# NetCDF I/O Module using RNetCDF (CF-1.8 Compliant)
# ==============================================================================

#' Check that RNetCDF is installed
zc_require_rnetcdf <- function() {
  if (!requireNamespace("RNetCDF", quietly = TRUE)) {
    stop("Package 'RNetCDF' is required for NetCDF I/O. Please install it first.",
         call. = FALSE)
  }
}

#' Safely read an attribute from a NetCDF variable or global scope
#'
#' @param nc Open RNetCDF handle.
#' @param var Variable name or "NC_GLOBAL".
#' @param att Attribute name.
#' @param default Value returned if attribute does not exist.
zc_nc_att_or <- function(nc, var, att, default = NULL) {
  tryCatch(
    RNetCDF::att.get.nc(nc, var, att),
    error = function(e) default
  )
}

#' Check if a variable exists in an open NetCDF dataset
zc_nc_has_var <- function(nc, varname) {
  tryCatch({
    RNetCDF::var.inq.nc(nc, varname)
    TRUE
  }, error = function(e) FALSE)
}

#' Decode CF NetCDF time coordinate using RNetCDF::utcal.nc
#'
#' @param time_vals Numeric vector of raw NetCDF time values.
#' @param time_units Character CF units string (e.g. "days since 1900-01-01 00:00:00").
#' @return List with posix (POSIXct UTC), doy (numeric day of year in [0, 366)),
#'         year, month, day, raw, units.
zc_decode_nc_time <- function(time_vals, time_units) {
  zc_require_rnetcdf()
  time_vals <- as.numeric(time_vals)
  n <- length(time_vals)
  if (is.null(time_units) || !nzchar(trimws(time_units)) ||
      !grepl("since", time_units, ignore.case = TRUE)) {
    # Fallback: treat raw values as days from 0
    return(list(
      posix = NULL,
      doy   = time_vals %% 365.0,
      year  = rep(NA_integer_, n),
      month = rep(NA_integer_, n),
      day   = rep(NA_integer_, n),
      raw   = time_vals,
      units = if (is.null(time_units)) "" else time_units
    ))
  }

  cal <- RNetCDF::utcal.nc(time_units, time_vals, type = "n")
  if (is.null(dim(cal))) {
    cal <- matrix(cal, nrow = 1L)
    colnames(cal) <- c("year", "month", "day", "hour", "minute", "second")
  }
  yr  <- as.integer(cal[, "year"])
  mo  <- as.integer(cal[, "month"])
  dy  <- as.integer(cal[, "day"])
  hr  <- as.numeric(cal[, "hour"])
  mn  <- as.numeric(cal[, "minute"])
  sc  <- as.numeric(cal[, "second"])

  iso_str <- sprintf("%04d-%02d-%02d %02d:%02d:%06.3f", yr, mo, dy,
                     as.integer(hr), as.integer(mn), sc)
  posix <- as.POSIXct(iso_str, format = "%Y-%m-%d %H:%M:%OS", tz = "UTC")

  jan1_str <- sprintf("%04d-01-01 00:00:00", yr)
  jan1     <- as.POSIXct(jan1_str, format = "%Y-%m-%d %H:%M:%S", tz = "UTC")
  doy      <- as.numeric(difftime(posix, jan1, units = "days"))

  list(
    posix = posix,
    doy   = doy,
    year  = yr,
    month = mo,
    day   = dy,
    raw   = time_vals,
    units = time_units
  )
}

#' Extract 1D rectilinear lon and lat vectors from a NetCDF file (or companion grid file)
#'
#' Handles 1D coordinates (lon/lat, lon_p/lat_p, lon_u/lat_u, lon_v/lat_v),
#' 2D rectilinear coordinates (as emitted by CDO remapbil on curvilinear grid
#' descriptions), and companion grid files when data files omit lon/lat.
zc_read_nc_lonlat <- function(nc, dim_names, coord_file = NULL,
                              lon_var = NULL, lat_var = NULL) {
  extract_1d <- function(handle, candidates, axis) {
    for (nm in candidates) {
      if (!is.null(nm) && zc_nc_has_var(handle, nm)) {
        v <- RNetCDF::var.get.nc(handle, nm, unpack = TRUE)
        if (is.matrix(v)) {
          # NetCDF (nx, ny) -> x varies along rows, y varies along cols
          if (axis == "x") {
            return(as.numeric(v[, 1L]))
          } else {
            return(as.numeric(v[1L, ]))
          }
        }
        return(as.numeric(v))
      }
    }
    NULL
  }

  # Infer preferred staggered suffix (_p, _u, _v) from dimension names
  suffix <- ""
  if (any(grepl("_u$", dim_names))) {
    suffix <- "_u"
  } else if (any(grepl("_v$", dim_names))) {
    suffix <- "_v"
  } else if (any(grepl("_p$", dim_names))) {
    suffix <- "_p"
  }

  lon_cands <- unique(c(lon_var, paste0("lon", suffix), "lon", "longitude",
                        "lon_p", "lon_u", "lon_v", "X", "x"))
  lat_cands <- unique(c(lat_var, paste0("lat", suffix), "lat", "latitude",
                        "lat_p", "lat_u", "lat_v", "Y", "y"))

  lon <- extract_1d(nc, lon_cands, "x")
  lat <- extract_1d(nc, lat_cands, "y")

  # Fallback to companion grid file (e.g., ZC_model/INPUT/OCN/grid_eqpac_30.nc)
  if ((is.null(lon) || is.null(lat)) && !is.null(coord_file) && file.exists(coord_file)) {
    nc_g <- RNetCDF::open.nc(coord_file)
    on.exit(RNetCDF::close.nc(nc_g), add = TRUE)
    if (is.null(lon)) lon <- extract_1d(nc_g, lon_cands, "x")
    if (is.null(lat)) lat <- extract_1d(nc_g, lat_cands, "y")
  }

  if (is.null(lon) || is.null(lat)) {
    stop("Could not locate longitude/latitude coordinate variables in NetCDF file.",
         call. = FALSE)
  }

  list(lon = lon, lat = lat)
}

#' Read a 2D or 3D gridded field from a NetCDF file into R model layout (ny, nx[, nt])
#'
#' Automatically unpacks scale_factor/add_offset, converts _FillValue and
#' missing_value to NA, transposes from NetCDF (nx, ny[, nt]) to R (ny, nx[, nt]),
#' enforces ascending latitude and [0, 360) longitude, converts Kelvin to Celsius
#' when requested, and decodes CF time coordinates.
#'
#' @param file Path to NetCDF file.
#' @param varname Variable name to read.
#' @param coord_file Optional companion NetCDF grid file supplying lon/lat.
#' @param lon_var Optional explicit longitude variable name.
#' @param lat_var Optional explicit latitude variable name.
#' @param time_var Optional explicit time variable name (default auto-detected).
#' @param convert_kelvin Logical; if TRUE and units are Kelvin, subtract 273.15.
#' @return List containing data (matrix ny x nx or array ny x nx x nt), lon, lat,
#'         time (decoded list or NULL), units, long_name, file, varname.
zc_read_nc_field <- function(file, varname, coord_file = NULL,
                             lon_var = NULL, lat_var = NULL,
                             time_var = NULL, convert_kelvin = TRUE) {
  zc_require_rnetcdf()
  if (!file.exists(file)) {
    stop("NetCDF file not found: ", file, call. = FALSE)
  }

  nc <- RNetCDF::open.nc(file)
  on.exit(RNetCDF::close.nc(nc), add = TRUE)

  if (!zc_nc_has_var(nc, varname)) {
    stop(sprintf("Variable '%s' not found in '%s'.", varname, file), call. = FALSE)
  }

  vinfo <- RNetCDF::var.inq.nc(nc, varname)
  dim_names <- vapply(vinfo$dimids, function(did) {
    RNetCDF::dim.inq.nc(nc, did)$name
  }, character(1L))
  ndims <- length(dim_names)
  if (!(ndims %in% c(2L, 3L))) {
    stop(sprintf("Variable '%s' in '%s' has %d dimensions; expected 2 or 3.",
                 varname, file, ndims), call. = FALSE)
  }

  raw <- RNetCDF::var.get.nc(nc, varname, unpack = TRUE, collapse = FALSE)
  raw <- array(as.numeric(raw), dim = dim(raw))

  # Replace explicit missing_value / _FillValue / huge sentinel values with NA
  mv <- zc_nc_att_or(nc, varname, "missing_value", NULL)
  fv <- zc_nc_att_or(nc, varname, "_FillValue", NULL)
  for (sentinel in c(mv, fv)) {
    if (!is.null(sentinel) && is.numeric(sentinel) && is.finite(sentinel)) {
      tol <- max(1e-6, 1e-5 * abs(sentinel))
      raw[is.finite(raw) & abs(raw - sentinel) <= tol] <- NA_real_
    }
  }
  raw[is.finite(raw) & abs(raw) > 1e19] <- NA_real_

  units <- zc_nc_att_or(nc, varname, "units", "")
  long_name <- zc_nc_att_or(nc, varname, "long_name", varname)
  if (convert_kelvin && is.character(units) &&
      tolower(trimws(units)) %in% c("k", "kelvin", "degk", "deg_k")) {
    raw <- raw - 273.15
    units <- "degC"
  }

  # Identify lon, lat, and optional time axes among variable dimensions
  coords <- zc_read_nc_lonlat(nc, dim_names, coord_file = coord_file,
                              lon_var = lon_var, lat_var = lat_var)
  lon <- coords$lon
  lat <- coords$lat
  nx <- length(lon)
  ny <- length(lat)

  dlen <- dim(raw)
  # Locate x and y axis positions in raw
  ix_pos <- which(grepl("^(lon|x)", dim_names, ignore.case = TRUE))
  iy_pos <- which(grepl("^(lat|y)", dim_names, ignore.case = TRUE))
  it_pos <- which(grepl("^(time|t$)", dim_names, ignore.case = TRUE))

  if (length(ix_pos) != 1L || length(iy_pos) != 1L) {
    # Fallback: NetCDF standard order is (x, y[, t])
    ix_pos <- 1L
    iy_pos <- 2L
    it_pos <- if (ndims == 3L) 3L else integer(0L)
  }

  if (dlen[ix_pos] != nx || dlen[iy_pos] != ny) {
    stop(sprintf(
      "Spatial dimension mismatch for '%s' in '%s': data is (%d x %d) vs coords (%d x %d).",
      varname, file, dlen[ix_pos], dlen[iy_pos], nx, ny
    ), call. = FALSE)
  }

  # Permute to R model convention: (ny, nx) or (ny, nx, nt)
  if (ndims == 2L) {
    arr <- aperm(raw, c(iy_pos, ix_pos))
  } else {
    if (length(it_pos) != 1L) {
      it_pos <- setdiff(1L:3L, c(ix_pos, iy_pos))
    }
    arr <- aperm(raw, c(iy_pos, ix_pos, it_pos))
  }

  # Ensure ascending latitude
  if (ny > 1L && lat[1L] > lat[ny]) {
    lat <- rev(lat)
    if (ndims == 2L) {
      arr <- arr[ny:1L, , drop = FALSE]
    } else {
      arr <- arr[ny:1L, , , drop = FALSE]
    }
  }

  # Normalize longitudes to [0, 360) and sort if wrapped from [-180, 180]
  if (any(lon < 0.0)) {
    lon_w <- lon %% 360.0
    ord <- order(lon_w)
    lon <- lon_w[ord]
    if (ndims == 2L) {
      arr <- arr[, ord, drop = FALSE]
    } else {
      arr <- arr[, ord, , drop = FALSE]
    }
  }

  # Decode time coordinate if 3D
  time_info <- NULL
  if (ndims == 3L) {
    tname <- if (!is.null(time_var)) time_var else dim_names[it_pos]
    if (zc_nc_has_var(nc, tname)) {
      tvals  <- RNetCDF::var.get.nc(nc, tname, unpack = TRUE)
      tunits <- zc_nc_att_or(nc, tname, "units", "")
      time_info <- zc_decode_nc_time(tvals, tunits)
    } else {
      nt <- dim(arr)[3L]
      time_info <- list(
        posix = NULL,
        doy   = (seq_len(nt) - 0.5) * (365.0 / nt),
        year  = rep(NA_integer_, nt),
        month = seq_len(nt),
        day   = rep(15L, nt),
        raw   = seq_len(nt),
        units = ""
      )
    }
  }

  list(
    data      = arr,
    lon       = lon,
    lat       = lat,
    time      = time_info,
    units     = units,
    long_name = long_name,
    file      = file,
    varname   = varname
  )
}

#' Fill NA values in a 2D matrix from nearest valid finite neighbor (Euclidean in index space)
#'
#' Useful for coastal land cells when running on a rectangular ocean basin
#' (equivalent to CDO setmisstonn).
zc_fill_nearest_2d <- function(mat) {
  if (!anyNA(mat)) return(mat)
  ny <- nrow(mat)
  nx <- ncol(mat)
  valid <- which(is.finite(mat), arr.ind = TRUE)
  if (nrow(valid) == 0L) {
    mat[] <- 0.0
    return(mat)
  }
  miss <- which(!is.finite(mat), arr.ind = TRUE)
  vy <- valid[, 1L]
  vx <- valid[, 2L]
  vvals <- mat[valid]
  for (k in seq_len(nrow(miss))) {
    dy <- vy - miss[k, 1L]
    dx <- vx - miss[k, 2L]
    best <- which.min(dy * dy + dx * dx)
    mat[miss[k, 1L], miss[k, 2L]] <- vvals[best]
  }
  mat
}

#' Compute El Nino / La Nina composite 2D fields from a simulation result
zc_compute_composites <- function(sim, spinup_drop_yr = 3.0) {
  if (is.null(sim$T_hist)) return(NULL)
  n3 <- sim$indices$nino3
  keep <- which(sim$time_yr > spinup_drop_yr)
  if (length(keep) < 6L) keep <- seq_along(n3)
  sd_n3 <- stats::sd(n3[keep], na.rm = TRUE)
  thresh <- if (is.finite(sd_n3)) max(0.5, 1.0 * sd_n3) else 0.5

  en_idx <- keep[which(n3[keep] >= thresh)]
  ln_idx <- keep[which(n3[keep] <= -thresh)]
  if (length(en_idx) == 0L) en_idx <- keep[which.max(n3[keep])]
  if (length(ln_idx) == 0L) ln_idx <- keep[which.min(n3[keep])]

  comp_mean <- function(arr, idx) {
    apply(arr[, , idx, drop = FALSE], c(1L, 2L), mean, na.rm = TRUE)
  }

  out <- list(
    en_idx = en_idx,
    ln_idx = ln_idx,
    ssta_en = comp_mean(sim$T_hist,  en_idx),
    h_en    = comp_mean(sim$h_hist,  en_idx),
    ua_en   = comp_mean(sim$ua_hist, en_idx),
    va_en   = comp_mean(sim$va_hist, en_idx),
    ssta_ln = comp_mean(sim$T_hist,  ln_idx),
    h_ln    = comp_mean(sim$h_hist,  ln_idx),
    ua_ln   = comp_mean(sim$ua_hist, ln_idx),
    va_ln   = comp_mean(sim$va_hist, ln_idx)
  )

  if (!is.null(sim$ua_atm_hist) && !is.null(sim$va_atm_hist)) {
    out$ua_atm_en <- comp_mean(sim$ua_atm_hist, en_idx)
    out$va_atm_en <- comp_mean(sim$va_atm_hist, en_idx)
    out$ua_atm_ln <- comp_mean(sim$ua_atm_hist, ln_idx)
    out$va_atm_ln <- comp_mean(sim$va_atm_hist, ln_idx)
  }
  if (!is.null(sim$pa_atm_hist)) {
    out$pa_atm_en <- comp_mean(sim$pa_atm_hist, en_idx)
    out$pa_atm_ln <- comp_mean(sim$pa_atm_hist, ln_idx)
  }
  if (!is.null(sim$conv_atm_hist)) {
    out$conv_atm_en <- comp_mean(sim$conv_atm_hist, en_idx)
    out$conv_atm_ln <- comp_mean(sim$conv_atm_hist, ln_idx)
  }
  out
}

#' Write Zebiak-Cane simulation outputs to a CF-1.8 compliant NetCDF file
#'
#' Writes coordinate variables (lon, lat, time), 3D gridded histories (ssta,
#' sst, h_anom, ua, va, taux, tauy, u1, v1, w1 when available), 2D mean-state
#' and ENSO composite fields, and 1D ENSO index time series in a format
#' directly consumable by `ncr` (`nc_open`, `plot`, `nc_hovmoeller`, `nc_vector`).
#'
#' @param sim Simulation result list returned by zc_run().
#' @param file Output NetCDF path.
#' @param format NetCDF file format passed to RNetCDF::create.nc ("netcdf4" or "classic").
#' @param spinup_drop_yr Initial years excluded when computing composite variables.
#' @return Invisibly returns the normalized output file path.
zc_write_nc_output <- function(sim, file, format = "netcdf4", spinup_drop_yr = 3.0) {
  zc_require_rnetcdf()
  out_dir <- dirname(file)
  if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
  if (file.exists(file)) unlink(file)

  model  <- sim$model
  grid   <- model$grid
  params <- model$params
  clim   <- model$clim

  lon <- as.numeric(grid$lon_s)
  lat <- as.numeric(grid$lat_s)
  nx  <- length(lon)
  ny  <- length(lat)
  nt  <- length(sim$time_yr)

  start_date <- if (!is.null(params$start_date) && nzchar(params$start_date)) {
    params$start_date
  } else {
    "1970-01-01"
  }
  time_days <- if (!is.null(sim$time_days)) {
    as.numeric(sim$time_days)
  } else {
    as.numeric(sim$time_yr) * params$days_year
  }

  fill_val <- -9999.0
  nc <- RNetCDF::create.nc(file, format = format)
  on.exit(RNetCDF::close.nc(nc), add = TRUE)

  # --- Dimensions ---
  RNetCDF::dim.def.nc(nc, "lon",  nx)
  RNetCDF::dim.def.nc(nc, "lat",  ny)
  RNetCDF::dim.def.nc(nc, "time", nt)

  # --- Coordinate variables ---
  RNetCDF::var.def.nc(nc, "lon", "NC_DOUBLE", "lon")
  RNetCDF::att.put.nc(nc, "lon", "standard_name", "NC_CHAR", "longitude")
  RNetCDF::att.put.nc(nc, "lon", "long_name",     "NC_CHAR", "Longitude")
  RNetCDF::att.put.nc(nc, "lon", "units",         "NC_CHAR", "degrees_east")
  RNetCDF::att.put.nc(nc, "lon", "axis",          "NC_CHAR", "X")
  RNetCDF::var.put.nc(nc, "lon", lon)

  RNetCDF::var.def.nc(nc, "lat", "NC_DOUBLE", "lat")
  RNetCDF::att.put.nc(nc, "lat", "standard_name", "NC_CHAR", "latitude")
  RNetCDF::att.put.nc(nc, "lat", "long_name",     "NC_CHAR", "Latitude")
  RNetCDF::att.put.nc(nc, "lat", "units",         "NC_CHAR", "degrees_north")
  RNetCDF::att.put.nc(nc, "lat", "axis",          "NC_CHAR", "Y")
  RNetCDF::var.put.nc(nc, "lat", lat)

  RNetCDF::var.def.nc(nc, "time", "NC_DOUBLE", "time")
  RNetCDF::att.put.nc(nc, "time", "standard_name", "NC_CHAR", "time")
  RNetCDF::att.put.nc(nc, "time", "long_name",     "NC_CHAR", "Time")
  RNetCDF::att.put.nc(nc, "time", "units",         "NC_CHAR",
                      sprintf("days since %s 00:00:00", start_date))
  RNetCDF::att.put.nc(nc, "time", "calendar",      "NC_CHAR", "standard")
  RNetCDF::att.put.nc(nc, "time", "axis",          "NC_CHAR", "T")
  RNetCDF::var.put.nc(nc, "time", time_days)

  # Helper to define and write a variable with CF attributes
  put_var <- function(name, dims, data, units, long_name, standard_name = NULL) {
    RNetCDF::var.def.nc(nc, name, "NC_DOUBLE", dims)
    RNetCDF::att.put.nc(nc, name, "long_name", "NC_CHAR", long_name)
    RNetCDF::att.put.nc(nc, name, "units",     "NC_CHAR", units)
    if (!is.null(standard_name)) {
      RNetCDF::att.put.nc(nc, name, "standard_name", "NC_CHAR", standard_name)
    }
    RNetCDF::att.put.nc(nc, name, "_FillValue", "NC_DOUBLE", fill_val)
    arr <- data
    if (length(dims) == 2L) {
      arr <- t(arr) # (ny, nx) -> (nx, ny)
    } else if (length(dims) == 3L) {
      arr <- aperm(arr, c(2L, 1L, 3L)) # (ny, nx, nt) -> (nx, ny, nt)
    }
    arr[!is.finite(arr)] <- NA_real_
    RNetCDF::var.put.nc(nc, name, arr)
  }

  mask_s <- grid$mask_sst
  apply_mask_2d <- function(M) {
    if (!is.null(mask_s)) M[mask_s == 0.0] <- NA_real_
    M
  }
  apply_mask_3d <- function(A) {
    if (!is.null(mask_s)) {
      m3 <- array(mask_s == 0.0, dim = dim(A))
      A[m3] <- NA_real_
    }
    A
  }

  # --- 1D ENSO indices ---
  is_forced_atm <- identical(sim$run_mode, "forced_atm")
  idx_meta <- list(
    nino3   = c("degC",  "Nino 3 SST Anomaly (5S-5N, 150W-90W)"),
    nino34  = c("degC",  "Nino 3.4 SST Anomaly (5S-5N, 170W-120W)"),
    nino4   = c("degC",  "Nino 4 SST Anomaly (5S-5N, 160E-150W)"),
    nino12  = c("degC",  "Nino 1+2 SST Anomaly (10S-0, 90W-80W)"),
    wwv     = c("m",     "Equatorial Warm Water Volume Anomaly (5S-5N)"),
    h_west  = c("m",     "Western Pacific Thermocline Depth Anomaly (5S-5N, 130E-180)"),
    h_east  = c("m",     "Eastern Pacific Thermocline Depth Anomaly (5S-5N, 150W-90W)"),
    taux_cp = c("N m-2", "Central Pacific Zonal Wind Stress Anomaly (5S-5N, 160E-140W)")
  )
  for (nm in names(idx_meta)) {
    if (is_forced_atm && nm %in% c("wwv", "h_west", "h_east")) next
    if (nm %in% names(sim$indices)) {
      put_var(nm, "time", as.numeric(sim$indices[[nm]]),
              units = idx_meta[[nm]][1L], long_name = idx_meta[[nm]][2L])
    }
  }

  # --- 2D prescribed climatological mean state ---
  T_bar_ann <- apply(clim$T_bar, c(1L, 2L), mean, na.rm = TRUE)
  put_var("sst_mean", c("lon", "lat"), apply_mask_2d(T_bar_ann),
          units = "degC", long_name = "Annual Mean Climatological SST",
          standard_name = "sea_surface_temperature")
  put_var("h_bar", c("lon", "lat"), apply_mask_2d(clim$h_bar_s),
          units = "m", long_name = "Climatological Mean Thermocline Depth")
  if (!is.null(mask_s)) {
    put_var("mask_sst", c("lon", "lat"), mask_s,
            units = "1", long_name = "Ocean Mask on SST Grid (1=ocean, 0=land)")
  }

  # --- 3D gridded time-varying fields ---
  if (!is.null(sim$T_hist)) {
    put_var("ssta", c("lon", "lat", "time"), apply_mask_3d(sim$T_hist),
            units = "degC", long_name = "Sea Surface Temperature Anomaly",
            standard_name = "sea_surface_temperature_anomaly")
  }
  if (!is_forced_atm && !is.null(sim$h_hist)) {
    put_var("h_anom", c("lon", "lat", "time"), apply_mask_3d(sim$h_hist),
            units = "m", long_name = "Thermocline Depth Anomaly")
  }
  if (!is.null(sim$ua_hist)) {
    put_var("ua", c("lon", "lat", "time"), sim$ua_hist,
            units = "m s-1", long_name = "Zonal Surface Wind Anomaly",
            standard_name = "eastward_wind")
  }
  if (!is.null(sim$va_hist)) {
    put_var("va", c("lon", "lat", "time"), sim$va_hist,
            units = "m s-1", long_name = "Meridional Surface Wind Anomaly",
            standard_name = "northward_wind")
  }
  if (!is.null(sim$taux_hist)) {
    put_var("taux", c("lon", "lat", "time"), sim$taux_hist,
            units = "N m-2", long_name = "Zonal Wind Stress Anomaly")
  }
  if (!is.null(sim$tauy_hist)) {
    put_var("tauy", c("lon", "lat", "time"), sim$tauy_hist,
            units = "N m-2", long_name = "Meridional Wind Stress Anomaly")
  }

  # --- 2D ENSO composites (for direct ncr plotting) ---
  comp <- zc_compute_composites(sim, spinup_drop_yr = spinup_drop_yr)
  if (!is.null(comp)) {
    put_var("ssta_en", c("lon", "lat"), apply_mask_2d(comp$ssta_en),
            units = "degC",
            long_name = sprintf("El Nino Composite SST Anomaly (n=%d)", length(comp$en_idx)))
    if (!is_forced_atm) {
      put_var("h_en", c("lon", "lat"), apply_mask_2d(comp$h_en),
              units = "m", long_name = "El Nino Composite Thermocline Depth Anomaly")
    }
    put_var("ua_en", c("lon", "lat"), comp$ua_en,
            units = "m s-1", long_name = "El Nino Composite Zonal Wind Anomaly")
    put_var("va_en", c("lon", "lat"), comp$va_en,
            units = "m s-1", long_name = "El Nino Composite Meridional Wind Anomaly")
    put_var("ssta_ln", c("lon", "lat"), apply_mask_2d(comp$ssta_ln),
            units = "degC",
            long_name = sprintf("La Nina Composite SST Anomaly (n=%d)", length(comp$ln_idx)))
    if (!is_forced_atm) {
      put_var("h_ln", c("lon", "lat"), apply_mask_2d(comp$h_ln),
              units = "m", long_name = "La Nina Composite Thermocline Depth Anomaly")
    }
    put_var("ua_ln", c("lon", "lat"), comp$ua_ln,
            units = "m s-1", long_name = "La Nina Composite Zonal Wind Anomaly")
    put_var("va_ln", c("lon", "lat"), comp$va_ln,
            units = "m s-1", long_name = "La Nina Composite Meridional Wind Anomaly")

    # Global tropical atmosphere composites on (lon_a, lat_a)
    if (!is.null(comp$ua_atm_en) && !is.null(comp$va_atm_en)) {
      lon_a <- as.numeric(grid$lon_a)
      lat_a <- as.numeric(grid$lat_a)
      RNetCDF::dim.def.nc(nc, "lon_a", length(lon_a))
      RNetCDF::dim.def.nc(nc, "lat_a", length(lat_a))

      RNetCDF::var.def.nc(nc, "lon_a", "NC_DOUBLE", "lon_a")
      RNetCDF::att.put.nc(nc, "lon_a", "standard_name", "NC_CHAR", "longitude")
      RNetCDF::att.put.nc(nc, "lon_a", "long_name",     "NC_CHAR", "Global Atmosphere Longitude")
      RNetCDF::att.put.nc(nc, "lon_a", "units",         "NC_CHAR", "degrees_east")
      RNetCDF::att.put.nc(nc, "lon_a", "axis",          "NC_CHAR", "X")
      RNetCDF::var.put.nc(nc, "lon_a", lon_a)

      RNetCDF::var.def.nc(nc, "lat_a", "NC_DOUBLE", "lat_a")
      RNetCDF::att.put.nc(nc, "lat_a", "standard_name", "NC_CHAR", "latitude")
      RNetCDF::att.put.nc(nc, "lat_a", "long_name",     "NC_CHAR", "Global Atmosphere Latitude")
      RNetCDF::att.put.nc(nc, "lat_a", "units",         "NC_CHAR", "degrees_north")
      RNetCDF::att.put.nc(nc, "lat_a", "axis",          "NC_CHAR", "Y")
      RNetCDF::var.put.nc(nc, "lat_a", lat_a)

      put_var("ua_atm_en", c("lon_a", "lat_a"), comp$ua_atm_en,
              units = "m s-1", long_name = "El Nino Global Composite Zonal Wind Anomaly")
      put_var("va_atm_en", c("lon_a", "lat_a"), comp$va_atm_en,
              units = "m s-1", long_name = "El Nino Global Composite Meridional Wind Anomaly")
      put_var("ua_atm_ln", c("lon_a", "lat_a"), comp$ua_atm_ln,
              units = "m s-1", long_name = "La Nina Global Composite Zonal Wind Anomaly")
      put_var("va_atm_ln", c("lon_a", "lat_a"), comp$va_atm_ln,
              units = "m s-1", long_name = "La Nina Global Composite Meridional Wind Anomaly")

      if (!is.null(comp$pa_atm_en)) {
        put_var("pa_atm_en", c("lon_a", "lat_a"), comp$pa_atm_en,
                units = "m2 s-2",
                long_name = "El Nino Global Composite Surface Geopotential Anomaly")
        put_var("pa_atm_ln", c("lon_a", "lat_a"), comp$pa_atm_ln,
                units = "m2 s-2",
                long_name = "La Nina Global Composite Surface Geopotential Anomaly")
      }
      if (!is.null(comp$conv_atm_en)) {
        put_var("conv_atm_en", c("lon_a", "lat_a"), comp$conv_atm_en,
                units = "s-1",
                long_name = "El Nino Global Composite Surface Convergence Anomaly")
        put_var("conv_atm_ln", c("lon_a", "lat_a"), comp$conv_atm_ln,
                units = "s-1",
                long_name = "La Nina Global Composite Surface Convergence Anomaly")
      }
    }
  }

  # --- Global CF attributes ---
  RNetCDF::att.put.nc(nc, "NC_GLOBAL", "Conventions", "NC_CHAR", "CF-1.8")
  RNetCDF::att.put.nc(nc, "NC_GLOBAL", "title",       "NC_CHAR",
                      "Zebiak & Cane (1987) Coupled Model Simulation Output")
  RNetCDF::att.put.nc(nc, "NC_GLOBAL", "source",      "NC_CHAR", "zc-agy (R)")
  RNetCDF::att.put.nc(nc, "NC_GLOBAL", "backend",     "NC_CHAR",
                      if (!is.null(sim$backend)) as.character(sim$backend) else "r")
  RNetCDF::att.put.nc(nc, "NC_GLOBAL", "clim_source", "NC_CHAR",
                      as.character(params$clim_source))
  RNetCDF::att.put.nc(nc, "NC_GLOBAL", "run_mode",    "NC_CHAR",
                      as.character(sim$run_mode))
  RNetCDF::att.put.nc(nc, "NC_GLOBAL", "calendar",    "NC_CHAR",
                      as.character(params$calendar))
  RNetCDF::att.put.nc(nc, "NC_GLOBAL", "start_date",  "NC_CHAR", start_date)
  if (!is.null(params$sst_clim_file) && nzchar(params$sst_clim_file)) {
    RNetCDF::att.put.nc(nc, "NC_GLOBAL", "sst_clim_file", "NC_CHAR", params$sst_clim_file)
  }
  if (!is.null(params$u_clim_file) && nzchar(params$u_clim_file)) {
    RNetCDF::att.put.nc(nc, "NC_GLOBAL", "u_clim_file", "NC_CHAR", params$u_clim_file)
  }
  if (!is.null(comp)) {
    RNetCDF::att.put.nc(nc, "NC_GLOBAL", "n_elnino_samples", "NC_INT",
                        as.integer(length(comp$en_idx)))
    RNetCDF::att.put.nc(nc, "NC_GLOBAL", "n_lanina_samples", "NC_INT",
                        as.integer(length(comp$ln_idx)))
  }
  RNetCDF::att.put.nc(nc, "NC_GLOBAL", "history", "NC_CHAR",
                      sprintf("Created on %s by zc_write_nc_output()",
                              format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z")))

  invisible(normalizePath(file, mustWork = FALSE))
}

#' Write model restart state (h_o, u_c, v_c, T_anom) to a NetCDF file
zc_write_restart_nc <- function(state, grid, file, time_days = 0.0,
                                start_date = "1970-01-01") {
  zc_require_rnetcdf()
  out_dir <- dirname(file)
  if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
  if (file.exists(file)) unlink(file)

  nc <- RNetCDF::create.nc(file, format = "netcdf4")
  on.exit(RNetCDF::close.nc(nc), add = TRUE)

  RNetCDF::dim.def.nc(nc, "lon_o", grid$nx_o)
  RNetCDF::dim.def.nc(nc, "lat_o", grid$ny_o)
  RNetCDF::dim.def.nc(nc, "lon_u", grid$nx_o - 1L)
  RNetCDF::dim.def.nc(nc, "lat_v", grid$ny_o - 1L)
  RNetCDF::dim.def.nc(nc, "lon_s", grid$nx_s)
  RNetCDF::dim.def.nc(nc, "lat_s", grid$ny_s)

  RNetCDF::var.def.nc(nc, "h_o",    "NC_DOUBLE", c("lon_o", "lat_o"))
  RNetCDF::var.def.nc(nc, "u_c",    "NC_DOUBLE", c("lon_u", "lat_o"))
  RNetCDF::var.def.nc(nc, "v_c",    "NC_DOUBLE", c("lon_o", "lat_v"))
  RNetCDF::var.def.nc(nc, "T_anom", "NC_DOUBLE", c("lon_s", "lat_s"))

  RNetCDF::var.put.nc(nc, "h_o",    t(state$oc_state$h_o))
  RNetCDF::var.put.nc(nc, "u_c",    t(state$oc_state$u_c))
  RNetCDF::var.put.nc(nc, "v_c",    t(state$oc_state$v_c))
  RNetCDF::var.put.nc(nc, "T_anom", t(state$T_anom))

  RNetCDF::att.put.nc(nc, "NC_GLOBAL", "time_days",  "NC_DOUBLE", as.numeric(time_days))
  RNetCDF::att.put.nc(nc, "NC_GLOBAL", "start_date", "NC_CHAR",   as.character(start_date))
  invisible(file)
}

#' Read model restart state from a NetCDF file
zc_read_restart_nc <- function(file) {
  zc_require_rnetcdf()
  if (!file.exists(file)) stop("Restart file not found: ", file, call. = FALSE)
  nc <- RNetCDF::open.nc(file)
  on.exit(RNetCDF::close.nc(nc), add = TRUE)

  list(
    h_o        = t(RNetCDF::var.get.nc(nc, "h_o",    unpack = TRUE)),
    u_c        = t(RNetCDF::var.get.nc(nc, "u_c",    unpack = TRUE)),
    v_c        = t(RNetCDF::var.get.nc(nc, "v_c",    unpack = TRUE)),
    T_anom     = t(RNetCDF::var.get.nc(nc, "T_anom", unpack = TRUE)),
    time_days  = zc_nc_att_or(nc, "NC_GLOBAL", "time_days", 0.0),
    start_date = zc_nc_att_or(nc, "NC_GLOBAL", "start_date", "1970-01-01")
  )
}
