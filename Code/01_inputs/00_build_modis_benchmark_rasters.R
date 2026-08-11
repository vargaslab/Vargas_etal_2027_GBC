# =============================================================================
# Build native 5 km MODIS benchmark rasters
#
# Purpose:
#   Recreate the MODIS benchmark products used by the representativeness
#   workflow from V2 annual raw GPP and ET rasters, preserving the native MODIS
#   sinusoidal 5 km grid. This script does not reproject or resample inputs.
#   WUE trends use the full 2000-2021 overlap, require ET > 50 mm yr^-1,
#   and require at least 16 valid annual WUE observations per pixel.
#
# Outputs:
#   Data/MODIS/MODIS_GPP_5km_2000_2021.tif
#   Data/MODIS/MODIS_ET_5km_2000_2021.tif
#   Data/MODIS/MODIS_WUE_Slope_5km_2000_2021.tif
#   Data/MODIS/MODIS_WUE_Pvalue_5km_2000_2021.tif
#   Data/MODIS/MODIS_WUE_SlopeSig_p005_5km_2000_2021.tif
#   Results/MODIS/MODIS_benchmark_5km_2000_2021_summary.csv
# =============================================================================

graphics.off()

suppressPackageStartupMessages({
  library(data.table)
  library(terra)
})

# -----------------------------------------------------------------------------
# Paths
# -----------------------------------------------------------------------------
find_project_root <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  candidates <- c(
    if (length(file_arg)) normalizePath(file.path(dirname(sub("^--file=", "", file_arg[1])), ".."), mustWork = TRUE),
    normalizePath(getwd(), mustWork = TRUE)
  )
  if (basename(candidates[length(candidates)]) %in% c("Code", "Codes")) {
    candidates <- c(candidates, normalizePath(file.path(candidates[length(candidates)], ".."), mustWork = TRUE))
  }
  candidates <- unique(candidates)
  hit <- candidates[
    dir.exists(file.path(candidates, "Code")) &
      dir.exists(file.path(candidates, "Data"))
  ]
  if (!length(hit)) {
    stop("Could not find project root. Run from the project root or use Rscript Code/<script>.R.")
  }
  hit[1]
}

base_dir <- find_project_root()
data_dir <- file.path(base_dir, "Data")
modis_dir <- file.path(data_dir, "MODIS")
out_dir <- file.path(base_dir, "Results", "MODIS")
annual_dir <- file.path(out_dir, "annual_native_5km_2000_2021")

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(annual_dir, recursive = TRUE, showWarnings = FALSE)

years <- 2000:2021
wue_trend_years <- 2000:2021

gpp_files <- file.path(modis_dir, "MODIS_GPP", sprintf("GPP_5km.%d.tif", years))
et_files <- file.path(modis_dir, "MODIS_ET", sprintf("MOD16A3HGF.%d.ET_5km.tif", years))
igbp_path <- file.path(modis_dir, "MCD12Q1_IGBP_LongTermMode_MODIS_5kmGrid_lat60S_84N_2001_2024.tif")

out_gpp <- file.path(modis_dir, "MODIS_GPP_5km_2000_2021.tif")
out_et <- file.path(modis_dir, "MODIS_ET_5km_2000_2021.tif")
out_wue_slope <- file.path(modis_dir, "MODIS_WUE_Slope_5km_2000_2021.tif")
out_wue_pvalue <- file.path(modis_dir, "MODIS_WUE_Pvalue_5km_2000_2021.tif")
out_wue_slope_sig <- file.path(modis_dir, "MODIS_WUE_SlopeSig_p005_5km_2000_2021.tif")
out_summary <- file.path(out_dir, "MODIS_benchmark_5km_2000_2021_summary.csv")
out_geometry <- file.path(out_dir, "MODIS_5km_input_geometry_check.csv")
terra_tmp_dir <- file.path(out_dir, "terra_tmp")

# -----------------------------------------------------------------------------
# Settings
# -----------------------------------------------------------------------------
dir.create(terra_tmp_dir, recursive = TRUE, showWarnings = FALSE)
terraOptions(progress = 1, memfrac = 0.7, tempdir = terra_tmp_dir)

gpp_scale <- 0.0001
et_scale <- 0.1
et_threshold <- 50
min_years_for_slope <- 16L
p_sig <- 0.05

# -----------------------------------------------------------------------------
# Helpers
# -----------------------------------------------------------------------------
require_files <- function(paths) {
  missing <- paths[!file.exists(paths)]
  if (length(missing) > 0) {
    stop("Missing required files:\n", paste(missing, collapse = "\n"))
  }
}

scale_native <- function(path, scale_factor, out_path, layer_name) {
  # Apply the MODIS scale factor once and cache the scaled annual raster. Values
  # below zero are treated as invalid for these annual GPP/ET products.
  if (file.exists(out_path)) {
    r <- rast(out_path)
    names(r) <- layer_name
    return(r)
  }

  r <- rast(path) * scale_factor
  r <- ifel(is.finite(r) & r >= 0, r, NA)
  names(r) <- layer_name
  writeRaster(r, out_path, overwrite = TRUE, datatype = "FLT4S", gdal = "COMPRESS=LZW")
  r
}

wue_slope_p <- function(wue) {
  # Pixel-wise ordinary least-squares trend through annual WUE. The p-value is
  # the two-sided test for a non-zero linear slope.
  ok <- is.finite(wue)
  n <- sum(ok)
  if (n < min_years_for_slope) {
    return(c(slope = NA_real_, pvalue = NA_real_))
  }

  x <- wue_trend_years[ok]
  y <- wue[ok]
  x_centered <- x - mean(x)
  y_centered <- y - mean(y)
  sxx <- sum(x_centered^2)
  if (!is.finite(sxx) || sxx <= 0) {
    return(c(slope = NA_real_, pvalue = NA_real_))
  }

  slope <- sum(x_centered * y_centered) / sxx
  intercept <- mean(y) - slope * mean(x)
  resid <- y - (intercept + slope * x)
  df <- n - 2

  if (df <= 0) {
    return(c(slope = slope, pvalue = NA_real_))
  }

  sse <- sum(resid^2)
  if (!is.finite(sse)) {
    return(c(slope = slope, pvalue = NA_real_))
  }

  if (sse == 0) {
    pvalue <- 0
  } else {
    se <- sqrt((sse / df) / sxx)
    t_value <- slope / se
    pvalue <- 2 * pt(-abs(t_value), df = df)
  }

  c(slope = slope, pvalue = pvalue)
}

raster_geometry <- function(r, label, path) {
  e <- ext(r)
  data.table(
    raster = label,
    file = path,
    nrow = nrow(r),
    ncol = ncol(r),
    nlyr = nlyr(r),
    xmin = e$xmin,
    xmax = e$xmax,
    ymin = e$ymin,
    ymax = e$ymax,
    xres = res(r)[1],
    yres = res(r)[2],
    crs = crs(r)
  )
}

summarize_raster <- function(path, name) {
  r <- rast(path)
  stats <- global(r, c("notNA", "min", "max", "mean"), na.rm = TRUE)
  data.table(
    raster = name,
    file = path,
    n_non_na = as.numeric(stats[1, "notNA"]),
    min = as.numeric(stats[1, "min"]),
    max = as.numeric(stats[1, "max"]),
    mean = as.numeric(stats[1, "mean"])
  )
}

# -----------------------------------------------------------------------------
# Validate native input geometry
# -----------------------------------------------------------------------------
require_files(c(gpp_files, et_files, igbp_path))

# GPP and ET must match exactly because annual WUE is computed pixel by pixel.
# IGBP is inspected but not resampled; it is attached later only where cells
# overlap on the native MODIS grid.
gpp_ref <- rast(gpp_files[1])
et_ref <- rast(et_files[1])
igbp <- rast(igbp_path)

if (!compareGeom(gpp_ref, et_ref, stopOnError = FALSE)) {
  stop("GPP and ET annual rasters do not share the same native grid.")
}

for (path in c(gpp_files[-1], et_files[-1])) {
  if (!compareGeom(gpp_ref, rast(path), stopOnError = FALSE)) {
    stop("Annual MODIS raster does not match the native GPP grid: ", path)
  }
}

geometry_dt <- rbindlist(list(
  raster_geometry(gpp_ref, "GPP_reference_2000", gpp_files[1]),
  raster_geometry(et_ref, "ET_reference_2000", et_files[1]),
  raster_geometry(igbp, "IGBP_long_term_mode", igbp_path)
), use.names = TRUE)

geometry_dt[, matches_gpp_reference := c(
  TRUE,
  compareGeom(gpp_ref, et_ref, stopOnError = FALSE),
  compareGeom(gpp_ref, igbp, stopOnError = FALSE)
)]

fwrite(geometry_dt, out_geometry)

if (!geometry_dt[raster == "IGBP_long_term_mode", matches_gpp_reference]) {
  warning(
    "IGBP raster is in the MODIS sinusoidal projection but does not exactly match ",
    "the GPP/ET grid. No resampling was performed. See: ", out_geometry
  )
}

# -----------------------------------------------------------------------------
# Build annual scaled native rasters
# -----------------------------------------------------------------------------
annual_gpp_paths <- file.path(annual_dir, sprintf("MODIS_GPP_5km_%d.tif", years))
annual_et_paths <- file.path(annual_dir, sprintf("MODIS_ET_5km_%d.tif", years))
annual_wue_paths <- file.path(annual_dir, sprintf("MODIS_WUE_5km_%d.tif", years))

for (i in seq_along(years)) {
  yr <- years[i]
  message("Processing MODIS year ", yr)

  gpp <- scale_native(gpp_files[i], gpp_scale, annual_gpp_paths[i], paste0("GPP_", yr))
  et <- scale_native(et_files[i], et_scale, annual_et_paths[i], paste0("ET_", yr))

  # WUE is only meaningful where ET is large enough to avoid unstable ratios.
  wue <- ifel(is.finite(gpp) & is.finite(et) & et > et_threshold, gpp / et, NA)
  names(wue) <- paste0("WUE_", yr)
  writeRaster(wue, annual_wue_paths[i], overwrite = TRUE, datatype = "FLT4S", gdal = "COMPRESS=LZW")

  rm(gpp, et)
  gc(FALSE)
}

# -----------------------------------------------------------------------------
# Mean GPP, mean ET, and WUE trend products
# -----------------------------------------------------------------------------
gpp_stack <- rast(annual_gpp_paths)
et_stack <- rast(annual_et_paths)
wue_stack <- rast(annual_wue_paths[years %in% wue_trend_years])

names(gpp_stack) <- paste0("GPP_", years)
names(et_stack) <- paste0("ET_", years)
names(wue_stack) <- paste0("WUE_", wue_trend_years)

gpp_mean <- app(gpp_stack, mean, na.rm = TRUE)
names(gpp_mean) <- "GPP_mean"
writeRaster(gpp_mean, out_gpp, overwrite = TRUE, datatype = "FLT4S", gdal = "COMPRESS=LZW")

et_mean <- app(et_stack, mean, na.rm = TRUE)
names(et_mean) <- "ET_mean"
writeRaster(et_mean, out_et, overwrite = TRUE, datatype = "FLT4S", gdal = "COMPRESS=LZW")

wue_trend <- app(wue_stack, wue_slope_p)
names(wue_trend) <- c("WUE_slope", "WUE_pvalue")

writeRaster(wue_trend[["WUE_slope"]], out_wue_slope, overwrite = TRUE, datatype = "FLT4S", gdal = "COMPRESS=LZW")
writeRaster(wue_trend[["WUE_pvalue"]], out_wue_pvalue, overwrite = TRUE, datatype = "FLT4S", gdal = "COMPRESS=LZW")

# Significant WUE raster keeps only slopes passing the pixel-wise p-value
# threshold; all non-significant or invalid cells are stored as NA.
wue_sig <- ifel(wue_trend[["WUE_pvalue"]] < p_sig, wue_trend[["WUE_slope"]], NA)
names(wue_sig) <- "WUE_slope_sig"
writeRaster(wue_sig, out_wue_slope_sig, overwrite = TRUE, datatype = "FLT4S", gdal = "COMPRESS=LZW")

# -----------------------------------------------------------------------------
# Summary
# -----------------------------------------------------------------------------
summary_dt <- rbindlist(list(
  summarize_raster(out_gpp, "GPP_mean_2000_2021"),
  summarize_raster(out_et, "ET_mean_2000_2021"),
  summarize_raster(out_wue_slope, "WUE_slope_2000_2021"),
  summarize_raster(out_wue_pvalue, "WUE_pvalue_2000_2021"),
  summarize_raster(out_wue_slope_sig, "WUE_slope_sig_p005_2000_2021")
), use.names = TRUE)

summary_dt[, `:=`(
  years = paste(range(years), collapse = "-"),
  wue_trend_years = paste(range(wue_trend_years), collapse = "-"),
  grid = "native_MODIS_sinusoidal_5km",
  gpp_scale = gpp_scale,
  et_scale = et_scale,
  wue_et_threshold_mm_yr = et_threshold,
  slope_min_years = min_years_for_slope,
  p_sig = p_sig
)]

fwrite(summary_dt, out_summary)

cat("Saved native MODIS benchmark rasters:\n")
cat("  ", out_gpp, "\n", sep = "")
cat("  ", out_et, "\n", sep = "")
cat("  ", out_wue_slope, "\n", sep = "")
cat("  ", out_wue_pvalue, "\n", sep = "")
cat("  ", out_wue_slope_sig, "\n", sep = "")
cat("Saved geometry check:", out_geometry, "\n")
cat("Saved summary:", out_summary, "\n")
print(summary_dt)
