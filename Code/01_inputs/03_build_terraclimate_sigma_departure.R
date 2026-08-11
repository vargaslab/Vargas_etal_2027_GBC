# =============================================================================
# Mahony-style sigma dissimilarity to nearest historical climate analog
#
# Purpose:
#   Replace the exploratory standardized Euclidean climate-departure metric with
#   a Mahony-style sigma dissimilarity metric. For each modern 0.5-degree land
#   cell, compare the 2001-2024 period-mean MAT + PPT + VPD vector with
#   1958-2000 period-mean MAT + PPT + VPD vectors from all valid terrestrial
#   0.5-degree cells. The nearest historical analog is therefore searched
#   globally in climate space, not only within the same grid cell and not across
#   individual annual states.
#
# Notes:
#   Sigma dissimilarity is derived from a Mahalanobis distance and transformed
#   to a multivariate z-score scale. The final Mahalanobis distance is scaled by
#   the focal modern cell's 1958-2000 interannual covariance matrix. A global
#   covariance metric is used only to screen candidate analogs before the final
#   focal-cell distance calculation.
# =============================================================================

graphics.off()

suppressPackageStartupMessages({
  library(data.table)
  library(terra)
  library(arrow)
  library(dplyr)
  library(FNN)
  library(ggplot2)
  library(maps)
  library(sf)
})

find_project_root <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  candidates <- c(
    if (length(file_arg)) normalizePath(file.path(dirname(sub("^--file=", "", file_arg[1])), ".."), mustWork = TRUE),
    normalizePath(getwd(), mustWork = TRUE)
  )
  if (basename(candidates[length(candidates)]) %in% c("Code", "Codes", "exploratory_climate_velocity")) {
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

require_file <- function(path) {
  if (!file.exists(path)) stop("Missing required file: ", path)
  path
}

weighted_mean <- function(x, w) {
  ok <- is.finite(x) & is.finite(w) & w > 0
  if (!any(ok)) return(NA_real_)
  sum(x[ok] * w[ok]) / sum(w[ok])
}

weighted_quantile <- function(x, w, prob) {
  ok <- is.finite(x) & is.finite(w) & w > 0
  if (!any(ok)) return(NA_real_)
  x <- x[ok]
  w <- w[ok]
  ord <- order(x)
  x <- x[ord]
  w <- w[ord]
  cw <- cumsum(w) / sum(w)
  x[which(cw >= prob)[1]]
}

haversine_km <- function(lon1, lat1, lon2, lat2) {
  r <- 6371.0088
  to_rad <- pi / 180
  lon1 <- lon1 * to_rad
  lat1 <- lat1 * to_rad
  lon2 <- lon2 * to_rad
  lat2 <- lat2 * to_rad
  dlon <- lon2 - lon1
  dlat <- lat2 - lat1
  a <- sin(dlat / 2)^2 + cos(lat1) * cos(lat2) * sin(dlon / 2)^2
  2 * r * atan2(sqrt(a), sqrt(pmax(0, 1 - a)))
}

sigma_from_mahalanobis <- function(d2, df) {
  p <- stats::pchisq(pmax(0, d2), df = df)
  p <- pmin(pmax(p, 0), 1 - 1e-15)
  stats::qnorm((p + 1) / 2)
}

regularized_inverse <- function(S) {
  # Climate covariance matrices can be nearly singular for some cells. A small
  # ridge keeps Mahalanobis distances numerically stable without materially
  # changing the scale for well-conditioned cells.
  S <- (S + t(S)) / 2
  diag_s <- diag(S)
  scale_s <- max(diag_s[is.finite(diag_s)], na.rm = TRUE)
  if (!is.finite(scale_s) || scale_s <= 0) scale_s <- 1
  ridge <- scale_s * 1e-6
  out <- tryCatch(
    solve(S + diag(ridge, nrow(S))),
    error = function(e) {
      ev <- eigen(S, symmetric = TRUE)
      vals <- pmax(ev$values, scale_s * 1e-6)
      ev$vectors %*% diag(1 / vals, nrow = length(vals)) %*% t(ev$vectors)
    }
  )
  (out + t(out)) / 2
}

annual_climate_05deg <- function(year, raw_dir, template) {
  # TerraClimate files are monthly. Collapse each year to annual MAT, PPT, and
  # VPD, then aggregate to the 0.5-degree climate-analog grid.
  tmin <- mean(rast(require_file(file.path(raw_dir, sprintf("TerraClimate_tmin_%d.nc", year)))), na.rm = TRUE)
  tmax <- mean(rast(require_file(file.path(raw_dir, sprintf("TerraClimate_tmax_%d.nc", year)))), na.rm = TRUE)
  mat <- (tmin + tmax) / 2
  names(mat) <- "MAT"

  ppt <- sum(rast(require_file(file.path(raw_dir, sprintf("TerraClimate_ppt_%d.nc", year)))), na.rm = TRUE)
  names(ppt) <- "PPT"

  vpd <- mean(rast(require_file(file.path(raw_dir, sprintf("TerraClimate_vpd_%d.nc", year)))), na.rm = TRUE)
  names(vpd) <- "VPD"

  resample(c(mat, ppt, vpd), template, method = "bilinear")
}

climate_moments <- function(historical_years, modern_years, raw_dir, template) {
  # Build historical means, variances, and covariances incrementally so the
  # script does not need to hold all annual rasters in memory.
  sum_h <- NULL
  sumsq_h <- NULL
  sumxy_h <- NULL
  sum_m <- NULL

  for (i in seq_along(historical_years)) {
    yr <- historical_years[i]
    cat(sprintf("[historical %02d/%02d] Processing %d\n", i, length(historical_years), yr))
    r <- annual_climate_05deg(yr, raw_dir, template)
    names(r) <- c("MAT", "PPT", "VPD")
    cross <- c(r[["MAT"]] * r[["PPT"]], r[["MAT"]] * r[["VPD"]], r[["PPT"]] * r[["VPD"]])
    names(cross) <- c("MAT_PPT", "MAT_VPD", "PPT_VPD")
    sum_h <- if (is.null(sum_h)) r else sum_h + r
    sumsq_h <- if (is.null(sumsq_h)) r^2 else sumsq_h + r^2
    sumxy_h <- if (is.null(sumxy_h)) cross else sumxy_h + cross
  }

  for (i in seq_along(modern_years)) {
    yr <- modern_years[i]
    cat(sprintf("[modern %02d/%02d] Processing %d\n", i, length(modern_years), yr))
    r <- annual_climate_05deg(yr, raw_dir, template)
    names(r) <- c("MAT", "PPT", "VPD")
    sum_m <- if (is.null(sum_m)) r else sum_m + r
  }

  n_h <- length(historical_years)
  mean_h <- sum_h / n_h
  mean_m <- sum_m / length(modern_years)
  names(mean_h) <- paste0(c("MAT", "PPT", "VPD"), "_historical_mean")
  names(mean_m) <- paste0(c("MAT", "PPT", "VPD"), "_modern_mean")

  var_h <- (sumsq_h - (sum_h^2 / n_h)) / (n_h - 1)
  var_h <- terra::ifel(var_h < 0, 0, var_h)
  names(var_h) <- paste0(c("MAT", "PPT", "VPD"), "_historical_var")

  cov_mat_ppt <- (sumxy_h[["MAT_PPT"]] - (sum_h[["MAT"]] * sum_h[["PPT"]] / n_h)) / (n_h - 1)
  cov_mat_vpd <- (sumxy_h[["MAT_VPD"]] - (sum_h[["MAT"]] * sum_h[["VPD"]] / n_h)) / (n_h - 1)
  cov_ppt_vpd <- (sumxy_h[["PPT_VPD"]] - (sum_h[["PPT"]] * sum_h[["VPD"]] / n_h)) / (n_h - 1)
  cov_h <- c(cov_mat_ppt, cov_mat_vpd, cov_ppt_vpd)
  names(cov_h) <- c("MAT_PPT_historical_cov", "MAT_VPD_historical_cov", "PPT_VPD_historical_cov")

  c(mean_h, mean_m, var_h, cov_h)
}

base_dir <- find_project_root()
raw_dir <- file.path(base_dir, "Data", "TerraClimate", "raw")
cgs_parquet_dir <- file.path(base_dir, "Results", "CGS", "df_GPP_ET_IGBP_CGS_mahalanobis_5km_parquet")
modis_reference_raster <- file.path(base_dir, "Data", "MODIS", "MODIS_GPP_5km_2000_2021.tif")
out_dir <- file.path(base_dir, "Results", "Figure4")
fig_dir <- file.path(out_dir, "diagnostic_maps")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

historical_years <- 1958:2000
modern_years <- 2001:2024
k_candidates <- 1000L
df_sigma <- 3L

template_source <- mean(rast(require_file(file.path(raw_dir, "TerraClimate_tmin_2001.nc"))), na.rm = TRUE)
template <- aggregate(template_source, fact = 10, fun = mean, na.rm = TRUE)

if (!dir.exists(raw_dir)) stop("Missing TerraClimate raw directory: ", raw_dir)
if (!dir.exists(cgs_parquet_dir)) stop("Missing CGS parquet directory: ", cgs_parquet_dir)
require_file(modis_reference_raster)

moments_path <- file.path(out_dir, "figure4_terraclimate_historical_modern_moments_mat_ppt_vpd_0p5deg.tif")
if (file.exists(moments_path)) {
  cat("Loading existing climate moment raster:", moments_path, "\n")
  moments <- rast(moments_path)
} else {
  # This is the expensive climate preprocessing step; the result is cached as a
  # multi-layer raster for subsequent reruns.
  cat("Building historical covariance and modern mean rasters...\n")
  moments <- climate_moments(historical_years, modern_years, raw_dir, template)
  writeRaster(moments, moments_path, overwrite = TRUE)
}

clim <- as.data.table(as.data.frame(moments, xy = TRUE, na.rm = FALSE))
vars <- c("MAT", "PPT", "VPD")
hist_cols <- paste0(vars, "_historical_mean")
modern_cols <- paste0(vars, "_modern_mean")
var_cols <- paste0(vars, "_historical_var")

cat("Aggregating CGS to sigma analog grid...\n")
# Keep TerraClimate on its own 0.5-degree grid. V2 5 km CGS is summarized into
# that grid only for this climate-departure comparison, using MODISRI cell area
# as weights.
cgs <- arrow::open_dataset(cgs_parquet_dir) |>
  dplyr::select(
    x, y, cell_area_m2,
    CGS_FLUXNET_2015,
    CGS_FLUXNET_Shuttle,
    CGS_FLUXNET_H
  ) |>
  dplyr::collect()
setDT(cgs)
cgs <- cgs[
  is.finite(x) & is.finite(y) & is.finite(cell_area_m2) & cell_area_m2 > 0 &
    is.finite(CGS_FLUXNET_2015) &
    is.finite(CGS_FLUXNET_Shuttle) &
    is.finite(CGS_FLUXNET_H)
]
cgs[, w_area := cell_area_m2]

modis_crs <- terra::crs(terra::rast(modis_reference_raster), proj = TRUE)
cgs_sf <- sf::st_as_sf(cgs[, .(x, y)], coords = c("x", "y"), crs = modis_crs, remove = FALSE)
cgs_ll <- sf::st_coordinates(sf::st_transform(cgs_sf, 4326))
cgs[, `:=`(
  lon = cgs_ll[, "X"],
  lat = cgs_ll[, "Y"]
)]
rm(cgs_sf, cgs_ll)

cgs <- cgs[is.finite(lon) & is.finite(lat)]
cgs[, analog_cell := terra::cellFromXY(template, cbind(lon, lat))]
cgs <- cgs[!is.na(analog_cell)]
cgs_agg <- cgs[
  ,
  .(
    w_area = sum(w_area, na.rm = TRUE),
    CGS_FLUXNET_2015 = weighted_mean(CGS_FLUXNET_2015, w_area),
    CGS_FLUXNET_Shuttle = weighted_mean(CGS_FLUXNET_Shuttle, w_area),
    CGS_FLUXNET_H = weighted_mean(CGS_FLUXNET_H, w_area)
  ),
  by = analog_cell
]
cell_xy <- as.data.table(terra::xyFromCell(template, cgs_agg$analog_cell))
setnames(cell_xy, c("x", "y"))
cgs_agg[, `:=`(x = cell_xy$x, y = cell_xy$y)]

clim[, analog_cell := terra::cellFromXY(template, cbind(x, y))]
clim <- merge(
  clim,
  cgs_agg[, .(analog_cell, w_area, CGS_FLUXNET_2015, CGS_FLUXNET_Shuttle, CGS_FLUXNET_H)],
  by = "analog_cell",
  all.x = FALSE,
  sort = FALSE
)
clim <- clim[
  is.finite(w_area) & w_area > 0 &
    complete.cases(clim[, c(hist_cols, modern_cols, var_cols), with = FALSE])
]

cat("Preparing global candidate historical analog search...\n")
hist_means <- as.matrix(clim[, ..hist_cols])
modern_means <- as.matrix(clim[, ..modern_cols])
colnames(hist_means) <- vars
colnames(modern_means) <- vars

global_cov <- matrix(NA_real_, nrow = 3, ncol = 3, dimnames = list(vars, vars))
global_cov["MAT", "MAT"] <- weighted_mean(clim$MAT_historical_var, clim$w_area)
global_cov["PPT", "PPT"] <- weighted_mean(clim$PPT_historical_var, clim$w_area)
global_cov["VPD", "VPD"] <- weighted_mean(clim$VPD_historical_var, clim$w_area)
global_cov["MAT", "PPT"] <- global_cov["PPT", "MAT"] <- weighted_mean(clim$MAT_PPT_historical_cov, clim$w_area)
global_cov["MAT", "VPD"] <- global_cov["VPD", "MAT"] <- weighted_mean(clim$MAT_VPD_historical_cov, clim$w_area)
global_cov["PPT", "VPD"] <- global_cov["VPD", "PPT"] <- weighted_mean(clim$PPT_VPD_historical_cov, clim$w_area)
global_inv <- regularized_inverse(global_cov)
global_chol <- chol(global_inv)

# The global whitening is used only to find a manageable candidate set from all
# valid terrestrial 0.5-degree historical period-mean cells. Final distances are
# recomputed with each focal modern cell's local historical covariance.
hist_global <- hist_means %*% global_chol
modern_global <- modern_means %*% global_chol
k <- min(k_candidates, nrow(hist_global))
nn <- FNN::get.knnx(hist_global, modern_global, k = k)

cat("Computing focal-cell sigma dissimilarity for nearest candidate analogs...\n")
n <- nrow(clim)
nearest_idx <- rep(NA_integer_, n)
nearest_d2 <- rep(NA_real_, n)
nearest_sigma <- rep(NA_real_, n)
nearest_geo <- rep(NA_real_, n)
fallback_singular <- rep(FALSE, n)

progress_step <- max(1L, floor(n / 20))
for (i in seq_len(n)) {
  # Evaluate the k nearest global-covariance candidates using the focal modern
  # cell's historical covariance, then retain the lowest local Mahalanobis
  # distance.
  S <- matrix(
    c(
      clim$MAT_historical_var[i], clim$MAT_PPT_historical_cov[i], clim$MAT_VPD_historical_cov[i],
      clim$MAT_PPT_historical_cov[i], clim$PPT_historical_var[i], clim$PPT_VPD_historical_cov[i],
      clim$MAT_VPD_historical_cov[i], clim$PPT_VPD_historical_cov[i], clim$VPD_historical_var[i]
    ),
    nrow = 3,
    byrow = TRUE
  )
  inv_s <- regularized_inverse(S)
  if (any(!is.finite(S)) || min(eigen((S + t(S)) / 2, symmetric = TRUE, only.values = TRUE)$values, na.rm = TRUE) <= 0) {
    fallback_singular[i] <- TRUE
  }
  cand <- nn$nn.index[i, ]
  diffs <- sweep(hist_means[cand, , drop = FALSE], 2, modern_means[i, ], "-")
  d2 <- rowSums((diffs %*% inv_s) * diffs)
  j <- which.min(d2)
  nearest_idx[i] <- cand[j]
  nearest_d2[i] <- d2[j]
  nearest_sigma[i] <- sigma_from_mahalanobis(d2[j], df = df_sigma)
  nearest_geo[i] <- haversine_km(clim$x[i], clim$y[i], clim$x[nearest_idx[i]], clim$y[nearest_idx[i]])
  if (i %% progress_step == 0 || i == n) {
    cat(sprintf("  completed %d/%d cells\n", i, n))
  }
}

out <- clim[
  ,
  .(
    x, y, analog_cell, w_area,
    variable_set = "MAT_PPT_VPD",
    direction = "reverse_modern_to_historical",
    method = "Mahony_style_sigma_dissimilarity",
    historical_period = "1958-2000",
    modern_period = "2001-2024",
    k_candidates = k,
    MAT_historical_mean,
    PPT_historical_mean,
    VPD_historical_mean,
    MAT_modern_mean,
    PPT_modern_mean,
    VPD_modern_mean,
    MAT_historical_var,
    PPT_historical_var,
    VPD_historical_var,
    MAT_PPT_historical_cov,
    MAT_VPD_historical_cov,
    PPT_VPD_historical_cov,
    CGS_FLUXNET_2015,
    CGS_FLUXNET_Shuttle,
    CGS_FLUXNET_H
  )
]
out[, analog_x := clim$x[nearest_idx]]
out[, analog_y := clim$y[nearest_idx]]
out[, nearest_mahalanobis_d2 := nearest_d2]
out[, nearest_sigma_dissimilarity := nearest_sigma]
out[, analog_displacement_km := nearest_geo]
out[, covariance_regularized := fallback_singular]

analog_path <- file.path(out_dir, "Figure4_terraclimate_historical_baseline_sigma_analog_0p5deg.csv")
fwrite(out, analog_path)

# Thresholds define the climate-departure intensity classes used later in
# Figure 4 and the IGBP ICDI workflow.
threshold_probs <- c(0, 0.50, 0.75, 0.90, 0.95)
threshold_summary <- data.table(
  intensity_class = c("All land", "Top 50%", "Top 25%", "Top 10%", "Top 5%"),
  class_rank = seq_along(threshold_probs),
  quantile_prob = threshold_probs,
  sigma_dissimilarity_threshold = vapply(
    threshold_probs,
    function(p) weighted_quantile(out$nearest_sigma_dissimilarity, out$w_area, p),
    numeric(1)
  ),
  variable_set = "MAT_PPT_VPD",
  variable_label = "MAT + PPT + VPD",
  method = "Mahony_style_sigma_dissimilarity"
)

network_info <- data.table(
  network = c("FLUXNET_2015", "FLUXNET_Shuttle", "FLUXNET_H"),
  cgs_col = c("CGS_FLUXNET_2015", "CGS_FLUXNET_Shuttle", "CGS_FLUXNET_H")
)

summary_dt <- rbindlist(lapply(seq_len(nrow(network_info)), function(i) {
  cgs_val <- out[[network_info$cgs_col[i]]]
  data.table(
    network = network_info$network[i],
    mean_CGS = weighted_mean(cgs_val, out$w_area),
    median_CGS = weighted_quantile(cgs_val, out$w_area, 0.5),
    mean_sigma_dissimilarity = weighted_mean(out$nearest_sigma_dissimilarity, out$w_area),
    median_sigma_dissimilarity = weighted_quantile(out$nearest_sigma_dissimilarity, out$w_area, 0.5),
    q95_sigma_dissimilarity = weighted_quantile(out$nearest_sigma_dissimilarity, out$w_area, 0.95),
    mean_analog_displacement_km = weighted_mean(out$analog_displacement_km, out$w_area),
    pct_covariance_regularized = 100 * weighted_mean(as.numeric(out$covariance_regularized), out$w_area)
  )
}), use.names = TRUE)

summary_path <- file.path(out_dir, "Figure4_terraclimate_historical_baseline_sigma_analog_cgs_summary.csv")
threshold_path <- file.path(out_dir, "Figure4_terraclimate_historical_baseline_sigma_analog_thresholds.csv")
metadata_path <- file.path(out_dir, "Figure4_terraclimate_historical_baseline_sigma_analog_metadata.csv")
fwrite(summary_dt, summary_path)
fwrite(threshold_summary, threshold_path)

metadata <- data.table(
  field = c(
    "climate_grid",
    "modern_state",
    "historical_candidate_state",
    "analog_search_scope",
    "annual_states_used_in_search",
    "candidate_screening",
    "final_distance",
    "sigma_transform",
    "covariance_regularization",
    "cgs_aggregation"
  ),
  value = c(
    "TerraClimate fields aggregated to a 0.5-degree grid",
    "Per-cell 2001-2024 period-mean MAT, PPT, and VPD vector",
    "Per-cell 1958-2000 period-mean MAT, PPT, and VPD vector",
    "Global search across all valid terrestrial 0.5-degree cells retained after CGS aggregation",
    "No; annual values are used to estimate period means and each focal cell's historical covariance",
    paste0("Nearest ", k, " candidates identified with a global covariance metric before final local-distance evaluation"),
    "Mahalanobis distance from each modern cell to candidate historical period means using the focal cell's 1958-2000 covariance matrix",
    paste0("Mahalanobis distance squared transformed to sigma dissimilarity using chi-square df=", df_sigma, " and a two-sided normal equivalent"),
    "Small ridge regularization applied to all covariance inversions; non-positive definite focal covariance matrices are flagged",
    "5-km MODISRI CGS values aggregated to the TerraClimate 0.5-degree grid using MODISRI cell-area weights"
  )
)
fwrite(metadata, metadata_path)

cat("Drawing sigma dissimilarity diagnostic map...\n")
map_dt <- copy(out)
# Cap the quick-look map at the 99th percentile so the spatial pattern remains
# readable; the saved CSV retains the uncapped sigma values.
map_dt[, sigma_cap := pmin(nearest_sigma_dissimilarity, weighted_quantile(nearest_sigma_dissimilarity, w_area, 0.99))]
world <- ggplot2::map_data("world")
p <- ggplot() +
  geom_polygon(
    data = world,
    aes(x = long, y = lat, group = group),
    fill = "grey92",
    colour = "grey70",
    linewidth = 0.12
  ) +
  geom_tile(
    data = map_dt,
    aes(x = x, y = y, fill = sigma_cap),
    width = 0.5,
    height = 0.5
  ) +
  scale_fill_viridis_c(name = "Nearest historical\nanalog sigma", option = "magma") +
  coord_quickmap(xlim = c(-180, 180), ylim = c(-60, 85), expand = FALSE) +
  labs(x = NULL, y = NULL) +
  theme_minimal(base_size = 9) +
  theme(
    panel.grid = element_blank(),
    axis.text = element_blank(),
    axis.ticks = element_blank()
  )

map_tiff_path <- file.path(fig_dir, "Figure4_historical_baseline_sigma_analog_0p5deg.tiff")
map_path <- file.path(fig_dir, "Figure4_historical_baseline_sigma_analog_0p5deg.png")
ggsave(map_tiff_path, p, width = 9.5, height = 4.8, dpi = 600, device = "tiff")
ggsave(map_path, p, width = 9.5, height = 4.8, dpi = 300)

cat("Saved climate moments:", moments_path, "\n")
cat("Saved sigma analog table:", analog_path, "\n")
cat("Saved sigma CGS summary:", summary_path, "\n")
cat("Saved sigma thresholds:", threshold_path, "\n")
cat("Saved sigma metadata:", metadata_path, "\n")
cat("Saved sigma diagnostic TIFF:", map_tiff_path, "\n")
cat("Saved sigma diagnostic PNG:", map_path, "\n")
cat("\nSigma summary:\n")
print(summary_dt)
cat("\nSigma thresholds:\n")
print(threshold_summary)
