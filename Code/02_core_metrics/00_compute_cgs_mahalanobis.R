# =============================================================================
# Compute CGS using Mahalanobis distance in transformed GPP/ET space
#
# Purpose:
#   Compute Coverage Gap Score (CGS) for three FLUXNET site networks:
#     - FLUXNET_2015
#     - FLUXNET_Shuttle
#     - FLUXNET_H
#
#   Distance is computed using log1p(GPP), log1p(ET), with the covariance
#   structure defined by FLUXNET_Shuttle sites.
# =============================================================================

graphics.off()

suppressPackageStartupMessages({
  library(data.table)
  library(arrow)
  library(dplyr)
  library(FNN)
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
modis_dir <- file.path(base_dir, "Results", "MODIS")
site_dir <- file.path(base_dir, "Results", "Tables", "Sites")
out_dir <- file.path(base_dir, "Results", "CGS")

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

grid_parquet_dir <- file.path(modis_dir, "df_GPP_ET_IGBP_WUE_5km_parquet")
site_network_path <- file.path(site_dir, "fluxnet_site_networks_projected_modis_5km.csv")

network_info <- data.table(
  network = c("FLUXNET_2015", "FLUXNET_Shuttle", "FLUXNET_H"),
  network_label = c("FLUXNET_2015", "FLUXNET_Shuttle", "FLUXNET_H")
)

out_parquet <- file.path(out_dir, "df_GPP_ET_IGBP_CGS_mahalanobis_5km_parquet")
out_metadata <- file.path(out_dir, "CGS_mahalanobis_5km_metadata.rds")
out_site_match <- file.path(out_dir, "CGS_mahalanobis_site_matches.csv")
out_site_match_excluded <- file.path(out_dir, "CGS_mahalanobis_site_matches_excluded.csv")
out_summary <- file.path(out_dir, "CGS_mahalanobis_summary.csv")

# -----------------------------------------------------------------------------
# Settings
# -----------------------------------------------------------------------------
k_neighbors <- 5L
eps <- 1e-6
baseline_network <- "FLUXNET_Shuttle"
# Old 0.25 degree tolerance was approximately 25-28 km. Keep an equivalent
# conservative tolerance for nearest valid native 5 km MODIS cells.
max_match_distance_m <- 25000
variables <- c("log_GPP", "log_ET")

data.table::setDTthreads(8L)
arrow::set_cpu_count(8L)

# -----------------------------------------------------------------------------
# Helpers
# -----------------------------------------------------------------------------
whiten_with_baseline <- function(M, center, chol_upper) {
  centered <- sweep(as.matrix(M), 2, center, "-")
  # If Sigma = t(R) %*% R, then centered %*% solve(R) gives coordinates whose
  # Euclidean distances are Mahalanobis distances.
  centered %*% solve(chol_upper)
}

cgs_from_knn <- function(Z_query, Z_ref, k = 5L, eps = 1e-6) {
  # Harmonic mean of the k nearest distances: cells close to several sites get
  # low CGS, while isolated cells get high CGS.
  if (nrow(Z_ref) < 1) {
    stop("Reference network has zero matched sites.")
  }
  k_eff <- max(1L, min(k, nrow(Z_ref)))
  d <- FNN::get.knnx(data = Z_ref, query = Z_query, k = k_eff)$nn.dist
  k_eff / rowSums(1 / (d + eps))
}

w_mean <- function(x, w) {
  ok <- is.finite(x) & is.finite(w) & w > 0
  sum(x[ok] * w[ok]) / sum(w[ok])
}

# -----------------------------------------------------------------------------
# Load environmental grid
# -----------------------------------------------------------------------------
if (!dir.exists(grid_parquet_dir)) {
  stop("Missing grid parquet directory: ", grid_parquet_dir)
}

grid <- arrow::open_dataset(grid_parquet_dir) |>
  dplyr::select(
    x, y,
    GPP, ET,
    IGBP_code, IGBP_class,
    log_GPP, log_ET,
    cell_area_m2,
    WUE_slope, WUE_pvalue, WUE_slope_sig
  ) |>
  dplyr::collect()

setDT(grid)

grid <- grid[
  is.finite(x) &
    is.finite(y) &
    is.finite(log_GPP) &
    is.finite(log_ET) &
    is.finite(cell_area_m2) &
    cell_area_m2 > 0
]

grid_coords <- as.matrix(grid[, .(x, y)])

# -----------------------------------------------------------------------------
# Load projected site networks and match to nearest valid MODIS grid centroid
# -----------------------------------------------------------------------------
if (!file.exists(site_network_path)) {
  stop("Missing projected site-network table: ", site_network_path, ". Run Code/01_inputs/02_prepare_fluxnet_site_networks.R first.")
}

site_networks <- fread(site_network_path)
required_site_cols <- c("network", "Site_ID", "lon", "lat", "modis_x", "modis_y")
missing_site_cols <- setdiff(required_site_cols, names(site_networks))
if (length(missing_site_cols) > 0) {
  stop("Projected site-network table is missing columns: ", paste(missing_site_cols, collapse = ", "))
}

site_matches_all <- rbindlist(
  lapply(seq_len(nrow(network_info)), function(i) {
    network_i <- network_info$network[i]

    sites <- site_networks[
      network == network_i,
      .(
        site_row = .I,
        Site_ID = trimws(as.character(Site_ID)),
        lon = as.numeric(lon),
        lat = as.numeric(lat),
        modis_x = as.numeric(modis_x),
        modis_y = as.numeric(modis_y)
      )
    ]
    sites <- sites[
      Site_ID != "" & !is.na(Site_ID) &
        is.finite(lon) & is.finite(lat) &
        is.finite(modis_x) & is.finite(modis_y)
    ]
    if (!nrow(sites)) {
      return(data.table())
    }

    # Match every site to the nearest valid MODIS environmental cell in native
    # projected coordinates.
    nn <- FNN::get.knnx(
      data = grid_coords,
      query = as.matrix(sites[, .(modis_x, modis_y)]),
      k = 1L
    )
    idx <- nn$nn.index[, 1]

    matched <- cbind(
      sites,
      grid[idx, .(grid_x = x, grid_y = y, GPP, ET, IGBP_code, IGBP_class, log_GPP, log_ET)]
    )
    matched[, `:=`(
      network = network_i,
      source_file = basename(site_network_path),
      match_distance_m = nn$nn.dist[, 1]
    )]
    matched[, include_in_cgs := is.finite(log_GPP) & is.finite(log_ET) & match_distance_m <= max_match_distance_m]
    matched[
      ,
      exclusion_reason := fifelse(
        include_in_cgs,
        NA_character_,
        fifelse(
          !is.finite(log_GPP) | !is.finite(log_ET),
          "missing_matched_MODIS_GPP_or_ET",
          paste0("match_distance_m>", max_match_distance_m)
        )
      )
    ]
    matched[
      ,
      .(
        network, source_file, site_row, Site_ID, lon, lat, modis_x, modis_y,
        grid_x, grid_y, match_distance_m, include_in_cgs, exclusion_reason,
        GPP, ET, IGBP_code, IGBP_class, log_GPP, log_ET
      )
    ]
  }),
  use.names = TRUE
)

site_matches <- site_matches_all[
  include_in_cgs == TRUE,
  .(
    network, source_file, site_row, Site_ID, lon, lat, modis_x, modis_y,
    grid_x, grid_y, match_distance_m,
    GPP, ET, IGBP_code, IGBP_class, log_GPP, log_ET
  )
]
site_matches_excluded <- site_matches_all[include_in_cgs != TRUE]

baseline_sites <- site_matches[network == baseline_network]
if (nrow(baseline_sites) < 3) {
  stop("Baseline network has fewer than 3 matched sites; covariance is not reliable.")
}

# -----------------------------------------------------------------------------
# Baseline Mahalanobis transform
# -----------------------------------------------------------------------------
baseline_matrix <- as.matrix(baseline_sites[, ..variables])
baseline_center <- colMeans(baseline_matrix)
baseline_cov <- stats::cov(baseline_matrix)

if (qr(baseline_cov)$rank < length(variables)) {
  stop("Baseline covariance matrix is singular.")
}

chol_upper <- chol(baseline_cov)

# Whiten both global cells and site records with the FLUXNET_Shuttle covariance.
# Euclidean distance in this space is the Mahalanobis distance used for CGS.
Z_grid <- whiten_with_baseline(grid[, ..variables], baseline_center, chol_upper)

Z_sites <- lapply(
  network_info$network,
  function(network_i) {
    dt <- site_matches[network == network_i]
    whiten_with_baseline(dt[, ..variables], baseline_center, chol_upper)
  }
)
names(Z_sites) <- network_info$network

# -----------------------------------------------------------------------------
# Compute CGS
# -----------------------------------------------------------------------------
for (network_i in network_info$network) {
  col_i <- paste0("CGS_", network_i)
  grid[, (col_i) := cgs_from_knn(Z_grid, Z_sites[[network_i]], k_neighbors, eps)]
}

# -----------------------------------------------------------------------------
# Save outputs
# -----------------------------------------------------------------------------
if (dir.exists(out_parquet)) {
  unlink(out_parquet, recursive = TRUE)
}

arrow::write_dataset(grid, out_parquet, format = "parquet")
fwrite(site_matches, out_site_match)
fwrite(site_matches_excluded, out_site_match_excluded)

cgs_cols <- paste0("CGS_", network_info$network)

summary_global <- rbindlist(
  lapply(cgs_cols, function(col_i) {
    data.table(
      network = sub("^CGS_", "", col_i),
      n_matched_sites = site_matches[network == sub("^CGS_", "", col_i), uniqueN(Site_ID)],
      mean_CGS_area_weighted = w_mean(grid[[col_i]], grid$cell_area_m2),
      median_CGS = median(grid[[col_i]], na.rm = TRUE),
      q95_CGS = as.numeric(quantile(grid[[col_i]], 0.95, na.rm = TRUE))
    )
  })
)

fwrite(summary_global, out_summary)

metadata <- list(
  # Metadata captures enough information to reproduce the transform and to use
  # the same whitened space in downstream IGBP isolation calculations.
  method = "Mahalanobis distance on log1p-transformed GPP and ET",
  variables = variables,
  transform = "log1p",
  baseline_network = baseline_network,
  site_network_path = site_network_path,
  k_neighbors = k_neighbors,
  eps = eps,
  max_match_distance_m = max_match_distance_m,
  baseline_center = baseline_center,
  baseline_cov = baseline_cov,
  baseline_chol_upper = chol_upper,
  grid_parquet_dir = grid_parquet_dir,
  out_parquet = out_parquet,
  out_site_match = out_site_match,
  out_site_match_excluded = out_site_match_excluded,
  site_counts = site_matches[, .(n_matched_sites = uniqueN(Site_ID)), by = network][order(network)]
)

saveRDS(metadata, out_metadata)

cat("Saved CGS parquet:", out_parquet, "\n")
cat("Saved metadata:", out_metadata, "\n")
cat("Saved site matches:", out_site_match, "\n")
cat("Saved excluded site matches:", out_site_match_excluded, "\n")
cat("Saved summary:", out_summary, "\n")
print(summary_global)
