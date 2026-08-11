# =============================================================================
# IGBP representation gap score by FLUXNET network
#
# Purpose:
#   Summarize which IGBP classes are poorly represented by each FLUXNET network
#   using the current Mahalanobis CGS workflow. FLUXNET_Shuttle is used as the
#   reference network for relative comparisons.
#
# Inputs:
#   - Results/CGS/df_GPP_ET_IGBP_CGS_mahalanobis_5km_parquet
#   - Results/CGS/CGS_mahalanobis_5km_metadata.rds
#   - Results/CGS/CGS_mahalanobis_site_matches.csv
#
# RGS is calculated as the unweighted geometric mean of two robust-scaled
# components: mean class-level CGS and environmental isolation from the nearest
# network site.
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
cgs_dir <- file.path(base_dir, "Results", "CGS")
out_dir <- file.path(base_dir, "Results", "Tables", "IGBP")

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

cgs_parquet_dir <- file.path(cgs_dir, "df_GPP_ET_IGBP_CGS_mahalanobis_5km_parquet")
metadata_path <- file.path(cgs_dir, "CGS_mahalanobis_5km_metadata.rds")
site_matches_path <- file.path(cgs_dir, "CGS_mahalanobis_site_matches.csv")

out_by_network <- file.path(out_dir, "IGBP_representation_gap_by_network.csv")
out_vs_shuttle <- file.path(out_dir, "IGBP_representation_gap_vs_Shuttle.csv")
out_scaling <- file.path(out_dir, "IGBP_representation_gap_scaling_reference.csv")

# -----------------------------------------------------------------------------
# Settings
# -----------------------------------------------------------------------------
baseline_network <- "FLUXNET_Shuttle"
comparison_networks <- c("FLUXNET_2015", "FLUXNET_H")
retained_igbp_codes <- c(1:12, 14)
cgs_cols <- c(
  FLUXNET_2015 = "CGS_FLUXNET_2015",
  FLUXNET_Shuttle = "CGS_FLUXNET_Shuttle",
  FLUXNET_H = "CGS_FLUXNET_H"
)

rgs_components <- c("gap01", "isolation01")

# -----------------------------------------------------------------------------
# Helpers
# -----------------------------------------------------------------------------
whiten_with_baseline <- function(M, center, chol_upper) {
  centered <- sweep(as.matrix(M), 2, center, "-")
  centered %*% solve(chol_upper)
}

weighted_mean <- function(x, w) {
  ok <- is.finite(x) & is.finite(w) & w > 0
  if (!any(ok)) return(NA_real_)
  sum(x[ok] * w[ok]) / sum(w[ok])
}

weighted_quantile <- function(x, w, probs) {
  ok <- is.finite(x) & is.finite(w) & w > 0
  x <- x[ok]
  w <- w[ok]
  if (!length(x)) return(rep(NA_real_, length(probs)))
  ord <- order(x)
  x <- x[ord]
  w <- w[ord]
  cw <- cumsum(w) / sum(w)
  vapply(probs, function(p) x[which(cw >= p)[1]], numeric(1))
}

fit_robust01 <- function(v) {
  v <- v[is.finite(v)]
  if (!length(v)) return(list(lo = NA_real_, hi = NA_real_))
  lo <- as.numeric(stats::quantile(v, 0.05, na.rm = TRUE))
  hi <- as.numeric(stats::quantile(v, 0.95, na.rm = TRUE))
  if (!is.finite(lo) || !is.finite(hi) || hi <= lo) {
    lo <- min(v, na.rm = TRUE)
    hi <- max(v, na.rm = TRUE)
  }
  list(lo = lo, hi = hi)
}

apply_robust01 <- function(v, fit) {
  if (!is.finite(fit$lo) || !is.finite(fit$hi) || fit$hi <= fit$lo) {
    return(rep(0, length(v)))
  }
  pmax(0, pmin(1, (v - fit$lo) / (fit$hi - fit$lo)))
}

rgs_score <- function(gap01, isolation01, eps0 = 1e-6) {
  raw <- pmax(eps0, gap01) * pmax(eps0, isolation01)
  as.numeric(sqrt(raw))
}

# -----------------------------------------------------------------------------
# Load data
# -----------------------------------------------------------------------------
if (!dir.exists(cgs_parquet_dir)) {
  stop("Missing CGS parquet directory: ", cgs_parquet_dir)
}
if (!file.exists(metadata_path)) {
  stop("Missing metadata file: ", metadata_path)
}
if (!file.exists(site_matches_path)) {
  stop("Missing site matches file: ", site_matches_path)
}

metadata <- readRDS(metadata_path)
variables <- metadata$variables

grid <- arrow::open_dataset(cgs_parquet_dir) |>
  dplyr::select(
    x, y,
    all_of(variables),
    IGBP_code, IGBP_class,
    cell_area_m2,
    all_of(unname(cgs_cols))
  ) |>
  dplyr::collect()

setDT(grid)

grid <- grid[
    is.finite(x) &
    is.finite(y) &
    is.finite(cell_area_m2) &
    cell_area_m2 > 0 &
    is.finite(IGBP_code) &
    !is.na(IGBP_class)
]
grid[, IGBP_code := as.integer(IGBP_code)]
grid[, IGBP_class := as.character(IGBP_class)]
grid <- grid[IGBP_code %in% retained_igbp_codes]
grid[, w_area := cell_area_m2]

site_matches <- fread(site_matches_path)
site_matches <- site_matches[
  network %in% names(cgs_cols) &
    Reduce(`&`, lapply(variables, function(v) is.finite(get(v))))
]

# -----------------------------------------------------------------------------
# IGBP class centroids and network isolation
# -----------------------------------------------------------------------------
igbp_centroids <- grid[
  ,
  c(
    .(
      area_weight_sum = sum(w_area, na.rm = TRUE),
      n_cells = .N
    ),
    lapply(.SD, weighted_mean, w = w_area)
  ),
  by = .(IGBP_code, IGBP_class),
  .SDcols = variables
][order(IGBP_code)]

Z_igbp <- whiten_with_baseline(
  igbp_centroids[, ..variables],
  metadata$baseline_center,
  metadata$baseline_chol_upper
)

isolation_dt <- rbindlist(
  lapply(names(cgs_cols), function(network_i) {
    sites_i <- site_matches[network == network_i]
    Z_sites_i <- whiten_with_baseline(
      sites_i[, ..variables],
      metadata$baseline_center,
      metadata$baseline_chol_upper
    )
    nn <- FNN::get.knnx(data = Z_sites_i, query = Z_igbp, k = 1L)
    data.table(
      network = network_i,
      IGBP_code = igbp_centroids$IGBP_code,
      IGBP_class = igbp_centroids$IGBP_class,
      isolation_nearest_site = as.numeric(nn$nn.dist[, 1])
    )
  }),
  use.names = TRUE
)

# -----------------------------------------------------------------------------
# Class-level CGS summaries
# -----------------------------------------------------------------------------
high_cgs_threshold <- weighted_quantile(grid[[cgs_cols[[baseline_network]]]], grid$w_area, 0.95)

summary_dt <- rbindlist(
  lapply(names(cgs_cols), function(network_i) {
    cgs_col <- cgs_cols[[network_i]]
    out <- grid[
      is.finite(get(cgs_col)),
      {
        q <- weighted_quantile(get(cgs_col), w_area, c(0.5, 0.9, 0.95))
        .(
          n_cells = .N,
          area_weight_sum = sum(w_area, na.rm = TRUE),
          mean_CGS = weighted_mean(get(cgs_col), w_area),
          median_CGS = q[1],
          q90_CGS = q[2],
          q95_CGS = q[3],
          area_share_high_CGS = sum(w_area[get(cgs_col) >= high_cgs_threshold], na.rm = TRUE) /
            sum(w_area, na.rm = TRUE)
        )
      },
      by = .(IGBP_code, IGBP_class)
    ]
    out[, `:=`(
      network = network_i,
      cgs_col = cgs_col,
      high_CGS_reference_network = baseline_network,
      high_CGS_threshold = high_cgs_threshold
    )]
    out
  }),
  use.names = TRUE
)

summary_dt <- merge(
  summary_dt,
  isolation_dt,
  by = c("network", "IGBP_code", "IGBP_class"),
  all.x = TRUE,
  sort = FALSE
)

# -----------------------------------------------------------------------------
# Scale components and compute representation gap score
# -----------------------------------------------------------------------------
component_fits <- list(
  gap = fit_robust01(summary_dt$mean_CGS),
  isolation = fit_robust01(summary_dt$isolation_nearest_site)
)

summary_dt[, gap01 := apply_robust01(mean_CGS, component_fits$gap)]
summary_dt[, isolation01 := apply_robust01(isolation_nearest_site, component_fits$isolation)]
summary_dt[, RGS := rgs_score(gap01, isolation01)]
summary_dt[, RGS_method := "unweighted_geometric_mean_gap_isolation"]

summary_dt[, rank_RGS_within_network := frank(-RGS, ties.method = "min"), by = network]

setcolorder(summary_dt, c(
  "network", "cgs_col", "IGBP_code", "IGBP_class",
  "n_cells", "area_weight_sum",
  "mean_CGS", "median_CGS", "q90_CGS", "q95_CGS", "area_share_high_CGS",
  "isolation_nearest_site",
  "gap01", "isolation01",
  "RGS", "RGS_method", "rank_RGS_within_network",
  "high_CGS_reference_network", "high_CGS_threshold"
))

setorder(summary_dt, network, rank_RGS_within_network, IGBP_code)

# -----------------------------------------------------------------------------
# FLUXNET_Shuttle-relative comparisons
# -----------------------------------------------------------------------------
baseline_dt <- summary_dt[
  network == baseline_network,
  .(
    IGBP_code,
    IGBP_class,
    shuttle_mean_CGS = mean_CGS,
    shuttle_isolation_nearest_site = isolation_nearest_site,
    shuttle_RGS = RGS,
    shuttle_rank_RGS = rank_RGS_within_network
  )
]

vs_shuttle <- merge(
  summary_dt[network %in% comparison_networks],
  baseline_dt,
  by = c("IGBP_code", "IGBP_class"),
  all.x = TRUE,
  sort = FALSE
)

vs_shuttle[, `:=`(
  delta_mean_CGS_vs_Shuttle = mean_CGS - shuttle_mean_CGS,
  delta_isolation_vs_Shuttle = isolation_nearest_site - shuttle_isolation_nearest_site,
  delta_RGS_vs_Shuttle = RGS - shuttle_RGS,
  pct_delta_RGS_vs_Shuttle = 100 * (RGS - shuttle_RGS) /
    pmax(shuttle_RGS, 1e-6)
)]

vs_shuttle[, RGS_change_vs_Shuttle := fifelse(
  delta_RGS_vs_Shuttle > 0,
  "higher_RGS_than_Shuttle",
  fifelse(delta_RGS_vs_Shuttle < 0, "lower_RGS_than_Shuttle", "same_as_Shuttle")
)]

vs_shuttle[, rank_delta_RGS_within_network := frank(-delta_RGS_vs_Shuttle, ties.method = "min"), by = network]
setorder(vs_shuttle, network, rank_delta_RGS_within_network, IGBP_code)

scaling_reference <- data.table(
  component = c("gap_mean_CGS", "isolation_nearest_site"),
  lower_q05 = c(component_fits$gap$lo, component_fits$isolation$lo),
  upper_q95 = c(component_fits$gap$hi, component_fits$isolation$hi),
  contribution = rep("unweighted_geometric_mean", length(rgs_components)),
  high_CGS_reference_network = baseline_network,
  high_CGS_threshold = high_cgs_threshold
)

# -----------------------------------------------------------------------------
# Save outputs
# -----------------------------------------------------------------------------
fwrite(summary_dt, out_by_network)
fwrite(vs_shuttle, out_vs_shuttle)
fwrite(scaling_reference, out_scaling)

cat("Saved IGBP representation gap table:", out_by_network, "\n")
cat("Saved IGBP Shuttle-relative representation gap table:", out_vs_shuttle, "\n")
cat("Saved RGS scaling reference:", out_scaling, "\n")
cat("Top FLUXNET_Shuttle RGS classes:\n")
print(summary_dt[
  network == baseline_network,
  .(IGBP_code, IGBP_class, mean_CGS, isolation_nearest_site, RGS, rank_RGS_within_network)
][order(rank_RGS_within_network)][1:min(.N, 10)])
