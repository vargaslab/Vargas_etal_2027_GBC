# =============================================================================
# Continental IGBP representation gap and integrated WUE index
#
# Purpose:
#   Recalculate FLUXNET_Shuttle representation gap score (RGS) and
#   integrated WUE index (IWUEI) by continent and IGBP class. The output is
#   designed for a global synthesis figure with paired RGS and IWUEI summaries.
#
# Notes:
#   - RGS uses the same two-component definition as the global V2 workflow:
#     sqrt(gap01 * isolation01).
#   - IWUEI combines regional RGS with regional WUE exposure:
#     sqrt(RGS * WUE_exposure_index).
#   - Donut percentages are relative to all retained IGBP classes in a
#     continent; the top five are shown individually and all others are grouped.
# =============================================================================

graphics.off()

suppressPackageStartupMessages({
  library(data.table)
  library(arrow)
  library(dplyr)
  library(FNN)
  library(sf)
  library(rnaturalearth)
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
cgs_dir <- file.path(base_dir, "Results", "CGS")
table_dir <- file.path(base_dir, "Results", "Tables", "IGBP")

dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)

cgs_parquet_dir <- file.path(cgs_dir, "df_GPP_ET_IGBP_CGS_mahalanobis_5km_parquet")
metadata_path <- file.path(cgs_dir, "CGS_mahalanobis_5km_metadata.rds")
site_matches_path <- file.path(cgs_dir, "CGS_mahalanobis_site_matches.csv")
modis_reference_raster <- file.path(base_dir, "Data", "MODIS", "MODIS_GPP_5km_2000_2021.tif")

out_scores <- file.path(table_dir, "IGBP_continent_RGS_IWUEI_FLUXNET_Shuttle.csv")
out_donuts <- file.path(table_dir, "IGBP_continent_RGS_IWUEI_top5.csv")
out_scaling <- file.path(table_dir, "IGBP_continent_RGS_IWUEI_scaling_reference.csv")

# -----------------------------------------------------------------------------
# Settings
# -----------------------------------------------------------------------------
network_name <- "FLUXNET_Shuttle"
cgs_col <- "CGS_FLUXNET_Shuttle"
continents_keep <- c("North America", "South America", "Europe", "Africa", "Asia", "Oceania")
retained_igbp_codes <- c(1:12, 14)

igbp_abbrev <- data.table(
  IGBP_code = c(1L, 2L, 3L, 4L, 5L, 6L, 7L, 8L, 9L, 10L, 11L, 12L, 14L),
  IGBP_abbrev = c("ENF", "EBF", "DNF", "DBF", "MF", "CSH", "OSH", "WSA", "SAV", "GRA", "WET", "CRO", "CNV")
)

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

weighted_median <- function(x, w) {
  ok <- is.finite(x) & is.finite(w) & w > 0
  if (!any(ok)) return(NA_real_)
  x <- x[ok]
  w <- w[ok]
  ord <- order(x)
  x <- x[ord]
  w <- w[ord]
  x[which(cumsum(w) >= sum(w) / 2)[1]]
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

fit_upper01 <- function(v) {
  v <- v[is.finite(v)]
  if (!length(v)) return(list(hi = NA_real_))
  hi <- as.numeric(stats::quantile(v, 0.95, na.rm = TRUE))
  if (!is.finite(hi) || hi <= 0) hi <- max(v, na.rm = TRUE)
  list(hi = hi)
}

apply_upper01 <- function(v, fit) {
  if (!is.finite(fit$hi) || fit$hi <= 0) return(rep(0, length(v)))
  pmax(0, pmin(1, v / fit$hi))
}

rgs_score <- function(gap01, isolation01, eps0 = 1e-6) {
  sqrt(pmax(eps0, gap01) * pmax(eps0, isolation01))
}

build_continent_polygons <- function() {
  sf::sf_use_s2(FALSE)
  world <- rnaturalearth::ne_countries(scale = "small", returnclass = "sf")
  world <- sf::st_make_valid(world)
  world$continent6 <- data.table::fcase(
    world$continent == "North America", "North America",
    world$continent == "South America", "South America",
    world$continent == "Europe", "Europe",
    world$continent == "Africa", "Africa",
    world$continent == "Asia", "Asia",
    world$continent == "Oceania", "Oceania",
    default = NA_character_
  )
  world <- world[!is.na(world$continent6), ]
  world |>
    dplyr::group_by(continent6) |>
    dplyr::summarise(geometry = sf::st_union(geometry), .groups = "drop") |>
    sf::st_make_valid()
}

assign_continent_nearest <- function(dt, cont_sf, chunk_size = 250000L) {
  out <- rep(NA_character_, nrow(dt))
  idx <- split(seq_len(nrow(dt)), ceiling(seq_len(nrow(dt)) / chunk_size))
  for (i in seq_along(idx)) {
    rows <- idx[[i]]
    pts <- sf::st_as_sf(
      dt[rows, .(lon, lat)],
      coords = c("lon", "lat"),
      crs = 4326,
      remove = FALSE
    )
    nearest_ids <- sf::st_nearest_feature(pts, cont_sf)
    out[rows] <- cont_sf$continent6[nearest_ids]
    if (i %% 5 == 0 || i == length(idx)) {
      message("Assigned continents for chunk ", i, " of ", length(idx))
    }
  }
  out
}

# -----------------------------------------------------------------------------
# Load data
# -----------------------------------------------------------------------------
if (!dir.exists(cgs_parquet_dir)) stop("Missing CGS parquet directory: ", cgs_parquet_dir)
if (!file.exists(metadata_path)) stop("Missing metadata file: ", metadata_path)
if (!file.exists(site_matches_path)) stop("Missing site matches file: ", site_matches_path)
if (!file.exists(modis_reference_raster)) stop("Missing MODIS reference raster: ", modis_reference_raster)

metadata <- readRDS(metadata_path)
variables <- metadata$variables

grid <- arrow::open_dataset(cgs_parquet_dir) |>
  dplyr::select(
    x, y,
    all_of(variables),
    IGBP_code, IGBP_class, cell_area_m2,
    WUE_slope_sig,
    all_of(cgs_col)
  ) |>
  dplyr::collect()

setDT(grid)
grid <- grid[
  is.finite(x) &
    is.finite(y) &
    is.finite(cell_area_m2) &
    cell_area_m2 > 0 &
    is.finite(IGBP_code) &
    !is.na(IGBP_class) &
    is.finite(get(cgs_col))
]
grid[, IGBP_code := as.integer(IGBP_code)]
grid[, IGBP_class := as.character(IGBP_class)]
grid <- grid[IGBP_code %in% retained_igbp_codes]
grid[, w_area := cell_area_m2]

site_matches <- fread(site_matches_path)
site_matches <- site_matches[
  network == network_name &
    Reduce(`&`, lapply(variables, function(v) is.finite(get(v))))
]
if (!nrow(site_matches)) stop("No valid site matches for network: ", network_name)

# -----------------------------------------------------------------------------
# Assign MODIS cells to continents
# -----------------------------------------------------------------------------
modis_crs <- terra::crs(terra::rast(modis_reference_raster), proj = TRUE)
grid_sf <- sf::st_as_sf(grid[, .(x, y)], coords = c("x", "y"), crs = modis_crs, remove = FALSE)
grid_ll <- sf::st_coordinates(sf::st_transform(grid_sf, 4326))
grid[, `:=`(lon = grid_ll[, "X"], lat = grid_ll[, "Y"])]
rm(grid_sf, grid_ll)

cont_sf <- build_continent_polygons()
grid[, continent := assign_continent_nearest(.SD, cont_sf), .SDcols = c("lon", "lat")]
grid <- grid[continent %in% continents_keep]
grid[, continent := factor(continent, levels = continents_keep)]

# -----------------------------------------------------------------------------
# Continental RGS components
# -----------------------------------------------------------------------------
regional_centroids <- grid[
  ,
  c(
    .(
      area_weight_sum = sum(w_area, na.rm = TRUE),
      n_cells = .N
    ),
    lapply(.SD, weighted_mean, w = w_area)
  ),
  by = .(continent, IGBP_code, IGBP_class),
  .SDcols = variables
]

Z_regional_igbp <- whiten_with_baseline(
  regional_centroids[, ..variables],
  metadata$baseline_center,
  metadata$baseline_chol_upper
)
Z_sites <- whiten_with_baseline(
  site_matches[, ..variables],
  metadata$baseline_center,
  metadata$baseline_chol_upper
)
nn <- FNN::get.knnx(data = Z_sites, query = Z_regional_igbp, k = 1L)

isolation_dt <- regional_centroids[
  ,
  .(continent, IGBP_code, IGBP_class)
]
isolation_dt[, isolation_nearest_site := as.numeric(nn$nn.dist[, 1])]

regional_scores <- grid[
  ,
  {
    q <- weighted_quantile(get(cgs_col), w_area, c(0.5, 0.9, 0.95))
    .(
      n_cells = .N,
      area_weight_sum = sum(w_area, na.rm = TRUE),
      mean_CGS = weighted_mean(get(cgs_col), w_area),
      median_CGS = q[1],
      q90_CGS = q[2],
      q95_CGS = q[3]
    )
  },
  by = .(continent, IGBP_code, IGBP_class)
]

regional_scores <- merge(
  regional_scores,
  isolation_dt,
  by = c("continent", "IGBP_code", "IGBP_class"),
  all.x = TRUE,
  sort = FALSE
)

component_fits <- list(
  gap = fit_robust01(regional_scores$mean_CGS),
  isolation = fit_robust01(regional_scores$isolation_nearest_site)
)

regional_scores[, gap01 := apply_robust01(mean_CGS, component_fits$gap)]
regional_scores[, isolation01 := apply_robust01(isolation_nearest_site, component_fits$isolation)]
regional_scores[, RGS := rgs_score(gap01, isolation01)]

# -----------------------------------------------------------------------------
# Continental WUE exposure and IWUEI
# -----------------------------------------------------------------------------
wue_dt <- grid[
  ,
  {
    sig <- is.finite(WUE_slope_sig) & WUE_slope_sig != 0
    pos <- sig & WUE_slope_sig > 0
    neg <- sig & WUE_slope_sig < 0
    total_w <- sum(w_area, na.rm = TRUE)
    sig_w <- sum(w_area[sig], na.rm = TRUE)
    pos_w <- sum(w_area[pos], na.rm = TRUE)
    neg_w <- sum(w_area[neg], na.rm = TRUE)
    .(
      sig_WUE_area_share = sig_w / total_w,
      positive_sig_WUE_area_share = pos_w / total_w,
      negative_sig_WUE_area_share = neg_w / total_w,
      mean_abs_WUE_slope_sig = if (sig_w > 0) weighted_mean(abs(WUE_slope_sig[sig]), w_area[sig]) else 0,
      mean_WUE_slope_sig = if (sig_w > 0) weighted_mean(WUE_slope_sig[sig], w_area[sig]) else 0,
      median_WUE_slope_sig = if (sig_w > 0) weighted_median(WUE_slope_sig[sig], w_area[sig]) else 0,
      WUE_direction_balance = if ((pos_w + neg_w) > 0) (pos_w - neg_w) / (pos_w + neg_w) else 0
    )
  },
  by = .(continent, IGBP_code, IGBP_class)
]

fit_sig_area <- fit_upper01(wue_dt$sig_WUE_area_share)
fit_abs_slope <- fit_upper01(wue_dt$mean_abs_WUE_slope_sig)
wue_dt[, sig_WUE_area_share01 := apply_upper01(sig_WUE_area_share, fit_sig_area)]
wue_dt[, mean_abs_WUE_slope_sig01 := apply_upper01(mean_abs_WUE_slope_sig, fit_abs_slope)]
wue_dt[, WUE_exposure_index := sqrt(sig_WUE_area_share01 * mean_abs_WUE_slope_sig01)]

regional_scores <- merge(
  regional_scores,
  wue_dt,
  by = c("continent", "IGBP_code", "IGBP_class"),
  all.x = TRUE,
  sort = FALSE
)
regional_scores[, IWUEI := sqrt(RGS * WUE_exposure_index)]

regional_scores <- merge(regional_scores, igbp_abbrev, by = "IGBP_code", all.x = TRUE, sort = FALSE)
regional_scores[, network := network_name]
regional_scores[, rank_RGS := frank(-RGS, ties.method = "min"), by = continent]
regional_scores[, rank_IWUEI := frank(-IWUEI, ties.method = "min"), by = continent]

setorder(regional_scores, continent, rank_RGS, IGBP_code)

# -----------------------------------------------------------------------------
# Donut composition: top 5 plus Other, percentages relative to all PFTs
# -----------------------------------------------------------------------------
make_metric_donut <- function(dt, metric_col) {
  metric_label <- metric_col
  tmp <- copy(dt)
  tmp[, score := get(metric_col)]
  tmp[, total_score := sum(score, na.rm = TRUE), by = continent]
  tmp[, pct_total := 100 * score / pmax(total_score, 1e-12)]
  tmp[, rank_metric := frank(-score, ties.method = "first"), by = continent]

  top5 <- tmp[rank_metric <= 5]
  top5[, `:=`(
    metric = metric_label,
    display_group = IGBP_abbrev,
    is_other = FALSE
  )]

  other <- tmp[rank_metric > 5,
    .(
      score = sum(score, na.rm = TRUE),
      total_score = first(total_score),
      pct_total = sum(pct_total, na.rm = TRUE)
    ),
    by = continent
  ]
  other[, `:=`(
    network = network_name,
    IGBP_code = NA_integer_,
    IGBP_class = "Other retained IGBP classes",
    IGBP_abbrev = "Other",
    rank_metric = 6L,
    metric = metric_label,
    display_group = "Other",
    is_other = TRUE
  )]

  out <- rbindlist(
    list(
      top5[
        ,
        .(network, continent, metric, rank_metric, IGBP_code, IGBP_class, IGBP_abbrev,
          display_group, is_other, score, total_score, pct_total)
      ],
      other[
        ,
        .(network, continent, metric, rank_metric, IGBP_code, IGBP_class, IGBP_abbrev,
          display_group, is_other, score, total_score, pct_total)
      ]
    ),
    use.names = TRUE
  )
  setorder(out, continent, metric, rank_metric)
  out
}

donut_dt <- rbindlist(
  list(make_metric_donut(regional_scores, "RGS"), make_metric_donut(regional_scores, "IWUEI")),
  use.names = TRUE
)

scaling_reference <- rbindlist(
  list(
    data.table(
      score = "RGS",
      component = c("gap_mean_CGS", "isolation_nearest_site"),
      lower_bound = c(component_fits$gap$lo, component_fits$isolation$lo),
      upper_bound = c(component_fits$gap$hi, component_fits$isolation$hi),
      weight = NA_real_,
      formula = "sqrt(gap01 * isolation01)"
    ),
    data.table(
      score = "WUE_exposure_index",
      component = c("sig_WUE_area_share", "mean_abs_WUE_slope_sig"),
      lower_bound = c(0, 0),
      upper_bound = c(fit_sig_area$hi, fit_abs_slope$hi),
      weight = NA_real_,
      formula = "sqrt(min(component / upper_q95, 1) products)"
    ),
    data.table(
      score = "IWUEI",
      component = "RGS_and_WUE_exposure_index",
      lower_bound = NA_real_,
      upper_bound = NA_real_,
      weight = NA_real_,
      formula = "sqrt(RGS * WUE_exposure_index)"
    )
  ),
  use.names = TRUE,
  fill = TRUE
)

# -----------------------------------------------------------------------------
# Save outputs
# -----------------------------------------------------------------------------
fwrite(regional_scores, out_scores)
fwrite(donut_dt, out_donuts)
fwrite(scaling_reference, out_scaling)

cat("Saved continental RGS/IWUEI table:", out_scores, "\n")
cat("Saved continental donut composition table:", out_donuts, "\n")
cat("Saved continental scaling reference:", out_scaling, "\n")
cat("Top continental RGS/IWUEI classes:\n")
print(regional_scores[
  ,
  .(
    top_RGS = IGBP_abbrev[which.max(RGS)],
    top_IWUEI = IGBP_abbrev[which.max(IWUEI)],
    n_classes = .N
  ),
  by = continent
][order(continent)])
