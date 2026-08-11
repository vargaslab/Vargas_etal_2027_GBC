# =============================================================================
# IGBP integrated climate departure index: RGS and sigma climate departure exposure
#
# Purpose:
#   Build the V2 Figure 6 climate-departure synthesis using historical climate
#   departure instead of WUE exposure.
#
# Outputs:
#   - Results/Tables/IGBP/IGBP_sigma_departure_ICDI_by_network.csv
#   - Results/Tables/IGBP/IGBP_sigma_departure_ICDI_continent_FLUXNET_Shuttle.csv
#   - Results/Tables/IGBP/IGBP_sigma_departure_ICDI_continent_top5.csv
#   - Results/Tables/IGBP/IGBP_sigma_departure_ICDI_scaling_reference.csv
# =============================================================================

graphics.off()

suppressPackageStartupMessages({
  library(data.table)
  library(arrow)
  library(dplyr)
  library(sf)
  library(rnaturalearth)
  library(terra)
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

fit_upper01 <- function(v) {
  # Exposure components are naturally non-negative. Scale them to [0, 1] using
  # the 95th percentile so one extreme land-cover class does not dominate the index.
  v <- v[is.finite(v)]
  if (!length(v)) return(list(hi = NA_real_))
  hi <- as.numeric(stats::quantile(v, 0.95, na.rm = TRUE))
  if (!is.finite(hi) || hi <= 0) {
    hi <- max(v, na.rm = TRUE)
  }
  list(hi = hi)
}

apply_upper01 <- function(v, fit) {
  if (!is.finite(fit$hi) || fit$hi <= 0) {
    return(rep(0, length(v)))
  }
  pmax(0, pmin(1, v / fit$hi))
}

build_continent_polygons <- function() {
  # Collapse country polygons into six broad continents used throughout the
  # continental summaries.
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
  # Assign every grid cell to its nearest continent polygon. This keeps coastal
  # MODIS cells from being dropped because of small polygon/raster mismatches.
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

make_metric_donut <- function(dt, metric_col, network_name) {
  # Convert class-level scores into top-five plus Other composition tables for
  # the horizontal stacked bars in Figure 6.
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

base_dir <- find_project_root()
cgs_parquet_dir <- file.path(base_dir, "Results", "CGS", "df_GPP_ET_IGBP_CGS_mahalanobis_5km_parquet")
modis_reference_raster <- file.path(base_dir, "Data", "MODIS", "MODIS_GPP_5km_2000_2021.tif")
rgs_table <- file.path(base_dir, "Results", "Tables", "IGBP", "IGBP_representation_gap_by_network.csv")
continent_rgs_table <- file.path(base_dir, "Results", "Tables", "IGBP", "IGBP_continent_RGS_IWUEI_FLUXNET_Shuttle.csv")
analog_path <- file.path(base_dir, "Results", "Figure4", "Figure4_terraclimate_historical_baseline_sigma_analog_0p5deg.csv")
threshold_path <- file.path(base_dir, "Results", "Figure4", "Figure4_terraclimate_historical_baseline_sigma_analog_thresholds.csv")
out_dir <- file.path(base_dir, "Results", "Tables", "IGBP")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

out_by_network <- file.path(out_dir, "IGBP_sigma_departure_ICDI_by_network.csv")
out_continent <- file.path(out_dir, "IGBP_sigma_departure_ICDI_continent_FLUXNET_Shuttle.csv")
out_donuts <- file.path(out_dir, "IGBP_sigma_departure_ICDI_continent_top5.csv")
out_scaling <- file.path(out_dir, "IGBP_sigma_departure_ICDI_scaling_reference.csv")

baseline_network <- "FLUXNET_Shuttle"
continents_keep <- c("North America", "South America", "Europe", "Africa", "Asia", "Oceania")
retained_igbp_codes <- c(1:12, 14)

igbp_abbrev <- data.table(
  IGBP_code = c(1L, 2L, 3L, 4L, 5L, 6L, 7L, 8L, 9L, 10L, 11L, 12L, 14L),
  IGBP_abbrev = c("ENF", "EBF", "DNF", "DBF", "MF", "CSH", "OSH", "WSA", "SAV", "GRA", "WET", "CRO", "CNV")
)

for (p in c(cgs_parquet_dir, rgs_table, continent_rgs_table, analog_path, threshold_path, modis_reference_raster)) {
  if (grepl("[.]csv$|[.]tif$", p) && !file.exists(p)) stop("Missing required file: ", p)
  if (!grepl("[.]csv$|[.]tif$", p) && !dir.exists(p)) stop("Missing required directory: ", p)
}

cat("Loading climate-departure table and threshold...\n")
threshold_dt <- fread(threshold_path)
departure_threshold <- threshold_dt[intensity_class == "Top 50%", sigma_dissimilarity_threshold][1]
if (!is.finite(departure_threshold)) stop("Missing Top 50% climate-departure threshold.")

analog <- fread(analog_path)
analog <- analog[
  variable_set == "MAT_PPT_VPD" &
    direction == "reverse_modern_to_historical" &
    is.finite(x) & is.finite(y) &
    is.finite(nearest_sigma_dissimilarity)
]
analog_grid <- terra::rast(
  nrows = 360,
  ncols = 720,
  xmin = -180,
  xmax = 180,
  ymin = -90,
  ymax = 90,
  crs = "EPSG:4326"
)
analog[, analog_cell := terra::cellFromXY(analog_grid, cbind(x, y))]
# The analog table can contain more than one row per 0.5-degree cell after
# upstream joins; collapse duplicates before joining to the 5 km MODIS grid.
analog <- analog[
  !is.na(analog_cell),
  .(nearest_sigma_dissimilarity = mean(nearest_sigma_dissimilarity, na.rm = TRUE)),
  by = analog_cell
]

cat("Loading MODIS/IGBP grid and joining climate departure...\n")
grid <- arrow::open_dataset(cgs_parquet_dir) |>
  dplyr::select(x, y, IGBP_code, IGBP_class, cell_area_m2) |>
  dplyr::collect()
setDT(grid)
grid <- grid[
  is.finite(x) & is.finite(y) &
    is.finite(IGBP_code) & !is.na(IGBP_class) &
    is.finite(cell_area_m2) & cell_area_m2 > 0
]
grid[, IGBP_code := as.integer(IGBP_code)]
grid[, IGBP_class := as.character(IGBP_class)]
grid <- grid[IGBP_code %in% retained_igbp_codes]
grid[, w_area := cell_area_m2]

modis_crs <- terra::crs(terra::rast(modis_reference_raster), proj = TRUE)
# Transform native MODIS coordinates to lon/lat only for joining to the
# TerraClimate analog grid and continent polygons. MODIS rasters are not
# reprojected or resampled.
grid_sf <- sf::st_as_sf(grid[, .(x, y)], coords = c("x", "y"), crs = modis_crs, remove = FALSE)
grid_ll <- sf::st_coordinates(sf::st_transform(grid_sf, 4326))
grid[, `:=`(lon = grid_ll[, "X"], lat = grid_ll[, "Y"])]
rm(grid_sf, grid_ll)

grid[, analog_cell := terra::cellFromXY(analog_grid, cbind(lon, lat))]
grid <- merge(grid, analog, by = "analog_cell", all.x = FALSE, sort = FALSE)
grid <- grid[is.finite(nearest_sigma_dissimilarity)]
grid[, high_climate_departure := nearest_sigma_dissimilarity >= departure_threshold]

cat("Computing global IGBP climate-departure exposure...\n")
# Exposure combines how much of each land-cover class lies in high climate-departure cells
# with the mean sigma magnitude inside those high-departure cells.
departure_dt <- grid[
  ,
  {
    total_w <- sum(w_area, na.rm = TRUE)
    high_w <- sum(w_area[high_climate_departure], na.rm = TRUE)
    .(
      climate_departure_total_area_weight = total_w,
      high_climate_departure_area_share = high_w / total_w,
      mean_climate_departure_z = weighted_mean(nearest_sigma_dissimilarity, w_area),
      mean_high_climate_departure_z = if (high_w > 0) weighted_mean(nearest_sigma_dissimilarity[high_climate_departure], w_area[high_climate_departure]) else 0,
      median_climate_departure_z = weighted_quantile(nearest_sigma_dissimilarity, w_area, 0.5),
      q95_climate_departure_z = weighted_quantile(nearest_sigma_dissimilarity, w_area, 0.95)
    )
  },
  by = .(IGBP_code, IGBP_class)
]

fit_departure_area <- fit_upper01(departure_dt$high_climate_departure_area_share)
fit_departure_mag <- fit_upper01(departure_dt$mean_high_climate_departure_z)
departure_dt[, high_climate_departure_area_share01 := apply_upper01(high_climate_departure_area_share, fit_departure_area)]
departure_dt[, mean_high_climate_departure_z01 := apply_upper01(mean_high_climate_departure_z, fit_departure_mag)]
departure_dt[, climate_departure_exposure_index := sqrt(high_climate_departure_area_share01 * mean_high_climate_departure_z01)]

rgs_dt <- merge(fread(rgs_table), igbp_abbrev, by = "IGBP_code", all.x = TRUE, sort = FALSE)
ids_dt <- merge(rgs_dt, departure_dt, by = c("IGBP_code", "IGBP_class"), all.x = TRUE, sort = FALSE)
ids_dt[, ICDI := sqrt(RGS * climate_departure_exposure_index)]
ids_dt[, rank_ICDI_within_network := frank(-ICDI, ties.method = "min"), by = network]
setorder(ids_dt, network, rank_ICDI_within_network, IGBP_code)

cat("Assigning continents and computing regional climate-departure exposure...\n")
cont_sf <- build_continent_polygons()
grid[, continent := assign_continent_nearest(.SD, cont_sf), .SDcols = c("lon", "lat")]
grid <- grid[continent %in% continents_keep]
grid[, continent := as.character(continent)]

regional_departure <- grid[
  ,
  {
    total_w <- sum(w_area, na.rm = TRUE)
    high_w <- sum(w_area[high_climate_departure], na.rm = TRUE)
    .(
      climate_departure_total_area_weight = total_w,
      high_climate_departure_area_share = high_w / total_w,
      mean_climate_departure_z = weighted_mean(nearest_sigma_dissimilarity, w_area),
      mean_high_climate_departure_z = if (high_w > 0) weighted_mean(nearest_sigma_dissimilarity[high_climate_departure], w_area[high_climate_departure]) else 0,
      median_climate_departure_z = weighted_quantile(nearest_sigma_dissimilarity, w_area, 0.5),
      q95_climate_departure_z = weighted_quantile(nearest_sigma_dissimilarity, w_area, 0.95)
    )
  },
  by = .(continent, IGBP_code, IGBP_class)
]

# Regional exposure uses the same definition as the global exposure but scales
# over all continent-land-cover combinations, making continental bars comparable.
fit_regional_area <- fit_upper01(regional_departure$high_climate_departure_area_share)
fit_regional_mag <- fit_upper01(regional_departure$mean_high_climate_departure_z)
regional_departure[, high_climate_departure_area_share01 := apply_upper01(high_climate_departure_area_share, fit_regional_area)]
regional_departure[, mean_high_climate_departure_z01 := apply_upper01(mean_high_climate_departure_z, fit_regional_mag)]
regional_departure[, climate_departure_exposure_index := sqrt(high_climate_departure_area_share01 * mean_high_climate_departure_z01)]

continent_rgs <- fread(continent_rgs_table)
continent_rgs <- continent_rgs[network == baseline_network]
regional_ids <- merge(
  continent_rgs,
  regional_departure,
  by = c("continent", "IGBP_code", "IGBP_class"),
  all.x = TRUE,
  sort = FALSE,
  suffixes = c("", "_departure")
)
regional_ids <- merge(regional_ids, igbp_abbrev, by = "IGBP_code", all.x = TRUE, sort = FALSE, suffixes = c("", "_lookup"))
# Continental ICDI combines continent-specific RGS from Code/02_core_metrics/04
# with continent-specific climate-departure exposure from this script.
regional_ids[, ICDI := sqrt(RGS * climate_departure_exposure_index)]
regional_ids[, rank_ICDI := frank(-ICDI, ties.method = "min"), by = continent]
setorder(regional_ids, continent, rank_ICDI, IGBP_code)

donut_dt <- make_metric_donut(regional_ids, "ICDI", baseline_network)

scaling_reference <- rbindlist(
  list(
    data.table(
      score = "climate_departure_exposure_index_global",
      component = c("high_climate_departure_area_share", "mean_high_climate_departure_z"),
      lower_bound = c(0, 0),
      upper_q95 = c(fit_departure_area$hi, fit_departure_mag$hi),
      threshold_reference = "Top 50% global land climate departure",
      sigma_dissimilarity_threshold = departure_threshold,
      formula = "sqrt(min(component / upper_q95, 1) products)"
    ),
    data.table(
      score = "climate_departure_exposure_index_continental",
      component = c("high_climate_departure_area_share", "mean_high_climate_departure_z"),
      lower_bound = c(0, 0),
      upper_q95 = c(fit_regional_area$hi, fit_regional_mag$hi),
      threshold_reference = "Top 50% global land climate departure",
      sigma_dissimilarity_threshold = departure_threshold,
      formula = "sqrt(min(component / upper_q95, 1) products)"
    ),
    data.table(
      score = "ICDI",
      component = "RGS_and_climate_departure_exposure_index",
      lower_bound = NA_real_,
      upper_q95 = NA_real_,
      threshold_reference = "Top 50% global land climate departure",
      sigma_dissimilarity_threshold = departure_threshold,
      formula = "sqrt(RGS * climate_departure_exposure_index)"
    )
  ),
  use.names = TRUE,
  fill = TRUE
)

fwrite(ids_dt, out_by_network)
fwrite(regional_ids, out_continent)
fwrite(donut_dt, out_donuts)
fwrite(scaling_reference, out_scaling)

cat("Saved IGBP climate-departure ICDI table:", out_by_network, "\n")
cat("Saved continental climate-departure ICDI table:", out_continent, "\n")
cat("Saved continental ICDI composition table:", out_donuts, "\n")
cat("Saved ICDI scaling reference:", out_scaling, "\n")
cat("Top FLUXNET_Shuttle ICDI classes:\n")
print(ids_dt[
  network == baseline_network,
  .(rank_ICDI_within_network, IGBP_abbrev, IGBP_class, RGS, climate_departure_exposure_index, ICDI)
][order(rank_ICDI_within_network)])
cat("Top continental ICDI classes:\n")
print(regional_ids[
  ,
  .(
    top_ICDI = IGBP_abbrev[which.max(ICDI)],
    n_classes = .N
  ),
  by = continent
][order(continent)])
