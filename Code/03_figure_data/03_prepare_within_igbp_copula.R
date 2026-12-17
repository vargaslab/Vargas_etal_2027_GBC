# =============================================================================
# Within-IGBP copula diagnostic: Figure 2 probability differences within IGBP classes
#
# Global percentile coordinates and accepted site matches are kept identical to
# main Figure 2. Bin probabilities are normalized separately within each IGBP
# class, for the area-weighted reference and each site's compilation. Thus these
# panels describe functional composition within a class, not its overall share
# of the network. The summary also reports the latter explicitly.
#
# Run from the project root:
# Rscript Code/03_figure_data/03_prepare_within_igbp_copula.R
# =============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(arrow)
  library(dplyr)
  library(FNN)
})

args_full <- commandArgs(trailingOnly = FALSE)
script_arg <- grep("^--file=", args_full, value = TRUE)
root_candidates <- c(getwd(), if (length(script_arg)) {
  file.path(dirname(sub("^--file=", "", script_arg[1])), "..", "..")
})
root_candidates <- unique(normalizePath(root_candidates, mustWork = TRUE))
root_hits <- root_candidates[dir.exists(file.path(root_candidates, "Code")) &
                              dir.exists(file.path(root_candidates, "Data"))]
if (!length(root_hits)) stop("Cannot locate the project root.")
base_dir <- root_hits[1]
out_dir <- file.path(base_dir, "Results", "Figures_supplementary", "Within_IGBP_copula")
cache_dir <- file.path(base_dir, "Results", "Intermediate", "Within_IGBP_copula")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)

grid_path <- file.path(base_dir, "Results", "MODIS", "df_GPP_ET_IGBP_WUE_5km_parquet")
site_path <- file.path(base_dir, "Results", "Figures_main", "Figure2_MODIS_network_copula_GPP_ET_site_matches.csv")
main_cache <- file.path(base_dir, "Results", "Intermediate", "Figure2_copula", "figure2_copula_prepared_data.rds")
if (!all(file.exists(c(site_path, main_cache))) || !dir.exists(grid_path)) {
  stop("Run the main Figure 2 preparation before this script.")
}

data.table::setDTthreads(4L)
arrow::set_cpu_count(4L)
n_bins <- 10L
n_simulations <- 10000L
seed <- 20261117L
networks <- c("FLUXNET_2015", "FLUXNET_Shuttle", "FLUXNET_H")
classes <- data.table(
  IGBP_code = c(1:12, 14L),
  IGBP_abbrev = c("ENF", "EBF", "DNF", "DBF", "MF", "CSH", "OSH", "WSA", "SAV", "GRA", "WET", "CRO", "CNV"),
  IGBP_class = c("Evergreen needleleaf forests", "Evergreen broadleaf forests",
    "Deciduous needleleaf forests", "Deciduous broadleaf forests", "Mixed forests",
    "Closed shrublands", "Open shrublands", "Woody savannas", "Savannas",
    "Grasslands", "Permanent wetlands", "Croplands", "Cropland/natural vegetation mosaics")
)

# Match the existing Figure 2 weighted empirical CDF and bin-edge conventions.
# Percentiles are estimated ONCE from its full global reference, before class
# filtering. They are never recomputed within an IGBP class or site compilation.
make_weighted_benchmark <- function(values, weights) {
  ord <- order(values)
  data.table(value = values[ord], cdf = cumsum(weights[ord]) / sum(weights))
}
cdf_transform <- function(values, benchmark) {
  idx <- findInterval(values, benchmark$value, rightmost.closed = TRUE)
  out <- numeric(length(values))
  has_value <- idx > 0
  out[has_value] <- benchmark$cdf[idx[has_value]]
  out
}
bin_index <- function(x) pmin(n_bins, pmax(1L, ceiling(x * n_bins)))
functional_group <- function(x) fifelse(x <= 0.25, "Low", fifelse(x >= 0.75, "High", "Intermediate"))

message("Reading the unchanged global Figure 2 reference...")
grid <- arrow::open_dataset(grid_path) |>
  dplyr::select(x, y, GPP, ET, IGBP_code, cell_area_m2) |>
  dplyr::collect()
setDT(grid)
grid <- grid[is.finite(x) & is.finite(y) & is.finite(GPP) & is.finite(ET) &
               is.finite(cell_area_m2) & cell_area_m2 > 0]
grid[, grid_id := .I]
global_area <- sum(grid$cell_area_m2)

for (variable in c("GPP", "ET")) {
  benchmark <- make_weighted_benchmark(grid[[variable]], grid$cell_area_m2)
  grid[, (paste0(variable, "_pct")) := cdf_transform(get(variable), benchmark)]
  rm(benchmark)
}
grid[, `:=`(x_bin = bin_index(ET_pct), y_bin = bin_index(GPP_pct))]
grid[, bin_id := (y_bin - 1L) * n_bins + x_bin]
stopifnot(all(grid$GPP_pct >= 0 & grid$GPP_pct <= 1), all(grid$ET_pct >= 0 & grid$ET_pct <= 1))

sites_all <- fread(site_path)
sites <- sites_all[include_in_copula == TRUE & network %in% networks &
                     is.finite(GPP_pct) & is.finite(ET_pct)]
# Arrow fragment scanning can reorder rows across sessions. Cached grid_id values
# are therefore not portable row offsets. Locate the ALREADY MATCHED centroids,
# without changing which grid cell, site values, or 25-km inclusion rule was used.
centroid_match <- FNN::get.knnx(
  as.matrix(grid[, .(x, y)]), as.matrix(sites[, .(grid_x, grid_y)]), k = 1L)
stopifnot(max(centroid_match$nn.dist) < 1e-5)
sites[, reference_grid_id := centroid_match$nn.index[, 1]]
matched_grid <- grid[sites$reference_grid_id]
checks <- data.table(
  check = c("matched_GPP", "matched_ET", "matched_x", "matched_y", "global_GPP_percentiles", "global_ET_percentiles", "IGBP_assignment"),
  max_absolute_difference = c(
    max(abs(matched_grid$GPP - sites$GPP)), max(abs(matched_grid$ET - sites$ET)),
    max(abs(matched_grid$x - sites$grid_x)), max(abs(matched_grid$y - sites$grid_y)),
    max(abs(matched_grid$GPP_pct - sites$GPP_pct)), max(abs(matched_grid$ET_pct - sites$ET_pct)),
    max(abs(matched_grid$IGBP_code - sites$IGBP_code), na.rm = TRUE)
  )
)
checks[, tolerance := c(1e-10, 1e-10, 1e-5, 1e-5, 1e-10, 1e-10, 0)]
print(checks)
stopifnot(all(checks$max_absolute_difference <= checks$tolerance))
sites[, `:=`(x_bin = bin_index(ET_pct), y_bin = bin_index(GPP_pct))]
sites[, bin_id := (y_bin - 1L) * n_bins + x_bin]

global_bins <- grid[, .(reference_area = sum(cell_area_m2)), by = .(x_bin, y_bin)]
global_bins[, probability := reference_area / global_area]
original <- readRDS(main_cache)
main_bins <- as.data.table(original$plot_bins)[panel_id == "MODIS", .(x_bin, y_bin, original_probability = probability)]
global_check <- merge(main_bins, global_bins, by = c("x_bin", "y_bin"), all = TRUE)
global_check[is.na(probability), probability := 0]
stopifnot(!anyNA(global_check$original_probability))
checks <- rbind(checks, data.table(check = "global_reference_bin_probabilities", max_absolute_difference = max(abs(global_check$probability - global_check$original_probability)), tolerance = 1e-10))
stopifnot(tail(checks$max_absolute_difference, 1) < 1e-10)

# All 100 bins are retained. Unsupported reference bins are distinct from bins
# with class support but no sites. For n=0 conditional probabilities are undefined.
references <- grid[IGBP_code %in% classes$IGBP_code,
  .(reference_area_m2 = sum(cell_area_m2), reference_n_cells = .N),
  by = .(IGBP_code, bin_id, x_bin, y_bin)]
reference_totals <- references[, .(class_area_m2 = sum(reference_area_m2), class_n_cells = sum(reference_n_cells)), by = IGBP_code]
reference_bins <- merge(CJ(IGBP_code = classes$IGBP_code, bin_id = 1:(n_bins^2)), references,
                        by = c("IGBP_code", "bin_id"), all.x = TRUE)
reference_bins[is.na(reference_area_m2), `:=`(reference_area_m2 = 0, reference_n_cells = 0L)]
reference_bins[, `:=`(x_bin = ((bin_id - 1L) %% n_bins) + 1L, y_bin = ((bin_id - 1L) %/% n_bins) + 1L)]
reference_bins <- merge(reference_bins, reference_totals, by = "IGBP_code")
reference_bins[, reference_probability := reference_area_m2 / class_area_m2]

site_totals_global <- sites[, .(global_n_sites = .N), by = network]
counts <- sites[IGBP_code %in% classes$IGBP_code,
  .(n_sites = .N, n_unique_cells = uniqueN(grid_id), n_unique_site_ids = uniqueN(Site_ID)), by = .(network, IGBP_code)]
counts <- merge(CJ(network = networks, IGBP_code = classes$IGBP_code), counts,
                by = c("network", "IGBP_code"), all.x = TRUE)
for (column in c("n_sites", "n_unique_cells", "n_unique_site_ids")) set(counts, which(is.na(counts[[column]])), column, 0L)
counts <- merge(counts, site_totals_global, by = "network")
counts <- merge(counts, reference_totals, by = "IGBP_code")
counts[, `:=`(global_reference_area_share = class_area_m2 / global_area, global_site_share = n_sites / global_n_sites)]
counts[, class_sampling_ratio := global_site_share / global_reference_area_share]

site_bins <- sites[IGBP_code %in% classes$IGBP_code, .(n_bin_sites = .N), by = .(network, IGBP_code, bin_id)]
bins <- merge(CJ(network = networks, IGBP_code = classes$IGBP_code, bin_id = 1:(n_bins^2)), site_bins,
              by = c("network", "IGBP_code", "bin_id"), all.x = TRUE)
bins[is.na(n_bin_sites), n_bin_sites := 0L]
bins <- merge(bins, reference_bins, by = c("IGBP_code", "bin_id"))
bins <- merge(bins, counts[, .(network, IGBP_code, n_sites, n_unique_cells)], by = c("network", "IGBP_code"))
bins[, `:=`(site_probability = fifelse(n_sites > 0, n_bin_sites / n_sites, NA_real_),
             ET_pct_mid = (x_bin - 0.5) / n_bins, GPP_pct_mid = (y_bin - 0.5) / n_bins)]
bins[, delta_percentage_points := 100 * (site_probability - reference_probability)]
bins[, plot_delta_percentage_points := fifelse(reference_n_cells > 0, delta_percentage_points, NA_real_)]
stopifnot(!any(bins$n_bin_sites > 0 & bins$reference_n_cells == 0))

# Same multinomial conditional sampling null as Figure 2, now restricted to the
# class and its observed site count. BH adjustment covers all non-empty panels.
set.seed(seed)
stats <- rbindlist(lapply(classes$IGBP_code, function(code) {
  rbindlist(lapply(networks, function(compilation) {
    b <- bins[IGBP_code == code & network == compilation][order(bin_id)]
    n <- unique(b$n_sites)
    if (!n) return(data.table(IGBP_code = code, network = compilation, TV = NA_real_, p_value = NA_real_, null_TV_median = NA_real_, null_TV_q95 = NA_real_))
    tv <- 0.5 * sum(abs(b$site_probability - b$reference_probability))
    null <- stats::rmultinom(n_simulations, size = n, prob = b$reference_probability) / n
    null_tv <- 0.5 * colSums(abs(null - b$reference_probability))
    data.table(IGBP_code = code, network = compilation, TV = tv,
      p_value = (1 + sum(null_tv >= tv)) / (n_simulations + 1),
      null_TV_median = median(null_tv), null_TV_q95 = as.numeric(quantile(null_tv, 0.95)))
  }))
}))
stats[, q_value_BH := p.adjust(p_value, method = "BH")]
stats[, `:=`(n_simulations = n_simulations, seed = seed,
  test_method = "Within-class area-weighted reference multinomial draws conditional on site count; BH over non-empty panels")]
summary <- merge(counts, stats, by = c("IGBP_code", "network"))
summary <- merge(summary, classes, by = "IGBP_code")
bins <- merge(bins, classes, by = "IGBP_code")

# Companion summaries link broad functional categories to land cover. Thresholds
# follow the quartile guides in Figure 2, applied to the SAME global percentiles.
grid[, `:=`(GPP_group = functional_group(GPP_pct), ET_group = functional_group(ET_pct))]
sites[, `:=`(GPP_group = functional_group(GPP_pct), ET_group = functional_group(ET_pct))]
region_reference <- grid[IGBP_code %in% classes$IGBP_code,
  .(region_reference_area_m2 = sum(cell_area_m2)), by = .(IGBP_code, GPP_group, ET_group)]
region_sites <- sites[IGBP_code %in% classes$IGBP_code,
  .(region_n_sites = .N), by = .(network, IGBP_code, GPP_group, ET_group)]
levels_region <- c("Low", "Intermediate", "High")
regions <- merge(CJ(network = networks, IGBP_code = classes$IGBP_code,
                     GPP_group = levels_region, ET_group = levels_region), region_reference,
                 by = c("IGBP_code", "GPP_group", "ET_group"), all.x = TRUE)
regions <- merge(regions, region_sites, by = c("network", "IGBP_code", "GPP_group", "ET_group"), all.x = TRUE)
regions[is.na(region_n_sites), region_n_sites := 0L]
regions[is.na(region_reference_area_m2), region_reference_area_m2 := 0]
regions <- merge(regions, counts[, .(network, IGBP_code, n_sites, global_n_sites, class_area_m2)], by = c("network", "IGBP_code"))
regions[, `:=`(reference_probability = region_reference_area_m2 / class_area_m2,
  site_probability = fifelse(n_sites > 0, region_n_sites / n_sites, NA_real_),
  reference_global_area_share = region_reference_area_m2 / global_area,
  site_global_share = region_n_sites / global_n_sites)]
regions[, `:=`(delta_percentage_points = 100 * (site_probability - reference_probability),
  site_to_reference_ratio = fifelse(reference_probability > 0, site_probability / reference_probability, NA_real_),
  global_share_delta_percentage_points = 100 * (site_global_share - reference_global_area_share))]
regions <- merge(regions, classes, by = "IGBP_code")

# Scientific checks exercise normalization, zero-site behavior, and consistency
# with the existing all-site Figure 2, rather than only checking file creation.
normalization <- bins[, .(reference_sum = sum(reference_probability), site_sum = if (unique(n_sites) > 0) sum(site_probability) else NA_real_,
                         delta_sum = if (unique(n_sites) > 0) sum(delta_percentage_points) else NA_real_), by = .(network, IGBP_code)]
stopifnot(max(abs(normalization$reference_sum - 1)) < 1e-10,
          max(abs(normalization$site_sum - 1), na.rm = TRUE) < 1e-10,
          max(abs(normalization$delta_sum), na.rm = TRUE) < 1e-8,
          nrow(bins) == length(networks) * nrow(classes) * n_bins^2,
          nrow(regions) == length(networks) * nrow(classes) * 9L,
          all(is.na(bins[n_sites == 0]$site_probability)),
          all(is.na(bins[n_sites == 0]$delta_percentage_points)),
          all(summary$TV[is.finite(summary$TV)] >= 0 & summary$TV[is.finite(summary$TV)] <= 1 + 1e-12))
region_normalization <- regions[, .(reference_sum = sum(reference_probability), site_sum = if (unique(n_sites) > 0) sum(site_probability) else NA_real_), by = .(network, IGBP_code)]
stopifnot(max(abs(region_normalization$reference_sum - 1)) < 1e-10,
          max(abs(region_normalization$site_sum - 1), na.rm = TRUE) < 1e-10)

setorder(summary, IGBP_code, network)
setorder(bins, IGBP_code, network, bin_id)
setorder(regions, IGBP_code, network, GPP_group, ET_group)
fwrite(bins, file.path(out_dir, "WithinIGBP_copula_difference_bins.csv"))
fwrite(summary, file.path(out_dir, "WithinIGBP_copula_summary.csv"))
fwrite(regions, file.path(out_dir, "WithinIGBP_functional_categories.csv"))
fwrite(checks, file.path(out_dir, "WithinIGBP_main_figure2_consistency_checks.csv"))
fwrite(normalization, file.path(out_dir, "WithinIGBP_probability_checks.csv"))
fwrite(sites_all[, .(n_input = .N, n_accepted = sum(include_in_copula)), by = network],
       file.path(out_dir, "WithinIGBP_site_domain.csv"))
fwrite(data.table(input = c(site_path, main_cache), md5 = unname(tools::md5sum(c(site_path, main_cache)))),
       file.path(out_dir, "WithinIGBP_source_fingerprints.csv"))
saveRDS(list(bins = bins, summary = summary, regions = regions, classes = classes,
             networks = networks, n_bins = n_bins, n_simulations = n_simulations, seed = seed,
             global_area_m2 = global_area, n_global_grid_cells = nrow(grid),
             consistency_checks = checks),
        file.path(cache_dir, "within_igbp_copula_prepared_data.rds"))
capture.output(sessionInfo(), file = file.path(out_dir, "WithinIGBP_sessionInfo.txt"))
message("Prepared 13 IGBP classes and 39 panels. Largest absolute difference: ",
        round(max(abs(bins$delta_percentage_points), na.rm = TRUE), 2), " percentage points.")
print(summary[, .(IGBP_abbrev, network, n_sites, n_unique_cells, TV, p_value, q_value_BH)])
print(checks)
