# =============================================================================
# Prepare Figure 2 and Supplementary Figure 2 copula data
#
# Purpose:
#   Compare the joint GPP-ET representativeness of FLUXNET networks in a
#   global MODIS percentile space. ET is mapped to the global area-weighted
#   MODIS ET empirical CDF and GPP is mapped to the global area-weighted MODIS
#   GPP empirical CDF.
#
#   This is a representativeness copula rather than a pure within-network
#   dependence copula: network pixels are evaluated against the global MODIS
#   marginal distributions.
#
#   Outputs:
#     - Network minus MODIS probability in ET-GPP percentile bins.
#   Supplementary Figure 2:
#     - Raw MODIS/network copula density in the same ET-GPP percentile bins.
#
# Inputs:
#   - Results/MODIS/df_GPP_ET_IGBP_WUE_5km_parquet
#   - Results/Tables/Sites/fluxnet_site_networks_projected_modis_5km.csv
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
source(file.path(base_dir, "Code", "00_config", "01_figure_export_helpers.R"))
modis_dir <- file.path(base_dir, "Results", "MODIS")
site_dir <- file.path(base_dir, "Results", "Tables", "Sites")
fig_dir <- file.path(base_dir, "Results", "Figures_main")
supp_fig_dir <- file.path(base_dir, "Results", "Figures_supplementary")

dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(supp_fig_dir, recursive = TRUE, showWarnings = FALSE)

grid_parquet_dir <- file.path(modis_dir, "df_GPP_ET_IGBP_WUE_5km_parquet")
site_network_path <- file.path(site_dir, "fluxnet_site_networks_projected_modis_5km.csv")

out_tiff <- file.path(supp_fig_dir, "Supplementary_Figure2_MODIS_network_copula_GPP_ET_density.tiff")
out_diff_tiff <- file.path(fig_dir, "Figure2_MODIS_network_copula_GPP_ET_difference.tiff")
out_bins <- file.path(supp_fig_dir, "Supplementary_Figure2_MODIS_network_copula_GPP_ET_density_bins.csv")
out_diff_bins <- file.path(fig_dir, "Figure2_MODIS_network_copula_GPP_ET_difference_bins.csv")
out_site_matches <- file.path(fig_dir, "Figure2_MODIS_network_copula_GPP_ET_site_matches.csv")
out_summary <- file.path(fig_dir, "Figure2_MODIS_network_copula_GPP_ET_summary.csv")
out_tests <- file.path(fig_dir, "Figure2_MODIS_network_copula_GPP_ET_TV_simulation_tests.csv")

# -----------------------------------------------------------------------------
# Settings
# -----------------------------------------------------------------------------
data.table::setDTthreads(8L)
arrow::set_cpu_count(8L)

# Old 0.25 degree tolerance was approximately 25-28 km. Keep an equivalent
# conservative tolerance for nearest valid native 5 km MODIS cells.
max_match_distance_m <- 25000
n_plot_bins <- 10L
n_metric_bins <- 10L
n_tv_simulations <- 10000L
tv_seed <- 20260514L

network_info <- data.table(
  network = c("FLUXNET_2015", "FLUXNET_Shuttle", "FLUXNET_H"),
  network_label = c("FLUXNET_2015", "FLUXNET_Shuttle", "FLUXNET_H")
)

panel_info <- rbind(
  data.table(
    panel_id = "MODIS",
    source = "MODIS",
    network = NA_character_,
    panel_label = "MODIS benchmark"
  ),
  network_info[, .(
    panel_id = network,
    source = "network_sites",
    network,
    panel_label = network_label
  )],
  use.names = TRUE
)
panel_info[, panel := paste0("(", letters[seq_len(.N)], ")")]

# -----------------------------------------------------------------------------
# Helpers
# -----------------------------------------------------------------------------
normalize_lon <- function(lon) ((lon + 180) %% 360) - 180

norm_site_coords <- function(dt, filename) {
  nms <- names(dt)

  if (!"Site ID" %in% nms) {
    stop(filename, " is missing column: Site ID")
  }
  if (!all(c("X_fluxnet", "Y_fluxnet") %in% nms)) {
    stop(filename, " is missing X_fluxnet/Y_fluxnet coordinate columns.")
  }

  out <- dt[, .(
    site_row = .I,
    Site_ID = trimws(as.character(`Site ID`)),
    X_fluxnet = as.numeric(X_fluxnet),
    Y_fluxnet = as.numeric(Y_fluxnet)
  )]
  out <- out[Site_ID != "" & !is.na(Site_ID)]

  # Current project files store X_fluxnet as latitude and Y_fluxnet as longitude.
  # The swap check keeps the script robust if a future file uses lon/lat order.
  out[, `:=`(lat = X_fluxnet, lon = Y_fluxnet)]
  if (max(abs(out$lat), na.rm = TRUE) > 90 &&
      max(abs(out$lon), na.rm = TRUE) <= 90) {
    out[, `:=`(lon = X_fluxnet, lat = Y_fluxnet)]
  }

  out[, lon := normalize_lon(lon)]
  out <- out[is.finite(lon) & is.finite(lat)]
  out[, .(site_row, Site_ID, lon, lat)]
}

make_weighted_benchmark <- function(values, weights) {
  ok <- is.finite(values) & is.finite(weights) & weights > 0
  values <- values[ok]
  weights <- weights[ok]

  if (!length(values)) {
    stop("Cannot build a benchmark from zero finite values.")
  }

  ord <- order(values)
  values <- values[ord]
  weights <- weights[ord]

  data.table(
    value = values,
    cdf = cumsum(weights) / sum(weights)
  )
}

cdf_transform <- function(values, benchmark) {
  out <- rep(NA_real_, length(values))
  ok <- is.finite(values)
  idx <- findInterval(values[ok], benchmark$value, rightmost.closed = TRUE)
  out[ok] <- fifelse(idx > 0, benchmark$cdf[idx], 0)
  out
}

make_copula_bins <- function(et_pct, gpp_pct, n_bins) {
  data.table(
    x_bin = pmin(n_bins, pmax(1L, ceiling(et_pct * n_bins))),
    y_bin = pmin(n_bins, pmax(1L, ceiling(gpp_pct * n_bins)))
  )
}

weighted_cor <- function(x, y, weights = NULL) {
  if (is.null(weights)) {
    weights <- rep(1, length(x))
  }

  ok <- is.finite(x) & is.finite(y) & is.finite(weights) & weights > 0
  x <- x[ok]
  y <- y[ok]
  weights <- weights[ok]

  if (length(x) < 2) {
    return(NA_real_)
  }

  weights <- weights / sum(weights)
  mx <- sum(weights * x)
  my <- sum(weights * y)
  vx <- sum(weights * (x - mx)^2)
  vy <- sum(weights * (y - my)^2)

  if (!is.finite(vx) || !is.finite(vy) || vx <= 0 || vy <= 0) {
    return(NA_real_)
  }

  sum(weights * (x - mx) * (y - my)) / sqrt(vx * vy)
}

weighted_fraction <- function(condition, weights) {
  if (!length(condition) || !sum(weights, na.rm = TRUE)) {
    return(NA_real_)
  }
  sum(weights[condition], na.rm = TRUE) / sum(weights, na.rm = TRUE)
}

summarize_copula_distribution <- function(et_pct, gpp_pct, weights = NULL) {
  if (is.null(weights)) {
    weights <- rep(1, length(et_pct))
  }

  ok <- is.finite(et_pct) & is.finite(gpp_pct) & is.finite(weights) & weights > 0
  et_pct <- et_pct[ok]
  gpp_pct <- gpp_pct[ok]
  weights <- weights[ok]

  if (!length(et_pct)) {
    return(data.table(
      n = 0L,
      weight_sum = NA_real_,
      spearman_rho_copula = NA_real_,
      low_ET_low_GPP_q25 = NA_real_,
      high_ET_high_GPP_q75 = NA_real_,
      high_ET_low_GPP_q75_q25 = NA_real_,
      low_ET_high_GPP_q25_q75 = NA_real_,
      lower_tail_q10 = NA_real_,
      upper_tail_q90 = NA_real_
    ))
  }

  data.table(
    n = length(et_pct),
    weight_sum = sum(weights),
    spearman_rho_copula = weighted_cor(et_pct, gpp_pct, weights),
    low_ET_low_GPP_q25 = weighted_fraction(et_pct <= 0.25 & gpp_pct <= 0.25, weights),
    high_ET_high_GPP_q75 = weighted_fraction(et_pct >= 0.75 & gpp_pct >= 0.75, weights),
    high_ET_low_GPP_q75_q25 = weighted_fraction(et_pct >= 0.75 & gpp_pct <= 0.25, weights),
    low_ET_high_GPP_q25_q75 = weighted_fraction(et_pct <= 0.25 & gpp_pct >= 0.75, weights),
    lower_tail_q10 = weighted_fraction(et_pct <= 0.10 & gpp_pct <= 0.10, weights),
    upper_tail_q90 = weighted_fraction(et_pct >= 0.90 & gpp_pct >= 0.90, weights)
  )
}

bin_probability_vector <- function(et_pct, gpp_pct, weights = NULL, n_bins = 10L) {
  if (is.null(weights)) {
    weights <- rep(1, length(et_pct))
  }

  ok <- is.finite(et_pct) & is.finite(gpp_pct) & is.finite(weights) & weights > 0
  et_pct <- et_pct[ok]
  gpp_pct <- gpp_pct[ok]
  weights <- weights[ok]

  out <- numeric(n_bins * n_bins)
  if (!length(et_pct)) {
    return(out)
  }

  bins <- make_copula_bins(et_pct, gpp_pct, n_bins)
  bin_id <- (bins$y_bin - 1L) * n_bins + bins$x_bin
  tmp <- data.table(bin_id = bin_id, weight = weights)[
    ,
    .(weight = sum(weight)),
    by = bin_id
  ]
  out[tmp$bin_id] <- tmp$weight
  out / sum(out)
}

tv_distance <- function(sample_prob, benchmark_prob) {
  0.5 * sum(abs(sample_prob - benchmark_prob))
}

simulate_tv_null <- function(n, benchmark_prob, n_simulations) {
  counts <- stats::rmultinom(n_simulations, size = n, prob = benchmark_prob)
  probs <- counts / n
  0.5 * colSums(abs(probs - benchmark_prob))
}

format_p_value <- function(p) {
  if (!is.finite(p)) {
    return("p = NA")
  }
  if (p < 0.001) {
    return("p < 0.001")
  }
  sprintf("p = %.3f", p)
}

# -----------------------------------------------------------------------------
# Load MODIS benchmark
# -----------------------------------------------------------------------------
if (!dir.exists(grid_parquet_dir)) {
  stop("Missing MODIS parquet directory: ", grid_parquet_dir, ". Run Code/01_inputs/01_build_modis_grid_parquet.R first.")
}

grid <- arrow::open_dataset(grid_parquet_dir) |>
  dplyr::select(
    x, y,
    GPP, ET,
    IGBP_code, IGBP_class,
    cell_area_m2
  ) |>
  dplyr::collect()

setDT(grid)

grid <- grid[
  is.finite(x) &
    is.finite(y) &
    is.finite(GPP) &
    is.finite(ET) &
    is.finite(cell_area_m2) &
    cell_area_m2 > 0
]

if (!nrow(grid)) {
  stop("MODIS grid has zero valid GPP-ET rows after filtering.")
}

grid[, grid_id := .I]
grid[, w_area := cell_area_m2]

et_benchmark <- make_weighted_benchmark(grid$ET, grid$w_area)
gpp_benchmark <- make_weighted_benchmark(grid$GPP, grid$w_area)

grid[, `:=`(
  ET_pct = cdf_transform(ET, et_benchmark),
  GPP_pct = cdf_transform(GPP, gpp_benchmark)
)]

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
if (length(missing_site_cols)) {
  stop("Projected site-network table is missing columns: ", paste(missing_site_cols, collapse = ", "))
}

site_networks <- site_networks[
  network %in% network_info$network &
    is.finite(modis_x) &
    is.finite(modis_y)
]
site_networks[, site_row := seq_len(.N), by = network]

site_matches <- rbindlist(
  lapply(seq_len(nrow(network_info)), function(i) {
    network_i <- network_info$network[i]

    sites <- site_networks[network == network_i]
    if (!nrow(sites)) {
      return(data.table())
    }

    nn <- FNN::get.knnx(
      data = grid_coords,
      query = as.matrix(sites[, .(modis_x, modis_y)]),
      k = 1L
    )

    matched <- cbind(
      sites,
      grid[nn$nn.index[, 1], .(
        grid_id,
        grid_x = x,
        grid_y = y,
        GPP,
        ET,
        GPP_pct,
        ET_pct,
        IGBP_code,
        IGBP_class
      )]
    )

    matched[, `:=`(
      network = network_i,
      source_file = basename(site_network_path),
      match_distance_m = nn$nn.dist[, 1]
    )]
    matched[, include_in_copula := match_distance_m <= max_match_distance_m]
    matched[
      ,
      exclusion_reason := fifelse(
        include_in_copula,
        NA_character_,
        paste0("match_distance_m>", max_match_distance_m)
      )
    ]

    matched[
      ,
      .(
        network, source_file, site_row, Site_ID,
        lon, lat, modis_x, modis_y,
        grid_id, grid_x, grid_y,
        match_distance_m, include_in_copula, exclusion_reason,
        GPP, ET, GPP_pct, ET_pct,
        IGBP_code, IGBP_class
      )
    ]
  }),
  use.names = TRUE,
  fill = TRUE
)

if (!nrow(site_matches)) {
  stop("No site rows could be matched to MODIS grid cells.")
}

fwrite(site_matches, out_site_matches)

site_matches_copula <- site_matches[
  include_in_copula == TRUE &
    is.finite(GPP_pct) &
    is.finite(ET_pct)
]
if (!nrow(site_matches_copula)) {
  stop("No site rows remain after applying max_match_distance_m = ", max_match_distance_m)
}

# -----------------------------------------------------------------------------
# Summary metrics
# -----------------------------------------------------------------------------
summary_table <- rbindlist(
  c(
    list({
      out <- summarize_copula_distribution(grid$ET_pct, grid$GPP_pct, grid$w_area)
      out[, `:=`(
        source = "MODIS",
        network = NA_character_,
        panel_id = "MODIS",
        weighting = "area",
        unique_modis_pixels = uniqueN(grid$grid_id)
      )]
      out
    }),
    lapply(network_info$network, function(network_i) {
      dt <- site_matches_copula[network == network_i]
      out <- summarize_copula_distribution(dt$ET_pct, dt$GPP_pct, weights = NULL)
      out[, `:=`(
        source = "network_sites",
        network = network_i,
        panel_id = network_i,
        weighting = "site_rows",
        unique_modis_pixels = uniqueN(dt$grid_id)
      )]
      out
    })
  ),
  use.names = TRUE,
  fill = TRUE
)

summary_table <- merge(
  summary_table,
  panel_info[, .(panel_id, panel_label)],
  by = "panel_id",
  all.x = TRUE,
  sort = FALSE
)

modis_reference <- summary_table[panel_id == "MODIS"]
summary_table[, `:=`(
  high_high_ratio_to_MODIS = high_ET_high_GPP_q75 / modis_reference$high_ET_high_GPP_q75,
  low_low_ratio_to_MODIS = low_ET_low_GPP_q25 / modis_reference$low_ET_low_GPP_q25,
  upper_tail_ratio_to_MODIS = upper_tail_q90 / modis_reference$upper_tail_q90,
  lower_tail_ratio_to_MODIS = lower_tail_q10 / modis_reference$lower_tail_q10
)]

site_count_summary <- site_matches[
  ,
  .(
    input_site_rows = .N,
    included_site_rows = sum(include_in_copula, na.rm = TRUE),
    excluded_site_rows = sum(!include_in_copula, na.rm = TRUE),
    unique_site_ids = uniqueN(Site_ID),
    unique_matched_modis_pixels_included = uniqueN(grid_id[include_in_copula]),
    median_match_distance_m = median(match_distance_m, na.rm = TRUE),
    max_match_distance_m_all = max(match_distance_m, na.rm = TRUE),
    max_match_distance_m_included = max(match_distance_m[include_in_copula], na.rm = TRUE)
  ),
  by = network
]

summary_table <- merge(
  summary_table,
  site_count_summary,
  by = "network",
  all.x = TRUE,
  sort = FALSE
)

setcolorder(
  summary_table,
  c(
    "source", "network", "panel_id", "panel_label", "weighting",
    "n", "weight_sum", "unique_modis_pixels",
    "input_site_rows", "included_site_rows", "excluded_site_rows",
    "unique_site_ids", "unique_matched_modis_pixels_included",
    "median_match_distance_m", "max_match_distance_m_all", "max_match_distance_m_included",
    "spearman_rho_copula",
    "low_ET_low_GPP_q25", "high_ET_high_GPP_q75",
    "high_ET_low_GPP_q75_q25", "low_ET_high_GPP_q25_q75",
    "lower_tail_q10", "upper_tail_q90",
    "high_high_ratio_to_MODIS", "low_low_ratio_to_MODIS",
    "upper_tail_ratio_to_MODIS", "lower_tail_ratio_to_MODIS"
  )
)

fwrite(summary_table, out_summary)

# -----------------------------------------------------------------------------
# Simulation-based binned total-variation tests
# -----------------------------------------------------------------------------
modis_metric_prob <- bin_probability_vector(
  et_pct = grid$ET_pct,
  gpp_pct = grid$GPP_pct,
  weights = grid$w_area,
  n_bins = n_metric_bins
)

set.seed(tv_seed)

tv_tests <- rbindlist(
  lapply(network_info$network, function(network_i) {
    dt <- site_matches_copula[network == network_i]
    n_i <- nrow(dt)

    if (!n_i) {
      return(data.table(
        network = network_i,
        n_site_values = 0L,
        n_metric_bins = n_metric_bins,
        TV = NA_real_,
        p_value = NA_real_,
        n_simulations = n_tv_simulations,
        null_TV_median = NA_real_,
        null_TV_q95 = NA_real_,
        null_TV_max = NA_real_,
        test_method = "area-weighted MODIS simulation binned total variation"
      ))
    }

    sample_prob <- bin_probability_vector(
      et_pct = dt$ET_pct,
      gpp_pct = dt$GPP_pct,
      weights = NULL,
      n_bins = n_metric_bins
    )
    TV_obs <- tv_distance(sample_prob, modis_metric_prob)
    TV_null <- simulate_tv_null(n_i, modis_metric_prob, n_tv_simulations)
    p_emp <- (1 + sum(TV_null >= TV_obs, na.rm = TRUE)) / (n_tv_simulations + 1)

    data.table(
      network = network_i,
      n_site_values = n_i,
      n_metric_bins = n_metric_bins,
      TV = TV_obs,
      p_value = p_emp,
      n_simulations = n_tv_simulations,
      null_TV_median = median(TV_null, na.rm = TRUE),
      null_TV_q95 = as.numeric(quantile(TV_null, 0.95, na.rm = TRUE)),
      null_TV_max = max(TV_null, na.rm = TRUE),
      test_method = "area-weighted MODIS simulation binned total variation"
    )
  }),
  use.names = TRUE
)

tv_tests[
  ,
  panel_stat_label := paste0("TV = ", sprintf("%.3f", TV), "\n", vapply(p_value, format_p_value, character(1)))
]

fwrite(tv_tests, out_tests)

# -----------------------------------------------------------------------------
# Figure bin data
# -----------------------------------------------------------------------------
make_plot_bin_table <- function(et_pct, gpp_pct, panel_id, weights = NULL) {
  if (is.null(weights)) {
    weights <- rep(1, length(et_pct))
  }

  ok <- is.finite(et_pct) & is.finite(gpp_pct) & is.finite(weights) & weights > 0
  bins <- make_copula_bins(et_pct[ok], gpp_pct[ok], n_plot_bins)
  data.table(
    panel_id = panel_id,
    x_bin = bins$x_bin,
    y_bin = bins$y_bin,
    weight = weights[ok]
  )[
    ,
    .(
      bin_weight = sum(weight),
      n_values = .N
    ),
    by = .(panel_id, x_bin, y_bin)
  ]
}

plot_bins_observed <- rbindlist(
  c(
    list(make_plot_bin_table(grid$ET_pct, grid$GPP_pct, "MODIS", grid$w_area)),
    lapply(network_info$network, function(network_i) {
      dt <- site_matches_copula[network == network_i]
      make_plot_bin_table(dt$ET_pct, dt$GPP_pct, network_i, weights = NULL)
    })
  ),
  use.names = TRUE
)

plot_bins <- merge(
  CJ(
    panel_id = panel_info$panel_id,
    x_bin = seq_len(n_plot_bins),
    y_bin = seq_len(n_plot_bins),
    unique = TRUE
  ),
  plot_bins_observed,
  by = c("panel_id", "x_bin", "y_bin"),
  all.x = TRUE,
  sort = FALSE
)
plot_bins[is.na(bin_weight), `:=`(bin_weight = 0, n_values = 0L)]

panel_totals <- plot_bins[
  ,
  .(total_weight = sum(bin_weight)),
  by = panel_id
]
plot_bins <- merge(plot_bins, panel_totals, by = "panel_id", all.x = TRUE, sort = FALSE)

bin_area <- (1 / n_plot_bins)^2
plot_bins[
  ,
  `:=`(
    probability = fifelse(total_weight > 0, bin_weight / total_weight, NA_real_),
    copula_density = fifelse(total_weight > 0, (bin_weight / total_weight) / bin_area, NA_real_),
    ET_pct_mid = (x_bin - 0.5) / n_plot_bins,
    GPP_pct_mid = (y_bin - 0.5) / n_plot_bins
  )
]
plot_bins[bin_weight <= 0, copula_density := NA_real_]

plot_bins <- merge(
  plot_bins,
  panel_info[, .(panel_id, panel_label, panel)],
  by = "panel_id",
  all.x = TRUE,
  sort = FALSE
)
plot_bins[, panel_label := factor(panel_label, levels = panel_info$panel_label)]

fwrite(plot_bins, out_bins)

# -----------------------------------------------------------------------------
# Main figure difference bin data
# -----------------------------------------------------------------------------
diff_panel_info <- network_info[, .(
  panel_id = network,
  panel_label = network_label
)]
diff_panel_info[, panel := paste0("(", letters[seq_len(.N)], ")")]

modis_prob <- plot_bins[
  panel_id == "MODIS",
  .(x_bin, y_bin, modis_probability = probability)
]

diff_bins <- merge(
  plot_bins[panel_id != "MODIS"],
  modis_prob,
  by = c("x_bin", "y_bin"),
  all.x = TRUE,
  sort = FALSE
)
diff_bins[
  ,
  `:=`(
    delta_probability = probability - modis_probability,
    delta_percentage_points = 100 * (probability - modis_probability)
  )
]
diff_bins[, panel := NULL]
diff_bins <- merge(
  diff_bins,
  diff_panel_info[, .(panel_id, panel)],
  by = "panel_id",
  all.x = TRUE,
  sort = FALSE
)
diff_bins[, panel_label := factor(panel_label, levels = network_info$network_label)]

fwrite(diff_bins, out_diff_bins)

intermediate_dir <- file.path(base_dir, "Results", "Intermediate", "Figure2_copula")
dir.create(intermediate_dir, recursive = TRUE, showWarnings = FALSE)
out_intermediate <- file.path(intermediate_dir, "figure2_copula_prepared_data.rds")

saveRDS(
  list(
    plot_bins = plot_bins,
    diff_bins = diff_bins,
    summary_table = summary_table,
    tv_tests = tv_tests,
    panel_info = panel_info,
    network_info = network_info,
    n_plot_bins = n_plot_bins
  ),
  out_intermediate
)

cat("Saved prepared Figure 2 copula data:", out_intermediate, "\n")
cat("Saved supplementary copula density bin data:", out_bins, "\n")
cat("Saved main copula difference bin data:", out_diff_bins, "\n")
cat("Saved site matches:", out_site_matches, "\n")
cat("Saved copula summary:", out_summary, "\n")
cat("Saved TV simulation tests:", out_tests, "\n")
print(summary_table)
print(tv_tests)
