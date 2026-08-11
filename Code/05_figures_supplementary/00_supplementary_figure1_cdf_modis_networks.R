# =============================================================================
# Supplementary Figure 1: MODIS and FLUXNET network CDFs for GPP and ET
#
# Purpose:
#   Compare empirical cumulative distribution functions (CDFs) from the MODIS
#   environmental benchmark against MODIS pixels nearest to each site in:
#     - FLUXNET_2015
#     - FLUXNET_Shuttle
#     - FLUXNET_H
#
#   Site rows are preserved. If several sites fall in the same MODIS grid cell,
#   that grid-cell value is repeated in the network CDF.
#
#   Significance is evaluated using a simulation-based KS-style statistic:
#     D = max |CDF_network - CDF_MODIS|
#   For each network and variable, random networks with the same number of sites
#   are sampled from the area-weighted MODIS benchmark and used as the null
#   distribution for D.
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
  library(ggplot2)
  library(scales)
  library(grid)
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
  if (basename(candidates[length(candidates)]) == "Code") {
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
fig_dir <- file.path(base_dir, "Results", "Figures_supplementary")

dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

grid_parquet_dir <- file.path(modis_dir, "df_GPP_ET_IGBP_WUE_5km_parquet")
site_network_path <- file.path(site_dir, "fluxnet_site_networks_projected_modis_5km.csv")

out_tiff <- file.path(fig_dir, "Supplementary_Figure1_MODIS_network_CDFs_GPP_ET.tiff")
out_png <- file.path(fig_dir, "Supplementary_Figure1_MODIS_network_CDFs_GPP_ET.png")
out_curves <- file.path(fig_dir, "Supplementary_Figure1_MODIS_network_CDFs_GPP_ET_curves.csv")
out_site_matches <- file.path(fig_dir, "Supplementary_Figure1_MODIS_network_CDFs_site_matches.csv")
out_summary <- file.path(fig_dir, "Supplementary_Figure1_MODIS_network_CDFs_summary.csv")
out_tests <- file.path(fig_dir, "Supplementary_Figure1_MODIS_network_CDFs_KS_simulation_tests.csv")

# -----------------------------------------------------------------------------
# Settings
# -----------------------------------------------------------------------------
data.table::setDTthreads(8L)
arrow::set_cpu_count(8L)

# Use native equal-area MODIS cell areas for the benchmark. Change to "pixel"
# for an unweighted per-pixel CDF.
modis_cdf_weighting <- "area"
max_modis_cdf_points <- 5000L

# Old 0.25 degree tolerance was approximately 25-28 km. Keep an equivalent
# conservative tolerance for nearest valid native 5 km MODIS cells.
max_match_distance_m <- 25000
n_ks_simulations <- 10000L
ks_seed <- 20260514L

network_info <- data.table(
  network = c("FLUXNET_2015", "FLUXNET_Shuttle", "FLUXNET_H"),
  network_label = c("FLUXNET_2015", "FLUXNET_Shuttle", "FLUXNET_H"),
  colour = c("#009E73", "#0072B2", "#D55E00")
)

variable_info <- data.table(
  variable = c("GPP", "ET"),
  variable_label = c(
    "bold(GPP~'('*g~C~m^{-2}~yr^{-1}*')')",
    "bold(ET~'('*mm~yr^{-1}*')')"
  ),
  variable_label_text = c(
    "GPP (g C m^-2 yr^-1)",
    "ET (mm yr^-1)"
  ),
  summary_label = c("GPP_gC_m2_yr", "ET_mm_yr"),
  scale_factor = c(1000, 1)
)

panel_labels <- data.table(
  network = rep(network_info$network, each = nrow(variable_info)),
  variable = rep(variable_info$variable, times = nrow(network_info)),
  panel = paste0("(", letters[seq_len(nrow(network_info) * nrow(variable_info))], ")")
)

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

make_cdf_curve <- function(values, weights = NULL, max_points = Inf) {
  if (is.null(weights)) {
    ok <- is.finite(values)
    weights <- rep(1, length(values))
  } else {
    ok <- is.finite(values) & is.finite(weights) & weights > 0
  }

  values <- values[ok]
  weights <- weights[ok]

  if (!length(values)) {
    return(data.table(value = numeric(), cdf = numeric()))
  }

  ord <- order(values)
  values <- values[ord]
  weights <- weights[ord]
  cdf <- cumsum(weights) / sum(weights)

  if (length(values) > max_points) {
    target_p <- seq(0, 1, length.out = max_points)
    idx <- pmin(length(values), pmax(1L, findInterval(target_p, cdf) + 1L))
    idx <- unique(c(1L, idx, length(values)))
  } else {
    idx <- seq_along(values)
  }

  out <- data.table(value = values[idx], cdf = cdf[idx])
  start <- out[1]
  start[, cdf := 0]
  rbind(start, out, use.names = TRUE)
}

weighted_quantile <- function(values, weights = NULL, probs = c(0.05, 0.5, 0.95)) {
  if (is.null(weights)) {
    weights <- rep(1, length(values))
  }
  ok <- is.finite(values) & is.finite(weights) & weights > 0
  values <- values[ok]
  weights <- weights[ok]

  if (!length(values)) {
    return(rep(NA_real_, length(probs)))
  }

  ord <- order(values)
  values <- values[ord]
  weights <- weights[ord]
  cdf <- cumsum(weights) / sum(weights)
  vapply(
    probs,
    function(p) values[which(cdf >= p)[1]],
    numeric(1)
  )
}

make_weighted_benchmark <- function(values, weights = NULL) {
  if (is.null(weights)) {
    weights <- rep(1, length(values))
  }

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

ks_distance_to_benchmark <- function(sample_values, benchmark) {
  sample_values <- sort(sample_values[is.finite(sample_values)])
  n <- length(sample_values)

  if (!n) {
    return(NA_real_)
  }

  idx <- pmin(
    nrow(benchmark),
    pmax(1L, findInterval(sample_values, benchmark$value, rightmost.closed = TRUE))
  )
  f0 <- benchmark$cdf[idx]
  fn_right <- seq_len(n) / n
  fn_left <- (seq_len(n) - 1L) / n

  max(abs(fn_right - f0), abs(fn_left - f0), na.rm = TRUE)
}

simulate_ks_null <- function(n, n_simulations) {
  i <- seq_len(n)
  fn_right <- i / n
  fn_left <- (i - 1L) / n

  vapply(
    seq_len(n_simulations),
    function(k) {
      u <- sort(stats::runif(n))
      max(fn_right - u, u - fn_left)
    },
    numeric(1)
  )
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

summarize_distribution <- function(values, weights = NULL) {
  if (is.null(weights)) {
    ok <- is.finite(values)
    weights <- rep(1, length(values))
  } else {
    ok <- is.finite(values) & is.finite(weights) & weights > 0
  }

  q <- weighted_quantile(values, weights, c(0.05, 0.5, 0.95))

  data.table(
    n = sum(ok),
    min = if (sum(ok)) min(values[ok], na.rm = TRUE) else NA_real_,
    q05 = q[1],
    median = q[2],
    q95 = q[3],
    max = if (sum(ok)) max(values[ok], na.rm = TRUE) else NA_real_
  )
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
    is.finite(cell_area_m2) &
    cell_area_m2 > 0
]

if (!nrow(grid)) {
  stop("MODIS grid has zero valid rows after filtering.")
}

grid[, grid_id := .I]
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

site_matches <- rbindlist(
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
        IGBP_code,
        IGBP_class
      )]
    )

    matched[, `:=`(
      network = network_i,
      source_file = basename(site_network_path),
      match_distance_m = nn$nn.dist[, 1]
    )]
    matched[, include_in_cdf := match_distance_m <= max_match_distance_m]
    matched[
      ,
      exclusion_reason := fifelse(
        include_in_cdf,
        NA_character_,
        paste0("match_distance_m>", max_match_distance_m)
      )
    ]

    matched[
      ,
      .(
        network, source_file, site_row, Site_ID,
        lon, lat,
        grid_id, grid_x, grid_y,
        match_distance_m, include_in_cdf, exclusion_reason,
        GPP, ET,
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

site_matches_cdf <- site_matches[include_in_cdf == TRUE]
if (!nrow(site_matches_cdf)) {
  stop("No site rows remain after applying max_match_distance_m = ", max_match_distance_m)
}

# -----------------------------------------------------------------------------
# Build CDF curve data
# -----------------------------------------------------------------------------
modis_weights <- if (identical(modis_cdf_weighting, "area")) grid$cell_area_m2 else NULL
if (!modis_cdf_weighting %in% c("area", "pixel")) {
  stop("modis_cdf_weighting must be either 'area' or 'pixel'.")
}

cdf_curves <- rbindlist(
  lapply(seq_len(nrow(variable_info)), function(j) {
    var_i <- variable_info$variable[j]
    factor_i <- variable_info$scale_factor[j]
    label_i <- variable_info$summary_label[j]

    modis_curve <- make_cdf_curve(
      values = grid[[var_i]] * factor_i,
      weights = modis_weights,
      max_points = max_modis_cdf_points
    )
    modis_curve[, `:=`(
      variable = var_i,
      summary_label = label_i,
      curve = "MODIS",
      curve_label = "MODIS"
    )]

    modis_by_network <- rbindlist(
      lapply(network_info$network, function(network_i) {
        out <- copy(modis_curve)
        out[, network := network_i]
        out
      }),
      use.names = TRUE
    )

    network_curves <- rbindlist(
      lapply(seq_len(nrow(network_info)), function(i) {
        network_i <- network_info$network[i]
        network_label_i <- network_info$network_label[i]
        vals <- site_matches_cdf[network == network_i, get(var_i) * factor_i]

        out <- make_cdf_curve(vals, weights = NULL, max_points = Inf)
        out[, `:=`(
          network = network_i,
          variable = var_i,
          summary_label = label_i,
          curve = network_i,
          curve_label = network_label_i
        )]
        out
      }),
      use.names = TRUE
    )

    rbind(modis_by_network, network_curves, use.names = TRUE)
  }),
  use.names = TRUE
)

cdf_curves <- merge(
  cdf_curves,
  network_info[, .(network, network_label)],
  by = "network",
  all.x = TRUE,
  sort = FALSE
)
cdf_curves <- merge(
  cdf_curves,
  variable_info[, .(variable, variable_label_text, summary_label)],
  by = c("variable", "summary_label"),
  all.x = TRUE,
  sort = FALSE
)

fwrite(cdf_curves, out_curves)

# -----------------------------------------------------------------------------
# Simulation-based KS tests
# -----------------------------------------------------------------------------
benchmarks <- lapply(seq_len(nrow(variable_info)), function(j) {
  var_i <- variable_info$variable[j]
  factor_i <- variable_info$scale_factor[j]
  make_weighted_benchmark(grid[[var_i]] * factor_i, modis_weights)
})
names(benchmarks) <- variable_info$variable

set.seed(ks_seed)

ks_tests <- rbindlist(
  lapply(seq_len(nrow(variable_info)), function(j) {
    var_i <- variable_info$variable[j]
    factor_i <- variable_info$scale_factor[j]
    label_i <- variable_info$summary_label[j]
    benchmark_i <- benchmarks[[var_i]]

    rbindlist(
      lapply(seq_len(nrow(network_info)), function(i) {
        network_i <- network_info$network[i]
        sample_values <- site_matches_cdf[network == network_i, get(var_i) * factor_i]
        sample_values <- sample_values[is.finite(sample_values)]
        n_i <- length(sample_values)

        if (!n_i) {
          return(data.table(
            network = network_i,
            variable = var_i,
            summary_label = label_i,
            n_site_values = 0L,
            D = NA_real_,
            p_value = NA_real_,
            n_simulations = n_ks_simulations,
            null_D_median = NA_real_,
            null_D_q95 = NA_real_,
            null_D_max = NA_real_,
            test_method = "area-weighted MODIS simulation KS"
          ))
        }

        D_obs <- ks_distance_to_benchmark(sample_values, benchmark_i)
        D_null <- simulate_ks_null(n_i, n_ks_simulations)
        p_emp <- (1 + sum(D_null >= D_obs, na.rm = TRUE)) / (n_ks_simulations + 1)

        data.table(
          network = network_i,
          variable = var_i,
          summary_label = label_i,
          n_site_values = n_i,
          D = D_obs,
          p_value = p_emp,
          n_simulations = n_ks_simulations,
          null_D_median = median(D_null, na.rm = TRUE),
          null_D_q95 = as.numeric(quantile(D_null, 0.95, na.rm = TRUE)),
          null_D_max = max(D_null, na.rm = TRUE),
          test_method = "area-weighted MODIS simulation KS"
        )
      }),
      use.names = TRUE
    )
  }),
  use.names = TRUE
)

ks_tests[
  ,
  panel_stat_label := paste0("D = ", sprintf("%.3f", D), "\n", vapply(p_value, format_p_value, character(1)))
]

fwrite(ks_tests, out_tests)

# -----------------------------------------------------------------------------
# Summary table
# -----------------------------------------------------------------------------
summary_table <- rbindlist(
  lapply(seq_len(nrow(variable_info)), function(j) {
    var_i <- variable_info$variable[j]
    factor_i <- variable_info$scale_factor[j]
    label_i <- variable_info$summary_label[j]

    modis_summary <- summarize_distribution(grid[[var_i]] * factor_i, modis_weights)
    modis_summary[, `:=`(
      source = "MODIS",
      network = NA_character_,
      variable = var_i,
      summary_label = label_i,
      weighting = modis_cdf_weighting,
      unique_modis_pixels = uniqueN(grid[is.finite(get(var_i)), grid_id])
    )]

    network_summary <- rbindlist(
      lapply(network_info$network, function(network_i) {
        vals <- site_matches_cdf[network == network_i, get(var_i) * factor_i]
        out <- summarize_distribution(vals, weights = NULL)
        out[, `:=`(
          source = "network_sites",
          network = network_i,
          variable = var_i,
          summary_label = label_i,
          weighting = "site_rows",
          unique_modis_pixels = site_matches_cdf[network == network_i & is.finite(get(var_i)), uniqueN(grid_id)]
        )]
        out
      }),
      use.names = TRUE
    )

    rbind(modis_summary, network_summary, use.names = TRUE, fill = TRUE)
  }),
  use.names = TRUE
)

site_count_summary <- site_matches[
  ,
  .(
    input_site_rows = .N,
    included_site_rows = sum(include_in_cdf, na.rm = TRUE),
    excluded_site_rows = sum(!include_in_cdf, na.rm = TRUE),
    unique_site_ids = uniqueN(Site_ID),
    unique_matched_modis_pixels_included = uniqueN(grid_id[include_in_cdf]),
    median_match_distance_m = median(match_distance_m, na.rm = TRUE),
    max_match_distance_m_all = max(match_distance_m, na.rm = TRUE),
    max_match_distance_m_included = max(match_distance_m[include_in_cdf], na.rm = TRUE),
    n_finite_GPP = sum(include_in_cdf & is.finite(GPP)),
    n_finite_ET = sum(include_in_cdf & is.finite(ET))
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
    "source", "network", "variable", "summary_label", "weighting",
    "n", "unique_modis_pixels",
    "input_site_rows", "included_site_rows", "excluded_site_rows",
    "unique_site_ids", "unique_matched_modis_pixels_included",
    "median_match_distance_m", "max_match_distance_m_all", "max_match_distance_m_included",
    "n_finite_GPP", "n_finite_ET",
    "min", "q05", "median", "q95", "max"
  )
)

fwrite(summary_table, out_summary)

# -----------------------------------------------------------------------------
# Figure
# -----------------------------------------------------------------------------
legend_values <- c("MODIS" = "black", stats::setNames(network_info$colour, network_info$network_label))

plot_data <- copy(cdf_curves)
plot_data[, curve_label := factor(curve_label, levels = names(legend_values))]
plot_data[, network_label := factor(network_label, levels = network_info$network_label)]
plot_data[, variable := factor(variable, levels = variable_info$variable)]

variable_labs <- stats::setNames(variable_info$variable_label, variable_info$variable)

plot_ranges <- rbindlist(
  lapply(seq_len(nrow(variable_info)), function(j) {
    var_i <- variable_info$variable[j]
    factor_i <- variable_info$scale_factor[j]
    vals <- c(grid[[var_i]] * factor_i, site_matches_cdf[[var_i]] * factor_i)
    vals <- vals[is.finite(vals)]
    data.table(variable = var_i, x_min = min(vals), x_max = max(vals))
  }),
  use.names = TRUE
)
plot_ranges[, variable := factor(variable, levels = variable_info$variable)]

plot_data <- merge(plot_data, plot_ranges, by = "variable", all.x = TRUE, sort = FALSE)
plot_data <- plot_data[value >= x_min & value <= x_max]

panel_positions <- unique(cdf_curves[, .(network, variable)])
panel_positions[, variable := factor(variable, levels = variable_info$variable)]
panel_positions <- merge(panel_positions, plot_ranges, by = "variable", sort = FALSE)
panel_positions[, x := x_min + 0.93 * (x_max - x_min)]
panel_positions[, y := 0.08]
panel_positions <- merge(panel_positions, panel_labels, by = c("network", "variable"), sort = FALSE)
panel_positions <- merge(
  panel_positions,
  network_info[, .(network, network_label)],
  by = "network",
  all.x = TRUE,
  sort = FALSE
)
panel_positions[, network_label := factor(network_label, levels = network_info$network_label)]
panel_positions[, variable := factor(variable, levels = variable_info$variable)]

stat_positions <- merge(
  ks_tests[, .(network, variable, panel_stat_label)],
  plot_ranges,
  by = "variable",
  sort = FALSE
)
stat_positions <- merge(
  stat_positions,
  network_info[, .(network, network_label)],
  by = "network",
  all.x = TRUE,
  sort = FALSE
)
stat_positions[, `:=`(
  x = x_min + 0.72 * (x_max - x_min),
  y = 0.34,
  network_label = factor(network_label, levels = network_info$network_label),
  variable = factor(variable, levels = variable_info$variable)
)]

theme_cdf <- theme_classic(base_family = pub_base_family, base_size = 8.8) +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major = element_blank(),
    panel.border = element_rect(fill = NA, colour = "black", linewidth = 0.35),
    axis.line = element_blank(),
    axis.title = element_text(face = "bold", size = 8.5),
    axis.text = element_text(color = "black", size = 7.2),
    axis.ticks = element_line(colour = "black", linewidth = 0.25),
    strip.background = element_blank(),
    strip.placement = "outside",
    strip.text = element_text(face = "bold", size = 8.2, color = "black"),
    strip.text.x.bottom = element_text(face = "bold", size = 8.6, margin = margin(t = 5)),
    legend.position = "none",
    panel.spacing = unit(3.2, "mm"),
    plot.margin = margin(4, 5, 4, 4)
  )

cdf_fig <- ggplot() +
  geom_hline(yintercept = c(0, 1), colour = "grey70", linewidth = 0.35, linetype = "dashed") +
  geom_line(
    data = plot_data[curve_label == "MODIS"],
    aes(value, cdf, colour = curve_label),
    linewidth = 0.8,
    lineend = "round"
  ) +
  geom_step(
    data = plot_data[curve_label != "MODIS"],
    aes(value, cdf, colour = curve_label),
    linewidth = 0.7,
    direction = "hv",
    lineend = "round"
  ) +
  geom_text(
    data = stat_positions,
    aes(x, y, label = panel_stat_label),
    inherit.aes = FALSE,
    hjust = 0,
    vjust = 1,
    size = 3,
    lineheight = 0.95
  ) +
  geom_text(
    data = panel_positions,
    aes(x, y, label = panel),
    inherit.aes = FALSE,
    hjust = 1,
    vjust = 0,
    fontface = "bold",
    size = 4.2
  ) +
  facet_grid(
    rows = vars(network_label),
    cols = vars(variable),
    scales = "free_x",
    switch = "x",
    labeller = labeller(variable = as_labeller(variable_labs, default = label_parsed))
  ) +
  scale_colour_manual(values = legend_values, drop = FALSE) +
  scale_y_continuous(
    limits = c(0, 1),
    breaks = c(0, 0.25, 0.5, 0.75, 1),
    expand = expansion(mult = c(0.01, 0.015))
  ) +
  scale_x_continuous(labels = label_number(trim = TRUE)) +
  labs(x = NULL, y = "CDF") +
  guides(colour = "none") +
  theme_cdf

save_pub_tiff(out_tiff, cdf_fig, width = 180, height = 210, units = "mm", dpi = 600)
save_pub_png(out_png, cdf_fig, width = 180, height = 210, units = "mm", dpi = 300)

cat("Saved CDF TIFF:", out_tiff, "\n")
cat("Saved CDF PNG:", out_png, "\n")
cat("Saved CDF curves:", out_curves, "\n")
cat("Saved site matches:", out_site_matches, "\n")
cat("Saved CDF summary:", out_summary, "\n")
cat("Saved KS simulation tests:", out_tests, "\n")
print(site_count_summary)
