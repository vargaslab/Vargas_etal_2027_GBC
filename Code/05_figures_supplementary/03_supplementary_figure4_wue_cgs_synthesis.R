# =============================================================================
# Supplementary Figure 4: WUE-CGS pixel synthesis figure
#
# Purpose:
#   Build a 3 row x 2 column figure linking significant native 5 km MODIS WUE
#   trends with network-specific CGS in global GPP/ET environmental space.
#
#   Rows: FLUXNET_2015, FLUXNET_Shuttle, FLUXNET_H.
#   Left column: global maps of significant WUE pixels classified by WUE trend
#                sign and whether pixel CGS is below/above the global
#                area-weighted median CGS of FLUXNET_Shuttle.
#   Right column: percent of significant positive/negative WUE trend area above
#                 the FLUXNET_Shuttle median CGS threshold, with 5-degree spatial
#                 block bootstrap intervals. The dashed reference line is the
#                 network-specific percent of all valid land area above the same
#                 Shuttle median threshold, before conditioning on WUE trend sign.
# =============================================================================

graphics.off()

suppressPackageStartupMessages({
  library(data.table)
  library(arrow)
  library(dplyr)
  library(ggplot2)
  library(maps)
  library(patchwork)
  library(scales)
  library(grid)
  library(sf)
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
source(file.path(base_dir, "Code", "00_config", "01_figure_export_helpers.R"))
cgs_parquet_dir <- file.path(base_dir, "Results", "CGS", "df_GPP_ET_IGBP_CGS_mahalanobis_5km_parquet")
modis_reference_raster <- file.path(base_dir, "Data", "MODIS", "MODIS_GPP_5km_2000_2021.tif")
site_network_path <- file.path(base_dir, "Results", "Tables", "Sites", "fluxnet_site_networks_projected_modis_5km.csv")
fig_dir <- file.path(base_dir, "Results", "Figures_supplementary")

dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

out_tiff <- file.path(fig_dir, "Supplementary_Figure4_WUE_CGS_pixel_networks.tiff")
out_png <- file.path(fig_dir, "Supplementary_Figure4_WUE_CGS_pixel_networks.png")
out_summary <- file.path(fig_dir, "Supplementary_Figure4_WUE_CGS_pixel_networks_above_shuttle_median_summary.csv")
out_class_area <- file.path(fig_dir, "Supplementary_Figure4_WUE_CGS_pixel_networks_class_area_summary.csv")
out_thresholds <- file.path(fig_dir, "Supplementary_Figure4_WUE_CGS_pixel_networks_shuttle_median_threshold.csv")

# -----------------------------------------------------------------------------
# Settings
# -----------------------------------------------------------------------------
lat_min <- -60
lat_max <- 84
bootstrap_block_deg <- 5
n_boot <- 10000L
set.seed(123)

network_info <- data.table(
  network = c("FLUXNET_2015", "FLUXNET_Shuttle", "FLUXNET_H"),
  cgs_col = c("CGS_FLUXNET_2015", "CGS_FLUXNET_Shuttle", "CGS_FLUXNET_H"),
  network_label = c("FLUXNET_2015", "FLUXNET_Shuttle", "FLUXNET_H"),
  map_panel = c("(a)", "(c)", "(e)"),
  summary_panel = c("(b)", "(d)", "(f)")
)

trend_info <- data.table(
  trend_class = c("positive", "negative"),
  trend_label = c("Positive WUE trend", "Negative WUE trend"),
  trend_short = c("Positive", "Negative"),
  colour = c("#B2182B", "#2166AC"),
  y_pos = c(2, 1)
)

map_class_levels <- c(
  "Positive WUE\nCGS below Shuttle median",
  "Positive WUE\nCGS above Shuttle median",
  "Negative WUE\nCGS below Shuttle median",
  "Negative WUE\nCGS above Shuttle median"
)

map_class_cols <- c(
  "Positive WUE\nCGS below Shuttle median" = "#E79CA3",
  "Positive WUE\nCGS above Shuttle median" = "#B2182B",
  "Negative WUE\nCGS below Shuttle median" = "#93B6DD",
  "Negative WUE\nCGS above Shuttle median" = "#2166AC"
)

# -----------------------------------------------------------------------------
# Helpers
# -----------------------------------------------------------------------------
w_mean <- function(x, w) {
  ok <- is.finite(x) & is.finite(w) & w > 0
  sum(x[ok] * w[ok]) / sum(w[ok])
}

weighted_quantile <- function(x, w, prob) {
  ok <- is.finite(x) & is.finite(w) & w > 0
  if (!any(ok)) {
    return(NA_real_)
  }
  x <- x[ok]
  w <- w[ok]
  ord <- order(x)
  x <- x[ord]
  w <- w[ord]
  cw <- cumsum(w) / sum(w)
  x[which(cw >= prob)[1]]
}

bootstrap_above_threshold <- function(dt, cgs_col, threshold, n_boot) {
  obs <- dt[
    trend_class %in% trend_info$trend_class &
      is.finite(get(cgs_col)) &
      is.finite(w_area) &
      w_area > 0,
    .(
      n_cells = .N,
      area_weight_sum = sum(w_area, na.rm = TRUE),
      area_above_threshold = sum(w_area * as.numeric(get(cgs_col) >= threshold), na.rm = TRUE),
      mean_CGS = sum(get(cgs_col) * w_area, na.rm = TRUE) / sum(w_area, na.rm = TRUE)
    ),
    by = trend_class
  ]
  obs[, pct_area_above_threshold := 100 * area_above_threshold / area_weight_sum]

  block_summary <- dt[
    trend_class %in% trend_info$trend_class &
      is.finite(get(cgs_col)) &
      is.finite(w_area) &
      w_area > 0,
    .(
      w = sum(w_area, na.rm = TRUE),
      w_above = sum(w_area * as.numeric(get(cgs_col) >= threshold), na.rm = TRUE)
    ),
    by = .(block_id, trend_class)
  ]

  w_wide <- dcast(block_summary, block_id ~ trend_class, value.var = "w", fill = 0)
  a_wide <- dcast(block_summary, block_id ~ trend_class, value.var = "w_above", fill = 0)

  required_classes <- trend_info$trend_class
  for (class_i in required_classes) {
    if (!class_i %in% names(w_wide)) {
      w_wide[, (class_i) := 0]
    }
    if (!class_i %in% names(a_wide)) {
      a_wide[, (class_i) := 0]
    }
  }

  setorder(w_wide, block_id)
  setorder(a_wide, block_id)
  if (!identical(w_wide$block_id, a_wide$block_id)) {
    stop("Block summary mismatch for ", cgs_col)
  }

  n_blocks <- nrow(w_wide)

  boot <- rbindlist(
    lapply(trend_info$trend_class, function(class_i) {
      w_class <- w_wide[[class_i]]
      a_class <- a_wide[[class_i]]
      vals <- rep(NA_real_, n_boot)

      for (b in seq_len(n_boot)) {
        idx <- sample.int(n_blocks, n_blocks, replace = TRUE)
        den_class <- sum(w_class[idx], na.rm = TRUE)
        if (den_class > 0) {
          vals[b] <- 100 * sum(a_class[idx], na.rm = TRUE) / den_class
        }
      }

      data.table(
        trend_class = class_i,
        ci_low = as.numeric(quantile(vals, 0.025, na.rm = TRUE)),
        ci_high = as.numeric(quantile(vals, 0.975, na.rm = TRUE))
      )
    })
  )

  merge(obs, boot, by = "trend_class", all.x = TRUE, sort = FALSE)
}

make_network_map_data <- function(dt, cgs_col, network_name, network_label, threshold) {
  out <- dt[
    trend_class %in% trend_info$trend_class &
      is.finite(get(cgs_col)) &
      is.finite(WUE_slope_sig),
    .(
      x,
      y,
      lon,
      lat,
      w_area,
      trend_class,
      WUE_slope_sig,
      CGS = get(cgs_col)
    )
  ]

  out[, above_threshold := CGS >= threshold]
  out[, map_class := fcase(
    trend_class == "positive" & !above_threshold, "Positive WUE\nCGS below Shuttle median",
    trend_class == "positive" & above_threshold, "Positive WUE\nCGS above Shuttle median",
    trend_class == "negative" & !above_threshold, "Negative WUE\nCGS below Shuttle median",
    trend_class == "negative" & above_threshold, "Negative WUE\nCGS above Shuttle median"
  )]
  out[, map_class := factor(map_class, levels = map_class_levels)]
  out[, `:=`(network = network_name, network_label = network_label, shuttle_median_CGS_threshold = threshold)]
  out[]
}

fmt_deg <- function(x) paste0(x, "\u00B0")

# -----------------------------------------------------------------------------
# Load data
# -----------------------------------------------------------------------------
if (!dir.exists(cgs_parquet_dir)) {
  stop("Missing CGS parquet directory: ", cgs_parquet_dir)
}
if (!file.exists(modis_reference_raster)) {
  stop("Missing MODIS reference raster: ", modis_reference_raster)
}
if (!file.exists(site_network_path)) {
  stop("Missing site-network table: ", site_network_path)
}

site_points <- fread(site_network_path)[
  network %in% network_info$network &
    is.finite(lon) &
    is.finite(lat) &
    lat >= lat_min &
    lat <= lat_max,
  .(network, Site_ID, lon, lat)
]
site_points <- unique(site_points, by = c("network", "Site_ID", "lon", "lat"))

grid <- arrow::open_dataset(cgs_parquet_dir) |>
  dplyr::select(
    x, y,
    cell_area_m2,
    WUE_slope_sig,
    CGS_FLUXNET_2015,
    CGS_FLUXNET_Shuttle,
    CGS_FLUXNET_H
  ) |>
  dplyr::collect()

setDT(grid)

grid <- grid[
  is.finite(x) &
    is.finite(y) &
    is.finite(cell_area_m2) &
    cell_area_m2 > 0 &
    is.finite(CGS_FLUXNET_2015) &
    is.finite(CGS_FLUXNET_Shuttle) &
    is.finite(CGS_FLUXNET_H)
]
grid[, w_area := cell_area_m2]

modis_crs <- terra::crs(terra::rast(modis_reference_raster), proj = TRUE)
grid_sf <- sf::st_as_sf(grid[, .(x, y)], coords = c("x", "y"), crs = modis_crs, remove = FALSE)
grid_ll <- sf::st_coordinates(sf::st_transform(grid_sf, 4326))
grid[, `:=`(
  lon = grid_ll[, "X"],
  lat = grid_ll[, "Y"]
)]
rm(grid_sf, grid_ll)

grid <- grid[
  is.finite(lon) &
    is.finite(lat) &
    lat >= lat_min &
    lat <= lat_max
]

grid[, trend_class := fifelse(
  is.finite(WUE_slope_sig) & WUE_slope_sig > 0,
  "positive",
  fifelse(is.finite(WUE_slope_sig) & WUE_slope_sig < 0, "negative", "background")
)]

grid[, block_lon := floor((lon + 180) / bootstrap_block_deg)]
grid[, block_lat := floor((lat + 90) / bootstrap_block_deg)]
grid[, block_id := paste(block_lon, block_lat, sep = "_")]

# -----------------------------------------------------------------------------
# Network summaries and map classes
# -----------------------------------------------------------------------------
shuttle_threshold <- weighted_quantile(grid$CGS_FLUXNET_Shuttle, grid$w_area, 0.5)
if (!is.finite(shuttle_threshold) || shuttle_threshold <= 0) {
  stop("Invalid FLUXNET_Shuttle median CGS threshold.")
}

threshold_summary <- rbindlist(
  lapply(seq_len(nrow(network_info)), function(i) {
    pct_all_land_above <- grid[
      is.finite(get(network_info$cgs_col[i])) & is.finite(w_area) & w_area > 0,
      100 * sum(w_area * as.numeric(get(network_info$cgs_col[i]) >= shuttle_threshold), na.rm = TRUE) /
        sum(w_area, na.rm = TRUE)
    ]
    data.table(
      network = network_info$network[i],
      network_label = network_info$network_label[i],
      cgs_col = network_info$cgs_col[i],
      threshold_reference_network = "FLUXNET_Shuttle",
      shuttle_median_CGS_threshold = shuttle_threshold,
      pct_all_land_above_threshold = pct_all_land_above
    )
  }),
  use.names = TRUE
)

above_threshold_summary <- rbindlist(
  lapply(seq_len(nrow(network_info)), function(i) {
    out <- bootstrap_above_threshold(grid, network_info$cgs_col[i], shuttle_threshold, n_boot)
    out[, `:=`(
      network = network_info$network[i],
      network_label = network_info$network_label[i],
      cgs_col = network_info$cgs_col[i],
      threshold_reference_network = "FLUXNET_Shuttle",
      shuttle_median_CGS_threshold = shuttle_threshold,
      pct_all_land_above_threshold = threshold_summary[network == network_info$network[i], pct_all_land_above_threshold]
    )]
    out
  }),
  use.names = TRUE
)

above_threshold_summary <- merge(
  above_threshold_summary,
  trend_info[, .(trend_class, trend_label, trend_short, colour, y_pos)],
  by = "trend_class",
  all.x = TRUE,
  sort = FALSE
)

map_dt <- rbindlist(
  lapply(seq_len(nrow(network_info)), function(i) {
    network_i <- network_info$network[i]
    make_network_map_data(
      grid,
      network_info$cgs_col[i],
      network_i,
      network_info$network_label[i],
      shuttle_threshold
    )
  }),
  use.names = TRUE
)

class_area_summary <- map_dt[
  is.finite(w_area),
  .(
    n_cells = .N,
    area_weight_sum = sum(w_area, na.rm = TRUE),
    mean_CGS = w_mean(CGS, w_area),
    shuttle_median_CGS_threshold = unique(shuttle_median_CGS_threshold)[1]
  ),
  by = .(network, network_label, trend_class, map_class)
]
class_area_summary[, area_share_within_network_sig_wue := 100 * area_weight_sum / sum(area_weight_sum), by = network]
class_area_summary[, area_share_within_network_trend_sign := 100 * area_weight_sum / sum(area_weight_sum), by = .(network, trend_class)]

fwrite(above_threshold_summary, out_summary)
fwrite(class_area_summary, out_class_area)
fwrite(threshold_summary, out_thresholds)

xlim_summary <- range(
  c(above_threshold_summary$ci_low, above_threshold_summary$ci_high, threshold_summary$pct_all_land_above_threshold),
  na.rm = TRUE
)
xpad <- diff(xlim_summary) * 0.08
xlim_summary <- c(max(0, xlim_summary[1] - xpad), min(100, xlim_summary[2] + xpad))

# -----------------------------------------------------------------------------
# Plot
# -----------------------------------------------------------------------------
world <- ggplot2::map_data("world")

theme_map <- theme_minimal(base_family = pub_base_family, base_size = 9.0) +
  theme(
    panel.grid = element_blank(),
    panel.border = element_rect(fill = NA, colour = "black", linewidth = 0.38),
    axis.title = element_text(face = "bold", size = 8.2),
    axis.text = element_text(color = "black", size = 7.0),
    axis.ticks = element_line(colour = "black", linewidth = 0.25),
    legend.title = element_text(face = "bold", size = 8.0),
    legend.text = element_text(size = 7.0),
    plot.title = element_text(face = "bold", size = 8.9, margin = margin(b = 3)),
    plot.margin = margin(4, 5, 4, 4)
  )

theme_summary <- theme_minimal(base_family = pub_base_family, base_size = 9.0) +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(colour = "grey88", linewidth = 0.25),
    panel.border = element_rect(fill = NA, colour = "black", linewidth = 0.38),
    axis.title = element_text(face = "bold", size = 8.2),
    axis.text = element_text(color = "black", size = 7.0),
    axis.ticks = element_line(colour = "black", linewidth = 0.25),
    plot.title = element_text(face = "bold", size = 8.9, margin = margin(b = 3)),
    plot.margin = margin(4, 4, 4, 5)
  )

make_map_panel <- function(network_name, title_txt) {
  df <- map_dt[network == network_name]
  sites <- site_points[network == network_name]

  ggplot() +
    geom_polygon(
      data = world,
      aes(long, lat, group = group),
      fill = "grey93",
      colour = "grey25",
      linewidth = 0.12
    ) +
    geom_tile(
      data = df,
      aes(lon, lat, fill = map_class),
      width = 0.05,
      height = 0.05
    ) +
    geom_point(
      data = sites,
      aes(lon, lat),
      inherit.aes = FALSE,
      colour = "black",
      size = 0.70,
      alpha = 0.78,
      stroke = 0
    ) +
    scale_fill_manual(
      values = map_class_cols,
      drop = FALSE,
      name = "Significant WUE pixels",
      guide = guide_legend(ncol = 2, byrow = TRUE)
    ) +
    scale_x_continuous(
      breaks = seq(-180, 180, 90),
      labels = fmt_deg,
      expand = expansion(mult = c(0, 0))
    ) +
    scale_y_continuous(
      breaks = c(-60, -30, 0, 30, 60, 80),
      labels = fmt_deg,
      expand = expansion(mult = c(0, 0))
    ) +
    coord_quickmap(xlim = c(-180, 180), ylim = c(lat_min, lat_max)) +
    labs(title = title_txt, x = "Longitude", y = "Latitude") +
    theme_map +
    theme(legend.position = "bottom")
}

make_summary_panel <- function(network_name, title_txt) {
  df <- above_threshold_summary[network == network_name]
  all_land_ref <- unique(df$pct_all_land_above_threshold)
  if (length(all_land_ref) != 1 || !is.finite(all_land_ref)) {
    stop("Could not recover all-land CGS reference for ", network_name)
  }
  label_hjust <- if (all_land_ref > mean(xlim_summary)) 1.08 else -0.08

  ggplot(df) +
    geom_vline(xintercept = all_land_ref, linetype = "dashed", linewidth = 0.45, colour = "grey40") +
    annotate(
      "text",
      x = all_land_ref,
      y = 2.36,
      label = "All valid land",
      hjust = label_hjust,
      vjust = 1,
      size = 2.15,
      colour = "grey35",
      family = pub_base_family
    ) +
    geom_segment(
      aes(
        x = ci_low,
        xend = ci_high,
        y = y_pos,
        yend = y_pos,
        colour = trend_short
      ),
      linewidth = 0.85,
      lineend = "round"
    ) +
    geom_point(aes(pct_area_above_threshold, y_pos, colour = trend_short), size = 2.9) +
    scale_colour_manual(
      values = setNames(trend_info$colour, trend_info$trend_short),
      guide = "none"
    ) +
    scale_y_continuous(
      breaks = trend_info$y_pos,
      labels = trend_info$trend_short,
      limits = c(0.55, 2.45),
      expand = expansion(mult = c(0.04, 0.04))
    ) +
    scale_x_continuous(
      limits = xlim_summary,
      labels = label_number(accuracy = 1, suffix = "%"),
      breaks = pretty_breaks(n = 5),
      expand = expansion(mult = c(0, 0.03))
    ) +
    labs(
      title = title_txt,
      x = "Area with CGS above global\nFLUXNET_Shuttle median (%)",
      y = "WUE trend sign"
    ) +
    theme_summary +
    theme(aspect.ratio = 0.72)
}

rows <- lapply(seq_len(nrow(network_info)), function(i) {
  map_title <- paste(network_info$map_panel[i], network_info$network_label[i])
  summary_title <- paste(network_info$summary_panel[i], network_info$network_label[i])
  make_map_panel(network_info$network[i], map_title) |
    make_summary_panel(network_info$network[i], summary_title)
})

fig <- rows[[1]] / rows[[2]] / rows[[3]] +
  plot_layout(widths = c(1.95, 1), guides = "collect") &
  theme(
    legend.position = "bottom",
    legend.box = "vertical"
  )

save_pub_tiff(out_tiff, fig, width = 230, height = 255, units = "mm", dpi = 600)
save_pub_png(out_png, fig, width = 230, height = 255, units = "mm", dpi = 300)

cat("Saved Supplementary Figure 4 WUE-CGS pixel TIFF:", out_tiff, "\n")
cat("Saved Supplementary Figure 4 WUE-CGS pixel PNG:", out_png, "\n")
cat("Saved above-threshold summary:", out_summary, "\n")
cat("Saved map class area summary:", out_class_area, "\n")
cat("Saved Shuttle median CGS threshold summary:", out_thresholds, "\n")
print(above_threshold_summary[, .(
  network,
  trend_short,
  shuttle_median_CGS_threshold,
  pct_all_land_above_threshold,
  pct_area_above_threshold,
  ci_low,
  ci_high
)][order(network, trend_short)])
print(class_area_summary[order(network, trend_class, map_class)])
