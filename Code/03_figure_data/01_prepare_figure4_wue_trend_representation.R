# =============================================================================
# Figure 4 preparation: strong WUE trend representation
#
# Purpose:
#   Test whether the strongest significant MODIS WUE trends are more or less
#   represented by each FLUXNET network in CGS space.
#
#   The analysis uses only significant WUE pixels (WUE_slope_sig finite; the
#   pixel-wise OLS trend test is computed upstream from annual MODISRI WUE),
#   separates positive and negative WUE trends, ranks pixels by absolute WUE
#   slope intensity within each sign, and summarizes the area-weighted percent
#   of WUE-trend area above the global all-land median CGS of FLUXNET_Shuttle.
#
#   The figure combines:
#     (a) one global map of significant WUE trends, highlighting the strongest
#         50% of positive and negative trends by absolute slope intensity; and
#     (b-c) two representation-curve panels. Lines show network configurations
#         across progressively stronger WUE trend classes. Ribbons show
#         5-degree spatial block bootstrap intervals.
# =============================================================================

graphics.off()

suppressPackageStartupMessages({
  library(data.table)
  library(arrow)
  library(dplyr)
  library(ggplot2)
  library(grid)
  library(maps)
  library(patchwork)
  library(scales)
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
fig_dir <- file.path(base_dir, "Results", "Figure4")

dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

out_tiff <- file.path(fig_dir, "Figure4_WUE_strong_trend_representation_diagnostic.tiff")
out_png <- file.path(fig_dir, "Figure4_WUE_strong_trend_representation_diagnostic.png")
out_summary <- file.path(fig_dir, "Figure4_WUE_strong_trend_representation_summary.csv")
out_thresholds <- file.path(fig_dir, "Figure4_WUE_strong_trend_representation_thresholds.csv")
out_baselines <- file.path(fig_dir, "Figure4_WUE_land_area_baselines.csv")
out_map_summary <- file.path(fig_dir, "Figure4_WUE_strong_trend_representation_map_summary.csv")
out_map_data <- file.path(fig_dir, "Figure4_WUE_strong_trend_representation_map_data.rds")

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
  colour = c("#009E73", "#0072B2", "#D55E00")
)

trend_info <- data.table(
  trend_class = c("positive", "negative"),
  trend_label = c("Positive WUE trends", "Negative WUE trends")
)

map_class_levels <- c(
  "Positive lower 50%",
  "Positive strongest 50%",
  "Negative lower 50%",
  "Negative strongest 50%"
)

map_class_labels <- c(
  "Positive lower 50%" = "Positive\nlower 50%",
  "Positive strongest 50%" = "Positive\nstrongest 50%",
  "Negative lower 50%" = "Negative\nlower 50%",
  "Negative strongest 50%" = "Negative\nstrongest 50%"
)

map_class_cols <- c(
  "Positive lower 50%" = "#9DB9D8",
  "Positive strongest 50%" = "#2166AC",
  "Negative lower 50%" = "#E7A0A8",
  "Negative strongest 50%" = "#B2182B"
)

intensity_classes <- data.table(
  intensity_class = c("All significant", "Top 50%", "Top 25%", "Top 10%", "Top 5%"),
  class_rank = 1:5,
  quantile_prob = c(0, 0.50, 0.75, 0.90, 0.95)
)

# -----------------------------------------------------------------------------
# Helpers
# -----------------------------------------------------------------------------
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

weighted_mean <- function(x, w) {
  ok <- is.finite(x) & is.finite(w) & w > 0
  if (!any(ok)) {
    return(NA_real_)
  }
  sum(x[ok] * w[ok]) / sum(w[ok])
}

bootstrap_above_threshold <- function(dt, cgs_col, threshold, n_boot) {
  obs <- dt[
    is.finite(get(cgs_col)) &
      is.finite(w_area) &
      w_area > 0,
    .(
      n_cells = .N,
      area_weight_sum = sum(w_area, na.rm = TRUE),
      area_above_threshold = sum(w_area * as.numeric(get(cgs_col) >= threshold), na.rm = TRUE),
      mean_CGS = weighted_mean(get(cgs_col), w_area),
      median_CGS = weighted_quantile(get(cgs_col), w_area, 0.5),
      median_slope_intensity = weighted_quantile(slope_intensity, w_area, 0.5),
      q95_slope_intensity = weighted_quantile(slope_intensity, w_area, 0.95)
    ),
    by = .(trend_class, intensity_class, class_rank)
  ]
  obs[, pct_area_above_threshold := 100 * area_above_threshold / area_weight_sum]

  block_summary <- dt[
    is.finite(get(cgs_col)) &
      is.finite(w_area) &
      w_area > 0,
    .(
      w = sum(w_area, na.rm = TRUE),
      w_above = sum(w_area * as.numeric(get(cgs_col) >= threshold), na.rm = TRUE)
    ),
    by = .(trend_class, intensity_class, class_rank, block_id)
  ]

  # Fix block and group order before seeded resampling: Arrow scan order is not stable.
  setorder(block_summary, trend_class, class_rank, block_id)

  boot <- block_summary[
    ,
    {
      vals <- rep(NA_real_, n_boot)
      n_blocks <- .N
      for (b in seq_len(n_boot)) {
        idx <- sample.int(n_blocks, n_blocks, replace = TRUE)
        den <- sum(w[idx], na.rm = TRUE)
        if (den > 0) {
          vals[b] <- 100 * sum(w_above[idx], na.rm = TRUE) / den
        }
      }
      .(
        ci_low = as.numeric(quantile(vals, 0.025, na.rm = TRUE)),
        ci_high = as.numeric(quantile(vals, 0.975, na.rm = TRUE)),
        n_boot_blocks = n_blocks
      )
    },
    by = .(trend_class, intensity_class, class_rank)
  ]

  merge(
    obs,
    boot,
    by = c("trend_class", "intensity_class", "class_rank"),
    all.x = TRUE,
    sort = FALSE
  )
}

# -----------------------------------------------------------------------------
# Load data
# -----------------------------------------------------------------------------
if (!dir.exists(cgs_parquet_dir)) {
  stop("Missing CGS parquet directory: ", cgs_parquet_dir)
}
if (!file.exists(modis_reference_raster)) {
  stop("Missing MODIS reference raster for CRS: ", modis_reference_raster)
}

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

shuttle_threshold <- weighted_quantile(grid$CGS_FLUXNET_Shuttle, grid$w_area, 0.5)
if (!is.finite(shuttle_threshold) || shuttle_threshold <= 0) {
  stop("Invalid FLUXNET_Shuttle median CGS threshold.")
}

# Reference percentages for the same land domain and common CGS threshold.
# These are descriptive baselines; they do not change trend-group estimates.
land_baselines <- rbindlist(lapply(seq_len(nrow(network_info)), function(i) {
  col_i <- network_info$cgs_col[i]
  data.table(
    network = network_info$network[i],
    network_label = network_info$network_label[i],
    cgs_col = col_i,
    threshold_reference_network = "FLUXNET_Shuttle",
    shuttle_median_CGS_threshold = shuttle_threshold,
    pct_all_land_above_threshold = 100 * sum(grid$w_area * (grid[[col_i]] >= shuttle_threshold)) / sum(grid$w_area)
  )
}))
fwrite(land_baselines, out_baselines)

grid_sig <- grid[
  is.finite(WUE_slope_sig) &
    WUE_slope_sig != 0
]

grid_sig[, trend_class := fifelse(WUE_slope_sig > 0, "positive", "negative")]
grid_sig[, slope_intensity := abs(WUE_slope_sig)]
grid_sig[, block_lon := floor((lon + 180) / bootstrap_block_deg)]
grid_sig[, block_lat := floor((lat + 90) / bootstrap_block_deg)]
grid_sig[, block_id := paste(block_lon, block_lat, sep = "_")]

# -----------------------------------------------------------------------------
# Intensity classes
# -----------------------------------------------------------------------------
threshold_summary <- rbindlist(
  lapply(trend_info$trend_class, function(trend_i) {
    dt_i <- grid_sig[trend_class == trend_i]
    out <- copy(intensity_classes)
    out[, `:=`(
      trend_class = trend_i,
      slope_intensity_threshold = vapply(
        quantile_prob,
        function(p) {
          if (p == 0) {
            0
          } else {
            weighted_quantile(dt_i$slope_intensity, dt_i$w_area, p)
          }
        },
        numeric(1)
      )
    )]
    out
  }),
  use.names = TRUE
)

class_dt <- rbindlist(
  lapply(seq_len(nrow(threshold_summary)), function(i) {
    trend_i <- threshold_summary$trend_class[i]
    threshold_i <- threshold_summary$slope_intensity_threshold[i]
    out <- grid_sig[
      trend_class == trend_i &
        slope_intensity >= threshold_i
    ]
    out[, `:=`(
      intensity_class = threshold_summary$intensity_class[i],
      class_rank = threshold_summary$class_rank[i],
      quantile_prob = threshold_summary$quantile_prob[i],
      slope_intensity_threshold = threshold_i
    )]
    out
  }),
  use.names = TRUE
)

threshold_summary <- merge(
  threshold_summary,
  trend_info,
  by = "trend_class",
  all.x = TRUE,
  sort = FALSE
)
threshold_summary[, shuttle_median_CGS_threshold := shuttle_threshold]

# -----------------------------------------------------------------------------
# Map classes
# -----------------------------------------------------------------------------
positive_top50_threshold <- threshold_summary[
  trend_class == "positive" &
    intensity_class == "Top 50%",
  slope_intensity_threshold
]
negative_top50_threshold <- threshold_summary[
  trend_class == "negative" &
    intensity_class == "Top 50%",
  slope_intensity_threshold
]

map_dt <- grid_sig[
  ,
  .(
    x,
    y,
    lon,
    lat,
    w_area,
    trend_class,
    WUE_slope_sig,
    slope_intensity
  )
]

map_dt[, map_class := fcase(
  trend_class == "positive" & slope_intensity >= positive_top50_threshold, "Positive strongest 50%",
  trend_class == "positive", "Positive lower 50%",
  trend_class == "negative" & slope_intensity >= negative_top50_threshold, "Negative strongest 50%",
  trend_class == "negative", "Negative lower 50%"
)]
map_dt[, map_class := factor(map_class, levels = map_class_levels)]
map_dt[, draw_order := fifelse(grepl("strongest", as.character(map_class)), 2L, 1L)]
setorder(map_dt, draw_order)

map_summary <- map_dt[
  ,
  .(
    n_cells = .N,
    area_weight_sum = sum(w_area, na.rm = TRUE),
    mean_slope_intensity = weighted_mean(slope_intensity, w_area),
    median_slope_intensity = weighted_quantile(slope_intensity, w_area, 0.5),
    q95_slope_intensity = weighted_quantile(slope_intensity, w_area, 0.95)
  ),
  by = .(trend_class, map_class)
]
map_summary[, area_share_within_sign := 100 * area_weight_sum / sum(area_weight_sum), by = trend_class]
map_summary[, area_share_within_all_sig_wue := 100 * area_weight_sum / sum(area_weight_sum)]

# -----------------------------------------------------------------------------
# Network summaries
# -----------------------------------------------------------------------------
summary_dt <- rbindlist(
  lapply(seq_len(nrow(network_info)), function(i) {
    out <- bootstrap_above_threshold(
      class_dt,
      network_info$cgs_col[i],
      shuttle_threshold,
      n_boot
    )
    out[, `:=`(
      network = network_info$network[i],
      network_label = network_info$network_label[i],
      cgs_col = network_info$cgs_col[i],
      threshold_reference_network = "FLUXNET_Shuttle",
      shuttle_median_CGS_threshold = shuttle_threshold
    )]
    out
  }),
  use.names = TRUE
)

summary_dt <- merge(
  summary_dt,
  trend_info,
  by = "trend_class",
  all.x = TRUE,
  sort = FALSE
)

summary_dt <- merge(
  summary_dt,
  intensity_classes,
  by = c("intensity_class", "class_rank"),
  all.x = TRUE,
  sort = FALSE
)

summary_dt <- merge(
  summary_dt,
  threshold_summary[, .(
    trend_class,
    intensity_class,
    class_rank,
    slope_intensity_threshold
  )],
  by = c("trend_class", "intensity_class", "class_rank"),
  all.x = TRUE,
  sort = FALSE
)

summary_dt <- merge(
  summary_dt,
  network_info[, .(network, colour)],
  by = "network",
  all.x = TRUE,
  sort = FALSE
)

setorder(summary_dt, trend_class, network, class_rank)
fwrite(summary_dt, out_summary)
fwrite(threshold_summary[order(trend_class, class_rank)], out_thresholds)
fwrite(map_summary[order(trend_class, map_class)], out_map_summary)
saveRDS(
  list(
    map_dt = map_dt,
    summary_dt = summary_dt,
    threshold_summary = threshold_summary,
    map_summary = map_summary,
    map_class_levels = map_class_levels,
    map_class_labels = map_class_labels,
    map_class_cols = map_class_cols,
    network_info = network_info,
    intensity_classes = intensity_classes,
    lat_min = lat_min,
    lat_max = lat_max
  ),
  out_map_data
)

# -----------------------------------------------------------------------------
# Plot
# -----------------------------------------------------------------------------
summary_dt[, intensity_class := factor(intensity_class, levels = intensity_classes$intensity_class)]
summary_dt[, trend_label := factor(trend_label, levels = trend_info$trend_label)]
summary_dt[, network_label := factor(network_label, levels = network_info$network_label)]
summary_dt[, curve_panel_label := fifelse(
  trend_class == "positive",
  "(b) Positive WUE trends",
  "(c) Negative WUE trends"
)]
summary_dt[, curve_panel_label := factor(
  curve_panel_label,
  levels = c("(b) Positive WUE trends", "(c) Negative WUE trends")
)]

x_labels <- c(
  "All significant" = "All",
  "Top 50%" = "Top\n50%",
  "Top 25%" = "Top\n25%",
  "Top 10%" = "Top\n10%",
  "Top 5%" = "Top\n5%"
)

y_lim <- range(c(summary_dt$ci_low, summary_dt$ci_high, 50), na.rm = TRUE)
y_pad <- diff(y_lim) * 0.08
y_lim <- c(max(0, y_lim[1] - y_pad), min(100, y_lim[2] + y_pad))

world <- ggplot2::map_data("world")

theme_map <- theme_minimal(base_family = pub_base_family, base_size = 8.6) +
  theme(
    panel.grid = element_blank(),
    panel.border = element_rect(fill = NA, colour = "black", linewidth = 0.38),
    axis.title = element_blank(),
    axis.text = element_text(colour = "black", size = 6.9),
    axis.ticks = element_line(colour = "black", linewidth = 0.25),
    legend.title = element_text(face = "bold", size = 7.8),
    legend.text = element_text(size = 6.9),
    legend.key.height = unit(4, "mm"),
    legend.key.width = unit(7, "mm"),
    plot.title = element_text(face = "bold", size = 9.0, margin = margin(b = 3)),
    plot.margin = margin(2, 4, 2, 4)
  )

theme_curve <- theme_bw(base_family = pub_base_family, base_size = 8.8) +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(colour = "grey88", linewidth = 0.25),
    panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.38),
    strip.background = element_rect(fill = "grey94", colour = "black", linewidth = 0.38),
    strip.text = element_text(face = "bold", size = 8.4),
    axis.title = element_text(face = "bold", size = 8.5),
    axis.text = element_text(colour = "black", size = 7.2),
    legend.title = element_text(face = "bold", size = 8.0),
    legend.text = element_text(size = 7.2),
    legend.position = "bottom",
    legend.box = "horizontal",
    plot.margin = margin(4, 5, 4, 5)
  )

fmt_deg <- function(x) paste0(x, "\u00B0")

p_map <- ggplot() +
  geom_polygon(
    data = world,
    aes(long, lat, group = group),
    fill = "grey94",
    colour = "grey35",
    linewidth = 0.12
  ) +
  geom_tile(
    data = map_dt,
    aes(lon, lat, fill = map_class),
    width = 0.05,
    height = 0.05
  ) +
  scale_fill_manual(
    values = map_class_cols,
    labels = map_class_labels,
    drop = FALSE,
    name = "WUE trend class",
    guide = guide_legend(nrow = 1, byrow = TRUE)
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
  labs(
    title = "(a) Significant WUE trends and strongest 50% slopes",
    x = NULL,
    y = NULL
  ) +
  theme_map +
  theme(legend.position = "bottom")

p_curves <- ggplot(
  summary_dt,
  aes(
    x = intensity_class,
    y = pct_area_above_threshold,
    group = network_label,
    colour = network_label,
    fill = network_label
  )
) +
  geom_hline(
    data = land_baselines,
    aes(yintercept = pct_all_land_above_threshold, colour = network_label),
    linetype = "dashed",
    linewidth = 0.45,
    show.legend = FALSE
  ) +
  geom_ribbon(
    aes(ymin = ci_low, ymax = ci_high),
    alpha = 0.13,
    colour = NA
  ) +
  geom_line(linewidth = 0.75) +
  geom_point(size = 2.4) +
  facet_wrap(~curve_panel_label, nrow = 1) +
  scale_x_discrete(labels = x_labels, drop = FALSE) +
  scale_y_continuous(
    limits = y_lim,
    breaks = pretty_breaks(n = 6),
    labels = label_number(accuracy = 1, suffix = "%"),
    expand = expansion(mult = c(0, 0.02))
  ) +
  scale_colour_manual(
    values = setNames(network_info$colour, network_info$network_label),
    name = NULL
  ) +
  scale_fill_manual(
    values = setNames(network_info$colour, network_info$network_label),
    name = NULL
  ) +
  labs(
    x = "WUE slope-intensity class",
    y = "Area above CGS\nFLUXNET_Shuttle median"
  ) +
  theme_curve

fig <- p_map / plot_spacer() / p_curves +
  plot_layout(heights = c(1.08, 0.14, 1), guides = "keep")

save_pub_tiff(out_tiff, fig, width = 180, height = 180, units = "mm", dpi = 600)
save_pub_png(out_png, fig, width = 180, height = 180, units = "mm", dpi = 300)

cat("Saved Figure 4 WUE trend representation diagnostic TIFF:", out_tiff, "\n")
cat("Saved Figure 4 WUE trend representation diagnostic PNG:", out_png, "\n")
cat("Saved strong-WUE trend representation summary:", out_summary, "\n")
cat("Saved WUE slope-intensity thresholds:", out_thresholds, "\n")
cat("Saved WUE trend-intensity map summary:", out_map_summary, "\n")
cat("Saved WUE trend map data:", out_map_data, "\n")
print(summary_dt[order(trend_class, network, class_rank), .(
  network,
  trend_class,
  intensity_class,
  slope_intensity_threshold,
  pct_area_above_threshold,
  ci_low,
  ci_high,
  n_cells,
  n_boot_blocks
)])
