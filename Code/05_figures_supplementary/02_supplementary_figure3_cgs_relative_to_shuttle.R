# =============================================================================
# Supplementary Figure 3: percent CGS differences relative to FLUXNET_Shuttle
#
# Purpose:
#   This script is for a supplementary figure. It does not recompute CGS.
#   It reads the Mahalanobis CGS parquet produced by
#   07_compute_cgs_mahalanobis.R and visualizes percent differences relative
#   to FLUXNET_Shuttle, the accessible-data baseline network.
#
# Interpretation:
#   %Delta CGS = 100 * (CGS_network - CGS_FLUXNET_Shuttle) / CGS_FLUXNET_Shuttle
#
#   Positive values mean higher CGS than FLUXNET_Shuttle, i.e. worse
#   environmental representation. Negative values mean lower CGS than
#   FLUXNET_Shuttle, i.e. better environmental representation.
#
#   The maps use discrete percent classes. Opposite-sign values are mapped as
#   light grey so each map emphasizes one analytical direction.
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
fig_dir <- file.path(base_dir, "Results", "Figures_supplementary")

dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

out_tiff <- file.path(fig_dir, "Supplementary_Figure3_CGS_relative_to_FLUXNET_Shuttle.tiff")
out_png <- file.path(fig_dir, "Supplementary_Figure3_CGS_relative_to_FLUXNET_Shuttle.png")
out_summary <- file.path(fig_dir, "Supplementary_Figure3_CGS_relative_to_FLUXNET_Shuttle_summary.csv")
out_lat_summary <- file.path(fig_dir, "Supplementary_Figure3_CGS_relative_to_FLUXNET_Shuttle_latitudinal_summary.csv")
out_bin_summary <- file.path(fig_dir, "Supplementary_Figure3_CGS_relative_to_FLUXNET_Shuttle_bin_summary.csv")

# -----------------------------------------------------------------------------
# Settings
# -----------------------------------------------------------------------------
lat_min <- -60
lat_max <- 84
band_width <- 5L
fmt_deg <- function(x) paste0(x, "°")

positive_levels <- c("0-25%", "25-50%", "50-75%", ">75%")
negative_levels <- c("<-75%", "-75 to -50%", "-50 to -25%", "-25 to 0%")

positive_colours <- c(
  "0-25%" = "#FFFFB2",
  "25-50%" = "#FECC5C",
  "50-75%" = "#FD8D3C",
  ">75%" = "#BD0026"
)

negative_colours <- c(
  "<-75%" = "#005A32",
  "-75 to -50%" = "#238B45",
  "-50 to -25%" = "#41B6C4",
  "-25 to 0%" = "#C6DBEF"
)

# -----------------------------------------------------------------------------
# Helpers
# -----------------------------------------------------------------------------
pct_denom <- function(v) {
  z <- v[is.finite(v) & v > 0]
  if (!length(z)) return(1e-6)
  q <- as.numeric(stats::quantile(z, 0.01, na.rm = TRUE))
  if (is.finite(q) && q > 0) q else 1e-6
}

classify_positive_pct <- function(x) {
  out <- fifelse(
    x <= 0, NA_character_,
    fifelse(
      x <= 25, "0-25%",
      fifelse(
        x <= 50, "25-50%",
        fifelse(x <= 75, "50-75%", ">75%")
      )
    )
  )
  factor(out, levels = positive_levels)
}

classify_negative_pct <- function(x) {
  out <- fifelse(
    x >= 0, NA_character_,
    fifelse(
      x <= -75, "<-75%",
      fifelse(
        x <= -50, "-75 to -50%",
        fifelse(x <= -25, "-50 to -25%", "-25 to 0%")
      )
    )
  )
  factor(out, levels = negative_levels)
}

lat_summary_pct <- function(dt, pct_col, comparison_label) {
  out <- copy(dt)
  out[, band_floor := floor(lat / band_width) * band_width]
  out[, lat_band := band_floor + band_width / 2]

  ans <- out[
    ,
    .(
      mean_pct = sum(get(pct_col) * cell_area_m2, na.rm = TRUE) / sum(cell_area_m2, na.rm = TRUE),
      n_cells = .N,
      area_weight_sum = sum(cell_area_m2, na.rm = TRUE)
    ),
    by = lat_band
  ]

  full_bands <- data.table(
    lat_band = seq(
      floor(lat_min / band_width) * band_width + band_width / 2,
      floor(lat_max / band_width) * band_width + band_width / 2,
      by = band_width
    )
  )

  ans <- merge(full_bands, ans, by = "lat_band", all.x = TRUE)
  ans[, comparison := comparison_label]
  ans[order(lat_band)]
}

# -----------------------------------------------------------------------------
# Load CGS data
# -----------------------------------------------------------------------------
if (!dir.exists(cgs_parquet_dir)) {
  stop("Missing CGS parquet directory: ", cgs_parquet_dir)
}
if (!file.exists(modis_reference_raster)) {
  stop("Missing MODIS reference raster for CRS: ", modis_reference_raster)
}

grid <- arrow::open_dataset(cgs_parquet_dir) |>
  dplyr::select(
    x, y, cell_area_m2,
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
    is.finite(CGS_FLUXNET_2015) &
    is.finite(CGS_FLUXNET_Shuttle) &
    is.finite(CGS_FLUXNET_H)
]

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

denom_eps <- pct_denom(grid$CGS_FLUXNET_Shuttle)

grid[, pct_dCGS_FLUXNET_2015_vs_Shuttle := 100 * (CGS_FLUXNET_2015 - CGS_FLUXNET_Shuttle) / pmax(CGS_FLUXNET_Shuttle, denom_eps)]
grid[, pct_dCGS_FLUXNET_H_vs_Shuttle := 100 * (CGS_FLUXNET_H - CGS_FLUXNET_Shuttle) / pmax(CGS_FLUXNET_Shuttle, denom_eps)]

grid[, pct_positive_2015_class := classify_positive_pct(pct_dCGS_FLUXNET_2015_vs_Shuttle)]
grid[, pct_negative_H_class := classify_negative_pct(pct_dCGS_FLUXNET_H_vs_Shuttle)]

# -----------------------------------------------------------------------------
# Supplementary summary tables
# -----------------------------------------------------------------------------
summary_table <- rbindlist(list(
  data.table(
    comparison = "FLUXNET_2015 vs FLUXNET_Shuttle",
    display_panel = "positive percent-difference classes",
    mean_pct_area_weighted = sum(grid$pct_dCGS_FLUXNET_2015_vs_Shuttle * grid$cell_area_m2, na.rm = TRUE) / sum(grid$cell_area_m2, na.rm = TRUE),
    median_pct = median(grid$pct_dCGS_FLUXNET_2015_vs_Shuttle, na.rm = TRUE),
    q05_pct = as.numeric(quantile(grid$pct_dCGS_FLUXNET_2015_vs_Shuttle, 0.05, na.rm = TRUE)),
    q95_pct = as.numeric(quantile(grid$pct_dCGS_FLUXNET_2015_vs_Shuttle, 0.95, na.rm = TRUE)),
    pct_cells_below_0 = 100 * mean(grid$pct_dCGS_FLUXNET_2015_vs_Shuttle < 0, na.rm = TRUE),
    pct_cells_above_100 = 100 * mean(grid$pct_dCGS_FLUXNET_2015_vs_Shuttle > 100, na.rm = TRUE)
  ),
  data.table(
    comparison = "FLUXNET_H vs FLUXNET_Shuttle",
    display_panel = "negative percent-difference classes",
    mean_pct_area_weighted = sum(grid$pct_dCGS_FLUXNET_H_vs_Shuttle * grid$cell_area_m2, na.rm = TRUE) / sum(grid$cell_area_m2, na.rm = TRUE),
    median_pct = median(grid$pct_dCGS_FLUXNET_H_vs_Shuttle, na.rm = TRUE),
    q05_pct = as.numeric(quantile(grid$pct_dCGS_FLUXNET_H_vs_Shuttle, 0.05, na.rm = TRUE)),
    q95_pct = as.numeric(quantile(grid$pct_dCGS_FLUXNET_H_vs_Shuttle, 0.95, na.rm = TRUE)),
    pct_cells_below_0 = 100 * mean(grid$pct_dCGS_FLUXNET_H_vs_Shuttle < 0, na.rm = TRUE),
    pct_cells_above_100 = 100 * mean(grid$pct_dCGS_FLUXNET_H_vs_Shuttle > 100, na.rm = TRUE)
  )
))

bin_summary <- rbindlist(list(
  grid[
    !is.na(pct_positive_2015_class),
    .(
      n_cells = .N,
      area_weight_sum = sum(cell_area_m2, na.rm = TRUE),
      area_share_pct = 100 * sum(cell_area_m2, na.rm = TRUE) / sum(grid$cell_area_m2, na.rm = TRUE)
    ),
    by = .(class = pct_positive_2015_class)
  ][, `:=`(
    comparison = "FLUXNET_2015 vs FLUXNET_Shuttle",
    display_panel = "positive percent-difference classes"
  )],
  grid[
    !is.na(pct_negative_H_class),
    .(
      n_cells = .N,
      area_weight_sum = sum(cell_area_m2, na.rm = TRUE),
      area_share_pct = 100 * sum(cell_area_m2, na.rm = TRUE) / sum(grid$cell_area_m2, na.rm = TRUE)
    ),
    by = .(class = pct_negative_H_class)
  ][, `:=`(
    comparison = "FLUXNET_H vs FLUXNET_Shuttle",
    display_panel = "negative percent-difference classes"
  )]
), use.names = TRUE)
setcolorder(bin_summary, c("comparison", "display_panel", "class", "n_cells", "area_weight_sum", "area_share_pct"))

lat_2015 <- lat_summary_pct(grid, "pct_dCGS_FLUXNET_2015_vs_Shuttle", "FLUXNET_2015 vs FLUXNET_Shuttle")
lat_h <- lat_summary_pct(grid, "pct_dCGS_FLUXNET_H_vs_Shuttle", "FLUXNET_H vs FLUXNET_Shuttle")
lat_summary <- rbindlist(list(lat_2015, lat_h), use.names = TRUE)

fwrite(summary_table, out_summary)
fwrite(lat_summary, out_lat_summary)
fwrite(bin_summary, out_bin_summary)

# -----------------------------------------------------------------------------
# Themes
# -----------------------------------------------------------------------------
theme_map <- theme_minimal(base_family = pub_base_family, base_size = 9.0) +
  theme(
    panel.grid.major = element_line(colour = "grey88", linewidth = 0.22),
    panel.grid.minor = element_blank(),
    panel.border = element_rect(fill = NA, colour = "black", linewidth = 0.38),
    axis.title = element_text(face = "bold", size = 8.4),
    axis.text = element_text(color = "black", size = 7.0),
    axis.ticks = element_line(colour = "black", linewidth = 0.25),
    legend.position = "bottom",
    legend.title = element_text(face = "bold", size = 7.6),
    legend.text = element_text(size = 6.4),
    plot.title = element_text(face = "bold", size = 8.8, margin = margin(b = 3)),
    plot.margin = margin(4, 5, 4, 4)
  )

theme_lat <- theme_minimal(base_family = pub_base_family, base_size = 8.7) +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(colour = "grey86", linewidth = 0.22),
    panel.border = element_rect(fill = NA, colour = "black", linewidth = 0.38),
    axis.title = element_text(face = "bold", size = 8.0),
    axis.text = element_text(color = "black", size = 6.8),
    axis.ticks = element_line(colour = "black", linewidth = 0.25),
    plot.title = element_blank(),
    plot.margin = margin(4, 4, 29, 2)
  )

world <- ggplot2::map_data("world")

add_common_map_layers <- function(p) {
  p +
    geom_path(
      data = world,
      aes(long, lat, group = group),
      colour = "black",
      linewidth = 0.18,
      inherit.aes = FALSE
    ) +
    scale_x_continuous(
      breaks = seq(-180, 180, 60),
      labels = fmt_deg,
      expand = expansion(mult = c(0, 0))
    ) +
    scale_y_continuous(
      breaks = c(80, 60, 30, 0, -30, -60),
      labels = fmt_deg,
      expand = expansion(mult = c(0, 0))
    ) +
    coord_quickmap(xlim = c(-180, 180), ylim = c(lat_max, lat_min))
}

make_positive_map <- function(dt) {
  p <- ggplot(dt) +
    geom_tile(aes(x = lon, y = lat, fill = pct_positive_2015_class), width = 0.05, height = 0.05)

  add_common_map_layers(p) +
    scale_fill_manual(
      name = "%Delta CGS\nFLUXNET_2015 - Shuttle",
      values = positive_colours,
      drop = FALSE,
      na.translate = FALSE,
      na.value = "grey92",
      guide = guide_legend(
        title.position = "top",
        title.hjust = 0.5,
        nrow = 2,
        ncol = 2,
        byrow = TRUE,
        keywidth = unit(8, "mm"),
        keyheight = unit(3.6, "mm")
      )
    ) +
    annotate("text", x = -176, y = 79, label = "(a)", hjust = 0, vjust = 1, fontface = "bold", size = 4.0) +
    labs(
      title = "Areas with higher CGS in FLUXNET_2015",
      x = "Longitude",
      y = "Latitude"
    ) +
    theme_map
}

make_negative_map <- function(dt) {
  p <- ggplot(dt) +
    geom_tile(aes(x = lon, y = lat, fill = pct_negative_H_class), width = 0.05, height = 0.05)

  add_common_map_layers(p) +
    scale_fill_manual(
      name = "%Delta CGS\nFLUXNET_H - Shuttle",
      values = negative_colours,
      drop = FALSE,
      na.translate = FALSE,
      na.value = "grey92",
      guide = guide_legend(
        title.position = "top",
        title.hjust = 0.5,
        nrow = 2,
        ncol = 2,
        byrow = TRUE,
        keywidth = unit(8, "mm"),
        keyheight = unit(3.6, "mm")
      )
    ) +
    annotate("text", x = -176, y = 79, label = "(b)", hjust = 0, vjust = 1, fontface = "bold", size = 4.0) +
    labs(
      title = "Areas with lower CGS in FLUXNET_H",
      x = "Longitude",
      y = "Latitude"
    ) +
    theme_map
}

make_lat <- function(df, colour, panel, xlim, breaks) {
  ggplot(df, aes(mean_pct, lat_band)) +
    geom_vline(xintercept = 0, linewidth = 0.45, colour = "grey25", linetype = "dashed") +
    geom_path(linewidth = 0.9, colour = colour, na.rm = TRUE) +
    geom_point(size = 1.1, colour = colour, na.rm = TRUE) +
    scale_x_continuous(
      limits = xlim,
      breaks = breaks,
      labels = function(z) paste0(z, "%"),
      expand = expansion(mult = c(0.02, 0.04))
    ) +
    scale_y_continuous(
      limits = c(lat_max, lat_min),
      breaks = c(80, 60, 30, 0, -30, -60),
      labels = fmt_deg
    ) +
    coord_cartesian(ylim = c(lat_max, lat_min)) +
    annotate(
      "text",
      x = xlim[2],
      y = 79,
      label = panel,
      hjust = 1,
      vjust = 1,
      fontface = "bold",
      size = 4.0
    ) +
    labs(x = "Mean %Delta CGS", y = "Latitude") +
    theme_lat
}

p_map_2015 <- make_positive_map(grid)
p_map_h <- make_negative_map(grid)

supp_fig <- p_map_2015 / p_map_h

# -----------------------------------------------------------------------------
# Save supplementary figure
# -----------------------------------------------------------------------------
save_pub_tiff(out_tiff, supp_fig, width = 180, height = 175, units = "mm", dpi = 600)
save_pub_png(out_png, supp_fig, width = 180, height = 175, units = "mm", dpi = 300)

cat("Saved supplementary CGS TIFF:", out_tiff, "\n")
cat("Saved supplementary CGS PNG:", out_png, "\n")
cat("Saved supplementary summary:", out_summary, "\n")
cat("Saved supplementary latitudinal summary:", out_lat_summary, "\n")
print(summary_table)
