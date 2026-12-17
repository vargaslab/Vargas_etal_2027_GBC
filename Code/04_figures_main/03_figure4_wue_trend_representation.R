# =============================================================================
# Figure 4: WUE-trend representation
#
# Purpose:
#   Assemble the WUE-focused main figure from prepared native MODIS 5 km WUE
#   trend outputs. This figure shows where significant WUE trends occur and how
#   much of each WUE trend-intensity class has CGS above the global
#   FLUXNET_Shuttle median.
# =============================================================================

graphics.off()

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(grid)
  library(maps)
  library(patchwork)
  library(scales)
})

source("Code/00_config/00_project_paths_and_settings.R")
base_dir <- project_root

fmt_deg <- function(x) paste0(x, "\u00B0")
source(file.path(base_dir, "Code", "00_config", "01_figure_export_helpers.R"))
source(file.path(base_dir, "Code", "00_config", "02_native_map_helpers.R"))

fig_dir <- file.path(base_dir, "Results", "Figures_main")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

out_tiff <- file.path(fig_dir, "Figure4_WUE_trend_representation.tiff")
out_png <- file.path(fig_dir, "Figure4_WUE_trend_representation.png")

lat_min <- -60
lat_max <- 84

network_info <- data.table(
  network = c("FLUXNET_2015", "FLUXNET_Shuttle", "FLUXNET_H"),
  network_label = c("FLUXNET_2015", "FLUXNET_Shuttle", "FLUXNET_H"),
  colour = c("#009E73", "#0072B2", "#D55E00")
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

wue_summary_path <- file.path(base_dir, "Results", "Figure4", "Figure4_WUE_strong_trend_representation_summary.csv")
wue_map_data_path <- zenodo_file("Figure4_WUE_strong_trend_representation_map_data.rds")
wue_baseline_path <- file.path(base_dir, "Results", "Figure4", "Figure4_WUE_land_area_baselines.csv")
site_network_path <- file.path(base_dir, "Results", "Tables", "Sites", "fluxnet_site_networks_projected_modis_5km.csv")

required_files <- c(wue_summary_path, wue_map_data_path, wue_baseline_path, site_network_path)
missing_files <- required_files[!file.exists(required_files)]
if (length(missing_files)) {
  stop("Missing required Figure 4 files:\n", paste(missing_files, collapse = "\n"))
}

# Load prepared products only; WUE trends and CGS are computed upstream.
wue_summary <- fread(wue_summary_path)
land_baselines <- fread(wue_baseline_path)
stopifnot(nrow(land_baselines) == 3L, !anyDuplicated(land_baselines$network),
  setequal(land_baselines$network, network_info$network),
  all(is.finite(land_baselines$pct_all_land_above_threshold)),
  all(land_baselines$pct_all_land_above_threshold >= 0 & land_baselines$pct_all_land_above_threshold <= 100),
  max(abs(land_baselines$shuttle_median_CGS_threshold - unique(wue_summary$shuttle_median_CGS_threshold))) < 1e-12)
land_baselines[, network_label := factor(network_label, levels = network_info$network_label)]
wue_prepared <- readRDS(wue_map_data_path)
shuttle_sites <- fread(site_network_path)[
  network == "FLUXNET_Shuttle" &
    is.finite(lon) &
    is.finite(lat) &
    lat >= lat_min &
    lat <= lat_max,
  .(Site_ID, lon, lat)
]
shuttle_sites <- unique(shuttle_sites, by = c("Site_ID", "lon", "lat"))

wue_summary[, intensity_class := factor(
  intensity_class,
  levels = c("All significant", "Top 50%", "Top 25%", "Top 10%", "Top 5%")
)]
wue_summary[, network_label := factor(network_label, levels = network_info$network_label)]
wue_summary[, curve_panel_label := fifelse(
  trend_class == "positive",
  "(b) Positive WUE trends",
  "(c) Negative WUE trends"
)]
wue_summary[, curve_panel_label := factor(
  curve_panel_label,
  levels = c("(b) Positive WUE trends", "(c) Negative WUE trends")
)]

wue_map <- as.data.table(wue_prepared$map_dt)
wue_map <- wue_map[
  is.finite(lon) &
    is.finite(lat) &
    lat >= lat_min &
    lat <= lat_max &
    !is.na(map_class)
]
wue_map[, map_class := factor(as.character(map_class), levels = map_class_levels)]
if (!"draw_order" %in% names(wue_map)) {
  wue_map[, draw_order := fifelse(grepl("strongest", as.character(map_class)), 2L, 1L)]
}
setorder(wue_map, draw_order)

wue_map[, display_code := as.integer(map_class)]
modis_reference_raster <- zenodo_file("MODIS_WUE_Slope_5km_2000_2021.tif")
map_display <- native_map_project(wue_map, "display_code", modis_reference_raster,
  file.path(base_dir, "Results/Intermediate/Map_display/Figure4_WUE_WGS84.tif"))
world <- ggplot2::map_data("world")

theme_map <- theme_minimal(base_family = pub_base_family, base_size = 8.4) +
  theme(
    panel.grid = element_blank(),
    panel.border = element_rect(fill = NA, colour = "black", linewidth = 0.38),
    axis.title = element_text(face = "bold", size = 7.8),
    axis.text = element_text(colour = "black", size = 6.8),
    axis.ticks = element_line(colour = "black", linewidth = 0.25),
    legend.title = element_text(face = "bold", size = 7.4),
    legend.text = element_text(size = 6.6),
    legend.key.height = unit(3.7, "mm"),
    legend.key.width = unit(6.4, "mm"),
    plot.title = element_text(face = "bold", size = 9.0, margin = margin(b = 3)),
    plot.margin = margin(2, 4, 2, 4)
  )

theme_curve <- theme_bw(base_family = pub_base_family, base_size = 8.6) +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(colour = "grey88", linewidth = 0.25),
    panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.38),
    strip.background = element_rect(fill = "grey94", colour = "black", linewidth = 0.38),
    strip.text = element_text(face = "bold", size = 8.2),
    axis.title = element_text(face = "bold", size = 8.3),
    axis.text = element_text(colour = "black", size = 7.0),
    legend.title = element_text(face = "bold", size = 7.8),
    legend.text = element_text(size = 7.0),
    legend.position = "bottom",
    legend.box = "horizontal",
    plot.title = element_text(face = "bold", size = 9.0, margin = margin(b = 3)),
    plot.margin = margin(4, 5, 4, 5)
  )

wue_x_labels <- c(
  "All significant" = "All",
  "Top 50%" = "Top\n50%",
  "Top 25%" = "Top\n25%",
  "Top 10%" = "Top\n10%",
  "Top 5%" = "Top\n5%"
)

wue_y_lim <- range(c(wue_summary$ci_low, wue_summary$ci_high, 50), na.rm = TRUE)
wue_y_pad <- diff(wue_y_lim) * 0.08
wue_y_lim <- c(max(0, wue_y_lim[1] - wue_y_pad), min(100, wue_y_lim[2] + wue_y_pad))

p_wue_map <- ggplot() +
  geom_polygon(
    data = world,
    aes(long, lat, group = group),
    fill = "grey94",
    colour = "grey35",
    linewidth = 0.12
  ) +
  native_map_category_layer(map_display[[1]], map_class_levels, map_class_cols) +
  geom_point(
    data = shuttle_sites,
    aes(lon, lat),
    inherit.aes = FALSE,
    colour = "black",
    size = 0.70,
    alpha = 0.78,
    stroke = 0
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
    x = "Longitude",
    y = "Latitude"
  ) +
  theme_map +
  theme(legend.position = "bottom")

p_wue_curves <- ggplot(
  wue_summary,
  aes(
    x = intensity_class,
    y = pct_area_above_threshold,
    group = network_label,
    colour = network_label,
    fill = network_label
  )
) +
  geom_hline(data = land_baselines,
    aes(yintercept = pct_all_land_above_threshold, colour = network_label),
    linetype = "dashed", linewidth = 0.45, show.legend = FALSE) +
  geom_ribbon(aes(ymin = ci_low, ymax = ci_high), alpha = 0.13, colour = NA) +
  geom_line(linewidth = 0.75) +
  geom_point(size = 2.25) +
  facet_wrap(~curve_panel_label, nrow = 1) +
  scale_x_discrete(labels = wue_x_labels, drop = FALSE) +
  scale_y_continuous(
    limits = wue_y_lim,
    breaks = pretty_breaks(n = 6),
    labels = label_number(accuracy = 1, suffix = "%"),
    expand = expansion(mult = c(0, 0.02))
  ) +
  scale_colour_manual(values = setNames(network_info$colour, network_info$network_label), name = NULL) +
  scale_fill_manual(values = setNames(network_info$colour, network_info$network_label), name = NULL) +
  labs(
    x = "WUE slope-intensity class",
    y = "Area with CGS above global\nFLUXNET_Shuttle median (%)"
  ) +
  theme_curve +
  theme(
    legend.position = "bottom",
    legend.box = "horizontal"
  )

fig <- p_wue_map / plot_spacer() / p_wue_curves +
  plot_layout(heights = c(1.10, 0.08, 1.00), guides = "keep")

save_pub_tiff(out_tiff, fig, width = 180, height = 170, units = "mm", dpi = 600)
save_pub_png(out_png, fig, width = 180, height = 170, units = "mm", dpi = 300)

cat("Saved Figure 4 TIFF:", out_tiff, "\n")
cat("Saved Figure 4 PNG:", out_png, "\n")
