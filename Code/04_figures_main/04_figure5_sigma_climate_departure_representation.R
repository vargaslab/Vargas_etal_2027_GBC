# =============================================================================
# Figure 5: historical sigma climate-departure representation
#
# Purpose:
#   Assemble the climate-departure-focused main figure from prepared
#   TerraClimate 0.5-degree sigma climate-departure outputs. The figure compares
#   network CGS on the TerraClimate grid after aggregating V2 native 5 km CGS.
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

fmt_deg <- function(x) paste0(x, "\u00B0")

base_dir <- find_project_root()
source(file.path(base_dir, "Code", "00_config", "01_figure_export_helpers.R"))

fig_dir <- file.path(base_dir, "Results", "Figures_main")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

out_tiff <- file.path(fig_dir, "Figure5_sigma_climate_departure_representation.tiff")
out_png <- file.path(fig_dir, "Figure5_sigma_climate_departure_representation.png")

lat_min <- -60
lat_max <- 84

network_info <- data.table(
  network = c("FLUXNET_2015", "FLUXNET_Shuttle", "FLUXNET_H"),
  network_label = c("FLUXNET_2015", "FLUXNET_Shuttle", "FLUXNET_H"),
  colour = c("#009E73", "#0072B2", "#D55E00")
)

sigma_map_level <- "Strongest 50% historical sigma departure"
sigma_map_label <- "Strongest\n50%"
sigma_map_col <- "#2166AC"

sigma_summary_path <- file.path(base_dir, "Results", "Figure4", "Figure4_sigma_climate_departure_representation_summary.csv")
sigma_map_data_path <- file.path(base_dir, "Results", "Figure4", "Figure4_sigma_climate_departure_representation_map_data.rds")
site_network_path <- file.path(base_dir, "Results", "Tables", "Sites", "fluxnet_site_networks_projected_modis_5km.csv")

required_files <- c(sigma_summary_path, sigma_map_data_path, site_network_path)
missing_files <- required_files[!file.exists(required_files)]
if (length(missing_files)) {
  stop("Missing required Figure 5 files:\n", paste(missing_files, collapse = "\n"))
}

# Load prepared products only; climate analogs and CGS aggregation are upstream.
sigma_summary <- fread(sigma_summary_path)
sigma_prepared <- readRDS(sigma_map_data_path)
shuttle_sites <- fread(site_network_path)[
  network == "FLUXNET_Shuttle" &
    is.finite(lon) &
    is.finite(lat) &
    lat >= lat_min &
    lat <= lat_max,
  .(Site_ID, lon, lat)
]
shuttle_sites <- unique(shuttle_sites, by = c("Site_ID", "lon", "lat"))

sigma_summary[, intensity_class := factor(
  intensity_class,
  levels = c("All land", "Top 50%", "Top 25%", "Top 10%", "Top 5%")
)]
sigma_summary[, network_label := factor(network_label, levels = network_info$network_label)]

sigma_map <- as.data.table(sigma_prepared$map_dt)
sigma_map <- sigma_map[
  is.finite(x) &
    is.finite(y) &
    y >= lat_min &
    y <= lat_max &
    !is.na(map_class)
]
sigma_map[, map_class := factor(sigma_map_level, levels = sigma_map_level)]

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
    axis.title = element_text(face = "bold", size = 8.3),
    axis.text = element_text(colour = "black", size = 7.0),
    legend.title = element_text(face = "bold", size = 7.8),
    legend.text = element_text(size = 7.0),
    legend.position = "bottom",
    legend.box = "horizontal",
    plot.title = element_text(face = "bold", size = 9.0, margin = margin(b = 3)),
    plot.margin = margin(4, 5, 4, 5)
  )

sigma_x_labels <- c(
  "All land" = "All",
  "Top 50%" = "Top\n50%",
  "Top 25%" = "Top\n25%",
  "Top 10%" = "Top\n10%",
  "Top 5%" = "Top\n5%"
)

sigma_y_lim <- range(c(sigma_summary$ci_low, sigma_summary$ci_high, 50), na.rm = TRUE)
sigma_y_pad <- diff(sigma_y_lim) * 0.08
sigma_y_lim <- c(max(0, sigma_y_lim[1] - sigma_y_pad), min(100, sigma_y_lim[2] + sigma_y_pad))

p_sigma_map <- ggplot() +
  geom_polygon(
    data = world,
    aes(long, lat, group = group),
    fill = "grey94",
    colour = "grey35",
    linewidth = 0.12
  ) +
  geom_tile(
    data = sigma_map,
    aes(x, y, fill = map_class),
    width = 0.5,
    height = 0.5
  ) +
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
    values = setNames(sigma_map_col, sigma_map_level),
    labels = setNames(sigma_map_label, sigma_map_level),
    drop = FALSE,
    name = "Sigma\ndeparture",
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
    title = "(a) Historical sigma climate departure in MAT + PPT + VPD space",
    x = "Longitude",
    y = "Latitude"
  ) +
  theme_map +
  theme(
    legend.position = c(0.035, 0.075),
    legend.justification = c(0, 0),
    legend.direction = "horizontal",
    legend.background = element_rect(fill = alpha("white", 0.88), colour = "grey45", linewidth = 0.22),
    legend.title = element_text(face = "bold", size = 7.1),
    legend.text = element_text(size = 6.4),
    legend.key.height = unit(3.5, "mm"),
    legend.key.width = unit(5.9, "mm"),
    legend.margin = margin(2, 4, 2, 4),
    legend.box.margin = margin(0, 0, 0, 0)
  )

p_sigma_curves <- ggplot(
  sigma_summary,
  aes(
    x = intensity_class,
    y = pct_area_above_threshold,
    group = network_label,
    colour = network_label,
    fill = network_label
  )
) +
  geom_hline(yintercept = 50, linetype = "dashed", linewidth = 0.45, colour = "grey35") +
  geom_ribbon(aes(ymin = ci_low, ymax = ci_high), alpha = 0.13, colour = NA) +
  geom_line(linewidth = 0.75) +
  geom_point(size = 2.25) +
  scale_x_discrete(labels = sigma_x_labels, drop = FALSE) +
  scale_y_continuous(
    limits = sigma_y_lim,
    breaks = pretty_breaks(n = 6),
    labels = label_number(accuracy = 1, suffix = "%"),
    expand = expansion(mult = c(0, 0.02))
  ) +
  scale_colour_manual(values = setNames(network_info$colour, network_info$network_label), name = NULL) +
  scale_fill_manual(values = setNames(network_info$colour, network_info$network_label), name = NULL) +
  labs(
    title = "(b) Representation of sigma climate-departure classes",
    x = "Historical sigma climate-departure class",
    y = "Area with CGS above global\nFLUXNET_Shuttle median (%)"
  ) +
  theme_curve

fig <- p_sigma_map / plot_spacer() / p_sigma_curves +
  plot_layout(heights = c(1.10, 0.08, 1.00), guides = "keep")

save_pub_tiff(out_tiff, fig, width = 180, height = 170, units = "mm", dpi = 600)
save_pub_png(out_png, fig, width = 180, height = 170, units = "mm", dpi = 300)

cat("Saved Figure 5 TIFF:", out_tiff, "\n")
cat("Saved Figure 5 PNG:", out_png, "\n")
