# =============================================================================
# Figure 1: FLUXNET geography, climate space, and latitude
#
# Purpose:
#   Reproduce the old three-panel network-distribution figure in the V2 workflow:
#     (a) global site distribution,
#     (b) TerraClimate temperature-precipitation climate space with global
#         TerraClimate land climate space as background,
#     (c) latitudinal site-count distribution.
#
# Inputs:
#   Results/Tables/Sites/fluxnet_site_networks_clean.csv
#   Results/Tables/Sites/fluxnet_site_network_summary.csv
#   Data/TerraClimate/annual/TerraClimate_MAT_CWD_VPD_PPT_005deg_<year>.tif
# =============================================================================

graphics.off()

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(maps)
  library(patchwork)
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

site_dir <- file.path(base_dir, "Results", "Tables", "Sites")
terraclimate_annual_dir <- file.path(base_dir, "Data", "TerraClimate", "annual")
fig_main_dir <- file.path(base_dir, "Results", "Figures_main")

dir.create(fig_main_dir, recursive = TRUE, showWarnings = FALSE)

site_networks_path <- file.path(site_dir, "fluxnet_site_networks_clean.csv")
site_summary_path <- file.path(site_dir, "fluxnet_site_network_summary.csv")

# -----------------------------------------------------------------------------
# Settings
# -----------------------------------------------------------------------------
site_files <- data.table(
  network = c("FLUXNET_2015", "FLUXNET_Shuttle", "FLUXNET_H"),
  colour = c("#009E73", "#0072B2", "#D55E00")
)

plot_order <- c("FLUXNET_H", "FLUXNET_Shuttle", "FLUXNET_2015")
legend_order <- c("FLUXNET_2015", "FLUXNET_Shuttle", "FLUXNET_H")

lat_min <- -60
lat_max <- 90
band_width <- 5L

site_point_size <- 0.82
site_point_alpha <- 0.92

climate_years <- 2001:2024

fmt_deg <- function(x) paste0(x, "\u00B0")

out_stem <- "Figure1_FLUXNET_geography_climate_latitude"
out_tiff <- file.path(fig_main_dir, paste0(out_stem, ".tiff"))
out_png <- file.path(fig_main_dir, paste0(out_stem, ".png"))
out_pdf <- file.path(fig_main_dir, paste0(out_stem, ".pdf"))
out_site_climate <- file.path(fig_main_dir, paste0(out_stem, "_site_climate.csv"))
out_global_climate <- file.path(fig_main_dir, paste0(out_stem, "_global_TerraClimate_background.csv"))
out_lat_summary <- file.path(fig_main_dir, paste0(out_stem, "_latitudinal_distribution.csv"))
out_qc <- file.path(fig_main_dir, paste0(out_stem, "_QC_summary.csv"))

# -----------------------------------------------------------------------------
# Site and climate helpers
# -----------------------------------------------------------------------------
lat_summary_sites <- function(dt) {
  full_bands <- data.table(
    lat_band = seq(
      floor(lat_min / band_width) * band_width + band_width / 2,
      ceiling(lat_max / band_width) * band_width - band_width / 2,
      by = band_width
    )
  )
  full_grid <- CJ(network = plot_order, lat_band = full_bands$lat_band)

  work <- copy(dt)
  work[, band_floor := floor(lat / band_width) * band_width]
  work[, lat_band := band_floor + band_width / 2]

  out <- work[, .(site_count = .N), by = .(network, lat_band)]
  out <- merge(full_grid, out, by = c("network", "lat_band"), all.x = TRUE)
  out[is.na(site_count), site_count := 0L]
  out[, network_total := sum(site_count), by = network]
  out[, plot_rank := match(network, plot_order)]
  out[order(plot_rank, lat_band)]
}

extract_terraclimate_site_climate <- function(site_dt, annual_dir, years) {
  annual_paths <- file.path(annual_dir, sprintf("TerraClimate_MAT_CWD_VPD_PPT_005deg_%d.tif", years))
  missing <- annual_paths[!file.exists(annual_paths)]
  if (length(missing)) {
    stop("Missing TerraClimate annual rasters: ", paste(missing, collapse = ", "))
  }

  coords <- unique(site_dt[, .(coord_id, lon, lat)], by = "coord_id")
  pts <- terra::vect(
    as.data.frame(coords[, .(coord_id, lon, lat)]),
    geom = c("lon", "lat"),
    crs = "EPSG:4326",
    keepgeom = FALSE
  )

  annual <- vector("list", length(years))
  for (i in seq_along(years)) {
    year_i <- years[i]
    cat(sprintf("[%02d/%02d] Extracting TerraClimate MAT/PPT for %d\n", i, length(years), year_i))
    r <- terra::rast(annual_paths[i])[[c("MAT", "PPT")]]
    names(r) <- c("MAT_C", "PPT_mm_yr")
    vals <- as.data.table(terra::extract(r, pts, method = "bilinear"))
    vals[, coord_id := coords$coord_id[ID]]
    vals[, year := year_i]
    annual[[i]] <- vals[, .(coord_id, year, MAT_C, PPT_mm_yr)]
  }

  rbindlist(annual)[
    ,
    .(
      MAT_C = mean(MAT_C, na.rm = TRUE),
      PPT_mm_yr = mean(PPT_mm_yr, na.rm = TRUE),
      n_climate_years = sum(is.finite(MAT_C) & is.finite(PPT_mm_yr))
    ),
    by = coord_id
  ]
}

add_site_climate <- function(site_dt) {
  site_dt[, coord_id := .GRP, by = .(lon, lat)]
  climate <- extract_terraclimate_site_climate(site_dt, terraclimate_annual_dir, climate_years)
  out <- merge(site_dt, climate, by = "coord_id", all.x = TRUE)
  out[, climate_source := sprintf("TerraClimate annual rasters, %d-%d mean", min(climate_years), max(climate_years))]
  out
}

build_global_climate_background <- function(annual_dir, years, out_csv, sample_size = 65000L) {
  if (file.exists(out_csv)) {
    bg <- fread(out_csv)
    if (all(c("MAT_C", "PPT_cm_yr") %in% names(bg))) {
      return(bg[is.finite(MAT_C) & is.finite(PPT_cm_yr)])
    }
  }

  annual_paths <- file.path(annual_dir, sprintf("TerraClimate_MAT_CWD_VPD_PPT_005deg_%d.tif", years))
  missing <- annual_paths[!file.exists(annual_paths)]
  if (length(missing)) {
    stop("Missing TerraClimate annual rasters for climate-space background: ", paste(missing, collapse = ", "))
  }

  mat_sum <- NULL
  ppt_sum <- NULL
  n_years <- 0L
  for (i in seq_along(years)) {
    year_i <- years[i]
    cat(sprintf("[%02d/%02d] Adding global TerraClimate MAT/PPT for %d\n", i, length(years), year_i))
    r <- terra::rast(annual_paths[i])[[c("MAT", "PPT")]]
    if (is.null(mat_sum)) {
      mat_sum <- r[["MAT"]]
      ppt_sum <- r[["PPT"]]
    } else {
      mat_sum <- mat_sum + r[["MAT"]]
      ppt_sum <- ppt_sum + r[["PPT"]]
    }
    n_years <- n_years + 1L
  }

  st <- c(mat_sum / n_years, ppt_sum / n_years)
  names(st) <- c("MAT_C", "PPT_mm_yr")
  bg <- as.data.table(terra::spatSample(
    st,
    size = sample_size,
    method = "regular",
    na.rm = TRUE,
    as.df = TRUE
  ))
  bg <- bg[is.finite(MAT_C) & is.finite(PPT_mm_yr)]
  bg[, PPT_cm_yr := PPT_mm_yr / 10]
  bg[, climate_source := sprintf("TerraClimate global land sample, %d-%d mean", min(years), max(years))]
  fwrite(bg, out_csv)
  bg
}

# -----------------------------------------------------------------------------
# Load data
# -----------------------------------------------------------------------------
if (!file.exists(site_networks_path)) {
  stop("Missing clean site network table. Run Code/01_inputs/02_prepare_fluxnet_site_networks.R first.")
}
if (!file.exists(site_summary_path)) {
  stop("Missing site network summary. Run Code/01_inputs/02_prepare_fluxnet_site_networks.R first.")
}

sites <- fread(site_networks_path)
network_summary <- fread(site_summary_path)

sites <- sites[lat >= lat_min & lat <= lat_max]
sites <- unique(sites, by = c("network", "lon", "lat"))

site_files <- merge(
  site_files,
  network_summary[, .(network, n_sites)],
  by = "network",
  all.x = TRUE,
  sort = FALSE
)
site_files[, label := sprintf("%s (n = %d)", network, n_sites)]

colour_map <- setNames(site_files$colour, site_files$network)
label_map <- setNames(site_files$label, site_files$network)

sites[, network := factor(network, levels = plot_order)]
sites[, plot_rank := match(as.character(network), plot_order)]
sites <- sites[order(plot_rank)]
sites <- add_site_climate(sites)
sites[, PPT_cm_yr := PPT_mm_yr / 10]
sites[, network := factor(as.character(network), levels = plot_order)]
sites[, plot_rank := match(as.character(network), plot_order)]
sites <- sites[order(plot_rank)]

lat_summary <- lat_summary_sites(sites)
global_climate_bg <- build_global_climate_background(
  terraclimate_annual_dir,
  climate_years,
  out_global_climate
)

site_summary <- sites[
  ,
  .(
    plotted_unique_coordinates = .N,
    n_with_climate = sum(is.finite(MAT_C) & is.finite(PPT_cm_yr)),
    n_missing_climate = sum(!is.finite(MAT_C) | !is.finite(PPT_cm_yr)),
    mean_MAT_C = mean(MAT_C, na.rm = TRUE),
    mean_PPT_cm_yr = mean(PPT_cm_yr, na.rm = TRUE)
  ),
  by = network
][order(match(as.character(network), legend_order))]

fwrite(sites[, .(network, Site_ID, lon, lat, MAT_C, PPT_mm_yr, PPT_cm_yr, n_climate_years, climate_source)], out_site_climate)
fwrite(lat_summary, out_lat_summary)
fwrite(site_summary, out_qc)

# -----------------------------------------------------------------------------
# Themes
# -----------------------------------------------------------------------------
axis_title_size <- 9.3
axis_text_size <- 7.2
panel_label_size <- 4.15

theme_s1 <- theme_bw(base_family = pub_base_family, base_size = 8.8) +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(colour = "grey88", linewidth = 0.25),
    panel.border = element_rect(fill = NA, colour = "black", linewidth = 0.38),
    axis.title = element_text(face = "bold", size = axis_title_size, colour = "black"),
    axis.text = element_text(size = axis_text_size, colour = "black"),
    axis.ticks = element_line(colour = "black", linewidth = 0.25),
    plot.margin = margin(4, 5, 4, 5),
    legend.position = "bottom",
    legend.title = element_blank(),
    legend.text = element_text(size = 7.2, colour = "black"),
    legend.key.height = unit(3.6, "mm"),
    legend.key.width = unit(6.2, "mm")
  )

theme_map <- theme_minimal(base_family = pub_base_family, base_size = 8.6) +
  theme(
    panel.grid = element_blank(),
    panel.border = element_rect(fill = NA, colour = "black", linewidth = 0.38),
    axis.title = element_text(face = "bold", size = axis_title_size, colour = "black"),
    axis.text = element_text(colour = "black", size = axis_text_size),
    axis.ticks = element_line(colour = "black", linewidth = 0.25),
    legend.position = "none",
    legend.title = element_blank(),
    legend.text = element_text(size = 7.2),
    legend.key.height = unit(4, "mm"),
    legend.key.width = unit(7, "mm"),
    legend.key = element_blank(),
    legend.margin = margin(2, 3, 2, 3),
    plot.margin = margin(3, 5, 2, 5)
  )

# -----------------------------------------------------------------------------
# Panel (a): global site distribution
# -----------------------------------------------------------------------------
world <- ggplot2::map_data("world")
map_legend <- data.table(
  network = factor(legend_order, levels = plot_order),
  lon = -174,
  lat = c(-22, -30, -38),
  label = label_map[legend_order]
)

p_map <- ggplot() +
  geom_polygon(
    data = world,
    aes(long, lat, group = group),
    fill = "grey94",
    colour = "grey35",
    linewidth = 0.12
  ) +
  geom_point(
    data = sites,
    aes(lon, lat, colour = network),
    size = site_point_size,
    alpha = site_point_alpha,
    show.legend = FALSE
  ) +
  annotate(
    "rect",
    xmin = -177,
    xmax = -114,
    ymin = -44,
    ymax = -17,
    fill = grDevices::adjustcolor("white", alpha.f = 0.72),
    colour = NA
  ) +
  geom_point(
    data = map_legend,
    aes(lon, lat, colour = network),
    inherit.aes = FALSE,
    size = 0.95,
    alpha = 0.98,
    show.legend = FALSE
  ) +
  geom_text(
    data = map_legend,
    aes(lon + 6.5, lat, label = label),
    inherit.aes = FALSE,
    hjust = 0,
    vjust = 0.5,
    family = pub_base_family,
    fontface = "plain",
    size = 2.35,
    colour = "black",
    show.legend = FALSE
  ) +
  annotate(
    "text",
    x = -176,
    y = 86,
    label = "(a)",
    hjust = 0,
    vjust = 1,
    fontface = "bold",
    size = panel_label_size
  ) +
  scale_colour_manual(
    name = NULL,
    values = colour_map,
    breaks = legend_order,
    labels = label_map[legend_order]
  ) +
  scale_x_continuous(
    breaks = seq(-180, 180, 60),
    labels = fmt_deg,
    expand = expansion(mult = c(0, 0))
  ) +
  scale_y_continuous(
    breaks = c(-60, -30, 0, 30, 60, 90),
    labels = fmt_deg,
    expand = expansion(mult = c(0, 0))
  ) +
  coord_quickmap(xlim = c(-180, 180), ylim = c(lat_min, lat_max), expand = FALSE) +
  labs(x = "Longitude", y = "Latitude") +
  theme_map

# -----------------------------------------------------------------------------
# Panel (b): TerraClimate temperature-precipitation climate space
# -----------------------------------------------------------------------------
climate_sites <- sites[is.finite(MAT_C) & is.finite(PPT_cm_yr)]
if (!nrow(climate_sites)) {
  stop("No finite site MAT/PPT values were available for the climate-space panel.")
}

mat_limits <- range(c(climate_sites$MAT_C, global_climate_bg$MAT_C), na.rm = TRUE)
mat_limits <- c(floor(mat_limits[1] / 5) * 5, ceiling(mat_limits[2] / 5) * 5)
ppt_upper <- ceiling(max(climate_sites$PPT_cm_yr, global_climate_bg$PPT_cm_yr, na.rm = TRUE) / 50) * 50

p_climate <- ggplot() +
  geom_point(
    data = global_climate_bg,
    aes(MAT_C, PPT_cm_yr),
    colour = "grey72",
    size = 0.18,
    alpha = 0.28,
    show.legend = FALSE
  ) +
  geom_point(
    data = climate_sites,
    aes(MAT_C, PPT_cm_yr, colour = network),
    size = site_point_size,
    alpha = site_point_alpha,
    show.legend = FALSE
  ) +
  annotate(
    "text",
    x = mat_limits[1] + diff(mat_limits) * 0.015,
    y = ppt_upper * 0.98,
    label = "(b)",
    hjust = 0,
    vjust = 1,
    fontface = "bold",
    size = panel_label_size
  ) +
  scale_colour_manual(
    name = NULL,
    values = colour_map,
    breaks = legend_order,
    labels = label_map[legend_order]
  ) +
  scale_x_continuous(
    limits = mat_limits,
    breaks = pretty(mat_limits, n = 6),
    expand = expansion(mult = c(0.02, 0.02))
  ) +
  scale_y_continuous(
    limits = c(0, ppt_upper),
    breaks = pretty(c(0, ppt_upper), n = 6),
    expand = expansion(mult = c(0, 0.02))
  ) +
  labs(
    x = "Mean annual temperature (\u00B0C)",
    y = "Annual precipitation (cm/yr)"
  ) +
  theme_s1

# -----------------------------------------------------------------------------
# Panel (c): latitudinal site-count distribution
# -----------------------------------------------------------------------------
lat_x_limits <- c(0, max(lat_summary$site_count, na.rm = TRUE) * 1.06)

p_lat <- ggplot(lat_summary, aes(site_count, lat_band, colour = network, group = network)) +
  geom_hline(yintercept = 0, colour = "grey72", linewidth = 0.28) +
  geom_path(linewidth = 0.76, alpha = 0.96, show.legend = FALSE) +
  geom_point(size = 0.68, alpha = 0.96, show.legend = FALSE) +
  annotate(
    "text",
    x = lat_x_limits[1] + diff(lat_x_limits) * 0.035,
    y = lat_max - 3,
    label = "(c)",
    hjust = 0,
    vjust = 1,
    fontface = "bold",
    size = panel_label_size
  ) +
  scale_colour_manual(
    name = NULL,
    values = colour_map,
    breaks = legend_order,
    labels = label_map[legend_order]
  ) +
  scale_x_continuous(
    limits = lat_x_limits,
    breaks = pretty(lat_x_limits, n = 4),
    expand = expansion(mult = c(0, 0.02))
  ) +
  scale_y_continuous(
    limits = c(lat_min, lat_max),
    breaks = c(-60, -30, 0, 30, 60, 90),
    labels = fmt_deg
  ) +
  coord_cartesian(xlim = lat_x_limits, ylim = c(lat_min, lat_max)) +
  labs(x = "Number of sites", y = "Latitude") +
  theme_s1 +
  theme(axis.text.x = element_text(size = 6.4))

# -----------------------------------------------------------------------------
# Layout and export
# -----------------------------------------------------------------------------
bottom_row <- p_climate + p_lat +
  plot_layout(widths = c(0.68, 0.32))

fig1 <- p_map / bottom_row +
  plot_layout(heights = c(0.58, 0.42))

save_pub_tiff(out_tiff, fig1, width = 190, height = 165, units = "mm", dpi = 600)
save_pub_png(out_png, fig1, width = 190, height = 165, units = "mm", dpi = 300)
ggplot2::ggsave(out_pdf, fig1, width = 190, height = 165, units = "mm", device = grDevices::pdf)

cat("Saved Figure 1 TIFF:", out_tiff, "\n")
cat("Saved Figure 1 PNG:", out_png, "\n")
cat("Saved Figure 1 PDF:", out_pdf, "\n")
cat("Saved site climate table:", out_site_climate, "\n")
cat("Saved global TerraClimate background sample:", out_global_climate, "\n")
cat("Saved latitudinal distribution:", out_lat_summary, "\n")
cat("Saved QC summary:", out_qc, "\n")
print(site_files[, .(network, n_sites, label)])
print(site_summary)
