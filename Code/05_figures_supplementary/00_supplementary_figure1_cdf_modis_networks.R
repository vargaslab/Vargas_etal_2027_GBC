# Plot saved Figure S1 distributions and tests.
# Scientific calculations: Code/03_figure_data/02_prepare_marginal_gpp_et_cdfs.R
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
#   - Results/Figures_supplementary/Supplementary_Figure1_MODIS_network_CDFs_GPP_ET_curves.csv
#   - Results/Figures_supplementary/Supplementary_Figure1_MODIS_network_CDFs_KS_simulation_tests.csv
#   - Results/Figures_supplementary/Supplementary_Figure1_MODIS_network_CDFs_summary.csv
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
source("Code/00_config/00_project_paths_and_settings.R")
base_dir <- project_root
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

# Published derived values; simulations and matching are not repeated.
cdf_curves <- fread(out_curves)
ks_tests <- fread(out_tests)
summary_table <- fread(out_summary)
site_count_summary <- unique(summary_table[!is.na(network), .(network,input_site_rows,included_site_rows,excluded_site_rows)])

# -----------------------------------------------------------------------------
# Figure
# -----------------------------------------------------------------------------
legend_values <- c("MODIS" = "black", stats::setNames(network_info$colour, network_info$network_label))

plot_data <- copy(cdf_curves)
plot_data[, curve_label := factor(curve_label, levels = names(legend_values))]
plot_data[, network_label := factor(network_label, levels = network_info$network_label)]
plot_data[, variable := factor(variable, levels = variable_info$variable)]

variable_labs <- stats::setNames(variable_info$variable_label, variable_info$variable)

plot_ranges <- summary_table[, .(x_min=min(min,na.rm=TRUE),x_max=max(max,na.rm=TRUE)),by=variable]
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
