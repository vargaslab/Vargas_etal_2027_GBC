# =============================================================================
# Supplementary Figure 5: IGBP land-cover class representation gap component space
#
# Purpose:
#   Show how the land-cover class representation gap score is built from its
#   main
#   components for each FLUXNET network:
#     - x-axis: nearest-site isolation in Mahalanobis GPP-ET space,
#     - y-axis: mean CGS,
#     - point size: representation gap score.
#
#   This is a diagnostic companion to the ranked land-cover class
#   representation-gap figure.
# =============================================================================

graphics.off()

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(ggrepel)
  library(scales)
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
table_dir <- file.path(base_dir, "Results", "Tables", "IGBP")
fig_dir <- file.path(base_dir, "Results", "Figures_supplementary")

dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

rgs_table <- file.path(table_dir, "IGBP_representation_gap_by_network.csv")

out_tiff <- file.path(fig_dir, "Supplementary_Figure5_IGBP_representation_gap_components.tiff")
out_png <- file.path(fig_dir, "Supplementary_Figure5_IGBP_representation_gap_components.png")
out_plot_data <- file.path(fig_dir, "Supplementary_Figure5_IGBP_representation_gap_components_data.csv")

# -----------------------------------------------------------------------------
# Settings
# -----------------------------------------------------------------------------
network_order <- c("FLUXNET_2015", "FLUXNET_Shuttle", "FLUXNET_H")
panel_labels <- c(
  FLUXNET_2015 = "(a) FLUXNET_2015",
  FLUXNET_Shuttle = "(b) FLUXNET_Shuttle",
  FLUXNET_H = "(c) FLUXNET_H"
)
network_cols <- c(
  FLUXNET_2015 = "#009E73",
  FLUXNET_Shuttle = "#0072B2",
  FLUXNET_H = "#D55E00"
)

igbp_abbrev <- data.table(
  IGBP_code = c(1L, 2L, 3L, 4L, 5L, 6L, 7L, 8L, 9L, 10L, 11L, 12L, 14L),
  IGBP_abbrev = c("ENF", "EBF", "DNF", "DBF", "MF", "CSH", "OSH", "WSA", "SAV", "GRA", "WET", "CRO", "CNV")
)

# -----------------------------------------------------------------------------
# Load and prepare data
# -----------------------------------------------------------------------------
if (!file.exists(rgs_table)) {
  stop("Missing RGS table. Run Code/02_core_metrics/02_summarize_igbp_representation_gap.R first: ", rgs_table)
}

plot_dt <- merge(fread(rgs_table), igbp_abbrev, by = "IGBP_code", all.x = TRUE, sort = FALSE)
if (anyNA(plot_dt$IGBP_abbrev)) {
  stop("Missing IGBP abbreviation for one or more retained classes.")
}

plot_dt <- plot_dt[
  network %in% network_order &
    is.finite(isolation_nearest_site) &
    is.finite(mean_CGS) &
    is.finite(RGS)
]

plot_dt[, network := factor(network, levels = network_order, labels = panel_labels[network_order])]
plot_dt[, network_colour := network_cols[as.character(factor(network, levels = panel_labels[network_order], labels = network_order))]]
plot_dt[, RGS_rank := frank(-RGS, ties.method = "min"), by = network]
plot_dt[, top5_RGS := RGS_rank <= 5]

reference_dt <- plot_dt[
  ,
  .(
    median_isolation = median(isolation_nearest_site, na.rm = TRUE),
    median_mean_CGS = median(mean_CGS, na.rm = TRUE)
  ),
  by = network
]

fwrite(plot_dt, out_plot_data)

xlim <- range(plot_dt$isolation_nearest_site, na.rm = TRUE)
ylim <- range(plot_dt$mean_CGS, na.rm = TRUE)
xpad <- diff(xlim) * 0.10
ypad <- diff(ylim) * 0.10
xlim <- c(max(0, xlim[1] - xpad), xlim[2] + xpad)
ylim <- c(max(0, ylim[1] - ypad), ylim[2] + ypad)

# -----------------------------------------------------------------------------
# Plot
# -----------------------------------------------------------------------------
theme_components <- theme_classic(base_family = pub_base_family, base_size = 8.4) +
  theme(
    strip.background = element_blank(),
    strip.text = element_text(face = "bold", size = 8.5, hjust = 0),
    axis.title = element_text(face = "bold", size = 8.1),
    axis.text = element_text(color = "black", size = 7.1),
    axis.ticks = element_line(colour = "black", linewidth = 0.25),
    axis.line = element_blank(),
    panel.border = element_rect(fill = NA, colour = "black", linewidth = 0.38),
    panel.grid.major = element_line(colour = "grey92", linewidth = 0.18),
    panel.spacing.y = unit(10, "pt"),
    legend.position = "right",
    legend.title = element_text(face = "bold", size = 7.6),
    legend.text = element_text(size = 6.8),
    legend.key.height = unit(10, "pt"),
    legend.key.width = unit(10, "pt"),
    plot.margin = margin(5, 5, 5, 5)
  )

fig <- ggplot(plot_dt, aes(isolation_nearest_site, mean_CGS)) +
  geom_vline(
    data = reference_dt,
    aes(xintercept = median_isolation),
    linewidth = 0.28,
    linetype = "dashed",
    colour = "grey62"
  ) +
  geom_hline(
    data = reference_dt,
    aes(yintercept = median_mean_CGS),
    linewidth = 0.28,
    linetype = "dashed",
    colour = "grey62"
  ) +
  geom_point(
    data = plot_dt[top5_RGS == FALSE],
    aes(size = RGS),
    shape = 21,
    colour = "black",
    fill = "grey78",
    stroke = 0.30,
    alpha = 0.92
  ) +
  geom_point(
    data = plot_dt[top5_RGS == TRUE],
    aes(size = RGS),
    shape = 21,
    colour = "black",
    fill = "#F2C14E",
    stroke = 0.85,
    alpha = 0.92
  ) +
  ggrepel::geom_text_repel(
    aes(label = IGBP_abbrev),
    size = 2.15,
    colour = "black",
    min.segment.length = 0,
    segment.size = 0.15,
    segment.colour = "grey60",
    box.padding = 0.20,
    point.padding = 0.14,
    max.overlaps = Inf,
    seed = 123
  ) +
  facet_wrap(vars(network), ncol = 1) +
  scale_x_continuous(
    limits = xlim,
    breaks = pretty_breaks(n = 4),
    labels = label_number(accuracy = 0.01),
    expand = expansion(mult = c(0, 0))
  ) +
  scale_y_continuous(
    limits = ylim,
    breaks = pretty_breaks(n = 4),
    labels = label_number(accuracy = 0.1),
    expand = expansion(mult = c(0, 0))
  ) +
  scale_size_continuous(
    name = "RGS",
    limits = c(0, 1),
    range = c(1.8, 6.2),
    breaks = c(0, 0.25, 0.50, 0.75, 1.00),
    labels = label_number(accuracy = 0.01)
  ) +
  guides(
    size = guide_legend(order = 1, override.aes = list(fill = "white", colour = "black", alpha = 1))
  ) +
  labs(
    x = "Nearest-site isolation in Mahalanobis GPP-ET space",
    y = "Mean CGS"
  ) +
  theme_components

save_pub_tiff(out_tiff, fig, width = 175, height = 205, units = "mm", dpi = 600)
save_pub_png(out_png, fig, width = 175, height = 205, units = "mm", dpi = 300)

cat("Saved Supplementary Figure 5 LCC component-space TIFF:", out_tiff, "\n")
cat("Saved Supplementary Figure 5 LCC component-space PNG:", out_png, "\n")
cat("Saved Supplementary Figure 5 plotting data:", out_plot_data, "\n")
print(plot_dt[
  order(network, -RGS),
  .(network, IGBP_abbrev, IGBP_class, isolation_nearest_site, mean_CGS, RGS, RGS_rank, top5_RGS)
])
