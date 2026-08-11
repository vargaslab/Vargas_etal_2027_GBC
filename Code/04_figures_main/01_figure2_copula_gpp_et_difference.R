# =============================================================================
# Figure 2: network minus MODIS probability in GPP-ET copula space
#
# Purpose:
#   Draw the main Figure 2 panels from the prepared copula RDS created by
#   Code/03_figure_data/00_prepare_figure2_copula_gpp_et_data.R. The data preparation script
#   handles nearest-site matching, percentile-bin probabilities, and simulation
#   tests; this script only handles publication formatting.
# =============================================================================

graphics.off()

suppressPackageStartupMessages({
  library(data.table)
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
fig_dir <- file.path(base_dir, "Results", "Figures_main")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

intermediate_path <- file.path(base_dir, "Results", "Intermediate", "Figure2_copula", "figure2_copula_prepared_data.rds")
out_diff_tiff <- file.path(fig_dir, "Figure2_MODIS_network_copula_GPP_ET_difference.tiff")
out_diff_png <- file.path(fig_dir, "Figure2_MODIS_network_copula_GPP_ET_difference.png")

if (!file.exists(intermediate_path)) {
  stop("Missing prepared copula data. Run Code/03_figure_data/00_prepare_figure2_copula_gpp_et_data.R first.")
}

prepared <- readRDS(intermediate_path)
diff_bins <- prepared$diff_bins
tv_tests <- prepared$tv_tests
network_info <- prepared$network_info
n_plot_bins <- prepared$n_plot_bins

# Keep p-value formatting centralized so panel annotations are consistent with
# the simulation tables.
format_p_value <- function(p) {
  if (!is.finite(p)) {
    return("p = NA")
  }
  if (p < 0.001) {
    return("p < 0.001")
  }
  paste0("p = ", sprintf("%.3f", p))
}

diff_panel_info <- network_info[, .(
  panel_id = network,
  panel_label = network_label
)]
diff_panel_info[, panel := paste0("(", letters[seq_len(.N)], ")")]

# The difference scale is symmetric around zero so over- and
# under-representation use comparable color intensity.
diff_abs <- abs(diff_bins[is.finite(delta_percentage_points), delta_percentage_points])
diff_limit <- max(2, ceiling(max(diff_abs, na.rm = TRUE) * 2) / 2)
diff_breaks <- pretty(c(-diff_limit, diff_limit), n = 5)
diff_breaks <- diff_breaks[diff_breaks >= -diff_limit & diff_breaks <= diff_limit]

diff_panel_label_positions <- diff_panel_info[, .(
  panel_label = factor(panel_label, levels = network_info$network_label),
  panel,
  x = 0.03,
  y = 0.97
)]

diff_annotations <- merge(
  diff_panel_info,
  tv_tests[, .(panel_id = network, TV, p_value)],
  by = "panel_id",
  all.x = TRUE,
  sort = FALSE
)
diff_annotations[
  ,
  annotation := paste0(
    "TV = ", sprintf("%.2f", TV),
    "\n", vapply(p_value, format_p_value, character(1))
  )
]
diff_annotations[, `:=`(
  panel_label = factor(panel_label, levels = network_info$network_label),
  x = 0.97,
  y = 0.04
)]

# Shared theme keeps all copula panels visually comparable and compact enough
# for a single-row PNAS-style figure.
diff_theme <- theme_classic(base_family = pub_base_family, base_size = 8.8) +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major = element_blank(),
    panel.border = element_rect(fill = NA, colour = "black", linewidth = 0.35),
    axis.line = element_blank(),
    axis.title = element_text(face = "bold", size = 8.3),
    axis.text = element_text(color = "black", size = 6.8),
    axis.ticks = element_line(colour = "black", linewidth = 0.25),
    strip.background = element_blank(),
    strip.text = element_text(face = "bold", size = 8.1, color = "black"),
    legend.position = "right",
    legend.title = element_text(face = "bold", size = 7.6),
    legend.text = element_text(size = 6.8, color = "black"),
    panel.spacing.x = unit(5.5, "mm"),
    plot.margin = margin(5, 6, 5, 14)
  )

# Draw each network as a tile map in global MODIS percentile space. Dashed and
# dotted guides mark the 1:1 line and quartile boundaries.
diff_fig <- ggplot(
  diff_bins,
  aes(ET_pct_mid, GPP_pct_mid)
) +
  geom_tile(
    aes(fill = delta_percentage_points),
    width = 1 / n_plot_bins,
    height = 1 / n_plot_bins
  ) +
  geom_abline(
    slope = 1,
    intercept = 0,
    colour = "grey25",
    linewidth = 0.35,
    linetype = "dashed"
  ) +
  geom_vline(
    xintercept = c(0.25, 0.75),
    colour = "grey45",
    linewidth = 0.25,
    linetype = "dotted"
  ) +
  geom_hline(
    yintercept = c(0.25, 0.75),
    colour = "grey45",
    linewidth = 0.25,
    linetype = "dotted"
  ) +
  geom_text(
    data = diff_panel_label_positions,
    aes(x, y, label = panel),
    inherit.aes = FALSE,
    hjust = 0,
    vjust = 1,
    fontface = "bold",
    size = 3.5
  ) +
  geom_text(
    data = diff_annotations,
    aes(x, y, label = annotation),
    inherit.aes = FALSE,
    hjust = 1,
    vjust = 0,
    size = 2.35,
    lineheight = 0.95
  ) +
  facet_wrap(vars(panel_label), ncol = 3) +
  coord_equal(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) +
  scale_fill_gradient2(
    low = "#A6611A",
    mid = "#F7F7F7",
    high = "#018571",
    midpoint = 0,
    limits = c(-diff_limit, diff_limit),
    oob = scales::squish,
    breaks = diff_breaks,
    labels = label_number(accuracy = 0.1, trim = TRUE),
    name = expression(atop(paste("Site compilation - ", MODIS[RI]),
                           atop("probability difference", "(percentage points)")))
  ) +
  scale_x_continuous(
    breaks = seq(0, 1, by = 0.25),
    labels = c("0", "25", "50", "75", "100")
  ) +
  scale_y_continuous(
    breaks = seq(0, 1, by = 0.25),
    labels = c("0", "25", "50", "75", "100")
  ) +
  labs(
    x = expression(MODIS[RI]~ET~percentile~"(%)"),
    y = expression(MODIS[RI]~GPP~percentile~"(%)")
  ) +
  diff_theme

save_pub_tiff(out_diff_tiff, diff_fig, width = 190, height = 62, units = "mm", dpi = 600)
save_pub_png(out_diff_png, diff_fig, width = 190, height = 62, units = "mm", dpi = 300)

cat("Saved Figure 2 copula difference figure:", out_diff_tiff, "\n")
cat("Saved Figure 2 PNG:", out_diff_png, "\n")
