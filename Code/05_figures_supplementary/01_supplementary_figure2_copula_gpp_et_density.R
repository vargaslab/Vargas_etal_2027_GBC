# =============================================================================
# Supplementary Figure 2: MODIS/network copula density for GPP and ET
#
# Purpose:
#   Draw raw MODIS and site-network probability densities in the same GPP-ET
#   percentile-bin space used by Figure 2. The prepared RDS is produced by
#   Code/03_figure_data/00_prepare_figure2_copula_gpp_et_data.R.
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
supp_fig_dir <- file.path(base_dir, "Results", "Figures_supplementary")
dir.create(supp_fig_dir, recursive = TRUE, showWarnings = FALSE)

intermediate_path <- file.path(base_dir, "Results", "Intermediate", "Figure2_copula", "figure2_copula_prepared_data.rds")
out_tiff <- file.path(supp_fig_dir, "Supplementary_Figure2_MODIS_network_copula_GPP_ET_density.tiff")
out_png <- file.path(supp_fig_dir, "Supplementary_Figure2_MODIS_network_copula_GPP_ET_density.png")

if (!file.exists(intermediate_path)) {
  stop("Missing prepared copula data. Run Code/03_figure_data/00_prepare_figure2_copula_gpp_et_data.R first.")
}

prepared <- readRDS(intermediate_path)
plot_bins <- prepared$plot_bins
summary_table <- prepared$summary_table
tv_tests <- prepared$tv_tests
panel_info <- prepared$panel_info
n_plot_bins <- prepared$n_plot_bins

# Match p-value display to Figure 2 so the supplementary density panels and the
# main difference panels report the simulation tests in the same style.
format_p_value <- function(p) {
  if (!is.finite(p)) {
    return("p = NA")
  }
  if (p < 0.001) {
    return("p < 0.001")
  }
  paste0("p = ", sprintf("%.3f", p))
}

# -----------------------------------------------------------------------------
# Use a high percentile cap rather than the absolute maximum so a few dense bins
# do not wash out lower-density structure.
positive_density <- plot_bins[is.finite(copula_density) & copula_density > 0, copula_density]
fill_upper <- max(4, as.numeric(quantile(positive_density, 0.995, na.rm = TRUE)))

panel_label_positions <- panel_info[, .(
  panel_label = factor(panel_label, levels = panel_info$panel_label),
  panel,
  x = 0.03,
  y = 0.97
)]

summary_annotations <- merge(
  summary_table[, .(panel_id, panel_label, spearman_rho_copula)],
  tv_tests[, .(panel_id = network, TV, p_value)],
  by = "panel_id",
  all.x = TRUE,
  sort = FALSE
)
summary_annotations[
  ,
  annotation := fifelse(
    panel_id == "MODIS",
    paste0("rho = ", sprintf("%.2f", spearman_rho_copula)),
    paste0(
      "rho = ", sprintf("%.2f", spearman_rho_copula),
      "\nTV = ", sprintf("%.2f", TV),
      "\n", vapply(p_value, format_p_value, character(1))
    )
  )
]
summary_annotations[, `:=`(
  panel_label = factor(panel_label, levels = panel_info$panel_label),
  x = 0.97,
  y = 0.04
)]

# Compact four-panel theme with a log-scaled density legend.
theme_copula <- theme_classic(base_family = pub_base_family, base_size = 8.8) +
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
    legend.title = element_text(face = "bold", size = 7.8),
    legend.text = element_text(size = 6.8, color = "black"),
    panel.spacing = unit(5.5, "mm"),
    panel.spacing.x = unit(7.5, "mm"),
    panel.spacing.y = unit(5.5, "mm"),
    plot.margin = margin(5, 6, 5, 18)
  )

# Draw density tiles for MODIS plus each network; the diagonal and quartile
# lines provide the same visual reference frame as Figure 2.
copula_fig <- ggplot(
  plot_bins,
  aes(ET_pct_mid, GPP_pct_mid)
) +
  geom_tile(
    aes(fill = copula_density),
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
    colour = "grey55",
    linewidth = 0.25,
    linetype = "dotted"
  ) +
  geom_hline(
    yintercept = c(0.25, 0.75),
    colour = "grey55",
    linewidth = 0.25,
    linetype = "dotted"
  ) +
  geom_text(
    data = panel_label_positions,
    aes(x, y, label = panel),
    inherit.aes = FALSE,
    hjust = 0,
    vjust = 1,
    fontface = "bold",
    size = 3.5
  ) +
  geom_text(
    data = summary_annotations,
    aes(x, y, label = annotation),
    inherit.aes = FALSE,
    hjust = 1,
    vjust = 0,
    size = 2.35,
    lineheight = 0.95
  ) +
  facet_wrap(vars(panel_label), ncol = 2) +
  coord_equal(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) +
  scale_fill_gradientn(
    colours = c("#F7FBFF", "#C6DBEF", "#6BAED6", "#2171B5", "#08306B"),
    trans = "log10",
    limits = c(0.05, fill_upper),
    oob = scales::squish,
    na.value = "white",
    breaks = c(0.1, 0.25, 0.5, 1, 2, 4, 8, 16),
    labels = label_number(accuracy = 0.1, trim = TRUE),
    name = "Copula\ndensity"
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
  theme_copula

save_pub_tiff(out_tiff, copula_fig, width = 185, height = 160, units = "mm", dpi = 600)
save_pub_png(out_png, copula_fig, width = 185, height = 160, units = "mm", dpi = 300)

cat("Saved Supplementary Figure 2 copula density TIFF:", out_tiff, "\n")
cat("Saved Supplementary Figure 2 copula density PNG:", out_png, "\n")
