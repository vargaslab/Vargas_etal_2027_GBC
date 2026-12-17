# =============================================================================
# Compact summary of the class-specific Figure 2 comparisons
#
# Panel (a): observed 10 x 10-bin TV for all three site compilations.
# Panels (b)-(d): aligned class-conditional GPP/ET category heatmaps, using
# exact global-percentile quartile categories rather than midpoints of the
# original 10 x 10 bins. Existing statistics are reused without recalculation.
#
# The computational within-IGBP cache is independent of publication numbering.
# Requires the cache prepared by:
# Code/03_figure_data/03_prepare_within_igbp_copula.R
#
# Run from the project root:
# Rscript Code/05_figures_supplementary/02_supplementary_figure3_summary.R
# =============================================================================

graphics.off()
suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(scales)
  library(patchwork)
  library(grid)
  library(ragg)
})

source("Code/00_config/00_project_paths_and_settings.R")
base_dir <- project_root
source(file.path(base_dir, "Code", "00_config", "01_figure_export_helpers.R"))
cache_path <- zenodo_file("within_igbp_copula_prepared_data.rds")
if (!file.exists(cache_path)) stop("Prepare the class-specific copula data first.")
prepared <- readRDS(cache_path)
scores <- as.data.table(copy(prepared$summary))
regions <- as.data.table(copy(prepared$regions))
classes <- as.data.table(copy(prepared$classes))
networks <- prepared$networks
out_dir <- file.path(base_dir, "Results", "Figures_supplementary", "Supplementary_Figure3_summary")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
stem <- file.path(out_dir, "FigureS3_IGBP_summary")

stopifnot(nrow(scores) == 39L, nrow(regions) == 351L, nrow(classes) == 13L)
colours <- c(FLUXNET_2015 = "#009E73", FLUXNET_Shuttle = "#0072B2", FLUXNET_H = "#D55E00")
shapes <- c(FLUXNET_2015 = 16L, FLUXNET_Shuttle = 17L, FLUXNET_H = 15L)
offsets <- c(FLUXNET_2015 = 0.25, FLUXNET_Shuttle = 0, FLUXNET_H = -0.25)
classes[, row_y := .N - seq_len(.N) + 1L]
scores <- merge(scores, classes[, .(IGBP_code, row_y)], by = "IGBP_code")
scores[, network := factor(network, levels = networks)]
scores[, plot_y := row_y + unname(offsets[as.character(network)])]

group_levels <- c("Low", "Intermediate", "High")
short <- c(Low = "L", Intermediate = "I", High = "H")
category_lookup <- CJ(GPP_index = 1:3, ET_index = 1:3)
category_lookup[, `:=`(GPP_group = group_levels[GPP_index], ET_group = group_levels[ET_index], category_x = .I)]
category_lookup[, category_label := paste0(short[GPP_group], "/", short[ET_group])]
regions <- merge(regions, category_lookup[, .(GPP_group, ET_group, category_x, category_label)], by = c("GPP_group", "ET_group"))
regions <- merge(regions, classes[, .(IGBP_code, row_y)], by = "IGBP_code")
regions[, network := factor(network, levels = networks)]
regions[, plot_difference_pp := fifelse(n_sites > 0 & reference_probability > 0, delta_percentage_points, NA_real_)]

# Exact values are shown over the entire observed range; no endpoint saturation
# or nonlinear color transformation is applied to the summary heatmaps.
colour_limit <- max(10, 10 * ceiling(max(abs(regions$plot_difference_pp), na.rm = TRUE) / 10))
colour_breaks <- c(-colour_limit, -colour_limit / 2, 0, colour_limit / 2, colour_limit)
rows <- classes[, .(row_y)]
row_boundaries <- data.table(y = seq(0.5, 13.5, by = 1))
common_theme <- theme_classic(base_family = pub_base_family, base_size = 8.5) +
  theme(
    panel.grid = element_blank(), panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.35),
    axis.line = element_blank(), axis.title = element_text(face = "bold", size = 8),
    axis.text = element_text(colour = "black", size = 7),
    axis.ticks = element_line(colour = "black", linewidth = 0.25),
    plot.title = element_text(face = "bold", colour = "black", size = 9, margin = margin(b = 5)),
    plot.margin = margin(4, 4, 4, 4),
    legend.title = element_text(face = "bold", size = 7.5),
    legend.text = element_text(size = 7), legend.box.spacing = unit(2, "mm"),
    legend.key.width = unit(4, "mm"), legend.key.height = unit(3.5, "mm")
  )

p_tv <- ggplot(scores, aes(TV, plot_y)) +
  geom_hline(data = row_boundaries, aes(yintercept = y), inherit.aes = FALSE,
    colour = "grey89", linewidth = 0.25) +
  geom_point(data = scores[is.finite(TV)], aes(colour = network, shape = network),
    size = 1.85, stroke = 0.4) +
  scale_colour_manual(values = colours, breaks = networks, name = "Site compilation") +
  scale_shape_manual(values = shapes, breaks = networks, name = "Site compilation") +
  scale_x_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.25),
    labels = c("0", "0.25", "0.50", "0.75", "1"), expand = expansion(mult = c(0.015, 0.025))) +
  scale_y_continuous(limits = c(0.5, 13.5), breaks = classes$row_y,
    labels = classes$IGBP_abbrev, expand = c(0, 0)) +
  guides(colour = guide_legend(nrow = 1, title.position = "top", title.hjust = 0),
         shape = guide_legend(nrow = 1, title.position = "top", title.hjust = 0)) +
  labs(title = "(a) Distributional difference", x = "TV (10 x 10 bins)", y = "IGBP class") +
  common_theme

p_heat <- ggplot(regions, aes(category_x, row_y)) +
  geom_tile(aes(fill = plot_difference_pp), width = 1, height = 1, colour = "white", linewidth = 0.16) +
  geom_vline(xintercept = c(3.5, 6.5), colour = "grey65", linewidth = 0.3) +
  scale_x_continuous(limits = c(0.5, 9.5), breaks = category_lookup$category_x,
    labels = category_lookup$category_label, expand = c(0, 0)) +
  scale_y_continuous(limits = c(0.5, 13.5), breaks = classes$row_y, labels = NULL, expand = c(0, 0)) +
  scale_fill_gradient2(low = "#A6611A", mid = "#F7F7F7", high = "#018571", midpoint = 0,
    limits = c(-colour_limit, colour_limit), breaks = colour_breaks,
    labels = label_number(accuracy = 1), na.value = "#E0E0E0",
    name = "Site compilation - class reference (percentage points)",
    guide = guide_colorbar(display = "rectangles", nbin = 256, direction = "horizontal",
      barwidth = unit(55, "mm"), barheight = unit(3.5, "mm"), title.position = "top", title.hjust = 0)) +
  labs(x = "GPP / ET category", y = NULL) +
  common_theme +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, size = 6.8),
    axis.ticks.y = element_blank())

heat_panels <- lapply(seq_along(networks), function(i) {
  compilation <- networks[i]
  (p_heat + regions[network == compilation]) +
    labs(title = paste0("(", letters[i + 1L], ") Location of functional gaps\n", compilation))
})

figure <- wrap_plots(c(list(p_tv), heat_panels), nrow = 1) +
  plot_layout(widths = c(1.1, rep(3.25 / 3, 3)), guides = "collect") +
  plot_annotation(theme = theme(plot.margin = margin(7, 6, 6, 6))) &
  theme(legend.position = "bottom", legend.box = "horizontal", legend.box.just = "left")

width_mm <- 230
height_mm <- 145
save_pub_png(paste0(stem, ".png"), figure, width = width_mm, height = height_mm, units = "mm", dpi = 300)
ggsave(paste0(stem, ".tiff"), figure, width = width_mm, height = height_mm, units = "mm", dpi = 600,
       device = ragg::agg_tiff, compression = "lzw", bg = "white")
if (Sys.info()[["sysname"]] == "Darwin") {
  grDevices::quartz(type = "pdf", file = paste0(stem, ".pdf"), width = width_mm / 25.4,
    height = height_mm / 25.4, family = pub_base_family, bg = "white")
} else {
  grDevices::pdf(paste0(stem, ".pdf"), width = width_mm / 25.4, height = height_mm / 25.4,
    family = "Helvetica", useDingbats = FALSE)
}
print(figure)
grDevices::dev.off()

# A 13-row table keeps q and n available without crowding either plotted panel.
wide <- copy(classes[, .(IGBP_code, IGBP_abbrev, IGBP_class)])
network_suffix <- c(FLUXNET_2015 = "2015", FLUXNET_Shuttle = "2026", FLUXNET_H = "historical")
for (compilation in networks) {
  d <- scores[network == compilation, .(IGBP_code, TV, q_value_BH, n_sites)]
  setnames(d, c("TV", "q_value_BH", "n_sites"),
    paste0(c("TV_", "q_", "n_"), network_suffix[[compilation]]))
  wide <- merge(wide, d, by = "IGBP_code", all.x = TRUE, sort = FALSE)
}
setorder(wide, IGBP_code)
fwrite(wide, file.path(out_dir, "FigureS3_TV_q_n_companion_table.csv"))
fwrite(scores[, .(IGBP_code, IGBP_abbrev, IGBP_class, network, n_sites, n_unique_cells, TV, p_value, q_value_BH, row_y, plot_y)],
       file.path(out_dir, "FigureS3_TV_plot_data.csv"))
fwrite(regions, file.path(out_dir, "FigureS3_functional_heatmap_data.csv"))
fwrite(category_lookup, file.path(out_dir, "FigureS3_category_definitions.csv"))

format_q <- function(x) if (!is.finite(x)) "NA" else if (x < 0.001) "<0.001" else sprintf("%.3f", x)
cell_text <- function(code, compilation) {
  s <- scores[IGBP_code == code & network == compilation]
  if (!s$n_sites) return("NA (NA; n=0)")
  sprintf("%.3f (%s; n=%d)", s$TV, format_q(s$q_value_BH), s$n_sites)
}
lines <- c("Within-class TV (BH-adjusted q; number of sites)", "", sprintf("%-5s %-26s %-26s %-26s", "IGBP", "2015", "2026", "Historical inventory"))
for (code in classes$IGBP_code) {
  lines <- c(lines, sprintf("%-5s %-26s %-26s %-26s", classes[IGBP_code == code, IGBP_abbrev],
    cell_text(code, networks[1]), cell_text(code, networks[2]), cell_text(code, networks[3])))
}
writeLines(lines, file.path(out_dir, "FigureS3_TV_q_n_companion_table.txt"))

caption <- paste(
  "Figure S3. Summary of GPP-ET representation within land-cover classes across the three site compilations.",
  "(a) Total variation distance (TV) between each compilation and the area-weighted MODIS-derived reference distribution of the same IGBP class, calculated from the original 10 x 10 global-percentile bins. Larger values indicate greater distributional dissimilarity; colors and symbols identify the compilations, with small vertical offsets for readability.",
  "(b-d) Differences between site and reference probabilities within nine broad functional categories for FLUXNET_2015 (b), FLUXNET_Shuttle (c), and FLUXNET_H (d), using a shared, symmetric color scale. Columns identify GPP/ET combinations, with low (L; <=25th), intermediate (I; >25th and <75th), and high (H; >=75th) categories defined by the same global area-weighted percentiles as Figure 2.",
  "Reference probabilities are weighted by grid-cell area, and site probabilities are calculated from matched site locations. Both are normalized separately within each IGBP class. Brown indicates underrepresentation and teal overrepresentation. Gray denotes no reference area for that class-category combination or an undefined conditional site distribution for a compilation lacking sites in that class.",
  "TV depends on sample size; class-specific site counts and BH-adjusted conditional simulation p-values are provided in the companion table. Land-cover labels refer to the matched reference-grid cells. The historical inventory describes potential coverage. Detailed class-specific maps retain the finer distributional information not shown by these broad categories.", sep = " ")
writeLines(c(caption, "", "Methods addition", paste(
  "We summarized class-specific differences in GPP-ET functional space using TV calculated on the 10 x 10 global-percentile grid used in Figure 2.",
  "To identify the functional conditions contributing to these differences, we also grouped the original GPP and ET percentiles into low, intermediate, and high categories at the global 25th and 75th percentile boundaries and compared the resulting nine joint categories within each IGBP class.",
  "These broader categories were calculated from the original grid-cell and site percentiles; they were not approximated from the midpoints of the 10 x 10 bins.",
  "The existing class-specific TV statistics, site counts, and adjusted simulation p-values were retained without recalculation.", sep = " ")),
  file.path(out_dir, "FigureS3_summary_caption_and_methods.txt"))

normalization <- regions[, .(reference_sum = sum(reference_probability),
  site_sum = if (unique(n_sites) > 0) sum(site_probability) else NA_real_), by = .(IGBP_code, network)]
stopifnot(max(abs(normalization$reference_sum - 1)) < 1e-10,
  max(abs(normalization$site_sum - 1), na.rm = TRUE) < 1e-10,
  !anyDuplicated(regions[, .(IGBP_code, network, category_x)]),
  !anyDuplicated(scores[, .(IGBP_code, network)]),
  all(is.na(regions[n_sites == 0, plot_difference_pp])),
  all(is.na(regions[reference_probability == 0, plot_difference_pp])),
  max(abs(regions$plot_difference_pp), na.rm = TRUE) <= colour_limit)
fwrite(normalization, file.path(out_dir, "FigureS3_summary_probability_checks.csv"))
fwrite(data.table(input = cache_path, md5 = unname(tools::md5sum(cache_path))), file.path(out_dir, "FigureS3_summary_source_fingerprint.csv"))
fwrite(data.table(colour_limit_pp = colour_limit,
  minimum_difference_pp = min(regions$plot_difference_pp, na.rm = TRUE),
  maximum_difference_pp = max(regions$plot_difference_pp, na.rm = TRUE),
  n_values_clipped = sum(abs(regions$plot_difference_pp) > colour_limit, na.rm = TRUE)),
  file.path(out_dir, "FigureS3_summary_colour_scale.csv"))
capture.output(sessionInfo(), file = file.path(out_dir, "FigureS3_summary_sessionInfo.txt"))
message("Saved the one-page summary, 13-row companion table, exact plot data, and caption to ", out_dir)
