# =============================================================================
# Supplementary Figure 6: IGBP land-cover class representation gap score
# relative to FLUXNET_Shuttle
#
# Purpose:
#   Plot the primary land-cover class representation result:
#     1) absolute FLUXNET_Shuttle RGS by IGBP class,
#     2) change in RGS for FLUXNET_2015 relative to FLUXNET_Shuttle,
#     3) change in RGS for FLUXNET_H relative to FLUXNET_Shuttle.
#
# Positive change means higher RGS than FLUXNET_Shuttle.
# Negative change means lower RGS than FLUXNET_Shuttle.
# =============================================================================

graphics.off()

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(patchwork)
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
delta_table <- file.path(table_dir, "IGBP_representation_gap_vs_Shuttle.csv")

out_tiff <- file.path(fig_dir, "Supplementary_Figure6_IGBP_representation_gap.tiff")
out_png <- file.path(fig_dir, "Supplementary_Figure6_IGBP_representation_gap.png")
out_plot_data <- file.path(fig_dir, "Supplementary_Figure6_IGBP_representation_gap_data.csv")

# -----------------------------------------------------------------------------
# Settings
# -----------------------------------------------------------------------------
baseline_network <- "FLUXNET_Shuttle"
comparison_networks <- c("FLUXNET_2015", "FLUXNET_H")

network_labels <- c(
  FLUXNET_2015 = "FLUXNET_2015 - Shuttle",
  FLUXNET_H = "FLUXNET_H - Shuttle"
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

fmt_RGS <- label_number(accuracy = 0.01)
fmt_delta <- label_number(accuracy = 0.01, style_negative = "minus")

# -----------------------------------------------------------------------------
# Load and prepare data
# -----------------------------------------------------------------------------
if (!file.exists(rgs_table)) {
  stop("Missing RGS table. Run Code/02_core_metrics/02_summarize_igbp_representation_gap.R first: ", rgs_table)
}
if (!file.exists(delta_table)) {
  stop("Missing Shuttle-relative table. Run Code/02_core_metrics/02_summarize_igbp_representation_gap.R first: ", delta_table)
}

rgs_dt <- merge(fread(rgs_table), igbp_abbrev, by = "IGBP_code", all.x = TRUE, sort = FALSE)
delta_dt <- merge(fread(delta_table), igbp_abbrev, by = "IGBP_code", all.x = TRUE, sort = FALSE)

if (anyNA(rgs_dt$IGBP_abbrev) || anyNA(delta_dt$IGBP_abbrev)) {
  stop("Missing IGBP abbreviation for one or more retained classes.")
}

shuttle_dt <- rgs_dt[network == baseline_network]
if (!nrow(shuttle_dt)) {
  stop("No rows found for baseline network: ", baseline_network)
}

class_order_dt <- shuttle_dt[order(-RGS), .(IGBP_code, IGBP_class)]
class_order_dt <- merge(class_order_dt, igbp_abbrev, by = "IGBP_code", all.x = TRUE, sort = FALSE)
class_label_levels <- rev(class_order_dt$IGBP_abbrev)

shuttle_plot <- shuttle_dt[
  ,
  .(
    panel = "(a) FLUXNET_Shuttle",
    network,
    IGBP_code,
    IGBP_abbrev,
    IGBP_class,
    IGBP_label = IGBP_abbrev,
    value = RGS,
    metric = "RGS",
    change_class = "baseline",
    mean_CGS,
    isolation_nearest_site,
    rank_RGS_within_network
  )
]

delta_plot <- delta_dt[
  network %in% comparison_networks,
  .(
    panel = paste0(fifelse(network == "FLUXNET_2015", "(b) ", "(c) "), network_labels[network]),
    network,
    IGBP_code,
    IGBP_abbrev,
    IGBP_class,
    IGBP_label = IGBP_abbrev,
    value = delta_RGS_vs_Shuttle,
    metric = "delta_RGS_vs_Shuttle",
    change_class = RGS_change_vs_Shuttle,
    mean_CGS,
    isolation_nearest_site,
    rank_RGS_within_network
  )
]

shuttle_plot[, IGBP_label := factor(IGBP_label, levels = class_label_levels)]
delta_plot[, IGBP_label := factor(IGBP_label, levels = class_label_levels)]

plot_data <- rbindlist(list(shuttle_plot, delta_plot), use.names = TRUE)

fwrite(plot_data, out_plot_data)

delta_lim <- max(abs(delta_plot$value), na.rm = TRUE)
delta_lim <- if (is.finite(delta_lim) && delta_lim > 0) delta_lim * 1.1 else 0.1
delta_breaks <- pretty_breaks(n = 5)(c(-delta_lim, delta_lim))

RGS_lim <- c(0, max(1, max(shuttle_plot$value, na.rm = TRUE) * 1.08))

# -----------------------------------------------------------------------------
# Plot
# -----------------------------------------------------------------------------
theme_RGS <- theme_classic(base_family = pub_base_family, base_size = 8.6) +
  theme(
    axis.title = element_text(size = 8.1),
    axis.text = element_text(color = "black", size = 7.1),
    axis.ticks = element_line(colour = "black", linewidth = 0.25),
    axis.line = element_line(colour = "black", linewidth = 0.3),
    panel.grid.major.y = element_line(colour = "grey90", linewidth = 0.22),
    plot.title = element_text(face = "bold", size = 8.7, margin = margin(b = 4), hjust = 0),
    plot.margin = margin(4, 6, 4, 4),
    legend.position = "none"
  )

p_shuttle <- ggplot(shuttle_plot, aes(x = value, y = IGBP_label)) +
  geom_segment(aes(x = 0, xend = value, yend = IGBP_label), linewidth = 0.75, colour = network_cols[[baseline_network]]) +
  geom_point(size = 2.15, colour = network_cols[[baseline_network]]) +
  scale_y_discrete(drop = FALSE) +
  scale_x_continuous(
    limits = RGS_lim,
    breaks = pretty_breaks(n = 5),
    labels = fmt_RGS,
    expand = expansion(mult = c(0, 0.02))
  ) +
    labs(
    title = "(a) FLUXNET_Shuttle",
    x = "Representation gap score (RGS)",
    y = NULL
  ) +
  theme_RGS

make_delta_panel <- function(network_name, title_txt) {
  df <- delta_plot[network == network_name]
  ggplot(df, aes(x = value, y = IGBP_label)) +
    geom_vline(xintercept = 0, linewidth = 0.4, colour = "grey35") +
    geom_segment(aes(x = 0, xend = value, yend = IGBP_label), linewidth = 0.75, colour = network_cols[[network_name]]) +
    geom_point(size = 2.15, colour = network_cols[[network_name]]) +
    scale_y_discrete(drop = FALSE) +
    scale_x_continuous(
      limits = c(-delta_lim, delta_lim),
      breaks = delta_breaks,
      labels = fmt_delta,
      expand = expansion(mult = c(0.02, 0.02))
    ) +
    labs(
      title = title_txt,
      x = "RGS change relative to Shuttle\n(+ higher, - lower)",
      y = NULL
    ) +
    theme_RGS +
    theme(
      axis.text.y = element_blank(),
      axis.ticks.y = element_blank()
    )
}

p_2015 <- make_delta_panel("FLUXNET_2015", "(b) FLUXNET_2015 - Shuttle")
p_h <- make_delta_panel("FLUXNET_H", "(c) FLUXNET_H - Shuttle")

fig <- (p_shuttle | p_2015 | p_h) +
  plot_layout(widths = c(1, 1, 1))

save_pub_tiff(out_tiff, fig, width = 220, height = 145, units = "mm", dpi = 600)
save_pub_png(out_png, fig, width = 220, height = 145, units = "mm", dpi = 300)

cat("Saved Supplementary Figure 6 LCC representation gap TIFF:", out_tiff, "\n")
cat("Saved Supplementary Figure 6 LCC representation gap PNG:", out_png, "\n")
cat("Saved Supplementary Figure 6 plotting data:", out_plot_data, "\n")
cat("Class order follows FLUXNET_Shuttle RGS:\n")
print(shuttle_dt[
  order(rank_RGS_within_network),
  .(rank_RGS_within_network, IGBP_code, IGBP_class, RGS)
])
