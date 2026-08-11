# =============================================================================
# Figure 6: IGBP land-cover class integrated WUE and climate-departure indices
#
# Purpose:
#   Build a four-panel synthesis figure for FLUXNET_Shuttle:
#     (a) IGBP decision space for IWUEI = sqrt(RGS * WUE exposure)
#     (b) Continental contribution of land-cover classes to summed IWUEI
#     (c) IGBP decision space for ICDI = sqrt(RGS * climate departure exposure)
#     (d) Continental contribution of land-cover classes to summed ICDI
# =============================================================================

graphics.off()

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(ggrepel)
  library(patchwork)
  library(scales)
  library(grid)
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

base_dir <- find_project_root()
source(file.path(base_dir, "Code", "00_config", "01_figure_export_helpers.R"))
table_dir <- file.path(base_dir, "Results", "Tables", "IGBP")
fig_dir <- file.path(base_dir, "Results", "Figures_main")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

iwuei_table <- file.path(table_dir, "IGBP_wue_integrated_index_by_network.csv")
iwuei_continent_table <- file.path(table_dir, "IGBP_continent_RGS_IWUEI_top5.csv")
icdi_table <- file.path(table_dir, "IGBP_sigma_departure_ICDI_by_network.csv")
icdi_continent_table <- file.path(table_dir, "IGBP_sigma_departure_ICDI_continent_top5.csv")

out_tiff <- file.path(fig_dir, "Figure6_IGBP_IWUEI_ICDI_synthesis.tiff")
out_png <- file.path(fig_dir, "Figure6_IGBP_IWUEI_ICDI_synthesis.png")
out_panel_a <- file.path(fig_dir, "Figure6_panel_a_IWUEI_data.csv")
out_panel_b <- file.path(fig_dir, "Figure6_panel_b_continental_IWUEI_data.csv")
out_panel_c <- file.path(fig_dir, "Figure6_panel_c_ICDI_data.csv")
out_panel_d <- file.path(fig_dir, "Figure6_panel_d_continental_ICDI_data.csv")

for (p in c(iwuei_table, iwuei_continent_table, icdi_table, icdi_continent_table)) {
  if (!file.exists(p)) stop("Missing required table: ", p)
}

# Figure 6 is intentionally restricted to FLUXNET_Shuttle, because the panels
# synthesize the benchmark network selected for the revised manuscript.
baseline_network <- "FLUXNET_Shuttle"
continent_order <- c("North America", "Europe", "Asia", "South America", "Africa", "Oceania")
continent_labels <- c(
  "North America" = "N. America",
  "Europe" = "Europe",
  "Asia" = "Asia",
  "South America" = "S. America",
  "Africa" = "Africa",
  "Oceania" = "Oceania"
)
igbp_order <- c("ENF", "EBF", "DNF", "DBF", "MF", "CSH", "OSH", "WSA", "SAV", "GRA", "WET", "CRO", "CNV")
igbp_cols <- c(
  ENF = "#3F7F5F",
  EBF = "#4F8A8B",
  DNF = "#82B7B0",
  DBF = "#76A95D",
  MF = "#B7D989",
  CSH = "#8A6332",
  OSH = "#D5BE79",
  WSA = "#D7A51B",
  SAV = "#E8A85B",
  GRA = "#7E74A6",
  WET = "#4B8DAF",
  CRO = "#C95F59",
  CNV = "#E3A07F",
  Other = "#E8E8E5"
)
legend_order <- c(igbp_order, "Other")
fmt_score <- label_number(accuracy = 0.1)

prep_continent <- function(path, metric_name) {
  # Convert the top-five-plus-Other summary tables into rectangle coordinates
  # for horizontal stacked bars.
  dt <- fread(path)[
    network == baseline_network &
      metric == metric_name &
      continent %in% continent_order
  ]
  if (!nrow(dt)) stop("No ", metric_name, " rows found in: ", path)
  dt[, continent := factor(continent, levels = rev(continent_order))]
  dt[, display_group := fifelse(is_other, "Other", IGBP_abbrev)]
  dt[, display_group := factor(display_group, levels = c(igbp_order, "Other"))]
  dt[, class_order := as.integer(display_group)]
  setorder(dt, continent, class_order)
  dt[, `:=`(
    xmin = c(0, head(cumsum(pct_total), -1)),
    xmax = cumsum(pct_total)
  ), by = continent]
  dt[, xmid := (xmin + xmax) / 2]
  dt[, pct_label := as.character(round(pct_total))]
  dt[, label_colour := fifelse(
    as.character(display_group) %in% c("ENF", "EBF", "CSH", "GRA", "WET", "CRO"),
    "white",
    "#303030"
  )]
  dt[]
}

iwuei_dt <- fread(iwuei_table)[network == baseline_network]
icdi_dt <- fread(icdi_table)[network == baseline_network]
if (!nrow(iwuei_dt) || !nrow(icdi_dt)) stop("Missing FLUXNET_Shuttle rows.")

# Top-five classes get a heavier point outline in the decision-space panels.
iwuei_dt[, IWUEI_rank := frank(-IWUEI, ties.method = "min")]
iwuei_dt[, top5 := IWUEI_rank <= 5]
icdi_dt[, ICDI_rank := frank(-ICDI, ties.method = "min")]
icdi_dt[, top5 := ICDI_rank <= 5]

iwuei_cont <- prep_continent(iwuei_continent_table, "IWUEI")
icdi_cont <- prep_continent(icdi_continent_table, "ICDI")

fwrite(iwuei_dt, out_panel_a)
fwrite(iwuei_cont, out_panel_b)
fwrite(icdi_dt, out_panel_c)
fwrite(icdi_cont, out_panel_d)

# Shared panel theme: small typography and thin strokes are chosen so labels
# remain readable in a multi-panel journal figure.
theme_panel <- theme_classic(base_family = pub_base_family, base_size = 9.8) +
  theme(
    axis.title = element_text(face = "bold", size = 9.5),
    axis.text = element_text(color = "black", size = 8.4),
    axis.ticks = element_line(colour = "black", linewidth = 0.25),
    axis.line = element_blank(),
    panel.border = element_rect(fill = NA, colour = "black", linewidth = 0.38),
    panel.grid.major = element_line(colour = "grey92", linewidth = 0.18),
    plot.title = element_text(face = "bold", size = 10.4, hjust = 0, margin = margin(b = 4)),
    plot.margin = margin(4, 5, 3, 5),
    legend.title = element_text(face = "bold", size = 7.6),
    legend.text = element_text(size = 6.8),
    legend.background = element_rect(fill = alpha("white", 0.78), colour = NA),
    legend.box = "horizontal",
    legend.spacing.x = unit(4, "pt"),
    legend.margin = margin(0, 0, 0, 0)
  )

make_scatter <- function(dt, y_col, size_col, fill_col, title_txt, y_lab, size_lab, fill_scale) {
  # Reference lines are medians across retained PFTs; they partition the
  # decision space into lower/higher RGS and exposure quadrants.
  x_ref <- median(dt$RGS, na.rm = TRUE)
  y_ref <- median(dt[[y_col]], na.rm = TRUE)
  x_lim <- c(0, max(0.90, max(dt$RGS, na.rm = TRUE) * 1.08))
  y_lim <- c(0, max(0.85, max(dt[[y_col]], na.rm = TRUE) * 1.12))
  ggplot(dt, aes(RGS, .data[[y_col]])) +
    geom_vline(xintercept = x_ref, linewidth = 0.28, linetype = "dashed", colour = "grey62") +
    geom_hline(yintercept = y_ref, linewidth = 0.28, linetype = "dashed", colour = "grey62") +
    geom_point(
      data = dt[top5 == FALSE],
      aes(size = .data[[size_col]], fill = .data[[fill_col]]),
      shape = 21,
      colour = "black",
      stroke = 0.30,
      alpha = 0.92
    ) +
    geom_point(
      data = dt[top5 == TRUE],
      aes(size = .data[[size_col]], fill = .data[[fill_col]]),
      shape = 21,
      colour = "black",
      stroke = 0.85,
      alpha = 0.92
    ) +
    ggrepel::geom_text_repel(
      aes(label = IGBP_abbrev),
      size = 2.45,
      colour = "black",
      min.segment.length = 0,
      segment.size = 0.15,
      segment.colour = "grey60",
      box.padding = 0.18,
      point.padding = 0.12,
      max.overlaps = Inf,
      seed = 123
    ) +
    scale_x_continuous(limits = x_lim, breaks = pretty_breaks(n = 5), labels = fmt_score) +
    scale_y_continuous(limits = y_lim, breaks = pretty_breaks(n = 5), labels = fmt_score) +
    fill_scale +
    scale_size_continuous(
      name = size_lab,
      limits = c(0, 1),
      range = c(2.1, 6.5),
      breaks = c(0.25, 0.50, 0.75),
      labels = label_number(accuracy = 0.01)
    ) +
    guides(
      fill = guide_colourbar(order = 1, direction = "horizontal", barheight = unit(4, "pt"), barwidth = unit(44, "pt"), title.position = "top"),
      size = guide_legend(order = 2, nrow = 1, override.aes = list(fill = "white", colour = "black", alpha = 1))
    ) +
    labs(title = title_txt, x = "Representation gap score (RGS)", y = y_lab) +
    theme_panel +
    theme(legend.position = "bottom")
}

theme_bars <- theme_minimal(base_family = pub_base_family, base_size = 9.6) +
  theme(
    panel.background = element_rect(fill = "#FBFBFA", colour = NA),
    plot.title = element_text(face = "bold", size = 10.4, hjust = 0, margin = margin(b = 4)),
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_line(colour = "#E7E7E3", linewidth = 0.28),
    axis.title.y = element_blank(),
    axis.title.x = element_text(size = 9.0, face = "bold", colour = "#444444", margin = margin(t = 2)),
    axis.text.x = element_text(size = 8.1, colour = "#5C5C5C"),
    axis.text.y = element_text(size = 8.4, face = "bold", colour = "#555555"),
    axis.ticks = element_blank(),
    legend.position = "bottom",
    legend.title = element_text(size = 7.2, face = "bold", colour = "#444444"),
    legend.key.size = unit(7.0, "pt"),
    legend.text = element_text(size = 6.6, colour = "#444444"),
    plot.margin = margin(4, 5, 2, 5)
  )

make_bar <- function(dt, title_txt, x_lab, show_lcc_legend = TRUE) {
  # Bars show each continent's proportional contribution to summed IWUEI or
  # ICDI. Numeric labels are rounded percentage contributions.
  legend_levels <- legend_order[legend_order %in% as.character(dt$display_group)]
  ggplot(dt) +
    geom_rect(
      aes(
        xmin = xmin, xmax = xmax,
        ymin = as.numeric(continent) - 0.36,
        ymax = as.numeric(continent) + 0.36,
        fill = display_group
      ),
      colour = "white",
      linewidth = 0.25,
      show.legend = show_lcc_legend
    ) +
    geom_text(
      aes(x = xmid, y = as.numeric(continent), label = pct_label, colour = label_colour),
      size = 2.35,
      show.legend = FALSE
    ) +
    scale_x_continuous(
      limits = c(0, 102),
      breaks = c(0, 25, 50, 75, 100),
      labels = label_number(suffix = "%", accuracy = 1),
      expand = expansion(mult = c(0, 0.005))
    ) +
    scale_y_continuous(
      breaks = seq_along(levels(dt$continent)),
      labels = continent_labels[levels(dt$continent)],
      expand = expansion(add = 0.45)
    ) +
    scale_fill_manual(values = igbp_cols, limits = legend_levels, labels = legend_levels, drop = FALSE, name = "LCC") +
    scale_colour_identity() +
    guides(fill = guide_legend(nrow = 2, byrow = TRUE, override.aes = list(colour = NA))) +
    labs(title = title_txt, x = x_lab) +
    coord_cartesian(clip = "off") +
    theme_bars
}

p_a <- make_scatter(
  # Panel a: high values identify LCCs that are both poorly represented and
  # have broad/strong significant WUE trends.
  iwuei_dt,
  y_col = "WUE_exposure_index",
  size_col = "IWUEI",
  fill_col = "WUE_direction_balance",
  title_txt = "(a) Integrated WUE index",
  y_lab = "WUE exposure index",
  size_lab = "IWUEI",
  fill_scale = scale_fill_gradient2(
    low = "#B2182B", mid = "white", high = "#2166AC",
    midpoint = 0, limits = c(-1, 1), breaks = c(-1, 0, 1),
    name = "WUE\ndirection", labels = label_number(accuracy = 1)
  )
)
p_b <- make_bar(iwuei_cont, "(b) Continental composition of IWUEI", "Contribution to continental IWUEI (%)")
p_c <- make_scatter(
  # Panel c: high values identify LCCs that are both poorly represented and
  # concentrated in high historical climate-departure areas.
  icdi_dt,
  y_col = "climate_departure_exposure_index",
  size_col = "ICDI",
  fill_col = "high_climate_departure_area_share",
  title_txt = "(c) Integrated climate departure index",
  y_lab = "Climate-departure exposure index",
  size_lab = "ICDI",
  fill_scale = scale_fill_gradient(
    low = "#F7FBFF", high = "#2166AC",
    limits = c(0, 1), breaks = c(0, 0.5, 1),
    name = "High climate\ndeparture area", labels = label_percent(accuracy = 1)
  )
)
p_d <- make_bar(
  # Panel d reuses the land-cover class colors from panel b; the duplicate
  # legend is hidden.
  icdi_cont,
  "(d) Continental composition of ICDI",
  "Contribution to continental ICDI (%)",
  show_lcc_legend = FALSE
) +
  theme(legend.position = "none")

fig <- (p_a | p_b) / (p_c | p_d) +
  plot_layout(widths = c(1.03, 1.07), heights = c(1, 1), guides = "keep")

save_pub_tiff(out_tiff, fig, width = 220, height = 245, units = "mm", dpi = 600)
save_pub_png(out_png, fig, width = 220, height = 245, units = "mm", dpi = 300)

cat("Saved Figure 6 TIFF:", out_tiff, "\n")
cat("Saved Figure 6 PNG:", out_png, "\n")
cat("Saved Figure 6 panel data files:\n")
cat(out_panel_a, "\n", out_panel_b, "\n", out_panel_c, "\n", out_panel_d, "\n", sep = "")
cat("Top FLUXNET_Shuttle IWUEI classes:\n")
print(iwuei_dt[order(IWUEI_rank), .(IWUEI_rank, IGBP_abbrev, IGBP_class, RGS, WUE_exposure_index, IWUEI)])
cat("Top FLUXNET_Shuttle ICDI classes:\n")
print(icdi_dt[order(ICDI_rank), .(ICDI_rank, IGBP_abbrev, IGBP_class, RGS, climate_departure_exposure_index, ICDI)])
