# =============================================================================
# Figure 4 preparation: sigma climate-departure representation
#
# Purpose:
#   Build the 0.5-degree sigma climate-departure diagnostic and representation
#   curves from TerraClimate analog outputs with V2 5 km CGS aggregated to the
#   TerraClimate grid. The upstream analog table compares each modern
#   2001-2024 period-mean 0.5-degree cell with globally searched historical
#   1958-2000 period-mean candidate cells in MAT + PPT + VPD space.
# =============================================================================

graphics.off()

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(maps)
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
  if (basename(candidates[length(candidates)]) %in% c("Code", "Codes", "exploratory_climate_velocity")) {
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

weighted_quantile <- function(x, w, prob) {
  ok <- is.finite(x) & is.finite(w) & w > 0
  if (!any(ok)) return(NA_real_)
  x <- x[ok]
  w <- w[ok]
  ord <- order(x)
  x <- x[ord]
  w <- w[ord]
  cw <- cumsum(w) / sum(w)
  x[which(cw >= prob)[1]]
}

weighted_mean <- function(x, w) {
  ok <- is.finite(x) & is.finite(w) & w > 0
  if (!any(ok)) return(NA_real_)
  sum(x[ok] * w[ok]) / sum(w[ok])
}

bootstrap_above_threshold <- function(dt, cgs_col, threshold, n_boot) {
  # Estimate uncertainty with spatial block bootstrap. Blocks preserve some
  # spatial clustering while resampling enough units for stable intervals.
  obs <- dt[
    is.finite(get(cgs_col)) &
      is.finite(w_area) &
      w_area > 0,
    .(
      n_cells = .N,
      area_weight_sum = sum(w_area, na.rm = TRUE),
      area_above_threshold = sum(w_area * as.numeric(get(cgs_col) >= threshold), na.rm = TRUE),
      mean_CGS = weighted_mean(get(cgs_col), w_area),
      median_CGS = weighted_quantile(get(cgs_col), w_area, 0.5),
      mean_sigma_dissimilarity = weighted_mean(nearest_sigma_dissimilarity, w_area),
      median_sigma_dissimilarity = weighted_quantile(nearest_sigma_dissimilarity, w_area, 0.5)
    ),
    by = .(intensity_class, class_rank)
  ]
  obs[, pct_area_above_threshold := 100 * area_above_threshold / area_weight_sum]

  block_summary <- dt[
    is.finite(get(cgs_col)) &
      is.finite(w_area) &
      w_area > 0,
    .(
      w = sum(w_area, na.rm = TRUE),
      w_above = sum(w_area * as.numeric(get(cgs_col) >= threshold), na.rm = TRUE)
    ),
    by = .(intensity_class, class_rank, block_id)
  ]

  boot <- block_summary[
    ,
    {
      vals <- rep(NA_real_, n_boot)
      n_blocks <- .N
      for (b in seq_len(n_boot)) {
        idx <- sample.int(n_blocks, n_blocks, replace = TRUE)
        den <- sum(w[idx], na.rm = TRUE)
        if (den > 0) {
          vals[b] <- 100 * sum(w_above[idx], na.rm = TRUE) / den
        }
      }
      .(
        ci_low = as.numeric(stats::quantile(vals, 0.025, na.rm = TRUE)),
        ci_high = as.numeric(stats::quantile(vals, 0.975, na.rm = TRUE)),
        n_boot_blocks = n_blocks
      )
    },
    by = .(intensity_class, class_rank)
  ]

  merge(obs, boot, by = c("intensity_class", "class_rank"), all.x = TRUE, sort = FALSE)
}

base_dir <- find_project_root()
source(file.path(base_dir, "Code", "00_config", "01_figure_export_helpers.R"))

out_dir <- file.path(base_dir, "Results", "Figure4")
fig_dir <- file.path(out_dir, "diagnostic_maps")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

analog_path <- file.path(out_dir, "Figure4_terraclimate_historical_baseline_sigma_analog_0p5deg.csv")
if (!file.exists(analog_path)) {
  stop("Missing sigma analog table. Run Code/01_inputs/03_build_terraclimate_sigma_departure.R first: ", analog_path)
}

out_png <- file.path(out_dir, "Figure4_sigma_climate_departure_representation_diagnostic.png")
out_tiff <- file.path(out_dir, "Figure4_sigma_climate_departure_representation_diagnostic.tiff")
out_summary <- file.path(out_dir, "Figure4_sigma_climate_departure_representation_summary.csv")
out_thresholds <- file.path(out_dir, "Figure4_sigma_climate_departure_representation_thresholds.csv")
out_map_summary <- file.path(out_dir, "Figure4_sigma_climate_departure_representation_map_summary.csv")
out_map_data <- file.path(out_dir, "Figure4_sigma_climate_departure_representation_map_data.rds")

lat_min <- -60
lat_max <- 84
bootstrap_block_deg <- 5
n_boot <- 10000L
set.seed(123)

network_info <- data.table(
  network = c("FLUXNET_2015", "FLUXNET_Shuttle", "FLUXNET_H"),
  cgs_col = c("CGS_FLUXNET_2015", "CGS_FLUXNET_Shuttle", "CGS_FLUXNET_H"),
  network_label = c("FLUXNET_2015", "FLUXNET_Shuttle", "FLUXNET_H"),
  colour = c("#009E73", "#0072B2", "#D55E00")
)

intensity_classes <- data.table(
  intensity_class = c("All land", "Top 50%", "Top 25%", "Top 10%", "Top 5%"),
  class_rank = 1:5,
  quantile_prob = c(0, 0.50, 0.75, 0.90, 0.95)
)

map_class_level <- "Strongest 50% historical sigma departure"
map_class_label <- "Strongest\n50%"
map_class_col <- "#2166AC"

cat("Loading sigma climate-departure data...\n")
# The sigma table is already on the TerraClimate 0.5-degree grid and includes
# V2 CGS aggregated from the native 5 km MODISRI grid using cell-area weights.
grid <- fread(analog_path)
grid <- grid[
  variable_set == "MAT_PPT_VPD" &
    direction == "reverse_modern_to_historical" &
    y >= lat_min & y <= lat_max &
    is.finite(x) & is.finite(y) &
    is.finite(w_area) & w_area > 0 &
    is.finite(nearest_sigma_dissimilarity) &
    is.finite(CGS_FLUXNET_2015) &
    is.finite(CGS_FLUXNET_Shuttle) &
    is.finite(CGS_FLUXNET_H)
]

grid[, block_lon := floor((x + 180) / bootstrap_block_deg)]
grid[, block_lat := floor((y + 90) / bootstrap_block_deg)]
grid[, block_id := paste(block_lon, block_lat, sep = "_")]

shuttle_threshold <- weighted_quantile(grid$CGS_FLUXNET_Shuttle, grid$w_area, 0.5)
if (!is.finite(shuttle_threshold) || shuttle_threshold <= 0) {
  stop("Invalid FLUXNET_Shuttle median CGS threshold.")
}

threshold_summary <- copy(intensity_classes)
# Define nested climate-departure classes from the global area-weighted sigma
# distribution: all land, top 50%, top 25%, top 10%, and top 5%.
threshold_summary[, sigma_dissimilarity_threshold := vapply(
  quantile_prob,
  function(p) weighted_quantile(grid$nearest_sigma_dissimilarity, grid$w_area, p),
  numeric(1)
)]
threshold_summary[, `:=`(
  variable_set = "MAT_PPT_VPD",
  variable_label = "MAT + PPT + VPD",
  method = "Mahony_style_sigma_dissimilarity",
  shuttle_median_CGS_threshold = shuttle_threshold
)]

class_dt <- rbindlist(lapply(seq_len(nrow(threshold_summary)), function(i) {
  # Each threshold creates a nested subset used for the representation curves.
  threshold_i <- threshold_summary$sigma_dissimilarity_threshold[i]
  out <- copy(grid[nearest_sigma_dissimilarity >= threshold_i])
  out[, `:=`(
    intensity_class = threshold_summary$intensity_class[i],
    class_rank = threshold_summary$class_rank[i],
    quantile_prob = threshold_summary$quantile_prob[i],
    sigma_dissimilarity_threshold = threshold_i
  )]
  out
}), use.names = TRUE)

top50_threshold <- threshold_summary[intensity_class == "Top 50%", sigma_dissimilarity_threshold]
map_dt <- copy(grid[nearest_sigma_dissimilarity >= top50_threshold])
map_dt[, map_class := factor(map_class_level, levels = map_class_level)]

# Store map summaries separately so the plotted area can be audited without
# reading the heavier RDS object.
map_summary <- map_dt[
  ,
  .(
    n_cells = .N,
    area_weight_sum = sum(w_area, na.rm = TRUE),
    mean_sigma_dissimilarity = weighted_mean(nearest_sigma_dissimilarity, w_area),
    median_sigma_dissimilarity = weighted_quantile(nearest_sigma_dissimilarity, w_area, 0.5),
    q95_sigma_dissimilarity = weighted_quantile(nearest_sigma_dissimilarity, w_area, 0.95)
  ),
  by = map_class
]
map_summary[, area_share := 100 * area_weight_sum / sum(grid$w_area, na.rm = TRUE)]

cat("Summarizing CGS representation curves...\n")
summary_dt <- rbindlist(lapply(seq_len(nrow(network_info)), function(i) {
  # For every network, calculate the percent of each sigma class whose CGS is
  # above the global FLUXNET_Shuttle median.
  out <- bootstrap_above_threshold(
    class_dt,
    cgs_col = network_info$cgs_col[i],
    threshold = shuttle_threshold,
    n_boot = n_boot
  )
  out[, `:=`(
    network = network_info$network[i],
    network_label = network_info$network_label[i],
    cgs_col = network_info$cgs_col[i],
    threshold_reference_network = "FLUXNET_Shuttle",
    shuttle_median_CGS_threshold = shuttle_threshold
  )]
  out
}), use.names = TRUE)

summary_dt <- merge(
  summary_dt,
  network_info[, .(network, colour)],
  by = "network",
  all.x = TRUE,
  sort = FALSE
)
summary_dt <- merge(
  summary_dt,
  threshold_summary[, .(intensity_class, class_rank, sigma_dissimilarity_threshold)],
  by = c("intensity_class", "class_rank"),
  all.x = TRUE,
  sort = FALSE
)

summary_dt[, intensity_class := factor(intensity_class, levels = intensity_classes$intensity_class)]
summary_dt[, network_label := factor(network_label, levels = network_info$network_label)]
setorder(summary_dt, network, class_rank)

fwrite(summary_dt, out_summary)
fwrite(threshold_summary[order(class_rank)], out_thresholds)
fwrite(map_summary[order(map_class)], out_map_summary)
saveRDS(
  list(
    grid = grid,
    map_dt = map_dt,
    summary_dt = summary_dt,
    threshold_summary = threshold_summary,
    map_summary = map_summary
  ),
  out_map_data
)

cat("Drawing Figure 4 sigma representation diagnostic figure...\n")
world <- ggplot2::map_data("world")

theme_map <- theme_minimal(base_family = pub_base_family, base_size = 8.6) +
  theme(
    panel.grid = element_blank(),
    panel.border = element_rect(fill = NA, colour = "black", linewidth = 0.38),
    axis.title = element_blank(),
    axis.text = element_text(colour = "black", size = 6.9),
    axis.ticks = element_line(colour = "black", linewidth = 0.25),
    legend.title = element_text(face = "bold", size = 7.8),
    legend.text = element_text(size = 6.9),
    legend.key.height = unit(4, "mm"),
    legend.key.width = unit(7, "mm"),
    plot.title = element_text(face = "bold", size = 9.0, margin = margin(b = 3)),
    plot.margin = margin(2, 4, 2, 4)
  )

theme_curve <- theme_bw(base_family = pub_base_family, base_size = 8.8) +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major = element_line(colour = "grey88", linewidth = 0.25),
    panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.38),
    axis.title = element_text(face = "bold", size = 8.5),
    axis.text = element_text(colour = "black", size = 7.2),
    legend.position = "bottom",
    legend.text = element_text(size = 7.2),
    plot.margin = margin(4, 5, 4, 5)
  )

fmt_deg <- function(x) paste0(x, "\u00B0")
x_labels <- c(
  "All land" = "All",
  "Top 50%" = "Top\n50%",
  "Top 25%" = "Top\n25%",
  "Top 10%" = "Top\n10%",
  "Top 5%" = "Top\n5%"
)
y_lim <- range(c(summary_dt$ci_low, summary_dt$ci_high, 50), na.rm = TRUE)
y_pad <- diff(y_lim) * 0.08
y_lim <- c(max(0, y_lim[1] - y_pad), min(100, y_lim[2] + y_pad))

p_map <- ggplot() +
  # Map only the strongest 50% sigma-departure cells; the companion curve panel
  # shows how representation changes across all nested thresholds.
  geom_polygon(
    data = world,
    aes(long, lat, group = group),
    fill = "grey94",
    colour = "grey35",
    linewidth = 0.12
  ) +
  geom_tile(
    data = map_dt,
    aes(x, y, fill = map_class),
    width = 0.5,
    height = 0.5
  ) +
  scale_fill_manual(
    values = setNames(map_class_col, map_class_level),
    labels = setNames(map_class_label, map_class_level),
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
  labs(title = "(a) Historical climate departure in MAT + PPT + VPD space", x = NULL, y = NULL) +
  theme_map +
  theme(
    legend.position = c(0.035, 0.075),
    legend.justification = c(0, 0),
    legend.direction = "horizontal",
    legend.background = element_rect(fill = alpha("white", 0.88), colour = "grey45", linewidth = 0.22),
    legend.title = element_text(face = "bold", size = 7.2),
    legend.text = element_text(size = 6.5),
    legend.key.height = unit(3.6, "mm"),
    legend.key.width = unit(6.0, "mm"),
    legend.margin = margin(2, 4, 2, 4),
    legend.box.margin = margin(0, 0, 0, 0)
  )

p_curves <- ggplot(
  summary_dt,
  aes(
    x = intensity_class,
    y = pct_area_above_threshold,
    group = network_label,
    colour = network_label,
    fill = network_label
  )
) +
  # The 50% dashed line marks the expected value if high-CGS area were evenly
  # distributed relative to the global Shuttle median threshold.
  geom_hline(yintercept = 50, linetype = "dashed", linewidth = 0.45, colour = "grey35") +
  geom_ribbon(aes(ymin = ci_low, ymax = ci_high), alpha = 0.13, colour = NA) +
  geom_line(linewidth = 0.75) +
  geom_point(size = 2.4) +
  scale_x_discrete(labels = x_labels, drop = FALSE) +
  scale_y_continuous(
    limits = y_lim,
    breaks = pretty_breaks(n = 6),
    labels = label_number(accuracy = 1, suffix = "%"),
    expand = expansion(mult = c(0, 0.02))
  ) +
  scale_colour_manual(values = setNames(network_info$colour, network_info$network_label), name = NULL) +
  scale_fill_manual(values = setNames(network_info$colour, network_info$network_label), name = NULL) +
  labs(
    title = "(b) Representation of sigma climate-departure classes",
    x = "Historical sigma climate-departure class",
    y = "Area above CGS\nFLUXNET_Shuttle median"
  ) +
  theme_curve +
  theme(plot.title = element_text(face = "bold", size = 9.0, margin = margin(b = 3)))

fig <- p_map / plot_spacer() / p_curves +
  plot_layout(heights = c(1.08, 0.14, 1), guides = "keep")

save_pub_tiff(out_tiff, fig, width = 180, height = 180, units = "mm", dpi = 600)
save_pub_png(out_png, fig, width = 180, height = 180, units = "mm", dpi = 300)

cat("Saved Figure 4 sigma representation diagnostic TIFF:", out_tiff, "\n")
cat("Saved Figure 4 sigma representation diagnostic PNG:", out_png, "\n")
cat("Saved sigma summary:", out_summary, "\n")
cat("Saved sigma thresholds:", out_thresholds, "\n")
cat("Saved sigma map summary:", out_map_summary, "\n")
cat("Saved sigma map data:", out_map_data, "\n")
print(summary_dt[order(network, class_rank), .(
  network,
  intensity_class,
  sigma_dissimilarity_threshold,
  pct_area_above_threshold,
  ci_low,
  ci_high,
  n_cells,
  n_boot_blocks
)])
