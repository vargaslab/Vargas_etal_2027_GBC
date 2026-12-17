# =============================================================================
# IGBP integrated WUE index: RGS and WUE exposure
#
# Purpose:
#   Combine the IGBP representation gap score (RGS) with MODIS WUE trend
#   exposure to identify classes that are both poorly represented and
#   undergoing active WUE change.
#
# Outputs:
#   - Results/Tables/IGBP/IGBP_wue_integrated_index_by_network.csv
#   - Results/Tables/IGBP/IGBP_wue_integrated_index_vs_Shuttle.csv
#   - Results/Tables/IGBP/IGBP_wue_integrated_index_scaling_reference.csv
# =============================================================================

graphics.off()

suppressPackageStartupMessages({
  library(data.table)
  library(arrow)
  library(dplyr)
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
cgs_parquet_dir <- file.path(base_dir, "Results", "CGS", "df_GPP_ET_IGBP_CGS_mahalanobis_5km_parquet")
table_dir <- file.path(base_dir, "Results", "Tables", "IGBP")

dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)

rgs_table <- file.path(table_dir, "IGBP_representation_gap_by_network.csv")

out_by_network <- file.path(table_dir, "IGBP_wue_integrated_index_by_network.csv")
out_vs_shuttle <- file.path(table_dir, "IGBP_wue_integrated_index_vs_Shuttle.csv")
out_scaling <- file.path(table_dir, "IGBP_wue_integrated_index_scaling_reference.csv")

# -----------------------------------------------------------------------------
# Settings
# -----------------------------------------------------------------------------
baseline_network <- "FLUXNET_Shuttle"
comparison_networks <- c("FLUXNET_2015", "FLUXNET_H")
retained_igbp_codes <- c(1:12, 14)
cgs_cols <- c(
  FLUXNET_2015 = "CGS_FLUXNET_2015",
  FLUXNET_Shuttle = "CGS_FLUXNET_Shuttle",
  FLUXNET_H = "CGS_FLUXNET_H"
)

igbp_abbrev <- data.table(
  IGBP_code = c(1L, 2L, 3L, 4L, 5L, 6L, 7L, 8L, 9L, 10L, 11L, 12L, 14L),
  IGBP_abbrev = c("ENF", "EBF", "DNF", "DBF", "MF", "CSH", "OSH", "WSA", "SAV", "GRA", "WET", "CRO", "CNV")
)

# -----------------------------------------------------------------------------
# Helpers
# -----------------------------------------------------------------------------
weighted_mean <- function(x, w) {
  ok <- is.finite(x) & is.finite(w) & w > 0
  if (!any(ok)) return(NA_real_)
  sum(x[ok] * w[ok]) / sum(w[ok])
}

weighted_median <- function(x, w) {
  ok <- is.finite(x) & is.finite(w) & w > 0
  if (!any(ok)) return(NA_real_)
  x <- x[ok]
  w <- w[ok]
  ord <- order(x)
  x <- x[ord]
  w <- w[ord]
  x[which(cumsum(w) >= sum(w) / 2)[1]]
}

fit_upper01 <- function(v) {
  v <- v[is.finite(v)]
  if (!length(v)) return(list(hi = NA_real_))
  hi <- as.numeric(stats::quantile(v, 0.95, na.rm = TRUE))
  if (!is.finite(hi) || hi <= 0) {
    hi <- max(v, na.rm = TRUE)
  }
  list(hi = hi)
}

apply_upper01 <- function(v, fit) {
  if (!is.finite(fit$hi) || fit$hi <= 0) {
    return(rep(0, length(v)))
  }
  pmax(0, pmin(1, v / fit$hi))
}

# -----------------------------------------------------------------------------
# Load data
# -----------------------------------------------------------------------------
if (!dir.exists(cgs_parquet_dir)) {
  stop("Missing CGS parquet directory: ", cgs_parquet_dir)
}
if (!file.exists(rgs_table)) {
  stop("Missing RGS table. Run Code/02_core_metrics/02_summarize_igbp_representation_gap.R first: ", rgs_table)
}

rgs_dt <- merge(fread(rgs_table), igbp_abbrev, by = "IGBP_code", all.x = TRUE, sort = FALSE)

grid <- arrow::open_dataset(cgs_parquet_dir) |>
  dplyr::select(
    IGBP_code, IGBP_class, cell_area_m2,
    WUE_slope, WUE_pvalue, WUE_slope_sig,
    all_of(unname(cgs_cols))
  ) |>
  dplyr::collect()

setDT(grid)
grid <- grid[
  is.finite(IGBP_code) &
    !is.na(IGBP_class) &
    is.finite(cell_area_m2) &
    cell_area_m2 > 0
]
grid[, IGBP_code := as.integer(IGBP_code)]
grid <- grid[IGBP_code %in% retained_igbp_codes]
grid[, w_area := cell_area_m2]

# -----------------------------------------------------------------------------
# WUE exposure by IGBP class
# -----------------------------------------------------------------------------
wue_dt <- grid[
  ,
  {
    sig <- is.finite(WUE_slope_sig) & WUE_slope_sig != 0
    pos <- sig & WUE_slope_sig > 0
    neg <- sig & WUE_slope_sig < 0
    total_w <- sum(w_area, na.rm = TRUE)
    sig_w <- sum(w_area[sig], na.rm = TRUE)
    pos_w <- sum(w_area[pos], na.rm = TRUE)
    neg_w <- sum(w_area[neg], na.rm = TRUE)
    .(
      wue_total_area_weight = total_w,
      sig_WUE_area_share = sig_w / total_w,
      positive_sig_WUE_area_share = pos_w / total_w,
      negative_sig_WUE_area_share = neg_w / total_w,
      mean_abs_WUE_slope_sig = if (sig_w > 0) weighted_mean(abs(WUE_slope_sig[sig]), w_area[sig]) else 0,
      mean_WUE_slope_sig = if (sig_w > 0) weighted_mean(WUE_slope_sig[sig], w_area[sig]) else 0,
      median_WUE_slope_sig = if (sig_w > 0) weighted_median(WUE_slope_sig[sig], w_area[sig]) else 0,
      WUE_direction_balance = if ((pos_w + neg_w) > 0) (pos_w - neg_w) / (pos_w + neg_w) else 0
    )
  },
  by = .(IGBP_code, IGBP_class)
]

# Scale WUE exposure from zero to the 95th percentile. This preserves
# small-but-real WUE exposure, while still limiting the influence of high-end
# outliers in the affected-area and trend-magnitude components.
fit_sig_area <- fit_upper01(wue_dt$sig_WUE_area_share)
fit_abs_slope <- fit_upper01(wue_dt$mean_abs_WUE_slope_sig)

wue_dt[, sig_WUE_area_share01 := apply_upper01(sig_WUE_area_share, fit_sig_area)]
wue_dt[, mean_abs_WUE_slope_sig01 := apply_upper01(mean_abs_WUE_slope_sig, fit_abs_slope)]
wue_dt[, WUE_exposure_index := sqrt(sig_WUE_area_share01 * mean_abs_WUE_slope_sig01)]

# -----------------------------------------------------------------------------
# Network-specific overlap between high CGS and significant WUE
# -----------------------------------------------------------------------------
high_threshold_dt <- unique(rgs_dt[, .(network, high_CGS_threshold)])

high_wue_dt <- rbindlist(
  lapply(names(cgs_cols), function(network_i) {
    cgs_col <- cgs_cols[[network_i]]
    threshold_i <- high_threshold_dt[network == network_i, high_CGS_threshold][1]
    out <- grid[
      is.finite(get(cgs_col)),
      {
        sig <- is.finite(WUE_slope_sig) & WUE_slope_sig != 0
        high <- get(cgs_col) >= threshold_i
        .(
          high_CGS_and_sig_WUE_area_share = sum(w_area[sig & high], na.rm = TRUE) / sum(w_area, na.rm = TRUE),
          high_CGS_area_share = sum(w_area[high], na.rm = TRUE) / sum(w_area, na.rm = TRUE),
          sig_WUE_within_high_CGS_area_share = {
            high_w <- sum(w_area[high], na.rm = TRUE)
            if (high_w > 0) sum(w_area[sig & high], na.rm = TRUE) / high_w else 0
          }
        )
      },
      by = .(IGBP_code, IGBP_class)
    ]
    out[, `:=`(network = network_i, cgs_col = cgs_col, high_CGS_threshold = threshold_i)]
    out
  }),
  use.names = TRUE
)

# -----------------------------------------------------------------------------
# Combine RGS and WUE exposure into IWUEI
# -----------------------------------------------------------------------------
concern_dt <- merge(rgs_dt, wue_dt, by = c("IGBP_code", "IGBP_class"), all.x = TRUE, sort = FALSE)
concern_dt <- merge(
  concern_dt,
  high_wue_dt,
  by = c("network", "IGBP_code", "IGBP_class", "cgs_col", "high_CGS_threshold"),
  all.x = TRUE,
  sort = FALSE
)

concern_dt[, IWUEI := sqrt(RGS * WUE_exposure_index)]
concern_dt[, rank_IWUEI_within_network := frank(-IWUEI, ties.method = "min"), by = network]

setorder(concern_dt, network, rank_IWUEI_within_network, IGBP_code)

# -----------------------------------------------------------------------------
# FLUXNET_Shuttle-relative concern changes
# -----------------------------------------------------------------------------
baseline_dt <- concern_dt[
  network == baseline_network,
  .(
    IGBP_code,
    IGBP_class,
    shuttle_RGS = RGS,
    shuttle_IWUEI = IWUEI,
    shuttle_rank_IWUEI = rank_IWUEI_within_network,
    shuttle_high_CGS_and_sig_WUE_area_share = high_CGS_and_sig_WUE_area_share
  )
]

vs_shuttle <- merge(
  concern_dt[network %in% comparison_networks],
  baseline_dt,
  by = c("IGBP_code", "IGBP_class"),
  all.x = TRUE,
  sort = FALSE
)

vs_shuttle[, `:=`(
  delta_IWUEI_vs_Shuttle = IWUEI - shuttle_IWUEI,
  pct_delta_IWUEI_vs_Shuttle = 100 * (IWUEI - shuttle_IWUEI) /
    pmax(shuttle_IWUEI, 1e-6),
  delta_RGS_vs_Shuttle = RGS - shuttle_RGS,
  delta_high_CGS_and_sig_WUE_area_share_vs_Shuttle =
    high_CGS_and_sig_WUE_area_share - shuttle_high_CGS_and_sig_WUE_area_share
)]
vs_shuttle[, IWUEI_change_vs_Shuttle := fifelse(
  delta_IWUEI_vs_Shuttle > 0,
  "higher_IWUEI_than_Shuttle",
  fifelse(delta_IWUEI_vs_Shuttle < 0, "lower_IWUEI_than_Shuttle", "same_as_Shuttle")
)]
vs_shuttle[, rank_delta_IWUEI_within_network := frank(-delta_IWUEI_vs_Shuttle, ties.method = "min"), by = network]
setorder(vs_shuttle, network, rank_delta_IWUEI_within_network, IGBP_code)

scaling_reference <- data.table(
  component = c("sig_WUE_area_share", "mean_abs_WUE_slope_sig"),
  lower_bound = c(0, 0),
  upper_q95 = c(fit_sig_area$hi, fit_abs_slope$hi),
  index = "WUE_exposure_index = sqrt(min(component / upper_q95, 1) products)",
  integrated_index = "IWUEI = sqrt(RGS * WUE_exposure_index)"
)

# -----------------------------------------------------------------------------
# Save outputs
# -----------------------------------------------------------------------------
fwrite(concern_dt, out_by_network)
fwrite(vs_shuttle, out_vs_shuttle)
fwrite(scaling_reference, out_scaling)

cat("Saved IGBP WUE integrated index table:", out_by_network, "\n")
cat("Saved IGBP WUE integrated index vs Shuttle table:", out_vs_shuttle, "\n")
cat("Saved IGBP WUE integrated index scaling reference:", out_scaling, "\n")
cat("Top FLUXNET_Shuttle IWUEI classes:\n")
print(concern_dt[
  network == baseline_network,
  .(rank_IWUEI_within_network, IGBP_abbrev, IGBP_class, RGS, WUE_exposure_index, IWUEI)
][order(rank_IWUEI_within_network)])
