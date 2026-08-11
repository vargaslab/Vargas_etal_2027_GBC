# =============================================================================
# Refresh WUE columns in the native 5 km CGS parquet
#
# Purpose:
#   CGS is computed only from log_GPP and log_ET. WUE fields are carried in the
#   CGS parquet for downstream figures. After changing WUE trend settings, this
#   script replaces WUE_slope, WUE_pvalue, and WUE_slope_sig in the existing CGS
#   parquet without recalculating Mahalanobis CGS distances.
# =============================================================================

graphics.off()

suppressPackageStartupMessages({
  library(data.table)
  library(arrow)
  library(dplyr)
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
modis_parquet_dir <- file.path(base_dir, "Results", "MODIS", "df_GPP_ET_IGBP_WUE_5km_parquet")
cgs_parquet_dir <- file.path(base_dir, "Results", "CGS", "df_GPP_ET_IGBP_CGS_mahalanobis_5km_parquet")
out_summary <- file.path(base_dir, "Results", "CGS", "CGS_mahalanobis_wue_column_refresh_summary.csv")

if (!dir.exists(modis_parquet_dir)) stop("Missing MODIS parquet: ", modis_parquet_dir)
if (!dir.exists(cgs_parquet_dir)) stop("Missing CGS parquet: ", cgs_parquet_dir)

cat("Loading refreshed WUE columns from MODIS parquet...\n")
modis_wue <- arrow::open_dataset(modis_parquet_dir) |>
  dplyr::select(x, y, WUE_slope, WUE_pvalue, WUE_slope_sig) |>
  dplyr::collect()
setDT(modis_wue)

cat("Loading existing CGS parquet...\n")
cgs <- arrow::open_dataset(cgs_parquet_dir) |>
  dplyr::collect()
setDT(cgs)

required_cgs <- c("x", "y", "WUE_slope", "WUE_pvalue", "WUE_slope_sig")
missing_cgs <- setdiff(required_cgs, names(cgs))
if (length(missing_cgs)) stop("CGS parquet is missing columns: ", paste(missing_cgs, collapse = ", "))

if (anyDuplicated(modis_wue[, .(x, y)])) {
  stop("MODIS parquet contains duplicate x/y coordinates; cannot refresh WUE columns safely.")
}
if (anyDuplicated(cgs[, .(x, y)])) {
  stop("CGS parquet contains duplicate x/y coordinates; cannot refresh WUE columns safely.")
}

# Preserve the old WUE fields long enough to summarize what changed after the
# exact native-grid join.
cgs[, `:=`(
  WUE_slope_old = WUE_slope,
  WUE_pvalue_old = WUE_pvalue,
  WUE_slope_sig_old = WUE_slope_sig,
  WUE_matched = FALSE
)]

cat("Updating WUE columns by exact native-grid x/y match...\n")
cgs[
  modis_wue,
  on = .(x, y),
  `:=`(
    WUE_slope = i.WUE_slope,
    WUE_pvalue = i.WUE_pvalue,
    WUE_slope_sig = i.WUE_slope_sig,
    WUE_matched = TRUE
  )
]

changed_count <- function(old, new) {
  sum(
    (is.na(old) != is.na(new)) |
      (!is.na(old) & !is.na(new) & old != new),
    na.rm = TRUE
  )
}

# The summary is the safety report for this maintenance operation. The script
# stops before overwriting if any CGS row fails to match the refreshed MODIS grid.
summary_dt <- data.table(
  metric = c(
    "cgs_rows",
    "matched_rows",
    "unmatched_rows",
    "old_significant_wue_rows",
    "new_significant_wue_rows",
    "changed_wue_slope_rows",
    "changed_wue_pvalue_rows",
    "changed_wue_slope_sig_rows"
  ),
  value = c(
    nrow(cgs),
    sum(cgs$WUE_matched),
    sum(!cgs$WUE_matched),
    sum(is.finite(cgs$WUE_slope_sig_old)),
    sum(is.finite(cgs$WUE_slope_sig)),
    changed_count(cgs$WUE_slope_old, cgs$WUE_slope),
    changed_count(cgs$WUE_pvalue_old, cgs$WUE_pvalue),
    changed_count(cgs$WUE_slope_sig_old, cgs$WUE_slope_sig)
  )
)

if (summary_dt[metric == "unmatched_rows", value] > 0) {
  stop("Some CGS rows did not match the refreshed MODIS WUE parquet. See summary before overwriting.")
}

cgs[, c("WUE_slope_old", "WUE_pvalue_old", "WUE_slope_sig_old", "WUE_matched") := NULL]

# Write to a temporary parquet first, then move the existing dataset aside. This
# avoids leaving a partially written CGS parquet if the write fails.
tmp_dir <- paste0(cgs_parquet_dir, "_tmp_wue_refresh")
backup_dir <- paste0(cgs_parquet_dir, "_backup_before_wue_refresh")
if (dir.exists(tmp_dir)) unlink(tmp_dir, recursive = TRUE)
if (dir.exists(backup_dir)) unlink(backup_dir, recursive = TRUE)

cat("Writing refreshed CGS parquet...\n")
arrow::write_dataset(cgs, tmp_dir, format = "parquet")
if (!file.rename(cgs_parquet_dir, backup_dir)) {
  stop("Could not move existing CGS parquet to backup: ", backup_dir)
}
if (!file.rename(tmp_dir, cgs_parquet_dir)) {
  stop("Could not move refreshed CGS parquet into place: ", cgs_parquet_dir)
}

fwrite(summary_dt, out_summary)

cat("Saved refreshed CGS parquet:", cgs_parquet_dir, "\n")
cat("Backed up previous CGS parquet:", backup_dir, "\n")
cat("Saved refresh summary:", out_summary, "\n")
print(summary_dt)
