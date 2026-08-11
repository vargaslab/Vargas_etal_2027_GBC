# =============================================================================
# Build native 5 km MODIS environmental grid parquet
#
# Purpose:
#   Convert native MODIS 5 km benchmark rasters into a filtered parquet grid for
#   CGS and downstream WUE analyses. GPP, ET, and WUE products remain on the full
#   native GPP/ET grid. IGBP is attached only where the GPP/ET cell centroid falls
#   inside a matching IGBP cell in the native MODIS sinusoidal projection.
#
# Inputs:
#   Data/MODIS/MODIS_GPP_5km_2000_2021.tif
#   Data/MODIS/MODIS_ET_5km_2000_2021.tif
#   Data/MODIS/MODIS_WUE_Slope_5km_2000_2021.tif
#   Data/MODIS/MODIS_WUE_Pvalue_5km_2000_2021.tif
#   Data/MODIS/MODIS_WUE_SlopeSig_p005_5km_2000_2021.tif
#   Data/MODIS/MCD12Q1_IGBP_LongTermMode_MODIS_5kmGrid_lat60S_84N_2001_2024.tif
#
# Outputs:
#   Results/MODIS/df_GPP_ET_IGBP_WUE_5km_parquet
#   Results/MODIS/df_GPP_ET_IGBP_WUE_5km_summary.csv
#   Results/MODIS/df_GPP_ET_IGBP_WUE_5km_igbp_summary.csv
# =============================================================================

graphics.off()

suppressPackageStartupMessages({
  library(data.table)
  library(terra)
  library(arrow)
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
modis_dir <- file.path(base_dir, "Data", "MODIS")
out_dir <- file.path(base_dir, "Results", "MODIS")

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

gpp_path <- file.path(modis_dir, "MODIS_GPP_5km_2000_2021.tif")
et_path <- file.path(modis_dir, "MODIS_ET_5km_2000_2021.tif")
igbp_path <- file.path(modis_dir, "MCD12Q1_IGBP_LongTermMode_MODIS_5kmGrid_lat60S_84N_2001_2024.tif")
wue_slope_path <- file.path(modis_dir, "MODIS_WUE_Slope_5km_2000_2021.tif")
wue_pvalue_path <- file.path(modis_dir, "MODIS_WUE_Pvalue_5km_2000_2021.tif")
wue_slope_sig_path <- file.path(modis_dir, "MODIS_WUE_SlopeSig_p005_5km_2000_2021.tif")

out_parquet <- file.path(out_dir, "df_GPP_ET_IGBP_WUE_5km_parquet")
out_summary <- file.path(out_dir, "df_GPP_ET_IGBP_WUE_5km_summary.csv")
out_igbp_summary <- file.path(out_dir, "df_GPP_ET_IGBP_WUE_5km_igbp_summary.csv")
terra_tmp_dir <- file.path(out_dir, "terra_tmp")

# -----------------------------------------------------------------------------
# Settings
# -----------------------------------------------------------------------------
dir.create(terra_tmp_dir, recursive = TRUE, showWarnings = FALSE)
terraOptions(progress = 1, memfrac = 0.7, tempdir = terra_tmp_dir)

rows_per_chunk <- 120L
valid_igbp_codes <- 1:16
gpp_min <- 0
gpp_max <- 6
et_min <- 0

igbp_lookup <- data.table(
  IGBP_code = 0:16,
  IGBP_abbrev = c(
    "UNC",
    "ENF",
    "EBF",
    "DNF",
    "DBF",
    "MF",
    "CSH",
    "OSH",
    "WSA",
    "SAV",
    "GRA",
    "WET",
    "CRO",
    "URB",
    "CNV",
    "SNO",
    "BAR"
  ),
  IGBP_class = c(
    "Unclassified",
    "Evergreen Needleleaf Forests",
    "Evergreen Broadleaf Forests",
    "Deciduous Needleleaf Forests",
    "Deciduous Broadleaf Forests",
    "Mixed Forests",
    "Closed Shrublands",
    "Open Shrublands",
    "Woody Savannas",
    "Savannas",
    "Grasslands",
    "Permanent Wetlands",
    "Croplands",
    "Urban and Built-up",
    "Cropland/Natural Vegetation Mosaics",
    "Permanent Snow and Ice",
    "Barren"
  ),
  IGBP_colour = c(
    NA_character_,
    "#05450A",
    "#086A10",
    "#54A708",
    "#78D203",
    "#009900",
    "#C6B044",
    "#DCD159",
    "#DADE48",
    "#FBFF13",
    "#B6FF05",
    "#27FF87",
    "#C24F44",
    "#A5A5A5",
    "#FF6D4C",
    "#69FFF8",
    "#F9FFA4"
  )
)

# -----------------------------------------------------------------------------
# Helpers
# -----------------------------------------------------------------------------
require_files <- function(paths) {
  missing <- paths[!file.exists(paths)]
  if (length(missing) > 0) {
    stop("Missing required files:\n", paste(missing, collapse = "\n"))
  }
}

check_same_grid <- function(rasters) {
  # GPP, ET, and WUE products were derived on the same native grid. Stop early
  # if any cached product has drifted in extent/resolution/CRS.
  ref <- rasters[[1]]
  ok <- vapply(
    rasters[-1],
    function(r) terra::compareGeom(ref, r, stopOnError = FALSE),
    logical(1)
  )
  if (!all(ok)) {
    stop("GPP, ET, and WUE rasters do not share the same native grid.")
  }
}

weighted_mean <- function(x, w) {
  ok <- is.finite(x) & is.finite(w) & w > 0
  sum(x[ok] * w[ok]) / sum(w[ok])
}

# -----------------------------------------------------------------------------
# Load rasters and validate geometry
# -----------------------------------------------------------------------------
require_files(c(gpp_path, et_path, igbp_path, wue_slope_path, wue_pvalue_path, wue_slope_sig_path))

gpp <- rast(gpp_path)
et <- rast(et_path)
wue_slope <- rast(wue_slope_path)
wue_pvalue <- rast(wue_pvalue_path)
wue_slope_sig <- rast(wue_slope_sig_path)
igbp <- rast(igbp_path)

check_same_grid(list(gpp, et, wue_slope, wue_pvalue, wue_slope_sig))

names(gpp) <- "GPP"
names(et) <- "ET"
names(wue_slope) <- "WUE_slope"
names(wue_pvalue) <- "WUE_pvalue"
names(wue_slope_sig) <- "WUE_slope_sig"
names(igbp) <- "IGBP_code"

benchmark <- c(gpp, et, wue_slope, wue_pvalue, wue_slope_sig)
n_rows <- nrow(benchmark)
n_cols <- ncol(benchmark)
cell_area <- prod(res(benchmark))

# -----------------------------------------------------------------------------
# Chunked raster-to-parquet conversion
# -----------------------------------------------------------------------------
if (dir.exists(out_parquet)) {
  unlink(out_parquet, recursive = TRUE)
}
dir.create(out_parquet, recursive = TRUE, showWarnings = FALSE)

chunk_summaries <- list()
igbp_summaries <- list()

terra::readStart(benchmark)
on.exit(terra::readStop(benchmark), add = TRUE)

# Process row blocks to avoid loading the full global 5 km stack into memory.
chunk_id <- 0L
for (row_start in seq.int(1L, n_rows, by = rows_per_chunk)) {
  n_block <- min(rows_per_chunk, n_rows - row_start + 1L)
  row_end <- row_start + n_block - 1L
  chunk_id <- chunk_id + 1L

  message("Processing rows ", row_start, "-", row_end, " of ", n_rows)

  vals <- as.data.table(terra::readValues(
    benchmark,
    row = row_start,
    nrows = n_block,
    dataframe = TRUE
  ))

  row_ids <- rep(row_start:row_end, each = n_cols)
  col_ids <- rep(seq_len(n_cols), times = n_block)
  cells <- (row_ids - 1L) * n_cols + col_ids
  xy <- as.data.table(xyFromCell(benchmark, cells))
  setnames(xy, c("x", "y"))

  dt <- cbind(xy, vals)
  dt[, cell := cells]

  # Attach IGBP by extracting the long-term mode value at each GPP/ET centroid.
  # No reprojection or resampling is performed.
  igbp_vals <- terra::extract(igbp, as.matrix(dt[, .(x, y)]))
  igbp_col <- setdiff(names(igbp_vals), "ID")[1]
  dt[, IGBP_code := as.integer(round(igbp_vals[[igbp_col]]))]

  # Keep valid land-like MODIS cells for the environmental benchmark. The GPP
  # upper bound removes extreme/unphysical values before log transformation.
  dt <- dt[
    is.finite(x) &
      is.finite(y) &
      is.finite(GPP) &
      is.finite(ET) &
      GPP > gpp_min &
      GPP < gpp_max &
      ET > et_min
  ]

  if (nrow(dt) == 0L) {
    next
  }

  dt <- merge(dt, igbp_lookup, by = "IGBP_code", all.x = TRUE, sort = FALSE)
  dt[, `:=`(
    # CGS uses log1p-transformed GPP and ET to reduce skew while retaining zeros
    # if any survive filtering.
    log_GPP = log1p(GPP),
    log_ET = log1p(ET),
    cell_area_m2 = cell_area,
    has_IGBP_match = IGBP_code %in% valid_igbp_codes
  )]

  setcolorder(
    dt,
    c(
      "cell", "x", "y",
      "GPP", "ET",
      "IGBP_code", "IGBP_abbrev", "IGBP_class", "IGBP_colour", "has_IGBP_match",
      "log_GPP", "log_ET", "cell_area_m2",
      "WUE_slope", "WUE_pvalue", "WUE_slope_sig"
    )
  )

  chunk_summaries[[chunk_id]] <- dt[
    ,
    .(
      n_cells = .N,
      n_igbp_matched = sum(has_IGBP_match, na.rm = TRUE),
      min_GPP = min(GPP, na.rm = TRUE),
      max_GPP = max(GPP, na.rm = TRUE),
      min_ET = min(ET, na.rm = TRUE),
      max_ET = max(ET, na.rm = TRUE),
      min_x = min(x, na.rm = TRUE),
      max_x = max(x, na.rm = TRUE),
      min_y = min(y, na.rm = TRUE),
      max_y = max(y, na.rm = TRUE)
    )
  ]

  igbp_summaries[[chunk_id]] <- dt[
    has_IGBP_match == TRUE,
    .(
      n_cells = .N,
      area_m2 = sum(cell_area_m2, na.rm = TRUE),
      mean_GPP = weighted_mean(GPP, cell_area_m2),
      mean_ET = weighted_mean(ET, cell_area_m2)
    ),
    by = .(IGBP_code, IGBP_abbrev, IGBP_class, IGBP_colour)
  ]

  # Write one parquet file per chunk; downstream arrow::open_dataset reads them
  # as a single dataset.
  arrow::write_parquet(dt, file.path(out_parquet, sprintf("part-%05d.parquet", chunk_id)))

  rm(vals, xy, dt, igbp_vals)
  gc(FALSE)
}

# -----------------------------------------------------------------------------
# Summaries
# -----------------------------------------------------------------------------
summary_chunks <- rbindlist(chunk_summaries, use.names = TRUE, fill = TRUE)

summary_table <- data.table(
  metric = c(
    "output_rows",
    "rows_with_IGBP_match",
    "rows_without_IGBP_match",
    "unique_IGBP_classes",
    "min_GPP",
    "max_GPP",
    "min_ET",
    "max_ET",
    "min_x",
    "max_x",
    "min_y",
    "max_y",
    "native_cell_area_m2"
  ),
  value = c(
    sum(summary_chunks$n_cells, na.rm = TRUE),
    sum(summary_chunks$n_igbp_matched, na.rm = TRUE),
    sum(summary_chunks$n_cells - summary_chunks$n_igbp_matched, na.rm = TRUE),
    NA_real_,
    min(summary_chunks$min_GPP, na.rm = TRUE),
    max(summary_chunks$max_GPP, na.rm = TRUE),
    min(summary_chunks$min_ET, na.rm = TRUE),
    max(summary_chunks$max_ET, na.rm = TRUE),
    min(summary_chunks$min_x, na.rm = TRUE),
    max(summary_chunks$max_x, na.rm = TRUE),
    min(summary_chunks$min_y, na.rm = TRUE),
    max(summary_chunks$max_y, na.rm = TRUE),
    cell_area
  )
)

igbp_summary_raw <- rbindlist(igbp_summaries, use.names = TRUE, fill = TRUE)
# Collapse chunk-level IGBP summaries into project-level class summaries.
igbp_summary <- igbp_summary_raw[
  ,
  .(
    n_cells = sum(n_cells, na.rm = TRUE),
    area_m2 = sum(area_m2, na.rm = TRUE),
    mean_GPP = weighted_mean(mean_GPP, area_m2),
    mean_ET = weighted_mean(mean_ET, area_m2)
  ),
  by = .(IGBP_code, IGBP_abbrev, IGBP_class, IGBP_colour)
][order(IGBP_code)]

summary_table[metric == "unique_IGBP_classes", value := uniqueN(igbp_summary$IGBP_code)]

fwrite(summary_table, out_summary)
fwrite(igbp_summary, out_igbp_summary)

cat("Saved native MODIS grid parquet:", out_parquet, "\n")
cat("Saved summary:", out_summary, "\n")
cat("Saved IGBP summary:", out_igbp_summary, "\n")
print(summary_table)
print(igbp_summary)
