# =============================================================================
# Prepare FLUXNET site-network inputs for native MODIS 5 km workflow
#
# Purpose:
#   Reproduce the old FLUXNET_H construction logic from source site files,
#   prepare the three analysis networks used by the CGS workflow, and project
#   site coordinates from lon/lat to the native MODIS sinusoidal 5 km CRS.
#
# Outputs:
#   Results/Tables/Sites/Current_Fluxnet_all_known_sites_rebuilt.csv
#   Results/Tables/Sites/fluxnet_site_networks_clean.csv
#   Results/Tables/Sites/fluxnet_site_networks_projected_modis_5km.csv
#   Results/Tables/Sites/fluxnet_site_network_summary.csv
#   Results/Tables/Sites/append_missing_fluxnet_sites_summary.csv
#   Results/Tables/Sites/all_known_sites_selection_audit.csv
# =============================================================================

graphics.off()

suppressPackageStartupMessages({
  library(data.table)
  library(terra)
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
site_dir <- file.path(base_dir, "Data", "Site_information")
modis_ref_path <- file.path(base_dir, "Data", "MODIS", "MODIS_GPP_5km_2000_2021.tif")
out_dir <- file.path(base_dir, "Results", "Tables", "Sites")

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# -----------------------------------------------------------------------------
# Settings
# -----------------------------------------------------------------------------
input_files <- c(
  DataExplorer = "FLUXNET_data_explorer_sites.csv",
  Current = "Current_Fluxnet.csv",
  Available = "Available_FLUXNET.csv",
  FLUXNET2015 = "2015_FLUXNET.csv",
  LaThuile = "LaThuile_FLUXNET.csv",
  FLUXNET_CH4 = "FLUXNET_CH4_additional_sites.csv"
)

network_files <- data.table(
  network = c("FLUXNET_2015", "FLUXNET_Shuttle", "FLUXNET_H"),
  source_file = c(
    "2015_FLUXNET.csv",
    "Available_FLUXNET.csv",
    "Current_Fluxnet_all_known_sites_rebuilt.csv"
  )
)

source_priority <- data.table(
  source_label = names(input_files),
  source_priority = seq_along(input_files)
)

# -----------------------------------------------------------------------------
# Helpers
# -----------------------------------------------------------------------------
invalid_site_id <- function(x) {
  x0 <- trimws(as.character(x))
  is.na(x0) | x0 == "" | tolower(x0) %in% c("na", "nan", "unknown", "null")
}

decimal_digits <- function(x) {
  x0 <- trimws(as.character(x))
  x0 <- sub("[eE].*$", "", x0)
  fifelse(grepl("\\.", x0), nchar(sub("^.*\\.", "", x0)), 0L)
}

read_sites <- function(label, filename) {
  # Read source files as character first so coordinate precision and unknown IDs
  # can be audited before numeric conversion.
  path <- file.path(site_dir, filename)
  dt <- fread(path, colClasses = "character")
  required <- c("Site ID", "X_fluxnet", "Y_fluxnet")
  missing_cols <- setdiff(required, names(dt))
  if (length(missing_cols) > 0) {
    stop(filename, " is missing required columns: ", paste(missing_cols, collapse = ", "))
  }

  out <- dt[, .(
    site_id_original = trimws(as.character(`Site ID`)),
    `Site ID` = trimws(as.character(`Site ID`)),
    X_fluxnet_original = trimws(as.character(X_fluxnet)),
    Y_fluxnet_original = trimws(as.character(Y_fluxnet)),
    X_fluxnet = suppressWarnings(as.numeric(X_fluxnet)),
    Y_fluxnet = suppressWarnings(as.numeric(Y_fluxnet))
  )]
  out <- out[is.finite(X_fluxnet) & is.finite(Y_fluxnet)]
  out[, source_file := filename]
  out[, source_label := label]
  out[, row_in_source := seq_len(.N)]
  out[, coordinate_precision := decimal_digits(X_fluxnet_original) + decimal_digits(Y_fluxnet_original)]
  out[]
}

standardize_site_coords <- function(dt, network) {
  # Return a consistent schema for all network files before binding them.
  out <- copy(dt)
  setnames(out, c("Site ID", "X_fluxnet", "Y_fluxnet"), c("Site_ID", "X_fluxnet", "Y_fluxnet"))
  out[, `:=`(
    Site_ID = trimws(as.character(Site_ID)),
    X_fluxnet = as.numeric(X_fluxnet),
    Y_fluxnet = as.numeric(Y_fluxnet)
  )]
  out <- out[!invalid_site_id(Site_ID) & is.finite(X_fluxnet) & is.finite(Y_fluxnet)]

  # Project convention from the old workflow: X_fluxnet stores latitude and
  # Y_fluxnet stores longitude for these site tables.
  out[, `:=`(
    lat = X_fluxnet,
    lon = Y_fluxnet,
    network = network
  )]
  out[, lon := ((lon + 180) %% 360) - 180]
  out <- unique(out[, .(network, Site_ID, lon, lat, X_fluxnet, Y_fluxnet)], by = c("network", "Site_ID"))
  out[order(network, Site_ID)]
}

project_to_modis <- function(site_dt, modis_ref_path) {
  # CGS matching happens in native MODIS coordinates, so store projected x/y
  # alongside the original lon/lat.
  if (!file.exists(modis_ref_path)) {
    stop("Missing MODIS reference raster for CRS projection: ", modis_ref_path)
  }
  modis <- rast(modis_ref_path)
  pts <- vect(site_dt, geom = c("lon", "lat"), crs = "EPSG:4326")
  pts_modis <- project(pts, crs(modis))
  xy <- as.data.table(crds(pts_modis))
  setnames(xy, c("x", "y"), c("modis_x", "modis_y"))
  cbind(copy(site_dt), xy)
}

# -----------------------------------------------------------------------------
# Rebuild FLUXNET_H with old append-missing-sites logic
# -----------------------------------------------------------------------------
tables <- Map(read_sites, names(input_files), input_files)
all_sites <- rbindlist(tables, use.names = TRUE)
all_sites <- merge(all_sites, source_priority, by = "source_label", all.x = TRUE, sort = FALSE)

named_lookup <- all_sites[!invalid_site_id(`Site ID`)]
explorer_unknown <- all_sites[source_label == "DataExplorer" & invalid_site_id(`Site ID`)]
unknown_resolution <- data.table()

if (nrow(explorer_unknown) > 0) {
  # Old workflow logic: recover missing Data Explorer site IDs by exact/near
  # coordinate matches to named sources; otherwise assign a synthetic ID so the
  # row remains auditable.
  resolution_rows <- vector("list", nrow(explorer_unknown))
  for (i in seq_len(nrow(explorer_unknown))) {
    row <- explorer_unknown[i]
    candidates <- named_lookup[
      ,
      .(
        `Site ID`,
        matched_source_label = source_label,
        matched_source_file = source_file,
        matched_X_fluxnet = X_fluxnet,
        matched_Y_fluxnet = Y_fluxnet,
        distance_deg = sqrt((X_fluxnet - row$X_fluxnet)^2 + (Y_fluxnet - row$Y_fluxnet)^2)
      )
    ][order(distance_deg)]

    if (nrow(candidates) > 0 && candidates$distance_deg[1] <= 2e-4) {
      resolved_id <- candidates$`Site ID`[1]
      resolution <- "coordinate_match"
      match_info <- candidates[1]
    } else {
      resolved_id <- sprintf("UNKNOWN_EXPLORER_%03d", i)
      resolution <- "synthetic_id"
      match_info <- data.table(
        `Site ID` = NA_character_,
        matched_source_label = NA_character_,
        matched_source_file = NA_character_,
        matched_X_fluxnet = NA_real_,
        matched_Y_fluxnet = NA_real_,
        distance_deg = NA_real_
      )
    }

    all_sites[source_label == "DataExplorer" & row_in_source == row$row_in_source, `Site ID` := resolved_id]
    resolution_rows[[i]] <- data.table(
      row_in_source = row$row_in_source,
      original_site_id = row$site_id_original,
      resolved_site_id = resolved_id,
      X_fluxnet = row$X_fluxnet,
      Y_fluxnet = row$Y_fluxnet,
      resolution = resolution,
      matched_source_label = match_info$matched_source_label,
      matched_source_file = match_info$matched_source_file,
      matched_site_id = match_info$`Site ID`,
      matched_X_fluxnet = match_info$matched_X_fluxnet,
      matched_Y_fluxnet = match_info$matched_Y_fluxnet,
      distance_deg = match_info$distance_deg
    )
  }
  unknown_resolution <- rbindlist(resolution_rows, use.names = TRUE)
}

all_sites <- all_sites[!invalid_site_id(`Site ID`)]

chosen_sites <- all_sites[
  ,
  {
    # Prefer Data Explorer coordinates when available, then choose the most
    # precise coordinate record from the remaining sources.
    if (any(source_label == "DataExplorer")) {
      .SD[source_label == "DataExplorer"][order(-coordinate_precision, source_priority, row_in_source)][1]
    } else {
      .SD[order(-coordinate_precision, source_priority, row_in_source)][1]
    }
  },
  by = `Site ID`
]

chosen_sites <- chosen_sites[order(`Site ID`)]
rebuilt_h <- chosen_sites[, .(`Site ID`, X_fluxnet, Y_fluxnet)]
rebuilt_h[, n := seq_len(.N)]
setcolorder(rebuilt_h, c("n", "Site ID", "X_fluxnet", "Y_fluxnet"))

selection_audit <- chosen_sites[
  ,
  .(
    selected_source_label = source_label,
    selected_source_file = source_file,
    `Site ID`,
    X_fluxnet,
    Y_fluxnet,
    coordinate_precision,
    site_id_original
  )
][order(`Site ID`)]

summary_report <- data.table(
  metric = c(
    "Data Explorer original rows",
    "Data Explorer rows with unknown Site ID",
    "Data Explorer unknown rows resolved by coordinate match",
    "Data Explorer unknown rows assigned synthetic IDs",
    "Data Explorer unique Site IDs after unknown handling",
    "Current unique Site IDs",
    "Available unique Site IDs",
    "2015 unique Site IDs",
    "LaThuile unique Site IDs",
    "Final combined unique Site IDs",
    "Final combined rows"
  ),
  value = c(
    nrow(tables$DataExplorer),
    nrow(explorer_unknown),
    if (nrow(unknown_resolution)) nrow(unknown_resolution[resolution == "coordinate_match"]) else 0L,
    if (nrow(unknown_resolution)) nrow(unknown_resolution[resolution == "synthetic_id"]) else 0L,
    uniqueN(all_sites[source_label == "DataExplorer", `Site ID`]),
    uniqueN(all_sites[source_label == "Current", `Site ID`]),
    uniqueN(all_sites[source_label == "Available", `Site ID`]),
    uniqueN(all_sites[source_label == "FLUXNET2015", `Site ID`]),
    uniqueN(all_sites[source_label == "LaThuile", `Site ID`]),
    uniqueN(rebuilt_h$`Site ID`),
    nrow(rebuilt_h)
  )
)

# -----------------------------------------------------------------------------
# Prepare three analysis networks
# -----------------------------------------------------------------------------
rebuilt_h_path <- file.path(out_dir, "Current_Fluxnet_all_known_sites_rebuilt.csv")
fwrite(rebuilt_h, rebuilt_h_path)

network_tables <- lapply(seq_len(nrow(network_files)), function(i) {
  # Build the three analysis networks from their project-specific source files.
  network <- network_files$network[i]
  source_file <- network_files$source_file[i]
  path <- if (source_file == basename(rebuilt_h_path)) rebuilt_h_path else file.path(site_dir, source_file)
  standardize_site_coords(fread(path), network)
})

site_networks <- rbindlist(network_tables, use.names = TRUE)
site_networks_projected <- project_to_modis(site_networks, modis_ref_path)

network_summary <- site_networks_projected[
  ,
  .(
    n_sites = .N,
    n_unique_site_ids = uniqueN(Site_ID),
    min_lon = min(lon, na.rm = TRUE),
    max_lon = max(lon, na.rm = TRUE),
    min_lat = min(lat, na.rm = TRUE),
    max_lat = max(lat, na.rm = TRUE),
    min_modis_x = min(modis_x, na.rm = TRUE),
    max_modis_x = max(modis_x, na.rm = TRUE),
    min_modis_y = min(modis_y, na.rm = TRUE),
    max_modis_y = max(modis_y, na.rm = TRUE)
  ),
  by = network
][order(network)]

# -----------------------------------------------------------------------------
# Save audits and clean site-network tables
# -----------------------------------------------------------------------------
fwrite(selection_audit, file.path(out_dir, "all_known_sites_selection_audit.csv"))
fwrite(unknown_resolution, file.path(out_dir, "data_explorer_unknown_site_id_resolution.csv"))
fwrite(summary_report, file.path(out_dir, "append_missing_fluxnet_sites_summary.csv"))
fwrite(site_networks, file.path(out_dir, "fluxnet_site_networks_clean.csv"))
fwrite(site_networks_projected, file.path(out_dir, "fluxnet_site_networks_projected_modis_5km.csv"))
fwrite(network_summary, file.path(out_dir, "fluxnet_site_network_summary.csv"))

cat("Saved rebuilt FLUXNET_H:", rebuilt_h_path, "\n")
cat("Saved clean site networks:", file.path(out_dir, "fluxnet_site_networks_clean.csv"), "\n")
cat("Saved MODIS-projected site networks:", file.path(out_dir, "fluxnet_site_networks_projected_modis_5km.csv"), "\n")
cat("Saved network summary:", file.path(out_dir, "fluxnet_site_network_summary.csv"), "\n")
print(summary_report)
print(network_summary)
