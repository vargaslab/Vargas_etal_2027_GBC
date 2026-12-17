# =============================================================================
# Shared project paths and workflow settings
#
# Purpose:
#   Centralize settings that define the revised V2 workflow. Scripts may still
#   declare local plotting options, but scientific parameters that affect data
#   products should be kept consistent with this file.
# =============================================================================

find_project_root <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- grep("^--file=", args, value = TRUE)
  candidates <- c(
    if (length(file_arg)) dirname(normalizePath(sub("^--file=", "", file_arg[1]), mustWork = TRUE)),
    normalizePath(getwd(), mustWork = TRUE)
  )

  # Walk upward from the script location and working directory until the project
  # root is found. This makes scripts runnable from any Code subfolder.
  expanded <- unique(unlist(lapply(candidates, function(path) {
    out <- character()
    current <- normalizePath(path, mustWork = TRUE)
    repeat {
      out <- c(out, current)
      parent <- dirname(current)
      if (identical(parent, current)) break
      current <- parent
    }
    out
  })))

  hit <- expanded[
    dir.exists(file.path(expanded, "Code")) &
      dir.exists(file.path(expanded, "Data"))
  ]
  if (!length(hit)) {
    stop("Could not find project root. Run from the project root or use Rscript Code/<group>/<script>.R.")
  }
  hit[1]
}

project_root <- find_project_root()

path_data <- file.path(project_root, "Data")
path_results <- file.path(project_root, "Results")
path_code <- file.path(project_root, "Code")

path_modis_data <- file.path(path_data, "MODIS")
path_site_data <- file.path(path_data, "Site_information")
path_terraclimate_data <- file.path(path_data, "TerraClimate")

path_modis_results <- file.path(path_results, "MODIS")
path_cgs_results <- file.path(path_results, "CGS")
path_igbp_tables <- file.path(path_results, "Tables", "IGBP")
path_site_tables <- file.path(path_results, "Tables", "Sites")
path_figures_main <- file.path(path_results, "Figures_main")
path_figures_supplementary <- file.path(path_results, "Figures_supplementary")
path_figure4_results <- file.path(path_results, "Figure4")

wue_trend_years <- 2000:2021
et_threshold_mm_yr <- 50
min_years_for_wue_slope <- 16L
wue_p_sig <- 0.05

n_ks_simulations <- 10000L
n_tv_simulations <- 10000L
n_bootstrap_resamples <- 10000L
bootstrap_block_deg <- 5

retained_igbp_codes <- c(1:12, 14)
baseline_network <- "FLUXNET_Shuttle"
comparison_networks <- c("FLUXNET_2015", "FLUXNET_H")
network_order <- c("FLUXNET_2015", "FLUXNET_Shuttle", "FLUXNET_H")

lat_min_analysis <- -60
lat_max_modis <- 84

# Final deposited data. Keep all ten files together in this directory.
path_zenodo <- file.path(path_data, "Zenodo")
zenodo_file <- function(filename) {
  p <- file.path(path_zenodo, filename)
  if (!file.exists(p)) stop("Missing deposited data file: ", p,
    ". Place the Zenodo files in Data/Zenodo; see Data/README.md.")
  p
}
