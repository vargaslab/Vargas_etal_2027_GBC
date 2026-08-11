# =============================================================================
# Ordered workflow runner
#
# Purpose:
#   Provide one explicit dependency order for the reorganized V2 workflow. Run
#   with no arguments to print the available stages. Run one or more stages by
#   passing their names, e.g.:
#
#     Rscript Code/99_qc/01_run_workflow.R inputs core_metrics
#
# Notes:
#   Some stages are computationally expensive. This script intentionally runs
#   only the stages requested on the command line.
# =============================================================================

graphics.off()

runner_args <- commandArgs(trailingOnly = FALSE)
runner_file <- grep("^--file=", runner_args, value = TRUE)
if (!length(runner_file)) {
  stop("Run this script with Rscript so it can locate the project config.")
}
runner_dir <- dirname(normalizePath(sub("^--file=", "", runner_file[1]), mustWork = TRUE))
source(file.path(dirname(runner_dir), "00_config", "00_project_paths_and_settings.R"))
base_dir <- project_root
setwd(base_dir)

workflow <- list(
  inputs = c(
    "Code/01_inputs/00_build_modis_benchmark_rasters.R",
    "Code/01_inputs/01_build_modis_grid_parquet.R",
    "Code/01_inputs/02_prepare_fluxnet_site_networks.R",
    "Code/01_inputs/03_build_terraclimate_sigma_departure.R"
  ),
  core_metrics = c(
    "Code/02_core_metrics/00_compute_cgs_mahalanobis.R",
    "Code/02_core_metrics/01_update_cgs_wue_columns.R",
    "Code/02_core_metrics/02_summarize_igbp_representation_gap.R",
    "Code/02_core_metrics/03_summarize_igbp_wue_integrated_index.R",
    "Code/02_core_metrics/04_summarize_continent_igbp_rgs_iwuei.R",
    "Code/02_core_metrics/05_summarize_igbp_sigma_departure_icdi.R"
  ),
  figure_data = c(
    "Code/03_figure_data/00_prepare_figure2_copula_gpp_et_data.R",
    "Code/03_figure_data/01_prepare_figure4_wue_trend_representation.R",
    "Code/03_figure_data/02_prepare_figure4_sigma_representation.R"
  ),
  figures_main = c(
    "Code/04_figures_main/00_figure1_fluxnet_network_distribution.R",
    "Code/04_figures_main/01_figure2_copula_gpp_et_difference.R",
    "Code/04_figures_main/02_figure3_cgs_mahalanobis_maps.R",
    "Code/04_figures_main/03_figure4_wue_trend_representation.R",
    "Code/04_figures_main/04_figure5_sigma_climate_departure_representation.R",
    "Code/04_figures_main/05_figure6_igbp_iwuei_icdi_synthesis.R"
  ),
  figures_supplementary = c(
    "Code/05_figures_supplementary/00_supplementary_figure1_cdf_modis_networks.R",
    "Code/05_figures_supplementary/01_supplementary_figure2_copula_gpp_et_density.R",
    "Code/05_figures_supplementary/02_supplementary_figure3_cgs_relative_to_shuttle.R",
    "Code/05_figures_supplementary/03_supplementary_figure4_wue_cgs_synthesis.R",
    "Code/05_figures_supplementary/04_supplementary_figure5_igbp_representation_gap_components.R",
    "Code/05_figures_supplementary/05_supplementary_figure6_igbp_representation_gap.R"
  ),
  qc = c(
    "Code/99_qc/00_checkpoint_workflow_audit.R"
  )
)

args <- commandArgs(trailingOnly = TRUE)
if (!length(args)) {
  cat("Available workflow stages:\n")
  for (stage in names(workflow)) {
    cat("  ", stage, "\n", sep = "")
    cat("    ", paste(workflow[[stage]], collapse = "\n    "), "\n", sep = "")
  }
  quit(status = 0)
}

unknown <- setdiff(args, names(workflow))
if (length(unknown)) {
  stop("Unknown workflow stage(s): ", paste(unknown, collapse = ", "))
}

for (stage in args) {
  cat("=== Running stage:", stage, "===\n")
  for (script in workflow[[stage]]) {
    script_path <- file.path(base_dir, script)
    if (!file.exists(script_path)) stop("Missing workflow script: ", script_path)
    cat("Running ", script, "\n", sep = "")
    status <- system2("Rscript", script_path)
    if (!identical(status, 0L)) {
      stop("Workflow script failed: ", script)
    }
  }
}
