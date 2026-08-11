# =============================================================================
# Workflow checkpoint audit
#
# Purpose:
#   Run lightweight reproducibility checks for the revised V2 workflow without
#   recomputing the expensive raster and Mahalanobis products.
#
# Output:
#   - Results/Tables/workflow_checkpoint_audit.csv
# =============================================================================

graphics.off()

suppressPackageStartupMessages({
  library(data.table)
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
code_dir <- file.path(base_dir, "Code")
results_dir <- file.path(base_dir, "Results")
audit_path <- file.path(results_dir, "Tables", "workflow_checkpoint_audit.csv")
dir.create(dirname(audit_path), recursive = TRUE, showWarnings = FALSE)

checks <- data.table(
  check = character(),
  status = character(),
  detail = character()
)

add_check <- function(check, ok, detail = "") {
  # Store every validation as a row so the audit can be inspected as a CSV.
  checks <<- rbind(
    checks,
    data.table(
      check = check,
      status = if (isTRUE(ok)) "PASS" else "FAIL",
      detail = as.character(detail)
    )
  )
}

read_script <- function(path) {
  paste(readLines(file.path(base_dir, path), warn = FALSE), collapse = "\n")
}

active_scripts <- list.files(code_dir, pattern = "[.]R$", recursive = TRUE, full.names = TRUE)
active_scripts <- active_scripts[!grepl(paste0(.Platform$file.sep, "Old_codes", .Platform$file.sep), active_scripts)]

# First gate: all active scripts should be syntactically valid before checking
# scientific settings or output tables.
parse_errors <- character()
for (script in active_scripts) {
  ok <- tryCatch({
    parse(script)
    TRUE
  }, error = function(e) {
    parse_errors <<- c(parse_errors, paste(basename(script), conditionMessage(e), sep = ": "))
    FALSE
  })
  invisible(ok)
}
add_check(
  "All active Code/*.R scripts parse",
  length(parse_errors) == 0,
  if (length(parse_errors)) paste(parse_errors, collapse = " | ") else paste(length(active_scripts), "scripts")
)

legacy_search_scripts <- active_scripts[basename(active_scripts) != "00_checkpoint_workflow_audit.R"]
all_active_text <- paste(vapply(legacy_search_scripts, function(p) paste(readLines(p, warn = FALSE), collapse = "\n"), character(1)), collapse = "\n")
legacy_hits <- gregexpr("\\b(Gini|gini|IWUES|IDS|CNM)\\b", all_active_text, perl = TRUE)[[1]]
add_check(
  "No legacy Gini/IWUES/IDS/CNM tokens in active scripts",
  legacy_hits[1] == -1,
  if (legacy_hits[1] == -1) "Active scripts only; Old_codes excluded" else "Legacy token found in active Code/*.R"
)

script00 <- read_script("Code/01_inputs/00_build_modis_benchmark_rasters.R")
# These are the WUE trend settings agreed for the revised 5 km MODIS workflow.
add_check("MODIS WUE trend years are 2000:2021", grepl("wue_trend_years\\s*<-\\s*2000:2021", script00), "")
add_check("MODIS ET threshold is 50 mm/yr", grepl("et_threshold\\s*<-\\s*50", script00), "")
add_check("MODIS WUE slope requires 16 years", grepl("min_years_for_slope\\s*<-\\s*16L?", script00), "")

script03s <- read_script("Code/05_figures_supplementary/00_supplementary_figure1_cdf_modis_networks.R")
script04 <- read_script("Code/03_figure_data/00_prepare_figure2_copula_gpp_et_data.R")
script10 <- read_script("Code/03_figure_data/01_prepare_figure4_wue_trend_representation.R")
script12 <- read_script("Code/03_figure_data/02_prepare_figure4_sigma_representation.R")
script14 <- read_script("Code/05_figures_supplementary/03_supplementary_figure4_wue_cgs_synthesis.R")
add_check("Supplementary Figure 1 uses 10000 KS simulations", grepl("n_ks_simulations\\s*<-\\s*10000L?", script03s), "")
add_check("Figure 2 uses 10000 TV simulations", grepl("n_tv_simulations\\s*<-\\s*10000L?", script04), "")
add_check("Figure 4 WUE bootstrap uses 10000 resamples", grepl("n_boot\\s*<-\\s*10000L?", script10), "")
add_check("Figure 5 climate bootstrap uses 10000 resamples", grepl("n_boot\\s*<-\\s*10000L?", script12), "")
add_check("Supplementary Figure 4 bootstrap uses 10000 resamples", grepl("n_boot\\s*<-\\s*10000L?", script14), "")

for (script_name in c(
  "Code/02_core_metrics/02_summarize_igbp_representation_gap.R",
  "Code/02_core_metrics/03_summarize_igbp_wue_integrated_index.R",
  "Code/02_core_metrics/04_summarize_continent_igbp_rgs_iwuei.R",
  "Code/02_core_metrics/05_summarize_igbp_sigma_departure_icdi.R"
)) {
  txt <- read_script(script_name)
  add_check(
    paste(basename(script_name), "retains IGBP 1:12 and 14"),
    grepl("retained_igbp_codes\\s*<-\\s*c\\(1:12,\\s*14\\)", txt),
    ""
  )
}

expected_outputs <- file.path(base_dir, c(
  "Results/MODIS/MODIS_benchmark_5km_2000_2021_summary.csv",
  "Results/MODIS/df_GPP_ET_IGBP_WUE_5km_summary.csv",
  "Results/CGS/CGS_mahalanobis_summary.csv",
  "Results/Tables/Sites/fluxnet_site_networks_projected_modis_5km.csv",
  "Results/Figures_main/Figure1_FLUXNET_geography_climate_latitude.tiff",
  "Results/Figures_main/Figure1_FLUXNET_geography_climate_latitude.png",
  "Results/Figures_main/Figure2_MODIS_network_copula_GPP_ET_difference.tiff",
  "Results/Figures_main/Figure2_MODIS_network_copula_GPP_ET_difference.png",
  "Results/Figures_main/Figure3_CGS_mahalanobis_maps.tiff",
  "Results/Figures_main/Figure3_CGS_mahalanobis_maps.png",
  "Results/Figures_main/Figure4_WUE_trend_representation.tiff",
  "Results/Figures_main/Figure4_WUE_trend_representation.png",
  "Results/Figures_main/Figure5_sigma_climate_departure_representation.tiff",
  "Results/Figures_main/Figure5_sigma_climate_departure_representation.png",
  "Results/Figures_main/Figure6_IGBP_IWUEI_ICDI_synthesis.tiff",
  "Results/Figures_main/Figure6_IGBP_IWUEI_ICDI_synthesis.png",
  "Results/Figures_supplementary/Supplementary_Figure1_MODIS_network_CDFs_GPP_ET.tiff",
  "Results/Figures_supplementary/Supplementary_Figure1_MODIS_network_CDFs_GPP_ET.png",
  "Results/Figures_supplementary/Supplementary_Figure2_MODIS_network_copula_GPP_ET_density.tiff",
  "Results/Figures_supplementary/Supplementary_Figure2_MODIS_network_copula_GPP_ET_density.png",
  "Results/Figures_supplementary/Supplementary_Figure3_CGS_relative_to_FLUXNET_Shuttle.tiff",
  "Results/Figures_supplementary/Supplementary_Figure3_CGS_relative_to_FLUXNET_Shuttle.png",
  "Results/Figures_supplementary/Supplementary_Figure4_WUE_CGS_pixel_networks.tiff",
  "Results/Figures_supplementary/Supplementary_Figure4_WUE_CGS_pixel_networks.png",
  "Results/Figures_supplementary/Supplementary_Figure5_IGBP_representation_gap_components.tiff",
  "Results/Figures_supplementary/Supplementary_Figure5_IGBP_representation_gap_components.png",
  "Results/Figures_supplementary/Supplementary_Figure6_IGBP_representation_gap.tiff",
  "Results/Figures_supplementary/Supplementary_Figure6_IGBP_representation_gap.png"
))
missing_outputs <- expected_outputs[!file.exists(expected_outputs) | file.info(expected_outputs)$size <= 0]
# Check the major products without rerunning the expensive raster/CGS workflow.
add_check(
  "Expected main/supplementary outputs exist",
  length(missing_outputs) == 0,
  if (length(missing_outputs)) paste(basename(missing_outputs), collapse = ", ") else paste(length(expected_outputs), "files")
)

annual_dir <- file.path(results_dir, "MODIS", "annual_native_5km_2000_2021")
annual_counts <- c(
  GPP = length(list.files(annual_dir, pattern = "^MODIS_GPP_5km_[0-9]{4}[.]tif$")),
  ET = length(list.files(annual_dir, pattern = "^MODIS_ET_5km_[0-9]{4}[.]tif$")),
  WUE = length(list.files(annual_dir, pattern = "^MODIS_WUE_5km_[0-9]{4}[.]tif$"))
)
add_check("Annual native 5 km GPP/ET/WUE rasters exist for 2000-2021", all(annual_counts == 22), paste(names(annual_counts), annual_counts, collapse = "; "))

safe_check <- function(label, expr) {
  # Wrap data validations so one failure is reported in the audit table instead
  # of hiding all subsequent checks.
  ok <- TRUE
  detail <- ""
  tryCatch({
    detail <- force(expr)
  }, error = function(e) {
    ok <<- FALSE
    detail <<- conditionMessage(e)
  })
  add_check(label, ok, detail)
}

safe_check("Figure 2 TV simulation table uses 10000 simulations", {
  x <- fread(file.path(results_dir, "Figures_main", "Figure2_MODIS_network_copula_GPP_ET_TV_simulation_tests.csv"))
  stopifnot(nrow(x) == 3L, all(x$n_simulations == 10000L), all(is.finite(x$p_value)))
  paste("p-value range", paste(range(x$p_value), collapse = " to "))
})

safe_check("Supplementary Figure 1 KS table uses 10000 simulations", {
  x <- fread(file.path(results_dir, "Figures_supplementary", "Supplementary_Figure1_MODIS_network_CDFs_KS_simulation_tests.csv"))
  stopifnot(nrow(x) > 0, all(x$n_simulations == 10000L), all(is.finite(x$p_value)))
  paste(nrow(x), "tests")
})

safe_check("RGS formula matches sqrt(gap01 * isolation01) with 1e-6 floor", {
  # RGS uses a small floor so a zero in one component does not collapse the
  # geometric mean to exactly zero.
  x <- fread(file.path(results_dir, "Tables", "IGBP", "IGBP_representation_gap_by_network.csv"))
  err <- max(abs(x$RGS - sqrt(pmax(1e-6, x$gap01) * pmax(1e-6, x$isolation01))), na.rm = TRUE)
  stopifnot(nrow(x) == 39L, err < 1e-12)
  paste("max error", signif(err, 3))
})

safe_check("IWUEI formula matches sqrt(RGS * WUE_exposure_index)", {
  x <- fread(file.path(results_dir, "Tables", "IGBP", "IGBP_wue_integrated_index_by_network.csv"))
  err <- max(abs(x$IWUEI - sqrt(x$RGS * x$WUE_exposure_index)), na.rm = TRUE)
  stopifnot(nrow(x[network == "FLUXNET_Shuttle"]) == 13L, err < 1e-12)
  paste("max error", signif(err, 3))
})

safe_check("ICDI formula matches sqrt(RGS * climate_departure_exposure_index)", {
  x <- fread(file.path(results_dir, "Tables", "IGBP", "IGBP_sigma_departure_ICDI_by_network.csv"))
  err <- max(abs(x$ICDI - sqrt(x$RGS * x$climate_departure_exposure_index)), na.rm = TRUE)
  stopifnot(nrow(x[network == "FLUXNET_Shuttle"]) == 13L, err < 1e-12)
  paste("max error", signif(err, 3))
})

safe_check("Figure 6 continental IWUEI/ICDI percentages sum to 100", {
  b <- fread(file.path(results_dir, "Figures_main", "Figure6_panel_b_continental_IWUEI_data.csv"))
  d <- fread(file.path(results_dir, "Figures_main", "Figure6_panel_d_continental_ICDI_data.csv"))
  err_b <- max(abs(b[, sum(pct_total), by = continent]$V1 - 100), na.rm = TRUE)
  err_d <- max(abs(d[, sum(pct_total), by = continent]$V1 - 100), na.rm = TRUE)
  stopifnot(err_b < 1e-8, err_d < 1e-8)
  paste("max errors", signif(err_b, 3), signif(err_d, 3))
})

fwrite(checks, audit_path)
print(checks)
cat("Saved checkpoint audit:", audit_path, "\n")

if (any(checks$status != "PASS")) {
  stop("Checkpoint audit failed: ", paste(checks[status != "PASS", check], collapse = "; "))
}
