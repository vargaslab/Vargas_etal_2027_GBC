# Code accompanying Vargas et al. (manuscript under review)

This repository provides analysis and figure-generation code accompanying the manuscript:

**Updated global ecosystem flux observations improve representativeness but leave persistent gaps in global-change inference**

Rodrigo Vargas, Ashley Ballantyne, Ben Bond-Lamberty, K. Arthur Endsley, Etienne Fluet-Chouinard, Huong Le, Zhihua Liu, Henry W. Loescher, and Shuzheng Luo.

## Repository status

This repository was prepared to support peer review. It is not the final archival release. The code and documentation may be updated in response to peer-review comments.

After manuscript acceptance, a versioned archival release will be deposited in a permanent repository and assigned a DOI.

## Scope

The repository contains unmodified copies of the active R scripts used for input preparation, calculation of representativeness metrics, statistical summaries, and generation of the main and supplementary figures.

Compact derived CSV files are included so reviewers can inspect key figure values, statistical tests, thresholds, and summary results. Large raw and intermediate datasets are not redistributed. Rendered figures are not included.

## Repository structure

| Directory | Contents |
| --- | --- |
| `Code/00_config` | Project paths, analytical settings, and figure-export helpers |
| `Code/01_inputs` | Preparation of MODIS, TerraClimate, and site-network inputs |
| `Code/02_core_metrics` | Calculation and aggregation of ecosystem representativeness metrics |
| `Code/03_figure_data` | Preparation of intermediate data used by selected figures |
| `Code/04_figures_main` | Scripts used to generate the main figures |
| `Code/05_figures_supplementary` | Scripts used to generate the supplementary figures |
| `Code/99_qc` | Workflow runner and quality-control checks |
| `Data` | Documentation for external data that are not redistributed |
| `Results/Figures_main` | Compact CSV outputs associated with main figures |
| `Results/Figures_supplementary` | Compact CSV outputs associated with supplementary figures |
| `Results/Figure4` | Compact trend and climate-departure summaries and thresholds |
| `Results/Tables` | Derived IGBP and site-network summary tables |

`FILE_MANIFEST.csv` lists every distributed content file other than the manifest itself, together with its size and SHA-256 checksum.

## Workflow orientation

The complete workflow order is documented in `Code/99_qc/01_run_workflow.R`. Shared paths and analytical settings are defined in `Code/00_config/00_project_paths_and_settings.R`.

The active workflow is organized in the following order:

1. Prepare benchmark rasters, gridded data, site networks, and climate-departure inputs in `Code/01_inputs`.
2. Calculate CGS and IGBP-level representation metrics in `Code/02_core_metrics`.
3. Prepare figure-specific intermediate data in `Code/03_figure_data`.
4. Generate main and supplementary figures in `Code/04_figures_main` and `Code/05_figures_supplementary`.
5. Audit expected workflow checkpoints with `Code/99_qc/00_checkpoint_workflow_audit.R`.

## Reproducibility limitations

This peer-review repository documents the complete analytical workflow but is not a self-contained rebuild from raw data. Some original scripts require large MODIS or TerraClimate rasters and intermediate RDS or parquet products that are not included.

Consequently, some spatial figures cannot be rendered directly from only the files distributed here. The included CSV files provide the principal numerical summaries, figure-bin data, statistical tests, thresholds, and panel-level values supporting the reported results.

The scripts have not been rewritten to use the compact CSV outputs as replacements for their original raster, RDS, or parquet inputs.

## R dependencies

The workflow uses R and the following contributed packages:

`arrow`, `data.table`, `dplyr`, `FNN`, `ggplot2`, `ggrepel`, `maps`, `patchwork`, `rnaturalearth`, `scales`, `sf`, and `terra`.

Package and system requirements may vary by operating system, particularly for `arrow`, `sf`, and `terra`.

## Data availability

Raw and large intermediate data are not included. See `Data/README.md` for the scope of the omitted inputs and the relationship between those inputs and the distributed derived results.

## Manuscript citation

The associated manuscript is currently under review:

> Vargas, R., Ballantyne, A., Bond-Lamberty, B., Endsley, K. A., Fluet-Chouinard, E., Le, H., Liu, Z., Loescher, H. W., and Luo, S. *Updated global ecosystem flux observations improve representativeness but leave persistent gaps in global-change inference*. Manuscript under review.

A final citation, journal DOI, and permanent repository DOI will be added after acceptance.

## License

The source code in the `Code/` directory is available under the MIT License; see `LICENSE`.

The derived CSV files in `Results/` are provided to support evaluation of the associated manuscript during peer review. Licensing and citation terms for final archived data products will be specified in the permanent repository released following manuscript acceptance.
