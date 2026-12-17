# FLUXNET representativeness

Code and supporting tables for **Larger FLUXNET site compilations leave persistent gaps in water and carbon fluxes for global-change inference**, by Vargas, Ballantyne, Bond-Lamberty, Endsley, Fluet-Chouinard, Le, Liu, Loescher and Luo.

The analysis uses 212 FLUXNET2015 sites, 716 FLUXNET Shuttle sites and a historical inventory of 2,190 site identifiers (2,181 matched to the functional domain). This repository contains the scientific calculations and scripts for Figures 1–6, Figures S1–S7 and Tables S1–S3.

## Files

- `Code/00_config/`: shared paths, scientific settings and plotting helpers.
- `Code/01_inputs/`: MODIS benchmarks, site compilations and climate inputs, including the C++ implementation of the exact climate-departure search.
- `Code/02_core_metrics/`: CGS, representation gaps, WUE indices and climate-departure metrics.
- `Code/03_figure_data/`: preparation of copula and WUE plotting objects, and marginal CDF simulation tests.
- `Code/04_figures_main/` and `Code/05_figures_supplementary/`: final figure scripts, numbered in manuscript order.
- `Code/06_tables/`: Tables S1–S3.
- `Code/07_sensitivity/`: WUE false-discovery-rate sensitivity calculations.
- `Results/`: compact CSV inputs used by the figure and table scripts. Keep their folder names unchanged.
- `Data/Site_information/Table_S1_definitions.csv`: definitions used in Table S1.
- `Data/Zenodo/`: destination for the companion dataset; large data files are excluded from Git.

## Data

The companion dataset has reserved DOI [10.5281/zenodo.25265961](https://doi.org/10.5281/zenodo.25265961). The deposit is currently a draft. Place its ten files directly in `Data/Zenodo/`, without renaming them or adding another enclosing folder. See [Data/README.md](Data/README.md) for filenames and descriptions. Retain the CSVs distributed in this repository.

## Create the figures and tables

Run commands from the repository root, where this README is located. The presentation scripts read the final Zenodo products and supporting CSVs; the upstream calculation stages do not need to be run first. Figure S1 uses saved CDF curves and simulation-test results; Tables S2 and S3 use saved overlap summaries.

Install R and Python 3, then the plotting and table dependencies:

```r
install.packages(c("data.table", "ggplot2", "maps", "patchwork", "terra",
                   "arrow", "dplyr", "scales", "sf", "ggrepel", "ragg", "FNN", "jsonlite"))
```

```sh
python3 -m pip install python-docx
```

Spatial R packages may require GDAL, GEOS, PROJ and UDUNITS development libraries when installed from source. The presentation scripts were tested with R 4.6.0 and Python 3.13.15 on macOS.

To create every figure and table, run these commands in a POSIX shell (macOS/Linux):

```sh
for script in Code/04_figures_main/*.R Code/05_figures_supplementary/*.R; do
  Rscript "$script" || break
done
for script in Code/06_tables/*.py; do
  python3 "$script" || break
done
```

Individual scripts can also be run, for example:

```sh
Rscript Code/04_figures_main/02_figure3_cgs_mahalanobis_maps.R
python3 Code/06_tables/01_build_table_s1.py
```

Figures are written under `Results/Figures_main/` and `Results/Figures_supplementary/` as PNG and TIFF files; Figure S3 uses its own subfolder. Tables are written under `Results/Tables/Publication/` as DOCX files, with CSV exports where implemented. Figure scripts also export their numerical summaries. Existing generated outputs are overwritten when rerun.

## Scientific calculations

The scripts in `01_inputs`, `02_core_metrics` and `03_figure_data` preserve the calculations behind the final products. They use the source-data and intermediate-output paths declared in `00_config`, including `Data/MODIS`, `Data/TerraClimate` and `Data/Site_information`. Their required raw inputs are identified in the scripts and are obtained from the sources listed in [Data/README.md](Data/README.md). These stages are separate from the figure/table commands above. They additionally use `Rcpp`, `rnaturalearth` and a C++ compiler for the exact climate search; individual scripts declare their dependencies.

The WUE sensitivity calculation can be rerun directly from the deposited Parquet and slope raster:

```sh
Rscript Code/07_sensitivity/00_wue_fdr_sensitivity.R
```

## Citation and licenses

Cite the study, this [GitHub repository](https://github.com/vargaslab/Vargas_etal_for_peer_review), and the companion data DOI. Author metadata are in [CITATION.cff](CITATION.cff). The repository has no separate code DOI.

Code is distributed under the [MIT license](LICENSE). Original derived data products and supporting numerical tables are distributed under [CC BY-SA 4.0](LICENSE-DATA.txt). Upstream data retain their source-specific terms; the software license of an inventory tool does not license all constituent site data.

Supported by NASA Terrestrial Ecology grant 80NSSC21K1715 and NASA Carbon Monitoring System grant 80NSSC21K171520.
