# Data used by the figure and table scripts

Place these ten companion data files directly in `Data/Zenodo/`. Dataset DOI: [10.5281/zenodo.25265961](https://doi.org/10.5281/zenodo.25265961).

| File | Contents and use |
| --- | --- |
| `part-0.parquet` | Final native-grid dataset containing 5,175,093 retained cells, GPP, ET, land-cover classes, WUE trend fields and coverage gap scores (CGS) for the three site compilations. This is a complete readable Parquet file; its original filename is retained. |
| `analog.csv` | Climate-departure dataset with 58,894 retained 0.5° cells. It compares 2001–2024 climate with historical analogs from 1958–2000 using mean annual temperature, precipitation and vapor pressure deficit. It includes climate moments, analog locations, departure measures, area weights and compilation-specific CGS. |
| `Figure4_sigma_climate_departure_representation_map_data.rds` | Prepared climate-departure plotting data: `grid`, `map_dt`, `summary_dt` and `threshold_summary`. Used for manuscript **Figure 5**, despite the retained `Figure4` filename. |
| `Figure4_WUE_strong_trend_representation_map_data.rds` | Prepared WUE plotting data for manuscript **Figure 4**: mapped trend classes, overlap summaries, thresholds, class labels/colors and network information. |
| `figure2_copula_prepared_data.rds` | Prepared joint GPP–ET distributions for **Figure 2 and Figure S2**: common-reference bins, distribution differences, summaries, total-variation tests and panel/network information. |
| `within_igbp_copula_prepared_data.rds` | Prepared within-land-cover GPP–ET comparisons for **Figure S3**: bins, class/network summaries, regions, simulation settings and consistency checks. |
| `FLXNET_H sites.csv` | Historical inventory of 2,190 unique site identifiers. Renamed from `Current_Fluxnet_all_known_sites.csv`; data and columns are unchanged. |
| `CGS_FLUXNET2015_5km.tif` | 212-site FLUXNET2015 compilation | `CGS_FLUXNET_2015` |
| `CGS_FLUXNET_Shuttle_5km.tif` | 716-site FLUXNET Shuttle compilation | `CGS_FLUXNET_Shuttle` |
| `CGS_FLUXNET_H_5km.tif` | Historical inventory of 2,190 site identifiers, | `CGS_FLUXNET_H` |


The WUE rasters use the native MODIS sinusoidal grid. Slope units are (kg C m⁻² mm⁻¹) per calendar year. The significant-slope raster is neither a binary mask nor FDR-filtered. Missing values must not be interpreted as zero. Parquet coordinates are projected metres; `analog.csv` coordinates are longitude and latitude. All ten files belong to the companion dataset, although individual plotting scripts use only the relevant subset.

The compact CSVs under `Results/` supply site coordinates and climate summaries, Figure S1 curves and tests, WUE/climate overlap summaries, IGBP indices and FDR comparisons. `Site_information/Table_S1_definitions.csv` supplies Table S1. These CSVs should remain in the repository.

## Source data and provenance

- GPP: Endsley and Zhao (2023), version 1.0.0, [doi:10.5281/zenodo.7682806](https://doi.org/10.5281/zenodo.7682806), CC BY 4.0.
- ET: Zhao and Endsley (2024), version 1.0.0, [doi:10.5281/zenodo.13988806](https://doi.org/10.5281/zenodo.13988806), CC BY-SA 4.0.
- TerraClimate: Abatzoglou et al. (2018), [doi:10.1038/sdata.2017.191](https://doi.org/10.1038/sdata.2017.191), [source website](https://www.climatologylab.org/terraclimate.html). Acquired June 2026. Local NetCDF headers identify v1.1 and CC BY 4.0.
- Site inventories: [FLUXNET](https://fluxnet.org/) and FLUXNET Data Explorer (Keenan, 2026), v1.0.0, [doi:10.5281/zenodo.20331228](https://doi.org/10.5281/zenodo.20331228). Acquired June 2026. Apache 2.0 applies to the explorer software; individual source-data terms are separate.
- Land cover: Friedl and Sulla-Menashe (2022), MCD12Q1 V6.1, [doi:10.5067/MODIS/MCD12Q1.061](https://doi.org/10.5067/MODIS/MCD12Q1.061).

The retained [source metadata](source_provenance.csv) record source versions, acquisition dates, license evidence and unconfirmed lineage details. Original derived study products use CC BY-SA 4.0; upstream rights remain applicable.
