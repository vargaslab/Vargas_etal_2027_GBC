# Data used by the figure and table scripts

Place these ten companion data files directly in `Data/Zenodo/`. Reserved dataset DOI: [10.5281/zenodo.25265961](https://doi.org/10.5281/zenodo.25265961); currently a draft.

| File | Contents and use |
| --- | --- |
| `MODIS_WUE_Pvalue_5km_2000_2021.tif` | Two-sided p-values for annual WUE trends, 2000–2021. |
| `MODIS_WUE_Slope_5km_2000_2021.tif` | WUE trend slopes on the native MODIS grid; also supplies map geometry. |
| `MODIS_WUE_SlopeSig_p005_5km_2000_2021.tif` | Slopes retained where pointwise p < 0.05; other cells are missing. |
| `part-0.parquet` | Native-grid GPP, ET, IGBP, cell areas, CGS and WUE fields; used by Figures 3, S4 and S5 and the FDR sensitivity calculation. |
| `analog.csv` | Climate-departure and nearest-analog results, comparing 1958–2000 with 2001–2024. |
| `Figure4_sigma_climate_departure_representation_map_data.rds` | Prepared climate-departure data for **Figure 5**; the original filename is retained. |
| `Figure4_WUE_strong_trend_representation_map_data.rds` | Prepared WUE trend and representation data for Figure 4. |
| `figure2_copula_prepared_data.rds` | Prepared joint GPP–ET distributions for Figures 2 and S2. |
| `within_igbp_copula_prepared_data.rds` | Within-land-cover-class distributions and summaries for Figure S3. |
| `FLXNET_H sites.csv` | Historical inventory of 2,190 site identifiers, checked against the Figure 1 compilation. `X_fluxnet` is latitude and `Y_fluxnet` is longitude. |

The WUE rasters use the native MODIS sinusoidal grid. Slope units are (kg C m⁻² mm⁻¹) per calendar year. The significant-slope raster is neither a binary mask nor FDR-filtered. Missing values must not be interpreted as zero. Parquet coordinates are projected metres; `analog.csv` coordinates are longitude and latitude. All ten files belong to the companion dataset, although individual plotting scripts use only the relevant subset.

The compact CSVs under `Results/` supply site coordinates and climate summaries, Figure S1 curves and tests, WUE/climate overlap summaries, IGBP indices and FDR comparisons. `Site_information/Table_S1_definitions.csv` supplies Table S1. These CSVs should remain in the repository.

## Source data and provenance

- GPP: Endsley and Zhao (2023), version 1.0.0, [doi:10.5281/zenodo.7682806](https://doi.org/10.5281/zenodo.7682806), CC BY 4.0.
- ET: Zhao and Endsley (2024), version 1.0.0, [doi:10.5281/zenodo.13988806](https://doi.org/10.5281/zenodo.13988806), CC BY-SA 4.0.
- TerraClimate: Abatzoglou et al. (2018), [doi:10.1038/sdata.2017.191](https://doi.org/10.1038/sdata.2017.191), [source website](https://www.climatologylab.org/terraclimate.html). Acquired June 2026. Local NetCDF headers identify v1.1 and CC BY 4.0.
- Site inventories: [FLUXNET](https://fluxnet.org/) and FLUXNET Data Explorer (Keenan, 2026), v1.0.0, [doi:10.5281/zenodo.20331228](https://doi.org/10.5281/zenodo.20331228). Acquired June 2026. Apache 2.0 applies to the explorer software; individual source-data terms are separate.
- Land cover: Friedl and Sulla-Menashe (2022), MCD12Q1 V6.1, [doi:10.5067/MODIS/MCD12Q1.061](https://doi.org/10.5067/MODIS/MCD12Q1.061).

The retained [source metadata](source_provenance.csv) record source versions, acquisition dates, license evidence and unconfirmed lineage details. Original derived study products use CC BY-SA 4.0; upstream rights remain applicable.
