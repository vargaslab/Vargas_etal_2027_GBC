suppressPackageStartupMessages({library(data.table);library(arrow);library(dplyr);library(terra)})
script<-normalizePath(sub('^--file=','',grep('^--file=',commandArgs(FALSE),value=TRUE)[1]))
root<-dirname(dirname(dirname(script)));out<-file.path(root,'Results/Climate')
dir.create(out,recursive=TRUE,showWarnings=FALSE)
source(file.path(root,'Code/00_config/climate_helpers.R'))
native_path<-file.path(out,'cgs_native_grid.rds')
setDTthreads(4L)
grid<-arrow::open_dataset(file.path(root,'Results/CGS/df_GPP_ET_IGBP_CGS_mahalanobis_5km_parquet')) |>
  select(x,y,IGBP_code,IGBP_class,cell_area_m2,CGS_FLUXNET_2015,CGS_FLUXNET_Shuttle,CGS_FLUXNET_H) |> collect()
setDT(grid)
crs_modis<-crs(rast(file.path(root,'Data/MODIS/MODIS_GPP_5km_2000_2021.tif')))
ll<-terra::project(as.matrix(grid[,.(x,y)]),crs_modis,'EPSG:4326')
grid[,`:=`(lon=ll[,1],lat=ll[,2])];rm(ll)
grid[,analog_cell:=cellFromXY(explicit_climate_grid(),cbind(lon,lat))]
stopifnot(!anyNA(grid$analog_cell),all(grid$cell_area_m2>0))
cols<-c('CGS_FLUXNET_2015','CGS_FLUXNET_Shuttle','CGS_FLUXNET_H')
aggregate<-grid[,c(list(w_area=sum(cell_area_m2),n_modis_cells=.N),
                  lapply(.SD,function(v) weighted.mean(v,cell_area_m2))),by=analog_cell,.SDcols=cols]
xy<-xyFromCell(explicit_climate_grid(),aggregate$analog_cell)
aggregate[,`:=`(x=xy[,1],y=xy[,2])]
area_error<-abs(sum(aggregate$w_area)-sum(grid$cell_area_m2))/sum(grid$cell_area_m2)
cat('Area conservation relative floating-point error:',format(area_error,digits=16),'\n')
stopifnot(area_error<1e-9)
fwrite(aggregate,file.path(out,'cgs_0p5deg.csv'))
saveRDS(grid,native_path,compress=FALSE)
cat('Mapped',nrow(grid),'native cells to',nrow(aggregate),'climate cells; area conserved\n')
