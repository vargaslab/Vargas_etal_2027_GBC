suppressPackageStartupMessages({library(data.table);library(sf);library(dplyr);library(rnaturalearth)})
script<-normalizePath(sub('^--file=','',grep('^--file=',commandArgs(FALSE),value=TRUE)[1]))
root<-dirname(dirname(dirname(script)));out<-file.path(root,'Results/Climate')
dir.create(out,recursive=TRUE,showWarnings=FALSE)
source(file.path(root,'Code/00_config/continent_helpers.R'))
member_path<-file.path(out,'native_exposure_membership.rds')
x<-readRDS(file.path(out,'cgs_native_grid.rds'))
x<-x[IGBP_code %in% c(1:12,14)]
continents<-build_continent_polygons()
x[,continent:=assign_continent_nearest(.SD,continents),.SDcols=c('lon','lat')]
membership<-x[,.(area_m2=sum(cell_area_m2),n_modis_cells=.N),by=.(analog_cell,continent,IGBP_code,IGBP_class)]
stopifnot(abs(sum(membership$area_m2)-sum(x$cell_area_m2))/sum(x$cell_area_m2)<1e-9)
saveRDS(membership,member_path,compress=FALSE)
baseline<-fread(file.path(root,'Results/Tables/IGBP/IGBP_continent_RGS_IWUEI_FLUXNET_Shuttle.csv'))
summary<-membership[,.(area_m2=sum(area_m2)),by=.(continent,IGBP_code)]
summary<-merge(summary,baseline[,.(continent,IGBP_code,baseline_area=area_weight_sum)],by=c('continent','IGBP_code'))
summary[,relative_difference:=(area_m2-baseline_area)/baseline_area]
fwrite(summary,file.path(out,'continent_membership_crosscheck.csv'))
stopifnot(max(abs(summary$relative_difference))<1e-8)
cat('Continent/class mapping matches the original RGS domain; grouped records:',nrow(membership),'\n')
