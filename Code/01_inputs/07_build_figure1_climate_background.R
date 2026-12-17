# This geographic 0.05-degree grid is used ONLY for the descriptive Figure 1
# climate panel. Climate departure uses the explicit 0.5-degree grid instead.
suppressPackageStartupMessages({library(terra);library(data.table)})
source('Code/00_config/00_project_paths_and_settings.R')
raw<-file.path(project_root,'Data/TerraClimate/raw');out<-file.path(project_root,'Data/TerraClimate/annual')
dir.create(out,recursive=TRUE,showWarnings=FALSE)
template<-rast(nrows=2881,ncols=7201,xmin=-180,xmax=180.05,ymin=-60.05,ymax=84,crs='+proj=longlat +ellps=WGS84 +no_defs')
for(year in 2001:2024){
 path<-file.path(out,sprintf('TerraClimate_MAT_CWD_VPD_PPT_005deg_%d.tif',year))
 if(file.exists(path)){r<-rast(path);stopifnot(compareGeom(r[[1]],template,stopOnError=FALSE),all(c('MAT','PPT')%in%names(r)));next}
 annual_mean<-function(v)mean(rast(file.path(raw,sprintf('TerraClimate_%s_%d.nc',v,year))),na.rm=TRUE)
 mat<-(annual_mean('tmin')+annual_mean('tmax'))/2
 ppt<-sum(rast(file.path(raw,sprintf('TerraClimate_ppt_%d.nc',year))),na.rm=TRUE)
 r<-c(resample(mat,template,method='bilinear'),resample(ppt,template,method='bilinear'));names(r)<-c('MAT','PPT')
 writeRaster(r,path,overwrite=TRUE,datatype='FLT4S',gdal='COMPRESS=LZW')
 cat('Built Figure 1 MAT/PPT',year,'\n')
}
