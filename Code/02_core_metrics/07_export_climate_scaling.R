suppressPackageStartupMessages(library(data.table))
script<-normalizePath(sub('^--file=','',grep('^--file=',commandArgs(FALSE),value=TRUE)[1]))
root<-dirname(dirname(dirname(script)));out<-file.path(root,'Results/Climate')
dir.create(out,recursive=TRUE,showWarnings=FALSE)
out<-file.path(root,'Results/Tables/IGBP')
g<-fread(file.path(out,'IGBP_sigma_departure_ICDI_by_network.csv'))
g<-unique(g[,.(IGBP_code,high_climate_departure_area_share,mean_high_climate_departure_z)])
r<-fread(file.path(out,'IGBP_sigma_departure_ICDI_continent_FLUXNET_Shuttle.csv'))
r<-unique(r[,.(continent,IGBP_code,high_climate_departure_area_share,mean_high_climate_departure_z)])
scales<-rbindlist(lapply(c('global','continental'),function(scope){
 z<-if(scope=='global')g else r
 rbindlist(lapply(c('high_climate_departure_area_share','mean_high_climate_departure_z'),function(v){
  data.table(scope=scope,component=v,reference_quantile=.95,upper_reference=as.numeric(quantile(z[[v]],.95)),n_class_groups=nrow(z),formula='bounded_component = min(1,max(0,value/upper_reference))',exposure_formula='sqrt(area_share_component * magnitude_component)',integrated_formula='sqrt(RGS * climate_departure_exposure_index)')
 }))
}))
fwrite(scales,file.path(out,'IGBP_sigma_departure_ICDI_scaling_reference.csv'))
