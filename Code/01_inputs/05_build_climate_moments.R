suppressPackageStartupMessages({library(data.table);library(terra)})
script<-normalizePath(sub('^--file=','',grep('^--file=',commandArgs(FALSE),value=TRUE)[1]))
root<-dirname(dirname(dirname(script)));out<-file.path(root,'Results/Climate')
dir.create(out,recursive=TRUE,showWarnings=FALSE)
source(file.path(root,'Code/00_config/climate_helpers.R'))
moment_path<-file.path(out,'climate_moments.rds')
n<-259200L
historical_mean<-matrix(0,n,3);M2<-matrix(0,n,6);nh<-integer(n)
modern_mean<-matrix(0,n,3);nm<-integer(n)
modern21_mean<-matrix(0,n,3);nm21<-integer(n)
audit<-list()
for(year in 1958:2024) {
  p<-file.path(root,'Data/Cache/annual_climate',sprintf('climate_0p5deg_%d.rds',year))
  if(!file.exists(p)) stop('Missing annual grid: ',p)
  obj<-readRDS(p);a<-obj$values[,1:3,drop=FALSE]
  stopifnot(identical(obj$grid$res,c(.5,.5)),nrow(a)==n)
  ok<-rowSums(is.finite(a))==3L
  audit[[length(audit)+1L]]<-data.table(year=year,valid_cells=sum(ok),native_complete_cells=sum(obj$values[,5],na.rm=TRUE))
  if(year<=2000) {
    nh[ok]<-nh[ok]+1L
    delta<-a[ok,,drop=FALSE]-historical_mean[ok,,drop=FALSE]
    historical_mean[ok,]<-historical_mean[ok,,drop=FALSE]+delta/nh[ok]
    d2<-a[ok,,drop=FALSE]-historical_mean[ok,,drop=FALSE]
    M2[ok,]<-M2[ok,,drop=FALSE]+cbind(delta[,1]*d2[,1],delta[,2]*d2[,2],delta[,3]*d2[,3],
                                   delta[,1]*d2[,2],delta[,1]*d2[,3],delta[,2]*d2[,3])
  } else {
    nm[ok]<-nm[ok]+1L
    modern_mean[ok,]<-modern_mean[ok,,drop=FALSE]+(a[ok,,drop=FALSE]-modern_mean[ok,,drop=FALSE])/nm[ok]
    if(year<=2021) {
      nm21[ok]<-nm21[ok]+1L
      modern21_mean[ok,]<-modern21_mean[ok,,drop=FALSE]+(a[ok,,drop=FALSE]-modern21_mean[ok,,drop=FALSE])/nm21[ok]
    }
  }
}
fields<-c('MAT','PPT','VPD')
colnames(historical_mean)<-paste0(fields,'_historical_mean')
colnames(modern_mean)<-paste0(fields,'_modern_mean')
colnames(modern21_mean)<-paste0(fields,'_modern21_mean')
covariances<-M2/pmax(1,nh-1L)
colnames(covariances)<-c(paste0(fields,'_historical_var'),'MAT_PPT_historical_cov','MAT_VPD_historical_cov','PPT_VPD_historical_cov')
x<-as.data.table(cbind(historical_mean,modern_mean,modern21_mean,covariances))
x[,`:=`(analog_cell=seq_len(n),n_historical_years=nh,n_modern_years=nm,n_modern21_years=nm21)]
xy<-xyFromCell(explicit_climate_grid(),seq_len(n));x[,`:=`(x=xy[,1],y=xy[,2])]
x[,complete_climate:=nh==43L & nm==24L & nm21==21L]
# Preserve the full geometry and missing-year diagnostics, not only retained cells.
saveRDS(x,moment_path,compress=FALSE)
fwrite(rbindlist(audit),file.path(out,'annual_grid_audit.csv'))
cat('Historical/modern complete cells:',sum(x$complete_climate),'\n')
