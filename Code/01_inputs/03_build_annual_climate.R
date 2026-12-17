suppressPackageStartupMessages({library(terra);library(Rcpp);library(data.table)})
script<-normalizePath(sub('^--file=','',grep('^--file=',commandArgs(FALSE),value=TRUE)[1]))
root<-dirname(dirname(dirname(script)));out<-file.path(root,'Results/Climate')
dir.create(out,recursive=TRUE,showWarnings=FALSE)
source(file.path(root,'Code/00_config/climate_helpers.R'))
Rcpp::sourceCpp(file.path(root,'Code/01_inputs/climate_exact.cpp'))
outdir<-file.path(root,'Data/Cache/annual_climate');dir.create(outdir,recursive=TRUE,showWarnings=FALSE)
raw<-file.path(root,'Data/TerraClimate/raw')
native<-rast(file.path(raw,'TerraClimate_tmin_2001.nc'))[[1]]
target<-explicit_climate_grid();assert_climate_grid(target)
stopifnot(max(abs(res(native)*12-.5))<1e-10)
# Exact geodetic native-cell area is constant across each latitude row.
strip<-crop(native,ext(-180,-180+res(native)[1],-90,90),snap='near')
row_area<-as.numeric(values(cellSize(strip,unit='m',mask=FALSE)))
stopifnot(length(row_area)==nrow(native),all(row_area>0))
args<-commandArgs(TRUE);years<-if(length(args)) as.integer(args) else 1958:2024
for(yr in years) {
  destination<-file.path(outdir,sprintf('climate_0p5deg_%d.rds',yr))
  inputs<-file.path(raw,sprintf('TerraClimate_%s_%d.nc',c('tmin','tmax','ppt','vpd'),yr))
  signature<-data.frame(path=inputs,size=file.info(inputs)$size,mtime=as.numeric(file.info(inputs)$mtime))
  if(file.exists(destination)) {
    old<-readRDS(destination)
    stopifnot(identical(basename(old$inputs$path),basename(signature$path)),identical(old$inputs$size,signature$size),identical(old$method,'joint_complete_months_native_area_v1'))
    cat('Verified annual cache',yr,'\n');next
  }
  start<-proc.time()[3]
  rs<-lapply(inputs,rast)
  stopifnot(all(vapply(rs,function(r) nlyr(r)==12 && compareGeom(r[[1]],native,stopOnError=FALSE),logical(1))))
  invisible(lapply(rs,readStart))
  ans<-matrix(NA_real_,ncell(target),5)
  for(row in seq(1L,nrow(native),by=144L)) {
    nr<-min(144L,nrow(native)-row+1L)
    v<-lapply(rs,function(r)readValues(r,row=row,nrows=nr,mat=TRUE))
    result<-annual_area_aggregate(v[[1]],v[[2]],v[[3]],v[[4]],row_area[row:(row+nr-1L)],ncol(native))
    first<-((row-1L)/12L)*720L+1L
    ans[first:(first+nrow(result)-1L),]<-result
    rm(v,result)
  }
  invisible(lapply(rs,readStop))
  colnames(ans)<-c('MAT','PPT','VPD','valid_native_area_m2','n_valid_native')
  saveRDS(list(year=yr,values=ans,inputs=signature,method='joint_complete_months_native_area_v1',
               grid=list(res=res(target),extent=as.vector(ext(target)))),paste0(destination,'.tmp'))
  file.rename(paste0(destination,'.tmp'),destination)
  cat('Completed annual grid',yr,'seconds',round(proc.time()[3]-start,1),'\n');flush.console()
}
