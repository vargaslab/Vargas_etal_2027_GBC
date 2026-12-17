suppressPackageStartupMessages({library(data.table);library(Rcpp)})
script<-normalizePath(sub('^--file=','',grep('^--file=',commandArgs(FALSE),value=TRUE)[1]))
root<-dirname(dirname(dirname(script)));out<-file.path(root,'Results/Climate')
dir.create(out,recursive=TRUE,showWarnings=FALSE)
source(file.path(root,'Code/00_config/climate_helpers.R'))
sourceCpp(file.path(root,'Code/01_inputs/climate_exact.cpp'))
moments<-readRDS(file.path(out,'climate_moments.rds'))
cgs<-fread(file.path(out,'cgs_0p5deg.csv'))
grid<-merge(moments[complete_climate==TRUE],cgs[,!c('x','y'),with=FALSE],by='analog_cell',sort=TRUE)
stopifnot(!anyDuplicated(grid$analog_cell),all(grid$n_historical_years==43))
grid[,zero_variance_count:=rowSums(as.matrix(.SD)==0),.SDcols=paste0(c('MAT','PPT','VPD'),'_historical_var')]
fwrite(grid[,.(analog_cell,x,y,zero_variance_count,n_historical_years,n_modern_years,w_area)],file.path(out,'climate_domain_audit.csv'))
excluded<-grid[zero_variance_count>0];fwrite(excluded,file.path(out,'excluded_zero_variance_cells.csv'))
grid<-grid[zero_variance_count==0]
domain_summary<-data.table(metric=c('CGS_cells','complete_climate_and_CGS','CGS_area_m2','retained_area_m2','zero_variance_cells'),
                          value=c(nrow(cgs),nrow(grid),sum(cgs$w_area),sum(grid$w_area),nrow(excluded)))
fwrite(domain_summary,file.path(out,'climate_domain_summary.csv'))
h<-as.matrix(grid[,paste0(c('MAT','PPT','VPD'),'_historical_mean'),with=FALSE])
spec<-data.table(scenario=c('primary_2001_2024','lambda_1e8_2001_2024','lambda_1e4_2001_2024','lambda_1e2_2001_2024',
                           'primary_2001_2021','legacy_ridge_exact_2001_2024'),
                 lambda=c(1e-6,1e-8,1e-4,1e-2,1e-6,NA),modern_end=c(2024,2024,2024,2024,2021,2024))
wq<-function(v,w,p) {o<-order(v);v[o][which(cumsum(w[o])/sum(w)>=p)[1]]}
for(s in seq_len(nrow(spec))) {
  label<-spec$scenario[s];lambda<-spec$lambda[s];end<-spec$modern_end[s]
  outdir<-file.path(out,'scenarios',label);dir.create(outdir,recursive=TRUE,showWarnings=FALSE)
  path<-file.path(outdir,'analog.csv')
  moments_md5<-unname(tools::md5sum(file.path(out,'climate_moments.rds')))
  cpp_md5<-unname(tools::md5sum(file.path(root,'Code/01_inputs/climate_exact.cpp')))
  cached<-file.path(root,'Data/Cache/climate_scenarios',label,'analog.csv')
  if(file.exists(cached) && Sys.getenv('FLUXNET_FORCE_EXACT','0')!='1') {
    answer<-fread(cached);setorder(answer,analog_cell)
    stopifnot(identical(answer$analog_cell,grid$analog_cell),all(answer$zero_variance_count==0),
              all(answer$historical_candidates==nrow(grid)),all(answer$analog_candidate_cell%in%grid$analog_cell),all(answer$regularization_lambda==lambda | (is.na(answer$regularization_lambda)&is.na(lambda))),
              all(answer$modern_period==paste0('2001-',end)))
    compare<-c(paste0(c('MAT','PPT','VPD'),'_historical_mean'),paste0(c('MAT','PPT','VPD'),'_historical_var'),'MAT_PPT_historical_cov','MAT_VPD_historical_cov','PPT_VPD_historical_cov',
               paste0(c('MAT','PPT','VPD'),if(end==2024)'_modern_mean' else '_modern21_mean'))
    for(v in compare) {av<-if(grepl('_modern21_mean$',v))sub('_modern21_mean$','_modern_mean',v) else v;stopifnot(max(abs(answer[[av]]-grid[[v]]))<1e-7)}
    for(v in c('w_area','n_modis_cells','CGS_FLUXNET_2015','CGS_FLUXNET_Shuttle','CGS_FLUXNET_H'))answer[,(v):=grid[[v]]]
    fwrite(answer,path)
    fwrite(data.table(mode='verified_climate_cache_new_CGS',source_md5=unname(tools::md5sum(cached)),cells=nrow(grid)),file.path(outdir,'cache_provenance.csv'))
    cat('Verified climate field and refreshed CGS:',label,'\n');next
  }
  mcols<-paste0(c('MAT','PPT','VPD'),if(end==2024)'_modern_mean' else '_modern21_mean')
  m<-as.matrix(grid[,..mcols])
  factors<-t(vapply(seq_len(nrow(grid)),function(i) {
    S<-focal_covariance(grid,i)
    inverse<-if(is.na(lambda))legacy_inverse(S) else standardized_inverse(S,lambda)
    U<-chol(inverse)
    c(U[1,1],U[1,2],U[1,3],U[2,2],U[2,3],U[3,3])
  },numeric(6)))
  answer<-copy(grid);answer[,`:=`(nearest_mahalanobis_d2=NA_real_,analog_row=NA_integer_)]
  if(end==2021) {
    answer[,(paste0(c('MAT','PPT','VPD'),'_modern_mean')):=as.data.table(m)]
    answer[,n_modern_years:=21L]
  }
  start<-proc.time()[3]
  for(first in seq(1L,nrow(grid),by=1000L)) {
    ids<-first:min(first+999L,nrow(grid))
    z<-exact_analog_scan(h,m[ids,,drop=FALSE],factors[ids,,drop=FALSE])
    answer[ids,`:=`(nearest_mahalanobis_d2=z$d2,analog_row=z$index)]
    cat(label,'exact queries',max(ids),'/',nrow(grid),'seconds',round(proc.time()[3]-start,1),'\n');flush.console()
  }
  answer[,nearest_sigma_dissimilarity:=sigma_equivalent(nearest_mahalanobis_d2)]
  answer[,`:=`(analog_x=grid$x[analog_row],analog_y=grid$y[analog_row],analog_candidate_cell=grid$analog_cell[analog_row],
               variable_set='MAT_PPT_VPD',direction='reverse_modern_to_historical',
               method='exact_focal_Mahalanobis_sigma_0p5deg',historical_period='1958-2000',
               modern_period=paste0('2001-',end),regularization_lambda=lambda,
               regularization=if(is.na(lambda))'legacy_raw_covariance_ridge' else 'local_correlation_ridge_positive_variance_domain',
               historical_candidates=nrow(grid),scenario=label)]
  stopifnot(all(is.finite(answer$nearest_sigma_dissimilarity)),all(answer$nearest_mahalanobis_d2>=0))
  # Independently validate compiled exhaustive results against R on a fixed sample.
  set.seed(20261116);sample_ids<-unique(c(sample.int(nrow(grid),30),which.max(answer$nearest_mahalanobis_d2)))
  errors<-vapply(sample_ids,function(i) {
    S<-focal_covariance(grid,i)
    I<-if(is.na(lambda))legacy_inverse(S) else standardized_inverse(S,lambda)
    exact<-nearest_analog_exact(h,m[i,],I)
    abs(exact$d2-answer$nearest_mahalanobis_d2[i])/max(1,exact$d2)
  },numeric(1))
  stopifnot(max(errors)<1e-8)
  fwrite(data.table(query_row=sample_ids,relative_error=errors),file.path(outdir,'independent_exact_check.csv'))
  probs<-c(0,.5,.75,.9,.95)
  thresholds<-data.table(intensity_class=c('All land','Top 50%','Top 25%','Top 10%','Top 5%'),
     class_rank=1:5,quantile_prob=probs,
     sigma_dissimilarity_threshold=vapply(probs,function(p)wq(answer$nearest_sigma_dissimilarity,answer$w_area,p),numeric(1)),
     variable_set='MAT_PPT_VPD',variable_label='MAT + PPT + VPD',method='exact_focal_Mahalanobis_sigma_0p5deg')
  fwrite(thresholds,file.path(outdir,'thresholds.csv'))
  fwrite(answer,paste0(path,'.tmp'));file.rename(paste0(path,'.tmp'),path)
  saveRDS(list(spec=spec[s],
               zero_variance_policy='exclude_as_queries_and_candidates',
               exact_candidates=nrow(grid),elapsed_seconds=proc.time()[3]-start,
               input_moments_md5=moments_md5,exact_cpp_md5=cpp_md5),
          file.path(outdir,'metadata.rds'))
}
fwrite(spec,file.path(out,'scenario_specifications.csv'))
capture.output(sessionInfo(),file=file.path(out,'sessionInfo_exact.txt'))
