suppressPackageStartupMessages(library(data.table))
script<-normalizePath(sub('^--file=','',grep('^--file=',commandArgs(FALSE),value=TRUE)[1]))
root<-dirname(dirname(dirname(script)));out<-file.path(root,'Results/Climate')
dir.create(out,recursive=TRUE,showWarnings=FALSE)
setDTthreads(4)
member<-readRDS(file.path(out,'native_exposure_membership.rds'));setDT(member)
rgs<-fread(file.path(root,'Results/Tables/IGBP/IGBP_representation_gap_by_network.csv'))
regional_rgs<-fread(file.path(root,'Results/Tables/IGBP/IGBP_continent_RGS_IWUEI_FLUXNET_Shuttle.csv'))
lookup<-data.table(IGBP_code=c(1:12,14),IGBP_abbrev=c('ENF','EBF','DNF','DBF','MF','CSH','OSH','WSA','SAV','GRA','WET','CRO','CNV'))
rgs<-merge(rgs,lookup,by='IGBP_code',all.x=TRUE)
wq<-function(v,w,p){o<-order(v);v[o][which(cumsum(w[o])/sum(w)>=p)[1]]}
wmean<-function(v,w)sum(v*w)/sum(w)
upper<-function(v)pmin(1,pmax(0,v/as.numeric(quantile(v,.95))))
exposure<-function(z,groups){
 z[,{
  higharea<-sum(area_m2[high]);total<-sum(area_m2)
  .(climate_departure_total_area_weight=total,high_climate_departure_area_share=higharea/total,mean_climate_departure_z=wmean(nearest_sigma_dissimilarity,area_m2),mean_high_climate_departure_z=if(higharea>0)wmean(nearest_sigma_dissimilarity[high],area_m2[high]) else 0)
 },by=groups]
}
scale_exposure<-function(z){z[,high_climate_departure_area_share01:=upper(high_climate_departure_area_share)];z[,mean_high_climate_departure_z01:=upper(mean_high_climate_departure_z)];z[,climate_departure_exposure_index:=sqrt(high_climate_departure_area_share01*mean_high_climate_departure_z01)];z}
spec<-fread(file.path(out,'scenario_specifications.csv'));overlaps<-scores_all<-regions_all<-list()
native_threshold<-fread(file.path(root,'Results/Figure4/Figure4_WUE_strong_trend_representation_thresholds.csv'))$shuttle_median_CGS_threshold[1]
for(label in spec$scenario){
 folder<-file.path(out,'scenarios',label);x<-fread(file.path(folder,'analog.csv'))
 stopifnot(nrow(x)==58894,all(x$zero_variance_count==0))
 thresholds<-data.table(intensity_class=c('All land','Top 50%','Top 25%','Top 10%','Top 5%'),class_rank=1:5,quantile_prob=c(0,.5,.75,.9,.95))
 thresholds[,sigma_dissimilarity_threshold:=vapply(quantile_prob,function(p)wq(x$nearest_sigma_dissimilarity,x$w_area,p),numeric(1))]
 thresholds[,`:=`(variable_set='MAT_PPT_VPD',variable_label='MAT + PPT + VPD',method='exact_focal_Mahalanobis_sigma_0p5deg_positive_variance')]
 fwrite(thresholds,file.path(folder,'thresholds.csv'))
 shuttle<-wq(x$CGS_FLUXNET_Shuttle,x$w_area,.5)
 over<-rbindlist(lapply(1:5,function(j){
  z<-x[nearest_sigma_dissimilarity>=thresholds$sigma_dissimilarity_threshold[j]]
  rbindlist(lapply(c('FLUXNET_2015','FLUXNET_Shuttle','FLUXNET_H'),function(net){
   col<-paste0('CGS_',net);estimate<-100*wmean(as.numeric(z[[col]]>=shuttle),z$w_area);ci<-c(NA_real_,NA_real_)
   if(label=='primary_2001_2024'){
    set.seed(123+j*100+match(net,c('FLUXNET_2015','FLUXNET_Shuttle','FLUXNET_H')))
    z[,block:=paste(floor((x+180)/5),floor((y+90)/5),sep='_')]
    blocks<-z[,.(w=sum(w_area),above=sum(w_area*as.numeric(get(col)>=shuttle))),by=block]
    draws<-replicate(10000,{i<-sample.int(nrow(blocks),nrow(blocks),replace=TRUE);100*sum(blocks$above[i])/sum(blocks$w[i])})
    ci<-quantile(draws,c(.025,.975))
   }
   data.table(scenario=label,network=net,network_label=net,cgs_col=col,intensity_class=thresholds$intensity_class[j],class_rank=j,n_cells=nrow(z),area_weight_sum=sum(z$w_area),pct_area_above_threshold=estimate,ci_low=ci[1],ci_high=ci[2],pct_area_above_native_median=100*wmean(as.numeric(z[[col]]>=native_threshold),z$w_area),shuttle_median_CGS_threshold=shuttle,native_median_CGS_threshold=native_threshold,sigma_dissimilarity_threshold=thresholds$sigma_dissimilarity_threshold[j],colour=c('#009E73','#0072B2','#D55E00')[match(net,c('FLUXNET_2015','FLUXNET_Shuttle','FLUXNET_H'))])
  }))
 }))
 joined<-merge(member,x[,.(analog_cell,nearest_sigma_dissimilarity)],by='analog_cell')
 joined[,high:=nearest_sigma_dissimilarity>=thresholds[class_rank==2,sigma_dissimilarity_threshold]]
 dep<-scale_exposure(exposure(joined,c('IGBP_code','IGBP_class')))
 scores<-merge(rgs,dep,by=c('IGBP_code','IGBP_class'));scores[,`:=`(ICDI=sqrt(RGS*climate_departure_exposure_index),scenario=label)]
 scores[,rank_ICDI_within_network:=frank(-ICDI,ties.method='min'),by=network];setorder(scores,network,rank_ICDI_within_network)
 regdep<-scale_exposure(exposure(joined,c('continent','IGBP_code','IGBP_class')))
 regional<-merge(regional_rgs,regdep,by=c('continent','IGBP_code','IGBP_class'));regional[,`:=`(ICDI=sqrt(RGS*climate_departure_exposure_index),scenario=label)]
 regional[,rank_ICDI:=frank(-ICDI,ties.method='min'),by=continent]
 regional[,score:=ICDI];regional[,total_score:=sum(score),by=continent];regional[,`:=`(pct_total=100*score/total_score,rank_metric=frank(-score,ties.method='first')),by=continent]
 top<-regional[rank_metric<=5,.(network,continent,IGBP_code,IGBP_class,IGBP_abbrev,score,total_score,pct_total,rank_metric)]
 top[,`:=`(metric='ICDI',display_group=IGBP_abbrev,is_other=FALSE)]
 other<-regional[rank_metric>5,.(score=sum(score),total_score=first(total_score),pct_total=sum(pct_total)),by=.(network,continent)]
 other[,`:=`(IGBP_code=NA_integer_,IGBP_class='Other retained IGBP classes',IGBP_abbrev='Other',rank_metric=6L,metric='ICDI',display_group='Other',is_other=TRUE)]
 composition<-rbindlist(list(top,other),use.names=TRUE)
 stopifnot(max(abs(composition[,sum(pct_total),by=continent]$V1-100))<1e-8,all(is.finite(scores$ICDI)))
 for(pair in list(list(over,'representation_summary.csv'),list(scores,'ICDI_by_network.csv'),list(regional,'ICDI_continent.csv'),list(composition,'ICDI_continent_top5.csv')))fwrite(pair[[1]],file.path(folder,pair[[2]]))
 overlaps[[label]]<-over;scores_all[[label]]<-scores;regions_all[[label]]<-regional
 if(label=='primary_2001_2024'){
  dir.create(file.path(root,'Results/Figure4'),recursive=TRUE,showWarnings=FALSE);dir.create(file.path(root,'Results/Tables/IGBP'),recursive=TRUE,showWarnings=FALSE)
  fwrite(over,file.path(root,'Results/Figure4/Figure4_sigma_climate_departure_representation_summary.csv'))
  fwrite(thresholds,file.path(root,'Results/Figure4/Figure4_sigma_climate_departure_representation_thresholds.csv'))
  map<-x[nearest_sigma_dissimilarity>=thresholds[class_rank==2,sigma_dissimilarity_threshold]];map[,map_class:='Strongest 50% historical sigma departure']
  saveRDS(list(grid=x,map_dt=map,summary_dt=over,threshold_summary=thresholds),file.path(root,'Results/Figure4/Figure4_sigma_climate_departure_representation_map_data.rds'))
  fwrite(scores,file.path(root,'Results/Tables/IGBP/IGBP_sigma_departure_ICDI_by_network.csv'))
  fwrite(regional,file.path(root,'Results/Tables/IGBP/IGBP_sigma_departure_ICDI_continent_FLUXNET_Shuttle.csv'))
  fwrite(composition,file.path(root,'Results/Tables/IGBP/IGBP_sigma_departure_ICDI_continent_top5.csv'))
 }
 cat('Summarized final',label,'\n');flush.console()
}
fwrite(rbindlist(overlaps),file.path(out,'all_representation_scenarios.csv'));fwrite(rbindlist(scores_all),file.path(out,'all_ICDI_scenarios.csv'));fwrite(rbindlist(regions_all),file.path(out,'all_continent_scenarios.csv'))
final_scores<-fread(file.path(root,'Results/Tables/IGBP/IGBP_sigma_departure_ICDI_by_network.csv'))
parts<-rbindlist(lapply(c('full_RGS','mean_gap_only','centroid_only'),function(def){
 z<-copy(final_scores);z[,representation:=switch(def,full_RGS=RGS,mean_gap_only=gap01,centroid_only=isolation01)];z[,sensitivity_ICDI:=sqrt(representation*climate_departure_exposure_index)];z[,sensitivity_rank:=frank(-sensitivity_ICDI,ties.method='min'),by=network];z[,representation_definition:=def];z
}))
fwrite(parts,file.path(out,'representation_component_sensitivity.csv'))
capture.output(sessionInfo(),file=file.path(out,'sessionInfo.txt'))
