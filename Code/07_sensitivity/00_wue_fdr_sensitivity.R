# Isolated sensitivity only: never overwrite primary WUE masks or figures.
suppressPackageStartupMessages({library(data.table);library(arrow);library(dplyr);library(terra);library(jsonlite)})
source('Code/00_config/00_project_paths_and_settings.R')
out<-file.path(project_root,'Results/Sensitivity/WUE_FDR_ET_20261118');dir.create(out,recursive=TRUE,showWarnings=FALSE)
setDTthreads(4);arrow::set_cpu_count(4)
wq<-function(v,w,p){ok<-is.finite(v)&is.finite(w)&w>0;v<-v[ok];w<-w[ok];o<-order(v);v[o][which(cumsum(w[o])/sum(w)>=p)[1]]}
wm<-function(v,w)sum(v*w)/sum(w)
x<-as.data.table(collect(select(open_dataset(zenodo_file('part-0.parquet')),x,y,ET,IGBP_code,IGBP_class,cell_area_m2,WUE_slope,WUE_pvalue,WUE_slope_sig,starts_with('CGS_'))))
ref<-rast(zenodo_file('MODIS_WUE_Slope_5km_2000_2021.tif'))
x[,native_cell:=cellFromXY(ref,as.matrix(.SD)),.SDcols=c('x','y')];setorder(x,native_cell)
stopifnot(!anyDuplicated(x$native_cell),nrow(x)==5175093)
ll<-terra::project(as.matrix(x[,.(x,y)]),crs(ref),'EPSG:4326');stopifnot(all(ll[,2]>= -60 & ll[,2]<=84));rm(ll)
x[,eligible:=is.finite(WUE_pvalue)&WUE_pvalue>=0&WUE_pvalue<=1&is.finite(WUE_slope)]
x[,primary_selected:=is.finite(WUE_slope_sig)&WUE_slope_sig!=0]
stopifnot(all(!x$primary_selected|x$eligible),max(abs(x[primary_selected==TRUE,WUE_slope_sig-WUE_slope]))<1e-12)
x[,q_BH:=NA_real_];x[eligible==TRUE,q_BH:=p.adjust(WUE_pvalue,method='BH')]
x[,BH_selected:=eligible & is.finite(q_BH)&q_BH<.05&WUE_slope!=0]
# Independent BH step-up check on all eligible tests, not prefiltered p-values.
p<-x[eligible==TRUE,WUE_pvalue];ord<-order(p);hits<-which(p[ord]<.05*seq_along(p)/length(p));cut<-if(length(hits))max(p[ord][hits]) else -Inf
stopifnot(identical(as.logical(x[eligible==TRUE,q_BH<.05]),p<=cut),all(!x$BH_selected|x$primary_selected))
raw_mismatch<-sum(x$eligible & ((x$WUE_pvalue<.05 & x$WUE_slope!=0)!=x$primary_selected),na.rm=TRUE)
stopifnot(raw_mismatch==0)
x[,trend_class:=fifelse(WUE_slope>0,'positive',fifelse(WUE_slope<0,'negative','zero'))]
x[,intensity:=abs(WUE_slope)]
nets<-c('FLUXNET_2015','FLUXNET_Shuttle','FLUXNET_H');criteria<-c('Unadjusted_p005','BH_q005')
base<-fread(file.path(project_root,'Results/Figure4/Figure4_WUE_land_area_baselines.csv'))
threshold<-unique(base$shuttle_median_CGS_threshold);stopifnot(length(threshold)==1,abs(wq(x$CGS_FLUXNET_Shuttle,x$cell_area_m2,.5)-threshold)<1e-12)
labels<-c('All significant','Top 50%','Top 25%','Top 10%','Top 5%');probs<-c(0,.5,.75,.9,.95)
groups<-list();overlaps<-thresholds<-areas<-list()
groups[['All_eligible_tests']]<-which(x$eligible)
for(criterion in criteria){
 selected<-if(criterion==criteria[1])x$primary_selected else x$BH_selected
 area<-sum(x$cell_area_m2[selected]);land<-sum(x$cell_area_m2);eligible_area<-sum(x[eligible==TRUE,cell_area_m2])
 areas[[criterion]]<-data.table(criterion=criterion,n_eligible_tests=sum(x$eligible),n_selected=sum(selected),eligible_area_m2=eligible_area,selected_area_m2=area,selected_pct_of_eligible_area=100*area/eligible_area,selected_pct_of_all_land=100*area/land,positive_pct_of_selected=100*sum(x$cell_area_m2[selected & x$trend_class=='positive'])/area,negative_pct_of_selected=100*sum(x$cell_area_m2[selected & x$trend_class=='negative'])/area)
 for(sign in c('positive','negative')){
  ids<-which(selected & x$trend_class==sign);stopifnot(length(ids)>0)
  for(j in seq_along(labels)){
   cutoff<-if(j==1)0 else wq(x$intensity[ids],x$cell_area_m2[ids],probs[j]);gid<-ids[x$intensity[ids]>=cutoff]
   key<-paste(criterion,sign,j,sep='__');groups[[key]]<-gid
   thresholds[[key]]<-data.table(criterion=criterion,trend_class=sign,intensity_class=labels[j],class_rank=j,quantile=probs[j],absolute_slope_threshold=cutoff,n_cells=length(gid),area_m2=sum(x$cell_area_m2[gid]))
   for(net in nets){
    w<-x$cell_area_m2[gid];pct<-100*wm(as.numeric(x[[paste0('CGS_',net)]][gid]>=threshold),w)
    baseline<-base[network==net,pct_all_land_above_threshold]
    overlaps[[paste(key,net)]]<-data.table(criterion=criterion,network=net,trend_class=sign,intensity_class=labels[j],class_rank=j,n_cells=length(gid),area_m2=sum(w),overlap_pct=pct,land_baseline_pct=baseline,overlap_to_baseline=pct/baseline,CGS_threshold=threshold)
   }
  }
 }
}
areas<-rbindlist(areas);overlaps<-rbindlist(overlaps);thresholds<-rbindlist(thresholds)
original<-fread(file.path(project_root,'Results/Figure4/Figure4_WUE_strong_trend_representation_summary.csv'))
chk<-merge(overlaps[criterion==criteria[1]],original[,.(network,trend_class,intensity_class,original_overlap=pct_area_above_threshold,original_n=n_cells)],by=c('network','trend_class','intensity_class'))
stopifnot(nrow(chk)==30,max(abs(chk$overlap_pct-chk$original_overlap))<1e-8,all(chk$n_cells==chk$original_n))
fwrite(chk,file.path(out,'primary_reproduction_check.csv'))
fwrite(areas,file.path(out,'FDR_trend_area_summary.csv'));fwrite(overlaps,file.path(out,'FDR_CGS_overlap_comparison.csv'));fwrite(thresholds,file.path(out,'FDR_intensity_thresholds.csv'))
comparison<-dcast(overlaps,network+trend_class+intensity_class+class_rank~criterion,value.var=c('overlap_pct','overlap_to_baseline','n_cells','area_m2'))
comparison[,`:=`(overlap_change_percentage_points=overlap_pct_BH_q005-overlap_pct_Unadjusted_p005,ratio_change=overlap_to_baseline_BH_q005-overlap_to_baseline_Unadjusted_p005)]
fwrite(comparison,file.path(out,'FDR_overlap_changes.csv'))
retention<-rbindlist(lapply(c('positive','negative'),function(sign){
 a<-groups[[paste(criteria[1],sign,5,sep='__')]];b<-groups[[paste(criteria[2],sign,5,sep='__')]]
 data.table(trend_class=sign,original_top5_cells=length(a),BH_top5_cells=length(b),original_top5_retained_significant_area_pct=100*sum(x$cell_area_m2[a][x$BH_selected[a]])/sum(x$cell_area_m2[a]),top5_area_jaccard=sum(x$cell_area_m2[intersect(a,b)])/sum(x$cell_area_m2[union(a,b)]))
}))
fwrite(retention,file.path(out,'FDR_top5_membership_comparison.csv'))
# Reference ET is the 2000-2021 mean annual ET used for MODIS functional positions.
et<-rbindlist(lapply(names(groups),function(key){
 ids<-groups[[key]];v<-x$ET[ids];w<-x$cell_area_m2[ids]
 q<-vapply(c(.05,.25,.5,.75,.95),function(p)wq(v,w,p),numeric(1))
 data.table(group_id=key,n_cells=length(ids),area_m2=sum(w),mean_ET=wm(v,w),q05_ET=q[1],q25_ET=q[2],median_ET=q[3],q75_ET=q[4],q95_ET=q[5],pct_area_mean_ET_le_100=100*wm(as.numeric(v<=100),w),pct_area_mean_ET_le_200=100*wm(as.numeric(v<=200),w),pct_area_mean_ET_le_300=100*wm(as.numeric(v<=300),w))
}))
fwrite(et,file.path(out,'ET_reference_mean_distribution_by_group.csv'))
# Source ECDF coordinates for the diagnostic figure, each a deterministic area-weighted reference.
plotkeys<-c('All_eligible_tests',paste(rep(criteria,each=2),rep(c('positive','negative'),2),5,sep='__'))
probs_plot<-seq(.005,.995,length.out=300)
ecdf<-rbindlist(lapply(plotkeys,function(key){ids<-groups[[key]];v<-x$ET[ids];w<-x$cell_area_m2[ids];o<-order(v);cw<-cumsum(w[o])/sum(w);ix<-findInterval(probs_plot,cw,left.open=TRUE)+1L;ix<-pmin(length(o),pmax(1L,ix));data.table(group_id=key,probability=probs_plot,ET_mm_yr=v[o][ix])}))
fwrite(ecdf,file.path(out,'ET_reference_ECDF_plot_data.csv'))
# Land-cover retention for interpretation; no integrated index is replaced.
classret<-x[IGBP_code%in%c(1:12,14),.(n_cells=.N,area_m2=sum(cell_area_m2),primary_sig_area=sum(cell_area_m2[primary_selected]),BH_sig_area=sum(cell_area_m2[BH_selected])),by=.(IGBP_code,IGBP_class)]
classret[,BH_retained_pct_of_primary_sig_area:=100*BH_sig_area/primary_sig_area];fwrite(classret,file.path(out,'FDR_retention_by_IGBP.csv'))
meta<-list(alpha=.05,FDR_method='Benjamini-Hochberg',family='All finite valid WUE slope p-values across the complete native MODISRI CGS analysis domain, before significance/sign/intensity selection',n_tests=sum(x$eligible),BH_raw_p_cutoff=cut,zero_p_values=sum(p==0),zero_slope_eligible=sum(x$eligible & x$WUE_slope==0),primary_mask_discrepancies=raw_mismatch,reference_ET='2000-2021 mean annual ET, not an estimate of annual denominator stability',area_weighting='Original native MODIS cell_area_m2',intensity_groups='Area-weighted absolute slopes ranked separately within sign and significance criterion',CGS_threshold=threshold,baseline_domain='All native analysis land, held fixed across significance criteria',intervals='Sensitivity point estimates only; no new confidence intervals or permutation tests',assumptions='BH sensitivity uses existing OLS p-values; it does not correct model misspecification, temporal dependence, ratio instability or breakpoints. Standard BH control assumes independent or suitably positively dependent tests.',primary_outputs_modified=FALSE)
write_json(meta,file.path(out,'methods_and_QA.json'),auto_unbox=TRUE,pretty=TRUE,digits=16)
saveRDS(list(grid=x,groups=groups),file.path(out,'sensitivity_state.rds'))
capture.output(sessionInfo(),file=file.path(out,'sessionInfo.txt'))
print(areas);print(overlaps[intensity_class=='Top 5%',.(criterion,network,trend_class,overlap_pct,land_baseline_pct,overlap_to_baseline)])
