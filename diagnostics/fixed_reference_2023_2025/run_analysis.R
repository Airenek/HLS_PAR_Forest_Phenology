
suppressPackageStartupMessages({library(tidyverse);library(data.table);library(ragg);library(showtext)})
args<-grep("^--file=",commandArgs(),value=TRUE)
if(length(args)&&basename(sub("^--file=","",args[1]))=="run_analysis.R")setwd(dirname(dirname(dirname(normalizePath(sub("^--file=","",args[1]))))))
out<-"diagnostics/fixed_reference_2023_2025"
for(x in c("data","tables","figures"))dir.create(file.path(out,x),showWarnings=FALSE,recursive=TRUE)
rd<-function(p)as_tibble(fread(p))
q<-rd("data/analysis/qa2_records.csv")%>%mutate(Site=as.character(Site))%>%select(Site,Year,species,phase,annual_EVI=x,annual_PAR=y)
et<-rd("data/EVI/calibration/phenology/evi_annual_seasonal_thresholds.csv")%>%mutate(Site=as.character(Site))
pp<-rd("data/PAR/calibration/phenology/parameters_all.csv")%>%mutate(Site=as.character(Site))
pq<-rd("data/PAR/calibration/phenology/phenology_all.csv")%>%mutate(Site=as.character(Site))
ef<-rd("data/EVI/calibration/phenology/evi_whittaker_fits.csv")%>%mutate(Site=as.character(Site))
eo<-rd("data/EVI/calibration/processed/EVI_unsmoothed_filtered_all_years.csv")%>%mutate(Site=as.character(Site))%>%filter(flag_final_keep==TRUE)
po<-rd("data/PAR/calibration/phenology/smoothed_data_all.csv")%>%mutate(Site=as.character(Number),Year=lubridate::year(as.Date(Date)))%>%filter(flag_csi_valid==TRUE,is.finite(normPAR))
stopifnot(!anyDuplicated(q[c("Site","Year","phase")]),!anyDuplicated(et[c("Site","Year")]),!anyDuplicated(pp[c("Site","Year")]))
x<-q%>%left_join(et%>%select(Site,Year,b_spring,p_spring),by=c("Site","Year"))%>%
 left_join(pp%>%rename(PAR_b_spring=b_spring,PAR_b_autumn=b_autumn,PAR_p_summer=p_summer)%>%select(Site,Year,A1,A2,k1,k2,t1,t2,offset,PAR_b_spring,PAR_b_autumn,PAR_p_summer),by=c("Site","Year"))%>%
 mutate(EVI_low=b_spring,EVI_high=p_spring,
 PAR_low=if_else(phase=="SOS",PAR_b_spring,PAR_b_autumn),PAR_high=PAR_p_summer)%>%
 filter(if_all(c(EVI_low,EVI_high,PAR_low,PAR_high),is.finite))
refs<-x%>%group_by(Site,species,phase)%>%summarise(ref_years=n_distinct(Year),years=paste(sort(unique(Year)),collapse=","),EVI_low_ref=median(EVI_low),EVI_high_ref=median(EVI_high),PAR_low_ref=median(PAR_low),PAR_high_ref=median(PAR_high),.groups="drop")%>%
 mutate(EVI_threshold=(EVI_low_ref+EVI_high_ref)/2,PAR_threshold=(PAR_low_ref+PAR_high_ref)/2,eligible=ref_years>=2&EVI_high_ref>EVI_low_ref&PAR_high_ref>PAR_low_ref)
fwrite(refs,file.path(out,"data","site_reference_levels.csv"))
curve<-function(t,z,th,descending=FALSE){
 if(!is.finite(th)||length(t)<2)return(NA_real_)
 k<-which(if(descending)head(z,-1)>th&tail(z,-1)<=th else head(z,-1)<th&tail(z,-1)>=th)
 if(!length(k))return(NA_real_)
 k<-k[1];t[k]+(th-z[k])/(z[k+1]-z[k])*(t[k+1]-t[k])
}
dd<-x%>%left_join(refs,by=c("Site","species","phase"))%>%filter(eligible)
results<-map_dfr(seq_len(nrow(dd)),function(i){
 z<-dd[i,];fs<-ef%>%filter(Site==z$Site,Year==z$Year)%>%arrange(DOY_cont)
 fs<-fs%>%filter(between(DOY_cont,if(z$phase=="SOS")60 else 230,if(z$phase=="SOS")180 else 330))
 ed<-curve(fs$DOY_cont,fs$fitted,z$EVI_threshold,z$phase=="EOS")
 tt<-seq(1,366,by=.005);v<-z$offset+z$A1/(1+exp(-z$k1*(tt-z$t1)))+z$A2/(1+exp(-z$k2*(tt-z$t2)))
 peak<-which.max(v);inds<-if(z$phase=="SOS")seq_len(peak) else peak:length(tt)
 pd<-curve(tt[inds],v[inds],z$PAR_threshold,z$phase=="EOS")
 eobs<-eo%>%filter(Site==z$Site,Year==z$Year);f_all<-ef%>%filter(Site==z$Site,Year==z$Year)%>%select(DOY_cont,fitted)
 ep<-eobs%>%filter(abs(DOY_cont-ed)<=25);er<-eobs%>%filter(abs(DOY_cont-ed)<=45)%>%inner_join(f_all,by="DOY_cont")
 ermse<-if(is.finite(ed)&&nrow(er))sqrt(mean((er$mean_EVI-er$fitted)^2))else NA_real_
 eqa<-as.integer(is.finite(ed)&&nrow(ep)>0&&any(ep$DOY_cont<ed)&&any(ep$DOY_cont>ed)&&is.finite(ermse)&&ermse<=.08)
 pobs<-po%>%filter(Site==z$Site,Year==z$Year)
 pr<-pobs%>%filter(abs(DOY-pd)<=22.5)
 pred<-function(t)z$offset+z$A1/(1+exp(-z$k1*(t-z$t1)))+z$A2/(1+exp(-z$k2*(t-z$t2)))
 prmse<-if(is.finite(pd)&&nrow(pr)>=3)sqrt(mean((pr$normPAR-pred(pr$DOY))^2))else NA_real_
 pcov<-is.finite(pd)&&sum(pobs$DOY>=pd-30&pobs$DOY<pd)>=3&&sum(pobs$DOY>pd&pobs$DOY<=pd+30)>=3
 # The primary pair is QA2 already, so inherited bound/fallback checks are passed.
 pqa<-as.integer(is.finite(pd)&&pcov&&is.finite(prmse)&&prmse<=.10)

 # Independently recompute the date-dependent QA for the original annual pair.
 ep0<-eobs%>%filter(abs(DOY_cont-z$annual_EVI)<=25)
 er0<-eobs%>%filter(abs(DOY_cont-z$annual_EVI)<=45)%>%inner_join(f_all,by="DOY_cont")
 e0<-nrow(ep0)>0&&any(ep0$DOY_cont<z$annual_EVI)&&any(ep0$DOY_cont>z$annual_EVI)&&nrow(er0)>0&&sqrt(mean((er0$mean_EVI-er0$fitted)^2))<=.08
 pr0<-pobs%>%filter(abs(DOY-z$annual_PAR)<=22.5)
 p0<-nrow(pr0)>=3&&sum(pobs$DOY>=z$annual_PAR-30&pobs$DOY<z$annual_PAR)>=3&&sum(pobs$DOY>z$annual_PAR&pobs$DOY<=z$annual_PAR+30)>=3&&sqrt(mean((pr0$normPAR-pred(pr0$DOY))^2))<=.10
 stopifnot(e0,p0)

 tibble(Site=z$Site,Year=z$Year,species=z$species,phase=z$phase,annual_EVI=z$annual_EVI,annual_PAR=z$annual_PAR,
 fixed_EVI=ed,fixed_PAR=pd,ref_years=z$ref_years,ref_year_list=z$years,EVI_threshold=z$EVI_threshold,PAR_threshold=z$PAR_threshold,
 EVI_RMSE=ermse,PAR_RMSE=prmse,EVI_fixed_QA2=eqa==1,PAR_fixed_QA2=pqa==1,PAR_coverage=pcov)
})
fwrite(results,file.path(out,"data","fixed_reference_site_years.csv"))
paired<-results%>%filter(is.finite(fixed_EVI),is.finite(fixed_PAR),EVI_fixed_QA2,PAR_fixed_QA2)%>%group_by(phase,Site)%>%mutate(n_years=n())%>%ungroup()
fwrite(paired,file.path(out,"data","matched_QA2.csv"))
attr<-map_dfr(c("SOS","EOS"),function(ph)map_dfr(c("All","BE","OK"),function(sp){
 filtersp<-function(d){d<-d%>%filter(phase==ph);if(sp!="All")d<-d%>%filter(species==sp);d}
 a<-filtersp(q);b<-filtersp(results);c<-filtersp(paired)
 tibble(phase=ph,species=sp,primary_annual_QA2=nrow(a),eligible_reference=nrow(b),finite_fixed=sum(is.finite(b$fixed_EVI)&is.finite(b$fixed_PAR)),fixed_EVI_QA2=sum(b$EVI_fixed_QA2),fixed_PAR_QA2=sum(b$PAR_fixed_QA2),matched_QA2=nrow(c),matched_sites=n_distinct(c$Site),within_rows=sum(c$n_years>=2),within_sites=n_distinct(c$Site[c$n_years>=2]),excluded_reference=sum(!filtersp(refs)$eligible),reference_two_year_sites=sum(filtersp(refs)$ref_years==2),reference_three_year_sites=sum(filtersp(refs)$ref_years==3))
}))
fwrite(attr,file.path(out,"tables","attrition.csv"))
stats<-function(d,level){
 if(level=="between")d<-d%>%group_by(Site)%>%summarise(across(c(annual_EVI,annual_PAR,fixed_EVI,fixed_PAR),mean),.groups="drop")
 if(level=="within")d<-d%>%group_by(Site)%>%filter(n()>=2)%>%mutate(across(c(annual_EVI,annual_PAR,fixed_EVI,fixed_PAR),~.x-mean(.x)))%>%ungroup()
 if(nrow(d)<3||n_distinct(d$Site)<3)return(NULL)
 z<-d%>%group_by(Site)%>%summarise(n=n(),ax=sum(annual_EVI),ay=sum(annual_PAR),axx=sum(annual_EVI^2),ayy=sum(annual_PAR^2),axy=sum(annual_EVI*annual_PAR),fx=sum(fixed_EVI),fy=sum(fixed_PAR),fxx=sum(fixed_EVI^2),fyy=sum(fixed_PAR^2),fxy=sum(fixed_EVI*fixed_PAR),.groups="drop")
 set.seed(20261110);B<-10000;k<-nrow(z);W<-t(replicate(B,tabulate(sample.int(k,k,replace=TRUE),nbins=k)))
 n<-drop(W%*%z$n)
 calc<-function(pre){
  sx<-drop(W%*%z[[paste0(pre,"x")]]);sy<-drop(W%*%z[[paste0(pre,"y")]])
  xx<-drop(W%*%z[[paste0(pre,"xx")]]);yy<-drop(W%*%z[[paste0(pre,"yy")]]);xy<-drop(W%*%z[[paste0(pre,"xy")]])
  cx<-xx-sx^2/n;cy<-yy-sy^2/n;cxy<-xy-sx*sy/n
  list(r=cxy/sqrt(cx*cy),slope=cxy/cx,gap=(sy-sx)/n,rmse=sqrt(pmax(0,(xx+yy-2*xy)/n)))
 }
 a<-calc("a");f<-calc("f");ci<-function(v){v<-v[is.finite(v)];if(length(v)<100)return(c(NA_real_,NA_real_));unname(quantile(v,c(.025,.975)))}
 map_dfr(c("annual","fixed"),function(v){
  d0<-if(v=="annual")a else f;xx<-d[[paste0(v,"_EVI")]];yy<-d[[paste0(v,"_PAR")]]
  rci<-ci(d0$r);sci<-ci(d0$slope);gci<-ci(d0$gap);rmsci<-ci(d0$rmse)
  tibble(variant=v,level=level,n=nrow(d),sites=n_distinct(d$Site),r=cor(xx,yy),r_lo=rci[1],r_hi=rci[2],slope=cov(xx,yy)/var(xx),slope_lo=sci[1],slope_hi=sci[2],mean_PAR_minus_EVI=mean(yy-xx),gap_lo=gci[1],gap_hi=gci[2],rmse=sqrt(mean((yy-xx)^2)),rmse_lo=rmsci[1],rmse_hi=rmsci[2],
   diff_r_lo=if(v=="fixed")ci(f$r-a$r)[1]else NA_real_,diff_r_hi=if(v=="fixed")ci(f$r-a$r)[2]else NA_real_,
   diff_rmse_lo=if(v=="fixed")ci(f$rmse-a$rmse)[1]else NA_real_,diff_rmse_hi=if(v=="fixed")ci(f$rmse-a$rmse)[2]else NA_real_)
 })
}
summary<-map_dfr(c("SOS","EOS"),function(ph)map_dfr(c("All","BE","OK"),function(sp){
 z<-paired%>%filter(phase==ph);if(sp!="All")z<-z%>%filter(species==sp)
 map_dfr(c("pooled","between","within"),function(lev){t<-stats(z,lev);if(is.null(t))return(tibble());t%>%mutate(phase=ph,species=sp,.before=1)})
}))
fwrite(summary,file.path(out,"tables","comparison.csv"))

# Diagnostic 2x2 substitutions use the identical doubly-QA2 matched observations;
# they introduce no additional extraction or model-selection variants.
factorial<-map_dfr(c("SOS","EOS"),function(ph)map_dfr(c("All","BE","OK"),function(sp){
 z<-paired%>%filter(phase==ph);if(sp!="All")z<-filter(z,species==sp)
 map_dfr(c("annual_annual","fixed_annual","annual_fixed","fixed_fixed"),function(v){
  dd<-z%>%mutate(fixed_EVI=if(v%in%c("fixed_annual","fixed_fixed"))fixed_EVI else annual_EVI,
                 fixed_PAR=if(v%in%c("annual_fixed","fixed_fixed"))fixed_PAR else annual_PAR)
  a<-stats(dd,"within");if(is.null(a))return(tibble())
  a%>%filter(variant=="fixed")%>%mutate(phase=ph,species=sp,combination=v,.before=1)%>%select(phase,species,combination,n,sites,r,r_lo,r_hi,diff_r_lo,diff_r_hi)
 })
}))
fwrite(factorial,file.path(out,"tables","within_component_substitutions.csv"))

beech_eos<-paired%>%filter(phase=="EOS",species=="BE")
loo<-map_dfr(unique(beech_eos$Site),function(st){
 z<-beech_eos%>%filter(Site!=st)%>%group_by(Site)%>%mutate(ax=annual_EVI-mean(annual_EVI),ay=annual_PAR-mean(annual_PAR),fx=fixed_EVI-mean(fixed_EVI),fy=fixed_PAR-mean(fixed_PAR))%>%ungroup()
 tibble(omitted=st,annual_r=cor(z$ax,z$ay),fixed_r=cor(z$fx,z$fy))
})
fwrite(loo,file.path(out,"tables","beech_leave_one_site_out.csv"))


shifts<-paired%>%group_by(phase,species)%>%summarise(n=n(),sites=n_distinct(Site),EVI_mean_shift=mean(fixed_EVI-annual_EVI),EVI_median_shift=median(fixed_EVI-annual_EVI),PAR_mean_shift=mean(fixed_PAR-annual_PAR),PAR_median_shift=median(fixed_PAR-annual_PAR),.groups="drop")
fwrite(shifts,file.path(out,"tables","date_shifts_by_species.csv"))
# The within-site annual correlation must match a direct independently centered calculation.
for(ph in c("SOS","EOS"))for(sp in c("All","BE","OK")){
 z<-paired%>%filter(phase==ph);if(sp!="All")z<-filter(z,species==sp)
 z<-z%>%group_by(Site)%>%filter(n()>=2)%>%mutate(a=annual_EVI-mean(annual_EVI),b=annual_PAR-mean(annual_PAR),c=fixed_EVI-mean(fixed_EVI),d=fixed_PAR-mean(fixed_PAR))%>%ungroup()
 st<-summary%>%filter(phase==ph,species==sp,level=="within")
 if(nrow(st)==2)stopifnot(abs(st$r[st$variant=="annual"]-cor(z$a,z$b))<1e-10,abs(st$r[st$variant=="fixed"]-cor(z$c,z$d))<1e-10)
}
stopifnot(all(refs$years %in% c("2023","2024","2025","2023,2024","2023,2025","2024,2025","2023,2024,2025")),all(paired$ref_years>=2),!anyDuplicated(paired[c("Site","Year","phase")]))
source("diagnostics/fixed_reference_2023_2025/scripts/figure_within_site_comparison.R",local=TRUE)
capture.output(sessionInfo(),file=file.path(out,"session_info.txt"))
cat("\nATTRITION\n");print(attr,n=20,width=200)
cat("\nSUMMARY\n");print(summary%>%filter(level%in%c("pooled","within")),n=50,width=220)
cat("\nPASS: matching, reference years, QA and direct correlation checks\n")

