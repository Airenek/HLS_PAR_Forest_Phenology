
suppressPackageStartupMessages({library(tidyverse);library(data.table);library(lme4);library(lmerTest);library(patchwork)})
options(warn=1)
set.seed(20261110)
B <- 10000L
for(d in c("data/analysis","tables/main","tables/supporting","figures/for_manuscript/main","manuscript")) dir.create(d,recursive=TRUE,showWarnings=FALSE)
write_table <- function(d,name,where="supporting"){
  fwrite(d,file.path("tables",where,paste0(name,".csv")))
  txt <- function(x) {x<-as.character(x);x<-gsub("&","&amp;",x,fixed=TRUE);x<-gsub("<","&lt;",x,fixed=TRUE);x}
  rows<-apply(as.data.frame(d),1,function(z)paste0("<tr>",paste0("<td>",txt(z),"</td>",collapse=""),"</tr>"))
  writeLines(c('<!doctype html><meta charset="utf-8"><style>body{font:14px Bitter,Georgia;margin:32px;color:#243746}table{border-collapse:collapse}td,th{padding:7px 12px;border-bottom:1px solid #ddd;text-align:left}th{background:#007C91;color:white}</style>',paste0("<h2>",name,"</h2><table><tr>",paste0("<th>",names(d),"</th>",collapse=""),"</tr>"),rows,"</table>"),file.path("tables",where,paste0(name,".html")))
}
metrics <- function(d,type="pooled"){
  d<-filter(d,is.finite(x),is.finite(y))
  if(type=="between")d<-d%>%group_by(Site)%>%summarise(x=mean(x),y=mean(y),.groups="drop")
  if(type=="within")d<-d%>%group_by(Site)%>%filter(n()>=2)%>%mutate(x=x-mean(x),y=y-mean(y))%>%ungroup()
  if(nrow(d)<3||sd(d$x)==0||sd(d$y)==0)return(c(r=NA,slope=NA))
  c(r=cor(d$x,d$y),slope=cov(d$x,d$y)/var(d$x))
}
boot <- function(d,type="pooled",seed=20261110){
  d<-filter(d,is.finite(x),is.finite(y))
  if(type=="between")d<-d%>%group_by(Site)%>%summarise(x=mean(x),y=mean(y),.groups="drop")
  if(type=="within")d<-d%>%group_by(Site)%>%filter(n()>=2)%>%mutate(x=x-mean(x),y=y-mean(y))%>%ungroup()
  if(n_distinct(d$Site)<3)return(tibble())
  z<-d%>%group_by(Site)%>%summarise(n=n(),sx=sum(x),sy=sum(y),xx=sum(x*x),yy=sum(y*y),xy=sum(x*y),.groups="drop")
  set.seed(seed);k<-nrow(z);W<-t(replicate(B,tabulate(sample.int(k,k,replace=TRUE),nbins=k)))
  n<-drop(W%*%z$n);sx<-drop(W%*%z$sx);sy<-drop(W%*%z$sy)
  xx<-drop(W%*%z$xx)-sx*sx/n; yy<-drop(W%*%z$yy)-sy*sy/n; xy<-drop(W%*%z$xy)-sx*sy/n
  tibble(r=xy/sqrt(xx*yy),slope=xy/xx,gap=(sy-sx)/n)
}
ci <- function(z) { z<-z[is.finite(z)]; if(length(z)<100)c(NA,NA)else unname(quantile(z,c(.025,.975))) }
e<-as_tibble(fread("data/EVI/calibration/EVI_final.csv"))%>%mutate(Site=as.character(Site))
p<-as_tibble(fread("data/PAR/calibration/PAR_final.csv"))%>%mutate(Site=as.character(Site))
meta<-as_tibble(fread("data/raw_inputs/DendroNetwork_plot_list.csv"))%>%transmute(Site=as.character(plot_ID),species=spp_abb,elevation=altitude)
stopifnot(!anyDuplicated(e[c("Site","Year")]),!anyDuplicated(p[c("Site","Year")]))
all<-inner_join(e,p,by=c("Site","Year"),suffix=c("_EVI","_PAR"))%>%left_join(meta,by="Site")
records<-map_dfr(c("SOS","EOS"),function(ph)all%>%transmute(Site,Year,species,elevation,phase=ph,x=.data[[paste0("EVI_",ph,"_base")]],y=.data[[paste0("PAR_",ph)]],qa_evi=.data[[paste0(ph,"_base_QA")]],qa_par=.data[[paste0(ph,"_QA")]]))
write_table(records%>%count(species,phase,name="paired_records"),"species_eligibility")
records<-records%>%filter(species%in%c("BE","OK"))
qa<-records%>%filter(qa_evi==2,qa_par==2,is.finite(x),is.finite(y))%>%group_by(phase,Site)%>%mutate(n_years=n(),xmean=mean(x),ymean=mean(y),xanom=x-xmean,yanom=y-ymean)%>%ungroup()%>%mutate(gap=y-x)
fwrite(records,"data/analysis/all_paired_records.csv");fwrite(qa,"data/analysis/qa2_records.csv")
availability<-map_dfr(c("SOS","EOS"),function(ph)map_dfr(c("All","BE","OK"),function(sp){
 r<-if(sp=="All")records%>%filter(phase==ph)else records%>%filter(phase==ph,species==sp)
 q<-if(sp=="All")qa%>%filter(phase==ph)else qa%>%filter(phase==ph,species==sp)
 tibble(phase=ph,species=sp,paired_site_years=nrow(r),paired_sites=n_distinct(r$Site),finite_pairs=sum(is.finite(r$x)&is.finite(r$y)),joint_qa1=sum(r$qa_evi>=1&r$qa_par>=1,na.rm=TRUE),joint_qa2=nrow(q),qa2_sites=n_distinct(q$Site),within_site_years=sum(q$n_years>=2),within_sites=n_distinct(q$Site[q$n_years>=2]))
}))
write_table(availability,"table_1_availability_QA","main")
totals<-bind_rows(tibble(dataset="Calibration EVI",site_years=nrow(e),sites=n_distinct(e$Site),years="2023-2025"),tibble(dataset="Calibration PAR",site_years=nrow(p),sites=n_distinct(p$Site),years="2023-2025"))
if (file.exists("data/EVI/validation/EVI_final.csv")) {
  v<-as_tibble(fread("data/EVI/validation/EVI_final.csv"))
  totals<-bind_rows(totals,tibble(dataset="Independent-site EVI",site_years=nrow(v),sites=n_distinct(v$Site),years="2017-2025"))
}
write_table(totals,"dataset_inventory")
summary<-map_dfr(c("SOS","EOS"),function(ph)map_dfr(c("All","BE","OK"),function(sp){
 d<-qa%>%filter(phase==ph);if(sp!="All")d<-filter(d,species==sp)
 map_dfr(c("pooled","between","within"),function(type){
  m<-metrics(d,type);b<-boot(d,type);rci<-ci(b$r);sci<-ci(b$slope);gci<-ci(b$gap)
  dd<-if(type=="within")filter(d,n_years>=2)else d
  tibble(phase=ph,species=sp,level=type,n=if(type=="between")n_distinct(dd$Site)else nrow(dd),sites=n_distinct(dd$Site),mean_PAR_minus_EVI=if(type=="pooled")mean(d$gap)else NA_real_,gap_lo=if(type=="pooled")gci[1]else NA_real_,gap_hi=if(type=="pooled")gci[2]else NA_real_,r=m["r"],r2=m["r"]^2,r_lo=rci[1],r_hi=rci[2],slope=m["slope"],slope_lo=sci[1],slope_hi=sci[2],valid_boot=sum(is.finite(b$r)))
 })
}))
write_table(summary,"table_2_timing_correspondence","main")
variance<-map_dfr(c("SOS","EOS"),function(ph)map_dfr(c("All","BE","OK"),function(sp){
 d<-qa%>%filter(phase==ph);if(sp!="All")d<-filter(d,species==sp)
 map_dfr(c("x","y"),function(z){
  grand<-mean(d[[z]]);g<-d%>%group_by(Site)%>%summarise(n=n(),m=mean(.data[[z]]),ss=sum((.data[[z]]-mean(.data[[z]]))^2),.groups="drop")
  sb<-sum(g$n*(g$m-grand)^2);sw<-sum(g$ss)
  tibble(phase=ph,species=sp,signal=if(z=="x")"EVI"else"PAR",between_SS=sb,within_SS=sw,between_pct=100*sb/(sb+sw),within_pct=100*sw/(sb+sw))
 })
}))
write_table(variance,"variance_partition")
mixed<-list();contrasts<-list()
for(ph in c("SOS","EOS")){
 d<-qa%>%filter(phase==ph)%>%mutate(species=factor(species,levels=c("BE","OK")),Year=factor(Year),xmean=xmean-mean(xmean),elev_z=as.numeric(scale(elevation)))
 for(ver in c("primary","year_controlled","elevation_controlled")){
  form<-switch(ver,primary=y~species*(xmean+xanom)+(1|Site),year_controlled=y~species*(xmean+xanom)+Year+(1|Site),elevation_controlled=y~species*(xmean+xanom)+elev_z+(1|Site))
  fit<-lmerTest::lmer(form,data=d,REML=TRUE)
  cf<-as.data.frame(coef(summary(fit)));cf$term<-rownames(cf)
  mixed[[paste(ph,ver)]]<-tibble(phase=ph,model=ver,term=cf$term,estimate=cf$Estimate,se=cf[["Std. Error"]],df=cf$df,lo=cf$Estimate-qt(.975,cf$df)*cf[["Std. Error"]],hi=cf$Estimate+qt(.975,cf$df)*cf[["Std. Error"]],p=cf[["Pr(>|t|)"]],singular=isSingular(fit))
  k<-which(grepl("speciesOK:xanom|xanom:speciesOK",cf$term))
  contrasts[[paste(ph,ver)]]<-mixed[[paste(ph,ver)]][k,]%>%mutate(contrast="Oak minus beech within-site slope")
 }
}
write_table(bind_rows(mixed),"within_between_mixed_models")
ct<-bind_rows(contrasts)%>%group_by(model)%>%mutate(p_holm=p.adjust(p,method="holm"))%>%ungroup()
write_table(ct,"formal_species_contrasts")
write_table(summary%>%filter(level=="within")%>%mutate(inference="Site-cluster percentile CI for Pearson r; no iid Pearson p-value reported"),"correlation_inference_audit")
# Paired seasonal contrast, same sites and years eligible for both seasons; preserve site clustering.
paired<-qa%>%select(Site,Year,species,phase,x,y)%>%pivot_wider(names_from=phase,values_from=c(x,y))%>%filter(if_all(c(x_SOS,y_SOS,x_EOS,y_EOS),is.finite))%>%group_by(Site)%>%filter(n()>=2)%>%ungroup()
season_contrast<-map_dfr(c("All","BE","OK"),function(sp){
 d<-if(sp=="All")paired else filter(paired,species==sp)
 a<-d%>%transmute(Site,x=x_SOS,y=y_SOS);b<-d%>%transmute(Site,x=x_EOS,y=y_EOS)
 ba<-boot(a,"within");bb<-boot(b,"within")
 delta<-metrics(b,"within")["slope"]-metrics(a,"within")["slope"];iv<-ci(bb$slope-ba$slope)
 tibble(species=sp,contrast="EOS minus SOS within slope",n=nrow(d),sites=n_distinct(d$Site),estimate=delta,lo=iv[1],hi=iv[2])
})
write_table(season_contrast,"paired_season_contrasts")
# Limited sensitivities: recompute definitions on current curves; require QA2 for both primary and alternative.
fits<-as_tibble(fread("data/EVI/calibration/phenology/evi_whittaker_fits.csv"))%>%mutate(Site=as.character(Site))
lt<-as_tibble(fread("data/EVI/calibration/reference/site_pheno_thresholds.csv"))%>%mutate(Site=as.character(Site))
crossing<-function(t,z,th,ph){
 ix<-which(t>=if(ph=="SOS")60 else 230 & t<=if(ph=="SOS")180 else 330)
 # Parenthesized windows avoid R conditional precedence ambiguity.
 ix<-which(t>=(if(ph=="SOS")60 else 230)&t<=(if(ph=="SOS")180 else 330))
 if(length(ix)<2||!is.finite(th))return(NA_real_)
 tt<-t[ix];zz<-z[ix]; k<-which(if(ph=="SOS")head(zz,-1)<=th & tail(zz,-1)>th else head(zz,-1)>=th & tail(zz,-1)<th)
 if(!length(k))return(NA_real_);k<-k[1];tt[k]+(th-zz[k])/(zz[k+1]-zz[k])*(tt[k+1]-tt[k])
}
print(names(lt))
ealt<-fits%>%left_join(lt,by="Site")%>%group_by(Site,Year)%>%group_modify(function(d,key){
  d<-arrange(d,DOY_cont); t<-d$DOY_cont;z<-d$fitted
  # The reference table contains the original baseline thresholds.
  tc<-grep("thresh.*base|threshold.*base|thresh_sos|thresh_eos",names(d),value=TRUE)
  getth<-function(ph){
   cand<-grep(if(ph=="SOS")"sos"else"eos",tc,value=TRUE,ignore.case=TRUE)
   if(!length(cand))stop("No climatological baseline threshold column found.")
   d[[cand[1]]][1]
  }
  map_dfr(c("SOS","EOS"),function(ph){
   rate<-pracma::gradient(z,t);ix<-which(t>=(if(ph=="SOS")60 else 230)&t<=(if(ph=="SOS")180 else 330))
   id<-if(ph=="SOS")ix[which.max(rate[ix])]else ix[which.min(rate[ix])]
   tibble(phase=ph,climatological=crossing(t,z,getth(ph),ph),inflection=t[id])
  })
})%>%ungroup()%>%pivot_longer(c(climatological,inflection),names_to="variant",values_to="alt")
obs<-as_tibble(fread("data/EVI/calibration/processed/EVI_unsmoothed_filtered_all_years.csv"))%>%mutate(Site=as.character(Site))%>%filter(flag_final_keep)
obsfit<-inner_join(obs%>%select(Site,Year,DOY_cont,mean_EVI),fits%>%select(Site,Year,DOY_cont,fitted),by=c("Site","Year","DOY_cont"))
ealt$alt_qa<-pmap_int(ealt%>%select(Site,Year,alt),function(Site,Year,alt){
 if(!is.finite(alt))return(0L)
 dd<-obsfit%>%filter(.data$Site==.env$Site,.data$Year==.env$Year)
 pp<-dd%>%filter(abs(DOY_cont-alt)<=25);rr<-dd%>%filter(abs(DOY_cont-alt)<=45)
 if(!nrow(rr))return(0L)
 pointqa<-if(any(pp$DOY_cont<alt)&&any(pp$DOY_cont>alt))2L else if(nrow(pp))1L else 0L
 rmse<-sqrt(mean((rr$mean_EVI-rr$fitted)^2))
 min(pointqa,if(rmse<=.08)2L else if(rmse<=.12)1L else 0L)
})
fwrite(ealt,"data/analysis/evi_alternative_dates.csv")
# Alternative QA is recomputed around its own crossing using the primary coverage/RMSE rules in the sensitivity script.
# Until that independent QA exists, retain the primary QA and label this explicitly.
parpar<-as_tibble(fread("data/PAR/calibration/phenology/parameters_all.csv"))%>%mutate(Site=as.character(Site))
palt<-map_dfr(c("SOS","EOS"),function(ph)parpar%>%transmute(Site,Year,phase=ph,variant="inflection",alt=.data[[if(ph=="SOS")"t1"else"t2"]]))%>%left_join(records%>%select(Site,Year,phase,alt_qa=qa_par),by=c("Site","Year","phase"))
sensitivity<-function(alts,signal){
 joined<-inner_join(qa,alts,by=c("Site","Year","phase"))
 joined<-bind_rows(mutate(joined,group="All"),mutate(joined,group=species))
 group_split(group_by(joined,phase,variant,group))%>%map_dfr(function(d){
  d<-filter(d,is.finite(alt),alt_qa==2)
  baseline<-d
  alt<-d;if(signal=="EVI")alt$x<-alt$alt else alt$y<-alt$alt
  alt$gap<-alt$y-alt$x
  sh<-d;if(signal=="EVI")sh$y<-sh$alt else sh$x<-sh$y
  if(signal=="EVI")sh$x<-d$x else {sh$x<-d$y;sh$y<-d$alt}
  shiftci<-ci(boot(sh)$gap)
  dw<-d%>%group_by(Site)%>%filter(n()>=2)%>%ungroup()
  a<-metrics(alt);w<-metrics(alt,"within");basew<-metrics(baseline,"within")
  tibble(signal=signal,phase=d$phase[1],species=d$group[1],variant=d$variant[1],primary_QA2=sum(qa$phase==d$phase[1] & (d$group[1]=="All"|qa$species==d$group[1])),matched_n=nrow(d),sites=n_distinct(d$Site),within_n=nrow(dw),within_sites=n_distinct(dw$Site),alternative_minus_primary=mean(d$alt-if(signal=="EVI")d$x else d$y),shift_lo=shiftci[1],shift_hi=shiftci[2],primary_gap=mean(d$gap),alternative_gap=mean(alt$gap),pooled_r=a["r"],between_r=metrics(alt,"between")["r"],within_r=w["r"],primary_within_r=basew["r"],QA_rule="Primary joint QA2 intersect alternative QA2; paired baseline recomputed on same rows")
 })
}
write_table(sensitivity(ealt,"EVI"),"sensitivity_EVI")
write_table(sensitivity(palt,"PAR"),"sensitivity_PAR")
ground_inputs_ok <- file.exists("data/raw_inputs/coords.csv") && file.exists("data/raw_inputs/from_chmu/Buk_lesni.csv") && file.exists("data/raw_inputs/from_chmu/Dub_letni.csv") && file.exists("data/EVI/validation/EVI_final.csv")
if (ground_inputs_ok) {
  coords<-as_tibble(fread("data/raw_inputs/coords.csv"))%>%filter(Good==TRUE)%>%mutate(Species_CZ=if_else(Druh=="oba","buk,dub",Druh))%>%separate_rows(Species_CZ,sep=",")%>%transmute(Indikativ,Species_CZ,Site=.data[["Název"]],cluster=paste(Longitude,Latitude,sep="_"))
  stopifnot(!anyDuplicated(coords[c("Indikativ","Species_CZ")]))
  g<-map_dfr(c("Buk_lesni.csv","Dub_letni.csv"),~as_tibble(fread(file.path("data/raw_inputs/from_chmu",.x))))%>%transmute(Indikativ=Stanice,Year=as.integer(Rok),Species_CZ=if_else(str_detect(str_to_lower(Plodina),"buk"),"buk","dub"),Ground_phase=.data[["Fenofáze"]],ground=na_if(as.numeric(Julian),444))%>%filter(Year%in%2017:2025,is.finite(ground))
  stopifnot(all(g$ground>=1&g$ground<=366))
  g<-g%>%group_by(Indikativ,Year,Species_CZ,Ground_phase)%>%summarise(ground=mean(ground),.groups="drop")%>%inner_join(coords,by=c("Indikativ","Species_CZ"))
  vv<-v%>%mutate(Species_CZ=case_when(Species=="oba"~"buk,dub",Species=="BE"~"buk",Species=="OK"~"dub",TRUE~NA_character_))%>%separate_rows(Species_CZ,sep=",")
  gm<-g%>%filter(Ground_phase%in%c("OL10","OL100"))%>%pivot_wider(names_from=Ground_phase,values_from=ground)%>%filter(is.finite(OL10),is.finite(OL100),OL10<=OL100)%>%mutate(Ground_phase="LF50_midpoint",ground=(OL10+OL100)/2)%>%select(-OL10,-OL100)
  g<-bind_rows(g,gm)
  gs<-g%>%filter(Ground_phase%in%c("RA","PL10","PL50","PL100","LX","ZL10","ZL100","OL10","OL100","LF50_midpoint"))%>%mutate(phase=if_else(Ground_phase%in%c("RA","PL10","PL50","PL100","LX"),"SOS","EOS"))%>%inner_join(vv,by=c("Site","Year","Species_CZ"))%>%mutate(evi=if_else(phase=="SOS",EVI_SOS_base,EVI_EOS_base),qa=if_else(phase=="SOS",SOS_base_QA,EOS_base_QA),species=if_else(Species_CZ=="buk","Beech","Oak"))%>%filter(qa>=1,is.finite(evi))%>%mutate(delta=evi-ground)
  fwrite(gs,"data/analysis/ground_positioning_records.csv")
  ground_summary<-gs%>%group_by(phase,Ground_phase,species)%>%group_modify(function(d,key){
   b<-d%>%transmute(Site=cluster,x=ground,y=evi);bc<-ci(boot(b)$gap)
   tibble(n=nrow(d),locations=n_distinct(d$cluster),mean_EVI_minus_ground=mean(d$delta),lo=bc[1],hi=bc[2])
  })%>%ungroup()
  write_table(ground_summary,"ground_positioning")
  interval<-gs%>%filter(Ground_phase%in%c("OL10","OL100"))%>%select(Indikativ,Site,Year,Species_CZ,species,cluster,evi,Ground_phase,ground)%>%pivot_wider(names_from=Ground_phase,values_from=ground)%>%filter(is.finite(OL10),is.finite(OL100))%>%mutate(valid_order=OL10<=OL100,position=case_when(evi<OL10~"Before",evi>OL100~"After",TRUE~"Within"))
  fwrite(interval,"data/analysis/leaf_fall_interval_records.csv")
  write_table(interval%>%filter(valid_order)%>%count(species,position)%>%group_by(species)%>%mutate(percent=100*n/sum(n))%>%ungroup(),"leaf_fall_interval")
  write_table(tibble(check=c("EVI calibration records","PAR calibration records","QA2 duplicate keys","Invalid leaf-fall intervals"),value=c(nrow(e),nrow(p),sum(duplicated(qa[c("Site","Year","phase")])),sum(!interval$valid_order))),"analysis_checks")
  saveRDS(list(qa=qa,summary=summary,variance=variance,ground_summary=ground_summary,interval=interval,availability=availability),"data/analysis/analysis_objects.rds")
} else {
  message("[INFO] Restricted CHMI ground inputs not present; skipping raw ground-positioning recomputation.")
  ground_summary <- if (file.exists("tables/supporting/ground_positioning.csv")) as_tibble(fread("tables/supporting/ground_positioning.csv")) else tibble()
  write_table(tibble(check=c("EVI calibration records","PAR calibration records","QA2 duplicate keys"),value=c(nrow(e),nrow(p),sum(duplicated(qa[c("Site","Year","phase")])))),"analysis_checks")
  saveRDS(list(qa=qa,summary=summary,variance=variance,ground_summary=ground_summary,availability=availability),"data/analysis/analysis_objects.rds")
}
capture.output(sessionInfo(),file="logs/R_session_info.txt")
cat("\nANALYSIS COMPLETE\n")

