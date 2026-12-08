
q<-as_tibble(fread("data/analysis/qa2_records.csv"))%>%mutate(Site=as.character(Site))
s<-as_tibble(fread("tables/main/table_2_timing_correspondence.csv"))
b<-as_tibble(fread("data/calibration/final_model_transfer/final_model_outer_predictions.csv"))%>%mutate(Site=as.character(Site))
stopifnot(all(q$species%in%c("BE","OK")),all(q$qa_evi==2),all(q$qa_par==2),!anyDuplicated(q[c("Site","Year","phase")]))
comp<-inner_join(q,b,by=c("Site","Year","phase"))
stopifnot(nrow(comp)==nrow(q),max(abs(comp$x-comp$EVI50_DOY))<1e-7,max(abs(comp$y-comp$observed_PAR_DOY))<1e-7)
stopifnot(max(abs(q$gap-(q$y-q$x)))<1e-10)
for(ph in c("SOS","EOS")){
 d<-filter(q,phase==ph)
 st<-filter(s,phase==ph,species=="All",level=="pooled")
 stopifnot(abs(st$r-cor(d$x,d$y))<1e-10,abs(st$mean_PAR_minus_EVI-mean(d$gap))<1e-10)
}
scripts<-list.files("scripts",pattern="[.]R$",recursive=TRUE,full.names=TRUE)
# Historical snapshots are not executable and not on the active pipeline path.
for(f in setdiff(scripts,c("scripts/path_guard.R","scripts/validate.R"))){
 lines<-readLines(f,warn=FALSE)
 active<-lines[!grepl("^\\s*#",lines)]
 stopifnot(!any(grepl("(?<![A-Za-z:])\\b[A-Za-z]:[/\\\\](?![nr])|hubert\\.local|final_manuscript_stuff",active,perl=TRUE)))
 parse(f)
}
img<-list.files("figures/for_manuscript/main",pattern="[.]png$",full.names=TRUE)
extra<-c(list.files("figures/for_manuscript/supplementary",pattern="[.]png$",full.names=TRUE),list.files("supplementary_publication/figures",pattern="[.]png$",full.names=TRUE))
stopifnot(length(img)>=4,length(extra)>=1,all(file.info(c(img,extra))$size>10000))
writeLines(c("PASS: beech/oak eligibility and QA2","PASS: unique site-year-season keys","PASS: exact agreement with rerun nested LOSO inputs","PASS: PAR-EVI sign and correlation recomputation","PASS: active scripts parse and contain no original-branch data paths","PASS: expected figure outputs"),"logs/validation_summary.txt")
cat("VALIDATION PASSED\n")

for(type in c("pooled","between","within")){
 d<-filter(q,phase=="EOS")
 if(type=="within")d<-d%>%group_by(Site)%>%filter(n()>=2)%>%ungroup()
 fast<-boot(d,type);sites<-sort(unique(d$Site))
 set.seed(20261110)
 direct<-replicate(10,{
  sampled<-sample.int(length(sites),length(sites),replace=TRUE)
  bd<-map2_dfr(sites[sampled],seq_along(sampled),function(st,i)filter(d,Site==st)%>%mutate(Site=as.character(i)))
  metrics(bd,type)["r"]
 })
 stopifnot(max(abs(fast$r[1:10]-direct))<1e-9)
}
cat("PASS: vectorized bootstrap agrees with explicit resampled datasets\n")
cat("PASS: vectorized bootstrap versus explicit resampled datasets\n",file="logs/validation_summary.txt",append=TRUE)

if (file.exists("scripts/manuscript_figures/figure_manifest.json")) {
  fm<-jsonlite::fromJSON("scripts/manuscript_figures/figure_manifest.json")
  stopifnot(all(file.exists(fm$file)),all(file.exists(fm$script)),!anyDuplicated(fm$file))
  actual<-list.files("figures/for_manuscript",pattern="[.]png$",recursive=TRUE,full.names=TRUE)
  stopifnot(setequal(gsub("\\\\","/",actual),fm$file))
  cat("PASS: exact figure manifest\n")
  cat("PASS: exact figure manifest\n",file="logs/validation_summary.txt",append=TRUE)
} else {
  cat("SKIPPED: exact figure manifest (optional scripts/manuscript_figures/figure_manifest.json not present)\n")
  cat("SKIPPED: exact figure manifest (optional scripts/manuscript_figures/figure_manifest.json not present)\n",file="logs/validation_summary.txt",append=TRUE)
}

if (file.exists("data/analysis/ground_anomaly_records.csv") && file.exists("tables/supporting/ground_anomaly_correspondence.csv")) {
  ga<-as_tibble(fread("data/analysis/ground_anomaly_records.csv"))
  gst<-as_tibble(fread("tables/supporting/ground_anomaly_correspondence.csv"))
  stopifnot(!anyDuplicated(ga[c("cluster","species","Year","phase")]))
  means<-ga%>%group_by(cluster,species,phase)%>%summarise(x=mean(x),y=mean(y),.groups="drop")
  stopifnot(max(abs(c(means$x,means$y)))<1e-9)
  for(i in seq_len(nrow(gst))){z<-filter(ga,phase==gst$phase[i],species==gst$species[i]);stopifnot(nrow(z)==gst$n[i],n_distinct(z$cluster)==gst$sites[i],abs(cor(z$x,z$y)-gst$r[i])<1e-10)}
  z<-filter(ga,phase=="SOS",species=="Beech");ids<-sort(unique(z$cluster));set.seed(42)
  for(i in 1:12){idsb<-sample(ids,length(ids),replace=TRUE);zz<-bind_rows(lapply(idsb,function(k)filter(z,cluster==k)));cs<-z%>%group_by(cluster)%>%summarise(xx=sum(x*x),yy=sum(y*y),xy=sum(x*y),.groups="drop");cs<-cs[match(idsb,cs$cluster),];fast<-sum(cs$xy)/sqrt(sum(cs$xx)*sum(cs$yy));stopifnot(abs(fast-cor(zz$x,zz$y))<1e-10)}
  cat("PASS: ground anomaly samples, centering, and explicit ecological bootstrap\n")
  cat("PASS: ground anomaly samples, centering, and explicit ecological bootstrap\n",file="logs/validation_summary.txt",append=TRUE)
} else {
  cat("SKIPPED: individual-level CHMI ground anomaly checks (restricted data/analysis/ground_anomaly_records.csv not present)\n")
  cat("SKIPPED: individual-level CHMI ground anomaly checks (restricted data/analysis/ground_anomaly_records.csv not present)\n",file="logs/validation_summary.txt",append=TRUE)
}

bm<-as_tibble(fread("data/calibration/final_model_transfer/final_model_metrics.csv"))
if (file.exists("tables/supporting/figure_transfer_benchmark.csv")) {
  bf<-as_tibble(fread("tables/supporting/figure_transfer_benchmark.csv"))%>%mutate(method=recode(method,'Raw EVI'='RAW_EVI50','Global offset'='GLOBAL_OFFSET','Species offset'='SPECIES_OFFSET','Nested selection'='NESTED_SELECTED'))
  cc<-inner_join(bf,bm,by=c("phase","method"));stopifnot(nrow(cc)==8,max(abs(cc$rmse-cc$RMSE))<1e-9)
  cat("PASS: benchmark figure table cross-check\n")
  cat("PASS: benchmark figure table cross-check\n",file="logs/validation_summary.txt",append=TRUE)
} else {
  cat("SKIPPED: optional figure_transfer_benchmark.csv cross-check (file not present)\n")
  cat("SKIPPED: optional figure_transfer_benchmark.csv cross-check (file not present)\n",file="logs/validation_summary.txt",append=TRUE)
}

year_controlled_check<-as_tibble(fread("tables/supporting/year_controlled_correspondence.csv"))
stopifnot(nrow(year_controlled_check)==6,all(year_controlled_check$valid_boot>=9500),all(year_controlled_check$total_boot==10000))
for(i in seq_len(nrow(year_controlled_check))){
 row<-year_controlled_check[i,];z<-filter(q,phase==row$phase,n_years>=2);if(row$species!="All")z<-filter(z,species==row$species)
 xx<-resid(lm(x~factor(Site)+factor(Year),data=z));yy<-resid(lm(y~factor(Site)+factor(Year),data=z))
 stopifnot(nrow(z)==row$n,n_distinct(z$Site)==row$sites,abs(cor(xx,yy)-row$r)<1e-9,abs(sum(xx*yy)/sum(xx^2)-row$slope)<1e-9,row$r_lo<=row$r_hi,row$slope_lo<=row$slope_hi)
}
cat("PASS: site/year adjusted partial correlations and slopes, sample sizes and valid bootstrap intervals\n",file="logs/validation_summary.txt",append=TRUE)
