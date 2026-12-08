source("scripts/manuscript_figures/common.R")
.prepare_figure_data <- function() {
e<-as_tibble(fread("data/EVI/calibration/phenology/evi_whittaker_fits.csv"))%>%transmute(Site=as.character(Site),Year,DOY=DOY_cont,evi=fitted)%>%filter(between(DOY,1,365))
t<-as_tibble(fread("data/EVI/calibration/phenology/evi_annual_seasonal_thresholds.csv"))%>%mutate(Site=as.character(Site))
p<-as_tibble(fread("data/PAR/calibration/phenology/parameters_all.csv"))%>%mutate(Site=as.character(Site))
q0<-q%>%mutate(Site=as.character(Site))%>%select(Site,Year,species,phase)
stopifnot(!anyDuplicated(q0[c("Site","Year","phase")]))
pair<-q0%>%inner_join(t,by=c("Site","Year"))%>%inner_join(p,by=c("Site","Year"),suffix=c("_evi","_par"))
stopifnot(nrow(pair)==nrow(q0))
pair<-pair%>%mutate(ebase=b_spring_evi,epeak=p_spring,pbase=if_else(phase=="SOS",b_spring_par,b_autumn_par),ppeak=p_summer)
stopifnot(all(is.finite(pair$ebase)),all(pair$epeak>pair$ebase),all(pair$ppeak>pair$pbase))
d<-inner_join(pair,e,by=c("Site","Year"),relationship="many-to-many")%>%filter(if_else(phase=="SOS",between(DOY,90,150),between(DOY,220,350)))%>%mutate(PAR=offset+A1/(1+exp(-k1*(DOY-t1)))+A2/(1+exp(-k2*(DOY-t2))),EVI=(evi-ebase)/(epeak-ebase),PAR=(PAR-pbase)/(ppeak-pbase))%>%select(Site,Year,species,phase,DOY,EVI,PAR)%>%pivot_longer(c(EVI,PAR),names_to="signal",values_to="value")
stopifnot(!anyDuplicated(d[c("Site","Year","phase","DOY","signal")]),all(is.finite(d$value)),nrow(distinct(d,Site,Year,phase))==nrow(q0))
site<-d%>%group_by(phase,species,signal,Site,DOY)%>%summarise(value=mean(value),.groups="drop")
set.seed(20261110)
curve<-site%>%group_by(phase,species,signal)%>%group_modify(function(z,key){
 wide<-z%>%select(DOY,Site,value)%>%pivot_wider(names_from=Site,values_from=value)%>%arrange(DOY)
 mat<-as.matrix(wide[,-1]);stopifnot(all(is.finite(mat)));n<-ncol(mat)
 reps<-replicate(2000L,rowMeans(mat[,sample.int(n,n,replace=TRUE),drop=FALSE]))
 tibble(DOY=wide$DOY,mean=rowMeans(mat),lo=apply(reps,1,quantile,.025),hi=apply(reps,1,quantile,.975),sites=n)
})%>%ungroup()
# Crossing of the displayed aggregate curve, not the mean of individual dates.
cross<-curve%>%group_by(phase,species,signal)%>%group_modify(function(z,key){
 z<-arrange(z,DOY);i<-which(if(key$phase=="SOS")head(z$mean,-1)<=.5 & tail(z$mean,-1)>.5 else head(z$mean,-1)>=.5 & tail(z$mean,-1)<.5)
 if(!length(i))return(tibble(DOY=numeric()));i<-i[1];tibble(DOY=z$DOY[i]+(.5-z$mean[i])/(z$mean[i+1]-z$mean[i]))
})%>%ungroup()
counts<-q0%>%count(phase,species,name="n")%>%left_join(q0%>%distinct(phase,species,Site)%>%count(phase,species,name="sites"),by=c("phase","species"))%>%mutate(label=sprintf("n = %d site-years; %d sites",n,sites),DOY=if_else(phase=="SOS",92,224),y=1.07)
curve<-curve%>%mutate(species=recode(species,BE="Beech",OK="Oak"),phase=factor(recode(phase,SOS="Spring",EOS="Autumn"),levels=c("Spring","Autumn")))
cross<-cross%>%mutate(species=recode(species,BE="Beech",OK="Oak"),phase=factor(recode(phase,SOS="Spring",EOS="Autumn"),levels=c("Spring","Autumn")))
counts<-counts%>%mutate(species=recode(species,BE="Beech",OK="Oak"),phase=factor(recode(phase,SOS="Spring",EOS="Autumn"),levels=c("Spring","Autumn")))
fwrite(curve,"data/analysis/figure_trajectory_curves.csv")
fwrite(cross,"data/analysis/figure_trajectory_crossings.csv")
# Ground anomalies: unique coordinate/species/year; center only matched available years.
if (file.exists("data/analysis/ground_positioning_records.csv")) {
  gs<-as_tibble(fread("data/analysis/ground_positioning_records.csv"))%>%filter(Ground_phase%in%c("PL50","LF50_midpoint"))%>%group_by(cluster,species,Year,phase)%>%summarise(evi=mean(evi),ground=mean(ground),.groups="drop")%>%group_by(cluster,species,phase)%>%filter(n()>=2)%>%mutate(x=ground-mean(ground),y=evi-mean(evi))%>%ungroup()
  stopifnot(!anyDuplicated(gs[c("cluster","species","Year","phase")]))
  set.seed(20261110)
  gstats<-gs%>%group_by(phase,species)%>%group_modify(function(z,key){
   ids<-unique(z$cluster)
   cs<-z%>%group_by(cluster)%>%summarise(xx=sum(x*x),yy=sum(y*y),xy=sum(x*y),.groups="drop")
   weights<-replicate(5000,tabulate(sample.int(nrow(cs),nrow(cs),replace=TRUE),nbins=nrow(cs)))
   boots<-as.vector(crossprod(cs$xy,weights)/sqrt(crossprod(cs$xx,weights)*crossprod(cs$yy,weights)))
   tibble(n=nrow(z),sites=length(ids),r=cor(z$x,z$y),lo=quantile(boots,.025,na.rm=TRUE),hi=quantile(boots,.975,na.rm=TRUE))
  })%>%ungroup()
  fwrite(gs,"data/analysis/ground_anomaly_records.csv");fwrite(gstats,"tables/supporting/ground_anomaly_correspondence.csv")
  saveRDS(list(curve=curve,cross=cross,counts=counts,ground=gs,ground_stats=gstats),"data/analysis/figure_objects.rds")
} else {
  message("[INFO] Restricted ground_positioning_records.csv not present; saving trajectory figure objects only.")
  gstats <- if (file.exists("tables/supporting/ground_anomaly_correspondence.csv")) as_tibble(fread("tables/supporting/ground_anomaly_correspondence.csv")) else tibble()
  saveRDS(list(curve=curve,cross=cross,counts=counts,ground=tibble(),ground_stats=gstats),"data/analysis/figure_objects.rds")
}
}
.prepare_figure_data()
