# Site+year fixed-effect partial correlation and slope; whole-site percentile bootstrap.
# All observations from each resampled site are retained. Duplicated sites have
# the same within-site centered values; multinomial cluster weights represent
# the copies. Year indicators are residualized after site centering, which
# handles unbalanced site-year coverage without naive double demeaning.
suppressPackageStartupMessages({library(dplyr);library(tidyr);library(data.table)})
.year_controlled <- function() {
 d<-as_tibble(fread("data/analysis/qa2_records.csv"))%>%mutate(Site=as.character(Site))%>%filter(n_years>=2)
 B<-10000L;seed<-20261110L
 results<-list();checks<-list()
 for(ph in c("SOS","EOS"))for(sp in c("All","BE","OK")){
  z<-filter(d,phase==ph);if(sp!="All")z<-filter(z,species==sp)
  z<-z%>%mutate(t24=as.numeric(Year==2024),t25=as.numeric(Year==2025))%>%group_by(Site)%>%mutate(across(c(x,y,t24,t25),~.x-mean(.x),.names="c_{.col}"))%>%ungroup()
  ids<-sort(unique(z$Site));parts<-lapply(ids,function(id){a<-filter(z,Site==id);crossprod(as.matrix(a%>%select(c_x,c_y,c_t24,c_t25)))})
  estimate<-function(w){
   m<-Reduce(`+`,Map(function(a,b)a*b,parts,w));Y<-m[3:4,3:4,drop=FALSE]
   if(qr(Y,tol=1e-10)$rank<2)return(c(r=NA_real_,slope=NA_real_))
   R<-m[1:2,1:2,drop=FALSE]-m[1:2,3:4,drop=FALSE]%*%solve(Y,m[3:4,1:2,drop=FALSE])
   if(!all(is.finite(R))||R[1,1]<=1e-10||R[2,2]<=1e-10)return(c(r=NA_real_,slope=NA_real_))
   c(r=R[1,2]/sqrt(R[1,1]*R[2,2]),slope=R[1,2]/R[1,1])
  }
  est<-estimate(rep(1,length(ids)))
  # Verify the point estimate independently with fixed-effect residuals.
  rx<-resid(lm(x~factor(Site)+factor(Year),data=z));ry<-resid(lm(y~factor(Site)+factor(Year),data=z))
  stopifnot(abs(est["r"]-cor(rx,ry))<1e-9,abs(est["slope"]-sum(rx*ry)/sum(rx^2))<1e-9)
  set.seed(seed);W<-replicate(B,tabulate(sample.int(length(ids),length(ids),replace=TRUE),nbins=length(ids)))
  boot<-vapply(seq_len(B),function(i)estimate(W[,i]),numeric(2))
  # Explicit repeated-site refits verify bootstrap weighting and duplicated identities.
  for(i in 1:10){
   copies<-rep(seq_along(ids),W[,i]);zz<-bind_rows(lapply(seq_along(copies),function(j)filter(z,Site==ids[copies[j]])%>%mutate(Site=paste0("draw_",j))))
   xx<-resid(lm(x~factor(Site)+factor(Year),data=zz));yy<-resid(lm(y~factor(Site)+factor(Year),data=zz))
   stopifnot(abs(boot["r",i]-cor(xx,yy))<1e-8,abs(boot["slope",i]-sum(xx*yy)/sum(xx^2))<1e-8)
  }
  ok<-is.finite(boot["r",])&is.finite(boot["slope",]);nvalid<-sum(ok)
  if(nvalid<.95*B)stop("Too many non-identifiable year-adjusted bootstrap replicates: ",ph," ",sp," ",nvalid)
  ivr<-quantile(boot["r",ok],c(.025,.975),names=FALSE);ivs<-quantile(boot["slope",ok],c(.025,.975),names=FALSE)
  results[[length(results)+1]]<-tibble(phase=ph,species=sp,level="within_year",n=nrow(z),sites=length(ids),r=unname(est["r"]),r_lo=ivr[1],r_hi=ivr[2],slope=unname(est["slope"]),slope_lo=ivs[1],slope_hi=ivs[2],valid_boot=nvalid,total_boot=B,method="Site and year fixed effects; site-cluster percentile bootstrap")
  checks[[length(checks)+1]]<-paste(ph,sp,"point estimates and 10 explicitly resampled refits agree; valid",nvalid,"of",B)
 }
 result<-bind_rows(results);fwrite(result,"tables/supporting/year_controlled_correspondence.csv")
 writeLines(c("Site and year fixed effects; whole-site resampling",unlist(checks)),"logs/year_controlled_validation.txt")
 cat("Year-controlled estimates and whole-site bootstrap validated.\n")
}
.year_controlled()
