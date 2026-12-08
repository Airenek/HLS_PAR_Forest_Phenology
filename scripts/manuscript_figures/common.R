suppressPackageStartupMessages({library(tidyverse);library(data.table);library(patchwork);library(showtext);library(ragg)})
sysfonts::font_add("Bitter",regular=systemfonts::match_font("Bitter")$path,bold=systemfonts::match_font("Bitter",bold=TRUE)$path,italic=systemfonts::match_font("Bitter",italic=TRUE)$path)
showtext_auto();showtext_opts(dpi=300)
o<-readRDS("data/analysis/analysis_objects.rds");q<-o$qa;ss<-o$summary
cols<-c(BE="#007C91",OK="#D89000",Beech="#007C91",Oak="#D89000")
signal_cols<-c(EVI="#2E7D32",PAR="#1565C0")
method_cols<-c(annual="#454F5B",fixed="#9A4B85")
theme_set(theme_classic(base_size=11.5,base_family="Bitter")+theme(panel.grid.major=element_line(color="grey86",linetype="dashed",linewidth=.25),legend.position="bottom",legend.title=element_blank(),plot.title=element_text(size=12,face="plain"),plot.subtitle=element_text(size=9.5,color="grey35"),plot.tag=element_text(face="bold",size=13),strip.background=element_blank(),strip.text=element_text(face="bold"),plot.margin=margin(9,12,9,9),plot.caption=element_text(size=8,hjust=0,color="grey30")))
rd<-function(p)as_tibble(fread(p))
sp_labels<-c(All="All sites",BE="Beech",OK="Oak")
save_plot<-function(p,n,w,h){
 folder<-if(startsWith(n,"additional_")||startsWith(n,"supplement_"))"supplementary" else "main"
 ggsave(file.path("figures/for_manuscript",folder,paste0(n,".png")),p,width=w,height=h,dpi=300,device=ragg::agg_png,bg="white")
}
trajectory_panel<-function(ph,sp,title){
 f<-readRDS("data/analysis/figure_objects.rds");season<-if(ph=="SOS")"Spring" else "Autumn";species_name<-sp_labels[sp]
 d<-filter(f$curve,phase==season,species==species_name);cr<-filter(f$cross,phase==season,species==species_name);n<-filter(f$counts,phase==season,species==species_name)
 ggplot(d,aes(DOY,mean,color=signal,fill=signal))+geom_ribbon(aes(ymin=lo,ymax=hi),alpha=.15,color=NA)+geom_line(linewidth=.8)+geom_point(data=cr,aes(DOY,y=.5,color=signal),inherit.aes=FALSE,size=2.2)+scale_color_manual(values=signal_cols,labels=c(EVI="HLS EVI",PAR="Below-canopy PAR"))+scale_fill_manual(values=signal_cols,labels=c(EVI="HLS EVI",PAR="Below-canopy PAR"))+scale_y_continuous(breaks=seq(0,1,.25))+coord_cartesian(ylim=c(-.15,1.12))+labs(title=title,subtitle=n$label,x="Day of year (DOY)",y="Normalized seasonal signal")
}
