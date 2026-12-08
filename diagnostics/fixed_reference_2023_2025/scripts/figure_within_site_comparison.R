suppressPackageStartupMessages({library(tidyverse);library(data.table);library(showtext);library(ragg)})
out <- "diagnostics/fixed_reference_2023_2025"
summary <- as_tibble(fread(file.path(out,"tables","comparison.csv")))
sysfonts::font_add("Bitter",regular=systemfonts::match_font("Bitter")$path,bold=systemfonts::match_font("Bitter",bold=TRUE)$path);showtext_auto();showtext_opts(dpi=300)
plotdat<-summary%>%filter(level=="within")%>%mutate(phase=factor(phase,levels=c("SOS","EOS")),species=factor(species,levels=c("All","BE","OK"),labels=c("All sites","Beech","Oak")),variant=factor(variant,levels=c("annual","fixed"),labels=c("Annual 50%","Fixed 2023-2025 50%")))
pl<-ggplot(plotdat,aes(r,species,color=variant))+geom_vline(xintercept=0,linetype="dotted",color="grey65")+geom_errorbar(aes(xmin=r_lo,xmax=r_hi),orientation="y",width=.15,position=position_dodge(width=.5))+geom_point(position=position_dodge(width=.5),size=2.7)+facet_wrap(~phase)+scale_color_manual(values=c("Annual 50%"="#007C91","Fixed 2023-2025 50%"="#D89000"),name=NULL)+labs(x="Within-site Pearson r (site-cluster 95% CI)",y=NULL,title="Same matched observations, annual and fixed references",caption="Site-specific fixed levels: median of eligible annual levels, 2023-2025; at least two joint QA2 years.")+theme_classic(base_family="Bitter",base_size=11)+theme(legend.position="bottom",panel.grid.major=element_line(color="grey88",linetype="dashed",linewidth=.2))
ggsave(file.path(out,"figures","within_site_comparison.png"),pl,width=10,height=5,dpi=300,device=ragg::agg_png,bg="white")

