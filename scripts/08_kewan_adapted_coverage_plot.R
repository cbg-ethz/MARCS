#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(ggplot2);library(ragg)})
ROOT=normalizePath(Sys.getenv('MARCS_ROOT',unset=getwd()));setwd(ROOT)
font_cache=file.path(tempdir(),'marcs_adapted_fonts');dir.create(font_cache,showWarnings=FALSE)
Sys.setenv(XDG_CACHE_HOME=font_cache)
OUT=file.path(ROOT,'results/kewan_adapted')
d=read.csv(file.path(OUT,'coverage.csv'))
d=d[d$population%in%c('all_Kewan','WHO_v3_MDS'),]
lab=c(original_complete_hierarchy='Complete published hierarchy',
 requested_only='Requested MLL-PTD/MYC and TP53 changes',
 structural_omission='+ Omit unreported inv(3) / der(1;7)',
 structural_U2AF1='+ Combine U2AF1 hotspots',
 structural_U2AF1_chr7='+ Broaden chromosome-7 group',
 gene_level_proxies='+ Gene-level IDH2 / TET2 proxies')
d$scenario=factor(unname(lab[d$profile]),levels=rev(unname(lab)))
d$population=factor(d$population,levels=c('all_Kewan','WHO_v3_MDS'),
 labels=c('All Kewan patients (n=1,357)','WHO v3 MDS population (n=1,104)'))
d$role=ifelse(d$profile=='original_complete_hierarchy','Complete hierarchy',
 ifelse(d$profile=='requested_only','Requested analysis',
 ifelse(d$profile=='structural_omission','Structural sensitivity','Coverage strategy only')))
d$label=paste0(format(d$n_assigned,big.mark=','),' (',sprintf('%.1f',d$percent_assigned),'%)')
p=ggplot(d,aes(percent_assigned,scenario,fill=role))+geom_col(width=.7)+
 geom_text(aes(label=label),hjust=-.08,size=3.2)+
 scale_x_continuous(limits=c(0,120),breaks=c(0,25,50,75,100),labels=function(x)paste0(x,'%'))+
 scale_fill_manual(values=c('Complete hierarchy'='#264653','Requested analysis'='#008B8B',
 'Structural sensitivity'='#E9A23B','Coverage strategy only'='#A4ADB4'))+
 facet_wrap(~population,ncol=1)+labs(x='Patients assignable under each rule specification',y=NULL,fill=NULL,
 caption='Assignments after the first row are conditional on stated modifications; they do not reproduce the complete taxonomy.')+
 theme_classic(base_size=10)+theme(legend.position='bottom',strip.background=element_blank(),
 strip.text=element_text(face='bold'),plot.margin=margin(8,35,8,8),legend.text=element_text(size=8),
 plot.caption=element_text(hjust=0,size=8))
ggsave(file.path(OUT,'coverage_scenarios.pdf'),p,width=24,height=19,units='cm',device=cairo_pdf)
ggsave(file.path(OUT,'coverage_scenarios.png'),p,width=24,height=19,units='cm',dpi=300,device=agg_png,bg='white')
