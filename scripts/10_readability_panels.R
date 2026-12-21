#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(ggplot2);library(ggrepel);library(igraph);library(patchwork);library(ggtext);library(dplyr);library(ragg)})
ROOT=normalizePath(Sys.getenv('MARCS_ROOT',getwd()));BASE=dirname(ROOT)
BASE=if(dir.exists(file.path(dirname(ROOT),'manuscript')))dirname(ROOT) else ROOT
OUT=file.path(ROOT,'results/readability');dir.create(OUT,recursive=TRUE,showWarnings=FALSE)
FIGOUT=Sys.getenv('MARCS_FIG_OUT',file.path(BASE,'figures'));dir.create(file.path(FIGOUT,'main'),recursive=TRUE,showWarnings=FALSE)
# Same frozen standardised probabilities and bootstrap intervals, closer rows.
s=read.csv(file.path(ROOT,'results/frozen/A/A_standardised_probabilities.csv'))
s$class=gsub('SRSF2-myelodysplasia-related','SRSF2-dominant',s$class,fixed=TRUE)
classes=c('SF3B1-dominant low-blast MDS','TET2-dominant low-blast','U2AF1/ASXL1 dysplastic','SRSF2-dominant','TP53-complex','oligomutated MDS/AML')
states=c('recorded AML transformation','death without recorded AML','alive without recorded AML')
state_labs=c('Recorded AML','Death without\nrecorded AML','Alive without\nrecorded AML')
pal=setNames(c('#2a78d6','#eb6834','#1baf7a'),state_labs)
# display names of docs/class_names.csv, gene symbols in italic
class_labs=setNames(c('<i>SF3B1</i>-dominant','<i>TET2</i>-dominant','<i>ASXL1</i>-dysplastic','<i>SRSF2</i>-dominant','<i>TP53</i>-complex','<b>oligomutated</b>'),classes)
make=function(pop,time,title){
 d=s[s$population==pop & s$t==time & s$class%in%classes,];stopifnot(nrow(d)==18)
 d$state=factor(d$state,levels=states,labels=state_labs);d$class=factor(d$class,levels=classes)
 d$pct=d$p*100;d$lo=d$p_lo*100;d$hi=d$p_hi*100
 ref=d[d$class=='oligomutated MDS/AML',]
 missing=d[d$suppressed,];missing$note='Insufficient support'
 write.csv(d,file.path(OUT,paste0('FigureS23_',if(time==5)'lower' else 'higher','_plotted.csv')),row.names=FALSE)
 ggplot(d,aes(pct,class,colour=state))+
  geom_vline(data=ref,aes(xintercept=pct),colour='#777777',linetype=2,linewidth=.3)+
  geom_segment(data=d[!d$suppressed,],aes(x=lo,xend=hi,yend=class),linewidth=.6)+
  geom_point(data=d[!d$suppressed,],size=2.0,shape=21,fill='white',stroke=.65)+
  geom_text(data=d[!d$suppressed,],aes(x=hi+2,label=sprintf('%.1f',pct)),colour='#222222',hjust=0,size=7.5/.pt)+
  geom_text(data=missing,aes(x=35,label=note),colour='#888888',size=6.6/.pt,fontface='italic')+
  facet_grid(.~state)+scale_colour_manual(values=pal,guide='none')+
  scale_y_discrete(labels=class_labs,drop=FALSE,expand=expansion(add=.5))+
  scale_x_continuous(limits=c(0,100),breaks=c(0,25,50,75,100),labels=function(x)paste0(x,'%'),expand=expansion(mult=c(.01,.08)))+
  labs(x=NULL,y=NULL,title=title)+theme_classic(base_size=8,base_family='Helvetica')+
  theme(axis.text.y=element_markdown(size=8),axis.text.x=element_text(size=7),axis.ticks.y=element_blank(),
    axis.line.y=element_blank(),axis.line.x=element_line(linewidth=.25),panel.grid.major.x=element_line(colour='#ececec',linewidth=.2),
    strip.background=element_blank(),strip.text=element_text(size=8),plot.title=element_text(size=9,face='bold',hjust=0),
    panel.spacing.x=unit(4,'mm'),plot.margin=margin(4,6,2,2))
}
p1=make('lower-risk (VL/L/ML)',5,'A  Lower-risk IPSS-M at 5 years')
p2=make('higher-risk (MH/H/VH)',2,'B  Higher-risk IPSS-M at 2 years')
fig=p1/p2+plot_layout(heights=c(1,1))
for(ext in c('pdf','png','tiff')){
 path=file.path(FIGOUT,'supplementary',paste0('FigureS23.',ext))
 if(ext=='pdf')ggsave(path,fig,width=18,height=12.6,units='cm',device=cairo_pdf,bg='white')
 else if(ext=='png')ggsave(path,fig,width=18,height=12.6,units='cm',dpi=600,device=agg_png,bg='white')
 else ggsave(path,fig,width=18,height=12.6,units='cm',dpi=600,device=agg_tiff,compression='lzw',bg='white')
}
cat('Supplementary Figure S23 rendered without refitting.\n')
