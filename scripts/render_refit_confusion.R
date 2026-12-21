# Supplementary Figure S19 (published numbering; working file FigureS20): leave-one-cohort-out and blast-free refits,
# refit class (rows, Hungarian-matched) by reference class (columns). 16 cm wide, 600 dpi, 6.5-8 pt type at final size.
ROOT=normalizePath(Sys.getenv('MARCS_ROOT',getwd()))
STAGE=Sys.getenv('MARCS_FIG_OUT',file.path(ROOT,'results/rebuilt_figures'))
suppressPackageStartupMessages({library(ggplot2);library(ggtext);library(patchwork)})
dir.create(file.path(STAGE,'supplementary'),showWarnings=FALSE,recursive=TRUE)
h=read.csv(file.path(ROOT,'results/frozen/D/D_refits_heatmap_counts.csv'))
# class display names of the submission (codes 1-9 of the frozen refit tables)
nm=c('fusion-enriched AML','TET2-dominant','secondary-type AML','ASXL1-dysplastic','NPM1-mutant AML','SF3B1-dominant',
     'TP53-complex','oligomutated','SRSF2-dominant')
md=function(x) sub('^(TP53|SRSF2|ASXL1|NPM1|TET2|SF3B1)-','*\\1*-',x)
ord=c(7,9,3,4,8,2,6,5,1);pan=c('LOCO_IWGPM','LOCO_Kewan','LOCO_Tazi','NOBLAST')
ttl=c(LOCO_IWGPM='Held-out IWG-PM',LOCO_Kewan='Held-out Kewan',LOCO_Tazi='Held-out Tazi',NOBLAST='Blast-free refit')
h=h[h$config%in%pan,]
h$published=factor(h$published,levels=ord,labels=nm[ord]);h$refit=factor(h$refit,levels=rev(ord),labels=nm[rev(ord)])
one=function(cf,tag,xlab,ylab){
  d=h[h$config==cf,]
  ggplot(d,aes(published,refit,fill=pct_of_published))+geom_tile(colour='grey85',linewidth=.2)+
    geom_text(aes(label=ifelse(n>0,n,'')),size=6.5/.pt,family='Helvetica')+
    scale_fill_gradient(low='white',high='#2c7fb8',limits=c(0,100),name='% of reference class')+
    scale_x_discrete(labels=md,drop=FALSE)+scale_y_discrete(labels=if(ylab) md else NULL,drop=FALSE)+
    labs(x=if(xlab) 'Reference class' else NULL,y=if(ylab) 'Refit class (Hungarian-matched)' else NULL,title=ttl[[cf]],tag=tag)+
    theme_classic(base_size=8,base_family='Helvetica')+   # theme_classic: ggtext labels are not rendered under theme_minimal (ggplot2 4.0)
    theme(axis.line=element_blank(),axis.ticks=element_blank(),
          axis.text.x=if(xlab) element_markdown(angle=45,hjust=1,vjust=1,size=7,colour='black') else element_blank(),
          axis.text.y=element_markdown(size=7,colour='black'),
          axis.title=element_text(size=8),plot.title=element_text(size=8,face='bold',hjust=0),plot.tag=element_text(size=12,face='bold'),
          legend.position='bottom',legend.title=element_text(size=8),legend.text=element_text(size=7),
          legend.key.width=unit(10,'mm'),legend.key.height=unit(2.5,'mm'),plot.margin=margin(2,3,2,3))
}
p=(one('LOCO_IWGPM','A',FALSE,TRUE)+one('LOCO_Kewan','B',FALSE,FALSE))/(one('LOCO_Tazi','C',TRUE,TRUE)+one('NOBLAST','D',TRUE,FALSE))+
  plot_layout(guides='collect')&theme(legend.position='bottom')
ggsave(file.path(STAGE,'supplementary/FigureS20.pdf'),p,width=16,height=17.5,units='cm',device=cairo_pdf)
ggsave(file.path(STAGE,'supplementary/FigureS20.png'),p,width=16,height=17.5,units='cm',dpi=600,bg='white')
