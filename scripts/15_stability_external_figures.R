#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(ggplot2);library(ggtext);library(ggrepel);library(dplyr);library(ragg)})
ROOT=normalizePath(Sys.getenv('MARCS_ROOT',getwd()));O=file.path(ROOT,'results/external_and_stability')
BASE=if(dir.exists(file.path(dirname(ROOT),'figures')))dirname(ROOT) else ROOT
F=file.path(Sys.getenv('MARCS_FIG_OUT',file.path(BASE,'figures')),'supplementary');dir.create(F,recursive=TRUE,showWarnings=FALSE)
read=function(s)read.csv(file.path(O,paste0(s,'.csv')),check.names=FALSE)
lev=c('TP53-complex','SRSF2-dominant','spliceosome–chromatin myelodysplasia-related','U2AF1/ASXL1 dysplastic',
 'NPM1-mutant AML','oligomutated MDS/AML','fusion-enriched AML','TET2-dominant low-blast','SF3B1-dominant low-blast MDS')
labs=setNames(c('<i>TP53</i>-complex','<i>SRSF2-dominant</i>','secondary-type AML',
 '<i>ASXL1</i>-dominant dysplastic','<i>NPM1</i>-mutant AML','oligomutated','fusion-enriched AML',
 '<i>TET2</i>-dominant low-blast','<i>SF3B1</i>-dominant low-blast MDS'),lev)
theme_set(theme_classic(base_size=8,base_family='Helvetica')+theme(axis.text=element_text(colour='#242424'),
 axis.text.y=element_markdown(size=8),plot.margin=margin(6,8,6,6),axis.ticks.y=element_blank(),
 panel.grid.major.x=element_line(colour='#eeeeee',linewidth=.2),legend.position='bottom',legend.title=element_blank()))
save=function(p,n,w=18,h=12){for(e in c('pdf','png')){file=file.path(F,paste0('FigureS',n,'.',e));
 if(e=='pdf')ggsave(file,p,width=w,height=h,units='cm',device=cairo_pdf,bg='white') else ggsave(file,p,width=w,height=h,units='cm',dpi=400,device=agg_png,bg='white')}}
ct=read('external_membership');long=tidyr::pivot_longer(ct,all_of(c('AML','MDS','CMML')),names_to='diagnosis',values_to='n')
long$class=factor(long$class,levels=rev(lev))
p=ggplot(long,aes(n,class,fill=diagnosis))+geom_col(position=position_dodge(.8),width=.72)+
 geom_text(aes(label=ifelse(n>0,n,'')),position=position_dodge(.8),hjust=-.2,size=7/.pt)+
 scale_fill_manual(values=c(AML='#0072B2',MDS='#D55E00',CMML='#009E73'))+
 scale_y_discrete(labels=labs)+scale_x_continuous(expand=expansion(mult=c(0,.13)))+labs(x='Patients',y=NULL)
save(p,25,18,13)
v=read('external_marker_prevalence');big=v[order(-v$abs_diff),][1:5,]
short=c('spliceosome–chromatin myelodysplasia-related'='secondary-type AML','SRSF2-dominant'='SRSF2-dominant')
big$label=mapply(function(g,k){c=if(k%in%names(short))short[[k]] else if(k=='U2AF1/ASXL1 dysplastic')'ASXL1-dominant dysplastic' else if(k=='oligomutated MDS/AML')'oligomutated' else k
 paste0("italic('",g,"')~' ('*",if(c=='SRSF2-dominant')"italic('SRSF2-dominant')" else paste0("'",c,"'"),"*')'")},big$gene,big$class)
p=ggplot(v,aes(discovery_pct,external_pct))+geom_abline(slope=1,intercept=0,linetype=2,linewidth=.3,colour='#777777')+
 geom_point(size=1.5,alpha=.5,colour='#0072B2')+geom_point(data=big,shape=21,fill=NA,colour='#D55E00',size=2.3)+
 geom_text_repel(data=big,aes(label=label),parse=TRUE,seed=12,size=6.8/.pt,min.segment.length=0,box.padding=.5,max.overlaps=Inf)+
 annotate('text',x=3,y=98,label=sprintf('r = %.3f\n198 class × gene cells',cor(v$external_pct,v$discovery_pct)),hjust=0,vjust=1,size=8/.pt)+
 coord_fixed(xlim=c(0,100),ylim=c(0,100),clip='off')+
 labs(x='Mutation prevalence in discovery cohort (%)',y='Mutation prevalence in external cohort (%)')
save(p,26,16,15)
co=read('external_selected_markers');co$class=factor(co$class,levels=rev(lev))
p=ggplot(co,aes(external_pct,class))+geom_col(fill='#0072B2',width=.55)+
 geom_point(aes(x=discovery_pct),shape=124,colour='#D55E00',size=4)+
 geom_text(aes(x=103,label=sprintf('%.1f%%  (%d/%d)',external_pct,carriers,n)),hjust=0,size=7.5/.pt)+
 scale_y_discrete(labels=function(x)paste0(labs[x],'<br><span style="font-size:7pt">Marker: <i>',co$marker[match(x,co$class)],'</i></span>'))+
 scale_x_continuous(limits=c(0,137),breaks=c(0,25,50,75,100),expand=expansion(mult=c(0,0)))+
 labs(x='Patients carrying the selected class-associated mutation (%)',y=NULL)
save(p,27,18,11)
sv=read('external_median_survival');sv$class=factor(sv$class,levels=rev(lev));sv$diagnosis=factor(sv$diagnosis,levels=c('AML','MDS','CMML'))
sv$draw_hi=ifelse(is.na(sv$ci_high),170,pmin(sv$ci_high,170));sv$draw_lo=sv$ci_low
sv$point=ifelse(is.na(sv$median_months),170,sv$median_months)
p=ggplot(sv,aes(point,class,colour=diagnosis))+geom_segment(aes(x=draw_lo,xend=draw_hi,yend=class),linewidth=.65,na.rm=TRUE)+
 geom_point(aes(shape=is.na(median_months)),size=2)+scale_shape_manual(values=c('FALSE'=16,'TRUE'=6),guide='none')+
 geom_text(aes(x=178,label=ifelse(is.na(median_months),paste0('NR; n=',n),sprintf('%.1f; n=%d',median_months,n))),hjust=0,size=6.7/.pt)+
 facet_grid(.~diagnosis,drop=FALSE)+scale_colour_manual(values=c(AML='#0072B2',MDS='#D55E00',CMML='#009E73'),guide='none')+
 scale_y_discrete(labels=labs)+scale_x_continuous(limits=c(0,260),breaks=c(0,50,100,150),expand=expansion(mult=c(.01,0)))+
 labs(x='Median overall survival (months; 95% CI)',y=NULL)+theme(strip.background=element_blank(),strip.text=element_text(face='bold'),panel.spacing.x=unit(4,'mm'))
save(p,28,21,12.5)
j=read('stability_heldout_jaccard');j$class_name=factor(j$class_name,levels=rev(lev))
j$config=factor(j$config,levels=c('REPRO','NOBLAST','LOCO_Tazi','LOCO_IWGPM','LOCO_Kewan'),labels=c('Same-data\nrefit','Blasts\nremoved','Tazi\nheld out','IWG-PM\nheld out','Kewan\nheld out'))
p=ggplot(j,aes(config,class_name,fill=jaccard))+geom_tile(colour='white',linewidth=.6)+
 geom_text(aes(label=sprintf('%.2f',jaccard),colour=jaccard>.65),size=8/.pt)+
 scale_colour_manual(values=c('FALSE'='#202020','TRUE'='white'),guide='none')+
 scale_fill_gradient(limits=c(0,1),low='#f3f6fa',high='#125a8a',name='Jaccard')+
 scale_y_discrete(labels=labs)+labs(x=NULL,y=NULL)+theme(axis.line=element_blank(),axis.ticks=element_blank(),panel.grid=element_blank())
save(p,29,18,13)
if(!nzchar(Sys.getenv('MARCS_FIG_OUT')))for(p in list.files(F,pattern='FigureS(25|26|27|28|29)\\.(png|pdf)$',full.names=TRUE))file.copy(p,file.path(ROOT,'figures/supplementary',basename(p)),overwrite=TRUE)
cat('Supplementary Figures S25–S29 generated from verified tables.\n')
