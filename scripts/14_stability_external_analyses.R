#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(survival);library(aricode);library(jsonlite)})
ROOT=normalizePath(Sys.getenv('MARCS_ROOT',getwd()));O=file.path(ROOT,'results/external_and_stability')
dir.create(O,recursive=TRUE,showWarnings=FALSE)
savecsv=function(x,name)write.csv(x,file.path(O,paste0(name,'.csv')),row.names=FALSE,na='')
map=c('fusion-enriched AML','TET2-dominant low-blast','spliceosome–chromatin myelodysplasia-related',
 'U2AF1/ASXL1 dysplastic','NPM1-mutant AML','SF3B1-dominant low-blast MDS','TP53-complex','oligomutated MDS/AML','SRSF2-dominant')
display=function(x){x[x=='RUNX1/BCOR high-blast'|x=='SRSF2-myelodysplasia-related']='SRSF2-dominant';x[x=='rearrangement-defined AML']='fusion-enriched AML';x[x=='low-blast myelodysplastic/CMML-like']='TET2-dominant low-blast';x}
C=read.csv(file.path(O,'external_within_spectrum_1153.csv'),check.names=FALSE)
full=read.csv(file.path(O,'external_full_1323.csv'),check.names=FALSE)
stopifnot(nrow(C)==1153,sum(C$os_event)==700,all(table(C$Dx)[c('AML','MDS','CMML')]==c(543,492,118)))
inp=read.csv(file.path(ROOT,'pipeline/class_learning/data/marcs_input_7180.csv'))
master=read.csv(file.path(ROOT,'data/curated/MARCS_master_patient_table_7180.csv'),check.names=FALSE)
stopifnot(!anyDuplicated(inp$ID),setequal(inp$ID,master$ID))
disc=inp;disc$class=display(master$MARCS_class[match(inp$ID,master$ID)])
ct=as.data.frame.matrix(table(factor(C$class,levels=map),C$Dx));ct=ct[,c('AML','MDS','CMML')]
ct=data.frame(class=rownames(ct),ct,total=rowSums(ct),row.names=NULL);ct$percent=round(100*ct$total/nrow(C),1)
savecsv(ct,'external_membership')
markers=c('NPM1-mutant AML'='NPM1','U2AF1/ASXL1 dysplastic'='ASXL1','SRSF2-dominant'='SRSF2',
 'TET2-dominant low-blast'='TET2','TP53-complex'='TP53','SF3B1-dominant low-blast MDS'='SF3B1')
co=do.call(rbind,lapply(names(markers),function(k){g=markers[[k]];a=C[C$class==k,];b=disc[disc$class==k,];
 data.frame(class=k,n=nrow(a),marker=g,carriers=sum(a[[g]]),external_pct=round(100*mean(a[[g]]),1),discovery_pct=round(100*mean(b[[g]]),1))}))
savecsv(co,'external_selected_markers')
genes=c('TP53','NPM1','SF3B1','SRSF2','ASXL1','U2AF1','TET2','RUNX1','DNMT3A','FLT3','IDH1','IDH2',
 'NRAS','KRAS','EZH2','STAG2','BCOR','CBL','ETV6','PHF6','WT1','ZRSR2')
prev=do.call(rbind,lapply(map,function(k)do.call(rbind,lapply(genes,function(g)data.frame(class=k,gene=g,
 external_pct=round(100*mean(C[C$class==k,g]),2),discovery_pct=round(100*mean(disc[disc$class==k,g]),2),n_external=sum(C$class==k))))))
prev$abs_diff=abs(prev$external_pct-prev$discovery_pct);savecsv(prev,'external_marker_prevalence')
div=do.call(rbind,lapply(map,function(k){a=prev[prev$class==k,];data.frame(class=k,n_external=a$n_external[1],
 mean_abs_diff=round(mean(a$abs_diff),1),max_abs_diff=round(max(a$abs_diff),1))}));savecsv(div,'external_marker_divergence')
med=list();stat=list()
for(dx in c('AML','MDS','CMML')){
 d=C[C$Dx==dx,];lr=survdiff(Surv(os_time,os_event)~class,data=d)
 tab=table(d$class);s=d[d$class%in%names(tab)[tab>=25],];s$class=factor(s$class)
 fit=coxph(Surv(os_time,os_event)~class,data=s)
 stat[[dx]]=data.frame(diagnosis=dx,n=nrow(d),deaths=sum(d$os_event),logrank_chisq=unname(lr$chisq),
 logrank_df=length(lr$n)-1,logrank_p=pchisq(lr$chisq,length(lr$n)-1,lower.tail=FALSE),
 cox_n=nrow(s),cox_deaths=sum(s$os_event),cox_classes=nlevels(s$class),apparent_cindex=summary(fit)$concordance[1])
 for(k in names(tab)[tab>=10]){a=d[d$class==k,];t=summary(survfit(Surv(os_time,os_event)~1,data=a,conf.type='log-log'))$table
 med[[paste(dx,k)]]=data.frame(diagnosis=dx,class=k,n=nrow(a),deaths=sum(a$os_event),median_months=t['median'],ci_low=t['0.95LCL'],ci_high=t['0.95UCL'])}
}
savecsv(do.call(rbind,med),'external_median_survival');savecsv(do.call(rbind,stat),'external_survival_statistics')
excluded=as.data.frame(table(class=factor(full$class[full$Dx=='MPN'],levels=map)));names(excluded)[2]='n'
excluded$percent=round(100*excluded$n/170,1);savecsv(excluded,'external_mpn_assignments')
sf=full[full$class=='SF3B1-dominant low-blast MDS',]
sfcheck=do.call(rbind,lapply(c('AML/MDS/CMML','MPN'),function(dx){a=sf[if(dx=='MPN')sf$Dx=='MPN' else sf$Dx%in%c('AML','MDS','CMML'),];
 data.frame(population=dx,n=nrow(a),SF3B1_pct=round(100*mean(a$SF3B1),1),JAK2_pct=round(100*mean(a$JAK2),1))}));savecsv(sfcheck,'external_scope_marker_check')
labels=read.csv(file.path(ROOT,'results/frozen/D/D_refits_labels_matched.csv'),check.names=FALSE)
summary=read.csv(file.path(ROOT,'results/frozen/D/D_refits_summary.csv'))
jacc=read.csv(file.path(ROOT,'results/frozen/D/D_refits_jaccard.csv'));jacc$class_name=display(jacc$class_name)
savecsv(jacc,'stability_heldout_jaccard')
train=list();freq=list();without=list()
for(config in c('LOCO_Tazi','LOCO_IWGPM','LOCO_Kewan')){
 cohort=sub('LOCO_','',config);held=labels$cohort==cohort;training=!held
 expected=summary[summary$config==config,]
 stopifnot(abs(ARI(labels$published[held],labels[[config]][held])-expected$ARI_eval)<1e-10,
 abs(ARI(labels$published[training],labels[[config]][training])-expected$ARI_train)<1e-10)
 without[[config]]=data.frame(config=config,heldout_ARI=expected$ARI_eval,
 ARI_without_TET2=ARI(labels$published[held&labels$published!=2],labels[[config]][held&labels$published!=2]))
 for(k in 1:9){
  p=labels$published==k;r=labels[[config]]==k
  train[[paste(config,k)]]=data.frame(config=config,class=map[k],n_training_published=sum(training&p),
   n_training_refit=sum(training&r),jaccard=sum(training&p&r)/sum(training&(p|r)))
  freq[[paste(config,k)]]=data.frame(config=config,class=map[k],n_training=sum(training&p),
   training_prevalence=mean(p[training]),heldout_jaccard=jacc$jaccard[jacc$config==config&jacc$class==k])
 }
}
savecsv(summary,'stability_summary');savecsv(do.call(rbind,train),'stability_training_jaccard')
freq=do.call(rbind,freq);savecsv(freq,'stability_training_representation');savecsv(do.call(rbind,without),'stability_without_TET2')
tests=do.call(rbind,lapply(c('n_training','training_prevalence'),function(v){t=cor.test(freq[[v]],freq$heldout_jaccard,method='spearman',exact=FALSE);
 data.frame(variable=v,n_pairs=nrow(freq),spearman_rho=unname(t$estimate),p=t$p.value)}));savecsv(tests,'stability_representation_correlation')
# The following are descriptive summaries, not calibrated uncertainty cut-offs.
post=do.call(rbind,lapply(map,function(k){a=C[C$class==k,];data.frame(class=k,n=nrow(a),median_max_posterior=median(a$max_posterior),median_margin=median(a$posterior_margin))}))
savecsv(post,'external_posterior_descriptive')
metrics=list(n_external=nrow(C),deaths=sum(C$os_event),survivor_followup_months=median(C$os_time[C$os_event==0]),
 correlation=cor(prev$external_pct,prev$discovery_pct),marker_cells=nrow(prev),observed_features=42,
 cmml_TET2_external=mean(C$class[C$Dx=='CMML']=='TET2-dominant low-blast'),
 cmml_TET2_discovery=mean(disc$class[grepl('CMML',master$WHO_2016_preferred[match(inp$ID,master$ID)],ignore.case=TRUE)]=='TET2-dominant low-blast'))
write_json(metrics,file.path(O,'verified_metrics.json'),pretty=TRUE,auto_unbox=TRUE)
capture.output(sessionInfo(),file=file.path(O,'sessionInfo_analysis.txt'))
cat('Verified',metrics$n_external,'external patients;',metrics$marker_cells,'profile cells; r=',metrics$correlation,'\n')
