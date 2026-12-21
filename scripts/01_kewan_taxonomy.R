#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(survival);library(aricode);library(Hmisc)})
ROOT=normalizePath(Sys.getenv('MARCS_ROOT',unset=getwd()))
source(file.path(ROOT,'R/taxonomy.R'))
OUT=file.path(ROOT,'results/kewan_taxonomy');dir.create(OUT,recursive=TRUE,showWarnings=FALSE)
wc=function(d,n)write.csv(d,file.path(OUT,paste0(n,'.csv')),row.names=FALSE,na='')
master=read.csv(file.path(ROOT,'data/curated/MARCS_master_patient_table_7180.csv'),check.names=FALSE)
raw=read.csv(file.path(ROOT,'data/source/mds_final.csv'),check.names=FALSE)
k=master[grepl('^CCF_',master$ID),]; idx=match(sub('^CCF_','',k$ID),as.character(raw[['ID number']]))
stopifnot(nrow(k)==1357,!anyNA(idx),!anyDuplicated(idx));raw=raw[idx,]
genes=intersect(c('ASXL1','BCOR','CBL','CUX1','DNMT3A','ETV6','EZH2','GATA2','GNAS','IDH1','JAK2','KIT','KRAS','MPL','NF1','NPM1','PHF6','PTPN11','RAD21','RUNX1','SF3B1','SRSF2','STAG2','TET2','TP53','U2AF1','WT1','ZRSR2','IDH2','NRAS','CEBPA','FLT3'),names(raw))
stopifnot(all(sapply(genes,function(g)all((k[[g]]>0)==(raw[[g]]>0)))))
stopifnot(all(k$complex==raw$Complex),all(k[['-7']]==raw[['del(7)']]),all(k[['-5']]==raw[['del(5)']]))
wc(data.frame(check=c('one-to-one CCF numeric ID match','shared mutation calls agree','complex/5q/7 harmonised calls agree'),n=c(nrow(k),length(genes),3),passed=TRUE),'source_join_checks')
d=raw;d$ID=k$ID;d$CK=as.logical(raw$Complex)
# Normal-karyotype flags recover definite absence of unrecorded structural lesions.
# Other abnormal karyotypes do not resolve inv(3) or der(1;7).
d$inv3=ifelse(raw$Normal==1,FALSE,NA);d$der17=ifelse(raw$Normal==1,FALSE,NA)
# del(7) combines monosomy 7 and del(7q); the taxonomy requires monosomy 7.
d$monosomy7=ifelse(raw[['del(7)']]==0 & raw$Complex==0,FALSE,NA)
d$del5q=ifelse(raw[['del(5)']]==1,TRUE,ifelse(raw$Complex==0,FALSE,NA))
d$delY=as.logical(raw[['del(Y)']])
d$TP53multi=ifelse(raw$TP53==0,FALSE,NA);d$TP53mono=ifelse(raw$TP53==0,FALSE,NA)
d$TET2bi=ifelse(raw$TET2==0,FALSE,NA)
d$TET2_SRSF2_cumVAF_gt50=ifelse(raw$TET2==0|raw$SRSF2==0,FALSE,NA)
d$IDH2_R140=ifelse(raw$IDH2==0,FALSE,NA)
d$U2AF1_Q157=ifelse(raw$U2AF1==0,FALSE,NA);d$U2AF1_S34=ifelse(raw$U2AF1==0,FALSE,NA)
d$MLL_PTD=NA;d$MYC=NA
# CCUS-like requires no other recurrent lesion. Use all measured genes, not just
# the 32 features used to learn MARCS. Normal/other cytogenetics are also retained.
allgenes=names(raw)[match('ASXL1',names(raw)):match('ZRSR2',names(raw))]
other=setdiff(allgenes,c('DNMT3A','TET2','TP53'))
other_min=rowSums(raw[,other,drop=FALSE]>0,na.rm=TRUE)
other_missing=rowSums(is.na(raw[,other,drop=FALSE]))
d$other_recurrent=ifelse(other_min>0|raw$Other==1|raw[['(+8)']]==1|raw[['del(20)']]==1|raw[['del(17)']]==1|raw[['del(7)']]==1,TRUE,ifelse(other_missing==0,FALSE,NA))
a=assign_taxonomy(d)
wc(cbind(k[,c('ID','MARCS_class','OS_YEARS','OS_STATUS','IPSSM_score','AGE','SEX')],a[,-1]),'Kewan_patient_assignments')
saveRDS(list(inputs=d,assignments=a,master=k),file.path(OUT,'Kewan_taxonomy.rds'))
wc(as.data.frame(table(a$taxonomy_available),responseName='n'),'available_taxonomy_counts')
wc(as.data.frame(table(strictly_identified=!is.na(a$taxonomy_strict))), 'strict_assignment_counts')
wc(as.data.frame.matrix(table(MARCS=k$MARCS_class,taxonomy=a$taxonomy_available)),'MARCS_by_available_taxonomy')
# Availability table explicitly separates an unmeasured variable from an absent mutation.
vars=c('DDX41','BCORL1','SETBP1','MLL_PTD','MYC','inv3','der17','monosomy7','TP53multi','TET2bi','TET2_SRSF2_cumVAF_gt50','IDH2_R140','U2AF1_Q157','U2AF1_S34')
wc(data.frame(variable=vars,available=sapply(vars,function(v)sum(!is.na(d[[v]]))),positive=sapply(vars,function(v)sum(d[[v]] %in% TRUE))), 'feature_availability')

# OS only; transformation was not recorded in
# Kewan. All models use the same patients. Pool groups with <20 patients or <5
# deaths before refitting; these groups are not claimed to be molecularly identical.
x=k;x$tax=a$taxonomy_available;x$marcs=k$MARCS_class
mv=readRDS(file.path(ROOT,'data/curated/master_v3.rds'))
eligible_ids=mv$ID[mv$cohort=='Kewan' & mv$in_ipssm_2902]
x=x[x$ID %in% eligible_ids,]
wc(data.frame(stage=c('Kewan class assignment','MDS analysis eligible under frozen v3 definition'),n=c(nrow(k),nrow(x))),'OS_sample_flow')
x=x[complete.cases(x[,c('OS_YEARS','OS_STATUS','AGE','SEX','IPSSM_score')]) & x$OS_YEARS>=0,]
pool=function(v,event) {tb=table(v);ev=tapply(event,v,sum);v[v %in% names(tb)[tb<20 | ev[names(tb)]<5]]='Other small groups';factor(v)}
x$tax=pool(x$tax,x$OS_STATUS);x$marcs=pool(x$marcs,x$OS_STATUS);x$male=as.integer(x$SEX=='M')
forms=list(base=Surv(OS_YEARS,OS_STATUS)~splines::ns(IPSSM_score,3)+splines::ns(AGE,3)+male,
  MARCS=Surv(OS_YEARS,OS_STATUS)~splines::ns(IPSSM_score,3)+splines::ns(AGE,3)+male+marcs,
  available_taxonomy=Surv(OS_YEARS,OS_STATUS)~splines::ns(IPSSM_score,3)+splines::ns(AGE,3)+male+tax,
  both=Surv(OS_YEARS,OS_STATUS)~splines::ns(IPSSM_score,3)+splines::ns(AGE,3)+male+marcs+tax)
fit=function(dat)lapply(forms,function(f)suppressWarnings(coxph(f,dat,x=TRUE,model=TRUE)))
fits=fit(x);C=function(f,dat)concordance(Surv(OS_YEARS,OS_STATUS)~predict(f,newdata=dat,type='lp'),data=dat,reverse=TRUE)$concordance
app=sapply(fits,C,dat=x)
B=as.integer(Sys.getenv('MARCS_BOOTSTRAPS','500'));set.seed(20261111)
optim=matrix(NA,B,length(forms),dimnames=list(NULL,names(forms)));bootc=optim
for(b in seq_len(B)){
  xb=x[sample.int(nrow(x),nrow(x),replace=TRUE),]
  z=try(fit(xb),silent=TRUE)
  if(!inherits(z,'try-error')){
    ca=try(sapply(z,C,dat=xb),silent=TRUE);ct=try(sapply(z,C,dat=x),silent=TRUE)
    if(!inherits(ca,'try-error')&&!inherits(ct,'try-error')){optim[b,]=ca-ct;bootc[b,]=ca}
  }
}
if(any(colSums(is.finite(optim))<0.95*B))stop('Excessive bootstrap failures; inspect')
metrics=data.frame(model=names(forms),n=nrow(x),deaths=sum(x$OS_STATUS),c_apparent=app,c_optimism=colMeans(optim,na.rm=TRUE),c_corrected=app-colMeans(optim,na.rm=TRUE),B_ok=colSums(is.finite(optim)))
wc(metrics,'OS_model_metrics')
contrasts=list(c('MARCS','available_taxonomy'),c('MARCS','base'),c('available_taxonomy','base'))
diffs=do.call(rbind,lapply(contrasts,function(co){aa=co[1];bb=co[2];corr=app[aa]-app[bb]-mean(optim[,aa]-optim[,bb],na.rm=TRUE);ci=quantile(bootc[,aa]-bootc[,bb],c(.025,.975),na.rm=TRUE)-mean(optim[,aa]-optim[,bb],na.rm=TRUE);data.frame(contrast=paste(aa,'minus',bb),delta_corrected=unname(corr),lo=ci[1],hi=ci[2])}))
wc(diffs,'OS_cindex_differences')
lrt=function(full,red){ff=fits[[full]];rr=fits[[red]];chi=2*(ff$loglik[2]-rr$loglik[2]);df=sum(!is.na(coef(ff)))-sum(!is.na(coef(rr)));data.frame(comparison=paste(full,'over',red),chisq=chi,df=df,p=pchisq(chi,df,lower.tail=FALSE))}
wc(rbind(lrt('MARCS','base'),lrt('available_taxonomy','base'),lrt('both','MARCS'),lrt('both','available_taxonomy')),'OS_model_comparisons')
wc(data.frame(n=nrow(k),deaths=sum(k$OS_STATUS),strict_assigned=sum(!is.na(a$taxonomy_strict)),provisional_assigned=sum(is.na(a$taxonomy_strict)),ARI=ARI(as.integer(factor(k$MARCS_class)),as.integer(factor(a$taxonomy_available))),endpoint='Overall survival only; no Kewan transformation endpoint',B=B),'summary')
capture.output(sessionInfo(),file=file.path(OUT,'sessionInfo.txt'))
print(read.csv(file.path(OUT,'summary.csv')));print(metrics);print(diffs)
