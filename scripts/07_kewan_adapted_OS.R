#!/usr/bin/env Rscript
# Conditional OS comparisons. Original manuscript outputs are never overwritten.
suppressPackageStartupMessages(library(survival))
ROOT=normalizePath(Sys.getenv('MARCS_ROOT',unset=getwd()));setwd(ROOT)
OUT=file.path(ROOT,'results/kewan_adapted')
z=readRDS(file.path(OUT,'adapted_inputs_and_assignments.rds'))
wc=function(x,n)write.csv(x,file.path(OUT,paste0(n,'.csv')),row.names=FALSE,na='')
B=as.integer(Sys.getenv('MARCS_BOOTSTRAPS','500'))
pool_map=function(v,e){tb=table(v);ev=tapply(e,v,sum);small=names(tb)[tb<20|ev[names(tb)]<5]
 setNames(ifelse(names(tb)%in%small,'Other small groups',names(tb)),names(tb))}
all_metrics=list();all_diffs=list();all_lrt=list();all_maps=list();all_flow=list();bundles=list()
forms=list(age_sex=Surv(OS_YEARS,OS_STATUS)~splines::ns(AGE,3)+male,
 MARCS_age_sex=Surv(OS_YEARS,OS_STATUS)~splines::ns(AGE,3)+male+marcs,
 taxonomy_age_sex=Surv(OS_YEARS,OS_STATUS)~splines::ns(AGE,3)+male+tax,
 IPSSM=Surv(OS_YEARS,OS_STATUS)~splines::ns(IPSSM_score,3)+splines::ns(AGE,3)+male,
 MARCS_IPSSM=Surv(OS_YEARS,OS_STATUS)~splines::ns(IPSSM_score,3)+splines::ns(AGE,3)+male+marcs,
 taxonomy_IPSSM=Surv(OS_YEARS,OS_STATUS)~splines::ns(IPSSM_score,3)+splines::ns(AGE,3)+male+tax)
fit=function(dat)lapply(forms,function(f)suppressWarnings(coxph(f,dat,x=TRUE,model=TRUE)))
C=function(f,dat)concordance(Surv(OS_YEARS,OS_STATUS)~predict(f,newdata=dat,type='lp'),
 data=dat,reverse=TRUE)$concordance
index=0L
for(profile in c('requested_only','structural_omission'))for(pop in c('frozen_MDS','WHO_v3_MDS')){
 index=index+1L;a=z$assignments[[profile]]
 ix=z$populations[[pop]]&z$complete&!is.na(a$conditional_group)
 x=z$master[ix,];x$tax_raw=a$conditional_group[ix];x$marcs_raw=as.character(x$class_display_v3)
 mp=pool_map(x$marcs_raw,x$OS_STATUS);tp=pool_map(x$tax_raw,x$OS_STATUS)
 x$marcs=factor(unname(mp[x$marcs_raw]));x$tax=factor(unname(tp[x$tax_raw]));x$male=as.integer(x$SEX=='M')
 all_maps[[index]]=rbind(data.frame(profile,population=pop,framework='MARCS',raw_group=names(mp),model_group=unname(mp)),
 data.frame(profile,population=pop,framework='adapted taxonomy',raw_group=names(tp),model_group=unname(tp)))
 all_flow[[index]]=data.frame(profile,population=pop,n=nrow(x),deaths=sum(x$OS_STATUS),
 MARCS_raw_groups=length(unique(x$marcs_raw)),MARCS_model_groups=nlevels(x$marcs),
 taxonomy_raw_groups=length(unique(x$tax_raw)),taxonomy_model_groups=nlevels(x$tax))
 cat('Starting',profile,pop,'n=',nrow(x),'deaths=',sum(x$OS_STATUS),'\n');flush.console()
 fits=fit(x);app=sapply(fits,C,dat=x);optim=matrix(NA_real_,B,length(forms),dimnames=list(NULL,names(forms)));boot=optim
 set.seed(20261111+index)
 for(b in seq_len(B)){
  xb=x[sample.int(nrow(x),nrow(x),replace=TRUE),]
  zz=try(fit(xb),silent=TRUE)
  if(!inherits(zz,'try-error')){
   ca=try(sapply(zz,C,dat=xb),silent=TRUE);ct=try(sapply(zz,C,dat=x),silent=TRUE)
   if(!inherits(ca,'try-error')&&!inherits(ct,'try-error')&&all(is.finite(ca))&&all(is.finite(ct))){optim[b,]=ca-ct;boot[b,]=ca}
  }
  if(b%%100==0){cat(' ',b,'/',B,'bootstrap resamples\n');flush.console()}
 }
 if(any(colSums(is.finite(optim))<.95*B))stop('More than 5% invalid bootstrap samples: ',profile,' ',pop)
 metrics=data.frame(profile,population=pop,model=names(forms),n=nrow(x),deaths=sum(x$OS_STATUS),
 c_apparent=unname(app),optimism=unname(colMeans(optim,na.rm=TRUE)),
 c_corrected=unname(app-colMeans(optim,na.rm=TRUE)),B_ok=unname(colSums(is.finite(optim))))
 contrasts=list(c('MARCS_age_sex','taxonomy_age_sex'),c('MARCS_IPSSM','taxonomy_IPSSM'),
 c('MARCS_age_sex','age_sex'),c('taxonomy_age_sex','age_sex'),c('MARCS_IPSSM','IPSSM'),c('taxonomy_IPSSM','IPSSM'))
 diffs=do.call(rbind,lapply(contrasts,function(co){u=co[1];v=co[2]
  shift=mean(optim[,u]-optim[,v],na.rm=TRUE)
  ci=quantile(boot[,u]-boot[,v],c(.025,.975),na.rm=TRUE)-shift
  data.frame(profile,population=pop,contrast=paste(u,'minus',v),
   difference=unname(app[u]-app[v]-shift),lo=ci[1],hi=ci[2],B_ok=sum(is.finite(boot[,u]-boot[,v])))
 }))
 lrt=do.call(rbind,lapply(contrasts[-c(1,2)],function(co){f=fits[[co[1]]];r=fits[[co[2]]]
 chi=2*(f$loglik[2]-r$loglik[2]);df=sum(!is.na(coef(f)))-sum(!is.na(coef(r)))
 data.frame(profile,population=pop,comparison=paste(co[1],'over',co[2]),chisq=chi,df,p=pchisq(chi,df,lower.tail=FALSE))}))
 all_metrics[[index]]=metrics;all_diffs[[index]]=diffs;all_lrt[[index]]=lrt
 bundles[[paste(profile,pop,sep='__')]]=list(patient_IDs=x$ID,fits=fits,bootstrap_optimism=optim,
 bootstrap_apparent_C=boot,seed=20261111+index)
 wc(do.call(rbind,all_metrics),'OS_metrics');wc(do.call(rbind,all_diffs),'OS_differences')
 wc(do.call(rbind,all_lrt),'OS_likelihood_ratio_tests');wc(do.call(rbind,all_maps),'OS_pooling_maps')
 wc(do.call(rbind,all_flow),'OS_sample_flow')
 saveRDS(bundles,file.path(OUT,'OS_models_and_bootstrap.rds'))
 print(metrics[,c('model','n','deaths','c_corrected','B_ok')],row.names=FALSE)
}
capture.output(sessionInfo(),file=file.path(OUT,'sessionInfo_OS.txt'))
cat('Completed four conditional comparisons. No full-taxonomy or independent MARCS validation is claimed.\n')
