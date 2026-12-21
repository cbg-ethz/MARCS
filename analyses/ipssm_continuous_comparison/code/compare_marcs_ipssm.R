#!/usr/bin/env Rscript
# Frozen MARCS labels versus continuous IPSS-M, OS, 25 November 2026.
# Run from the MARCS project: Rscript ipssm_continuous_comparison/code/compare_marcs_ipssm.R
# Optional: --input=/path/master_v3.csv --out=/path/output --B=500 --cores=4
# --quick=1 runs the first configuration only; separate output directory required.
suppressPackageStartupMessages({library(survival); library(splines); library(parallel)})
args <- commandArgs(trailingOnly=TRUE)
arg <- function(key, default) { x <- args[startsWith(args,paste0('--',key,'='))]; if(length(x)) sub(paste0('^--',key,'='),'',x[1]) else default }
input <- normalizePath(arg('input','nov15/code/data/curated/master_v3.csv'),mustWork=TRUE)
out <- arg('out','ipssm_continuous_comparison')
B <- as.integer(arg('B','500')); cores <- as.integer(arg('cores','4')); seed <- 20261125L
quick <- arg('quick','0')=='1'
stratified_only <- arg('stratified-only','0')=='1'
stopifnot(B>=20,cores>=1)
for(p in c(out,file.path(out,'results'),file.path(out,'logs'))) dir.create(p,recursive=TRUE,showWarnings=FALSE)
writeLines(c(paste('Input:',input),paste('MD5:',tools::md5sum(input)),paste('Bootstrap:',B),
             paste('Seed:',seed),paste('Cores:',cores),capture.output(sessionInfo())),file.path(out,'logs/session_info.txt'))
m <- read.csv(input,check.names=FALSE,stringsAsFactors=FALSE,na.strings=c('','NA'))
stopifnot(nrow(m)==7180L,!anyDuplicated(m$ID),all(m$OS_STATUS %in% c(0,1)))
need <- c('ID','cohort','OS_YEARS','OS_STATUS','AGE','SEX','BM_BLASTS','IPSSM_score','class_display_v3','WHO22s','in_ipssm_2902','in_ipssm_2201')
stopifnot(all(need %in% names(m)))
m$SEXm <- match(m$SEX,c('F','M'))-1L
m$MARCS <- m$class_display_v3
m$MARCS[m$MARCS=='U2AF1/ASXL1 dysplastic'] <- 'ASXL1-dominant dysplastic'
m$MARCS[m$MARCS=='spliceosome–chromatin myelodysplasia-related'] <- 'secondary-type AML'
complete <- complete.cases(m[,c('OS_YEARS','OS_STATUS','AGE','SEXm','BM_BLASTS','IPSSM_score','MARCS')]) &
  is.finite(m$OS_YEARS) & m$OS_YEARS>=0 & is.finite(m$IPSSM_score)
who <- !is.na(m$WHO22s) & grepl('^MDS-',m$WHO22s) & m$cohort %in% c('Bernard','Kewan')
prior <- !is.na(m$in_ipssm_2902) & m$in_ipssm_2902
members <- data.frame(ID=m$ID,cohort=m$cohort,WHO22s=m$WHO22s,WHO_MDS=who,
                      previous_IPSSM_flag=prior,previous_IWG_2201=m$in_ipssm_2201,complete=complete)
write.csv(members,file.path(out,'results/population_membership.csv'),row.names=FALSE)
audit <- aggregate(rep(1,nrow(members)),members[,c('cohort','WHO22s','WHO_MDS','previous_IPSSM_flag','previous_IWG_2201','complete')],sum)
names(audit)[ncol(audit)] <- 'n'; write.csv(audit,file.path(out,'results/population_audit.csv'),row.names=FALSE)
flow <- do.call(rbind,lapply(c('WHO2022_MDS','previous_IPSSM_flag'),function(pop)do.call(rbind,lapply(c('Bernard','Kewan'),function(co){
  inpop <- if(pop=='WHO2022_MDS')who else prior; ii <- inpop & m$cohort==co
  data.frame(population=pop,cohort=co,n_before_complete=sum(ii),missing_IPSSM=sum(ii & is.na(m$IPSSM_score)),
    n_complete=sum(ii & complete),deaths=sum(m$OS_STATUS[ii & complete]),
    non_WHO_MDS_included=sum(ii & complete & !grepl('^MDS-',m$WHO22s)))
}))))
write.csv(flow,file.path(out,'results/sample_flow.csv'),row.names=FALSE)

fit_model <- function(t,s,X,st=NULL) {
  warns <- character()
  f <- tryCatch(withCallingHandlers({
    if(is.null(st)) coxph(Surv(t,s)~X,ties='efron',control=coxph.control(iter.max=50))
    else coxph(Surv(t,s)~X+strata(st),ties='efron',control=coxph.control(iter.max=50))
  },warning=function(w){warns <<- c(warns,conditionMessage(w)); invokeRestart('muffleWarning')}),error=function(e)NULL)
  if(is.null(f))return(NULL)
  if(any(grepl('infinite|did not converge|ran out',warns,ignore.case=TRUE)))return(NULL)
  b <- coef(f); b[is.na(b)] <- 0
  if(any(!is.finite(b)))return(NULL)
  list(b=b,fit=f,warnings=warns)
}
get_c <- function(t,s,lp,st=NULL,uno=FALSE) {
  # survival 3.8-3 returns an incorrect stratified C with std.err=FALSE.
  # Keeping variance calculation enabled for stratified calls reproduces both
  # concordance(formula) and summary(coxph)$concordance exactly.
  survival::concordancefit(Surv(t,s),lp,strata=st,reverse=TRUE,std.err=!is.null(st),
    timewt=if(uno)'n/G2' else 'n',ymax=if(uno)5 else NULL)$concordance
}
design <- function(d,terms)model.matrix(as.formula(paste('~',paste(terms,collapse='+'))),d)[,-1,drop=FALSE]
pool_classes <- function(d){
  nn <- table(d$MARCS); ee <- tapply(d$OS_STATUS,d$MARCS,sum)
  rare <- names(nn)[nn<20 | ee[names(nn)]<5]
  lab <- ifelse(d$MARCS %in% rare,'Pooled sparse classes',d$MARCS)
  d$F_MARCS <- relevel(factor(lab),names(which.max(table(lab))))
  list(d=d,map=data.frame(class=names(nn),n=as.integer(nn),deaths=as.integer(ee[names(nn)]),
        model_class=ifelse(names(nn)%in%rare,'Pooled sparse classes',names(nn))))
}
configs <- expand.grid(population=c('WHO2022_MDS','previous_IPSSM_flag'),
  cohort=c('Bernard','Kewan','pooled','pooled_stratified'),adjustment=c('age','age_sex','age_sex_blasts'),
  specification='linear',stringsAsFactors=FALSE)
# Flexible-score/age sensitivity uses the natural-spline df=3 specification of
# the manuscript's head-to-head taxonomy comparisons. Blasts remain linear.
flex <- configs[configs$population=='WHO2022_MDS',];flex$specification <- 'spline_age_IPSSM'
configs <- rbind(configs,flex)
configs$config_id <- sprintf('C%02d',seq_len(nrow(configs)))
allconfigs <- configs
if(quick)configs<-configs[1,,drop=FALSE]
if(stratified_only)configs<-configs[configs$cohort=='pooled_stratified',,drop=FALSE]
write.csv(if(quick)configs else allconfigs,file.path(out,'results/configurations.csv'),row.names=FALSE)
allmetrics<-alldiffs<-alllrt<-allpools<-list()
for(ci in seq_len(nrow(configs))){
  cfg<-configs[ci,]; flag<-if(cfg$population=='WHO2022_MDS')who else prior
  sel<-flag & complete
  if(cfg$cohort %in% c('Bernard','Kewan'))sel<-sel & m$cohort==cfg$cohort
  d<-m[sel,,drop=FALSE]; pp<-pool_classes(d);d<-pp$d
  st<-if(cfg$cohort=='pooled_stratified')as.integer(factor(d$cohort))else NULL
  age<-if(cfg$specification=='linear')'AGE' else 'ns(AGE,df=3)'
  score<-if(cfg$specification=='linear')'IPSSM_score' else 'ns(IPSSM_score,df=3)'
  covs<-c(age,if(cfg$adjustment!='age')'SEXm',if(cfg$adjustment=='age_sex_blasts')'BM_BLASTS')
  terms<-list(Clinical=covs,MARCS=c(covs,'F_MARCS'),IPSSM=c(covs,score),Combined=c(covs,score,'F_MARCS'))
  Xs<-lapply(terms,function(v)design(d,v));t<-d$OS_YEARS;s<-d$OS_STATUS
  fits<-lapply(Xs,function(X)fit_model(t,s,X,st))
  if(any(vapply(fits,is.null,logical(1))))stop('Main model failed: ',cfg$config_id)
  app<-vapply(names(Xs),function(nm)get_c(t,s,drop(Xs[[nm]]%*%fits[[nm]]$b),st),numeric(1))
  uno<-vapply(names(Xs),function(nm)get_c(t,s,drop(Xs[[nm]]%*%fits[[nm]]$b),st,TRUE),numeric(1))
  # The same patients, class-pooling map, design bases and bootstrap draws are
  # used for every model. Pooled draws preserve the observed cohort sizes.
  groups<-split(seq_len(nrow(d)),d$cohort)
  boot<-mclapply(seq_len(B),function(bb){
    set.seed(seed+10000L*as.integer(sub('^C','',cfg$config_id))+bb)
    ix<-unlist(lapply(groups,function(g)sample(g,length(g),replace=TRUE)),use.names=FALSE)
    stb<-if(is.null(st))NULL else st[ix]
    ans<-vapply(names(Xs),function(nm){
      X<-Xs[[nm]]; f<-fit_model(t[ix],s[ix],X[ix,,drop=FALSE],stb)
      if(is.null(f))return(c(apparent=NA_real_,test=NA_real_))
      c(apparent=get_c(t[ix],s[ix],drop(X[ix,,drop=FALSE]%*%f$b),stb),
        test=get_c(t,s,drop(X%*%f$b),st))
    },numeric(2))
    ans
  },mc.cores=cores,mc.set.seed=FALSE)
  ok<-vapply(boot,function(z)is.matrix(z)&&all(is.finite(z)),logical(1))
  if(sum(ok)<0.9*B)stop('Too many failed bootstrap replicates for ',cfg$config_id,': ',sum(ok),'/',B)
  arr<-simplify2array(boot[ok]); dimnames(arr)[[1]]<-c('apparent','test')
  opt<-rowMeans(arr[1,,,drop=FALSE][1,,]-arr[2,,,drop=FALSE][1,,])
  # Both objects above are model x resample matrices.
  cor<-app-opt
  qs<-t(apply(arr[1,,,drop=FALSE][1,,],1,quantile,probs=c(.025,.975)))
  met<-data.frame(model=names(Xs),n=nrow(d),deaths=sum(s),groups=nlevels(d$F_MARCS),
    C_apparent=app,C_optimism=opt,C_corrected=cor,C_ci_low=qs[,1]-opt,C_ci_high=qs[,2]-opt,
    Uno5_apparent=uno,loglik=vapply(fits,function(z)z$fit$loglik[2],numeric(1)),
    n_params=vapply(fits,function(z)sum(!is.na(coef(z$fit))),numeric(1)),B_requested=B,B_success=sum(ok),row.names=NULL)
  met$AIC<- -2*met$loglik+2*met$n_params
  pairs<-list(MARCS_minus_IPSSM=c('MARCS','IPSSM'),MARCS_added_to_IPSSM=c('Combined','IPSSM'),
              IPSSM_added_to_MARCS=c('Combined','MARCS'),MARCS_added_to_clinical=c('MARCS','Clinical'),
              IPSSM_added_to_clinical=c('IPSSM','Clinical'))
  dif<-do.call(rbind,lapply(names(pairs),function(nm){
    a<-pairs[[nm]][1];b<-pairs[[nm]][2]
    bd<-arr[1,a,]-arr[1,b,];bt<-arr[2,a,]-arr[2,b,];o<-mean(bd-bt)
    data.frame(contrast=nm,model_A=a,model_B=b,delta_apparent=app[a]-app[b],
      optimism=o,delta_corrected=app[a]-app[b]-o,ci_low=unname(quantile(bd,.025))-o,
      ci_high=unname(quantile(bd,.975))-o,B_success=sum(ok),row.names=NULL)
  }))
  lr<-do.call(rbind,lapply(c('MARCS_added_to_IPSSM','IPSSM_added_to_MARCS'),function(nm){
    a<-pairs[[nm]][1];b<-pairs[[nm]][2];fa<-fits[[a]]$fit;fb<-fits[[b]]$fit
    chi<-2*(fa$loglik[2]-fb$loglik[2]);df<-sum(!is.na(coef(fa)))-sum(!is.na(coef(fb)))
    data.frame(contrast=nm,LRT_chisq=chi,LRT_df=df,LRT_p=pchisq(chi,df,lower.tail=FALSE),
      AIC_improvement=AIC(fb)-AIC(fa))
  }))
  addcfg<-function(z)cbind(cfg[rep(1,nrow(z)),,drop=FALSE],z,row.names=NULL)
  allmetrics[[ci]]<-addcfg(met);alldiffs[[ci]]<-addcfg(dif);alllrt[[ci]]<-addcfg(lr);allpools[[ci]]<-addcfg(pp$map)
  # Checkpoints allow interruption without losing completed configurations.
  write.csv(do.call(rbind,allmetrics),file.path(out,'results/model_performance.csv'),row.names=FALSE)
  write.csv(do.call(rbind,alldiffs),file.path(out,'results/paired_differences.csv'),row.names=FALSE)
  write.csv(do.call(rbind,alllrt),file.path(out,'results/likelihood_ratio_tests.csv'),row.names=FALSE)
  write.csv(do.call(rbind,allpools),file.path(out,'results/class_pooling.csv'),row.names=FALSE)
  saveRDS(list(configuration=cfg,boot=arr,metrics=met,differences=dif,LRT=lr,pooling=pp$map),file.path(out,'results',paste0(cfg$config_id,'_bootstrap.rds')))
  dir<-dif[dif$contrast=='MARCS_minus_IPSSM',];inc<-dif[dif$contrast=='MARCS_added_to_IPSSM',]
  cat(sprintf('%s %s %s %s %s n=%d deaths=%d C_MARCS=%.4f C_IPSSM=%.4f delta=%.4f add=%.4f B=%d\n',
    cfg$config_id,cfg$population,cfg$cohort,cfg$adjustment,cfg$specification,nrow(d),sum(s),cor['MARCS'],cor['IPSSM'],dir$delta_corrected,inc$delta_corrected,sum(ok)))
  flush.console()
}
# Rebuild final tables from checkpoints, including unchanged unstratified
# configurations after a --stratified-only rerun.
if(!quick){
  checkpoints<-lapply(allconfigs$config_id,function(id){p<-file.path(out,'results',paste0(id,'_bootstrap.rds'));if(file.exists(p))readRDS(p) else NULL})
  checkpoints<-Filter(Negate(is.null),checkpoints)
  bindcheckpoint<-function(field){do.call(rbind,lapply(checkpoints,function(z){v<-z[[field]];if(is.null(v))return(NULL);cbind(z$configuration[rep(1,nrow(v)),,drop=FALSE],v,row.names=NULL)}))}
  write.csv(bindcheckpoint('metrics'),file.path(out,'results/model_performance.csv'),row.names=FALSE)
  write.csv(bindcheckpoint('differences'),file.path(out,'results/paired_differences.csv'),row.names=FALSE)
  write.csv(bindcheckpoint('LRT'),file.path(out,'results/likelihood_ratio_tests.csv'),row.names=FALSE)
  if(all(vapply(checkpoints,function(z)!is.null(z$pooling),logical(1))))
    write.csv(bindcheckpoint('pooling'),file.path(out,'results/class_pooling.csv'),row.names=FALSE)
}
cat('DONE\n')
