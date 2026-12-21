#!/usr/bin/env Rscript
ROOT=normalizePath(Sys.getenv('MARCS_ROOT',unset=getwd()));setwd(ROOT)
source('R/taxonomy.R');source('R/taxonomy_adapted.R')
OUT=file.path(ROOT,'results/kewan_adapted');dir.create(OUT,recursive=TRUE,showWarnings=FALSE)
wc=function(x,n)write.csv(x,file.path(OUT,paste0(n,'.csv')),row.names=FALSE,na='')
z=readRDS('results/kewan_taxonomy/Kewan_taxonomy.rds')
mv=readRDS('data/curated/master_v3.rds');m=mv[match(z$master$ID,mv$ID),]
stopifnot(nrow(m)==1357,!anyNA(m$ID),all(m$ID==z$inputs$ID))
sourceMDS=m$WHO_2016_preferred%in%c('HR-MDS','LR-MDS','MDS-EB1','MDS-EB2')
populations=list(all_Kewan=rep(TRUE,nrow(m)),frozen_MDS=m$in_ipssm_2902,
 WHO_v3_MDS=grepl('^MDS',as.character(m$WHO22)),
 source_MDS_blasts_lt20=sourceMDS & m$BM_BLASTS<20)
complete=complete.cases(m[,c('OS_YEARS','OS_STATUS','IPSSM_score','AGE','SEX')]) & m$OS_YEARS>=0
wc(do.call(rbind,lapply(names(populations),function(p)data.frame(population=p,
 n=sum(populations[[p]]),complete_OS_IPSSM_age_sex=sum(populations[[p]]&complete),
 deaths=sum(m$OS_STATUS[populations[[p]]])))),'population_definitions')
wc(data.frame(ID=m$ID,source_WHO2016=m$WHO_2016_preferred,WHO_v3=m$WHO22,
 old_AML_flag=m$is_AML_flag,frozen_MDS=populations$frozen_MDS,
 WHO_v3_MDS=populations$WHO_v3_MDS,source_MDS_blasts_lt20=populations$source_MDS_blasts_lt20),
 'population_membership')
profiles=c('requested_only','structural_omission','structural_U2AF1',
           'structural_U2AF1_chr7','gene_level_proxies')
aa=lapply(profiles,function(p)assign_adapted_taxonomy(z$inputs,p));names(aa)=profiles
baseline=data.frame(ID=z$assignments$ID,profile='original_complete_hierarchy',
 conditional_group=z$assignments$taxonomy_strict,
 first_observed_group=z$assignments$taxonomy_available,
 possible_groups=z$assignments$possible_groups,n_possible_groups=z$assignments$n_possible_groups,
 unresolved_prior_rules=z$assignments$unavailable_prior_rules,assumptions_applied='none')
aa=c(list(original_complete_hierarchy=baseline),aa)
coverage=list();counts=list();blockers=list()
for(p in names(aa)){
 a=aa[[p]];identified=!is.na(a$conditional_group)
 for(pop in names(populations)){
  ix=populations[[pop]]&complete;yes=ix&identified
  coverage[[length(coverage)+1]]=data.frame(profile=p,population=pop,n_population=sum(ix),
   n_assigned=sum(yes),percent_assigned=round(100*sum(yes)/sum(ix),1),
   deaths_assigned=sum(m$OS_STATUS[yes]),n_unresolved=sum(ix&!identified))
  if(any(yes)){
   tab=as.data.frame(table(group=a$conditional_group[yes]),responseName='n')
   ev=aggregate(m$OS_STATUS[yes],list(group=a$conditional_group[yes]),sum);names(ev)[2]='deaths'
   counts[[length(counts)+1]]=cbind(profile=p,population=pop,merge(tab,ev,by='group'))
  }
 }
 bl=unlist(strsplit(a$unresolved_prior_rules[!identified],'; ',fixed=TRUE));bl=bl[nzchar(bl)]
 if(length(bl))blockers[[length(blockers)+1]]=cbind(profile=p,as.data.frame(table(rule=bl),responseName='n'))
 pm=cbind(a,m[,c('OS_YEARS','OS_STATUS','IPSSM_score','AGE','SEX')],
          frozen_MDS=populations$frozen_MDS,WHO_v3_MDS=populations$WHO_v3_MDS,
          MARCS=m$class_display_v3)
 wc(pm,paste0('assignments_',p))
}
coverage=do.call(rbind,coverage);wc(coverage,'coverage');wc(do.call(rbind,counts),'class_counts')
wc(do.call(rbind,blockers),'unresolved_rule_counts')
spec=data.frame(profile=profiles,role=c('requested analysis','structural sensitivity',rep('coverage strategy only',3)),
 changes=c('Omit MLL-PTD/MYC terms; CK defines TP53-complex; TP53 mutation without CK presumed single-hit',
 'Requested changes plus omission of unrecorded inv(3) and der(1;7)',
 'Structural sensitivity plus combined U2AF1 gene-level group',
 'Combined U2AF1 plus chromosome-7 loss (monosomy 7/del7q) and SETBP1 proxy group',
 'Previous changes plus all IDH2 hotspots and TET2/SRSF2 co-mutation proxy; not bi-TET2'))
wc(spec,'scenario_definitions')
saveRDS(list(master=m,inputs=z$inputs,assignments=aa,populations=populations,
 complete=complete,coverage=coverage,specification=spec),file.path(OUT,'adapted_inputs_and_assignments.rds'))
capture.output(sessionInfo(),file=file.path(OUT,'sessionInfo_coverage.txt'))
print(coverage[coverage$population%in%c('all_Kewan','frozen_MDS','WHO_v3_MDS'),],row.names=FALSE)
