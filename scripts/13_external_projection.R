#!/usr/bin/env Rscript
# Available-feature projection of the MD Anderson cohort onto the frozen model, without class learning.
# Extract only the two pure functions; never execute the legacy analysis driver.
ROOT=normalizePath(Sys.getenv('MARCS_ROOT',getwd()))
suppressPackageStartupMessages(library(Matrix))
OUT=file.path(ROOT,'results/external_and_stability');dir.create(OUT,recursive=TRUE,showWarnings=FALSE)
for(ex in parse(file.path(ROOT,'pipeline/scripts/validate_marcs_external.R'))){
 s=paste(deparse(ex),collapse=' ')
 if(grepl('^(get_classification_fallback|clean_feature_names) <- function',s))eval(ex)
}
model=readRDS(file.path(ROOT,'data/source/marcs_9k.rds'))
src=file.path(ROOT,'data/source/validation')
raw=read.table(file.path(src,'mda_binary-mutationCovariate-matrix.txt'),header=TRUE,check.names=FALSE)
X=clean_feature_names(raw)
clinical=readRDS(file.path(src,'aml_data.rds'));os=readRDS(file.path(src,'os_data.rds'))
old=read.csv(file.path(ROOT,'data/validation_assignments/validation_cluster_assignments.csv'))
stopifnot(nrow(X)==1323,nrow(clinical)==1323,length(os$time)==1323,identical(as.character(old$UPI),as.character(clinical$UPI)))
shared=intersect(colnames(model$data),names(X));missing=setdiff(colnames(model$data),shared)
stopifnot(length(shared)==42,identical(tail(shared,2),c('AGE','SEX')),length(missing)==8)
availability=data.frame(feature=colnames(model$data),observed=colnames(model$data)%in%shared)
availability$raw_column=names(raw)[match(availability$feature,names(X))]
write.csv(availability,file.path(OUT,'external_feature_availability.csv'),row.names=FALSE)
fit=get_classification_fallback(model,X)
stopifnot(identical(as.integer(fit$clustermembership),as.integer(old$cluster_num)))
map=c('fusion-enriched AML','TET2-dominant low-blast','spliceosome–chromatin myelodysplasia-related',
 'U2AF1/ASXL1 dysplastic','NPM1-mutant AML','SF3B1-dominant low-blast MDS','TP53-complex','oligomutated MDS/AML','SRSF2-dominant')
P=as.data.frame(fit$allrelativeprobabs);names(P)=paste0('posterior_class_',1:9)
stopifnot(max(abs(rowSums(P)-1))<1e-10)
D=cbind(data.frame(UPI=clinical$UPI,Dx=clinical$Dx,cluster_num=fit$clustermembership,
 class=map[fit$clustermembership],os_time=as.numeric(os$time),os_event=as.integer(os$event)),X,P)
D$max_posterior=apply(P,1,max);D$posterior_margin=apply(P,1,function(p)diff(sort(p,decreasing=TRUE)[2:1]))
write.csv(D,file.path(OUT,'external_full_1323.csv'),row.names=FALSE)
write.csv(D[D$Dx%in%c('AML','MDS','CMML'),],file.path(OUT,'external_within_spectrum_1153.csv'),row.names=FALSE)
jsonlite::write_json(list(n=1323,observed=shared,unobserved=missing,assignment_agreement=1,
 method='Historical induced-subgraph available-feature projection; frozen class weights and discovery data; no new clustering',
 note='Posterior summaries are descriptive, not calibrated abstention or out-of-distribution thresholds'),
 file.path(OUT,'external_projection_audit.json'),pretty=TRUE,auto_unbox=TRUE)
capture.output(sessionInfo(),file=file.path(OUT,'sessionInfo_projection.txt'))
cat('42/50 harmonised variables; all 1323 assignments exactly reproduced.\n')
