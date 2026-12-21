#!/usr/bin/env Rscript
# Exact feature frequencies for the retained network topology of Supplementary Figure S22.
ROOT=normalizePath(Sys.getenv('MARCS_ROOT',getwd()));Sys.setenv(MARCS_ROOT=ROOT)
source(file.path(ROOT,'pipeline/figure_code/00_style.R'))
OUT=Sys.getenv('FIGURE1_EXPORT_DIR',file.path(ROOT,'data/figure_inputs/figure1_readability'))
dir.create(OUT,recursive=TRUE,showWarnings=FALSE)
fit=readRDS(file.path(ROOT,'data/source/marcs_9k.rds'))
stopifnot(identical(names(fit$clustermembership),master$ID),identical(as.integer(fit$clustermembership),as.integer(master$ClusterNum)))
dat=as.data.frame(fit$data);memb=fit$clustermembership
freq=t(sapply(1:9,function(k)colSums(dat[memb==k,])/sum(memb==k)))
rel=sweep(freq,2,apply(freq,2,max),'/')
N=read.csv(file.path(ROOT,'data/curated/figure1_retained_networks/nodes.csv'))
E=read.csv(file.path(ROOT,'data/curated/figure1_retained_networks/edges.csv'))
undo=c('+8'='X.8','CK'='complex','-17'='X.17','-5'='X.5','-7'='X.7','inv(16)'='inv.16.','inv(3)'='inv.3.',
 't(6;9)'='t.6.9.','t(8;21)'='t.8.21.','t(9;11)'='t.9.11.','t(9;22)'='t.9.22.','t(v;11)'='t.v.11.',
 'Blasts'='BM_BLASTS','Hb'='HB','Age'='AGE','Sex'='SEX')
feature=function(s)ifelse(s%in%names(undo),undo[s],s)
out=list()
for(i in 1:9){
 k=match(CLASS_LEVELS[i],CLUSTER_MAP9)
 labels=N$label[N$panel==i];features=feature(labels)
 stopifnot(identical(features,colnames(dat)[colnames(dat)%in%features]))
 types=ifelse(features%in%GENES32,'Gene',ifelse(features%in%CYTO12,'Cytogenetic lesion',ifelse(features%in%c('AGE','SEX'),'Covariate','Hematological variable')))
 out[[i]]=data.frame(panel=i,class=CLASS_LEVELS[i],feature=features,label=labels,type=types,
                     relative_frequency=as.numeric(rel[k,features]),size=as.numeric(.6+rel[k,features]*2.4))
 stopifnot(all(E$from[E$panel==i]%in%labels),all(E$to[E$panel==i]%in%labels))
}
write.csv(do.call(rbind,out),file.path(OUT,'network_nodes_exact.csv'),row.names=FALSE)
write.csv(E,file.path(OUT,'network_edges_exact.csv'),row.names=FALSE)
cat('Exported exact published nodes, retained edges and frozen relative feature frequencies.\n')
