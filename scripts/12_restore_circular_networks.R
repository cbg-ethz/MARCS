#!/usr/bin/env Rscript
# The nine circular class networks (Supplementary Figure S22) with smaller lettering and 7/6 of the width.
# Rendering input: exact retained undirected edges recovered from the frozen
# figure. The graph directions and posterior probabilities are not inferred.
ROOT=normalizePath(Sys.getenv('MARCS_ROOT',getwd()));Sys.setenv(MARCS_ROOT=ROOT)
Sys.setenv(XDG_CACHE_HOME=file.path(tempdir(),'marcs_circular_fonts'));dir.create(Sys.getenv('XDG_CACHE_HOME'),showWarnings=FALSE)
E=read.csv(file.path(ROOT,'data/curated/figure1_retained_networks/edges.csv'))
N=read.csv(file.path(ROOT,'data/curated/figure1_retained_networks/nodes.csv'))
undo=c('+8'='X.8','CK'='complex','-17'='X.17','-5'='X.5','-7'='X.7','inv(16)'='inv.16.','inv(3)'='inv.3.',
 't(6;9)'='t.6.9.','t(8;21)'='t.8.21.','t(9;11)'='t.9.11.','t(9;22)'='t.9.22.','t(v;11)'='t.v.11.',
 'Blasts'='BM_BLASTS','Hb'='HB','Age'='AGE','Sex'='SEX')
feature=function(s)ifelse(s%in%names(undo),undo[s],s)
expr=parse(file.path(ROOT,'pipeline/figure_code/S_class_networks.R'))
for(ex in expr){
 s=paste(deparse(ex),collapse=' ')
 if(grepl('^adjs <-',s)){
  adjs=lapply(1:9,function(k)matrix(0,ncol(dat),ncol(dat),dimnames=list(colnames(dat),colnames(dat))))
  for(i in 1:9){
   k=match(CLASS_LEVELS[i],CLUSTER_MAP9);ed=E[E$panel==i,]
   from=feature(ed$from);to=feature(ed$to)
   stopifnot(all(from%in%colnames(dat)),all(to%in%colnames(dat)))
   for(j in seq_len(nrow(ed))){adjs[[k]][from[j],to[j]]=1;adjs[[k]][to[j],from[j]]=1}
   labels=feature(N$label[N$panel==i]);stopifnot(identical(labels,colnames(dat)[colnames(dat)%in%labels]))
  }
 }else if(grepl('^NODE_PT <-',s)){NODE_PT=7}
 else{
  eval(ex)
  if(grepl('^source\\(file.path\\(MARCS_ROOT, "pipeline/figure_code/00_style.R"',s))W2=16*7/6
 }
}
stopifnot(abs(W2-16*7/6)<.001)
for(i in 1:9){k=match(CLASS_LEVELS[i],CLUSTER_MAP9);a=(adjs[[k]]+t(adjs[[k]]))>0;sel=rowSums(a)>0|rel[k,]>=.999;stopifnot(sum(sel)==sum(N$panel==i),sum(a)/2==sum(E$panel==i))}
cat('Restored nine circular networks; 7-point labels; width',W2,'cm; topology and counts unchanged.\n')
