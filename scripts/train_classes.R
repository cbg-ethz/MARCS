#!/usr/bin/env Rscript
# Optional NEW stochastic training. Never overwrites the frozen model.
# Usage: Rscript scripts/train_classes.R k restarts cores
suppressPackageStartupMessages(library(clustNet))
a=commandArgs(TRUE);k=if(length(a)>0)as.integer(a[1])else 9L;restarts=if(length(a)>1)as.integer(a[2])else 100L;cores=if(length(a)>2)as.integer(a[3])else 1L
ROOT=normalizePath(Sys.getenv('MARCS_ROOT',unset=getwd()));options(mc.cores=cores)
Sys.setenv(MARCS_BASE=file.path(ROOT,'pipeline/class_learning'))
source(file.path(ROOT,'pipeline/class_learning/00_build_input.R'))
out=file.path(ROOT,'results/new_training',paste0('k',k));dir.create(out,recursive=TRUE,showWarnings=FALSE)
RNGkind("L'Ecuyer-CMRG")
for(i in seq_len(restarts)){
  f=file.path(out,sprintf('restart_%03d.rds',i));if(file.exists(f))next
  set.seed(20261111+i)
  fit=clustNet::get_clusters(as.matrix(X),k_clust=k,n_bg=2,quick=FALSE,EMseeds=1,bdepar=list(chi=.5,edgepf=8))
  saveRDS(fit,f)
}
capture.output(sessionInfo(),file=file.path(out,'sessionInfo.txt'))
writeLines(paste('k',k,'restarts',restarts,'cores',cores,'RNG L\'Ecuyer-CMRG'),file.path(out,'settings.txt'))
