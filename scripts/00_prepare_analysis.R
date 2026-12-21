#!/usr/bin/env Rscript
ROOT=normalizePath(Sys.getenv('MARCS_ROOT',unset=getwd()))
source(file.path(ROOT,'pipeline/class_analyses/C0v3_setup_labels.R'))
dir.create(file.path(ROOT,'data/curated'),recursive=TRUE,showWarnings=FALSE)
saveRDS(master,file.path(ROOT,'data/curated/master_v3.rds'))
write.csv(master,file.path(ROOT,'data/curated/master_v3.csv'),row.names=FALSE,na='')
stopifnot(nrow(master)==7180,sum(master$cohort=='Kewan')==1357,
          sum(master$cr_status==1,na.rm=TRUE)==360,sum(master$cr_status==2,na.rm=TRUE)==813)
cat('7180 patients; 360 transformations; 813 deaths before recorded transformation\n')
