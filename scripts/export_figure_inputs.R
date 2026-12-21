#!/usr/bin/env Rscript
# Descriptive flow counts only. Frozen classifications and cohort membership are unchanged.
suppressPackageStartupMessages({library(dplyr); library(jsonlite)})
root=normalizePath(Sys.getenv('MARCS_ROOT',getwd()))
out=file.path(root,'data/figure_inputs');dir.create(out,recursive=TRUE,showWarnings=FALSE)
m=readRDS(file.path(root,'data/curated/master_v3.rds'))
cn=read.csv(file.path(root,'docs/class_names.csv'))
Sys.setenv(MARCS_ROOT=root)
source(file.path(root,'pipeline/core_analyses/00_setup.R'))
disp=setNames(cn$display,cn$internal_level)
write.csv(data.frame(class=CLASS_LEVELS,display=unname(disp[CLASS_LEVELS]),colour=unname(CLASS_PALETTE[CLASS_LEVELS]),n=as.integer(table(factor(m$class,levels=CLASS_LEVELS)))),file.path(out,'classes.csv'),row.names=FALSE)
w=m[m$cohort=='Bernard' & !is.na(m$iwg_molgroup),]
write.csv(data.frame(ID=w$ID,class=as.character(w$class),category=gsub('"','',trimws(w$iwg_molgroup))),file.path(out,'iwg.csv'),row.names=FALSE)
r=bind_rows(data.frame(ID=m$ID,class=as.character(m$class),framework='ELN2022',category=as.character(m$eln2022_fig4)),
 data.frame(ID=m$ID,class=as.character(m$class),framework='ELN2024',category=as.character(m$eln2024_cat)),
 data.frame(ID=m$ID,class=as.character(m$class),framework='IPSS-M',category=as.character(m$ipssm_table1))) %>% filter(!is.na(category),nzchar(category))
stopifnot(nrow(r)==7140,!anyDuplicated(r$ID),nrow(w)==2279)
write.csv(r,file.path(out,'risk.csv'),row.names=FALSE)
cat('Exported exact frozen descriptive memberships.\n')
