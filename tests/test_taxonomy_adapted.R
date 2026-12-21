source('R/taxonomy.R');source('R/taxonomy_adapted.R')
vars=c('DDX41','NPM1','inv3','WT1','FLT3','MLL_PTD','MYC','TP53','TP53multi','CK',
       'der17','monosomy7','SETBP1','del5q','EZH2','ASXL1','IDH2','IDH2_R140',
       'IDH1','STAG2','SRSF2','BCOR','BCORL1','TET2bi','TET2','TET2_SRSF2_cumVAF_gt50',
       'U2AF1','U2AF1_Q157','U2AF1_S34','ZRSR2','SF3B1','DNMT3A','TP53mono','delY',
       'other_recurrent','del(7)')
base=as.data.frame(setNames(rep(list(FALSE),length(vars)),vars),check.names=FALSE);base$ID='test'
case=function(changes,profile='requested_only'){
 d=base;for(v in names(changes))d[[v]]=changes[[v]];assign_adapted_taxonomy(d,profile)}
stopifnot(case(list(MLL_PTD=NA,MYC=NA,SF3B1=TRUE))$conditional_group=='SF3B1')
stopifnot(case(list(WT1=TRUE,FLT3=TRUE,CK=TRUE))$conditional_group=='AML-like')
stopifnot(case(list(WT1=TRUE,FLT3=FALSE,other_recurrent=TRUE))$conditional_group=='mNOS')
stopifnot(case(list(CK=TRUE,TP53=FALSE))$conditional_group=='TP53-complex')
stopifnot(case(list(CK=FALSE,TP53=TRUE))$conditional_group=='CCUS-like')
stopifnot(case(list(DDX41=TRUE,NPM1=TRUE))$conditional_group=='DDX41')
stopifnot(is.na(case(list(CK=TRUE,inv3=NA))$conditional_group))
stopifnot(case(list(CK=TRUE,inv3=NA),'structural_omission')$conditional_group=='TP53-complex')
stopifnot(is.na(case(list(TET2=TRUE,TET2bi=NA,SRSF2=TRUE,TET2_SRSF2_cumVAF_gt50=NA))$conditional_group))
stopifnot(case(list(U2AF1=TRUE,U2AF1_Q157=NA,U2AF1_S34=NA,SF3B1=TRUE),
               'structural_U2AF1')$conditional_group=='U2AF1 (combined)')
stopifnot(is.na(case(list(IDH2=TRUE,IDH2_R140=NA))$conditional_group))
stopifnot(case(list(IDH2=TRUE,IDH2_R140=NA),'gene_level_proxies')$conditional_group=='IDH(any)-STAG2 (proxy)')
cat('12 reduced-feature hierarchy, precedence, and proxy-boundary checks passed\n')
