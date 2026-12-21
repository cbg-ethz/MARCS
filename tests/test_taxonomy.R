# Boundary cases test the hierarchy and unavailable-information handling.
source('R/taxonomy.R')
vars=c('DDX41','NPM1','inv3','WT1','FLT3','MLL_PTD','MYC','TP53multi','CK','der17','monosomy7','SETBP1','del5q','EZH2','ASXL1','IDH2_R140','IDH1','STAG2','SRSF2','BCOR','BCORL1','TET2bi','TET2','TET2_SRSF2_cumVAF_gt50','U2AF1','U2AF1_Q157','U2AF1_S34','ZRSR2','SF3B1','DNMT3A','TP53mono','delY','other_recurrent')
base=as.data.frame(setNames(rep(list(FALSE),length(vars)),vars));base$ID='test'
case=function(changes){d=base;for(v in names(changes))d[[v]]=changes[[v]];assign_taxonomy(d)}
stopifnot(case(list(DDX41=TRUE,NPM1=TRUE))$taxonomy_strict=='DDX41')
stopifnot(case(list(WT1=TRUE,FLT3=TRUE,CK=TRUE))$taxonomy_strict=='AML-like')
stopifnot(case(list(TP53multi=FALSE,CK=TRUE))$taxonomy_strict=='TP53-complex')
stopifnot(is.na(case(list(DDX41=NA,NPM1=TRUE))$taxonomy_strict))
stopifnot(case(list(U2AF1=TRUE,U2AF1_Q157=NA,U2AF1_S34=NA,SRSF2=TRUE))$taxonomy_available=='U2AF1 (hotspot unavailable)')
stopifnot(case(list(TET2=TRUE,SRSF2=TRUE,TET2_SRSF2_cumVAF_gt50=TRUE))$taxonomy_strict=='bi-TET2')
stopifnot(is.na(case(list(TET2=TRUE,SRSF2=TRUE,TET2_SRSF2_cumVAF_gt50=NA))$taxonomy_strict))
stopifnot(case(list(DNMT3A=TRUE,other_recurrent=TRUE))$taxonomy_strict=='mNOS')
stopifnot(case(list(DNMT3A=TRUE))$taxonomy_strict=='CCUS-like')
stopifnot(case(list())$taxonomy_strict=='No-event')
cat('10 taxonomy hierarchy and missingness tests passed\n')
