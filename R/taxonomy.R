# IWG-PM hierarchical molecular taxonomy (Bernard et al, Blood 2024, Figure 2).
# TRUE/FALSE/NA encode present/absent/not measured. NA is never silently changed
# to FALSE in the strict assignment. The provisional label uses observed positives
# only and is explicitly conditional on unavailable earlier rules being negative.
taxonomy_rules <- function(d) {
  v <- function(n) if(n %in% names(d)) as.logical(d[[n]]) else rep(NA,nrow(d))
  cnt_min <- rowSums(cbind(v('WT1'),v('FLT3'),v('MLL_PTD'),v('MYC')),na.rm=TRUE)
  cnt_max <- cnt_min + rowSums(is.na(cbind(v('WT1'),v('FLT3'),v('MLL_PTD'),v('MYC'))))
  two <- ifelse(cnt_min>=2,TRUE,ifelse(cnt_max<2,FALSE,NA))
  list(DDX41=v('DDX41'), `AML-like`=v('NPM1')|v('inv3')|two,
       `TP53-complex`=v('TP53multi')|v('CK'), `der(1;7)`=v('der17'),
       `-7/SETBP1`=v('monosomy7')|v('SETBP1'), `del(5q)`=v('del5q'),
       `EZH2-ASXL1`=v('EZH2')&v('ASXL1'),
       `IDH-STAG2`=v('IDH2_R140')|v('IDH1')|(v('STAG2')&v('ASXL1'))|(v('STAG2')&v('SRSF2')),
       `BCOR/L1`=v('BCOR')|v('BCORL1'),
       `bi-TET2`=v('TET2bi')|(v('TET2')&v('SRSF2')&v('TET2_SRSF2_cumVAF_gt50')),
       `U2AF1 Q157`=v('U2AF1_Q157'), `U2AF1 S34`=v('U2AF1_S34'),
       SRSF2=v('SRSF2'), ZRSR2=v('ZRSR2'), SF3B1=v('SF3B1'),
       `CCUS-like`=(v('DNMT3A')|v('TET2')|v('TP53mono')|v('delY')) & !v('other_recurrent'),
       mNOS=v('other_recurrent'), `No-event`=rep(TRUE,nrow(d)))
}

assign_taxonomy <- function(d) {
  rules=taxonomy_rules(d); nm=names(rules); mat=do.call(cbind,rules)
  ans=lapply(seq_len(nrow(d)),function(i) {
    x=mat[i,]; first=which(!is.na(x)&x)[1]
    possibles=nm[c(which(is.na(x[seq_len(first)])),first)]
    provisional=nm[first]
    if(provisional=='No-event' && 'TP53' %in% names(d) && isTRUE(as.logical(d$TP53[i]))) provisional='TP53 (allelic state unavailable)'
    # Hotspot-unspecified U2AF1 is represented as a combined provisional group.
    if(provisional %in% c('SRSF2','ZRSR2','SF3B1','CCUS-like','mNOS','No-event') &&
       isTRUE(as.logical(d$U2AF1[i])) && is.na(d$U2AF1_Q157[i]) && is.na(d$U2AF1_S34[i]))
      provisional='U2AF1 (hotspot unavailable)'
    data.frame(ID=d$ID[i],taxonomy_available=provisional,
      taxonomy_strict=if(length(possibles)==1)possibles else NA_character_,
      possible_groups=paste(unique(possibles),collapse='; '),
      unavailable_prior_rules=paste(nm[which(is.na(x[seq_len(first)]))],collapse='; '),
      n_possible_groups=length(unique(possibles)))
  })
  do.call(rbind,ans)
}
