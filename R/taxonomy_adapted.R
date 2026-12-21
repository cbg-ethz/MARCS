# Reduced-feature IWG-PM hierarchy for the user-requested Kewan sensitivity.
# All labels are conditional on the explicitly recorded modifications; they are
# never represented as exact assignments under the complete published hierarchy.
adapted_taxonomy_rules <- function(d, profile='requested_only') {
  allowed <- c('requested_only','structural_omission','structural_U2AF1',
               'structural_U2AF1_chr7','gene_level_proxies')
  stopifnot(profile %in% allowed)
  x <- d
  # Omit MLL-PTD/MYC from the AML-like rule; retain NPM1, inv(3), WT1 AND FLT3.
  if(profile!='requested_only') {
    x$inv3[is.na(x$inv3)] <- FALSE
    x$der17[is.na(x$der17)] <- FALSE
  }
  # A presumed single-hit label is assigned only to mutation-positive patients
  # without complex karyotype. It is a proxy, not observed TP53 allelic state.
  x$TP53mono <- as.logical(x$TP53) & !x$CK
  r <- taxonomy_rules(x)
  r[['AML-like']] <- as.logical(x$NPM1) | x$inv3 |
                     (as.logical(x$WT1) & as.logical(x$FLT3))
  r[['TP53-complex']] <- x$CK
  if(profile %in% c('structural_U2AF1','structural_U2AF1_chr7','gene_level_proxies')) {
    i <- match('U2AF1 Q157',names(r))
    r <- append(r[-c(i,i+1)],list(`U2AF1 (combined)`=as.logical(x$U2AF1)),after=i-1)
  }
  if(profile %in% c('structural_U2AF1_chr7','gene_level_proxies')) {
    i <- match('-7/SETBP1',names(r))
    r[[i]] <- as.logical(x[['del(7)']]) | as.logical(x$SETBP1)
    names(r)[i] <- 'chromosome-7 loss/SETBP1 (proxy)'
  }
  if(profile=='gene_level_proxies') {
    # Candidate strategy ONLY: recover all IDH2 mutations without calling them
    # R140, and replace the allelic/VAF-dependent TET2 rule by co-mutation.
    i <- match('IDH-STAG2',names(r))
    r[[i]] <- as.logical(x$IDH2) | as.logical(x$IDH1) |
              (as.logical(x$STAG2) & (as.logical(x$ASXL1)|as.logical(x$SRSF2)))
    names(r)[i] <- 'IDH(any)-STAG2 (proxy)'
    i <- match('bi-TET2',names(r))
    r[[i]] <- as.logical(x$TET2) & as.logical(x$SRSF2)
    names(r)[i] <- 'TET2-SRSF2 (co-mutation proxy)'
  }
  stopifnot(all(vapply(r,length,integer(1))==nrow(d)))
  r
}

assign_adapted_taxonomy <- function(d,profile='requested_only') {
  r <- adapted_taxonomy_rules(d,profile); nm <- names(r); mat <- do.call(cbind,r)
  do.call(rbind,lapply(seq_len(nrow(d)),function(i) {
    x <- mat[i,]; first <- which(!is.na(x)&x)[1]
    possibles <- unique(nm[c(which(is.na(x[seq_len(first)])),first)])
    flags <- 'MLL-PTD/MYC omitted from AML-like rule'
    if(isTRUE(as.logical(d$TP53[i]))) flags <- c(flags,
      if(isTRUE(d$CK[i])) 'CK defines TP53-complex proxy' else 'TP53 presumed single-hit without CK')
    if(profile!='requested_only' && is.na(d$inv3[i])) flags <- c(flags,'unreported inv(3) omitted')
    if(profile!='requested_only' && is.na(d$der17[i])) flags <- c(flags,'unreported der(1;7) omitted')
    if(profile %in% c('structural_U2AF1','structural_U2AF1_chr7','gene_level_proxies') &&
       isTRUE(as.logical(d$U2AF1[i]))) flags <- c(flags,'U2AF1 codons combined')
    if(profile %in% c('structural_U2AF1_chr7','gene_level_proxies') &&
       isTRUE(as.logical(d[['del(7)']][i]))) flags <- c(flags,'monosomy 7/del(7q) combined')
    if(profile=='gene_level_proxies' && isTRUE(as.logical(d$IDH2[i]))) flags <- c(flags,'all IDH2 hotspots combined')
    if(profile=='gene_level_proxies' && isTRUE(as.logical(d$TET2[i]))) flags <- c(flags,'TET2 allele/VAF rule replaced by co-mutation proxy')
    data.frame(ID=d$ID[i],profile=profile,
      conditional_group=if(length(possibles)==1)possibles else NA_character_,
      first_observed_group=nm[first],possible_groups=paste(possibles,collapse='; '),
      n_possible_groups=length(possibles),
      unresolved_prior_rules=paste(nm[which(is.na(x[seq_len(first)]))],collapse='; '),
      assumptions_applied=paste(flags,collapse='; '),stringsAsFactors=FALSE)
  }))
}
