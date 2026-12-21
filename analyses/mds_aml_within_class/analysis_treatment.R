# Run from the repository root, or set MARCS_ROOT to it.
ROOT <- Sys.getenv("MARCS_ROOT", normalizePath("."))
suppressPackageStartupMessages({library(survival);library(ggplot2);library(patchwork);library(data.table)})
set.seed(20261214)
out <- file.path(ROOT, "analyses/mds_aml_within_class")
dir.create(out, showWarnings=FALSE)
d <- fread(file.path(ROOT, "data/curated/master_v3.csv"),
           select=c("class_display_v3","disease3","cohort","AGE","SEX","OS_YEARS","OS_STATUS","TreatmentGroup","WHO_2016_preferred"))
map <- c("TP53-complex"="TP53-complex","SRSF2-dominant"="SRSF2-dominant",
 "spliceosome–chromatin myelodysplasia-related"="secondary-type AML","U2AF1/ASXL1 dysplastic"="ASXL1-dysplastic",
 "NPM1-mutant AML"="NPM1-mutant AML","oligomutated MDS/AML"="oligomutated","fusion-enriched AML"="fusion-enriched AML",
 "TET2-dominant low-blast"="TET2-dominant","SF3B1-dominant low-blast MDS"="SF3B1-dominant")
d[, cls := map[class_display_v3]]
pal <- c("TP53-complex"="#2f0000","SRSF2-dominant"="#9B2226","secondary-type AML"="#BB3E03","ASXL1-dysplastic"="#CA6702",
 "NPM1-mutant AML"="#B08B57","oligomutated"="#EE9B00","fusion-enriched AML"="#E9D8A6","TET2-dominant"="#0A9396","SF3B1-dominant"="#005F73")
d <- d[!is.na(OS_YEARS) & !is.na(AGE) & !is.na(SEX)]
cat("n analysable:", nrow(d), "\n")

run <- function(dd, tag, minn=30, B=500, strat_cohort=FALSE, tx=FALSE){
  adj <- if(tx) "+pspline(AGE,df=3)+SEX+factor(tx)" else "+pspline(AGE,df=3)+SEX"
  dd <- copy(dd)
  tab <- dcast(dd[, .N, by=.(cls,dis)], cls~dis, value.var="N", fill=0)
  keep <- tab[MDS>=minn & AML>=minn, cls]
  dd <- dd[cls %in% keep & dis %in% c("MDS","AML")]
  dd[, cell := factor(paste(cls, dis, sep=" | "))]
  cells <- levels(dd$cell)
  fitcox <- function(x){
    f <- as.formula(paste0("Surv(OS_YEARS,OS_STATUS)~cell", adj, if(strat_cohort) "+strata(cohort)" else ""))
    m <- coxph(f, data=x)
    b <- c(0, coef(m)[paste0("cell",cells[-1])]); names(b) <- cells; b }
  stats <- function(b){
    D <- abs(outer(b,b,"-"))
    L <- list()
    for (k in keep) for (s in c("MDS","AML")) {
      o <- setdiff(c("MDS","AML"), s); me <- paste(k,s,sep=" | "); twin <- paste(k,o,sep=" | ")
      same_dis <- paste(setdiff(keep,k), s, sep=" | "); oth_dis <- paste(setdiff(keep,k), o, sep=" | ")
      L[[length(L)+1]] <- data.table(class=k, from=s, d_sameclass=D[me,twin],
        d_sameDisease_otherclass_mean=mean(D[me,same_dis]), d_sameDisease_otherclass_min=min(D[me,same_dis]),
        frac_otherclass_sameDis_closer=mean(D[me,same_dis] < D[me,twin]),
        d_otherDisease_otherclass_mean=mean(D[me,oth_dis]))
    }
    res <- rbindlist(L)
    res[, delta := d_sameDisease_otherclass_mean - d_sameclass]
    res
  }
  b0 <- fitcox(dd); s0 <- stats(b0)
  boots <- rbindlist(lapply(1:B, function(i){
    x <- dd[, .SD[sample(.N, replace=TRUE)], by=cell]
    s <- stats(fitcox(x)); s[, it:=i] }))
  ci <- boots[, .(delta_lo=quantile(delta,.025), delta_hi=quantile(delta,.975), p_twin_closer=mean(delta>0)), by=.(class,from)]
  glob <- boots[, .(g=mean(delta)), by=.(it,from)][, .(glob_lo=quantile(g,.025), glob_hi=quantile(g,.975)), by=from]
  glob0 <- s0[, .(global_delta=mean(delta), n_class_twin_closer_than_all=sum(frac_otherclass_sameDis_closer==0)), by=from]
  s0 <- merge(s0, ci, by=c("class","from"))
  s0[, analysis:=tag]
  # global partition: class vs disease
  m_c <- coxph(as.formula(paste0("Surv(OS_YEARS,OS_STATUS)~factor(cls)",adj)), dd)
  m_d <- coxph(as.formula(paste0("Surv(OS_YEARS,OS_STATUS)~dis",adj)), dd)
  m_cd <- coxph(as.formula(paste0("Surv(OS_YEARS,OS_STATUS)~factor(cls)+dis",adj)), dd)
  m_i <- coxph(as.formula(paste0("Surv(OS_YEARS,OS_STATUS)~factor(cls)*dis",adj)), dd)
  m_0 <- coxph(as.formula(paste0("Surv(OS_YEARS,OS_STATUS)~1",adj)), dd)
  lr <- function(a,b) 2*(a$loglik[2]-b$loglik[2])
  part <- data.table(analysis=tag, n=nrow(dd), events=sum(dd$OS_STATUS), classes=length(keep),
    chi2_class_given_disease=lr(m_cd,m_d), df_class=length(keep)-1,
    chi2_disease_given_class=lr(m_cd,m_c), chi2_interaction=lr(m_i,m_cd), df_int=length(keep)-1,
    p_interaction=pchisq(lr(m_i,m_cd), length(keep)-1, lower.tail=FALSE),
    C_age_sex=concordance(m_0)$concordance, C_class=concordance(m_c)$concordance,
    C_disease=concordance(m_d)$concordance, C_class_disease=concordance(m_cd)$concordance)
  part <- cbind(part, dcast(merge(glob0,glob,by="from")[, from:=paste0("global_",from)], .~from, value.var=c("global_delta","glob_lo","glob_hi","n_class_twin_closer_than_all"))[, -1])
  list(cells=s0, part=part, b=b0, dd=dd, keep=keep)
}
d[, dis := fcase(disease3=="AML","AML", disease3=="MDS or other","MDS", default="MDSAML")]
d[, tx := fifelse(is.na(TreatmentGroup) | TreatmentGroup=="", "not recorded", TreatmentGroup)]; print(d[, .N, by=.(cohort,tx)])
d2 <- copy(d); d2[dis=="MDSAML", dis:="MDS"]
t1 <- run(d[tx!="not recorded"], "tx-A: + treatment (intensive/non-intensive/untreated), complete cases", tx=TRUE, minn=20)
t2 <- run(d, "tx-B: + treatment incl. 'not recorded' level (all patients)", tx=TRUE)
t3 <- run(d2, "tx-C: + treatment incl. 'not recorded'; <20% incl. MDS/AML", tx=TRUE)
allc <- rbindlist(list(t1$cells,t2$cells,t3$cells)); allp <- rbindlist(list(t1$part,t2$part,t3$part), fill=TRUE)
fwrite(allc, file.path(out,"MA4_pairwise_distances_treatment_adjusted.csv")); fwrite(allp, file.path(out,"MA5_partition_treatment_adjusted.csv"))
print(allp[, .(analysis=substr(analysis,1,30), n, events, classes, chi2_class_given_disease, chi2_disease_given_class, chi2_interaction, p_interaction, C_class, C_disease, C_class_disease, global_delta_global_AML, global_delta_global_MDS)])
print(allc[, .(a=substr(analysis,1,5),class,from,twin=round(d_sameclass,2),mean=round(d_sameDisease_otherclass_mean,2),delta=round(delta,2),lo=round(delta_lo,2),hi=round(delta_hi,2))])
for(o in list(t1,t2)) print(round(exp(o$b),2))
save(t1,t2,t3,file=file.path(out,"results_treatment.RData"))
