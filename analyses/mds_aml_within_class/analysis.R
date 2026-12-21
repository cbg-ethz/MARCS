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

run <- function(dd, tag, minn=30, B=500, strat_cohort=FALSE){
  dd <- copy(dd)
  tab <- dcast(dd[, .N, by=.(cls,dis)], cls~dis, value.var="N", fill=0)
  keep <- tab[MDS>=minn & AML>=minn, cls]
  dd <- dd[cls %in% keep & dis %in% c("MDS","AML")]
  dd[, cell := factor(paste(cls, dis, sep=" | "))]
  cells <- levels(dd$cell)
  fitcox <- function(x){
    f <- if(strat_cohort) Surv(OS_YEARS,OS_STATUS)~cell+pspline(AGE,df=3)+SEX+strata(cohort) else Surv(OS_YEARS,OS_STATUS)~cell+pspline(AGE,df=3)+SEX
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
  m_c <- coxph(Surv(OS_YEARS,OS_STATUS)~factor(cls)+pspline(AGE,df=3)+SEX, dd)
  m_d <- coxph(Surv(OS_YEARS,OS_STATUS)~dis+pspline(AGE,df=3)+SEX, dd)
  m_cd <- coxph(Surv(OS_YEARS,OS_STATUS)~factor(cls)+dis+pspline(AGE,df=3)+SEX, dd)
  m_i <- coxph(Surv(OS_YEARS,OS_STATUS)~factor(cls)*dis+pspline(AGE,df=3)+SEX, dd)
  m_0 <- coxph(Surv(OS_YEARS,OS_STATUS)~pspline(AGE,df=3)+SEX, dd)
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
prim <- run(d, "primary: MDS/CMML vs AML (MDS/AML 10-19% excluded); age+sex")
d2 <- copy(d); d2[dis=="MDSAML", dis:="MDS"]
s1 <- run(d2, "sens: <20% blasts incl. MDS/AML vs AML")
s2 <- run(d, "sens: cohort-stratified Cox", strat_cohort=TRUE)
s3 <- run(d[cohort=="Kewan"], "sens: Kewan only (single cohort)", minn=25)
s4 <- run(d2[TreatmentGroup=="Intensive"], "sens: intensively treated only (<20% incl MDS/AML)", minn=25)
allc <- rbindlist(list(prim$cells,s1$cells,s2$cells,s3$cells,s4$cells))
allp <- rbindlist(list(prim$part,s1$part,s2$part,s3$part,s4$part), fill=TRUE)
fwrite(allc, file.path(out,"MA1_pairwise_distances_logHR.csv")); fwrite(allp, file.path(out,"MA2_class_vs_disease_partition.csv"))
print(allp); print(allc[, .(analysis=substr(analysis,1,25),class,from,d_sameclass=round(d_sameclass,2),dmean=round(d_sameDisease_otherclass_mean,2),dmin=round(d_sameDisease_otherclass_min,2),frac=round(frac_otherclass_sameDis_closer,2),delta=round(delta,2),lo=round(delta_lo,2),hi=round(delta_hi,2))])

# RMST 5y + median per cell (unadjusted), primary
dd <- prim$dd
sf <- survfit(Surv(OS_YEARS,OS_STATUS)~cell, dd); tb <- summary(sf, rmean=5)$table
rm <- data.table(cell=sub("cell=","",rownames(tb)), n=tb[,"records"], events=tb[,"events"], median_OS=tb[,"median"], rmst5=tb[,"rmean"])
rm[, c("class","dis") := tstrsplit(cell," \\| ")]
rm[, age_median := dd[, median(AGE), by=cell][match(rm$cell, cell), V1]]
fwrite(rm, file.path(out,"MA3_cell_KM_RMST5.csv")); print(rm)

# Figures
dd[, cls := factor(cls, levels=names(pal)[names(pal) %in% prim$keep])]
km <- function(x) { f <- survfit(Surv(OS_YEARS,OS_STATUS)~cls+dis, x); s <- summary(f, times=seq(0,10,0.05), extend=TRUE)
  data.table(time=s$time, surv=s$surv, strata=as.character(s$strata))[, c("cls","dis"):=tstrsplit(sub("cls=","",strata), ", dis=")]}
k <- km(dd); k[, cls:=factor(cls, levels=levels(dd$cls))]
k[, dis_lab := ifelse(dis=="MDS","MDS/CMML","AML")]
th <- theme_classic(base_size=9, base_family="Arial") + theme(legend.position="bottom", strip.background=element_blank(), strip.text=element_text(face="bold"))
pA <- ggplot(k, aes(time, surv, colour=cls, linetype=dis_lab)) + geom_step(linewidth=.6) + facet_wrap(~dis_lab) +
  scale_colour_manual(values=pal, name=NULL) + scale_linetype_manual(values=c("MDS/CMML"="22","AML"="solid"), guide="none") +
  scale_x_continuous(limits=c(0,10), breaks=seq(0,10,2)) + labs(x="Years", y="Overall survival", title="A  Same diagnosis, different MARCS class") + th +
  guides(colour=guide_legend(nrow=1))
pB <- ggplot(k, aes(time, surv, colour=cls, linetype=dis_lab)) + geom_step(linewidth=.6) + facet_wrap(~cls, nrow=1) +
  scale_colour_manual(values=pal, guide="none") + scale_linetype_manual(values=c("MDS/CMML"="22","AML"="solid"), name=NULL) +
  scale_x_continuous(limits=c(0,10), breaks=c(0,5,10)) + labs(x="Years", y="Overall survival", title="B  Same MARCS class: MDS/CMML (dashed) vs AML (solid)") + th
b <- prim$b; D <- abs(outer(b,b,"-")); hc <- hclust(as.dist(D), "average")
ord <- hc$labels[hc$order]
Dm <- as.data.table(as.table(D)); setnames(Dm, c("a","b","dist"))
Dm[, a:=factor(a, levels=ord)][, b:=factor(b, levels=ord)]
pC <- ggplot(Dm, aes(a,b,fill=dist)) + geom_tile(colour="white") + geom_text(aes(label=sprintf("%.2f",dist)), size=2) +
  scale_fill_gradient(low="#0A9396", high="white", name="|log HR|\n(age, sex adj.)") + coord_fixed() +
  labs(x=NULL,y=NULL,title="C  Prognostic distance between class × diagnosis cells (average-linkage order)") +
  theme_minimal(base_size=8, base_family="Arial") + theme(axis.text.x=element_text(angle=45,hjust=1), panel.grid=element_blank())
cc <- prim$cells; cc[, class:=factor(class, levels=rev(levels(dd$cls)))]
cc[, from_lab := ifelse(from=="MDS","from MDS/CMML cell","from AML cell")]
pD <- ggplot(cc, aes(y=class)) +
  geom_segment(aes(x=d_sameDisease_otherclass_min, xend=d_sameDisease_otherclass_mean, yend=class), colour="grey70") +
  geom_point(aes(x=d_sameDisease_otherclass_mean), shape=21, fill="grey80", size=2) +
  geom_point(aes(x=d_sameDisease_otherclass_min), shape=124, size=3, colour="grey40") +
  geom_point(aes(x=d_sameclass, fill=class), shape=21, size=2.6) + scale_fill_manual(values=pal, guide="none") +
  facet_wrap(~from_lab) + labs(x="|log HR| (age, sex adjusted)", y=NULL,
   title="D  Distance to same-class other-diagnosis cell (colored) vs same-diagnosis other classes (gray: mean; bar: nearest)") + th
fig <- (pA | pC) / pB / pD + plot_layout(heights=c(1.1,.8,.9))
ggsave(file.path(out,"FigureSX_MDS_vs_AML_within_class.png"), fig, width=11, height=11, dpi=300, bg="white")
save(prim,s1,s2,s3,s4, file=file.path(out,"results.RData"))
