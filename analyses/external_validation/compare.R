# Run from the repository root, or set MARCS_ROOT to it.
ROOT <- Sys.getenv("MARCS_ROOT", normalizePath("."))
suppressPackageStartupMessages({library(data.table);library(survival)})
map <- c("TP53-complex"="TP53-complex","SRSF2-dominant"="SRSF2-dominant","spliceosome–chromatin myelodysplasia-related"="secondary-type AML",
 "U2AF1/ASXL1 dysplastic"="ASXL1-dysplastic","NPM1-mutant AML"="NPM1-mutant AML","oligomutated MDS/AML"="oligomutated",
 "fusion-enriched AML"="fusion-enriched AML","TET2-dominant low-blast"="TET2-dominant","SF3B1-dominant low-blast MDS"="SF3B1-dominant")
dv <- fread(file.path(ROOT, "data/curated/master_v3.csv"),select=c("class_display_v3","WHO_2016_preferred","OS_YEARS","OS_STATUS","AGE","cohort"))
dv <- dv[, .(cls=map[class_display_v3], dx=fcase(grepl("^AML",WHO_2016_preferred),"AML", grepl("CMML",WHO_2016_preferred),"CMML", default="MDS"),
  t=as.numeric(OS_YEARS)*12, e=as.integer(OS_STATUS), age=as.numeric(AGE), src="Development")]
ex <- fread(file.path(ROOT, "results/external_and_stability/external_within_spectrum_1153.csv"))
ex <- ex[, .(cls=map[class], dx=Dx, t=os_time, e=os_event, age=NA_real_, src="MD Anderson")]
a <- rbind(dv,ex)[!is.na(t) & !is.na(e) & !is.na(cls)]; a[, cls := factor(cls, levels=unname(map))]; a[, src := factor(src, c("Development","MD Anderson"))]
summ <- function(x){ f <- survfit(Surv(t,e)~1, data=x); s <- summary(f, times=24, extend=TRUE)
  list(n=nrow(x), deaths=sum(x$e), median=unname(summary(f)$table["median"]), os2y=round(100*s$surv,1), os2y_lo=round(100*s$lower,1), os2y_hi=round(100*s$upper,1)) }
hr <- function(x){ if (length(unique(x$src))<2 || min(table(x$src))<10) return(list(HR=NA,lo=NA,hi=NA,p=NA))
  m <- if (length(unique(x$dx))>1) coxph(Surv(t,e)~src+strata(dx), data=x) else coxph(Surv(t,e)~src, data=x); s <- summary(m)$conf.int
  list(HR=round(s[1,1],2), lo=round(s[1,3],2), hi=round(s[1,4],2), p=signif(summary(m)$coefficients[1,5],2)) }
res <- rbindlist(lapply(levels(a$cls), function(k){ x <- a[cls==k]
  d1 <- summ(x[src=="Development"]); d2 <- summ(x[src=="MD Anderson"]); h <- hr(x)
  data.table(class=k, n_dev=d1$n, med_dev=round(d1$median,1), os2_dev=sprintf("%.0f (%.0f-%.0f)",d1$os2y,d1$os2y_lo,d1$os2y_hi),
   n_ext=d2$n, med_ext=round(d2$median,1), os2_ext=sprintf("%.0f (%.0f-%.0f)",d2$os2y,d2$os2y_lo,d2$os2y_hi), HR_ext_vs_dev=h$HR, HR_lo=h$lo, HR_hi=h$hi, p=h$p)}))
print(res, width=200)
fwrite(res, file.path(ROOT, "analyses/external_validation/external_vs_development_by_class.csv"))
# by class x diagnosis (cells with >=20 in both)
cells <- a[, .N, by=.(cls,dx,src)][, if (all(N>=20) && .N==2) .SD, by=.(cls,dx)]
res2 <- rbindlist(lapply(split(unique(cells[,.(cls,dx)]), seq_len(nrow(unique(cells[,.(cls,dx)])))), function(r){ x <- a[cls==r$cls & dx==r$dx]
  d1 <- summ(x[src=="Development"]); d2 <- summ(x[src=="MD Anderson"]); h <- hr(x)
  data.table(class=r$cls, dx=r$dx, n_dev=d1$n, med_dev=round(d1$median,1), os2_dev=d1$os2y, n_ext=d2$n, med_ext=round(d2$median,1), os2_ext=d2$os2y, HR=h$HR, lo=h$lo, hi=h$hi, p=h$p)}))
print(res2[order(dx,class)], width=200); fwrite(res2, file.path(ROOT, "analyses/external_validation/external_vs_development_by_class_dx.csv"))
# class ranking concordance
cat("\nSpearman of 2-y OS across classes:", round(cor(as.numeric(sub(" .*","",res$os2_dev)),as.numeric(sub(" .*","",res$os2_ext)),method="spearman"),2),"\n")
# interaction test: does class effect differ by cohort? (stratified by dx)
m0 <- coxph(Surv(t,e)~cls+src+strata(dx), data=a); m1 <- coxph(Surv(t,e)~cls*src+strata(dx), data=a)
print(anova(m0,m1))
# age by cohort in dev for context
print(a[src=="Development", .(median_age=median(age,na.rm=T)), by=cls])
# sensitivity: hazard ratios adjusted for age (natural spline, 3 df) and sex. Continuous age of the MD Anderson patients
# comes from the source validation data (the projection file holds only the dichotomised model input); sex is the
# binary model input (1 = male) in both cohorts. Treatment was not recorded externally.
suppressPackageStartupMessages(library(splines))
sx <- fread(file.path(ROOT, "data/curated/master_v3.csv"), select=c("class_display_v3","WHO_2016_preferred","OS_YEARS","OS_STATUS","AGE","SEX"))
sx <- sx[, .(cls=map[class_display_v3], dx=fcase(grepl("^AML",WHO_2016_preferred),"AML", grepl("CMML",WHO_2016_preferred),"CMML", default="MDS"),
  t=as.numeric(OS_YEARS)*12, e=as.integer(OS_STATUS), age=as.numeric(AGE), male=as.integer(SEX=="M"), src="Development")]
av <- readRDS(file.path(ROOT, "data/source/validation/aml_data.rds"))
ex2 <- fread(file.path(ROOT, "results/external_and_stability/external_within_spectrum_1153.csv"))
ex2 <- ex2[, .(cls=map[class], dx=Dx, t=os_time, e=os_event, age=as.numeric(av$age[match(UPI, av$UPI)]), male=as.integer(SEX), src="MD Anderson")]
stopifnot(!anyNA(ex2$age), !anyNA(sx$age))
b <- rbind(sx,ex2)[!is.na(t) & !is.na(e) & !is.na(cls)]; b[, cls := factor(cls, levels=unname(map))]; b[, src := factor(src, c("Development","MD Anderson"))]
res3 <- rbindlist(lapply(levels(b$cls), function(k){ x <- b[cls==k]
  f <- if (length(unique(x$dx))>1) Surv(t,e)~src+ns(age,3)+male+strata(dx) else Surv(t,e)~src+ns(age,3)+male
  s <- summary(coxph(f, data=x))
  data.table(class=k, n_dev=sum(x$src=="Development"), n_ext=sum(x$src=="MD Anderson"),
    median_age_dev=median(x[src=="Development"]$age), median_age_ext=median(x[src=="MD Anderson"]$age),
    HR_adj=round(s$conf.int[1,1],2), lo=round(s$conf.int[1,3],2), hi=round(s$conf.int[1,4],2), p=signif(s$coefficients[1,5],2))}))
print(res3, width=200)
fwrite(res3, file.path(ROOT, "analyses/external_validation/external_vs_development_by_class_age_sex_adjusted.csv"))
