# Run from the repository root, or set MARCS_ROOT to it.
ROOT <- Sys.getenv("MARCS_ROOT", normalizePath("."))
suppressPackageStartupMessages({library(data.table);library(survival)})
R <- ROOT
d <- fread(file.path(R,"data/curated/master_v3.csv")); num <- function(x) suppressWarnings(as.numeric(x))
d[, cls := class_display_v3]; S <- "SRSF2-dominant"
d[, icc := fcase(grepl("^Not assessable",ICC22),"NA", grepl("^MDS/AML",ICC22),"MDS/AML", grepl("^AML",ICC22),"AML", default="MDS")]
b <- d[cohort=="Bernard"]
tb <- b[, .N, by=.(iwg_molgroup, cls)][, pct := round(100*N/sum(N),1), by=iwg_molgroup]
print(tb[iwg_molgroup %in% c("IDH-STAG2","SRSF2","bi-TET2") ][order(iwg_molgroup,-N)])
s <- d[cls==S]
f <- survfit(Surv(num(OS_YEARS)*12, num(OS_STATUS))~icc, data=s[icc!="NA"]); print(f)
print(survfit(Surv(num(OS_YEARS)*12, num(OS_STATUS))~1, data=s))
a <- d[icc=="AML" & cls %in% c(S,"spliceosome–chromatin myelodysplasia-related","TP53-complex")]; a[, grp := relevel(factor(cls), ref="spliceosome–chromatin myelodysplasia-related")]
print(summary(coxph(Surv(num(OS_YEARS), num(OS_STATUS))~grp+num(AGE)+strata(cohort), data=a))$conf.int)
m <- d[icc=="MDS" & cls %in% c(S,"U2AF1/ASXL1 dysplastic","SF3B1-dominant low-blast MDS","TET2-dominant low-blast")]; m[, grp := relevel(factor(cls), ref="U2AF1/ASXL1 dysplastic")]
print(summary(coxph(Surv(num(OS_YEARS), num(OS_STATUS))~grp+num(AGE)+strata(cohort), data=m))$conf.int)
cat("\nICC AML-MR gene: share by class\n"); print(d[ICC22=="AML with myelodysplasia-related gene mutations", round(100*prop.table(table(cls)),1)])
cat("\nIPSS-M cats of class MDS\n"); print(table(s$ipssm_cat))
cat("\nage median\n"); print(median(num(s$AGE),na.rm=T)); print(d[, .(age=median(num(AGE),na.rm=T)), by=cls])
cat("\nblood counts medians\n"); print(s[, .(WBC=median(num(WBC),na.rm=T), PLT=median(num(PLT),na.rm=T))])
