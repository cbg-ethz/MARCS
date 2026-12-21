# Run from the repository root, or set MARCS_ROOT to it.
ROOT <- Sys.getenv("MARCS_ROOT", normalizePath("."))
suppressPackageStartupMessages({library(data.table);library(survival);library(Matrix)})
R <- ROOT
d <- fread(file.path(R,"data/curated/master_v3.csv"))
num <- function(x) suppressWarnings(as.numeric(x))
d[, cls := class_display_v3]; S <- "SRSF2-dominant"
genes <- c("ASXL1","BCOR","CBL","CUX1","DNMT3A","ETV6","EZH2","GATA2","GNAS","IDH1","IDH2","JAK2","KIT","KRAS","MPL","NF1","NPM1","NRAS","PHF6","PTPN11","RAD21","RUNX1","SF3B1","SRSF2","STAG2","TET2","TP53","U2AF1","WT1","ZRSR2","CEBPA","FLT3")
for (g in c(genes,"X.8","complex","X.7","X.17","X.5")) d[, (g) := as.integer(num(get(g))>0)]
d[, bl := num(BM_BLASTS)]
s <- d[cls==S]; cat("n", nrow(s), "\n")
cat("\n== blasts: median, IQR, % >=20, % 10-19, % <5\n"); print(c(median(s$bl,na.rm=T), quantile(s$bl,c(.25,.75),na.rm=T), mean(s$bl>=20,na.rm=T)*100, mean(s$bl>=10 & s$bl<20,na.rm=T)*100, mean(s$bl<5,na.rm=T)*100))
s[, icc := fcase(grepl("^Not assessable",ICC22),"NA", grepl("^MDS/AML",ICC22),"MDS/AML", grepl("^AML",ICC22),"AML", default="MDS-CMML-MDS/MPN")]
cat("\n== ICC22 groups\n"); print(round(100*prop.table(table(s$icc)),1)); print(head(sort(table(s$ICC22),dec=T),10))
cat("\n== WHO2016 top\n"); print(head(sort(table(s$WHO_2016_preferred),dec=T),10))
cat("\n== cohort\n"); print(table(s$cohort))
cat("\n== all SRSF2-mutated patients: n and class distribution\n"); x <- d[SRSF2==1]; cat(nrow(x),"\n"); print(round(100*sort(prop.table(table(x$cls)),dec=T),1))
cat("\n== SRSF2 class share of SRSF2-mut by blast side (<20 / >=20)\n"); print(x[!is.na(bl), .(n=.N, pct_in_class=round(100*mean(cls==S),1)), by=.(side=bl>=20)])
# profile by side within class
s[, side := fifelse(bl>=20,"AML-range","<20%")]
pf <- s[!is.na(bl), lapply(.SD, function(z) round(100*mean(z,na.rm=T),1)), by=side, .SDcols=c(genes,"X.8","complex","X.7")]
pf2 <- melt(pf, id.vars="side")[, dcast(.SD, variable~side)]; setnames(pf2, c("feat","lo","hi")); pf2 <- pf2[pmax(lo,hi)>=5][order(-(lo+hi))]
print(pf2); cat("Pearson r between sides (features >=5%):", round(cor(pf2$lo,pf2$hi),3), "\n")
# fisher for key progression genes by side
for (g in c("NRAS","KRAS","FLT3","PTPN11","CBL","RUNX1","ASXL1","STAG2","IDH2","IDH1","TET2","ETV6","WT1","NPM1","BCOR")) { t <- table(s$side, s[[g]]); if (ncol(t)==2) cat(g, "lo",round(100*t[1,2]/sum(t[1,]),1),"hi",round(100*t[2,2]/sum(t[2,]),1),"p",signif(fisher.test(t)$p.value,2),"\n") }
s[, ras := as.integer(NRAS|KRAS|PTPN11|CBL|NF1|FLT3)]; t <- table(s$side, s$ras); cat("RAS/FLT3 signalling", round(100*t[,2]/rowSums(t),1), "p", signif(fisher.test(t)$p.value,2),"\n")
# exclusivity
cat("\n== exclusivity in class: SF3B1, U2AF1, ZRSR2, EZH2, TP53, complex:", sapply(c("SF3B1","U2AF1","ZRSR2","EZH2","TP53","complex","X.8","X.7"), function(g) round(100*mean(s[[g]],na.rm=T),1)), "\n")
# network edge associations within class (ORs)
m <- readRDS(file.path(R,"data/source/marcs_9k.rds")); X <- m$data; cl <- m$clustermembership
Xs <- X[cl==9,]
pairs <- list(c("IDH2","RUNX1"),c("ETV6","RUNX1"),c("RUNX1","CBL"),c("ASXL1","STAG2"),c("IDH2","PTPN11"),c("ETV6","IDH2"),c("ASXL1","BM_BLASTS"),c("ETV6","BM_BLASTS"),c("WBC","BM_BLASTS"),c("TET2","PLT"),c("TET2","IDH2"),c("TET2","IDH1"),c("IDH2","IDH1"),c("NRAS","KRAS"),c("WBC","NRAS"),c("STAG2","BCOR"),c("ASXL1","DNMT3A"),c("STAG2","HB"),c("WBC","STAG2"))
cat("\n== within-class associations for network edges (OR; binary/tiers dichotomised at >0)\n")
for (p in pairs){ a <- as.integer(Xs[[p[1]]]>0); b <- as.integer(Xs[[p[2]]]>0); t <- table(a,b); if(all(dim(t)==2)){ f <- fisher.test(t); cat(sprintf("%-6s-%-10s OR %.2f (%.2f-%.2f) p=%.2g   P(b|a=1)=%.0f%% P(b|a=0)=%.0f%%\n", p[1],p[2], f$estimate, f$conf.int[1], f$conf.int[2], f$p.value, 100*t[2,2]/sum(t[2,]), 100*t[1,2]/sum(t[1,]))) } }
cat("\nBM_BLASTS coding levels in model data:\n"); print(table(Xs$BM_BLASTS)); print(table(Xs$WBC)); print(table(Xs$PLT))
# IWG-PM taxonomy groups
cat("\n== IWG-PM molecular groups of class members\n"); print(round(100*sort(prop.table(table(s[cohort=="Bernard"]$iwg_molgroup)),dec=T),1)[1:8]); cat("n IWG", nrow(s[cohort=="Bernard"]), "\n")
cat("\n== where do IWG-PM SRSF2-related groups go\n"); print(d[cohort=="Bernard" & grepl("SRSF2|IDH|STAG2|bi-TET2|TET2",iwg_molgroup), round(100*prop.table(table(cls)),1), by=iwg_molgroup])
# Tazi secondary
cat("\n== Tazi secondary flag in class AML\n"); print(table(s[cohort=="Tazi"]$tazi_secondary, useNA="ifany"))
# survival
f <- survfit(Surv(num(OS_YEARS)*12, num(OS_STATUS))~1, data=s); print(f)
s2 <- s[icc %in% c("MDS-CMML-MDS/MPN","MDS/AML","AML")]; print(survfit(Surv(num(OS_YEARS)*12, num(OS_STATUS))~icc, data=s2))
print(survdiff(Surv(num(OS_YEARS)*12, num(OS_STATUS))~icc, data=s2))
# compare SRSF2 class vs secondary-type AML and ASXL1 in ICC AML, age-adjusted
a <- d[grepl("^AML",ICC22) & cls %in% c(S,"spliceosome–chromatin myelodysplasia-related")]; a[, grp:=factor(cls)]
print(summary(coxph(Surv(num(OS_YEARS), num(OS_STATUS))~grp+num(AGE)+strata(cohort), data=a))$conf.int)
# MDS side vs IPSS-M
cat("\n== IPSS-M categories in class MDS (IWG)\n"); print(table(s$ipssm_cat))
