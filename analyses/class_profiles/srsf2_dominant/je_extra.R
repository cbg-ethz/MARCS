# Run from the repository root, or set MARCS_ROOT to it.
ROOT <- Sys.getenv("MARCS_ROOT", normalizePath("."))
suppressPackageStartupMessages({library(data.table); library(survival); library(glmnet); library(vegan)})
set.seed(1)
R <- ROOT; num <- function(x) suppressWarnings(as.numeric(x)); S <- "SRSF2-dominant"
d <- fread(file.path(R,"data/curated/master_v3.csv"))
d[, `:=`(t=num(OS_YEARS)*12, e=as.integer(num(OS_STATUS)), age=num(AGE), sex=as.integer(SEX=="M"), aml=as.integer(grepl("^AML",WHO_2016_preferred)), inS=as.integer(class_display_v3==S), bl=num(BM_BLASTS))]
for (g in c("SRSF2","IDH1","IDH2","STAG2")) d[, (g):=as.integer(num(get(g))>0)]
d[, rule := as.integer(SRSF2==1 & (IDH1|IDH2|STAG2))]
s <- d[SRSF2==1 & t>0 & !is.na(e)]
cat("SRSF2-mut: stage x cohort\n"); print(table(s$cohort, s$aml, s$inS, dnn=c("cohort","AML","inClass")))
cat("\nKewan only (only cohort with both stages in substance): stage HR within group, age+sex\n")
k <- s[cohort=="Kewan"]
for (nm in c("class","other","rule","all")) { x <- switch(nm, class=k[inS==1], other=k[inS==0], rule=k[rule==1], all=k)
  ci <- summary(coxph(Surv(t,e)~aml+age+sex, data=x))$conf.int["aml",]; cat(sprintf("%-6s n=%3d AML=%3d HR %.2f (%.2f-%.2f)\n", nm, nrow(x), sum(x$aml), ci[1],ci[3],ci[4])) }
cat("\nBlast-based stage (>=20 vs <20), all cohorts, strata(cohort), age+sex\n")
s[, hi := as.integer(bl>=20)]
for (nm in c("class","other","rule","all")) { x <- switch(nm, class=s[inS==1], other=s[inS==0], rule=s[rule==1], all=s)[!is.na(hi)]
  ci <- summary(coxph(Surv(t,e)~hi+age+sex+strata(cohort), data=x))$conf.int["hi",]; cat(sprintf("%-6s n=%3d hi=%3d HR %.2f (%.2f-%.2f)\n", nm, nrow(x), sum(x$hi), ci[1],ci[3],ci[4])) }
cat("\nBlasts continuous (per 10%), strata(cohort): interaction with class\n")
m <- coxph(Surv(t,e)~I(bl/10)*inS+age+sex+strata(cohort), data=s); print(round(summary(m)$coefficients,3))
# external genotype stage-invariance
x <- fread(file.path(R,"results/external_and_stability/external_within_spectrum_1153.csv")); x[, `:=`(aml=as.integer(Dx=="AML"), inS=as.integer(class==S), rule=as.integer(SRSF2==1&(IDH1|IDH2|STAG2)))]
feat <- setdiff(c("ASXL1","BCOR","CBL","CUX1","DNMT3A","ETV6","EZH2","GATA2","IDH1","IDH2","JAK2","KIT","KRAS","MPL","NF1","NPM1","PHF6","PTPN11","RAD21","RUNX1","SF3B1","STAG2","TET2","TP53","U2AF1","WT1","ZRSR2","CEBPA","FLT3","NRAS","X.5","X.7","X.8"), character())
xs <- x[SRSF2==1]
f <- function(z, lab){ X <- as.matrix(z[, ..feat]); X <- X[, colSums(X)>0]; pm <- adonis2(dist(X,"binary")~aml, data=data.frame(aml=factor(z$aml)), permutations=999)
  auc <- mean(replicate(10, max(cv.glmnet(X, z$aml, family="binomial", type.measure="auc", nfolds=5, alpha=0)$cvm)))
  cat(sprintf("MDA %-12s n=%3d AML=%3d R2=%.3f p=%.3f cvAUC=%.3f\n", lab, nrow(z), sum(z$aml), pm$R2[1], pm$`Pr(>F)`[1], auc)) }
f(xs[inS==1],"class"); f(xs[inS==0],"other"); f(xs,"all SRSF2"); f(xs[rule==1],"rule")
nul <- replicate(30, { i1 <- sample(which(xs$aml==1), sum(xs[inS==1]$aml)); i0 <- sample(which(xs$aml==0), sum(xs[inS==1]$aml==0)); z <- xs[c(i1,i0)]
  X <- as.matrix(z[, ..feat]); X <- X[, colSums(X)>0]; max(cv.glmnet(X, z$aml, family="binomial", type.measure="auc", nfolds=5, alpha=0)$cvm) })
cat(sprintf("MDA matched random subsets cvAUC median %.3f IQR %.3f-%.3f\n", median(nul), quantile(nul,.25), quantile(nul,.75)))
