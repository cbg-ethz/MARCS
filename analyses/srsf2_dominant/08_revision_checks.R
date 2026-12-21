# Revision checks for v6: CMML survival within SRSF2-mutated disease, IDH2-TET2 association,
# co-mutation survival restricted to genuinely SRSF2-mutated members, blasts by IDH2 status,
# and the composition of the composite RAS-pathway variable. Run from the repository root.
ROOT <- Sys.getenv("MARCS_ROOT", normalizePath("."))
suppressPackageStartupMessages({library(data.table); library(survival)})
OUT <- file.path(ROOT, "analyses/srsf2_dominant/results")
num <- function(x) suppressWarnings(as.numeric(x)); S <- "SRSF2-dominant"
g   <- fread(file.path(OUT, "C0_patient_groups.csv"))
coh <- rbindlist(lapply(c("iwgpm","kewan","tazi"), function(f) fread(file.path(ROOT,"data/cohorts",paste0(f,".csv")))), fill = TRUE)
m   <- fread(file.path(ROOT,"data/curated/master_v3.csv"))[, .(ID, IPSSM_score)]
d   <- merge(merge(coh, g[, .(ID, dx, inS)], by="ID"), m, by="ID")
GEN <- c("SRSF2","STAG2","ASXL1","RUNX1","IDH1","IDH2","TET2","BCOR","NRAS","KRAS","PTPN11","CBL","NF1","ETV6","DNMT3A","NPM1","FLT3")
for (x in GEN) d[, (x) := as.integer(num(get(x)) > 0)]
d[, `:=`(RAS = as.integer(NRAS|KRAS|PTPN11|CBL|NF1), IDH = as.integer(IDH1|IDH2),
         t = num(os_years)*12, e = as.integer(num(os_status)), age = age_years,
         male = as.integer(sex=="male"), bl = num(bm_blasts_pct))]
sink(file.path(OUT, "08_revision_checks_out.txt")); on.exit(sink())

cat("## R1. Composition of the composite RAS-pathway variable, SRSF2-mutated members of the class\n")
sm <- d[marcs_class==S & SRSF2==1]
for (x in c("NRAS","KRAS","PTPN11","CBL","NF1")) cat(sprintf("  %-7s %5.1f%%  (n=%d)\n", x, 100*mean(sm[[x]]), sum(sm[[x]])))
cat(sprintf("  RAS pathway (union of the five) %.1f%% (n=%d) of %d\n\n", 100*mean(sm$RAS), sum(sm$RAS), nrow(sm)))

cat("## R2. Overall survival of SRSF2-mutated CMML, by class\n")
cm <- d[SRSF2==1 & dx=="CMML" & !is.na(t) & t>0 & !is.na(e)]
cm[, grp := fifelse(marcs_class==S, "SRSF2-dominant", fifelse(marcs_class=="TET2-dominant","TET2-dominant","other"))]
print(cm[, .(n=.N, events=sum(e)), by=grp])
km <- survfit(Surv(t,e) ~ grp, cm); print(km)
two <- cm[grp %in% c("SRSF2-dominant","TET2-dominant")]
two[, sd := as.integer(grp=="SRSF2-dominant")]
cat("\n  log-rank P =", signif(survdiff(Surv(t,e)~sd, two)$pvalue, 3), "\n")
cx <- coxph(Surv(t,e) ~ sd, two); s <- summary(cx)$conf.int
cat(sprintf("  unadjusted HR (SRSF2-dominant vs TET2-dominant) %.2f (%.2f-%.2f), P=%.3f, events %d/%d\n",
            s[1,1], s[1,3], s[1,4], summary(cx)$coefficients[1,"Pr(>|z|)"], sum(two$e), nrow(two)))
cxa <- coxph(Surv(t,e) ~ sd + age + male, two); sa <- summary(cxa)$conf.int
cat(sprintf("  age/sex-adjusted HR %.2f (%.2f-%.2f), P=%.3f\n\n", sa[1,1], sa[1,3], sa[1,4], summary(cxa)$coefficients[1,"Pr(>|z|)"]))

cat("## R3. IDH2 and TET2: co-occurrence\n")
tab <- function(x, lab) { tt <- table(factor(x$TET2,0:1), factor(x$IDH2,0:1)); f <- fisher.test(tt)
  cat(" ", lab, " n=", nrow(x), "\n", sep=""); print(tt)
  cat(sprintf("   OR %.3f (%.3f-%.3f), Fisher P = %.3g\n", f$estimate, f$conf.int[1], f$conf.int[2], f$p.value)) }
tab(d[marcs_class==S & SRSF2==1], "SRSF2-mutated members of the class")
tab(d[SRSF2==1], "all SRSF2-mutated patients")
for (ch in unique(d$cohort)) tab(d[marcs_class==S & SRSF2==1 & cohort==ch], paste("class,", ch))

cat("\n## R4. Marrow blasts by IDH2 status, SRSF2-mutated members of the class\n")
q <- sm[!is.na(bl), .(n=.N, median=median(bl), q1=quantile(bl,.25), q3=quantile(bl,.75)), by=.(IDH2)][order(IDH2)]
print(q); cat("  Wilcoxon P =", signif(wilcox.test(bl ~ IDH2, sm)$p.value, 3), "\n")

cat("\n## R5. Co-mutation survival restricted to the SRSF2-mutated members (compare with Table S24A, n=468)\n")
sv <- d[marcs_class==S & !is.na(t) & t>0 & !is.na(e)]
sv[, stage := fifelse(dx %in% c("AML","MDS/AML"), "blast-defined", "MDS/CMML")]
fitg <- function(x, gene) { if (sum(x[[gene]]) < 10) return(NULL)
  f <- coxph(as.formula(sprintf("Surv(t,e) ~ %s + age + male + stage + strata(cohort)", gene)), x)
  s <- summary(f)$conf.int
  data.table(gene=gene, n=nrow(x), carriers=sum(x[[gene]]), events=f$nevent, HR=s[1,1], lo=s[1,3], hi=s[1,4],
             p=summary(f)$coefficients[1,"Pr(>|z|)"]) }
G <- c("STAG2","ETV6","RAS","NRAS","KRAS","ASXL1","RUNX1","IDH2","IDH1","BCOR","TET2","DNMT3A")
for (lab in c("all members","SRSF2-mutated members")) {
  x <- if (lab=="all members") sv else sv[SRSF2==1]
  r <- rbindlist(lapply(G, function(gg) fitg(x, gg)))
  r[, q := p.adjust(p, "BH")]
  cat("\n ", lab, "\n"); print(r[order(p)], digits=3)
  fwrite(r, file.path(OUT, sprintf("R5_comutation_OS_%s.csv", gsub("[^a-z]", "_", lab))))
}
sink(); cat("done\n")
