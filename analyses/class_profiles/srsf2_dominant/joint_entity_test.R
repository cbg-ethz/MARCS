# Run from the repository root, or set MARCS_ROOT to it.
ROOT <- Sys.getenv("MARCS_ROOT", normalizePath("."))
# Does the SRSF2-dominant class hold together better than its single mutations plus disease stage?
# Population: SRSF2-mutated patients (development cohort, then MD Anderson external cohort).
# Overall survival is NOT among the 50 clustering variables, so it is an endpoint independent of how the class was built.
# Marrow blasts ARE a clustering variable, which makes the stage-invariance tests below conservative.
suppressPackageStartupMessages({library(data.table); library(survival); library(glmnet); library(vegan)})
set.seed(20261215)
R   <- ROOT
OUT <- file.path(ROOT, "analyses/class_profiles/srsf2_dominant")
num <- function(x) suppressWarnings(as.numeric(x))
S <- "SRSF2-dominant"

genes <- c("ASXL1","BCOR","CBL","CUX1","DNMT3A","ETV6","EZH2","GATA2","IDH1","IDH2","JAK2","KIT","KRAS","MPL","NF1","NPM1",
           "PHF6","PTPN11","RAD21","RUNX1","SF3B1","SRSF2","STAG2","TET2","TP53","U2AF1","WT1","ZRSR2","CEBPA","FLT3","NRAS")
cyto  <- c("X.8","X.7","X.5")

## ---------- development cohort ----------
d <- fread(file.path(R,"data/curated/master_v3.csv"))
for (g in c(genes, cyto, "complex","X.17")) if (g %in% names(d)) d[, (g) := as.integer(num(get(g)) > 0)]
d[, `:=`(cls = class_display_v3, t = num(OS_YEARS)*12, e = as.integer(num(OS_STATUS)), age = num(AGE),
         sex = as.integer(SEX == "M"), bl = num(BM_BLASTS),
         aml = as.integer(grepl("^AML", WHO_2016_preferred)))]          # same stage definition as the external check
d[, inS := as.integer(cls == S)]
d[, `:=`(IDH = as.integer(IDH1 | IDH2), rule = as.integer(SRSF2 == 1 & (IDH1 | IDH2 | STAG2)))]
s <- d[SRSF2 == 1 & !is.na(t) & !is.na(e) & t > 0]
cat(sprintf("Development SRSF2-mutated with OS: n=%d, in class %d (%.0f%%)\n", nrow(s), sum(s$inS), 100*mean(s$inS)))

sink(file.path(OUT, "joint_entity_test_out.txt"), split = TRUE)
cat("==== 0. Who carries SRSF2 and where they go ====\n")
print(s[, .N, by = cls][order(-N)][, pct := round(100*N/sum(N),1)][])
cat("\nGenotype rule SRSF2 + (IDH1/2 or STAG2) vs class membership (SRSF2-mutated):\n"); print(table(rule = s$rule, class = s$inS))

## ---------- 1. SRSF2-IDH2 cooperation and STAG2 by stage ----------
cat("\n==== 1. Co-occurrence with SRSF2 (all patients, Fisher OR) ====\n")
for (g in c("IDH2","IDH1","STAG2","ASXL1","RUNX1","TET2")) { f <- fisher.test(table(d$SRSF2, d[[g]]))
  cat(sprintf("SRSF2-%-6s OR %.2f (%.2f-%.2f) p=%.1e\n", g, f$estimate, f$conf.int[1], f$conf.int[2], f$p.value)) }
cat("\nSTAG2 / IDH2 prevalence in SRSF2-mutated, by stage (MDS-CMML vs AML) and class:\n")
print(s[, .(n = .N, STAG2 = round(100*mean(STAG2),1), IDH2 = round(100*mean(IDH2),1), IDH1 = round(100*mean(IDH1),1),
            ASXL1 = round(100*mean(ASXL1),1), RUNX1 = round(100*mean(RUNX1),1)), by = .(inClass = inS, AML = aml)][order(inClass, AML)])

## ---------- 2. Stage invariance of genotype: PERMANOVA R2 and CV-AUC of stage from co-mutations ----------
# Features exclude SRSF2 (defining gene) and all clinical variables. A coherent MDS-AML entity should show little genotype difference by stage.
feat <- setdiff(c(genes, cyto, "complex"), "SRSF2")
stage_coherence <- function(x, label, B = 999) {
  x <- x[!is.na(aml)]; X <- as.matrix(x[, ..feat]); X <- X[, colSums(X) > 0, drop = FALSE]
  if (min(table(x$aml)) < 15) return(NULL)
  pm <- adonis2(dist(X, method = "binary") ~ aml, data = data.frame(aml = factor(x$aml)), permutations = B)
  # cross-validated AUC of predicting AML vs MDS from genotype (ridge-penalised logistic, 10-fold, repeated 5x)
  auc <- mean(replicate(5, { cv <- cv.glmnet(X, x$aml, family = "binomial", type.measure = "auc", nfolds = 10, alpha = 0)
                              max(cv$cvm) }))
  pr  <- colMeans(X[x$aml == 0, , drop = FALSE]); pa <- colMeans(X[x$aml == 1, , drop = FALSE]); k <- pmax(pr, pa) >= .05
  data.table(group = label, n = nrow(x), n_AML = sum(x$aml), R2_stage = round(pm$R2[1], 3), p_perm = pm$`Pr(>F)`[1],
             cvAUC_stage = round(auc, 3), r_profile = round(cor(pr[k], pa[k]), 3))
}
grp <- list("MARCS class (SRSF2-mut members)" = s[inS == 1],
            "SRSF2-mut, other classes"         = s[inS == 0],
            "All SRSF2-mut"                    = s,
            "Rule SRSF2+(IDH or STAG2)"        = s[rule == 1],
            "SRSF2+IDH1/2"                     = s[IDH == 1],
            "SRSF2+STAG2"                      = s[STAG2 == 1])
cat("\n==== 2. Stage invariance of the co-mutation profile (lower R2 / AUC closer to 0.5 = more stage-invariant) ====\n")
coh <- rbindlist(lapply(names(grp), function(k) stage_coherence(grp[[k]], k))); print(coh)
# size-matched null: random subsets of all SRSF2-mut with the class's size and AML fraction
nS <- sum(s$inS); fA <- mean(s[inS == 1]$aml, na.rm = TRUE)
null_auc <- replicate(50, { i1 <- sample(which(s$aml == 1), round(nS*fA)); i0 <- sample(which(s$aml == 0), nS - round(nS*fA))
  stage_coherence(s[c(i1, i0)], "null", B = 99)$cvAUC_stage })
cat(sprintf("Size/stage-matched random SRSF2-mut subsets: cvAUC median %.3f (IQR %.3f-%.3f); class %.3f\n",
            median(null_auc), quantile(null_auc,.25), quantile(null_auc,.75), coh[1]$cvAUC_stage))

## ---------- 3. Prognostic stage invariance: AML vs MDS-CMML hazard within each group ----------
stage_hr <- function(x, label) { m <- coxph(Surv(t, e) ~ aml + age + sex + strata(cohort), data = x)
  ci <- summary(m)$conf.int["aml", ]; data.table(group = label, n = nrow(x), HR_AML_vs_MDS = round(ci[1],2), lo = round(ci[3],2), hi = round(ci[4],2),
                                              p = signif(summary(m)$coefficients["aml", 5], 2)) }
cat("\n==== 3. OS hazard of AML vs MDS/CMML within group (age, sex, strata cohort) ====\n")
shr <- rbindlist(lapply(names(grp), function(k) stage_hr(grp[[k]], k))); print(shr)
m_int <- coxph(Surv(t, e) ~ aml * inS + age + sex + strata(cohort), data = s)
cat("Interaction stage x class among SRSF2-mut:\n"); print(round(summary(m_int)$coefficients, 3))

## ---------- 4. Does class add prognostic information beyond single mutations + stage? ----------
cat("\n==== 4. Nested Cox models among SRSF2-mutated (strata cohort) ====\n")
gm <- setdiff(c(genes, cyto, "complex"), "SRSF2"); gm <- gm[sapply(gm, function(g) sum(s[[g]], na.rm = TRUE) >= 10)]
s4 <- s[complete.cases(s[, c("t","e","age","sex","aml", gm), with = FALSE])]
fml <- function(rhs) as.formula(paste("Surv(t, e) ~", rhs, "+ strata(cohort)"))
base   <- paste(c("age","sex","aml", gm), collapse = " + ")
mods <- list(
  M1_genes_stage          = base,
  M2_genes_stage_x_IDH_STAG = paste(base, "+ aml:IDH + aml:STAG2 + IDH:STAG2"),
  M3_genes_stage_rule     = paste(base, "+ rule + aml:rule"),
  M4_genes_stage_class    = paste(base, "+ inS"),
  M5_genes_stage_class_x  = paste(base, "+ inS + aml:inS"),
  M0_class_stage_only     = "age + sex + aml + inS")
fits <- lapply(mods, function(r) coxph(fml(r), data = s4))
tab4 <- data.table(model = names(fits), df = sapply(fits, function(f) length(coef(f))), logLik = round(sapply(fits, function(f) f$loglik[2]), 1),
                   AIC = round(sapply(fits, AIC), 1), C = round(sapply(fits, function(f) f$concordance["concordance"]), 3))
print(tab4)
lrt <- function(a, b) { x <- anova(fits[[a]], fits[[b]]); cat(sprintf("LRT %s -> %s: chi2=%.2f df=%d p=%.2g\n", a, b, x$Chisq[2], x$Df[2], x$`Pr(>|Chi|)`[2])) }
lrt("M1_genes_stage","M4_genes_stage_class"); lrt("M1_genes_stage","M3_genes_stage_rule"); lrt("M1_genes_stage","M2_genes_stage_x_IDH_STAG")
cat("Class HR in M4:\n"); print(round(summary(fits$M4_genes_stage_class)$conf.int["inS", ], 2))

# cross-validated C (10-fold, cohort-stratified, 20 repeats)
cvC <- function(rhs, R = 20) { mean(replicate(R, { fold <- ave(seq_len(nrow(s4)), s4$cohort, FUN = function(i) sample(rep(1:10, length.out = length(i))))
  lp <- numeric(nrow(s4)); df4 <- as.data.frame(s4)
  for (k in 1:10) { dtr <- df4[fold != k, ]; dte <- df4[fold == k, ]; f <- coxph(fml(rhs), data = dtr); b <- coef(f); b[is.na(b)] <- 0
    lp[fold == k] <- model.matrix(as.formula(paste("~", rhs)), dte)[, names(b), drop = FALSE] %*% b }
  concordance(Surv(t, e) ~ lp + strata(cohort), data = cbind(s4, lp = lp), reverse = TRUE)$concordance })) }
cv <- data.table(model = names(mods), cvC = round(sapply(mods, cvC), 4)); print(cv)

## ---------- 5. External replication (MD Anderson, class projected from development model) ----------
cat("\n==== 5. MD Anderson external cohort ====\n")
x <- fread(file.path(R, "results/external_and_stability/external_within_spectrum_1153.csv"))
x[, `:=`(t = os_time, e = os_event, aml = as.integer(Dx == "AML"), inS = as.integer(class == S), age = AGE, sex = SEX, cohort = "MDA")]
x[, `:=`(IDH = as.integer(IDH1 | IDH2), rule = as.integer(SRSF2 == 1 & (IDH1 | IDH2 | STAG2)))]
xs <- x[SRSF2 == 1 & !is.na(t) & t > 0]
cat(sprintf("MDA SRSF2-mutated: n=%d, in class %d, AML %d\n", nrow(xs), sum(xs$inS), sum(xs$aml)))
print(table(class = xs$inS, AML = xs$aml))
for (k in list(list("class", xs[inS == 1]), list("other classes", xs[inS == 0]), list("all SRSF2", xs), list("rule", xs[rule == 1]))) {
  m <- coxph(Surv(t, e) ~ aml + age + sex, data = k[[2]]); ci <- summary(m)$conf.int["aml", ]
  cat(sprintf("Stage HR AML vs MDS within %-14s n=%3d HR %.2f (%.2f-%.2f)\n", k[[1]], nrow(k[[2]]), ci[1], ci[3], ci[4])) }
xs2 <- xs; xs2[, cohort := "MDA"]
gx <- intersect(gm, names(xs)); gx <- gx[sapply(gx, function(g) sum(xs[[g]], na.rm = TRUE) >= 8)]
bx <- paste(c("age","sex","aml", gx), collapse = " + ")
e1 <- coxph(as.formula(paste("Surv(t,e) ~", bx)), data = xs); e2 <- coxph(as.formula(paste("Surv(t,e) ~", bx, "+ inS")), data = xs)
e3 <- coxph(as.formula(paste("Surv(t,e) ~", bx, "+ rule")), data = xs)
a12 <- anova(e1, e2); a13 <- anova(e1, e3)
cat(sprintf("MDA: + class over genes+stage chi2=%.2f p=%.2g, class HR %.2f (%.2f-%.2f); + rule chi2=%.2f p=%.2g\n",
            a12$Chisq[2], a12$`Pr(>|Chi|)`[2], summary(e2)$conf.int["inS",1], summary(e2)$conf.int["inS",3], summary(e2)$conf.int["inS",4],
            a13$Chisq[2], a13$`Pr(>|Chi|)`[2]))
# transport the development M1 vs M4 linear predictors to MDA (only genes shared) -> external C
gsh <- intersect(gm, gx); r1 <- paste(c("aml", gsh), collapse = " + ")
f1 <- coxph(as.formula(paste("Surv(t,e) ~", r1, "+ age + strata(cohort)")), data = s4)
f4 <- coxph(as.formula(paste("Surv(t,e) ~", r1, "+ inS + age + strata(cohort)")), data = s4)
cat("Note: external age is binary, so transported C uses development coefficients with age dropped:\n")
for (f in list(f1, f4)) { b <- coef(f); b <- b[names(b) != "age"]; lp <- as.matrix(xs[, names(b), with = FALSE]) %*% b
  cat(sprintf("  external C %s: %.3f\n", ifelse("inS" %in% names(b), "genes+stage+class", "genes+stage      "),
              concordance(Surv(t, e) ~ lp, data = cbind(xs, lp = as.numeric(lp)), reverse = TRUE)$concordance)) }
sink()
fwrite(coh, file.path(OUT, "JE2_stage_invariance_genotype.csv")); fwrite(shr, file.path(OUT, "JE3_stage_HR_within_group.csv"))
fwrite(merge(tab4, cv, by = "model"), file.path(OUT, "JE4_nested_models.csv"))
