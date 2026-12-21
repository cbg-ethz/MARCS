# Sub-characterisation within SRSF2-mutated disease: which co-mutations carry prognostic weight, which mark
# MDS, CMML or AML presentation, and whether co-mutations group into recurrent patterns. Run from the repository root.
ROOT <- Sys.getenv("MARCS_ROOT", normalizePath("."))
suppressPackageStartupMessages({library(data.table); library(survival); library(splines)})
OUT <- file.path(ROOT, "analyses/srsf2_dominant/results"); set.seed(20261216)
num <- function(x) suppressWarnings(as.numeric(x)); S <- "SRSF2-dominant"

g   <- fread(file.path(OUT, "C0_patient_groups.csv"))
coh <- rbindlist(lapply(c("iwgpm", "kewan", "tazi"), function(f) fread(file.path(ROOT, "data/cohorts", paste0(f, ".csv")))), fill = TRUE)
m   <- fread(file.path(ROOT, "data/curated/master_v3.csv"))[, .(ID, TG, eln2022_s6, IPSSM_score, mono_abs)]
d   <- merge(merge(coh, g[, .(ID, dx, inS)], by = "ID"), m, by = "ID")

genes <- c("ASXL1","BCOR","CBL","CEBPA","CUX1","DNMT3A","ETV6","EZH2","FLT3","GATA2","GNAS","IDH1","IDH2","JAK2","KIT",
           "KRAS","MPL","NF1","NPM1","NRAS","PHF6","PTPN11","RAD21","RUNX1","SF3B1","SRSF2","STAG2","TET2","TP53","U2AF1","WT1","ZRSR2")
cyto  <- grep("^cyto_", names(d), value = TRUE)
for (x in c(genes, cyto)) d[, (x) := as.integer(num(get(x)) > 0)]
d[, `:=`(RAS = as.integer(NRAS | KRAS | PTPN11 | CBL | NF1), IDH = as.integer(IDH1 | IDH2))]
d[, `:=`(t = num(os_years) * 12, e = as.integer(num(os_status)), age = age_years, male = as.integer(sex == "male"),
         bl = num(bm_blasts_pct), ipssm = num(IPSSM_score))]
d[, stage := factor(fcase(dx == "AML", "AML", dx == "MDS/AML", "MDS/AML", default = "MDS/CMML"), c("MDS/CMML", "MDS/AML", "AML"))]

# Populations: the class itself, and all SRSF2-mutated patients for robustness.
sd <- d[inS == 1 & !is.na(t) & t > 0 & !is.na(e)]
sm <- d[SRSF2 == 1 & !is.na(t) & t > 0 & !is.na(e)]
cat("SRSF2-dominant with follow-up:", nrow(sd), " all SRSF2-mutated:", nrow(sm), "\n")

# Candidate co-mutations: carried by at least 5% of class members (SRSF2 itself excluded, it defines the class).
cand <- setdiff(c(genes, cyto, "RAS", "IDH"), c("SRSF2", "IDH1", "IDH2", "NRAS", "KRAS", "PTPN11", "CBL", "NF1"))
cand <- c(cand, "IDH2", "IDH1", "NRAS", "KRAS")
cand <- cand[sapply(cand, function(x) mean(sd[[x]]) >= 0.05)]
cat("candidate co-mutations:", paste(cand, collapse = ", "), "\n")

## S1. Overall survival: each co-mutation within SRSF2-dominant disease, adjusted for age, sex, disease stage and cohort
fit1 <- function(dat, x, lab) {
  f <- as.formula(sprintf("Surv(t, e) ~ %s + ns(age, 3) + male + stage + strata(cohort)", x))
  if (uniqueN(dat$stage) < 2) f <- as.formula(sprintf("Surv(t, e) ~ %s + ns(age, 3) + male + strata(cohort)", x))
  fit <- coxph(f, dat); s <- summary(fit)$conf.int
  data.table(population = lab, feature = x, n = nrow(dat), carriers = sum(dat[[x]]), events = fit$nevent,
             HR = s[x, 1], lo = s[x, 3], hi = s[x, 4], p = summary(fit)$coefficients[x, "Pr(>|z|)"])
}
s1 <- rbindlist(c(lapply(cand, function(x) fit1(sd, x, "SRSF2-dominant")),
                  lapply(cand, function(x) fit1(sm, x, "all SRSF2-mutated"))))
s1[, q := p.adjust(p, "BH"), by = population]
s1 <- s1[order(population, p)]
fwrite(s1, file.path(OUT, "S1_comutation_OS_within_SRSF2.csv"))
cat("\nS1. Overall survival by co-mutation (adjusted for age, sex, stage; cohort strata):\n"); print(s1, digits = 3)

## S1b. Multivariable model within the class: co-mutations with q < 0.10 in either population, mutually adjusted
keep <- unique(s1[q < 0.10]$feature)
if (length(keep)) {
  f <- as.formula(sprintf("Surv(t, e) ~ %s + ns(age, 3) + male + stage + strata(cohort)", paste(keep, collapse = " + ")))
  mv <- coxph(f, sd); s <- summary(mv)$conf.int
  s1b <- data.table(feature = keep, HR = s[keep, 1], lo = s[keep, 3], hi = s[keep, 4],
                    p = summary(mv)$coefficients[keep, "Pr(>|z|)"])
  fwrite(s1b, file.path(OUT, "S1b_comutation_OS_multivariable.csv"))
  cat("\nS1b. Mutually adjusted within SRSF2-dominant disease:\n"); print(s1b, digits = 3)
}

## S2. Which co-mutations mark the presentation. Diagnosis is almost perfectly confounded with cohort within the
## class (AML: 190 Tazi and 16 Kewan; MDS: 103 IWG-PM and 82 Kewan; CMML and MDS/AML: IWG-PM only), so each
## contrast is made within one cohort, where gene panel and coding are the same.
lg <- function(dat, x, y, lab) {
  if (sum(dat[[x]] & dat[[y]]) < 3 || sum(dat[[x]] & !dat[[y]]) < 3) return(NULL)
  fit <- glm(as.formula(sprintf("%s ~ %s + age + male", y, x)), binomial, dat); co <- summary(fit)$coefficients
  data.table(contrast = lab, feature = x, n = nrow(dat), carriers = sum(dat[[x]]), OR = exp(co[x, 1]),
             lo = exp(co[x, 1] - 1.96 * co[x, 2]), hi = exp(co[x, 1] + 1.96 * co[x, 2]), p = co[x, 4])
}
cm <- copy(sd[cohort == "IWG-PM" & dx %in% c("MDS", "CMML")])[, y := as.integer(dx == "CMML")]
pr <- copy(sd[cohort == "IWG-PM" & dx %in% c("MDS", "MDS/AML")])[, y := as.integer(dx == "MDS/AML")]
am <- copy(sd[cohort == "Kewan" & dx %in% c("MDS", "AML")])[, y := as.integer(dx == "AML")]
cma <- copy(sm[cohort == "IWG-PM" & dx %in% c("MDS", "CMML")])[, y := as.integer(dx == "CMML")]
s2 <- rbindlist(c(lapply(cand, function(x) lg(cma, x, "y", "CMML vs MDS, all SRSF2-mutated (IWG-PM)")),
                  lapply(cand, function(x) lg(cm, x, "y", "CMML vs MDS (IWG-PM)")),
                  lapply(cand, function(x) lg(pr, x, "y", "MDS/AML vs MDS (IWG-PM)")),
                  lapply(cand, function(x) lg(am, x, "y", "AML vs MDS (Kewan)"))))
s2[, q := p.adjust(p, "BH"), by = contrast]
s2 <- s2[order(contrast, p)]
fwrite(s2, file.path(OUT, "S2_comutation_by_diagnosis_adjusted.csv"))
cat("\nS2. Co-mutation and presentation, within cohort (adjusted for age and sex):\n"); print(s2, digits = 3)

## S3. Recurrent co-mutation patterns within the class: pairwise co-occurrence and a hierarchical grouping
mat <- as.matrix(sd[, ..cand])
co <- rbindlist(lapply(seq_along(cand), function(i) rbindlist(lapply(seq_along(cand), function(j) {
  if (j <= i) return(NULL)
  tb <- table(factor(mat[, i], 0:1), factor(mat[, j], 0:1)); ft <- fisher.test(tb)
  data.table(a = cand[i], b = cand[j], both = tb[2, 2], OR = unname(ft$estimate), p = ft$p.value)
}))))
co[, q := p.adjust(p, "BH")]
fwrite(co[order(p)], file.path(OUT, "S3_comutation_cooccurrence.csv"))
cat("\nS3. Strongest co-occurrences / exclusivities within SRSF2-dominant disease (q < 0.10):\n")
print(co[q < 0.10][order(-OR)], digits = 3)

## S4. Candidate subgroups defined by the three leading axes (RAS/monocytic, IDH2, blast-stage lesions)
sd[, subgroup := fcase(
  TP53 == 1 | cyto_complex == 1, "TP53/complex (rare)",
  RAS == 1, "RAS-pathway",
  IDH2 == 1 | IDH1 == 1, "IDH-mutated",
  STAG2 == 1 | BCOR == 1 | RUNX1 == 1 | ASXL1 == 1, "chromatin/cohesin",
  default = "other")]
sd[, subgroup := factor(subgroup, c("chromatin/cohesin", "IDH-mutated", "RAS-pathway", "TP53/complex (rare)", "other"))]
s4 <- sd[, .(n = .N, MDS = round(100 * mean(dx == "MDS"), 1), CMML = round(100 * mean(dx == "CMML"), 1),
             MDS_AML = round(100 * mean(dx == "MDS/AML"), 1), AML = round(100 * mean(dx == "AML"), 1),
             blasts = median(bl, na.rm = TRUE), monocytes = round(median(num(mono_abs), na.rm = TRUE), 2),
             deaths = sum(e), median_OS = round(unname(summary(survfit(Surv(t, e) ~ 1, .SD))$table["median"]), 1)), by = subgroup][order(subgroup)]
fs4 <- coxph(Surv(t, e) ~ subgroup + ns(age, 3) + male + stage + strata(cohort), sd)
cs <- summary(fs4)$conf.int; rn <- grep("^subgroup", rownames(cs), value = TRUE)
s4hr <- data.table(term = sub("^subgroup", "", rn), HR = cs[rn, 1], lo = cs[rn, 3], hi = cs[rn, 4],
                   p = summary(fs4)$coefficients[rn, "Pr(>|z|)"])
fwrite(s4, file.path(OUT, "S4_subgroups_within_class.csv")); fwrite(s4hr, file.path(OUT, "S4b_subgroup_OS_HR.csv"))
cat("\nS4. Candidate subgroups within SRSF2-dominant disease:\n"); print(s4, digits = 3)
cat("\nS4b. Overall survival versus the chromatin/cohesin subgroup (age, sex, stage; cohort strata):\n"); print(s4hr, digits = 3)

## S5. AML transformation within the class (IWG-PM, the only cohort with recorded transformation)
w <- sd[cohort == "IWG-PM" & !is.na(num(aml_transformation_years))]
w[, `:=`(tt = num(aml_transformation_years) * 12, te = as.integer(num(aml_transformation_status)))]
w <- w[!is.na(tt) & tt > 0]
tf <- rbindlist(lapply(cand[sapply(cand, function(x) sum(w[[x]]) >= 10)], function(x) {
  fit <- coxph(as.formula(sprintf("Surv(tt, te) ~ %s + ns(age, 3) + male", x)), w); s <- summary(fit)$conf.int
  data.table(feature = x, n = nrow(w), carriers = sum(w[[x]]), transformations = fit$nevent,
             HR = s[x, 1], lo = s[x, 3], hi = s[x, 4], p = summary(fit)$coefficients[x, "Pr(>|z|)"])
}))
tf[, q := p.adjust(p, "BH")]
fwrite(tf[order(p)], file.path(OUT, "S5_comutation_transformation_IWGPM.csv"))
cat("\nS5. Cause-specific transformation within the class (IWG-PM):\n"); print(tf[order(p)], digits = 3)
