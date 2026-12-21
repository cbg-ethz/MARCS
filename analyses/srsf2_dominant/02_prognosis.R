# Prognostic relevance of SRSF2-dominant membership among SRSF2-mutated patients, and survival by diagnosis within the class.
ROOT <- Sys.getenv("MARCS_ROOT", normalizePath("."))
suppressPackageStartupMessages({library(data.table); library(survival); library(splines)})
OUT <- file.path(ROOT, "analyses/srsf2_dominant/results"); set.seed(20261216)
num <- function(x) suppressWarnings(as.numeric(x)); S <- "SRSF2-dominant"
g <- fread(file.path(OUT, "C0_patient_groups.csv"))
coh <- rbindlist(lapply(c("iwgpm","kewan","tazi"), function(f) fread(file.path(ROOT, "data/cohorts", paste0(f, ".csv")))), fill = TRUE)
m <- fread(file.path(ROOT, "data/curated/master_v3.csv"))[, .(ID, TG, eln2022_s6, IPSSM_score, iwg_molgroup)]
d <- merge(merge(coh, g[, .(ID, dx, inS)], by = "ID"), m, by = "ID")
for (x in c("SRSF2","STAG2","ASXL1","RUNX1","IDH1","IDH2","TET2","BCOR","NRAS","KRAS","FLT3","NPM1","TP53")) d[, (x) := as.integer(num(get(x)) > 0)]
d[, `:=`(t = num(os_years) * 12, e = as.integer(num(os_status)), age = age_years, male = as.integer(sex == "male"),
         ipssm = num(IPSSM_score), bl = num(bm_blasts_pct), hb = num(hb_g_dl), lplt = log1p(num(plt_10e9_l)), lwbc = log1p(num(wbc_10e9_l)))]
d[, rule := as.integer(SRSF2 == 1 & (STAG2 | ASXL1 | RUNX1 | IDH1 | IDH2))]
d <- d[!is.na(t) & t > 0 & !is.na(e)]

hrline <- function(fit, term, lab, n, extra = list()) { s <- summary(fit)$conf.int
  data.table(analysis = lab, n = n, events = fit$nevent, term = term, HR = s[term, 1], lo = s[term, 3], hi = s[term, 4],
             p = summary(fit)$coefficients[term, "Pr(>|z|)"]) }
lrt <- function(f0, f1) pchisq(2 * (f1$loglik[2] - f0$loglik[2]), df = length(coef(f1)) - length(coef(f0)), lower.tail = FALSE)
dC  <- function(x, f0, f1, B = 300) { cc <- function(dd) { a <- coxph(f0, dd); b <- coxph(f1, dd)
    unname(b$concordance["concordance"] - a$concordance["concordance"]) }
  est <- cc(x); bs <- replicate(B, cc(x[sample(.N, replace = TRUE)])); c(dC = est, lo = 2*est - quantile(bs, .975), hi = 2*est - quantile(bs, .025)) }
res <- list()

## P1. SRSF2-mutated MDS/CMML with IPSS-M (IWG-PM and Kewan): class membership beyond IPSS-M, age, sex
a <- d[SRSF2 == 1 & dx %in% c("MDS","CMML","MDS/AML","MDS/MPN") & !is.na(ipssm)]
f0 <- Surv(t, e) ~ ns(ipssm, 3) + ns(age, 3) + male + strata(cohort); f1 <- update(f0, . ~ . + inS)
m0 <- coxph(f0, a); m1 <- coxph(f1, a); k <- dC(a, f0, f1)
res$P1 <- cbind(hrline(m1, "inS", "MDS/CMML, SRSF2-mut: class vs other, + IPSS-M, age, sex", nrow(a)), LRT_p = lrt(m0, m1), dC = k[1], dC_lo = k[2], dC_hi = k[3])
# genotype rule instead of class, and class beyond the rule
m2 <- coxph(update(f0, . ~ . + rule), a); m3 <- coxph(update(f0, . ~ . + rule + inS), a)
res$P1b <- cbind(hrline(m2, "rule", "MDS/CMML, SRSF2-mut: SRSF2+(STAG2/ASXL1/RUNX1/IDH) rule, + IPSS-M", nrow(a)), LRT_p = lrt(m0, m2), dC = NA, dC_lo = NA, dC_hi = NA)
res$P1c <- cbind(hrline(m3, "inS", "MDS/CMML, SRSF2-mut: class beyond rule + IPSS-M", nrow(a)), LRT_p = lrt(m2, m3), dC = NA, dC_lo = NA, dC_hi = NA)
# class without IPSS-M (descriptive)
m4 <- coxph(Surv(t, e) ~ inS + ns(age, 3) + male + strata(cohort), a)
res$P1d <- cbind(hrline(m4, "inS", "MDS/CMML, SRSF2-mut: class vs other, age, sex only", nrow(a)), LRT_p = NA, dC = NA, dC_lo = NA, dC_hi = NA)

## P2. Transformation in IWG-PM SRSF2-mutated (cause-specific), beyond IPSS-M
w <- d[cohort == "IWG-PM" & SRSF2 == 1 & !is.na(ipssm)]
w[, `:=`(tt = num(aml_transformation_years) * 12, te = as.integer(num(aml_transformation_status)))]
w <- w[!is.na(tt) & tt > 0]
m5 <- coxph(Surv(tt, te) ~ inS + ns(ipssm, 3) + ns(age, 3) + male, w)
res$P2 <- cbind(hrline(m5, "inS", "IWG-PM SRSF2-mut: transformation (cs), class vs other, + IPSS-M", nrow(w)), LRT_p = NA, dC = NA, dC_lo = NA, dC_hi = NA)
# IWG-PM IDH-STAG2 group membership vs class
w[, idhstag2 := as.integer(iwg_molgroup == "IDH-STAG2")]
m6 <- coxph(Surv(t, e) ~ idhstag2 + ns(ipssm, 3) + ns(age, 3) + male, w); m7 <- update(m6, . ~ . + inS)
res$P2b <- cbind(hrline(m7, "inS", "IWG-PM SRSF2-mut: OS, class beyond IWG-PM IDH-STAG2 group + IPSS-M", nrow(w)), LRT_p = lrt(m6, m7), dC = NA, dC_lo = NA, dC_hi = NA)

## P3. SRSF2-mutated intensively treated AML (Tazi, ELN2022): class beyond ELN2022, age, sex, blasts, counts
b <- d[cohort == "Tazi" & SRSF2 == 1 & TG == "Intensive" & eln2022_s6 != ""]
b <- b[complete.cases(b[, .(bl, hb, lplt, lwbc)])]
f0 <- Surv(t, e) ~ eln2022_s6 + ns(age, 3) + male + bl + hb + lplt + lwbc; f1 <- update(f0, . ~ . + inS)
m0 <- coxph(f0, b); m1 <- coxph(f1, b); k <- dC(b, f0, f1)
res$P3 <- cbind(hrline(m1, "inS", "Intensive AML, SRSF2-mut: class vs other, + ELN2022, age, sex, blasts, counts", nrow(b)), LRT_p = lrt(m0, m1), dC = k[1], dC_lo = k[2], dC_hi = k[3])
cat("ELN2022 of SRSF2-mut intensive AML by class:\n"); print(table(b$eln2022_s6, b$inS))
cat("Other classes of SRSF2-mut intensive AML:\n"); print(table(d[cohort=="Tazi" & SRSF2==1 & inS==0]$marcs_class))

## P4. Within SRSF2-dominant: survival by diagnosis (descriptive), and AML vs MDS/CMML hazard
s <- d[inS == 1]
km <- survfit(Surv(t, e) ~ dx, s); sm <- summary(km)$table
p4 <- data.table(dx = sub("dx=", "", rownames(sm)), n = sm[, "records"], deaths = sm[, "events"], median_OS = sm[, "median"],
                 lo = sm[, "0.95LCL"], hi = sm[, "0.95UCL"])
s[, stage := fcase(dx == "AML", "AML", dx == "MDS/AML", "MDS/AML", default = "MDS/CMML")]
s[, stage := relevel(factor(stage), "MDS/CMML")]
m8 <- coxph(Surv(t, e) ~ stage + ns(age, 3) + male, s)
m9 <- coxph(Surv(t, e) ~ stage + ns(age, 3) + male, s[cohort == "Kewan"])
p4b <- rbind(cbind(set = "all cohorts", as.data.table(summary(m8)$conf.int[1:2, c(1,3,4)], keep.rownames = "term"), p = summary(m8)$coefficients[1:2, 5]),
             cbind(set = "Kewan only", as.data.table(summary(m9)$conf.int[grep("stage", rownames(summary(m9)$conf.int)), c(1,3,4), drop = FALSE], keep.rownames = "term"),
                   p = summary(m9)$coefficients[grep("stage", rownames(summary(m9)$coefficients)), 5]))
## P5. Within SRSF2-mutated MDS/CMML, CMML vs MDS: survival by class
p5 <- d[SRSF2 == 1 & dx %in% c("MDS","CMML"), {k <- survfit(Surv(t, e) ~ 1); .(n = .N, median_OS = summary(k)$table["median"])}, by = .(dx, cls = fifelse(inS == 1, S, fifelse(marcs_class == "TET2-dominant", "TET2-dominant", "other")))][order(dx, cls)]

out <- rbindlist(res, fill = TRUE); fwrite(out, file.path(OUT, "P1_P3_class_membership_within_SRSF2mut.csv"))
fwrite(p4, file.path(OUT, "P4_SRSF2dominant_OS_by_diagnosis.csv")); fwrite(p4b, file.path(OUT, "P4b_SRSF2dominant_stage_HR.csv"))
fwrite(p5, file.path(OUT, "P5_SRSF2mut_MDS_CMML_OS_by_class.csv"))
print(out, digits = 3); print(p4, digits = 3); print(p4b, digits = 3); print(p5, digits = 3)
