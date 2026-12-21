# Paths resolved relative to MARCS_ROOT (repository root).
MARCS_ROOT <- Sys.getenv("MARCS_ROOT", unset = "")
if (!nzchar(MARCS_ROOT)) {
  wd <- normalizePath(getwd(), mustWork=TRUE)
  while (!file.exists(file.path(wd,"MARCS_REPOSITORY")) && dirname(wd)!=wd) wd <- dirname(wd)
  if (!file.exists(file.path(wd,"MARCS_REPOSITORY"))) stop("Run from code_github or set MARCS_ROOT")
  MARCS_ROOT <- wd
}
MARCS_ROOT <- normalizePath(MARCS_ROOT, mustWork=TRUE)
#!/usr/bin/env Rscript
# C5_tp53.R — board [TO RUN] b and the TP53 allelic-state analyses with the new labels
#   (1) Among TP53-mutated patients (n = 610): does class membership (inside TP53-complex) carry OS information beyond
#       complex karyotype, -5/5q, -7/7q, -17/17p, age, blasts and cohort (+ multi-hit in IWG-PM)?
#   (2) IWG-PM TP53-mutated (n = 272): multi-hit ~ CK + -17 + n lesions + inside (logistic; OR, LRT, AUC change)
#   (3) Allelic state inside vs outside, by new ICC TP53 entity and WHO MDS-biTP53
#   (4) ICC TP53 inside/outside HR: restricted to margin >= 0.10; multiple imputation of class from the posterior (50 draws)
source(file.path(MARCS_ROOT, "pipeline/class_analyses/C0v3_setup_labels.R"))
S <- "D1_rerun_v3:v3_C5_tp53.R"
m <- master
auc <- function(y, p) { r <- rank(p); n1 <- sum(y == 1); n0 <- sum(y == 0); (sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0) }
lrt <- function(f0, f1) { ch <- 2 * (f1$loglik[2] - f0$loglik[2]); dfd <- length(coef(f1)) - length(coef(f0)); c(chisq = ch, df = dfd, p = pchisq(ch, dfd, lower.tail = FALSE)) }

# ---------------- (1) conditional Cox among TP53-mutated ----------------
tp <- m[m$TP53 == 1, ]; tp$inside <- as.integer(tp$class == "TP53-complex"); tp$lblast <- log1p(tp$BM_BLASTS)
stopifnot(nrow(tp) == 610)
specs <- list(
  "A: inside + age + strata(cohort)" = "inside + AGE + strata(cohort)",
  "B: inside + CK + -5 + -7 + -17 + age + strata(cohort)" = "inside + complex + X.5 + X.7 + X.17 + AGE + strata(cohort)",
  "C: B + log(1+blasts)" = "inside + complex + X.5 + X.7 + X.17 + AGE + lblast + strata(cohort)",
  "D: C + treatment (Kewan dropped)" = "inside + complex + X.5 + X.7 + X.17 + AGE + lblast + TG + strata(cohort)")
res1 <- bind_rows(lapply(names(specs), function(nm) {
  rhs <- specs[[nm]]; vars <- all.vars(as.formula(paste("~", rhs))); d <- tp[complete.cases(tp[, c("OS_YEARS", "OS_STATUS", vars)]), ]
  f1 <- coxph(as.formula(paste("Surv(OS_YEARS, OS_STATUS) ~", rhs)), d); f0 <- coxph(as.formula(paste("Surv(OS_YEARS, OS_STATUS) ~", sub("inside \\+ ", "", rhs))), d)
  s <- summary(f1); l <- lrt(f0, f1)
  data.frame(set = "all TP53-mutated", model = nm, n = f1$n, events = f1$nevent, HR_inside = s$conf.int["inside", 1], lo = s$conf.int["inside", 3], hi = s$conf.int["inside", 4],
             p_wald = s$coefficients["inside", 5], LRT_chisq = l[["chisq"]], LRT_p = l[["p"]], HR_CK = if ("complex" %in% rownames(s$conf.int)) s$conf.int["complex", 1] else NA,
             c_without = concordance(f0)$concordance, c_with = concordance(f1)$concordance) }))
# IWG-PM with multi-hit
tb <- tp[tp$cohort == "Bernard", ]; tb$multi <- tb$tp53_multi_src
specsB <- list("E: IWG-PM inside + multi-hit + CK + -5 + -7 + -17 + age + log blasts" = "inside + multi + complex + X.5 + X.7 + X.17 + AGE + lblast",
               "F: IWG-PM multi-hit + CK + -5 + -7 + -17 + age + log blasts (no inside); inside tested by LRT" = "inside + multi + complex + X.5 + X.7 + X.17 + AGE + lblast")
res1b <- bind_rows(lapply(names(specsB)[1], function(nm) { rhs <- specsB[[nm]]
  f1 <- coxph(as.formula(paste("Surv(OS_YEARS, OS_STATUS) ~", rhs)), tb); f0 <- coxph(as.formula(paste("Surv(OS_YEARS, OS_STATUS) ~", sub("inside \\+ ", "", rhs))), tb)
  fl1 <- coxph(as.formula(paste("Surv(LFS_YEARS, LFS_STATUS) ~", rhs)), tb); fl0 <- coxph(as.formula(paste("Surv(LFS_YEARS, LFS_STATUS) ~", sub("inside \\+ ", "", rhs))), tb)
  s <- summary(f1); l <- lrt(f0, f1); sl <- summary(fl1); ll <- lrt(fl0, fl1)
  rbind(data.frame(set = "IWG-PM TP53-mutated, OS", model = nm, n = f1$n, events = f1$nevent, HR_inside = s$conf.int["inside", 1], lo = s$conf.int["inside", 3], hi = s$conf.int["inside", 4],
                   p_wald = s$coefficients["inside", 5], LRT_chisq = l[["chisq"]], LRT_p = l[["p"]], HR_CK = s$conf.int["complex", 1], c_without = concordance(f0)$concordance, c_with = concordance(f1)$concordance),
        data.frame(set = "IWG-PM TP53-mutated, LFS", model = nm, n = fl1$n, events = fl1$nevent, HR_inside = sl$conf.int["inside", 1], lo = sl$conf.int["inside", 3], hi = sl$conf.int["inside", 4],
                   p_wald = sl$coefficients["inside", 5], LRT_chisq = ll[["chisq"]], LRT_p = ll[["p"]], HR_CK = sl$conf.int["complex", 1], c_without = concordance(fl0)$concordance, c_with = concordance(fl1)$concordance)) }))
# multi-hit itself beyond karyotype, for reference
fm1 <- coxph(Surv(OS_YEARS, OS_STATUS) ~ multi + complex + X.5 + X.7 + X.17 + AGE + lblast, tb); fm0 <- coxph(Surv(OS_YEARS, OS_STATUS) ~ complex + X.5 + X.7 + X.17 + AGE + lblast, tb)
sm <- summary(fm1); lm_ <- lrt(fm0, fm1)
res1c <- data.frame(set = "IWG-PM TP53-mutated, OS", model = "G: multi-hit + CK + -5 + -7 + -17 + age + log blasts (multi-hit tested)", n = fm1$n, events = fm1$nevent,
                    HR_inside = sm$conf.int["multi", 1], lo = sm$conf.int["multi", 3], hi = sm$conf.int["multi", 4], p_wald = sm$coefficients["multi", 5], LRT_chisq = lm_[["chisq"]], LRT_p = lm_[["p"]],
                    HR_CK = sm$conf.int["complex", 1], c_without = concordance(fm0)$concordance, c_with = concordance(fm1)$concordance)
R1 <- bind_rows(res1, res1b, res1c); names(R1)[names(R1) == "HR_inside"] <- "HR_tested_term"
write_tbl(R1, "v3_C5_TP53mut_inside_beyond_karyotype_cox.csv")
for (i in seq_len(nrow(R1))) freeze(sprintf("v3_C5_cox_%s_%s", substr(R1$model[i], 1, 1), ifelse(grepl("LFS", R1$set[i]), "LFS", "OS")), R1$HR_tested_term[i], n = R1$n[i], events = R1$events[i], subset = R1$set[i], script = S,
                                    note = sprintf("%s: HR %.2f (%.2f-%.2f), LRT P=%s", R1$model[i], R1$HR_tested_term[i], R1$lo[i], R1$hi[i], fmt_p(R1$LRT_p[i])))
# cross-tab inside x CK among TP53-mutated (how much room the test has)
write_tbl(tp %>% count(inside, complex, cohort) %>% tidyr::pivot_wider(names_from = cohort, values_from = n, values_fill = 0), "v3_C5_TP53mut_inside_x_CK.csv")
# within the TP53-mutated non-CK patients only (where inside vs outside is not CK)
nc <- tp[tp$complex == 0, ]
fnc <- coxph(Surv(OS_YEARS, OS_STATUS) ~ inside + X.5 + X.7 + X.17 + AGE + lblast + strata(cohort), nc); snc <- summary(fnc)
nc_row <- data.frame(subset = "TP53-mutated without CK", n = fnc$n, events = fnc$nevent, n_inside = sum(nc$inside), HR = snc$conf.int["inside", 1], lo = snc$conf.int["inside", 3], hi = snc$conf.int["inside", 4], p = snc$coefficients["inside", 5])
fck <- coxph(Surv(OS_YEARS, OS_STATUS) ~ inside + X.5 + X.7 + X.17 + AGE + lblast + strata(cohort), tp[tp$complex == 1, ]); sck <- summary(fck)
ck_row <- data.frame(subset = "TP53-mutated with CK", n = fck$n, events = fck$nevent, n_inside = sum(tp$inside[tp$complex == 1]), HR = sck$conf.int["inside", 1], lo = sck$conf.int["inside", 3], hi = sck$conf.int["inside", 4], p = sck$coefficients["inside", 5])
write_tbl(rbind(nc_row, ck_row), "v3_C5_TP53mut_inside_within_CK_strata.csv")

# ---------------- (2) logistic multi-hit (IWG-PM) ----------------
tb$nles <- tb$X.5 + tb$X.7 + tb$X.17 + tb$X.8
g0 <- glm(multi ~ complex + X.17 + nles, binomial, tb); g1 <- glm(multi ~ complex + X.17 + nles + inside, binomial, tb)
gck <- glm(multi ~ complex, binomial, tb); gin <- glm(multi ~ inside, binomial, tb)
lg <- data.frame(model = c("multi ~ CK + -17 + n(-5,-7,-17,+8)", "+ inside", "multi ~ CK", "multi ~ inside"), n = nrow(tb), multi = sum(tb$multi),
                 AUC = c(auc(tb$multi, fitted(g0)), auc(tb$multi, fitted(g1)), auc(tb$multi, fitted(gck)), auc(tb$multi, fitted(gin))),
                 OR_inside = c(NA, exp(coef(g1)["inside"]), NA, exp(coef(gin)["inside"])),
                 OR_lo = c(NA, exp(confint.default(g1)["inside", 1]), NA, exp(confint.default(gin)["inside", 1])),
                 OR_hi = c(NA, exp(confint.default(g1)["inside", 2]), NA, exp(confint.default(gin)["inside", 2])),
                 LRT_p_inside = c(NA, anova(g0, g1, test = "LRT")$`Pr(>Chi)`[2], NA, NA), AIC = c(AIC(g0), AIC(g1), AIC(gck), AIC(gin)))
write_tbl(lg, "v3_C5_multihit_logistic_IWGPM.csv")
freeze("v3_C5_multihit_OR_inside_adj", lg$OR_inside[2], n = nrow(tb), events = sum(tb$multi), subset = "IWG-PM TP53-mutated", script = S,
       note = sprintf("OR %.2f (%.2f-%.2f), LRT P=%s; AUC %.3f -> %.3f; CK alone AUC %.3f; inside alone %.3f", lg$OR_inside[2], lg$OR_lo[2], lg$OR_hi[2], fmt_p(lg$LRT_p_inside[2]), lg$AUC[1], lg$AUC[2], lg$AUC[3], lg$AUC[4]))
write_tbl(tb %>% count(inside, complex, multi), "v3_C5_multihit_inside_CK_cells_IWGPM.csv")

# ---------------- (3) allelic state by new labels ----------------
al <- bind_rows(
  m[isB & m$TP53 == 1, ] %>% group_by(group = "IWG-PM TP53-mutated", inside = class == "TP53-complex") %>% summarise(n = n(), multi = sum(tp53_multi_src == 1), .groups = "drop"),
  m[isB & m$ICC_TP53_new, ] %>% group_by(group = "IWG-PM ICC TP53 (new)", inside = class == "TP53-complex") %>% summarise(n = n(), multi = sum(tp53_multi_src == 1), .groups = "drop"),
  m[isB & m$ICC_27 %in% c("AML TP53", "MDS/AML TP53", "MDS-TP53"), ] %>% group_by(group = "IWG-PM ICC TP53 (OLD ICC_27)", inside = class == "TP53-complex") %>% summarise(n = n(), multi = sum(tp53_multi_src == 1), .groups = "drop"),
  m[isB & m$WHO22s == "MDS-biTP53", ] %>% group_by(group = "IWG-PM WHO MDS-biTP53 (new)", inside = class == "TP53-complex") %>% summarise(n = n(), multi = sum(tp53_multi_src == 1), .groups = "drop"))
al$pct_multi <- al$multi / al$n
fis <- al %>% group_by(group) %>% summarise(p_fisher = if (n() == 2) fisher.test(matrix(c(multi, n - multi), 2))$p.value else NA, .groups = "drop")
al <- left_join(al, fis, by = "group"); write_tbl(al, "v3_C5_allelic_state_inside_outside.csv")

# ---------------- (4) ICC TP53 inside/outside: margin restriction and posterior MI ----------------
it <- m[m$ICC_TP53_new, ]; it$outside <- as.integer(it$class != "TP53-complex")
f_all <- coxph(Surv(OS_YEARS, OS_STATUS) ~ outside + AGE + cohort, it)
f_mg <- coxph(Surv(OS_YEARS, OS_STATUS) ~ outside + AGE + cohort, it[it$margin >= 0.10, ])
pr <- fit9$probs[match(it$ID, names(fit9$clustermembership)), ]; tp_col <- match("TP53-complex", CLUSTER_MAP9)
set.seed(20261106); D <- 50
mi <- t(sapply(seq_len(D), function(dd) { o <- as.integer(runif(nrow(it)) > pr[, tp_col]); f <- coxph(Surv(OS_YEARS, OS_STATUS) ~ o + AGE + cohort, transform(it, o = o)); c(coef(f)["o"], vcov(f)["o", "o"]) }))
qbar <- mean(mi[, 1]); W <- mean(mi[, 2]); B <- var(mi[, 1]); Tv <- W + (1 + 1 / D) * B; nu <- (D - 1) * (1 + W / ((1 + 1 / D) * B))^2
mi_row <- data.frame(model = "MI from posterior (50 draws, Rubin)", n = nrow(it), HR = exp(qbar), lo = exp(qbar - qt(0.975, nu) * sqrt(Tv)), hi = exp(qbar + qt(0.975, nu) * sqrt(Tv)), p = 2 * pt(-abs(qbar / sqrt(Tv)), nu))
hr_row <- function(f, lab) { s <- summary(f); data.frame(model = lab, n = f$n, HR = s$conf.int["outside", 1], lo = s$conf.int["outside", 3], hi = s$conf.int["outside", 4], p = s$coefficients["outside", 5]) }
R4 <- rbind(hr_row(f_all, "hard label, all"), hr_row(f_mg, "hard label, margin >= 0.10"), mi_row)
write_tbl(R4, "v3_C5_ICC_TP53_outside_HR_uncertainty.csv")
freeze("v3_C5_ICC_TP53_outside_HR_MI", mi_row$HR, n = mi_row$n, subset = "ICC TP53 (new)", script = S, note = sprintf("%.2f (%.2f-%.2f) P=%s; margin>=0.10: %.2f (%.2f-%.2f) n=%d", mi_row$HR, mi_row$lo, mi_row$hi, fmt_p(mi_row$p), R4$HR[2], R4$lo[2], R4$hi[2], R4$n[2]))
print(R1[, c("set", "model", "n", "HR_tested_term", "lo", "hi", "LRT_p")]); print(rbind(nc_row, ck_row)); print(lg); print(al); print(R4)
