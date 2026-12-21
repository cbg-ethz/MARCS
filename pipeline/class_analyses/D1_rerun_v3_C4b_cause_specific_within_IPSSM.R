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
# C4b — within pooled IPSS-M strata (IWG-PM): per-class counts, 5-y CIF of AML and of death without AML,
# cause-specific Cox class effects (AML; death without AML), age-adjusted, classes n>=10, ref = oligomutated.
# Answers the Letter's [NUMBER NEEDED] (who dies without transforming in higher-risk disease).
source(file.path(MARCS_ROOT, "pipeline/class_analyses/C0v3_setup_labels.R"))
b <- master[master$cohort == "Bernard", ]; stopifnot(nrow(b) == 2281)
ip <- b[!is.na(b$ipssm_bernard_matrix), ]
strata <- list("Very-High + High" = c("IPSSM_Very-High", "IPSSM_High"), "Low + Very-Low" = c("IPSSM_Low", "IPSSM_Very-Low"))
cnt <- list(); hrs <- list(); tests <- list()
for (nm in names(strata)) {
  d <- ip[ip$ipssm_bernard_matrix %in% strata[[nm]], ]
  keep <- names(which(table(d$class) >= 10)); d <- d[d$class %in% keep, ]; d$class <- droplevels(d$class)
  ref <- if ("oligomutated MDS/AML" %in% levels(d$class)) "oligomutated MDS/AML" else levels(d$class)[1]
  d$class <- relevel(d$class, ref = ref)
  sf <- survfit(Surv(cr_time, factor(cr_status, 0:2, c("cens", "AML", "death"))) ~ class, data = d)
  s5 <- summary(sf, times = 5, extend = TRUE); st <- sub("^class=", "", as.character(s5$strata))
  ja <- which(s5$states == "AML"); jd <- which(s5$states == "death")
  c5 <- data.frame(class = st, cif5_AML = s5$pstate[, ja], cif5_AML_lo = s5$lower[, ja], cif5_AML_hi = s5$upper[, ja],
                   cif5_death_noAML = s5$pstate[, jd], cif5_death_lo = s5$lower[, jd], cif5_death_hi = s5$upper[, jd])
  ev <- d %>% group_by(class = as.character(class)) %>% summarise(n = n(), AML = sum(cr_status == 1), death_noAML = sum(cr_status == 2), censored = sum(cr_status == 0), .groups = "drop")
  cnt[[nm]] <- cbind(stratum = nm, left_join(ev, c5, by = "class"))
  for (cause in 1:2) {
    lab <- c("AML transformation", "death without AML")[cause]
    f0 <- coxph(Surv(cr_time, cr_status == cause) ~ AGE, d); f1 <- coxph(Surv(cr_time, cr_status == cause) ~ class + AGE, d)
    lrt <- 2 * (f1$loglik[2] - f0$loglik[2]); df <- length(coef(f1)) - 1
    tests[[paste(nm, cause)]] <- data.frame(stratum = nm, cause = lab, n = nrow(d), events = sum(d$cr_status == cause), k = nlevels(d$class),
                                            LRT_chisq = lrt, df = df, p = pchisq(lrt, df, lower.tail = FALSE))
    sm <- summary(f1); ci <- sm$conf.int
    hrs[[paste(nm, cause)]] <- data.frame(stratum = nm, cause = lab, ref = ref, term = rownames(ci), HR = ci[, 1], lo = ci[, 3], hi = ci[, 4], p = sm$coefficients[, 5])
  }
}
write_tbl(bind_rows(cnt), "v3_C4b_within_IPSSM_counts_CIF5_by_class.csv")
write_tbl(bind_rows(tests), "v3_C4b_within_IPSSM_cause_specific_tests.csv")
write_tbl(bind_rows(hrs), "v3_C4b_within_IPSSM_cause_specific_HR.csv")
print(bind_rows(tests)); print(bind_rows(cnt), width = 200); print(bind_rows(hrs))
