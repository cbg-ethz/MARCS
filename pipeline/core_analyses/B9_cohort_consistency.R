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
# B9 — cohort consistency: class distribution per cohort, class x cohort chi-square, per-cohort Cox (class ref TP53-complex, + age + sex),
#      cohort x class interaction, c-index of class within each cohort, HR-ordering consistency
source(file.path(MARCS_ROOT, "pipeline/core_analyses/00_setup.R"))
source(file.path(MARCS_ROOT, "pipeline/core_analyses/B0_labels_B.R"))
SCRIPT <- "B9_cohort_consistency.R"

# (i) distribution
ct <- table(master$class, master$cohort)
dist <- as.data.frame.matrix(ct) %>% tibble::rownames_to_column("class")
for (co in levels(master$cohort)) dist[[paste0("pct_", co)]] <- 100 * ct[, co] / sum(ct[, co])
write_tbl(dist, "B9_class_by_cohort.csv")
chi <- chisq.test(ct); ref_chi <- read.csv(file.path(PATHS$may_tables, "cluster_by_cohort_chisq.csv"))
write_tbl(data.frame(statistic = unname(chi$statistic), df = unname(chi$parameter), p = chi$p.value, ref_statistic = ref_chi$statistic[1], ref_p = ref_chi$p[1], cramers_v = sqrt(unname(chi$statistic) / (sum(ct) * (min(dim(ct)) - 1)))), "B9_class_by_cohort_chisq.csv")

# (ii) per-cohort Cox, class (ref TP53-complex) + age + sex
hrs <- list(); cidx <- list(); km <- list()
for (co in levels(master$cohort)) {
  d <- master[master$cohort == co, ]; d$class <- droplevels(d$class)
  f <- coxph(Surv(OS_YEARS, OS_STATUS) ~ class + AGE + SEX, data = d, ties = "efron"); s <- summary(f)
  i <- grep("^class", rownames(s$conf.int))
  hrs[[co]] <- data.frame(cohort = co, n = f$n, events = f$nevent, class = sub("^class", "", rownames(s$conf.int)[i]), n_class = as.integer(table(d$class)[sub("^class", "", rownames(s$conf.int)[i])]),
                          HR = s$conf.int[i, 1], lo = s$conf.int[i, 3], hi = s$conf.int[i, 4], p = s$coefficients[i, 5], stringsAsFactors = FALSE)
  f0 <- coxph(Surv(OS_YEARS, OS_STATUS) ~ AGE + SEX, data = d, ties = "efron"); fc <- coxph(Surv(OS_YEARS, OS_STATUS) ~ class, data = d, ties = "efron")
  lr <- 2 * (f$loglik[2] - f0$loglik[2]); dfd <- length(coef(f)) - length(coef(f0))
  cidx[[co]] <- data.frame(cohort = co, n = f$n, events = f$nevent, k_classes = nlevels(d$class), c_class_alone = concordance(fc)$concordance, c_class_alone_se = sqrt(concordance(fc)$var),
                           c_age_sex = concordance(f0)$concordance, c_class_age_sex = concordance(f)$concordance, LRT_class_chisq = lr, LRT_class_df = dfd, LRT_class_p = pchisq(lr, dfd, lower.tail = FALSE))
  k <- km_summary(d, "class"); k$cohort <- co; km[[co]] <- k
}
hr_tab <- do.call(rbind, hrs); write_tbl(hr_tab, "B9_per_cohort_cox_HR.csv")
ci_tab <- do.call(rbind, cidx); write_tbl(ci_tab, "B9_per_cohort_cindex.csv")
write_tbl(do.call(rbind, km), "B9_per_cohort_km_by_class.csv")
# wide HR table
hr_wide <- hr_tab %>% mutate(cell = sprintf("%.2f (%.2f-%.2f)", HR, lo, hi)) %>% select(class, cohort, cell) %>% pivot_wider(names_from = cohort, values_from = cell)
hr_wide <- hr_wide[match(CLASS_LEVELS[-1], hr_wide$class), ]; write_tbl(hr_wide, "B9_per_cohort_cox_HR_wide.csv")

# (iii) pooled model with cohort x class interaction
d <- master; d$class <- droplevels(d$class)
f_main <- coxph(Surv(OS_YEARS, OS_STATUS) ~ class + cohort + AGE + SEX, data = d, ties = "efron")
f_int <- coxph(Surv(OS_YEARS, OS_STATUS) ~ class * cohort + AGE + SEX, data = d, ties = "efron")
lr_int <- 2 * (f_int$loglik[2] - f_main$loglik[2]); df_int <- length(coef(f_int)) - length(coef(f_main)) - sum(is.na(coef(f_int)))
# strata version (baseline hazard by cohort)
f_main_s <- coxph(Surv(OS_YEARS, OS_STATUS) ~ class + AGE + SEX + strata(cohort), data = d, ties = "efron")
f_int_s <- coxph(Surv(OS_YEARS, OS_STATUS) ~ class * cohort + AGE + SEX + strata(cohort), data = d, ties = "efron")
lr_int_s <- 2 * (f_int_s$loglik[2] - f_main_s$loglik[2]); df_int_s <- sum(!is.na(coef(f_int_s))) - length(coef(f_main_s))
inter <- data.frame(model = c("class*cohort + age + sex (cohort as covariate)", "class*cohort + age + sex, strata(cohort)"), n = 7180, events = sum(d$OS_STATUS),
                    LRT_interaction_chisq = c(lr_int, lr_int_s), df = c(df_int, df_int_s), p = c(pchisq(lr_int, df_int, lower.tail = FALSE), pchisq(lr_int_s, df_int_s, lower.tail = FALSE)),
                    note = "interaction terms for class x cohort cells with no patients are NA and excluded from df")
write_tbl(inter, "B9_cohort_class_interaction.csv")
# per-class interaction: does the class HR (vs TP53-complex) differ between cohorts? Wald tests per class across cohorts from the per-cohort fits (log HR difference / pooled SE)
pw <- do.call(rbind, lapply(CLASS_LEVELS[-1], function(cl) { r <- hr_tab[hr_tab$class == cl, ]; if (nrow(r) < 2) return(NULL)
  pairs <- combn(nrow(r), 2, simplify = FALSE)
  do.call(rbind, lapply(pairs, function(p) { a <- r[p[1], ]; b2 <- r[p[2], ]; se_a <- (log(a$hi) - log(a$lo)) / 3.92; se_b <- (log(b2$hi) - log(b2$lo)) / 3.92
    z <- (log(a$HR) - log(b2$HR)) / sqrt(se_a^2 + se_b^2); data.frame(class = cl, cohort_a = a$cohort, cohort_b = b2$cohort, logHR_a = log(a$HR), logHR_b = log(b2$HR), z = z, p = 2 * pnorm(-abs(z))) })) }))
pw$holm_p <- holm_na(pw$p); write_tbl(pw, "B9_per_class_HR_difference_between_cohorts.csv")

# (iv) HR ordering consistency: rank classes by HR within each cohort (classes with n>=20 in that cohort), Spearman between cohorts
rank_tab <- hr_tab %>% filter(n_class >= 20) %>% group_by(cohort) %>% mutate(rank_HR = rank(HR)) %>% ungroup()
rw <- rank_tab %>% select(class, cohort, rank_HR) %>% pivot_wider(names_from = cohort, values_from = rank_HR)
hw <- hr_tab %>% filter(n_class >= 20) %>% select(class, cohort, HR) %>% pivot_wider(names_from = cohort, values_from = HR)
write_tbl(rw, "B9_HR_rank_by_cohort.csv")
sp <- data.frame(pair = c("Tazi-Bernard", "Tazi-Kewan", "Bernard-Kewan"),
                 n_classes = c(sum(complete.cases(hw[, c("Tazi", "Bernard")])), sum(complete.cases(hw[, c("Tazi", "Kewan")])), sum(complete.cases(hw[, c("Bernard", "Kewan")]))),
                 spearman = c(cor(hw$Tazi, hw$Bernard, method = "spearman", use = "complete.obs"), cor(hw$Tazi, hw$Kewan, method = "spearman", use = "complete.obs"), cor(hw$Bernard, hw$Kewan, method = "spearman", use = "complete.obs")))
write_tbl(sp, "B9_HR_rank_spearman.csv")
# consistency label per class: all cohorts (with n>=20) have HR<1 with CI excluding 1? or all point estimates on the same side?
cons <- hr_tab %>% filter(n_class >= 20) %>% group_by(class) %>% summarise(n_cohorts = n(), cohorts = paste(cohort, collapse = "/"), all_HR_lt1 = all(HR < 1), all_CI_excl1 = all(hi < 1), HR_min = min(HR), HR_max = max(HR), ratio_max_min = max(HR) / min(HR))
cons <- merge(cons, pw %>% group_by(class) %>% summarise(min_holm_p_between_cohorts = min(holm_p, na.rm = TRUE)), by = "class", all.x = TRUE)
cons <- cons[match(CLASS_LEVELS[-1], cons$class), ]; write_tbl(cons, "B9_HR_consistency_by_class.csv")

freeze("B9_class_by_cohort_chisq", unname(chi$statistic), n = 7180, subset = "all", script = SCRIPT, note = sprintf("df=%d P=%.3g; May run: %.2f", chi$parameter, chi$p.value, ref_chi$statistic[1]))
freeze("B9_cohort_x_class_interaction_p", inter$p[2], n = 7180, events = inter$events[2], subset = "pooled, strata(cohort), + age + sex", script = SCRIPT, note = sprintf("chisq=%.1f df=%d; covariate-cohort version chisq=%.1f df=%d P=%.3g", inter$LRT_interaction_chisq[2], inter$df[2], inter$LRT_interaction_chisq[1], inter$df[1], inter$p[1]))
for (i in seq_len(nrow(ci_tab))) freeze(paste0("B9_cindex_class_alone_", ci_tab$cohort[i]), ci_tab$c_class_alone[i], n = ci_tab$n[i], events = ci_tab$events[i], subset = ci_tab$cohort[i], script = SCRIPT, note = sprintf("SE %.4f; class LRT (adj age+sex) chisq=%.1f df=%d P=%.3g; k=%d classes", ci_tab$c_class_alone_se[i], ci_tab$LRT_class_chisq[i], ci_tab$LRT_class_df[i], ci_tab$LRT_class_p[i], ci_tab$k_classes[i]))
message("B9 done"); print(dist); print(chi); print(hr_wide, width = 200); print(ci_tab); print(inter); print(sp); print(cons, width = 200); print(pw[pw$holm_p < 0.05, ])
