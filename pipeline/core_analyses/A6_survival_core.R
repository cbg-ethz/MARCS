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
# A6_survival_core.R — per-class survival core numbers on the frozen 7,180:
# n, deaths, median OS (95% CI), 2-/5-y OS, 5-y RMST, HR vs TP53-complex and vs
# oligomutated, reverse-KM follow-up (overall, per cohort, per class), PFS per class
# (Bernard), pairwise log-rank (Holm), PH check of the 9-class model.
source(file.path(MARCS_ROOT, "pipeline/core_analyses/00_setup.R"))
SCRIPT <- "A6_survival_core.R"
d <- master

# ---------------------------------------------------------------- follow-up
fu <- bind_rows(
  data.frame(subset = "All (7,180)", t(reverse_km_followup(d))),
  bind_rows(lapply(levels(d$cohort), function(co) data.frame(subset = co, t(reverse_km_followup(d[d$cohort == co, ]))))),
  bind_rows(lapply(CLASS_LEVELS, function(cl) data.frame(subset = CLASS_SHORT[cl], t(reverse_km_followup(d[d$class == cl, ])))))
)
fu$max_followup_years <- c(max(d$OS_YEARS), sapply(levels(d$cohort), function(co) max(d$OS_YEARS[d$cohort == co])), sapply(CLASS_LEVELS, function(cl) max(d$OS_YEARS[d$class == cl])))
write_tbl(fu, "A6_followup_reverse_KM.csv")

# ---------------------------------------------------------------- per-class OS
os <- km_summary(d, "class_short", times = c(1, 2, 5), tau = 5)
os$median_reached <- !is.na(os$median)
# HR vs TP53-complex and vs oligomutated
hr_vs <- function(ref) {
  dd <- d; dd$class_short <- relevel(dd$class_short, ref = ref)
  fit <- coxph(Surv(OS_YEARS, OS_STATUS) ~ class_short, data = dd, ties = "efron")
  s <- summary(fit)$coefficients
  data.frame(group = sub("^class_short", "", rownames(s)), HR = exp(s[, "coef"]), HR_lo = exp(s[, "coef"] - 1.96 * s[, "se(coef)"]), HR_hi = exp(s[, "coef"] + 1.96 * s[, "se(coef)"]), p = s[, "Pr(>|z|)"], stringsAsFactors = FALSE)
}
h1 <- hr_vs("TP53-complex"); names(h1)[-1] <- paste0(names(h1)[-1], "_vs_TP53")
h2 <- hr_vs("Oligomutated"); names(h2)[-1] <- paste0(names(h2)[-1], "_vs_oligo")
os <- os %>% left_join(h1, by = "group") %>% left_join(h2, by = "group")
# age/sex/cohort-adjusted HR vs TP53-complex
fit_adj <- coxph(Surv(OS_YEARS, OS_STATUS) ~ class_short + AGE + SEX + cohort, data = d, ties = "efron")
s <- summary(fit_adj)$coefficients; s <- s[grepl("^class_short", rownames(s)), , drop = FALSE]
h3 <- data.frame(group = sub("^class_short", "", rownames(s)), HR_adj_vs_TP53 = exp(s[, "coef"]), HR_adj_lo = exp(s[, "coef"] - 1.96 * s[, "se(coef)"]), HR_adj_hi = exp(s[, "coef"] + 1.96 * s[, "se(coef)"]), stringsAsFactors = FALSE)
os <- os %>% left_join(h3, by = "group")
# RMST difference vs TP53-complex at 5 y and 2 y
os2 <- km_summary(d, "class_short", times = 2, tau = 2)
os$rmst_2y <- os2$rmest[match(os$group, os2$group)]; os$rmst_2y_se <- os2$rmest_se[match(os$group, os2$group)]
ref <- os[os$group == "TP53-complex", ]
os$rmst_5y_diff_vs_TP53 <- os$rmest - ref$rmest; os$rmst_5y_diff_se <- sqrt(os$rmest_se^2 + ref$rmest_se^2)
os$rmst_2y_diff_vs_TP53 <- os$rmst_2y - ref$rmst_2y; os$rmst_2y_diff_se <- sqrt(os$rmst_2y_se^2 + ref$rmst_2y_se^2)
# follow-up per class
os$median_followup_revKM <- fu$median_fu[match(os$group, fu$subset)]
os$deaths_pct <- 100 * os$events / os$n
write_tbl(os, "A6_OS_by_class.csv")

# overall log-rank, 9-class Cox LRT, PH
lr9 <- logrank(d, "class_short")
fit9 <- coxph(Surv(OS_YEARS, OS_STATUS) ~ class_short, data = d, ties = "efron")
ph9 <- ph_check(fit9, "9-class OS model (7,180)")
ph9_adj <- ph_check(fit_adj, "9-class + age + sex + cohort")
write_tbl(bind_rows(ph9, ph9_adj), "A6_cox_zph_9class.csv")
# per-class PH with the global: term-level test for each class indicator
z9 <- cox.zph(fit9, transform = "km", terms = FALSE)
ph9_terms <- data.frame(term = rownames(z9$table), chisq = z9$table[, "chisq"], df = z9$table[, "df"], p = z9$table[, "p"])
write_tbl(ph9_terms, "A6_cox_zph_9class_per_indicator.csv")
glob <- data.frame(test = c("log-rank 9 classes", "Cox LRT 9 classes", "Cox PH global (cox.zph, km transform)"),
                   n = c(lr9$n, fit9$n, fit9$n), events = c(lr9$events, fit9$nevent, fit9$nevent),
                   chisq = c(lr9$chisq, summary(fit9)$logtest["test"], ph9$chisq[ph9$term == "GLOBAL"]),
                   df = c(lr9$df, summary(fit9)$logtest["df"], ph9$df[ph9$term == "GLOBAL"]),
                   p = c(lr9$p, summary(fit9)$logtest["pvalue"], ph9$p[ph9$term == "GLOBAL"]),
                   cindex = c(NA, concordance(fit9)$concordance, NA))
write_tbl(glob, "A6_global_tests.csv")

# pairwise log-rank with Holm
pw <- pairwise_survdiff(Surv(OS_YEARS, OS_STATUS) ~ class_short, data = d, p.adjust.method = "holm")
pw_tbl <- as.data.frame(as.table(pw$p.value)); names(pw_tbl) <- c("class_a", "class_b", "p_holm"); pw_tbl <- pw_tbl[!is.na(pw_tbl$p_holm), ]
pw_raw <- pairwise_survdiff(Surv(OS_YEARS, OS_STATUS) ~ class_short, data = d, p.adjust.method = "none")
pw_tbl$p_raw <- as.data.frame(as.table(pw_raw$p.value))$Freq[!is.na(as.data.frame(as.table(pw_raw$p.value))$Freq)]
write_tbl(pw_tbl, "A6_pairwise_logrank_OS_holm.csv")

# ---------------------------------------------------------------- PFS (Bernard)
b <- subsets$bernard
pfs <- km_summary(b, "class_short", "PFS_YEARS", "PFS_STATUS", times = c(1, 2, 5), tau = 5)
pfs$median_reached <- !is.na(pfs$median)
lrp <- logrank(b, "class_short", "PFS_YEARS", "PFS_STATUS"); lrp_disp <- logrank(b, "class_short", "PFS_YEARS", "PFS_STATUS", min_n = 40)
write_tbl(pfs, "A6_PFS_by_class_Bernard.csv")
write_tbl(data.frame(test = c("PFS log-rank all 9 classes (Bernard 2,281)", "PFS log-rank classes >= 40 (Fig 2b, 6 classes)"), n = c(lrp$n, lrp_disp$n), events = c(lrp$events, lrp_disp$events), k = c(lrp$k, lrp_disp$k), chisq = c(lrp$chisq, lrp_disp$chisq), p = c(lrp$p, lrp_disp$p), groups = c(lrp$groups, lrp_disp$groups)), "A6_PFS_global_tests.csv")
# OS within AML and MDS (is_AML_flag) for Supp Figs 7/8
os_dx <- bind_rows(data.frame(subset = "AML (is_AML_flag)", km_summary(d[d$is_AML_flag, ], "class_short", times = c(2, 5))), data.frame(subset = "non-AML", km_summary(d[!d$is_AML_flag, ], "class_short", times = c(2, 5))))
write_tbl(os_dx, "A6_OS_by_class_within_AML_nonAML.csv")
lr_dx <- bind_rows(data.frame(subset = "AML (is_AML_flag)", logrank(d[d$is_AML_flag, ], "class_short")), data.frame(subset = "non-AML", logrank(d[!d$is_AML_flag, ], "class_short")))
write_tbl(lr_dx, "A6_OS_logrank_within_AML_nonAML.csv")
# per cohort per class (events, median)
os_coh <- bind_rows(lapply(levels(d$cohort), function(co) data.frame(cohort = co, km_summary(d[d$cohort == co, ], "class_short", times = c(2, 5)))))
write_tbl(os_coh, "A6_OS_by_class_by_cohort.csv")

# ---------------------------------------------------------------- freeze
freeze("FU_median_years_all", fu$median_fu[1], n = 7180, script = SCRIPT, note = sprintf("reverse KM; 95%% CI %.2f-%.2f", fu$lo[1], fu$hi[1]))
for (co in levels(d$cohort)) freeze(paste0("FU_median_years_", co), fu$median_fu[fu$subset == co], n = fu$n[fu$subset == co], script = SCRIPT, note = sprintf("95%% CI %.2f-%.2f", fu$lo[fu$subset == co], fu$hi[fu$subset == co]))
for (i in seq_len(nrow(os))) {
  k <- gsub("[^A-Za-z0-9]", "", os$group[i])
  freeze(paste0("OS_", k, "_n"), os$n[i], n = os$n[i], events = os$events[i], script = SCRIPT)
  freeze(paste0("OS_", k, "_deaths"), os$events[i], n = os$n[i], script = SCRIPT)
  freeze(paste0("OS_", k, "_median_years"), os$median[i], n = os$n[i], events = os$events[i], script = SCRIPT, note = sprintf("95%% CI %.3f-%.3f; reached=%s", os$median_lo[i], os$median_hi[i], os$median_reached[i]))
  freeze(paste0("OS_", k, "_2y"), os$surv_2y[i], n = os$n[i], script = SCRIPT, note = sprintf("95%% CI %.3f-%.3f", os$surv_2y_lo[i], os$surv_2y_hi[i]))
  freeze(paste0("OS_", k, "_5y"), os$surv_5y[i], n = os$n[i], script = SCRIPT, note = sprintf("95%% CI %.3f-%.3f", os$surv_5y_lo[i], os$surv_5y_hi[i]))
  freeze(paste0("OS_", k, "_RMST5y"), os$rmest[i], n = os$n[i], script = SCRIPT, note = sprintf("se %.3f; diff vs TP53-complex %.3f (se %.3f)", os$rmest_se[i], os$rmst_5y_diff_vs_TP53[i], os$rmst_5y_diff_se[i]))
  if (os$group[i] != "TP53-complex") freeze(paste0("OS_", k, "_HR_vs_TP53"), os$HR_vs_TP53[i], n = 7180, script = SCRIPT, note = sprintf("95%% CI %.3f-%.3f, p=%.2g; adjusted (age, sex, cohort) HR %.3f (%.3f-%.3f)", os$HR_lo_vs_TP53[i], os$HR_hi_vs_TP53[i], os$p_vs_TP53[i], os$HR_adj_vs_TP53[i], os$HR_adj_lo[i], os$HR_adj_hi[i]))
  if (os$group[i] != "Oligomutated") freeze(paste0("OS_", k, "_HR_vs_oligo"), os$HR_vs_oligo[i], n = 7180, script = SCRIPT, note = sprintf("95%% CI %.3f-%.3f", os$HR_lo_vs_oligo[i], os$HR_hi_vs_oligo[i]))
}
for (i in seq_len(nrow(pfs))) { k <- gsub("[^A-Za-z0-9]", "", pfs$group[i]); freeze(paste0("PFS_", k, "_median_years"), pfs$median[i], n = pfs$n[i], events = pfs$events[i], subset = "Bernard", script = SCRIPT, note = sprintf("95%% CI %.3f-%.3f", pfs$median_lo[i], pfs$median_hi[i])) }
freeze("OS_9class_logrank_p", lr9$p, n = lr9$n, events = lr9$events, script = SCRIPT, note = sprintf("chisq %.1f, 8 df", lr9$chisq))
freeze("OS_9class_cox_c", concordance(fit9)$concordance, n = 7180, events = fit9$nevent, script = SCRIPT)
freeze("OS_9class_PH_global_p", ph9$p[ph9$term == "GLOBAL"], n = 7180, script = SCRIPT, note = sprintf("cox.zph chisq %.1f, 8 df", ph9$chisq[ph9$term == "GLOBAL"]))
freeze("PFS_9class_logrank_p_all", lrp$p, n = lrp$n, events = lrp$events, subset = "Bernard", script = SCRIPT)
freeze("PFS_6class_logrank_p_displayed", lrp_disp$p, n = lrp_disp$n, events = lrp_disp$events, subset = "Bernard, classes >= 40", script = SCRIPT, note = lrp_disp$groups)
message("A6 done")
