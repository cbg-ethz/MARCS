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
# A4_treatment.R — Fig 6 (class within treatment group) and Supp Fig 14/15 (treatment
# within class) reproduction with the Table-1 treatment coding; within-class Cox for
# treatment adjusted for age, blasts, cohort; confounding-by-indication descriptives.
source(file.path(MARCS_ROOT, "pipeline/core_analyses/00_setup.R"))
SCRIPT <- "A4_treatment.R"
tr <- subsets$treated   # 5,707 treatment-annotated (Tazi + Bernard; Kewan has no treatment)
tr$TG <- droplevels(tr$TG)

# -----------------------------------------------------------------------------
# Fig 6: class within treatment group (OS; PFS Bernard only). Figure code: classes with
# < 20 patients in the panel omitted; log-rank on displayed classes; n = displayed.
# -----------------------------------------------------------------------------
fig6 <- bind_rows(lapply(levels(tr$TG), function(tg) {
  bind_rows(lapply(c("OS", "PFS"), function(ep) {
    d <- tr[tr$TG == tg, ]; if (ep == "PFS") d <- d[!is.na(d$PFS_YEARS), ]
    if (nrow(d) == 0) return(NULL)
    tcol <- if (ep == "OS") "OS_YEARS" else "PFS_YEARS"; scol <- if (ep == "OS") "OS_STATUS" else "PFS_STATUS"
    all <- logrank(d, "class_short", tcol, scol, 0); disp <- logrank(d, "class_short", tcol, scol, 20)
    cnts <- table(d$class_short)
    data.frame(treatment = tg, endpoint = ep, n_all = nrow(d), events = sum(d[[scol]]), k_all = all$k, p_all = all$p,
               n_displayed_ge20 = disp$n, k_displayed = disp$k, p_displayed = disp$p,
               paper_n = c(`Intensive.OS` = 3454, `Non-Intensive.OS` = 725, `Untreated.OS` = 1474, `Intensive.PFS` = 257, `Non-Intensive.PFS` = 360, `Untreated.PFS` = 1474)[paste(tg, ep, sep = ".")],
               paper_p = c(`Intensive.OS` = "<0.0001", `Non-Intensive.OS` = "<0.0001", `Untreated.OS` = "<0.0001", `Intensive.PFS` = "0.63", `Non-Intensive.PFS` = "<0.0001", `Untreated.PFS` = "<0.0001")[paste(tg, ep, sep = ".")],
               class_counts = paste(paste0(names(cnts), "=", as.integer(cnts)), collapse = "; "), stringsAsFactors = FALSE)
  }))
}))
write_tbl(fig6, "A4_fig6_class_within_treatment_logrank.csv")

# Per-class KM within each treatment group
fig6_km <- bind_rows(lapply(levels(tr$TG), function(tg) bind_rows(lapply(c("OS", "PFS"), function(ep) {
  d <- tr[tr$TG == tg, ]; if (ep == "PFS") d <- d[!is.na(d$PFS_YEARS), ]
  if (nrow(d) == 0) return(NULL)
  ks <- km_summary(d, "class_short", if (ep == "OS") "OS_YEARS" else "PFS_YEARS", if (ep == "OS") "OS_STATUS" else "PFS_STATUS", times = c(2, 5), tau = 5)
  ks$treatment <- tg; ks$endpoint <- ep; ks
}))))
write_tbl(fig6_km, "A4_fig6_per_class_KM.csv")

# -----------------------------------------------------------------------------
# Supp Fig 14/15 (old; new Fig 4 / Supp Fig 17): treatment within class.
# Figure code (Supp_Treatment_OS_withinCluster_3x3): arms with < 20 patients dropped,
# panel skipped if n < 40 or < 2 arms; log-rank on the retained arms.
# -----------------------------------------------------------------------------
wc <- bind_rows(lapply(CLASS_LEVELS, function(cl) bind_rows(lapply(c("OS", "PFS"), function(ep) {
  d <- tr[tr$class == cl, ]; if (ep == "PFS") d <- d[!is.na(d$PFS_YEARS), ]
  if (nrow(d) == 0) return(NULL)
  tcol <- if (ep == "OS") "OS_YEARS" else "PFS_YEARS"; scol <- if (ep == "OS") "OS_STATUS" else "PFS_STATUS"
  all <- logrank(d, "TG", tcol, scol, 0); disp <- logrank(d, "TG", tcol, scol, 20)
  cnts <- table(d$TG)
  data.frame(class = CLASS_SHORT[cl], endpoint = ep, n_all = nrow(d), events = sum(d[[scol]]),
             n_intensive = cnts["Intensive"], n_nonintensive = cnts["Non-Intensive"], n_untreated = cnts["Untreated"],
             k_arms_all = all$k, p_all_arms = all$p, n_displayed_ge20 = disp$n, k_arms_displayed = disp$k, p_displayed_arms = disp$p,
             arms_displayed = disp$groups, stringsAsFactors = FALSE)
}))))
paper_wc <- c(`TP53-complex` = 0.18, `RUNX1/BCOR` = 1e-4, `Spliceosome-chromatin` = 1e-4, `U2AF1/ASXL1` = 0.019, `NPM1-mutant AML` = 1e-4, Oligomutated = 1e-4, `Rearrangement-defined AML` = 1e-4, `CMML-like` = 0.0033, `SF3B1-dominant` = 0.085)
wc$paper_p_OS <- ifelse(wc$endpoint == "OS", paper_wc[wc$class], NA)
wc <- wc %>% group_by(endpoint) %>% mutate(p_holm_displayed = holm_na(p_displayed_arms)) %>% ungroup()
write_tbl(wc, "A4_treatment_within_class_logrank.csv")

# KM per arm within class
wc_km <- bind_rows(lapply(CLASS_LEVELS, function(cl) bind_rows(lapply(c("OS", "PFS"), function(ep) {
  d <- tr[tr$class == cl, ]; if (ep == "PFS") d <- d[!is.na(d$PFS_YEARS), ]
  if (nrow(d) == 0) return(NULL)
  ks <- km_summary(d, "TG", if (ep == "OS") "OS_YEARS" else "PFS_YEARS", if (ep == "OS") "OS_STATUS" else "PFS_STATUS", times = c(2, 5), tau = 5)
  ks$class <- CLASS_SHORT[cl]; ks$endpoint <- ep; ks
}))))
write_tbl(wc_km, "A4_treatment_within_class_KM.csv")

# -----------------------------------------------------------------------------
# Within-class Cox: treatment (ref = Intensive) adjusted for age, blasts, cohort
# -----------------------------------------------------------------------------
wc_cox <- bind_rows(lapply(CLASS_LEVELS, function(cl) {
  d <- tr[tr$class == cl, ]; d$TG <- droplevels(d$TG); d$cohort <- droplevels(d$cohort)
  arms <- table(d$TG); d <- d[d$TG %in% names(arms)[arms >= 20], ]; d$TG <- droplevels(d$TG)
  if (nlevels(d$TG) < 2 || nrow(d) < 40) return(NULL)
  covs <- "AGE + BM_BLASTS"; if (nlevels(droplevels(d$cohort)) > 1) covs <- paste(covs, "+ cohort")
  r_adj <- cox_lrt(d, covs, "TG"); fit_null <- coxph(Surv(OS_YEARS, OS_STATUS) ~ TG, data = d); lrt_unadj_p <- summary(fit_null)$logtest["pvalue"]
  fit <- coxph(as.formula(paste("Surv(OS_YEARS, OS_STATUS) ~ TG +", covs)), data = d)
  s <- summary(fit)$coefficients; s <- s[grepl("^TG", rownames(s)), , drop = FALSE]
  fitu <- coxph(Surv(OS_YEARS, OS_STATUS) ~ TG, data = d); su <- summary(fitu)$coefficients
  data.frame(class = CLASS_SHORT[cl], n = fit$n, events = fit$nevent, arms = paste(levels(d$TG), collapse = "; "),
             term = sub("^TG", "", rownames(s)), HR_unadj = exp(su[, "coef"]), HR_unadj_lo = exp(su[, "coef"] - 1.96 * su[, "se(coef)"]), HR_unadj_hi = exp(su[, "coef"] + 1.96 * su[, "se(coef)"]),
             HR_adj = exp(s[, "coef"]), HR_adj_lo = exp(s[, "coef"] - 1.96 * s[, "se(coef)"]), HR_adj_hi = exp(s[, "coef"] + 1.96 * s[, "se(coef)"]), p_adj = s[, "Pr(>|z|)"],
             LRT_treatment_unadj_p = unname(lrt_unadj_p), LRT_treatment_adj_p = r_adj$LRT_p, covariates = covs, stringsAsFactors = FALSE)
}))
write_tbl(wc_cox, "A4_treatment_within_class_cox.csv")

# -----------------------------------------------------------------------------
# Confounding by indication: age / blasts / cohort per arm within class
# -----------------------------------------------------------------------------
conf <- tr %>% group_by(class = class_short, TG) %>% summarise(
  n = n(), age_median = median(AGE), age_q1 = quantile(AGE, .25), age_q3 = quantile(AGE, .75),
  blasts_median = median(BM_BLASTS), blasts_q1 = quantile(BM_BLASTS, .25), blasts_q3 = quantile(BM_BLASTS, .75),
  hb_median = median(HB), plt_median = median(PLT), wbc_median = median(WBC),
  pct_Tazi = 100 * mean(cohort == "Tazi"), pct_Bernard = 100 * mean(cohort == "Bernard"),
  pct_AML_flag = 100 * mean(is_AML_flag), deaths = sum(OS_STATUS), .groups = "drop")
kw <- tr %>% group_by(class = class_short) %>% summarise(
  p_kruskal_age = kruskal.test(AGE ~ TG)$p.value, p_kruskal_blasts = kruskal.test(BM_BLASTS ~ TG)$p.value, .groups = "drop")
conf <- left_join(conf, kw, by = "class")
write_tbl(conf, "A4_treatment_confounding_by_indication.csv")

# -----------------------------------------------------------------------------
# Freeze
# -----------------------------------------------------------------------------
for (i in seq_len(nrow(fig6))) {
  k <- sprintf("TRT_fig6_%s_%s", gsub("-", "", fig6$treatment[i]), fig6$endpoint[i])
  freeze(paste0(k, "_n_displayed"), fig6$n_displayed_ge20[i], n = fig6$n_all[i], events = fig6$events[i], subset = paste("Table-1 coding;", fig6$treatment[i]), script = SCRIPT, note = sprintf("classes <20 omitted; paper panel n=%s", fig6$paper_n[i]))
  freeze(paste0(k, "_p_displayed"), fig6$p_displayed[i], n = fig6$n_displayed_ge20[i], events = fig6$events[i], script = SCRIPT, note = sprintf("log-rank on %d displayed classes; all-class P=%.3g; paper %s", fig6$k_displayed[i], fig6$p_all[i], fig6$paper_p[i]))
}
for (i in which(wc$endpoint == "OS")) {
  k <- sprintf("TRT_withinclass_%s_OS", gsub("[^A-Za-z0-9]", "", wc$class[i]))
  freeze(paste0(k, "_p"), wc$p_displayed_arms[i], n = wc$n_displayed_ge20[i], events = wc$events[i], subset = sprintf("class %s; arms %s", wc$class[i], wc$arms_displayed[i]), script = SCRIPT,
         note = sprintf("intensive %d / non-intensive %d / untreated %d; Holm %.3g; paper P=%s", wc$n_intensive[i], wc$n_nonintensive[i], wc$n_untreated[i], wc$p_holm_displayed[i], wc$paper_p_OS[i]))
}
tp <- wc_cox[wc_cox$class == "TP53-complex", ]
freeze("TRT_TP53complex_treatment_adjusted_LRT_p", tp$LRT_treatment_adj_p[1], n = tp$n[1], events = tp$events[1], script = SCRIPT, note = paste("treatment LRT adjusted for", tp$covariates[1]))
message("A4 done")
