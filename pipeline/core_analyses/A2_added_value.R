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
# A2_added_value.R — incremental prognostic value of MARCS over ELN2022 (AML) and
# IPSS-M (MDS): LRT, dAIC, Harrell c with 1,000 patient-level bootstrap CIs (c and
# delta-c), 10-fold CV c (5 repeats), Uno tdAUC at 1/2/5 y, IDI / continuous NRI at 2 y,
# PH checks, RMST where PH is violated. Also the May-run (n=4,110) and the pooled 8-df model.
source(file.path(MARCS_ROOT, "pipeline/core_analyses/00_setup.R"))
suppressPackageStartupMessages({ library(timeROC); library(survIDINRI) })
SCRIPT <- "A2_added_value.R"
B <- 1000

# -----------------------------------------------------------------------------
# Fixed specifications
# -----------------------------------------------------------------------------
specs <- list(
  list(key = "AML_ELN2022_3217", data = subsets$aml_eln2022_s6, score = "eln2022_s6", label = "AML / ELN2022 categorical (S6 row 1)"),
  list(key = "AML_ELN2022_3311", data = subsets$eln2022_3311,   score = "eln2022_fig4", label = "AML / ELN2022 categorical, Fig 4 denominator (3,311)"),
  list(key = "AML_ELN2024_324",  data = subsets$eln2024_324,    score = "eln2024_cat", label = "AML / ELN2024 less-intensive categorical (S6 row 2)"),
  list(key = "MDS_IPSSMcat_2201", data = subsets$mds_ipssm_2201, score = "ipssm_cat",   label = "MDS / IPSS-M categorical, Bernard (S6 row 3)"),
  list(key = "MDS_IPSSMcont_2201", data = subsets$mds_ipssm_2201, score = "IPSSM_score", label = "MDS / IPSS-M continuous, Bernard (S6 row 4)"),
  list(key = "MDS_IPSSMcat_2902", data = subsets$mds_ipssm_2902, score = "ipssm_cat",   label = "MDS / IPSS-M categorical, extended (new)"),
  list(key = "MDS_IPSSMcont_2902", data = subsets$mds_ipssm_2902, score = "IPSSM_score", label = "MDS / IPSS-M continuous, extended (S6 row 5)"),
  list(key = "POOLED_7140", data = subsets$pooled_7140, score = "pooled_risk", label = "Pooled ELN2022/ELN2024/IPSS-M 12-level (secondary)")
)

lrt_rows <- list(); boot_c_rows <- list(); boot_d_rows <- list(); cv_rows <- list(); auc_rows <- list(); ph_rows <- list(); idi_rows <- list(); rmst_rows <- list(); absent_rows <- list()

for (sp in specs) {
  cache <- file.path(PATHS$tables, paste0("A2_cache_", sp$key, ".rds"))
  if (file.exists(cache)) {
    cc <- readRDS(cache)
    lrt_rows[[sp$key]] <- cc$lrt; boot_c_rows[[sp$key]] <- cc$boot_c; boot_d_rows[[sp$key]] <- cc$boot_d; cv_rows[[sp$key]] <- cc$cv
    for (nm in names(cc$auc)) auc_rows[[nm]] <- cc$auc[[nm]]
    ph_rows[[sp$key]] <- cc$ph; if (!is.null(cc$idi)) idi_rows[[sp$key]] <- cc$idi
    for (nm in names(cc$rmst)) rmst_rows[[nm]] <- cc$rmst[[nm]]; absent_rows[[sp$key]] <- cc$absent
    message("== ", sp$label, " (cached)"); next
  }
  d <- sp$data
  d$score <- d[[sp$score]]
  d$class <- droplevels(d$class)
  if (is.factor(d$score)) d$score <- droplevels(d$score)
  message("== ", sp$label, " n=", nrow(d), " ", format(Sys.time()))
  # classes absent / present
  absent_rows[[sp$key]] <- data.frame(key = sp$key, n = nrow(d), events = sum(d$OS_STATUS),
                                      classes_present = nlevels(d$class),
                                      classes_absent = paste(setdiff(CLASS_LEVELS, levels(d$class)), collapse = "; "),
                                      class_counts = paste(paste0(CLASS_SHORT[levels(d$class)], "=", as.integer(table(d$class))), collapse = "; "))
  # LRT / AIC / apparent c
  r1 <- cox_lrt(d, "score", "class", label = sp$label); r1$key <- sp$key; r1$direction <- "score -> score + MARCS"
  r2 <- cox_lrt(d, "class", "score", label = sp$label); r2$key <- sp$key; r2$direction <- "MARCS -> MARCS + score"
  lrt_rows[[sp$key]] <- bind_rows(r1, r2)
  # bootstrap (1,000 patient-level resamples, refit, percentile CI)
  bc <- boot_cindex(d, c(score = "score", marcs = "class", both = "score + class"), B = B)
  bc$cindex$key <- sp$key; bc$delta$key <- sp$key
  boot_c_rows[[sp$key]] <- bc$cindex; boot_d_rows[[sp$key]] <- bc$delta
  message("  bootstrap done ", format(Sys.time()))
  # CV
  cv <- bind_rows(cv_cindex(d, "score"), cv_cindex(d, "class"), cv_cindex(d, "score + class"))
  cv$model <- c("score", "marcs", "both"); cv$key <- sp$key
  cv_rows[[sp$key]] <- cv
  # time-dependent AUC (Uno, IPCW) from the Cox linear predictors; iid SEs only where n <= 3,000
  # (timeROC's iid computation takes ~3 min per model at n ~ 3,300 and is quadratic in n)
  use_iid <- nrow(d) <= 3000
  for (m in c("score", "class", "score + class")) {
    fit <- coxph(as.formula(paste("Surv(OS_YEARS, OS_STATUS) ~", m)), data = d, ties = "efron")
    lp <- predict(fit, type = "lp")
    tr <- timeROC(T = d$OS_YEARS, delta = d$OS_STATUS, marker = lp, cause = 1, weighting = "marginal", times = c(1, 2, 5), iid = use_iid)
    tt <- as.numeric(tr$times); auc <- as.numeric(tr$AUC)
    ci <- matrix(NA_real_, length(tt), 2); se <- rep(NA_real_, length(tt))
    if (use_iid) {
      cc <- try(confint(tr, level = 0.95)$CI_AUC / 100, silent = TRUE)
      if (!inherits(cc, "try-error") && !is.null(cc)) { idx <- match(rownames(cc), paste0("t=", tt)); if (any(is.na(idx))) idx <- seq_len(nrow(cc)); ci[idx, ] <- as.matrix(cc) }
      sd1 <- as.numeric(tr$inference$vect_sd_1); if (length(sd1) == length(tt)) se <- sd1 else if (length(sd1) > 0) se[seq_along(sd1)] <- sd1
    }
    auc_rows[[paste(sp$key, m)]] <- data.frame(key = sp$key, model = m, time_years = tt, AUC = auc, AUC_lo = ci[, 1], AUC_hi = ci[, 2], se = se, n = nrow(d), iid = use_iid)
  }
  message("  timeROC done ", format(Sys.time()))
  # PH
  f0 <- coxph(Surv(OS_YEARS, OS_STATUS) ~ score, data = d, ties = "efron")
  f1 <- coxph(Surv(OS_YEARS, OS_STATUS) ~ score + class, data = d, ties = "efron")
  ph <- bind_rows(ph_check(f0, paste(sp$key, "score alone")), ph_check(f1, paste(sp$key, "score + MARCS")))
  ph$key <- sp$key
  ph_rows[[sp$key]] <- ph
  # RMST at 2 and 5 y per class (model-free, KM-based), reported when PH is violated
  for (tau in c(2, 5)) {
    ks <- km_summary(d, "class", times = tau, tau = tau)
    ref <- ks[ks$group == "TP53-complex", ]
    if (nrow(ref) == 1) {
      ks$rmst_diff_vs_TP53 <- ks$rmest - ref$rmest
      ks$rmst_diff_se <- sqrt(ks$rmest_se^2 + ref$rmest_se^2)
      ks$rmst_diff_lo <- ks$rmst_diff_vs_TP53 - 1.96 * ks$rmst_diff_se
      ks$rmst_diff_hi <- ks$rmst_diff_vs_TP53 + 1.96 * ks$rmst_diff_se
    }
    ks$key <- sp$key; ks$tau <- tau
    rmst_rows[[paste(sp$key, tau)]] <- ks
  }
  # IDI / continuous NRI at 2 y (survIDINRI::IDI.INF, Uno 2013), 300 perturbations
  if (sp$key != "POOLED_7140") {
    X0 <- model.matrix(~ score, d)[, -1, drop = FALSE]
    X1 <- model.matrix(~ score + class, d)[, -1, drop = FALSE]
    set.seed(20261102)
    res <- try(IDI.INF(indata = data.frame(d$OS_YEARS, d$OS_STATUS), covs0 = X0, covs1 = X1, t0 = 2, npert = 300, seed1 = 20261102), silent = TRUE)
    if (!inherits(res, "try-error")) {
      s <- rbind(res$m1, res$m2, res$m3)
      idi_rows[[sp$key]] <- data.frame(key = sp$key, n = nrow(d), t0 = 2, measure = c("IDI", "continuous NRI", "median improvement"),
                                       estimate = s[, 1], lo = s[, 2], hi = s[, 3], p = s[, 4], npert = 300)
    } else {
      idi_rows[[sp$key]] <- data.frame(key = sp$key, n = nrow(d), t0 = 2, measure = c("IDI", "continuous NRI", "median improvement"), estimate = NA, lo = NA, hi = NA, p = NA, npert = 300)
    }
    message("  IDI done ", format(Sys.time()))
  }
  saveRDS(list(lrt = lrt_rows[[sp$key]], boot_c = boot_c_rows[[sp$key]], boot_d = boot_d_rows[[sp$key]], cv = cv_rows[[sp$key]],
               auc = auc_rows[grep(paste0("^", sp$key, " "), names(auc_rows))], ph = ph_rows[[sp$key]], idi = idi_rows[[sp$key]],
               rmst = rmst_rows[grep(paste0("^", sp$key, " "), names(rmst_rows))], absent = absent_rows[[sp$key]]), cache)
}

lrt_tbl <- bind_rows(lrt_rows); write_tbl(lrt_tbl, "A2_added_value_LRT_AIC_cindex.csv")
boot_c <- bind_rows(boot_c_rows); write_tbl(boot_c, "A2_bootstrap_cindex.csv")
boot_d <- bind_rows(boot_d_rows); write_tbl(boot_d, "A2_bootstrap_delta_cindex.csv")
cv_tbl <- bind_rows(cv_rows); write_tbl(cv_tbl, "A2_cv_cindex.csv")
auc_tbl <- bind_rows(auc_rows); write_tbl(auc_tbl, "A2_timeROC_AUC.csv")
ph_tbl <- bind_rows(ph_rows); write_tbl(ph_tbl, "A2_cox_zph.csv")
idi_tbl <- bind_rows(idi_rows); write_tbl(idi_tbl, "A2_IDI_NRI_2y.csv")
rmst_tbl <- bind_rows(rmst_rows); write_tbl(rmst_tbl, "A2_RMST_by_class_within_subsets.csv")
absent_tbl <- bind_rows(absent_rows); write_tbl(absent_tbl, "A2_classes_present_per_model.csv")

# -----------------------------------------------------------------------------
# Published-number reconciliation: S6 (27 Oct) and the May run (cindex_summary.csv)
# -----------------------------------------------------------------------------
s6 <- data.frame(key = c("AML_ELN2022_3217", "AML_ELN2024_324", "MDS_IPSSMcat_2201", "MDS_IPSSMcont_2201", "MDS_IPSSMcont_2902"),
                 s6_n = c(3217, 324, 2201, 2201, 2902), s6_c_base = c(0.612, 0.574, 0.736, 0.749, 0.746), s6_c_ext = c(0.637, 0.592, 0.744, 0.750, 0.747),
                 s6_chisq = c(155.3, 9.4, 33.8, 10.5, 13.9), s6_df = c(8, 8, 7, 7, 7), s6_p = c(1.5e-29, 0.308, 1.8e-5, 0.164, 0.052), s6_dAIC = c(139.3, -6.6, 19.8, -3.5, -0.07))
rec <- lrt_tbl %>% filter(direction == "score -> score + MARCS") %>% select(key, n, events, LRT_chisq, LRT_df, LRT_p, delta_AIC, c_base, c_ext, delta_c) %>%
  left_join(s6, by = "key")
write_tbl(rec, "A2_S6_reconciliation.csv")

# May run: AML (ELN2022 subset) n=4,110, c 0.5995 -> 0.6469, LR 312.5  -> Use_ELN2022 (all AML-flagged incl. Bernard/Kewan AML, no ELN2024 removal)
may_d <- master[master$Use_ELN2022 & !is.na(master$ELN2022_plot), ]
may_d$score <- factor(may_d$ELN2022_plot, levels = ELN_LEVELS)
may <- cox_lrt(may_d, "score", "class", label = "May run: Use_ELN2022 (master), ELN2022_plot proxy, all cohorts")
may$key <- "MAY_AML_ELN2022_UseELN2022"
may2_d <- master[master$is_AML_flag & !is.na(master$ELN2022_plot), ]; may2_d$score <- factor(may2_d$ELN2022_plot, levels = ELN_LEVELS)
may2 <- cox_lrt(may2_d, "score", "class", label = "all AML-flagged with ELN2022 proxy (4,116)"); may2$key <- "AML_ELN2022_4116"
may3_d <- master[master$is_AML_flag & master$cohort == "Tazi" & !is.na(master$ELN2022_plot), ]; may3_d$score <- factor(may3_d$ELN2022_plot, levels = ELN_LEVELS)
may3 <- cox_lrt(may3_d, "score", "class", label = "Tazi AML-flagged incl. the 324 ELN2024 patients (3,420)"); may3$key <- "AML_ELN2022_Tazi_3420"
may_tbl <- bind_rows(may, may2, may3)
may_tbl$may_csv <- c("cindex_summary.csv: n=4,110, 0.5995 -> 0.6469; added_value_LRT_AIC.csv LR=312.5", "", "")
write_tbl(may_tbl, "A2_May_run_reconciliation.csv")

# -----------------------------------------------------------------------------
# Freeze headline numbers
# -----------------------------------------------------------------------------
fz <- function(key, row_key, subset_label) {
  r <- rec[rec$key == row_key, ]
  bcc <- boot_c[boot_c$key == row_key, ]; bd <- boot_d[boot_d$key == row_key & boot_d$model_a == "score" & boot_d$model_b == "both", ]
  freeze(paste0(key, "_n"), r$n, n = r$n, events = r$events, subset = subset_label, script = SCRIPT)
  freeze(paste0(key, "_LRT_chisq"), r$LRT_chisq, n = r$n, events = r$events, subset = subset_label, script = SCRIPT, note = sprintf("df=%d", r$LRT_df))
  freeze(paste0(key, "_LRT_df"), r$LRT_df, n = r$n, script = SCRIPT)
  freeze(paste0(key, "_LRT_p"), r$LRT_p, n = r$n, script = SCRIPT)
  freeze(paste0(key, "_delta_AIC"), r$delta_AIC, n = r$n, script = SCRIPT, note = "AIC(score alone) - AIC(score + MARCS); positive favors MARCS")
  freeze(paste0(key, "_c_score"), r$c_base, n = r$n, script = SCRIPT, note = sprintf("bootstrap 95%% CI %.4f-%.4f (B=%d)", bcc$c_boot_lo[bcc$model == "score"], bcc$c_boot_hi[bcc$model == "score"], B))
  freeze(paste0(key, "_c_score_plus_marcs"), r$c_ext, n = r$n, script = SCRIPT, note = sprintf("bootstrap 95%% CI %.4f-%.4f", bcc$c_boot_lo[bcc$model == "both"], bcc$c_boot_hi[bcc$model == "both"]))
  freeze(paste0(key, "_c_marcs_alone"), bcc$c_apparent[bcc$model == "marcs"], n = r$n, script = SCRIPT, note = sprintf("bootstrap 95%% CI %.4f-%.4f", bcc$c_boot_lo[bcc$model == "marcs"], bcc$c_boot_hi[bcc$model == "marcs"]))
  freeze(paste0(key, "_delta_c"), r$delta_c, n = r$n, script = SCRIPT, note = sprintf("bootstrap 95%% CI %.4f to %.4f", bd$delta_lo, bd$delta_hi))
  freeze(paste0(key, "_delta_c_lo"), bd$delta_lo, n = r$n, script = SCRIPT); freeze(paste0(key, "_delta_c_hi"), bd$delta_hi, n = r$n, script = SCRIPT)
  cvr <- cv_tbl[cv_tbl$key == row_key, ]
  freeze(paste0(key, "_cv_c_score"), cvr$cv_c_mean[cvr$model == "score"], n = r$n, script = SCRIPT, note = "10-fold CV x5, mean")
  freeze(paste0(key, "_cv_c_marcs"), cvr$cv_c_mean[cvr$model == "marcs"], n = r$n, script = SCRIPT, note = "10-fold CV x5, mean (class labels fixed; clustering not refit)")
  freeze(paste0(key, "_cv_c_both"), cvr$cv_c_mean[cvr$model == "both"], n = r$n, script = SCRIPT, note = "10-fold CV x5, mean")
}
fz("AV_AML_ELN2022", "AML_ELN2022_3217", "ELN-eligible (PD id | WHO2016 AML) & not ELN2024-scored & is_AML_flag; ELN2022_plot proxy")
fz("AV_AML_ELN2022_fig4denom", "AML_ELN2022_3311", "ELN-eligible & not ELN2024-scored (3,311), eln2022_fig4")
fz("AV_AML_ELN2024", "AML_ELN2024_324", "324 AML-flagged patients_3scores patients, ELN2024 LI categories")
fz("AV_MDS_IPSSMcat_2201", "MDS_IPSSMcat_2201", "Bernard, !is_AML_flag, IPSSM_risk & IPSSM_score non-NA")
fz("AV_MDS_IPSSMcont_2201", "MDS_IPSSMcont_2201", "same 2,201")
fz("AV_MDS_IPSSMcat_2902", "MDS_IPSSMcat_2902", "Bernard + Kewan, !is_AML_flag, IPSSM_risk & IPSSM_score non-NA")
fz("AV_MDS_IPSSMcont_2902", "MDS_IPSSMcont_2902", "same 2,902")
fz("AV_POOLED_7140", "POOLED_7140", "RiskStrat_final != IPSSM_NA (12-level pooled annotation)")
for (k in absent_tbl$key) freeze(paste0("classes_absent_", k), absent_tbl$classes_absent[absent_tbl$key == k], n = absent_tbl$n[absent_tbl$key == k], script = SCRIPT, note = absent_tbl$class_counts[absent_tbl$key == k])
for (i in seq_len(nrow(idi_tbl))) freeze(sprintf("IDI_NRI_%s_%s", idi_tbl$key[i], gsub(" ", "_", idi_tbl$measure[i])), idi_tbl$estimate[i], n = idi_tbl$n[i], script = SCRIPT,
                                         note = sprintf("95%% CI %.4f to %.4f, p=%.3g (t0=2y, IDI.INF, 300 perturbations)", idi_tbl$lo[i], idi_tbl$hi[i], idi_tbl$p[i]))
message("A2 done")
