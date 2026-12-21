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
# C4_lfs_cif.R — replaces "PFS" everywhere (IWG-PM, n = 2,281)
#   LFS = death or AML transformation (LFS_YEARS / LFS_STATUS; 1,173 events = 360 AML + 813 deaths without AML)
#   CIF of AML transformation with death as competing risk (Aalen-Johansen; Gray's test; Fine-Gray; cause-specific Cox)
#   (a) by class; (b) within IPSS-M strata (pooled VH+H 769, L+VL 994, individual strata; ICC MDS/AML-only VH/H);
#   (c) within treatment groups (IWG-PM intensive / non-intensive / untreated; >=20 per class per panel, Fig 6 rule)
#   + old PFS values recomputed side by side
source(file.path(MARCS_ROOT, "pipeline/class_analyses/C0v3_setup_labels.R"))
suppressPackageStartupMessages(library(cmprsk))
S <- "D1_rerun_v3:v3_C4_lfs_cif.R"
b <- master[master$cohort == "Bernard", ]
stopifnot(nrow(b) == 2281)
ON <- list(); on <- function(item, old, new, n = NA, note = "") ON[[length(ON) + 1]] <<- data.frame(item = item, old = as.character(old), new = as.character(new), n = as.character(n), source_script = S, note = note)
cif_at <- function(d, times = c(2, 5), grp = "class") {
  d$g <- droplevels(factor(d[[grp]]))
  sf <- survfit(Surv(cr_time, factor(cr_status, 0:2, c("cens", "AML", "death"))) ~ g, data = d)
  out <- bind_rows(lapply(times, function(tt) { s <- summary(sf, times = tt, extend = TRUE)
    st <- sub("^g=", "", as.character(s$strata)); j <- which(s$states == "AML")
    data.frame(group = st, time = tt, cif_AML = s$pstate[, j], lo = s$lower[, j], hi = s$upper[, j]) }))
  tidyr::pivot_wider(out, names_from = time, values_from = c(cif_AML, lo, hi), names_prefix = "y")
}
gray_test <- function(d, grp = "class", min_n = 0) {
  d <- d[!is.na(d[[grp]]), ]; d$g <- droplevels(factor(d[[grp]]))
  if (min_n > 0) { k <- names(which(table(d$g) >= min_n)); d <- d[d$g %in% k, ]; d$g <- droplevels(d$g) }
  if (nlevels(d$g) < 2 || sum(d$cr_status == 1) == 0) return(data.frame(n = nrow(d), aml = sum(d$cr_status == 1), k = nlevels(d$g), gray_stat = NA, gray_df = NA, gray_p = NA))
  ci <- cuminc(d$cr_time, d$cr_status, group = d$g, cencode = 0)
  data.frame(n = nrow(d), aml = sum(d$cr_status == 1), k = nlevels(d$g), gray_stat = ci$Tests[1, "stat"], gray_df = ci$Tests[1, "df"], gray_p = ci$Tests[1, "pv"])
}

# ---------------- (a) by class ----------------
km_os  <- km_summary(b, "class", times = c(2, 5))
km_lfs <- km_summary(b, "class", "LFS_YEARS", "LFS_STATUS", times = c(2, 5))
km_pfs <- km_summary(b, "class", "PFS_YEARS", "PFS_STATUS", times = c(2, 5))   # OLD (death-censored) for comparison
cif <- cif_at(b)
tab <- km_lfs %>% select(group, n, LFS_events = events, LFS_median = median, LFS_median_lo = median_lo, LFS_median_hi = median_hi, LFS_2y = surv_2y, LFS_5y = surv_5y) %>%
  left_join(km_os %>% select(group, OS_events = events, OS_median = median, OS_5y = surv_5y), by = "group") %>%
  left_join(km_pfs %>% select(group, OLD_PFS_events = events, OLD_PFS_median = median, OLD_PFS_5y = surv_5y), by = "group") %>%
  left_join(cif, by = "group")
ev <- b %>% group_by(group = as.character(class)) %>% summarise(AML_transf = sum(cr_status == 1), death_noAML = sum(cr_status == 2), censored = sum(cr_status == 0), .groups = "drop")
tab <- tab %>% left_join(ev, by = "group")
write_tbl(tab, "v3_C4_LFS_CIF_OS_by_class_IWGPM.csv")
glob <- rbind(cbind(endpoint = "LFS", scope = "all 9 classes", logrank(b, "class", "LFS_YEARS", "LFS_STATUS")),
              cbind(endpoint = "LFS", scope = "classes n>=40 (old Fig 2b rule)", logrank(b, "class", "LFS_YEARS", "LFS_STATUS", min_n = 40)),
              cbind(endpoint = "OLD PFS (death censored)", scope = "all 9 classes", logrank(b, "class", "PFS_YEARS", "PFS_STATUS")),
              cbind(endpoint = "OS (IWG-PM)", scope = "all 9 classes", logrank(b, "class")))
write_tbl(glob, "v3_C4_global_tests_IWGPM.csv")
g9 <- gray_test(b); g40 <- gray_test(b, min_n = 40)
write_tbl(rbind(cbind(scope = "all 9 classes", g9), cbind(scope = "classes n>=40", g40)), "v3_C4_CIF_gray_by_class_IWGPM.csv")
# Fine-Gray and cause-specific Cox, classes n>=40, reference = oligomutated, adjusted for age
bk <- b[b$class %in% names(which(table(b$class) >= 40)), ]; bk$class <- relevel(droplevels(bk$class), ref = "oligomutated MDS/AML")
X <- model.matrix(~ class + AGE, bk)[, -1]
fg <- crr(bk$cr_time, bk$cr_status, cov1 = X, failcode = 1, cencode = 0); sfg <- summary(fg)
fg0 <- crr(bk$cr_time, bk$cr_status, cov1 = model.matrix(~ AGE, bk)[, -1, drop = FALSE], failcode = 1, cencode = 0)
cs <- coxph(Surv(cr_time, cr_status == 1) ~ class + AGE, bk); scs <- summary(cs)
cs_d <- coxph(Surv(cr_time, cr_status == 2) ~ class + AGE, bk); scsd <- summary(cs_d)
lf <- coxph(Surv(LFS_YEARS, LFS_STATUS) ~ class + AGE, bk); slf <- summary(lf)
hr <- bind_rows(
  data.frame(model = "Fine-Gray subdistribution HR, AML transformation (+age)", term = rownames(sfg$conf.int), HR = sfg$conf.int[, 1], lo = sfg$conf.int[, 3], hi = sfg$conf.int[, 4], p = sfg$coef[, 5]),
  data.frame(model = "Cause-specific HR, AML transformation (+age)", term = rownames(scs$conf.int), HR = scs$conf.int[, 1], lo = scs$conf.int[, 3], hi = scs$conf.int[, 4], p = scs$coefficients[, 5]),
  data.frame(model = "Cause-specific HR, death without AML (+age)", term = rownames(scsd$conf.int), HR = scsd$conf.int[, 1], lo = scsd$conf.int[, 3], hi = scsd$conf.int[, 4], p = scsd$coefficients[, 5]),
  data.frame(model = "LFS Cox HR (+age)", term = rownames(slf$conf.int), HR = slf$conf.int[, 1], lo = slf$conf.int[, 3], hi = slf$conf.int[, 4], p = slf$coefficients[, 5]))
hr$n <- nrow(bk); hr$ref <- "oligomutated MDS/AML"
write_tbl(hr, "v3_C4_FineGray_causeSpecific_LFS_HR_IWGPM.csv")
fg_lrt <- 2 * (fg$loglik - fg0$loglik); fg_p <- pchisq(fg_lrt, nlevels(bk$class) - 1, lower.tail = FALSE)
freeze("v3_C4_LFS_events", sum(b$LFS_STATUS), n = 2281, subset = "IWG-PM", script = S, note = "360 AML transformations + 813 deaths without AML")
freeze("v3_C4_LFS_logrank_9class_p", glob$p[1], n = glob$n[1], events = glob$events[1], subset = "IWG-PM, 9 classes", script = S, note = sprintf("chisq %.1f; n>=40 classes chisq %.1f P=%s (n=%d)", glob$chisq[1], glob$chisq[2], fmt_p(glob$p[2]), glob$n[2]))
freeze("v3_C4_CIF_gray_9class_p", g9$gray_p, n = g9$n, events = g9$aml, subset = "IWG-PM, 9 classes", script = S, note = sprintf("stat %.1f df %d; n>=40: P=%s; Fine-Gray class LRT chisq %.1f P=%s", g9$gray_stat, g9$gray_df, fmt_p(g40$gray_p), fg_lrt, fmt_p(fg_p)))
for (i in seq_len(nrow(tab))) {
  freeze(paste0("v3_C4_LFS_median_", CLASS_SHORT[tab$group[i]]), tab$LFS_median[i], n = tab$n[i], events = tab$LFS_events[i], subset = "IWG-PM", script = S,
         note = sprintf("95%% CI %.2f-%.2f; 5y LFS %.3f; 5y CIF AML %.3f; old PFS median %s", tab$LFS_median_lo[i], tab$LFS_median_hi[i], tab$LFS_5y[i], tab$cif_AML_y5[i], format(tab$OLD_PFS_median[i])))
  on(sprintf("IWG-PM %s: median old 'PFS' -> median LFS (y); 5-y CIF of AML", CLASS_SHORT[tab$group[i]]), sprintf("%s (n=%d, %d events)", ifelse(is.na(tab$OLD_PFS_median[i]), "NR", sprintf("%.2f", tab$OLD_PFS_median[i])), tab$n[i], tab$OLD_PFS_events[i]),
     sprintf("LFS %.2f (%.2f-%.2f), %d events; 5-y CIF AML %.1f%% (%.1f-%.1f)", tab$LFS_median[i], tab$LFS_median_lo[i], ifelse(is.na(tab$LFS_median_hi[i]), NA, tab$LFS_median_hi[i]), tab$LFS_events[i], 100 * tab$cif_AML_y5[i], 100 * tab$lo_y5[i], 100 * tab$hi_y5[i]), tab$n[i])
}
on("IWG-PM PFS/LFS events", "360 'PFS' events (death censored)", "LFS 1,173 events (360 AML + 813 deaths without AML)", 2281)
on("Class differences in IWG-PM (9 classes)", sprintf("PFS log-rank chisq %.0f, P = %s", glob$chisq[3], fmt_p(glob$p[3])),
   sprintf("LFS log-rank chisq %.0f, P = %s; CIF of AML Gray chisq %.0f, P = %s; Fine-Gray class P = %s", glob$chisq[1], fmt_p(glob$p[1]), g9$gray_stat, fmt_p(g9$gray_p), fmt_p(fg_p)), 2281)

# ---------------- (b) within IPSS-M strata (IWG-PM matrix category, as old Fig 4 / Supp Fig 9-11) ----------------
ip <- b[!is.na(b$ipssm_bernard_matrix), ]
strata <- list("Very-High + High" = c("IPSSM_Very-High", "IPSSM_High"), "Low + Very-Low" = c("IPSSM_Low", "IPSSM_Very-Low"))
for (lv in IPSSM_LEVELS) strata[[sub("IPSSM_", "", lv)]] <- lv
ws <- bind_rows(lapply(names(strata), function(nm) {
  d <- ip[ip$ipssm_bernard_matrix %in% strata[[nm]], ]
  dm <- d[d$ICC22s %in% c("MDS/AML-MR-Gen", "MDS/AML-MR-Cyto", "MDS/AML-TP53", "MDS/AML-NOS"), ]
  dmo <- d[grepl("^MDS/AML", d$ICC_27), ]
  row <- function(dd, pop) {
    lfs <- logrank(dd, "class", "LFS_YEARS", "LFS_STATUS", min_n = 10); pfs <- logrank(dd, "class", "PFS_YEARS", "PFS_STATUS", min_n = 10); g <- gray_test(dd, min_n = 10)
    adj <- tryCatch({ dd2 <- dd[dd$class %in% names(which(table(dd$class) >= 10)), ]; dd2$class <- droplevels(dd2$class)
      if (nlevels(dd2$class) < 2) NA else { f0 <- coxph(Surv(LFS_YEARS, LFS_STATUS) ~ AGE, dd2); f1 <- coxph(Surv(LFS_YEARS, LFS_STATUS) ~ class + AGE, dd2)
      pchisq(2 * (f1$loglik[2] - f0$loglik[2]), length(coef(f1)) - 1, lower.tail = FALSE) } }, error = function(e) NA)
    data.frame(stratum = nm, population = pop, n_total = nrow(dd), n_displayed = lfs$n, k_displayed = lfs$k,
               LFS_events = lfs$events, LFS_p = lfs$p, LFS_age_adj_p = adj, AML_events = g$aml, CIF_gray_p = g$gray_p, OLD_PFS_events = pfs$events, OLD_PFS_p = pfs$p)
  }
  rbind(row(d, "all IWG-PM in stratum"), row(dm, "ICC MDS/AML (new labels) in stratum"), row(dmo, "ICC MDS/AML (OLD ICC_27) in stratum"))
}))
ws$LFS_holm_6strata <- NA; i6 <- ws$population == "all IWG-PM in stratum" & ws$stratum %in% sub("IPSSM_", "", IPSSM_LEVELS); ws$LFS_holm_6strata[i6] <- p.adjust(ws$LFS_p[i6], "holm")
write_tbl(ws, "v3_C4_within_IPSSM_strata_LFS_CIF.csv")
for (i in which(ws$population != "ICC MDS/AML (OLD ICC_27) in stratum")) {
  key <- paste0("v3_C4_WS_", gsub("[^A-Za-z]", "", ws$stratum[i]), ifelse(grepl("^all", ws$population[i]), "", "_MDSAML"))
  freeze(key, ws$LFS_p[i], n = ws$n_displayed[i], events = ws$LFS_events[i], subset = paste(ws$stratum[i], ws$population[i]), script = S,
         note = sprintf("LFS log-rank displayed classes (n>=10); CIF Gray P=%s (%d AML); old PFS P=%s", fmt_p(ws$CIF_gray_p[i]), ws$AML_events[i], fmt_p(ws$OLD_PFS_p[i])))
  oldrow <- if (grepl("^all", ws$population[i])) ws[i, ] else ws[ws$stratum == ws$stratum[i] & ws$population == "ICC MDS/AML (OLD ICC_27) in stratum", ]
  on(sprintf("Within IPSS-M %s (%s): class effect", ws$stratum[i], ws$population[i]), sprintf("PFS P = %s (n = %d)", fmt_p(oldrow$OLD_PFS_p), oldrow$n_displayed),
     sprintf("LFS P = %s (n = %d, %d events); CIF of AML Gray P = %s (%d AML)", fmt_p(ws$LFS_p[i]), ws$n_displayed[i], ws$LFS_events[i], fmt_p(ws$CIF_gray_p[i]), ws$AML_events[i]), ws$n_displayed[i])
}
# per-class LFS within the pooled strata (figure data)
ws_km <- bind_rows(lapply(c("Very-High + High", "Low + Very-Low"), function(nm) cbind(stratum = nm, km_summary(ip[ip$ipssm_bernard_matrix %in% strata[[nm]], ], "class", "LFS_YEARS", "LFS_STATUS"))))
write_tbl(ws_km, "v3_C4_within_IPSSM_pooled_LFS_KM.csv")

# ---------------- (c) within treatment groups (IWG-PM) ----------------
tg <- b[!is.na(b$TG), ]
tw <- bind_rows(lapply(levels(tg$TG), function(t) { d <- tg[tg$TG == t, ]
  lfs <- logrank(d, "class", "LFS_YEARS", "LFS_STATUS", min_n = 20); pfs <- logrank(d, "class", "PFS_YEARS", "PFS_STATUS", min_n = 20); os <- logrank(d, "class", min_n = 20); g <- gray_test(d, min_n = 20)
  data.frame(treatment = t, n_total = nrow(d), n_displayed = lfs$n, k = lfs$k, LFS_events = lfs$events, LFS_p = lfs$p, OS_p = os$p, AML_events = g$aml, CIF_gray_p = g$gray_p, OLD_PFS_events = pfs$events, OLD_PFS_p = pfs$p) }))
write_tbl(tw, "v3_C4_within_treatment_LFS_CIF_IWGPM.csv")
for (i in seq_len(nrow(tw))) {
  freeze(paste0("v3_C4_TG_", gsub("[^A-Za-z]", "", tw$treatment[i]), "_LFS_p"), tw$LFS_p[i], n = tw$n_displayed[i], events = tw$LFS_events[i], subset = paste("IWG-PM", tw$treatment[i]), script = S,
         note = sprintf("k=%d classes (>=20); CIF Gray P=%s (%d AML); old PFS P=%s", tw$k[i], fmt_p(tw$CIF_gray_p[i]), tw$AML_events[i], fmt_p(tw$OLD_PFS_p[i])))
  on(sprintf("IWG-PM %s: class effect", tw$treatment[i]), sprintf("PFS P = %s (n = %d)", fmt_p(tw$OLD_PFS_p[i]), tw$n_displayed[i]),
     sprintf("LFS P = %s (n = %d, %d events, %d classes); CIF of AML Gray P = %s (%d AML)", fmt_p(tw$LFS_p[i]), tw$n_displayed[i], tw$LFS_events[i], tw$k[i], fmt_p(tw$CIF_gray_p[i]), tw$AML_events[i]), tw$n_displayed[i])
}
tw_km <- bind_rows(lapply(levels(tg$TG), function(t) cbind(treatment = t, km_summary(tg[tg$TG == t, ], "class", "LFS_YEARS", "LFS_STATUS"))))
write_tbl(tw_km, "v3_C4_within_treatment_LFS_KM_IWGPM.csv")
write_tbl(bind_rows(ON), "v3_C4_old_to_new_numbers.csv")
print(tab[, c("group", "n", "LFS_events", "LFS_median", "LFS_5y", "OLD_PFS_median", "cif_AML_y5", "AML_transf", "death_noAML")]); print(glob); print(g9); print(ws[, c("stratum", "population", "n_displayed", "LFS_p", "CIF_gray_p", "OLD_PFS_p")]); print(tw)
