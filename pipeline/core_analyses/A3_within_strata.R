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
# A3_within_strata.R — OS/PFS by MARCS class within ELN2022 and IPSS-M strata:
# log-rank (all classes and "displayed" classes as in the figure code), n per class,
# Holm adjustment, and adjusted Cox models (age, sex, cohort, treatment) per stratum.
source(file.path(MARCS_ROOT, "pipeline/core_analyses/00_setup.R"))
SCRIPT <- "A3_within_strata.R"

# -----------------------------------------------------------------------------
# Strata definitions
# -----------------------------------------------------------------------------
strata_defs <- list()
add_stratum <- function(id, family, df, label, endpoint = "OS", figure = "") strata_defs[[id]] <<- list(id = id, family = family, df = df, label = label, endpoint = endpoint, figure = figure)
# ELN2022 — Fig-4 definition (3,311; proxy) and Table-1 definition (RiskStrat_final)
for (lv in ELN_LEVELS) {
  add_stratum(paste0("ELN2022_fig4_", lv), "ELN2022 (old Fig 4 / Supp Fig 9 definition, n=3,311)", master[!is.na(master$eln2022_fig4) & master$eln2022_fig4 == lv, ], lv, figure = "old Fig 4a-c / new Supp Fig 9")
  add_stratum(paste0("ELN2022_table1_", lv), "ELN2022 (Table 1 definition, RiskStrat_final, n=3,311)", master[!is.na(master$eln2022_table1) & master$eln2022_table1 == lv, ], lv)
  add_stratum(paste0("ELN2022_s6_", lv), "ELN2022 (S6 definition, is_AML_flag, n=3,217)", master[!is.na(master$eln2022_s6) & master$eln2022_s6 == lv, ], lv)
}
# IPSS-M individual categories — Bernard matrix (old Supp Fig 8 / new Supp Fig 10) and Table-1 definition (incl. Kewan)
for (lv in IPSSM_LEVELS) {
  add_stratum(paste0("IPSSM_bernard_", lv), "IPSS-M individual, Bernard matrix category (old Supp Fig 8, n=2,241)", master[!is.na(master$ipssm_bernard_matrix) & master$ipssm_bernard_matrix == lv, ], lv, figure = "old Supp Fig 8 / new Supp Fig 10")
  add_stratum(paste0("IPSSM_table1_", lv), "IPSS-M individual, Table-1 definition incl. Kewan (n=3,477)", master[!is.na(master$ipssm_table1) & master$ipssm_table1 == lv, ], lv)
}
add_stratum("IPSSM_pooled_VH_H_table1", "IPSS-M pooled, Table-1 definition incl. Kewan", master[!is.na(master$ipssm_table1) & master$ipssm_table1 %in% c("IPSSM_Very-High", "IPSSM_High"), ], "Very-High + High (n=1,142)", figure = "old Fig 4d")
add_stratum("IPSSM_pooled_L_VL_table1", "IPSS-M pooled, Table-1 definition incl. Kewan", master[!is.na(master$ipssm_table1) & master$ipssm_table1 %in% c("IPSSM_Low", "IPSSM_Very-Low"), ], "Low + Very-Low (n=1,619)")
add_stratum("IPSSM_pooled_VH_H_bernard", "IPSS-M pooled, Bernard only", master[!is.na(master$ipssm_bernard_matrix) & master$ipssm_bernard_matrix %in% c("IPSSM_Very-High", "IPSSM_High"), ], "Very-High + High (n=769)", figure = "old Fig 4e (PFS)")
add_stratum("IPSSM_pooled_L_VL_bernard", "IPSS-M pooled, Bernard only", master[!is.na(master$ipssm_bernard_matrix) & master$ipssm_bernard_matrix %in% c("IPSSM_Low", "IPSSM_Very-Low"), ], "Low + Very-Low (n=994)", figure = "old Fig 4f (PFS)")
# ICC MDS/AML subset within IPSS-M strata (the population of old Supp Fig 9 / new Supp Fig 11 PFS panels, n=189/63)
mdsaml <- master[grepl("MDS/AML", master$ICC_preferred), ]
for (lv in c("IPSSM_Very-High", "IPSSM_High", "IPSSM_Moderate-High", "IPSSM_Moderate-Low", "IPSSM_Low", "IPSSM_Very-Low")) {
  add_stratum(paste0("IPSSM_MDSAML_", lv), "IPSS-M individual, ICC MDS/AML patients only (old Supp Fig 9 / new Supp Fig 11)", mdsaml[!is.na(mdsaml$ipssm_cat) & mdsaml$ipssm_cat == lv, ], lv, figure = "old Supp Fig 9 / new Supp Fig 11")
}

# -----------------------------------------------------------------------------
# Log-rank per stratum: all classes; displayed classes (>= 10, as fig4_make_panel / build_eln_grid)
# -----------------------------------------------------------------------------
run_logrank <- function(sd, endpoint) {
  df <- sd$df
  if (endpoint == "PFS") df <- df[!is.na(df$PFS_YEARS), ]
  if (nrow(df) == 0) return(NULL)
  tcol <- if (endpoint == "OS") "OS_YEARS" else "PFS_YEARS"; scol <- if (endpoint == "OS") "OS_STATUS" else "PFS_STATUS"
  all <- logrank(df, "class_short", tcol, scol, min_n = 0)
  disp <- logrank(df, "class_short", tcol, scol, min_n = 10)
  cnts <- table(df$class_short)
  data.frame(stratum_id = sd$id, family = sd$family, stratum = sd$label, figure = sd$figure, endpoint = endpoint,
             n_total = nrow(df), events = sum(df[[scol]]),
             n_classes_all = all$k, p_logrank_all_classes = all$p, chisq_all = all$chisq,
             n_displayed_ge10 = disp$n, n_classes_displayed = disp$k, p_logrank_displayed = disp$p, chisq_displayed = disp$chisq,
             class_counts = paste(paste0(names(cnts), "=", as.integer(cnts)), collapse = "; "), stringsAsFactors = FALSE)
}
lr <- bind_rows(c(unname(lapply(strata_defs, run_logrank, endpoint = "OS")), unname(lapply(strata_defs, run_logrank, endpoint = "PFS"))))
# Holm within families (per endpoint) — the family = all strata of one definition
lr <- lr %>% group_by(family, endpoint) %>% mutate(p_holm_all_classes = holm_na(p_logrank_all_classes), p_holm_displayed = holm_na(p_logrank_displayed)) %>% ungroup()
write_tbl(lr, "A3_within_strata_logrank.csv")

# Per-class n / events / median within each stratum (OS and PFS)
pc <- bind_rows(unname(lapply(strata_defs, function(sd) {
  out <- list()
  for (ep in c("OS", "PFS")) {
    df <- sd$df; if (ep == "PFS") df <- df[!is.na(df$PFS_YEARS), ]
    if (nrow(df) == 0) next
    tcol <- if (ep == "OS") "OS_YEARS" else "PFS_YEARS"; scol <- if (ep == "OS") "OS_STATUS" else "PFS_STATUS"
    ks <- km_summary(df, "class_short", tcol, scol, times = c(2, 5), tau = 5)
    ks$stratum_id <- sd$id; ks$family <- sd$family; ks$stratum <- sd$label; ks$endpoint <- ep
    out[[ep]] <- ks
  }
  bind_rows(out)
})))
write_tbl(pc, "A3_within_strata_per_class_KM.csv")

# -----------------------------------------------------------------------------
# Adjusted Cox within strata: class + age + sex + cohort (+ treatment where available)
# -----------------------------------------------------------------------------
adj <- bind_rows(unname(lapply(strata_defs, function(sd) {
  df <- sd$df
  df$class <- droplevels(df$class)
  if (nlevels(df$class) < 2 || nrow(df) < 50) return(NULL)
  out <- list()
  # (a) unadjusted class LRT
  f0 <- coxph(Surv(OS_YEARS, OS_STATUS) ~ 1, data = df); f1 <- coxph(Surv(OS_YEARS, OS_STATUS) ~ class, data = df)
  out$unadj <- data.frame(model = "class only", n = f1$n, events = f1$nevent, LRT_chisq = 2 * (f1$loglik[2] - f0$loglik[1]), LRT_df = length(coef(f1)), stringsAsFactors = FALSE)
  out$unadj$p <- pchisq(out$unadj$LRT_chisq, out$unadj$LRT_df, lower.tail = FALSE)
  # (b) adjusted for age, sex, cohort
  covs <- "AGE + SEX"
  if (nlevels(droplevels(df$cohort)) > 1) covs <- paste(covs, "+ cohort")
  r <- cox_lrt(df, covs, "class"); out$adj1 <- data.frame(model = paste("class +", covs), n = r$n, events = r$events, LRT_chisq = r$LRT_chisq, LRT_df = r$LRT_df, p = r$LRT_p)
  # (c) additionally treatment (patients with known TG)
  dft <- df[!is.na(df$TG), ]; dft$TG <- droplevels(dft$TG); dft$class <- droplevels(dft$class)
  if (nrow(dft) >= 50 && nlevels(dft$class) > 1) {
    covs2 <- "AGE + SEX"; if (nlevels(droplevels(dft$cohort)) > 1) covs2 <- paste(covs2, "+ cohort"); if (nlevels(dft$TG) > 1) covs2 <- paste(covs2, "+ TG")
    r2 <- cox_lrt(dft, covs2, "class"); out$adj2 <- data.frame(model = paste("class +", covs2, "(treatment-known)"), n = r2$n, events = r2$events, LRT_chisq = r2$LRT_chisq, LRT_df = r2$LRT_df, p = r2$LRT_p)
  }
  res <- bind_rows(out); res$stratum_id <- sd$id; res$family <- sd$family; res$stratum <- sd$label
  res
})))
write_tbl(adj, "A3_within_strata_adjusted_cox.csv")

# Per-class adjusted HRs in ELN2022 intermediate (Fig 4 def) and IPSS-M strata of interest
hr_tbl <- bind_rows(lapply(c("ELN2022_fig4_ELN2022_intermediate", "ELN2022_fig4_ELN2022_adverse", "ELN2022_fig4_ELN2022_favorable", "IPSSM_bernard_IPSSM_Very-High", "IPSSM_bernard_IPSSM_High", "IPSSM_pooled_VH_H_table1"), function(id) {
  df <- strata_defs[[id]]$df; df$class <- droplevels(df$class)
  ref <- names(which.max(table(df$class)))
  df$class <- relevel(df$class, ref = ref)
  covs <- "AGE + SEX"; if (nlevels(droplevels(df$cohort)) > 1) covs <- paste(covs, "+ cohort")
  fit <- coxph(as.formula(paste("Surv(OS_YEARS, OS_STATUS) ~ class +", covs)), data = df)
  s <- summary(fit)$coefficients
  s <- s[grepl("^class", rownames(s)), , drop = FALSE]
  data.frame(stratum_id = id, reference = ref, term = sub("^class", "", rownames(s)), HR = exp(s[, "coef"]),
             HR_lo = exp(s[, "coef"] - 1.96 * s[, "se(coef)"]), HR_hi = exp(s[, "coef"] + 1.96 * s[, "se(coef)"]), p = s[, "Pr(>|z|)"],
             covariates = covs, n = fit$n, events = fit$nevent, stringsAsFactors = FALSE)
}))
write_tbl(hr_tbl, "A3_within_strata_adjusted_HR.csv")

# -----------------------------------------------------------------------------
# PFS availability within ICC MDS/AML subtypes (for the Supp Fig 15 n=604 vs 363 CHECK)
# -----------------------------------------------------------------------------
pfs_av <- master %>% filter(grepl("MDS/AML", ICC_preferred)) %>% group_by(ICC_preferred) %>%
  summarise(n = n(), n_Bernard = sum(cohort == "Bernard"), n_with_PFS = sum(!is.na(PFS_YEARS)), n_Tazi = sum(cohort == "Tazi"), n_Kewan = sum(cohort == "Kewan"), .groups = "drop")
write_tbl(pfs_av, "A3_ICC_MDSAML_PFS_availability.csv")

# -----------------------------------------------------------------------------
# Freeze the headline strata numbers (displayed-class test = figure code; all-class test also given)
# -----------------------------------------------------------------------------
fz <- function(id, ep, key) {
  r <- lr[lr$stratum_id == id & lr$endpoint == ep, ]
  if (nrow(r) == 0) return(invisible())
  freeze(paste0(key, "_n"), r$n_total, n = r$n_total, events = r$events, subset = paste(r$family, r$stratum), script = SCRIPT, note = r$class_counts)
  freeze(paste0(key, "_p_displayed"), r$p_logrank_displayed, n = r$n_displayed_ge10, events = r$events, subset = paste(r$family, r$stratum), script = SCRIPT,
         note = sprintf("log-rank on classes with >=10 patients (k=%d), as in generate_figures.R; Holm (family) %.3g", r$n_classes_displayed, r$p_holm_displayed))
  freeze(paste0(key, "_p_all"), r$p_logrank_all_classes, n = r$n_total, events = r$events, script = SCRIPT, note = sprintf("log-rank on all classes present (k=%d); Holm %.3g", r$n_classes_all, r$p_holm_all_classes))
}
fz("ELN2022_fig4_ELN2022_adverse", "OS", "WS_ELN2022_adverse_OS"); fz("ELN2022_fig4_ELN2022_intermediate", "OS", "WS_ELN2022_intermediate_OS"); fz("ELN2022_fig4_ELN2022_favorable", "OS", "WS_ELN2022_favorable_OS")
fz("IPSSM_pooled_VH_H_table1", "OS", "WS_IPSSM_VH_H_pooled_OS"); fz("IPSSM_pooled_VH_H_bernard", "PFS", "WS_IPSSM_VH_H_pooled_PFS"); fz("IPSSM_pooled_L_VL_bernard", "PFS", "WS_IPSSM_L_VL_pooled_PFS")
for (lv in IPSSM_LEVELS) { fz(paste0("IPSSM_bernard_", lv), "OS", paste0("WS_", lv, "_bernard_OS")); fz(paste0("IPSSM_bernard_", lv), "PFS", paste0("WS_", lv, "_bernard_PFS")); fz(paste0("IPSSM_MDSAML_", lv), "PFS", paste0("WS_", lv, "_MDSAML_PFS")) }
a <- adj[adj$stratum_id == "ELN2022_fig4_ELN2022_intermediate", ]
for (i in seq_len(nrow(a))) freeze(paste0("WS_ELN2022_intermediate_adjusted_p_", i), a$p[i], n = a$n[i], events = a$events[i], script = SCRIPT, note = a$model[i])
message("A3 done")
