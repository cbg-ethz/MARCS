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
# A5_validation.R — Bayer et al. validation cohort: reproduce the published numbers
# (class-only chi2/c; AML/MDS c; ELN2022/IPSS-M +/- MARCS), bootstrap CIs, per-class KM,
# threshold stability (discovery medians in the validation cohort), omitted-class rule.
source(file.path(MARCS_ROOT, "pipeline/core_analyses/00_setup.R"))
SCRIPT <- "A5_validation.R"

aml_data <- readRDS(file.path(PATHS$val_dir, "aml_data.rds"))
risk     <- readRDS(file.path(PATHS$val_dir, "risk_scores.rds"))
os_obj   <- readRDS(file.path(PATHS$val_dir, "os_data.rds"))
assign   <- read.csv(PATHS$val_assign, stringsAsFactors = FALSE)
stopifnot(nrow(aml_data) == 1323, identical(assign$UPI, aml_data$UPI), length(os_obj$time) == 1323)

norm_risk <- function(x) {
  x2 <- trimws(gsub("\\s+", " ", as.character(x)))
  dplyr::case_when(
    grepl("^adverse", x2, ignore.case = TRUE) ~ "ELN2022_adverse",
    grepl("^intermediate", x2, ignore.case = TRUE) ~ "ELN2022_intermediate",
    grepl("^favorable", x2, ignore.case = TRUE) ~ "ELN2022_favorable",
    grepl("^very high", x2, ignore.case = TRUE) ~ "IPSSM_Very-High",
    grepl("^high", x2, ignore.case = TRUE) ~ "IPSSM_High",
    grepl("^moderate high", x2, ignore.case = TRUE) ~ "IPSSM_Moderate-High",
    grepl("^moderate low", x2, ignore.case = TRUE) ~ "IPSSM_Moderate-Low",
    grepl("^very low", x2, ignore.case = TRUE) ~ "IPSSM_Very-Low",
    grepl("^low", x2, ignore.case = TRUE) ~ "IPSSM_Low",
    TRUE ~ NA_character_)
}
v <- data.frame(UPI = aml_data$UPI, Dx = aml_data$Dx, class = factor(assign$Cluster, levels = CLASS_LEVELS),
                age = as.numeric(aml_data$age), sex = factor(aml_data$Gender),
                HB = as.numeric(aml_data$PB_HGB), PLT = as.numeric(aml_data$PB_PLT), WBC = as.numeric(aml_data$PB_WBC), BM_BLASTS = as.numeric(aml_data$BM_Blast),
                risk = norm_risk(risk$risk_scores[match(aml_data$UPI, risk$UPI)]),
                OS_months = as.numeric(os_obj$time), OS_STATUS = as.integer(os_obj$event > 0), stringsAsFactors = FALSE)
v$OS_YEARS <- v$OS_months / 12
v$class_short <- factor(unname(CLASS_SHORT[as.character(v$class)]), levels = unname(CLASS_SHORT))
vm <- v[v$Dx %in% c("AML", "MDS") & !is.na(v$OS_YEARS) & !is.na(v$OS_STATUS), ]
stopifnot(nrow(vm) == 1035, sum(vm$Dx == "AML") == 543, sum(vm$Dx == "MDS") == 492, sum(vm$OS_STATUS) == 639)
vm$class <- droplevels(vm$class)
vm$risk <- factor(vm$risk, levels = c(ELN_LEVELS, IPSSM_LEVELS))
stopifnot(!any(is.na(vm$risk)))
vm$risk_system <- ifelse(grepl("^ELN", vm$risk), "ELN2022", "IPSS-M")
write_tbl(as.data.frame.matrix(table(vm$Dx, vm$risk)), "A5_validation_Dx_by_risk.csv")

# -----------------------------------------------------------------------------
# Published numbers
# -----------------------------------------------------------------------------
fit_cls <- coxph(Surv(OS_YEARS, OS_STATUS) ~ class, data = vm, ties = "efron")
cls_only <- data.frame(model = "class only (n=1,035)", n = fit_cls$n, events = fit_cls$nevent, LRT_chisq = summary(fit_cls)$logtest["test"], df = summary(fit_cls)$logtest["df"],
                       p = summary(fit_cls)$logtest["pvalue"], cindex = concordance(fit_cls)$concordance, c_se = sqrt(concordance(fit_cls)$var), published = "chi2 238.6, 8 df, c 0.666")
sub_c <- bind_rows(lapply(c("AML", "MDS"), function(dx) {
  d <- vm[vm$Dx == dx, ]; d$class <- droplevels(d$class)
  f <- coxph(Surv(OS_YEARS, OS_STATUS) ~ class, data = d, ties = "efron")
  data.frame(model = paste0("class only, ", dx, " (all patients)"), n = f$n, events = f$nevent, LRT_chisq = summary(f)$logtest["test"], df = summary(f)$logtest["df"], p = summary(f)$logtest["pvalue"],
             cindex = concordance(f)$concordance, c_se = sqrt(concordance(f)$var), published = ifelse(dx == "AML", "n=543, 345 deaths, c 0.659", "n=492, 294 deaths, c 0.706"))
}))
# same on the displayed-class subsets (506 / 483) — threshold 25 (validate_marcs_external.R::plot_km)
sub_c25 <- bind_rows(lapply(c("AML", "MDS"), function(dx) {
  d <- vm[vm$Dx == dx, ]; t <- table(d$class); d <- d[d$class %in% names(t)[t >= 25], ]; d$class <- droplevels(d$class)
  f <- coxph(Surv(OS_YEARS, OS_STATUS) ~ class, data = d, ties = "efron")
  data.frame(model = paste0("class only, ", dx, " (classes >= 25 only, as displayed in Fig 5c/d)"), n = f$n, events = f$nevent, LRT_chisq = summary(f)$logtest["test"], df = summary(f)$logtest["df"], p = summary(f)$logtest["pvalue"],
             cindex = concordance(f)$concordance, c_se = sqrt(concordance(f)$var), published = "panel n 506 / 483")
}))
av1 <- cox_lrt(vm, "risk", "class", label = "ELN2022/IPSS-M -> + MARCS"); av2 <- cox_lrt(vm, "class", "risk", label = "MARCS -> + ELN2022/IPSS-M")
av <- bind_rows(av1, av2); av$published <- c("chi2 140.5, dAIC 124.5, c 0.621 -> 0.691", "chi2 55.8, dAIC 39.9, c 0.666 -> 0.691")
write_tbl(bind_rows(cls_only, sub_c, sub_c25), "A5_validation_class_models.csv")
write_tbl(av, "A5_validation_added_value.csv")
# within disease: ELN2022 +/- MARCS in AML, IPSS-M +/- MARCS in MDS (separate systems, as S6)
vm$risk_eln <- factor(ifelse(vm$Dx == "AML" & grepl("^ELN", vm$risk), as.character(vm$risk), NA), levels = ELN_LEVELS)
vm$risk_ipssm <- factor(ifelse(vm$Dx == "MDS" & grepl("^IPSSM", vm$risk), as.character(vm$risk), NA), levels = IPSSM_LEVELS)
av_sep <- bind_rows(cox_lrt(vm[vm$Dx == "AML", ], "risk_eln", "class", label = "validation AML: ELN2022 -> + MARCS"),
                    cox_lrt(vm[vm$Dx == "MDS", ], "risk_ipssm", "class", label = "validation MDS: IPSS-M -> + MARCS"))
write_tbl(av_sep, "A5_validation_added_value_by_system.csv")

# log-rank P (all classes / displayed) and KM per class
lr_all <- bind_rows(
  data.frame(subset = "AML+MDS", logrank(vm, "class_short", min_n = 0), threshold = "all"),
  data.frame(subset = "AML+MDS", logrank(vm, "class_short", min_n = 25), threshold = ">=25"),
  data.frame(subset = "AML", logrank(vm[vm$Dx == "AML", ], "class_short", min_n = 0), threshold = "all"),
  data.frame(subset = "AML", logrank(vm[vm$Dx == "AML", ], "class_short", min_n = 25), threshold = ">=25 (Fig 5c)"),
  data.frame(subset = "MDS", logrank(vm[vm$Dx == "MDS", ], "class_short", min_n = 0), threshold = "all"),
  data.frame(subset = "MDS", logrank(vm[vm$Dx == "MDS", ], "class_short", min_n = 25), threshold = ">=25 (Fig 5d)"))
write_tbl(lr_all, "A5_validation_logrank.csv")
km_v <- bind_rows(data.frame(subset = "AML+MDS", km_summary(vm, "class_short")), data.frame(subset = "AML", km_summary(vm[vm$Dx == "AML", ], "class_short")),
                  data.frame(subset = "MDS", km_summary(vm[vm$Dx == "MDS", ], "class_short")))
write_tbl(km_v, "A5_validation_per_class_KM.csv")
fu <- rbind(data.frame(subset = "AML+MDS", t(reverse_km_followup(vm))), data.frame(subset = "AML", t(reverse_km_followup(vm[vm$Dx == "AML", ]))), data.frame(subset = "MDS", t(reverse_km_followup(vm[vm$Dx == "MDS", ]))))
write_tbl(fu, "A5_validation_followup.csv")

# -----------------------------------------------------------------------------
# Bootstrap CIs (B = 1000)
# -----------------------------------------------------------------------------
bc <- boot_cindex(vm, c(risk = "risk", marcs = "class", both = "risk + class"), B = 1000)
bc$cindex$subset <- "AML+MDS (1,035)"; bc$delta$subset <- "AML+MDS (1,035)"
bca <- boot_cindex(vm[vm$Dx == "AML", ], c(marcs = "class"), B = 1000); bca$cindex$subset <- "AML (543)"
bcm <- boot_cindex(vm[vm$Dx == "MDS", ], c(marcs = "class"), B = 1000); bcm$cindex$subset <- "MDS (492)"
bcs_a <- boot_cindex(vm[vm$Dx == "AML", ], c(eln2022 = "risk_eln", marcs = "class", both = "risk_eln + class"), B = 1000); bcs_a$cindex$subset <- "AML, ELN2022 (543)"; bcs_a$delta$subset <- "AML, ELN2022 (543)"
bcs_m <- boot_cindex(vm[vm$Dx == "MDS", ], c(ipssm = "risk_ipssm", marcs = "class", both = "risk_ipssm + class"), B = 1000); bcs_m$cindex$subset <- "MDS, IPSS-M (492)"; bcs_m$delta$subset <- "MDS, IPSS-M (492)"
write_tbl(bind_rows(bc$cindex, bca$cindex, bcm$cindex, bcs_a$cindex, bcs_m$cindex), "A5_validation_bootstrap_cindex.csv")
write_tbl(bind_rows(bc$delta, bcs_a$delta, bcs_m$delta), "A5_validation_bootstrap_delta_cindex.csv")

# PH check
ph <- bind_rows(ph_check(fit_cls, "validation class only"), ph_check(coxph(Surv(OS_YEARS, OS_STATUS) ~ risk + class, data = vm), "validation risk + class"))
write_tbl(ph, "A5_validation_cox_zph.csv")

# -----------------------------------------------------------------------------
# Threshold stability: discovery medians vs validation medians
# -----------------------------------------------------------------------------
disc <- master
thr <- data.frame(variable = c("AGE", "HB", "PLT", "WBC"),
                  discovery_median_all7180 = c(median(disc$AGE), median(disc$HB), median(disc$PLT), median(disc$WBC)),
                  validation_median_1323 = c(median(v$age, na.rm = TRUE), median(v$HB, na.rm = TRUE), median(v$PLT, na.rm = TRUE), median(v$WBC, na.rm = TRUE)),
                  validation_median_AML_MDS_1035 = c(median(vm$age, na.rm = TRUE), median(vm$HB, na.rm = TRUE), median(vm$PLT, na.rm = TRUE), median(vm$WBC, na.rm = TRUE)),
                  validation_n_nonmissing_1035 = c(sum(!is.na(vm$age)), sum(!is.na(vm$HB)), sum(!is.na(vm$PLT)), sum(!is.na(vm$WBC))))
thr$pct_validation_1035_above_discovery_cut <- c(mean(vm$age > thr$discovery_median_all7180[1], na.rm = TRUE), mean(vm$HB > thr$discovery_median_all7180[2], na.rm = TRUE),
                                                mean(vm$PLT > thr$discovery_median_all7180[3], na.rm = TRUE), mean(vm$WBC > thr$discovery_median_all7180[4], na.rm = TRUE)) * 100
write_tbl(thr, "A5_validation_threshold_stability.csv")
# Class composition
comp <- as.data.frame.matrix(table(vm$class_short, vm$Dx)); comp$class <- rownames(comp); comp$total <- comp$AML + comp$MDS
write_tbl(comp, "A5_validation_class_by_Dx.csv")

# -----------------------------------------------------------------------------
# Freeze
# -----------------------------------------------------------------------------
freeze("VAL_n", 1035, n = 1035, events = 639, subset = "Bayer et al., Dx AML or MDS", script = SCRIPT)
freeze("VAL_class_only_LRT_chisq", unname(cls_only$LRT_chisq), n = 1035, events = 639, script = SCRIPT, note = "8 df; published 238.6")
freeze("VAL_class_only_c", cls_only$cindex, n = 1035, events = 639, script = SCRIPT, note = sprintf("bootstrap 95%% CI %.4f-%.4f; published 0.666", bc$cindex$c_boot_lo[bc$cindex$model == "marcs"], bc$cindex$c_boot_hi[bc$cindex$model == "marcs"]))
freeze("VAL_AML_class_only_c", sub_c$cindex[1], n = sub_c$n[1], events = sub_c$events[1], script = SCRIPT, note = sprintf("all 543 AML; bootstrap 95%% CI %.4f-%.4f; published 0.659", bca$cindex$c_boot_lo, bca$cindex$c_boot_hi))
freeze("VAL_MDS_class_only_c", sub_c$cindex[2], n = sub_c$n[2], events = sub_c$events[2], script = SCRIPT, note = sprintf("all 492 MDS; bootstrap 95%% CI %.4f-%.4f; published 0.706", bcm$cindex$c_boot_lo, bcm$cindex$c_boot_hi))
freeze("VAL_AML_class_only_c_displayed506", sub_c25$cindex[1], n = sub_c25$n[1], events = sub_c25$events[1], script = SCRIPT, note = "classes with >=25 AML patients only")
freeze("VAL_MDS_class_only_c_displayed483", sub_c25$cindex[2], n = sub_c25$n[2], events = sub_c25$events[2], script = SCRIPT, note = "classes with >=25 MDS patients only")
freeze("VAL_risk_c", av1$c_base, n = 1035, events = 639, script = SCRIPT, note = sprintf("ELN2022/IPSS-M pooled 9-level; bootstrap 95%% CI %.4f-%.4f; published 0.621", bc$cindex$c_boot_lo[bc$cindex$model == "risk"], bc$cindex$c_boot_hi[bc$cindex$model == "risk"]))
freeze("VAL_risk_plus_marcs_c", av1$c_ext, n = 1035, events = 639, script = SCRIPT, note = sprintf("bootstrap 95%% CI %.4f-%.4f", bc$cindex$c_boot_lo[bc$cindex$model == "both"], bc$cindex$c_boot_hi[bc$cindex$model == "both"]))
dd <- bc$delta[bc$delta$model_a == "risk" & bc$delta$model_b == "both", ]
freeze("VAL_delta_c_risk_to_both", av1$delta_c, n = 1035, script = SCRIPT, note = sprintf("bootstrap 95%% CI %.4f to %.4f", dd$delta_lo, dd$delta_hi))
freeze("VAL_add_MARCS_LRT_chisq", av1$LRT_chisq, n = 1035, events = 639, script = SCRIPT, note = sprintf("8 df, p=%.3g; dAIC %.2f; published 140.5 / 124.5", av1$LRT_p, av1$delta_AIC))
freeze("VAL_add_MARCS_delta_AIC", av1$delta_AIC, n = 1035, script = SCRIPT)
freeze("VAL_add_risk_LRT_chisq", av2$LRT_chisq, n = 1035, events = 639, script = SCRIPT, note = sprintf("8 df, p=%.3g; dAIC %.2f; published 55.8 / 39.9", av2$LRT_p, av2$delta_AIC))
freeze("VAL_add_risk_delta_AIC", av2$delta_AIC, n = 1035, script = SCRIPT)
freeze("VAL_panel_threshold", 25, script = SCRIPT, note = "validate_marcs_external.R plot_km: classes with < 25 patients in the subset omitted from KM panels (Fig 5c 506/543; Fig 5d 483/492)")
freeze("VAL_AML_ELN2022_add_MARCS_LRT_chisq", av_sep$LRT_chisq[1], n = av_sep$n[1], events = av_sep$events[1], script = SCRIPT, note = sprintf("df %d p %.3g; c %.4f -> %.4f", av_sep$LRT_df[1], av_sep$LRT_p[1], av_sep$c_base[1], av_sep$c_ext[1]))
freeze("VAL_MDS_IPSSM_add_MARCS_LRT_chisq", av_sep$LRT_chisq[2], n = av_sep$n[2], events = av_sep$events[2], script = SCRIPT, note = sprintf("df %d p %.3g; c %.4f -> %.4f", av_sep$LRT_df[2], av_sep$LRT_p[2], av_sep$c_base[2], av_sep$c_ext[2]))
for (i in seq_len(nrow(thr))) freeze(paste0("VAL_median_", thr$variable[i]), thr$validation_median_AML_MDS_1035[i], n = thr$validation_n_nonmissing_1035[i], script = SCRIPT, note = sprintf("discovery median %s; %.1f%% of validation above discovery cut", thr$discovery_median_all7180[i], thr$pct_validation_1035_above_discovery_cut[i]))
message("A5 done")
