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
# C8_validation_flt3.R — board [TO RUN] d (validation cohort IPSS-M) and e (FLT3 ITD vs TKD)
#   d: is a continuous IPSS-M score present in the Bayer et al validation data? check the coding of the categorical
#      IPSS-M used for c = 0.655, its calibration by category, and which IPSS-M inputs the validation data lack.
#   e: where can FLT3-ITD and -TKD be distinguished? consequences for the ELN2022 proxy (NPM1 + FLT3) and a bound
#      sensitivity analysis of the ELN2022 added-value test.
source(file.path(MARCS_ROOT, "pipeline/label_analyses/C0_setup_labels.R"))
S <- "C8_validation_flt3.R"
V <- PATHS$val_dir
rs <- readRDS(file.path(V, "risk_scores.rds")); av <- readRDS(file.path(V, "aml_data.rds")); os <- readRDS(file.path(V, "os_data.rds"))
va <- read.csv(PATHS$val_assign, stringsAsFactors = FALSE)
norm <- function(x) { x2 <- gsub("\\s+", " ", trimws(as.character(x)))
  dplyr::case_when(grepl("^adverse", x2, TRUE) ~ "ELN2022_adverse", grepl("^intermediate", x2, TRUE) ~ "ELN2022_intermediate", grepl("^favorable", x2, TRUE) ~ "ELN2022_favorable",
                   grepl("^very high", x2, TRUE) ~ "IPSSM_Very-High", grepl("^high", x2, TRUE) ~ "IPSSM_High", grepl("^moderate high", x2, TRUE) ~ "IPSSM_Moderate-High",
                   grepl("^moderate low", x2, TRUE) ~ "IPSSM_Moderate-Low", grepl("^very low", x2, TRUE) ~ "IPSSM_Very-Low", grepl("^low", x2, TRUE) ~ "IPSSM_Low", TRUE ~ NA_character_) }
d <- data.frame(UPI = av$UPI, Dx = av$Dx, raw = as.character(rs$ipssm), cat = norm(rs$ipssm), time = os$time / 12, event = os$event, age = av$age)
d$class <- factor(CLUSTER_MAP9[va$cluster_num[match(d$UPI, va$UPI)]], levels = CLASS_LEVELS)
md <- d[d$Dx == "MDS", ]; md$cat <- factor(md$cat, levels = IPSSM_LEVELS); md$ord <- as.integer(md$cat) - 1
chk <- md %>% count(raw, cat)
write_tbl(chk, "C8_validation_IPSSM_raw_to_category.csv")
numeric_cols <- names(rs)[sapply(rs, is.numeric)]
cont_present <- any(grepl("ipss|score", numeric_cols, ignore.case = TRUE))
f_cat <- coxph(Surv(time, event) ~ cat, md); f_ord <- coxph(Surv(time, event) ~ ord, md); f_cls <- coxph(Surv(time, event) ~ class, md)
f_ca <- coxph(Surv(time, event) ~ cat + age, md); f_cca <- coxph(Surv(time, event) ~ cat + class + age, md)
km <- km_summary(md, "cat", "time", "event", times = c(2, 5))
hr <- summary(f_cat)$conf.int
cal <- cbind(km, HR_vs_VeryLow = c(1, hr[, 1]), HR_lo = c(NA, hr[, 3]), HR_hi = c(NA, hr[, 4]))
# discovery IWG-PM for comparison (same 6 categories, IWG-PM 2,201)
dm <- master[master$in_ipssm_2201, ]; kmd <- km_summary(dm, "ipssm_cat", times = c(2, 5))
cal$discovery_IWGPM_n <- kmd$n[match(cal$group, kmd$group)]; cal$discovery_IWGPM_2y <- kmd$surv_2y[match(cal$group, kmd$group)]; cal$discovery_IWGPM_median <- kmd$median[match(cal$group, kmd$group)]
write_tbl(cal, "C8_validation_IPSSM_by_category_vs_discovery.csv")
ipssm_genes_main <- c("ASXL1", "CBL", "DNMT3A", "ETV6", "EZH2", "FLT3", "IDH2", "KRAS", "MLL_PTD", "NPM1", "NRAS", "RUNX1", "SF3B1", "SRSF2", "TP53multi", "U2AF1")
ipssm_genes_res <- c("BCOR", "BCORL1", "CEBPA", "ETNK1", "GATA2", "GNB1", "IDH1", "NF1", "PHF6", "PPM1D", "PRPF8", "PTPN11", "SETBP1", "STAG2", "WT1")
inp <- data.frame(input = c(ipssm_genes_main, ipssm_genes_res, "IPSS-R cytogenetic category (full karyotype)", "complex karyotype", "del(17p)/-17", "TP53 allelic state (multi-hit)", "BM blasts", "Hb", "PLT"),
                  group = c(rep("IPSS-M main gene", 16), rep("IPSS-M residual gene", 15), rep("cytogenetics", 3), "TP53", rep("clinical", 3)))
nm <- names(av)
inp$present_in_validation <- sapply(inp$input, function(x) switch(x, MLL_PTD = "MLL (gene-level; PTD not distinguishable)", TP53multi = "no (TP53 binary only)",
  `IPSS-R cytogenetic category (full karyotype)` = "no (only -5/5q, -7/7q, +8, -Y, 11q, inv(16), t(8;21), 20q)", `complex karyotype` = "no", `del(17p)/-17` = "no",
  `TP53 allelic state (multi-hit)` = "no", `BM blasts` = ifelse("BM_Blast" %in% nm, "yes", "no"), Hb = ifelse("PB_HGB" %in% nm, "yes", "no"), PLT = ifelse("PB_PLT" %in% nm, "yes", "no"),
  ifelse(x %in% nm, "yes", "no")))
write_tbl(inp, "C8_validation_IPSSM_inputs_available.csv")
vrow <- data.frame(n = nrow(md), deaths = sum(md$event), continuous_IPSSM_in_data = cont_present,
                   c_IPSSM_cat_factor = concordance(f_cat)$concordance, c_IPSSM_ordinal = concordance(f_ord)$concordance, c_class = concordance(f_cls)$concordance,
                   c_IPSSM_cat_age = concordance(f_ca)$concordance, c_IPSSM_cat_class_age = concordance(f_cca)$concordance,
                   LRT_class_over_IPSSM_age = 2 * (f_cca$loglik[2] - f_ca$loglik[2]), LRT_df = length(coef(f_cca)) - length(coef(f_ca)),
                   discovery_c_IPSSM_cat_2201 = concordance(coxph(Surv(OS_YEARS, OS_STATUS) ~ ipssm_cat, dm))$concordance,
                   n_missing_main_genes = sum(inp$present_in_validation[inp$group == "IPSS-M main gene"] != "yes"),
                   n_missing_residual_genes = sum(inp$present_in_validation[inp$group == "IPSS-M residual gene"] != "yes"))
vrow$LRT_p <- pchisq(vrow$LRT_class_over_IPSSM_age, vrow$LRT_df, lower.tail = FALSE)
write_tbl(vrow, "C8_validation_IPSSM_summary.csv")
freeze("C8_val_continuous_IPSSM_present", as.integer(cont_present), n = nrow(md), subset = "validation MDS", script = S, note = "risk_scores.rds carries only categorical labels (ipssm / eln2022 / risk_scores)")
freeze("C8_val_c_IPSSM_cat", vrow$c_IPSSM_cat_factor, n = vrow$n, events = vrow$deaths, subset = "validation MDS", script = S,
       note = sprintf("ordinal %.4f; class %.4f; IPSS-M+age %.4f -> +class %.4f (LRT %.1f, %d df, P=%s); discovery 2,201 %.4f", vrow$c_IPSSM_ordinal, vrow$c_class, vrow$c_IPSSM_cat_age, vrow$c_IPSSM_cat_class_age, vrow$LRT_class_over_IPSSM_age, vrow$LRT_df, fmt_p(vrow$LRT_p), vrow$discovery_c_IPSSM_cat_2201))

# ---------------- e: FLT3 ----------------
b <- master[isB, ]
fl_b <- b %>% count(FLT3_harmonized = FLT3, FLT3_ITD_source = flt3_itd_src, NPM1)
p3 <- read.csv(PATHS$three_scores, stringsAsFactors = FALSE)
fl_t <- p3 %>% count(FLT3, ITD, NPM1)
write_tbl(bind_rows(cbind(cohort = "IWG-PM (IPSSM_df_mut FLT3 / FLT3_ITD)", fl_b %>% rename(FLT3 = FLT3_harmonized, ITD = FLT3_ITD_source)),
                    cbind(cohort = "Tazi ELN2024-scored 352 (patients_3scores.csv FLT3 / ITD)", fl_t)), "C8_FLT3_ITD_availability.csv")
# share of TKD-only among NPM1+FLT3+ in the 352 (only cohort with both NPM1-mutant AML and ITD)
np3 <- p3[p3$NPM1 == 1 & p3$FLT3 == 1, ]; tkd_share <- mean(np3$ITD == 0)
el <- master[!is.na(master$eln2022_s6), ]
npf <- sum(el$NPM1 == 1 & el$FLT3 == 1 & el$eln2022_s6 == "ELN2022_intermediate" & rowSums(el[, c("t.8.21.", "inv.16.", "inv.3.", "t.6.9.", "t.v.11.", "t.9.22.", "complex", "X.5", "X.7", "X.17", "TP53", "ASXL1", "BCOR", "EZH2", "RUNX1", "SF3B1", "SRSF2", "STAG2", "U2AF1", "ZRSR2")]) == 0)
# bound sensitivity: all NPM1+FLT3+ (otherwise intermediate) reassigned to favorable (= all TKD)
el$eln_tkd <- el$eln2022_s6
mv <- el$NPM1 == 1 & el$FLT3 == 1 & el$eln2022_s6 == "ELN2022_intermediate" & rowSums(el[, c("t.8.21.", "inv.16.", "inv.3.", "t.6.9.", "t.v.11.", "t.9.22.", "complex", "X.5", "X.7", "X.17", "TP53", "ASXL1", "BCOR", "EZH2", "RUNX1", "SF3B1", "SRSF2", "STAG2", "U2AF1", "ZRSR2", "t.9.11.")]) == 0
el$eln_tkd[mv] <- "ELN2022_favorable"
# random assignment at the observed TKD share (50 draws)
set.seed(20261106)
draw <- t(sapply(1:50, function(i) { e <- el$eln2022_s6; w <- which(mv); e[w[runif(length(w)) < tkd_share]] <- "ELN2022_favorable"; el$e <- droplevels(factor(e, levels = ELN_LEVELS))
  r <- cox_lrt(el, "e", "class"); c(r$LRT_chisq, r$c_base, r$c_ext) }))
sens <- rbind(cbind(spec = "ELN2022 proxy as published (any FLT3 = ITD: NPM1+FLT3 -> intermediate)", cox_lrt(el, "eln2022_s6", "class")),
              cbind(spec = "bound: all NPM1+FLT3 without other lesions -> favorable (all TKD)", cox_lrt(transform(el, eln_tkd = droplevels(factor(eln_tkd, levels = ELN_LEVELS))), "eln_tkd", "class")))
sens$n_reassigned <- c(0, sum(mv))
sens <- rbind(sens, data.frame(spec = sprintf("random: %.0f%% of the %d reassigned to favorable (TKD share among NPM1+FLT3+ in the 352), mean of 50 draws", 100 * tkd_share, sum(mv)), label = "", base = "eln", added = "class",
                               n = nrow(el), events = sum(el$OS_STATUS), LRT_chisq = mean(draw[, 1]), LRT_df = 8, LRT_p = pchisq(mean(draw[, 1]), 8, lower.tail = FALSE), AIC_base = NA, AIC_ext = NA, delta_AIC = NA,
                               c_base = mean(draw[, 2]), c_base_se = NA, c_ext = mean(draw[, 3]), c_ext_se = NA, delta_c = mean(draw[, 3] - draw[, 2]), n_reassigned = round(sum(mv) * tkd_share)))
write_tbl(sens, "C8_FLT3_ELN2022_bound_sensitivity.csv")
freeze("C8_FLT3_itd_distinguishable", "IWG-PM (2,281) and the 352 ELN2024-scored Tazi patients only", subset = "all", script = S,
       note = sprintf("IWG-PM: 7 ITD coded FLT3=0 in the harmonized matrix, 11 non-ITD FLT3 coded 1; 352 Tazi: FLT3 %d, ITD %d; TKD-only share among NPM1+FLT3+ in the 352 = %.3f; ELN2022 3,217: %d NPM1+FLT3+ otherwise favorable, held intermediate by the proxy",
                      sum(p3$FLT3), sum(p3$ITD), tkd_share, sum(mv)))
freeze("C8_FLT3_bound_LRT", sens$LRT_chisq[2], n = sens$n[2], subset = "AML ELN2022 3,217", script = S, note = sprintf("published spec %.1f; bound c %.4f->%.4f (dc %.4f); random %.1f", sens$LRT_chisq[1], sens$c_base[2], sens$c_ext[2], sens$delta_c[2], sens$LRT_chisq[3]))
print(chk); print(cal[, c("group", "n", "events", "median", "surv_2y", "HR_vs_VeryLow", "discovery_IWGPM_2y")]); print(vrow); print(fl_b); print(fl_t); print(tkd_share); print(sens[, c("spec", "n", "LRT_chisq", "c_base", "c_ext", "delta_c", "n_reassigned")])
