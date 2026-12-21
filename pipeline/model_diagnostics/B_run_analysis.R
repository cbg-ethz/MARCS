#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(survival)
  library(stringr)
  library(tidyr)
})

BASE <- file.path(Sys.getenv("MARCS_ROOT", normalizePath(".")), "data/curated")
OUT  <- file.path(Sys.getenv("MARCS_ROOT", normalizePath(".")), "results/model_diagnostics")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

dat <- read_csv(file.path(BASE, "MARCS_master_patient_table_7180.csv"),
                 show_col_types = FALSE, guess_max = 10000)

cat("n rows master table:", nrow(dat), "\n")
cat("MARCS_class levels:\n"); print(table(dat$MARCS_class, useNA="ifany"))

cluster_levels9 <- c(
  "TP53-complex",
  "RUNX1/BCOR high-blast myelodysplasia-related",
  "spliceosome–chromatin myelodysplasia-related",
  "U2AF1/ASXL1 dysplastic myelodysplasia-related",
  "NPM1-mutant AML",
  "oligomutated MDS/AML",
  "rearrangement-defined AML",
  "low-blast myelodysplastic/CMML-like",
  "SF3B1-dominant low-blast MDS"
)
# fallback: use actual observed levels if names differ
obs_levels <- unique(na.omit(dat$MARCS_class))
cat("Observed MARCS_class values:\n"); print(obs_levels)

dat$MARCS_f <- factor(dat$MARCS_class)

############################################
## TASK 1: column identification / NA rates
############################################
cand_cont <- c("IPSSM_score","IPSSMscore_scorefile","IPSSM_SCORE_ipssm_input",
               "IPSSMscore_mean_scorefile","IPSSMscore_best_scorefile","IPSSMscore_worst_scorefile")
cand_cont <- intersect(cand_cont, colnames(dat))
na_rates <- sapply(dat[cand_cont], function(x) mean(is.na(x)))
cat("\nNA rate per candidate continuous IPSS-M column:\n"); print(na_rates)

cat("\nIPSSM_risk categories:\n"); print(table(dat$IPSSM_risk, useNA="ifany"))
cat("\nis_AML_flag table:\n"); print(table(dat$is_AML_flag, useNA="ifany"))

############################################
## TASK 2+3: MDS-like IPSS-M evaluable subset — categorical reconciliation + continuous analysis
############################################
mds_like <- dat %>% filter(!is_AML_flag | is.na(is_AML_flag))
mds_like <- mds_like %>% filter(!is.na(IPSSM_risk), !is.na(IPSSM_score),
                                 !is.na(OS_YEARS), !is.na(OS_STATUS), !is.na(MARCS_class))
mds_like$MARCS_f <- droplevels(factor(mds_like$MARCS_class))
cat("\nMDS-like IPSS-M-evaluable n =", nrow(mds_like), " (manuscript pipeline reported n=2202)\n")

fit_cat_base <- coxph(Surv(OS_YEARS, OS_STATUS) ~ IPSSM_risk, data = mds_like)
fit_cat_ext  <- coxph(Surv(OS_YEARS, OS_STATUS) ~ IPSSM_risk + MARCS_f, data = mds_like)
lrt_cat <- anova(fit_cat_base, fit_cat_ext)
c_cat_base <- concordance(fit_cat_base)
c_cat_ext  <- concordance(fit_cat_ext)

cat("\n--- Categorical IPSS-M reconciliation ---\n")
cat("c-index IPSS-M alone:", c_cat_base$concordance, " se:", sqrt(c_cat_base$var), "\n")
cat("c-index IPSS-M+MARCS:", c_cat_ext$concordance, " se:", sqrt(c_cat_ext$var), "\n")
print(lrt_cat)
cat("AIC base:", AIC(fit_cat_base), " AIC ext:", AIC(fit_cat_ext), " delta:", AIC(fit_cat_base)-AIC(fit_cat_ext), "\n")

## continuous IPSS-M score models
fit_cont_base <- coxph(Surv(OS_YEARS, OS_STATUS) ~ IPSSM_score, data = mds_like)
fit_cont_marcs <- coxph(Surv(OS_YEARS, OS_STATUS) ~ MARCS_f, data = mds_like)
fit_cont_ext  <- coxph(Surv(OS_YEARS, OS_STATUS) ~ IPSSM_score + MARCS_f, data = mds_like)
lrt_cont <- anova(fit_cont_base, fit_cont_ext)
c_cont_base <- concordance(fit_cont_base)
c_cont_marcs <- concordance(fit_cont_marcs)
c_cont_ext  <- concordance(fit_cont_ext)

cat("\n--- Continuous IPSS-M score analysis (NEW) ---\n")
cat("n =", nrow(mds_like), " events =", sum(mds_like$OS_STATUS==1, na.rm=TRUE), "\n")
cat("c-index continuous IPSS-M alone:", c_cont_base$concordance, " se:", sqrt(c_cont_base$var), "\n")
cat("c-index MARCS alone:", c_cont_marcs$concordance, " se:", sqrt(c_cont_marcs$var), "\n")
cat("c-index continuous IPSS-M + MARCS:", c_cont_ext$concordance, " se:", sqrt(c_cont_ext$var), "\n")
print(lrt_cont)
cat("AIC cont base:", AIC(fit_cont_base), " AIC cont ext:", AIC(fit_cont_ext),
    " delta AIC:", AIC(fit_cont_base) - AIC(fit_cont_ext), "\n")
cat("df diff:", length(coef(fit_cont_ext)) - length(coef(fit_cont_base)), "\n")

continuous_ipssm_tbl <- tibble(
  model = c("IPSS-M (continuous)", "MARCS alone", "IPSS-M (continuous) + MARCS"),
  n = nrow(mds_like),
  events = sum(mds_like$OS_STATUS == 1, na.rm = TRUE),
  cindex = c(c_cont_base$concordance, c_cont_marcs$concordance, c_cont_ext$concordance),
  cindex_se = sqrt(c(c_cont_base$var, c_cont_marcs$var, c_cont_ext$var)),
  AIC = c(AIC(fit_cont_base), AIC(fit_cont_marcs), AIC(fit_cont_ext))
)
lrt_row <- tibble(
  comparison = "IPSS-M(continuous)+MARCS vs IPSS-M(continuous) alone",
  n = nrow(mds_like),
  events = sum(mds_like$OS_STATUS == 1, na.rm = TRUE),
  chisq = lrt_cont$Chisq[2],
  df = lrt_cont$Df[2],
  p_value = lrt_cont[["P(>|Chi|)"]][2],
  delta_AIC = AIC(fit_cont_base) - AIC(fit_cont_ext)
)
write_csv(continuous_ipssm_tbl, file.path(OUT, "B_continuous_ipssm_cox.csv"))
write_csv(lrt_row, file.path(OUT, "B_continuous_ipssm_LRT.csv"))

categorical_reconcile <- tibble(
  model = c("IPSS-M (categorical)", "IPSS-M (categorical) + MARCS"),
  n = nrow(mds_like),
  events = sum(mds_like$OS_STATUS == 1, na.rm = TRUE),
  cindex = c(c_cat_base$concordance, c_cat_ext$concordance),
  cindex_se = sqrt(c(c_cat_base$var, c_cat_ext$var)),
  AIC = c(AIC(fit_cat_base), AIC(fit_cat_ext)),
  LRT_chisq = c(NA, lrt_cat$Chisq[2]),
  LRT_df = c(NA, lrt_cat$Df[2]),
  LRT_p = c(NA, lrt_cat[["P(>|Chi|)"]][2])
)
write_csv(categorical_reconcile, file.path(OUT, "B_categorical_ipssm_reconcile.csv"))

############################################
## TASK 2 continued: pull existing separated ELN results + merge
############################################
cind <- read_csv(file.path(BASE, "cindex_summary.csv"), show_col_types = FALSE)
addv <- read_csv(file.path(BASE, "added_value_LRT_AIC.csv"), show_col_types = FALSE)
cat("\n--- existing cindex_summary.csv ---\n"); print(cind)
cat("\n--- existing added_value_LRT_AIC.csv ---\n"); print(addv)

merged <- cind %>%
  group_by(cohort) %>%
  summarise(
    n = max(n, na.rm = TRUE),
    cindex_base = cindex[which(!grepl("Cluster", model))[1]],
    model_base = model[which(!grepl("Cluster", model))[1]],
    cindex_base_lo = lo[which(!grepl("Cluster", model))[1]],
    cindex_base_hi = hi[which(!grepl("Cluster", model))[1]],
    cindex_combo = cindex[which(grepl("\\+", model))[1]],
    model_combo = model[which(grepl("\\+", model))[1]],
    cindex_combo_lo = lo[which(grepl("\\+", model))[1]],
    cindex_combo_hi = hi[which(grepl("\\+", model))[1]],
    .groups = "drop"
  ) %>%
  mutate(delta_cindex = cindex_combo - cindex_base) %>%
  left_join(addv %>% select(cohort, LR, p, delta_AIC), by = "cohort")

write_csv(merged, file.path(OUT, "B_cindex_separated_summary.csv"))
cat("\n--- MERGED separated ELN/IPSS-M summary ---\n"); print(merged)

############################################
## TASK 4: RUNX1/BCOR co-occurrence across MARCS classes (using master table gene columns)
############################################
stopifnot(all(c("RUNX1","BCOR") %in% colnames(dat)))
runx_bcor <- dat %>%
  filter(!is.na(MARCS_class)) %>%
  mutate(
    RUNX1_mut = as.numeric(RUNX1) > 0,
    BCOR_mut  = as.numeric(BCOR)  > 0,
    status = case_when(
      RUNX1_mut & BCOR_mut ~ "Both",
      RUNX1_mut & !BCOR_mut ~ "RUNX1 only",
      !RUNX1_mut & BCOR_mut ~ "BCOR only",
      TRUE ~ "Neither"
    )
  ) %>%
  count(MARCS_class, status) %>%
  group_by(MARCS_class) %>%
  mutate(total = sum(n), pct = round(100 * n / total, 1)) %>%
  ungroup() %>%
  arrange(MARCS_class, status)

write_csv(runx_bcor, file.path(OUT, "B_runx1_bcor_cooccurrence.csv"))
cat("\n--- RUNX1/BCOR co-occurrence by class ---\n")
print(runx_bcor %>% filter(grepl("RUNX1/BCOR|spliceosome", MARCS_class, ignore.case = TRUE)), n = 50)

############################################
## TASK 5: Fig2a / diagnosis crosswalk
############################################
fig2 <- read_csv(file.path(BASE, "Fig2_diagnosis_by_marcs_counts.csv"), show_col_types = FALSE)
cat("\n--- Fig2_diagnosis_by_marcs_counts.csv structure ---\n")
print(colnames(fig2)); print(head(fig2, 10))
write_csv(fig2, file.path(OUT, "B_fig2_raw_copy_for_reference.csv"))

# Build WHO2022 crosswalk directly from master table for robustness/clarity
who_cross <- dat %>%
  filter(!is.na(MARCS_class), !is.na(WHO_2022_preferred)) %>%
  count(WHO_2022_preferred, MARCS_class) %>%
  group_by(WHO_2022_preferred) %>%
  mutate(row_total = sum(n), pct = round(100 * n / row_total, 1)) %>%
  ungroup() %>%
  pivot_wider(id_cols = c(WHO_2022_preferred, row_total), names_from = MARCS_class,
              values_from = n, values_fill = 0) %>%
  arrange(desc(row_total))
write_csv(who_cross, file.path(OUT, "B_fig2a_who2022_crosswalk.csv"))

icc_cross <- dat %>%
  filter(!is.na(MARCS_class), !is.na(ICC_preferred)) %>%
  count(ICC_preferred, MARCS_class) %>%
  group_by(ICC_preferred) %>%
  mutate(row_total = sum(n), pct = round(100 * n / row_total, 1)) %>%
  ungroup() %>%
  pivot_wider(id_cols = c(ICC_preferred, row_total), names_from = MARCS_class,
              values_from = n, values_fill = 0) %>%
  arrange(desc(row_total))
write_csv(icc_cross, file.path(OUT, "B_fig2a_icc_crosswalk.csv"))

cat("\n--- WHO2022 crosswalk (top rows) ---\n"); print(head(who_cross, 15))
cat("\n--- ICC crosswalk (top rows) ---\n"); print(head(icc_cross, 15))

############################################
## TASK 6: treatment missingness confirmation
############################################
treat_tbl <- dat %>%
  mutate(trt_missing = is.na(TreatmentGroup) | TreatmentGroup == "" | TreatmentGroup == "Missing") %>%
  count(source_dataset, trt_missing) %>%
  group_by(source_dataset) %>%
  mutate(total = sum(n), pct = round(100 * n / total, 1)) %>%
  ungroup()
write_csv(treat_tbl, file.path(OUT, "B_treatment_missingness.csv"))
cat("\n--- Treatment missingness by source cohort ---\n"); print(treat_tbl, n = 50)

overall_missing <- dat %>% summarise(
  total = n(),
  missing = sum(is.na(TreatmentGroup) | TreatmentGroup == "" | TreatmentGroup == "Missing", na.rm=TRUE)
)
cat("\nOverall treatment missing:", overall_missing$missing, "/", overall_missing$total,
    sprintf("(%.1f%%)\n", 100*overall_missing$missing/overall_missing$total))

cat("\n\n=== DONE ===\n")

############################################
## TASK 2/3 addendum: exact-match reconciliation (IWG-PM/Bernard-only subset, n~2202)
## vs full IPSS-M-evaluable set (incl. Kewan/CCF, n~2902)
############################################
mds_like_iwgpm <- mds_like %>% filter(source_dataset == "Bernard_IWG-PM_MDS;IPSSM_df_clinical")
cat("\n--- IWG-PM/Bernard-only MDS-like IPSS-M subset (manuscript's original n) ---\n")
cat("n =", nrow(mds_like_iwgpm), "(manuscript reports n=2202)\n")

fit_iwgpm_cat_base <- coxph(Surv(OS_YEARS, OS_STATUS) ~ IPSSM_risk, data = mds_like_iwgpm)
fit_iwgpm_cat_ext  <- coxph(Surv(OS_YEARS, OS_STATUS) ~ IPSSM_risk + MARCS_f, data = mds_like_iwgpm)
lrt_iwgpm_cat <- anova(fit_iwgpm_cat_base, fit_iwgpm_cat_ext)
cat("c-index IPSS-M(cat) alone:", concordance(fit_iwgpm_cat_base)$concordance, "\n")
cat("c-index IPSS-M(cat)+MARCS:", concordance(fit_iwgpm_cat_ext)$concordance, "\n")
print(lrt_iwgpm_cat)
cat("delta AIC:", AIC(fit_iwgpm_cat_base) - AIC(fit_iwgpm_cat_ext), "\n")

fit_iwgpm_cont_base <- coxph(Surv(OS_YEARS, OS_STATUS) ~ IPSSM_score, data = mds_like_iwgpm)
fit_iwgpm_cont_ext  <- coxph(Surv(OS_YEARS, OS_STATUS) ~ IPSSM_score + MARCS_f, data = mds_like_iwgpm)
lrt_iwgpm_cont <- anova(fit_iwgpm_cont_base, fit_iwgpm_cont_ext)
cat("\nc-index continuous IPSS-M alone (IWG-PM only):", concordance(fit_iwgpm_cont_base)$concordance, "\n")
cat("c-index continuous IPSS-M+MARCS (IWG-PM only):", concordance(fit_iwgpm_cont_ext)$concordance, "\n")
print(lrt_iwgpm_cont)
cat("delta AIC:", AIC(fit_iwgpm_cont_base) - AIC(fit_iwgpm_cont_ext), "\n")

recon_tbl <- tibble(
  subset = c("IWG-PM/Bernard only (matches published n)", "IWG-PM/Bernard only (matches published n)",
             "Full IPSS-M-evaluable incl. Kewan/CCF", "Full IPSS-M-evaluable incl. Kewan/CCF"),
  score_type = c("categorical", "continuous", "categorical", "continuous"),
  n = c(nrow(mds_like_iwgpm), nrow(mds_like_iwgpm), nrow(mds_like), nrow(mds_like)),
  events = c(sum(mds_like_iwgpm$OS_STATUS==1), sum(mds_like_iwgpm$OS_STATUS==1),
             sum(mds_like$OS_STATUS==1), sum(mds_like$OS_STATUS==1)),
  cindex_score_alone = c(concordance(fit_iwgpm_cat_base)$concordance, concordance(fit_iwgpm_cont_base)$concordance,
                          concordance(fit_cat_base)$concordance, concordance(fit_cont_base)$concordance),
  cindex_score_plus_marcs = c(concordance(fit_iwgpm_cat_ext)$concordance, concordance(fit_iwgpm_cont_ext)$concordance,
                               concordance(fit_cat_ext)$concordance, concordance(fit_cont_ext)$concordance),
  LRT_chisq = c(lrt_iwgpm_cat$Chisq[2], lrt_iwgpm_cont$Chisq[2], lrt_cat$Chisq[2], lrt_cont$Chisq[2]),
  LRT_df = c(lrt_iwgpm_cat$Df[2], lrt_iwgpm_cont$Df[2], lrt_cat$Df[2], lrt_cont$Df[2]),
  LRT_p = c(lrt_iwgpm_cat[["P(>|Chi|)"]][2], lrt_iwgpm_cont[["P(>|Chi|)"]][2],
            lrt_cat[["P(>|Chi|)"]][2], lrt_cont[["P(>|Chi|)"]][2]),
  delta_AIC = c(AIC(fit_iwgpm_cat_base)-AIC(fit_iwgpm_cat_ext), AIC(fit_iwgpm_cont_base)-AIC(fit_iwgpm_cont_ext),
                AIC(fit_cat_base)-AIC(fit_cat_ext), AIC(fit_cont_base)-AIC(fit_cont_ext))
)
write_csv(recon_tbl, file.path(OUT, "B_ipssm_reconciliation_both_subsets.csv"))
cat("\n--- FINAL reconciliation table (both subsets, categorical vs continuous) ---\n")
print(recon_tbl)
