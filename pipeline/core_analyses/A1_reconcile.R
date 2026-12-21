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
# A1_reconcile.R — frozen cohort descriptors, denominators, treatment coding,
# validation n, del(5q) audit, Supp Fig 12 "training" vs text pooled model.
source(file.path(MARCS_ROOT, "pipeline/core_analyses/00_setup.R"))
SCRIPT <- "A1_reconcile.R"

# -----------------------------------------------------------------------------
# 1. Table 1 descriptors — overall and per source cohort
# -----------------------------------------------------------------------------
desc <- function(x) c(n = sum(!is.na(x)), median = median(x, na.rm = TRUE),
                      q1 = unname(quantile(x, 0.25, na.rm = TRUE)), q3 = unname(quantile(x, 0.75, na.rm = TRUE)))
vars <- c("AGE", "BM_BLASTS", "HB", "PLT", "WBC", "OS_YEARS", "PFS_YEARS")
t1 <- do.call(rbind, lapply(c("Total", levels(master$cohort)), function(co) {
  d <- if (co == "Total") master else master[master$cohort == co, ]
  do.call(rbind, lapply(vars, function(v) data.frame(cohort = co, variable = v, t(desc(d[[v]])), stringsAsFactors = FALSE)))
}))
t1$male_n <- NA; t1$male_pct <- NA
sex_tbl <- do.call(rbind, lapply(c("Total", levels(master$cohort)), function(co) {
  d <- if (co == "Total") master else master[master$cohort == co, ]
  data.frame(cohort = co, n = nrow(d), male = sum(d$SEX == "M"), male_pct = 100 * mean(d$SEX == "M"))
}))
write_tbl(t1, "A1_table1_descriptors.csv")
write_tbl(sex_tbl, "A1_table1_sex.csv")
tot <- t1[t1$cohort == "Total", ]
comp <- data.frame(
  variable = c("Age (y)", "BM blasts (%)", "Hb (g/dL)", "Platelets (x10^9/L)", "WBC (x10^9/L)"),
  results_text = c(66.0, 14.0, 9.4, 84, 5.4),
  table1 = c(64.0, 20.0, 9.50, 83.0, 6.00),
  recomputed_median = tot$median[match(c("AGE", "BM_BLASTS", "HB", "PLT", "WBC"), tot$variable)],
  recomputed_q1 = tot$q1[match(c("AGE", "BM_BLASTS", "HB", "PLT", "WBC"), tot$variable)],
  recomputed_q3 = tot$q3[match(c("AGE", "BM_BLASTS", "HB", "PLT", "WBC"), tot$variable)],
  n = tot$n[match(c("AGE", "BM_BLASTS", "HB", "PLT", "WBC"), tot$variable)]
)
comp$verdict <- ifelse(abs(comp$table1 - comp$recomputed_median) < 1e-9, "Table 1 correct; text wrong", "neither")
write_tbl(comp, "A1_text_vs_table1_descriptors.csv")
for (i in seq_len(nrow(comp))) freeze(paste0("cohort_median_", c("age","blasts","hb","plt","wbc")[i]), comp$recomputed_median[i], n = comp$n[i], subset = "all 7,180", script = SCRIPT,
                                      note = sprintf("IQR %s-%s; Table 1 value %s; Results text value %s", comp$recomputed_q1[i], comp$recomputed_q3[i], comp$table1[i], comp$results_text[i]))
# Are the text's values a subset's medians? (check AML-flag / Tazi / treated etc.)
cand <- list(all = master, AML_flag = master[master$is_AML_flag, ], nonAML = master[!master$is_AML_flag, ],
             treatment_known = master[!is.na(master$TG), ], Tazi_Bernard = master[master$cohort != "Kewan", ],
             matrix_coded_BM = master)
cand_tbl <- do.call(rbind, lapply(names(cand), function(nm) {
  d <- cand[[nm]]
  data.frame(candidate = nm, n = nrow(d), age = median(d$AGE), blasts = median(d$BM_BLASTS), hb = median(d$HB), plt = median(d$PLT), wbc = median(d$WBC))
}))
write_tbl(cand_tbl, "A1_text_medians_candidate_subsets.csv")

# -----------------------------------------------------------------------------
# 2. Denominators: definition -> n by category
# -----------------------------------------------------------------------------
cnt <- function(x, label, note) {
  t <- table(x, useNA = "no")
  data.frame(definition = label, category = names(t), n = as.integer(t), total = sum(t), note = note, stringsAsFactors = FALSE)
}
# Supp Fig 8 (old) / Supp Fig 10 (new) style trimming: classes with < 10 patients within stratum omitted
trim_total <- function(x, minn = 10) {
  sapply(split(master$class, x), function(cl) { t <- table(cl); sum(t[t >= minn]) })
}
m352 <- master$RiskStrat_final; m352[master$in_3scores] <- NA
den <- rbind(
  cnt(master$eln2022_table1, "ELN2022 | Table 1", "RiskStrat_final on ELN-eligible (PD id or WHO2016 AML) minus the 352 ELN2024-scored; n=3,311 (749/1,257/1,305)"),
  cnt(master$eln2022_fig4,   "ELN2022 | old Fig 4a-c / new Supp Fig 9", "rule-based ELN2022 proxy on the same 3,311 (749/1,202/1,360); 94 non-AML-flagged Tazi pts get proxy instead of matrix label"),
  cnt(master$eln2022_s6,     "ELN2022 | Supp Table S6 (added value)", "same minus 94 non-AML-flagged Tazi pts (is_AML_flag): n=3,217"),
  cnt(ifelse(grepl("^ELN2022", master$ELN2022_IPSSM_matrix) & !master$in_3scores, master$ELN2022_IPSSM_matrix, NA), "ELN2022 | old Fig 2A header (4,547)", "matrix column ELN2022_IPSSM (all cohorts incl. Bernard/Kewan ELN2022-labelled) minus 352: n=4,547"),
  cnt(ifelse(grepl("^ELN2022", master$RiskStrat_final), master$RiskStrat_final, NA), "ELN2022 | RiskStrat_final, all cohorts", "all patients carrying an ELN2022 label in RiskStrat_final (incl. 352 ELN2024-scored and non-AML-flagged Kewan): n=4,929; after <10/class trimming per stratum -> 724/1,760/2,425 = 4,909 (old Supp Fig 8 shows 717/1,712/2,459 = 4,888: NOT exactly reproducible)"),
  cnt(master$ELN2022_plot, "ELN2022 | ELN2022_plot (is_AML_flag)", "proxy for all AML-flagged patients, all cohorts: n=4,116"),
  cnt(ifelse(master$Use_ELN2022, master$ELN2022_plot, NA), "ELN2022 | Use_ELN2022 (master)", "May-run cindex_summary subset (n=4,108; 4,110 in the May CSV)"),
  cnt(master$eln2024_cat, "ELN2024 | patients_3scores.csv (352)", "all 352 Tazi patients with ELN2024 less-intensive scores (Table 1 181/119/52)"),
  cnt(ifelse(master$use_eln2024, as.character(master$eln2024_cat), NA), "ELN2024 | Use_ELN2024 Mac run (324)", "the 352 restricted to is_AML_flag: n=324 (Supp Table S6 row 2); 28 are not AML-flagged"),
  cnt(ifelse(master$Use_ELN2024, master$ELN2024_plot, NA), "ELN2024 | Use_ELN2024 (master, 8)", "master-table coding: only 8 (TreatmentGroup non-intensive AML)"),
  cnt(master$ipssm_table1, "IPSS-M | Table 1 (3,477)", "Bernard matrix category (2,241) + Kewan non-ELN-eligible IPSSM_risk (1,236)"),
  cnt(master$ipssm_bernard_matrix, "IPSS-M | old Fig 2A / Bernard matrix (2,241)", "ELN2022_IPSSM matrix column IPSS-M categories (Bernard only; 40 IPSSM_NA excluded)"),
  data.frame(definition = "IPSS-M | old Supp Fig 8 individual strata (2,188)", category = names(trim_total(master$ipssm_bernard_matrix)),
             n = as.integer(trim_total(master$ipssm_bernard_matrix)), total = sum(trim_total(master$ipssm_bernard_matrix)),
             note = "Bernard matrix category, classes with <10 patients in the stratum omitted (generate_figures.R build_eln_grid min_cluster_n=10)"),
  cnt(subsets$mds_ipssm_2201$ipssm_cat, "IPSS-M | S6 categorical/continuous (2,201)", "!is_AML_flag & IPSSM_risk & IPSSM_score non-NA & Bernard source (B_run_analysis.R)"),
  cnt(subsets$mds_ipssm_2902$ipssm_cat, "IPSS-M | S6 extended (2,902)", "!is_AML_flag & IPSSM_risk & IPSSM_score non-NA, Bernard + Kewan"),
  cnt(master$ipssm_cat, "IPSS-M | IPSSM_risk (3,598)", "all patients with an IPSS-M category in the master table (Bernard 2,241 + Kewan 1,357, incl. 658 AML-flagged Kewan)"),
  cnt(ifelse(master$RiskStrat_final %in% c("IPSSM_Very-High", "IPSSM_High"), master$RiskStrat_final, NA), "IPSS-M | pooled VH/High, RiskStrat_final", "Bernard only (432+337=769); old Fig 4d n=1,142 = Table 1 High+VH incl. Kewan (580+562) — not RiskStrat_final"),
  cnt(ifelse(master$ipssm_table1 %in% c("IPSSM_Very-High", "IPSSM_High"), as.character(master$ipssm_table1), NA), "IPSS-M | pooled VH/High, Table-1 definition (1,142)", "Bernard matrix + Kewan non-ELN-eligible: 580 High + 562 VH = 1,142 = old Fig 4d"),
  cnt(master$pooled_risk, "Pooled | RiskStrat_final != IPSSM_NA (7,140)", "old Supp Fig 10/12 training model; 12 levels (incl. 8 ELN2024)")
)
write_tbl(den, "A1_denominators_definition_to_n.csv")

# Source-reported vs derived annotation per cohort (T4)
src <- master %>% mutate(
  eln2022_source = grepl("^ELN2022", ELN2022_IPSSM_raw),
  eln2022_derived = !is.na(eln2022_proxy_all) & eln_eligible,
  ipssm_source = grepl("^IPSSM_(?!NA)", ELN2022_IPSSM_raw, perl = TRUE) | (cohort == "Kewan" & !is.na(IPSSM_CATEGORY_CCF_scorefile)),
  ipssm_any = !is.na(ipssm_cat),
  eln2024_source = in_3scores
) %>% group_by(cohort) %>% summarise(
  n = n(),
  ELN2022_source_reported = sum(eln2022_source), ELN2022_in_Table1 = sum(!is.na(eln2022_table1)),
  ELN2022_proxy_derivable_AMLflag = sum(!is.na(ELN2022_plot)),
  ELN2024_source_reported = sum(eln2024_source),
  IPSSM_source_reported = sum(ipssm_source), IPSSM_in_Table1 = sum(!is.na(ipssm_table1)), IPSSM_any_category = sum(ipssm_any),
  IPSSM_in_2902 = sum(in_ipssm_2902), IPSSM_in_2201 = sum(in_ipssm_2201), .groups = "drop")
write_tbl(src, "A1_annotation_source_by_cohort.csv")

# -----------------------------------------------------------------------------
# 3. Treatment coding
# -----------------------------------------------------------------------------
trt <- as.data.frame.matrix(table(master$cohort, master$TG, useNA = "ifany")); trt$cohort <- rownames(trt)
write_tbl(trt, "A1_treatment_table1_coding_by_cohort.csv")
trt_master <- as.data.frame.matrix(table(master$cohort, master$TreatmentGroup, useNA = "ifany")); trt_master$cohort <- rownames(trt_master)
write_tbl(trt_master, "A1_treatment_master_coding_by_cohort.csv")
freeze("treatment_intensive_n", 3460, subset = "Table-1 coding", script = SCRIPT, note = "master TreatmentGroup with the 352 patients_3scores.csv patients moved Intensive->Non-Intensive")
freeze("treatment_nonintensive_n", 732, subset = "Table-1 coding", script = SCRIPT)
freeze("treatment_untreated_n", 1515, subset = "Table-1 coding", script = SCRIPT)
freeze("treatment_missing_n", 1473, subset = "Table-1 coding", script = SCRIPT, note = "1,357 Kewan + 114 Bernard + 2 IPSSM_df_clinical-only")

# Fig 6 panel n: classes with <20 patients within the treatment group omitted (fig6_make_panel min_cluster_n = 20)
cls_by_tg <- as.data.frame.matrix(table(master$class_short, master$TG)); cls_by_tg$class <- rownames(cls_by_tg)
write_tbl(cls_by_tg, "A1_class_by_treatment_counts.csv")
fig6 <- do.call(rbind, lapply(levels(master$TG), function(tg) {
  d <- master[!is.na(master$TG) & master$TG == tg, ]
  t <- table(d$class_short); keep <- names(t)[t >= 20]
  pfs <- d[!is.na(d$PFS_YEARS), ]; tp <- table(pfs$class_short); keepp <- names(tp)[tp >= 20]
  data.frame(treatment = tg, n_table1 = nrow(d), n_OS_panel_reproduced = sum(t[keep]), classes_omitted_OS = paste(names(t)[t < 20], "(n=", t[t < 20], ")", collapse = "; "),
             n_OS_panel_paper = c(Intensive = 3454, `Non-Intensive` = 725, Untreated = 1474)[tg],
             n_PFS_available = nrow(pfs), n_PFS_panel_reproduced = sum(tp[keepp]), classes_omitted_PFS = paste(names(tp)[tp < 20], "(n=", tp[tp < 20], ")", collapse = "; "),
             n_PFS_panel_paper = c(Intensive = 257, `Non-Intensive` = 360, Untreated = 1474)[tg], stringsAsFactors = FALSE)
}))
write_tbl(fig6, "A1_fig6_panel_n_reconciliation.csv")

# -----------------------------------------------------------------------------
# 4. Validation n: 1,035 vs 989 (506/483)
# -----------------------------------------------------------------------------
va <- read.csv(PATHS$val_assign, stringsAsFactors = FALSE)
va$class <- factor(va$Cluster, levels = CLASS_LEVELS)
vam <- va[va$Dx %in% c("AML", "MDS"), ]
vt <- as.data.frame.matrix(table(vam$class, vam$Dx)); vt$class <- rownames(vt); vt$total <- vt$AML + vt$MDS
vt$shown_AML_panel <- vt$AML >= 25; vt$shown_MDS_panel <- vt$MDS >= 25
write_tbl(vt, "A1_validation_class_by_Dx.csv")
val_rec <- data.frame(subset = c("AML", "MDS", "AML+MDS"),
                      n_all = c(sum(vam$Dx == "AML"), sum(vam$Dx == "MDS"), nrow(vam)),
                      n_panel_threshold25 = c(sum(vt$AML[vt$AML >= 25]), sum(vt$MDS[vt$MDS >= 25]), sum(vt$AML[vt$AML >= 25]) + sum(vt$MDS[vt$MDS >= 25])),
                      omitted = c(paste(vt$class[vt$AML < 25], "(", vt$AML[vt$AML < 25], ")", collapse = "; "),
                                  paste(vt$class[vt$MDS < 25], "(", vt$MDS[vt$MDS < 25], ")", collapse = "; "), ""),
                      note = "validate_marcs_external.R::plot_km keeps groups with >= 25 patients; c-indices (fit_model) use all 543 / 492")
write_tbl(val_rec, "A1_validation_n_reconciliation.csv")

# -----------------------------------------------------------------------------
# 5. del(5q) audit
# -----------------------------------------------------------------------------
rv <- read.csv(PATHS$raw_values, stringsAsFactors = FALSE)
clin <- read.delim(PATHS$ipssm_clin, stringsAsFactors = FALSE)
excl <- rv[!rv$ID %in% master$ID, ]
excl_tbl <- as.data.frame(table(source_WHO2016 = excl$WHO_2016, harmonized_WHO2022 = excl$WHO_2022))
excl_tbl <- excl_tbl[excl_tbl$Freq > 0, ]
write_tbl(excl_tbl, "A1_excluded_300_source_vs_harmonized.csv")
master$src_WHO2016 <- rv$WHO_2016[match(master$ID, rv$ID)]
master$src_WHO2016_IWGPM <- clin$WHO_2016[match(master$ID, clin$ID)]
d5 <- master %>% filter(grepl("5q", WHO_2022_preferred) | grepl("5q", ICC_preferred)) %>%
  transmute(ID, cohort, class = class_short, WHO2022_MDS5q = grepl("5q", WHO_2022_preferred), ICC_MDS5q = grepl("5q", ICC_preferred),
            source_WHO2016_raw_values = src_WHO2016, source_WHO2016_IWGPM_file = src_WHO2016_IWGPM,
            source_isolated_del5q = (src_WHO2016 == "MDS-del5q") | (!is.na(src_WHO2016_IWGPM) & src_WHO2016_IWGPM == "MDS-del5q"),
            TP53 = TP53, complex = complex, del5q_flag = X.5, del7 = X.7, del17 = X.17,
            n_drivers_total = n_drivers, n_drivers_excl_TP53 = n_drivers - TP53, n_cyto_excl_5q = n_cyto - X.5,
            BM_BLASTS, HB, PLT, IPSSM_risk, TG)
write_tbl(d5, "A1_del5q_patient_level.csv")
d5sum <- function(flag, label) {
  d <- d5[d5[[flag]], ]
  d$grp <- ifelse(d$class == "TP53-complex", "TP53-complex members", "other classes")
  bind_rows(d %>% mutate(grp = "all"), d) %>% group_by(grp) %>% summarise(
    definition = label, n = n(), TP53_mut = sum(TP53 == 1), complex_karyotype = sum(complex == 1),
    ge1_additional_driver_gene = sum(n_drivers_total >= 1), ge2_additional_driver_genes = sum(n_drivers_total >= 2),
    ge1_driver_gene_excl_TP53 = sum(n_drivers_excl_TP53 >= 1), median_n_driver_excl_TP53 = median(n_drivers_excl_TP53),
    TP53_or_complex_or_other_cyto = sum(TP53 == 1 | complex == 1 | n_cyto_excl_5q >= 1),
    no_lesion_beyond_del5q = sum(TP53 == 0 & complex == 0 & n_cyto_excl_5q == 0 & n_drivers_total == 0),
    median_n_driver_genes = median(n_drivers_total), ge1_additional_cyto_lesion = sum(n_cyto_excl_5q >= 1),
    del7 = sum(del7 == 1), del17 = sum(del17 == 1),
    source_diag_isolated_del5q = sum(source_isolated_del5q, na.rm = TRUE), Bernard = sum(cohort == "Bernard"), Kewan = sum(cohort == "Kewan"), Tazi = sum(cohort == "Tazi"), .groups = "drop")
}
d5s <- bind_rows(d5sum("WHO2022_MDS5q", "WHO 2022 MDS-5q (62)"), d5sum("ICC_MDS5q", "ICC MDS-5q (136)"))
write_tbl(d5s, "A1_del5q_summary.csv")
d5cls <- bind_rows(d5 %>% filter(WHO2022_MDS5q) %>% count(class) %>% mutate(definition = "WHO 2022 MDS-5q"),
                   d5 %>% filter(ICC_MDS5q) %>% count(class) %>% mutate(definition = "ICC MDS-5q"))
write_tbl(d5cls, "A1_del5q_by_class.csv")
d5src <- bind_rows(d5 %>% filter(WHO2022_MDS5q) %>% count(source_WHO2016_raw_values) %>% mutate(definition = "WHO 2022 MDS-5q"),
                   d5 %>% filter(ICC_MDS5q) %>% count(source_WHO2016_raw_values) %>% mutate(definition = "ICC MDS-5q"))
write_tbl(d5src, "A1_del5q_source_diagnosis.csv")
freeze("del5q_WHO2022_n", sum(d5$WHO2022_MDS5q), script = SCRIPT, note = "harmonized WHO 2022 MDS-5q retained; none had source WHO2016 'MDS-del5q'")
freeze("del5q_ICC_n", sum(d5$ICC_MDS5q), script = SCRIPT)
freeze("del5q_excluded_source_isolated_n", sum(excl$WHO_2016 == "MDS-del5q"), script = SCRIPT, note = "raw_values.csv rows not in master with source WHO_2016 == MDS-del5q (plus 84 APL excluded)")
w <- d5s[d5s$definition == "WHO 2022 MDS-5q (62)", ]; ic <- d5s[d5s$definition == "ICC MDS-5q (136)", ]
freeze("del5q_WHO2022_TP53complex_n", w$n[w$grp == "TP53-complex members"], script = SCRIPT)
freeze("del5q_ICC_TP53complex_n", ic$n[ic$grp == "TP53-complex members"], script = SCRIPT)

# -----------------------------------------------------------------------------
# 6. Supp Fig 12 training bars vs text pooled model
# -----------------------------------------------------------------------------
pool <- subsets$pooled_7140
pooled <- cox_lrt(pool, "pooled_risk", "class", label = "pooled 12-level RiskStrat_final + MARCS (old Supp Fig 10/12 training bars)")
pooled_rev <- cox_lrt(pool, "class", "pooled_risk", label = "reverse: MARCS + pooled")
# with the 352 ELN2024-scored patients carrying ELN2024 categories instead of ELN2022
pool$pooled_risk_eln2024_352 <- factor(ifelse(pool$in_3scores, as.character(pool$eln2024_cat), as.character(pool$pooled_risk)))
pooled_b <- cox_lrt(pool, "pooled_risk_eln2024_352", "class", label = "pooled with 352 ELN2024 categories + MARCS")
pooled_c <- cox_lrt(pool, "pooled_risk + AGE + SEX + cohort", "class", label = "pooled + age + sex + cohort + MARCS")
pooled_d <- cox_lrt(pool, "pooled_risk + cohort", "class", label = "pooled + cohort + MARCS")
may <- read.csv(file.path(PATHS$may_tables, "added_value_training_validation_risk_marcs_OS.csv"))
pooled_tbl <- bind_rows(pooled, pooled_rev, pooled_b, pooled_c, pooled_d)
pooled_tbl$may_run_LR_chisq <- c(may$LR_chisq[1], may$LR_chisq[2], NA, NA, NA)
pooled_tbl$may_run_delta_AIC <- c(may$delta_AIC[1], may$delta_AIC[2], NA, NA, NA)
pooled_tbl$may_run_delta_c <- c(may$delta_cindex[1], may$delta_cindex[2], NA, NA, NA)
pooled_tbl$text_values <- c("chi2=196.7, dAIC=180.7, c 0.696->0.707 (NOT reproduced by any specification tried)", "", "", "", "")
write_tbl(pooled_tbl, "A1_pooled_model_reconciliation.csv")
freeze("pooled_7140_LRT_chisq", pooled$LRT_chisq, n = pooled$n, events = pooled$events, subset = "RiskStrat_final != IPSSM_NA", script = SCRIPT,
       note = "pooled 12-level factor + 9-class; reproduces old Supp Fig 10/12 training bars (May run 459.8 / 443.8 / 0.044); text 196.7/180.7 not reproducible")
freeze("pooled_7140_delta_AIC", pooled$delta_AIC, n = pooled$n, events = pooled$events, script = SCRIPT)
freeze("pooled_7140_c_base", pooled$c_base, n = pooled$n, script = SCRIPT); freeze("pooled_7140_c_ext", pooled$c_ext, n = pooled$n, script = SCRIPT)

message("A1 done")
