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
# D0_labels_v3_changes.R — labels v3 (items 16, 18, 19, 25): old (6 Nov) -> v3 tables and item-specific counts
#   needs: label_analyses/tables/C0_labels_patient_level.csv (6 Nov per-patient labels) and the D1 re-runs (v3_C*.csv)
source(file.path(MARCS_ROOT, "pipeline/class_analyses/C0v3_setup_labels.R"))
S <- "D0_labels_v3_changes.R"; m <- master
old <- read.csv(file.path(MARCS_ROOT, "pipeline/label_analyses/tables/C0_labels_patient_level.csv"), stringsAsFactors = FALSE)
stopifnot(identical(old$ID, m$ID))
m$WHO_6nov <- shortw(old$WHO22); m$ICC_6nov <- shorti(old$ICC22)
m$WHOv3 <- as.character(m$WHO22s); m$ICCv3 <- as.character(m$ICC22s)
# (1) label counts 6 Nov vs v3
cnt <- function(o, n, sys) { lv <- union(names(table(o)), names(table(n)))
  data.frame(system = sys, label = lv, n_6nov = as.integer(table(factor(o, lv))), n_v3 = as.integer(table(factor(n, lv)))) %>% mutate(change = n_v3 - n_6nov) }
LC <- rbind(cnt(m$WHO_6nov, m$WHOv3, "WHO 2022"), cnt(m$ICC_6nov, m$ICCv3, "ICC 2022"))
write_tbl(LC, "D0_label_counts_6nov_vs_v3.csv")
# (2) patient-level transitions
TR <- bind_rows(m %>% filter(WHO_6nov != WHOv3) %>% count(system = "WHO 2022", from_6nov = WHO_6nov, to_v3 = WHOv3, cohort),
                m %>% filter(ICC_6nov != ICCv3) %>% count(system = "ICC 2022", from_6nov = ICC_6nov, to_v3 = ICCv3, cohort))
write_tbl(TR, "D0_label_transitions_6nov_to_v3.csv")
freeze("D0_WHO_changed", sum(m$WHO_6nov != m$WHOv3), n = 7180, subset = "all", script = S)
freeze("D0_ICC_changed", sum(m$ICC_6nov != m$ICCv3), n = 7180, subset = "all", script = S)
# (3) item 19: KMT2A
k <- m[(m$t.9.11. == 1 | m$t.v.11. == 1), ]
K19 <- k %>% mutate(in_CK = complex == 1) %>% count(cohort, in_CK, class = class_short, WHO_6nov, WHOv3, ICC_6nov, ICCv3)
write_tbl(K19, "D0_item19_KMT2A_11q23_patients.csv")
freeze("D0_item19_11q23_in_CK", sum(k$complex == 1 & k$NPM1 == 0), n = nrow(k), subset = "11q23 feature carriers", script = S,
       note = paste(names(table(k$cohort[k$complex == 1 & k$NPM1 == 0])), table(k$cohort[k$complex == 1 & k$NPM1 == 0]), collapse = ", "))
# (4) item 18: Kewan 10-19%
kw <- m[m$cohort == "Kewan" & m$BM_BLASTS >= 10 & m$BM_BLASTS < 20, ]
K18 <- kw %>% count(ICC_6nov, ICCv3, ICC_prov_v3 = as.character(ICC22s_prov), class = class_short)
write_tbl(K18, "D0_item18_Kewan_10_19_ICC.csv")
freeze("D0_item18_Kewan_10_19_n", nrow(kw), n = nrow(kw), subset = "Kewan BM 10-19%", script = S,
       note = sprintf("v3 ICC not assessable %d; assessable %d (%s)", sum(!kw$ICC22_assessable), sum(kw$ICC22_assessable), paste(names(table(kw$ICCv3[kw$ICC22_assessable])), table(kw$ICCv3[kw$ICC22_assessable]), collapse = ", ")))
# (5) item 16: biTP53 basis
bi <- m[m$WHO22s %in% c("MDS-biTP53", "MDS-biTP53 (presumptive)") | m$WHO_6nov == "MDS-biTP53", ]
K16 <- bi %>% count(cohort, basis = WHO22_biTP53_basis, WHO_6nov, WHOv3, WHO_strict = shortw(WHO22_biTP53strict), inside_TP53complex = class == "TP53-complex")
write_tbl(K16, "D0_item16_biTP53_basis.csv")
kb <- m[m$cohort == "Kewan" & m$WHO_6nov == "MDS-biTP53", ]
freeze("D0_item16_Kewan_49_split", sum(kb$X.17 == 1), n = nrow(kb), subset = "Kewan 6 Nov MDS-biTP53", script = S,
       note = sprintf("-17/del(17p) (WHO-conformant) %d; CK only %d", sum(kb$X.17 == 1), sum(kb$X.17 == 0 & kb$complex == 1)))
tc <- m[m$class == "TP53-complex", ]
freeze("D0_item16_TP53c_biTP53", sum(tc$WHOv3 == "MDS-biTP53"), n = 613, subset = "TP53-complex", script = S,
       note = sprintf("conformant %d (IWG-PM allelic %d, -17 %d); presumptive %d; 6 Nov %d; strict sensitivity: biTP53 %d", sum(tc$WHOv3 == "MDS-biTP53"),
                      sum(tc$WHOv3 == "MDS-biTP53" & tc$cohort == "Bernard"), sum(tc$WHOv3 == "MDS-biTP53" & tc$cohort != "Bernard"), sum(tc$WHOv3 == "MDS-biTP53 (presumptive)"), sum(tc$WHO_6nov == "MDS-biTP53"),
                      sum(tc$WHO22_biTP53strict == "MDS with biallelic TP53 inactivation")))
# (6) item 25 checks
plus8 <- m[m$WHO_6nov == "AML-DD" | m$WHOv3 == "AML-DD", ]; p8 <- plus8[plus8$X.8 == 1 & plus8$WHOv3 == "AML-DD", ]
K25 <- rbind(
  data.frame(check = "WHO AML-DD with +8 -> ICC label", value = paste(names(table(p8$ICCv3)), table(p8$ICCv3), collapse = "; "), n = nrow(p8)),
  data.frame(check = "therapy-related (Tazi NCRI secondary == 3) in the 7,180", value = paste(names(table(m$cohort[m$therapy_related %in% TRUE])), table(m$cohort[m$therapy_related %in% TRUE]), collapse = "; "), n = sum(m$therapy_related %in% TRUE)),
  data.frame(check = "therapy-related in source file Tazi_NCRIUK_AML.csv (all rows)", value = "", n = sum(taz_src$secondary == 3, na.rm = TRUE)),
  data.frame(check = "therapy-related by v3 WHO label", value = paste(names(table(m$WHOv3[m$therapy_related %in% TRUE])), table(m$WHOv3[m$therapy_related %in% TRUE]), collapse = "; "), n = sum(m$therapy_related %in% TRUE)),
  data.frame(check = "BCR::ABL1 AML (WHO; provisional flag)", value = paste(names(table(m$cohort[m$WHOv3 == "AML-BCR::ABL1"])), table(m$cohort[m$WHOv3 == "AML-BCR::ABL1"]), collapse = "; "), n = sum(m$WHOv3 == "AML-BCR::ABL1")),
  data.frame(check = "rule MDS-SF3B1 (WHO) with PB blasts 1-<2% (would fail a PB <1% criterion)", value = "IWG-PM", n = sum(m$WHOv3 == "MDS-SF3B1" & !is.na(m$pb_blast) & m$pb_blast >= 1 & m$pb_blast < 2)),
  data.frame(check = "rule MDS-SF3B1 (ICC) with PB blasts 1-<2%", value = "IWG-PM", n = sum(m$ICCv3 == "MDS-SF3B1" & !is.na(m$pb_blast) & m$pb_blast >= 1 & m$pb_blast < 2)),
  data.frame(check = "rule MDS-SF3B1 (WHO) with PB recorded", value = "IWG-PM", n = sum(m$WHOv3 == "MDS-SF3B1" & !is.na(m$pb_blast))),
  data.frame(check = "CEBPA level 1 (single; possible WHO under-call)", value = paste(names(table(m$cohort[m$CEBPA_level == 1])), table(m$cohort[m$CEBPA_level == 1]), collapse = "; "), n = sum(m$CEBPA_level == 1)),
  data.frame(check = "CEBPA level 2 (biallelic proxy; possible over-call)", value = paste(names(table(m$cohort[m$CEBPA_level == 2])), table(m$cohort[m$CEBPA_level == 2]), collapse = "; "), n = sum(m$CEBPA_level == 2)),
  data.frame(check = "MDS/MPN-RS-T: SF3B1-mutated (WHO MDS/MPN-SF3B1-T) / SF3B1 wt (WHO MDS/MPN-RS-T; ICC MDS/MPN-RS-T, NOS)", value = sprintf("%d / %d", sum(m$WHOv3 == "MDS/MPN-SF3B1-T"), sum(m$WHOv3 == "MDS/MPN-RS-T")), n = sum(m$WHOv3 %in% c("MDS/MPN-SF3B1-T", "MDS/MPN-RS-T"))))
write_tbl(K25, "D0_item25_checks.csv")
# (7) old(6 Nov) -> v3 item table from the C2/C3/C4/C5 old_to_new tables (both 'new' columns)
j <- function(f) { a <- read.csv(file.path(file.path(MARCS_ROOT, "pipeline/label_analyses/tables"), f), stringsAsFactors = FALSE); b <- read.csv(file.path(PATHS$tables, paste0("v3_", f)), stringsAsFactors = FALSE)
  merge(a[, c("item", "old", "new")], b[, c("item", "new")], by = "item", suffixes = c("_6nov", "_v3"), all = TRUE) %>% transmute(source = f, item, WHO27_ICC27_27oct = old, value_6nov = new_6nov, value_v3 = new_v3, changed = value_6nov != value_v3) }
ON <- bind_rows(j("C2_old_to_new_numbers.csv"), j("C4_old_to_new_numbers.csv"))
# add model-level rows (C3/C5)
k6 <- function(f) read.csv(file.path(file.path(MARCS_ROOT, "pipeline/label_analyses/tables"), f), stringsAsFactors = FALSE); kv <- function(f) read.csv(file.path(PATHS$tables, paste0("v3_", f)), stringsAsFactors = FALSE)
a <- k6("C3_mdsaml_subtype_counts.csv"); b <- kv("C3_mdsaml_subtype_counts.csv")
ON <- bind_rows(ON, data.frame(source = "C3_mdsaml_subtype_counts.csv", item = paste("ICC MDS/AML subtype n (IWG-PM/Kewan/Tazi):", a$subtype), WHO27_ICC27_27oct = as.character(a$old_n),
  value_6nov = sprintf("%d (%d/%d/%d)", a$new_n, a$new_IWGPM, a$new_Kewan, a$new_Tazi), value_v3 = sprintf("%d (%d/%d/%d)", b$new_n, b$new_IWGPM, b$new_Kewan, b$new_Tazi), changed = TRUE))
a <- k6("C3_mdsaml_stratified_cox.csv"); b <- kv("C3_mdsaml_stratified_cox.csv")
ON <- bind_rows(ON, data.frame(source = "C3_mdsaml_stratified_cox.csv", item = a$model, WHO27_ICC27_27oct = "", value_6nov = sprintf("chisq %.1f (%d df) P=%s, n=%d", a$chisq, a$df, fmt_p(a$p), a$n),
  value_v3 = sprintf("chisq %.1f (%d df) P=%s, n=%d", b$chisq, b$df, fmt_p(b$p), b$n), changed = TRUE))
a <- k6("C3_mdsaml_OS_logrank_by_subtype.csv"); b <- kv("C3_mdsaml_OS_logrank_by_subtype.csv")
ON <- bind_rows(ON, data.frame(source = "C3_mdsaml_OS_logrank_by_subtype.csv", item = paste("MDS/AML OS log-rank by class:", a$subtype, a$scope), WHO27_ICC27_27oct = "",
  value_6nov = sprintf("P=%s (n=%d, k=%d)", fmt_p(a$p), a$n, a$k), value_v3 = sprintf("P=%s (n=%d, k=%d)", fmt_p(b$p), b$n, b$k), changed = TRUE))
a <- k6("C3_mdsaml_CIF_gray_IWGPM.csv"); b <- kv("C3_mdsaml_CIF_gray_IWGPM.csv")
ON <- bind_rows(ON, data.frame(source = "C3_mdsaml_CIF_gray_IWGPM.csv", item = paste("IWG-PM MDS/AML", a$test), WHO27_ICC27_27oct = "", value_6nov = sprintf("P=%s (n=%d, AML %d)", fmt_p(a$p), a$n, a$aml_events),
  value_v3 = sprintf("P=%s (n=%d, AML %d)", fmt_p(b$p), b$n, b$aml_events), changed = TRUE))
a <- k6("C5_ICC_TP53_outside_HR_uncertainty.csv"); b <- kv("C5_ICC_TP53_outside_HR_uncertainty.csv")
ON <- bind_rows(ON, data.frame(source = "C5_ICC_TP53_outside_HR_uncertainty.csv", item = paste("ICC TP53 outside vs inside OS HR:", a$model), WHO27_ICC27_27oct = "",
  value_6nov = sprintf("%.2f (%.2f-%.2f) P=%s n=%d", a$HR, a$lo, a$hi, fmt_p(a$p), a$n), value_v3 = sprintf("%.2f (%.2f-%.2f) P=%s n=%d", b$HR, b$lo, b$hi, fmt_p(b$p), b$n), changed = TRUE))
a <- k6("C1_concordance_kappa.csv"); b <- kv("C1_concordance_kappa.csv")
ON <- bind_rows(ON, data.frame(source = "C1_concordance_kappa.csv", item = paste("kappa:", a$comparison), WHO27_ICC27_27oct = "", value_6nov = sprintf("%.3f (n=%d)", a$kappa, a$n),
  value_v3 = sprintf("%.3f (%.3f-%.3f) (n=%d)", b$kappa, b$kappa_lo, pmin(1, b$kappa_hi), b$n), changed = TRUE))
ON$changed <- ON$value_6nov != ON$value_v3 | is.na(ON$value_6nov) != is.na(ON$value_v3)
write_tbl(ON, "D0_old_6nov_to_v3_numbers.csv")
# (8) per-patient audit file v3 (adds v3 columns)
aud <- m[, c("ID", "cohort", "class", "class_display_v3", "BM_BLASTS", "pb_blast", "TP53", "tp53_multi_src", "complex", "X.5", "X.7", "X.17", "X.8", "NPM1", "CEBPA_level", TRANSLOC, "SF3B1", "RUNX1", "rs_pct",
             "history_mds", "therapy_related", "WHO_2016_raw", "WHO22", "WHO22_full", "WHO22_prov", "WHO22_rule", "WHO22_assessable", "WHO22_reason_na", "WHO22_missing", "WHO22_biTP53_basis", "WHO22_biTP53strict", "WHO22_KMT2Ack_sens",
             "ICC22", "ICC22_full", "ICC22_prov", "ICC22_rule", "ICC22_assessable", "ICC22_reason_na", "ICC22_missing", "ICC22_KMT2Ack_sens", "WHO_6nov", "ICC_6nov")]
write_tbl(aud, "C0v3_labels_patient_level.csv")
print(LC[LC$change != 0, ]); print(K25); print(ON[ON$changed %in% TRUE, c("item", "value_6nov", "value_v3")], right = FALSE)
