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
# D2_audit_sample_and_class_names.R
#  (a) item 20: stratified random audit sample of the v3 rule set (seed 20261106): 10 patients per WHO 2022 entity,
#      then topped up to 10 per ICC 2022 entity (patients already sampled count toward the ICC quota). Blinded file
#      (rule inputs only, NO labels) + answer key. -> audit/
#  (b) class display names v3 (tables/class_names_v3.csv) and the composition of the rearrangement-defined class
source(file.path(MARCS_ROOT, "pipeline/class_analyses/C0v3_setup_labels.R"))
S <- "D2_audit_sample_and_class_names.R"; m <- master
AUD <- file.path(PATHS$out, "audit"); dir.create(AUD, showWarnings = FALSE)
set.seed(20261106)
pick <- character()
for (lv in levels(droplevels(m$WHO22s))) { ids <- m$ID[m$WHO22s == lv]; pick <- c(pick, if (length(ids) <= 10) ids else sample(ids, 10)) }
for (lv in levels(droplevels(m$ICC22s))) { ids <- m$ID[m$ICC22s == lv]; have <- sum(ids %in% pick); need <- 10 - have
  if (need > 0) { cand <- setdiff(ids, pick); pick <- c(pick, if (length(cand) <= need) cand else sample(cand, need)) } }
a <- m[match(pick, m$ID), ]
a <- a[sample(nrow(a)), ]                        # random order: no entity blocks
a$audit_id <- sprintf("A%03d", seq_len(nrow(a)))
tp53_state <- ifelse(a$cohort != "Bernard", "not recorded (TP53 status only)", ifelse(a$TP53 == 0, "wild type", ifelse(a$tp53_multi_src == 1, "multi-hit (IWG-PM allelic state)", "single-hit (IWG-PM allelic state)")))
blind <- data.frame(audit_id = a$audit_id, cohort = ifelse(a$cohort == "Bernard", "IWG-PM", as.character(a$cohort)),
  source_WHO2016_dx = a$WHO_2016_raw, BM_blasts_pct = a$BM_BLASTS, PB_blasts_pct = a$pb_blast,
  ring_sideroblasts_pct = a$rs_pct, history_antecedent_haem_disorder = a$history_mds, therapy_related = a$therapy_related,
  TP53_allelic_state = tp53_state, CEBPA_level_0wt_1single_2biallelic = a$CEBPA_level, stringsAsFactors = FALSE)
for (g in setdiff(GENES32, "CEBPA")) blind[[g]] <- a[[g]]
cy <- c(X.8 = "plus8", complex = "complex_karyotype", X.17 = "minus17_del17p", X.5 = "minus5_del5q", X.7 = "minus7_del7q", inv.16. = "inv16", inv.3. = "inv3_t3_3",
        t.6.9. = "t6_9", t.8.21. = "t8_21", t.9.11. = "t9_11", t.9.22. = "t9_22", t.v.11. = "tv_11")
for (v in names(cy)) blind[[cy[[v]]]] <- a[[v]]
blind$translocations_measured <- ifelse(a$cohort == "Kewan", "no (none recorded in Kewan)", ifelse(a$cohort == "Bernard", "from karyotype; t(8;21)/inv(16) absent by cohort definition", "yes"))
blind$PB_blasts_recorded <- !is.na(a$pb_blast)
key <- data.frame(audit_id = a$audit_id, ID = a$ID, cohort = blind$cohort, WHO2022_v3 = a$WHO22, WHO2022_v3_short = as.character(a$WHO22s), WHO2022_qualifier = a$WHO22_qualifier,
  WHO2022_rule = a$WHO22_rule, WHO2022_assessable = a$WHO22_assessable, WHO2022_provisional = a$WHO22_prov, WHO2022_reason_not_assessable = a$WHO22_reason_na,
  ICC2022_v3 = a$ICC22, ICC2022_v3_short = as.character(a$ICC22s), ICC2022_qualifier = a$ICC22_qualifier, ICC2022_rule = a$ICC22_rule, ICC2022_assessable = a$ICC22_assessable,
  ICC2022_provisional = a$ICC22_prov, ICC2022_reason_not_assessable = a$ICC22_reason_na, missing_inputs_WHO = a$WHO22_missing, missing_inputs_ICC = a$ICC22_missing, stringsAsFactors = FALSE)
write.csv(blind, file.path(AUD, "D2_audit_sample_blinded.csv"), row.names = FALSE, na = "")
write.csv(key, file.path(AUD, "D2_audit_answer_key.csv"), row.names = FALSE, na = "")
strat <- bind_rows(key %>% count(system = "WHO 2022", entity = WHO2022_v3_short), key %>% count(system = "ICC 2022", entity = ICC2022_v3_short)) %>%
  left_join(bind_rows(m %>% count(system = "WHO 2022", entity = as.character(WHO22s), name = "n_population"), m %>% count(system = "ICC 2022", entity = as.character(ICC22s), name = "n_population")), by = c("system", "entity"))
write.csv(strat, file.path(AUD, "D2_audit_sample_strata.csv"), row.names = FALSE)
writeLines(c("Audit sample (item 20), labels v3, seed 20261106.",
  "Sampling: 10 random patients per WHO 2022 v3 entity (all if fewer), then topped up to 10 per ICC 2022 v3 entity, patients already drawn counting toward the ICC quota; rows shuffled.",
  sprintf("Rows: %d. Blinded file: D2_audit_sample_blinded.csv (rule inputs only). Answer key: D2_audit_answer_key.csv (join on audit_id). Strata: D2_audit_sample_strata.csv.", nrow(blind)),
  "Inputs NOT available in any cohort (rater should not request them): TP53/SF3B1/CEBPA VAF, CEBPA bZIP status, morphology, monocytes for CMML criteria, Auer rods, del(11q), del(12p), -13/del(13q), i(17q), idic(X)(q13), del(20q), germline status.",
  "Blasts: BM for all; PB only in IWG-PM. TP53 allelic state only in IWG-PM. Ring sideroblasts only in IWG-PM. History of antecedent disorder/therapy-related only in the Tazi NCRI subset (NA elsewhere).",
  "MDS/MPN entities were taken from the source WHO 2016 diagnosis (source_WHO2016_dx)."), file.path(AUD, "README_audit.txt"))
freeze("D2_audit_rows", nrow(blind), subset = "audit sample", script = S)

# (b) class names and rearrangement-defined composition
cn <- data.frame(internal_level = CLASS_LEVELS, short_6nov = unname(CLASS_SHORT), display_v3 = unname(CLASS_DISPLAY_V3[CLASS_LEVELS]), n = as.integer(table(m$class)[CLASS_LEVELS]),
                 display = local({ d <- read.csv(file.path(MARCS_ROOT, "docs/class_names.csv"), stringsAsFactors = FALSE, encoding = "UTF-8"); d$display[match(CLASS_LEVELS, d$internal_level)] }))
write_tbl(cn, "class_names_v3.csv")
rd <- m[m$class == "rearrangement-defined AML", ]; n <- nrow(rd)
fus <- c("t.8.21.", "inv.16.", "t.6.9.", "t.9.11.", "t.v.11.", "inv.3.", "t.9.22.")
anyf <- rowSums(rd[, fus]) > 0
comp <- data.frame(item = c("n", "any recurrent fusion/rearrangement feature (t(8;21), inv(16), t(6;9), t(9;11), t(v;11), inv(3), t(9;22))",
                            "fusion feature excluding 11q23 in complex karyotype", "CEBPA biallelic (level 2)", "CEBPA any", "neither fusion feature nor CEBPA any",
                            "Kewan members (translocations not measured)", "BM blasts >=20%", "age, median (IQR)", "number of drivers (32 genes), median"),
                   value = c(n, sum(anyf), sum(anyf & !((rd$t.9.11. == 1 | rd$t.v.11. == 1) & rd$complex == 1 & rowSums(rd[, setdiff(fus, c("t.9.11.", "t.v.11."))]) == 0)),
                             sum(rd$CEBPA_level == 2), sum(rd$CEBPA_level > 0), sum(!anyf & rd$CEBPA_level == 0), sum(rd$cohort == "Kewan"), sum(rd$BM_BLASTS >= 20),
                             sprintf("%.0f (%.0f-%.0f)", median(rd$AGE), quantile(rd$AGE, .25), quantile(rd$AGE, .75)), median(rd$n_drivers)))
comp$pct <- suppressWarnings(ifelse(grepl("^[0-9]+$", comp$value) & !comp$item %in% c("n", "number of drivers (32 genes), median"), round(100 * as.numeric(comp$value) / n, 1), NA))
feat <- data.frame(feature = c(GENES32, CYTO12), pct_in_class = sapply(c(GENES32, CYTO12), function(v) 100 * mean(rd[[v]] > 0)),
                   pct_outside = sapply(c(GENES32, CYTO12), function(v) 100 * mean(m[[v]][m$class != "rearrangement-defined AML"] > 0)))
feat$feature <- unname(c(setNames(GENES32, GENES32), feature_names[CYTO12])[feat$feature]); feat <- feat[order(-feat$pct_in_class), ]
feat$ratio <- feat$pct_in_class / pmax(feat$pct_outside, 0.01)
nofus <- rd[!anyf, ]
feat_nf <- data.frame(feature = c(GENES32, CYTO12), pct_in_nonfusion_members = sapply(c(GENES32, CYTO12), function(v) 100 * mean(nofus[[v]] > 0)))
feat_nf$feature <- unname(c(setNames(GENES32, GENES32), feature_names[CYTO12])[feat_nf$feature]); feat_nf <- feat_nf[order(-feat_nf$pct_in_nonfusion_members), ]
write_tbl(comp, "D2_rearrangement_class_composition.csv"); write_tbl(feat, "D2_rearrangement_class_feature_freq.csv"); write_tbl(head(feat_nf, 15), "D2_rearrangement_class_nonfusion_members_top_features.csv")
fus_tab <- data.frame(fusion = feature_names[fus], n = colSums(rd[, fus]), pct = round(100 * colSums(rd[, fus]) / n, 1)); write_tbl(fus_tab, "D2_rearrangement_class_fusions.csv")
print(cn); print(comp); print(head(feat, 12)); print(head(feat_nf, 10)); print(fus_tab); print(table(strat$system)); cat("audit rows", nrow(blind), "\n")
