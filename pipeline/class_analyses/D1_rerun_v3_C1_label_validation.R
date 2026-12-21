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
# C1_label_validation.R — validation of the explicit WHO 2022 / ICC 2022 rules
#   (1) label counts by cohort, not-assessable counts and reasons, rules fired
#   (2) concordance with trustworthy source labels:
#       Tazi (AML trial cohorts): source WHO 2016 genetic entities; source WHO_2022_raw / ICC_raw
#       IWG-PM (MDS): source WHO 2016 diagnosis (blast tier, RS, MDS/MPN), source TP53 allelic state
#   (3) Cohen's kappa + discordant cases listed by type
#   (4) old (WHO_27 / ICC_27, 27 Oct) -> new label cross-tabs
#   (5) multi-hit proxy (TP53 + CK or -17/17p) vs IWG-PM allelic state
source(file.path(MARCS_ROOT, "pipeline/class_analyses/C0v3_setup_labels.R"))
S <- "D1_rerun_v3:v3_C1_label_validation.R"
m <- master

kappa_u <- function(a, b) {
  lv <- union(unique(a), unique(b)); a <- factor(a, lv); b <- factor(b, lv)
  t <- table(a, b); n <- sum(t); po <- sum(diag(t)) / n; pe <- sum(rowSums(t) * colSums(t)) / n^2
  se <- sqrt(po * (1 - po) / (n * (1 - pe)^2))
  c(n = n, agree = po, kappa = (po - pe) / (1 - pe), kappa_lo = (po - pe) / (1 - pe) - 1.96 * se, kappa_hi = (po - pe) / (1 - pe) + 1.96 * se)
}
disc_table <- function(src, rule, label) {
  d <- data.frame(source = src, rule = rule)
  d <- d[d$source != d$rule, ]
  if (!nrow(d)) return(data.frame(comparison = label, source = character(), rule = character(), n = integer()))
  out <- as.data.frame(table(d$source, d$rule), stringsAsFactors = FALSE); names(out) <- c("source", "rule", "n")
  out <- out[out$n > 0, ]; out <- out[order(-out$n), ]; out$comparison <- label; out[, c("comparison", "source", "rule", "n")]
}

# ---------------- (1) counts ----------------
cnt_w <- as.data.frame.matrix(table(m$WHO22s, m$cohort)); cnt_w$total <- rowSums(cnt_w); cnt_w <- cbind(label = rownames(cnt_w), cnt_w)
cnt_i <- as.data.frame.matrix(table(m$ICC22s, m$cohort)); cnt_i$total <- rowSums(cnt_i); cnt_i <- cbind(label = rownames(cnt_i), cnt_i)
write_tbl(cnt_w, "v3_C1_WHO2022_counts_by_cohort.csv"); write_tbl(cnt_i, "v3_C1_ICC2022_counts_by_cohort.csv")
rules <- bind_rows(m %>% count(system = "WHO 2022", rule = WHO22_rule, cohort),
                   m %>% count(system = "ICC 2022", rule = ICC22_rule, cohort)) %>% tidyr::pivot_wider(names_from = cohort, values_from = n, values_fill = 0)
write_tbl(rules, "v3_C1_rules_fired_by_cohort.csv")
na_tab <- bind_rows(m %>% filter(!WHO22_assessable) %>% count(system = "WHO 2022", reason = WHO22_reason_na, cohort, provisional = as.character(WHO22s_prov)),
                    m %>% filter(!ICC22_assessable) %>% count(system = "ICC 2022", reason = ICC22_reason_na, cohort, provisional = as.character(ICC22s_prov)))
write_tbl(na_tab, "v3_C1_not_assessable_by_reason.csv")
miss <- bind_rows(lapply(c("WHO22_missing", "ICC22_missing"), function(v) {
  x <- strsplit(m[[v]], "; "); d <- data.frame(system = v, cohort = rep(m$cohort, lengths(x)), flag = unlist(x)); d <- d[d$flag != "", ]
  d %>% count(system, flag, cohort) %>% tidyr::pivot_wider(names_from = cohort, values_from = n, values_fill = 0) }))
write_tbl(miss, "v3_C1_missing_input_flags_by_cohort.csv")
freeze("v3_C1_WHO22_not_assessable", sum(!m$WHO22_assessable), n = 7180, subset = "all", script = S, note = "Kewan BM>=20% without NPM1/CEBPA (translocations unmeasured) 235; source-AML with BM<20% 127 (Tazi 122, Kewan 5); BCR::ABL1 <20% 1")
freeze("v3_C1_ICC22_not_assessable", sum(!m$ICC22_assessable), n = 7180, subset = "all", script = S)
freeze("v3_C1_WHO22_not_assessable_Kewan_transloc", sum(m$WHO22_reason_na != "" & grepl("Kewan", m$WHO22_reason_na)), n = 1357, subset = "Kewan", script = S)
freeze("v3_C1_WHO22_not_assessable_srcAML_lowBM", sum(grepl("source AML", m$WHO22_reason_na)), subset = "Tazi+Kewan", script = S)
freeze("v3_C1_ICC22_not_assessable_srcAML_lowBM", sum(grepl("source AML", m$ICC22_reason_na)), subset = "Tazi+Kewan", script = S)

# ---------------- (2a) Tazi: rules vs source WHO 2016 genetic entities ----------------
tz <- m[m$cohort == "Tazi", ]
map16 <- c("AML NPM1" = "AML-NPM1", "AML t(8;21)" = "AML-RUNX1::RUNX1T1", "AML inv(16)" = "AML-CBFB::MYH11", "AML t(6;9)" = "AML-DEK::NUP214",
           "AML t(9;11)" = "AML-KMT2A", "AML inv(3)" = "AML-MECOM", "AML CEBPAbi" = "AML-CEBPA")
gen <- tz$WHO_2016_raw %in% names(map16)
w16 <- data.frame(src = unname(map16[tz$WHO_2016_raw[gen]]), rule = as.character(tz$WHO22s[gen]))
k_t16 <- kappa_u(w16$src, w16$rule)
# reverse direction: rule-defined genetic entities among non-genetic source labels (AML MRC / NOS / RUNX1)
rev16 <- tz %>% filter(!gen) %>% count(source_WHO2016 = WHO_2016_raw, rule_WHO2022 = as.character(WHO22s))
write_tbl(rev16, "v3_C1_Tazi_nongenetic_WHO2016_to_rule_WHO2022.csv")
d_t16 <- disc_table(w16$src, w16$rule, "Tazi: source WHO 2016 genetic entity vs rule WHO 2022")

# ---------------- (2b) Tazi: rules vs source WHO_2022_raw and ICC_raw ----------------
mapw <- c("AML NPM1" = "AML-NPM1", "AML t(8;21)" = "AML-RUNX1::RUNX1T1", "AML inv(16)" = "AML-CBFB::MYH11", "AML t(6;9)" = "AML-DEK::NUP214",
          "AML t(v;11)" = "AML-KMT2A", "AML inv(3)" = "AML-MECOM", "AML CEBPAbi" = "AML-CEBPA", "AML MRC" = "AML-MR", "AML NOS" = "AML-DD",
          "MDS-IB1" = "MDS-IB1", "MDS-IB2" = "MDS-IB2", "MDS-LB" = "MDS-LB", "MDS-5q" = "MDS-5q", "MDS-SF3B1" = "MDS-SF3B1",
          "CMML" = "CMML", "aCML" = "MDS/MPN-N", "MDS/MPN-RS-T" = "MDS/MPN-RS-T", "MDS/MPN-U" = "MDS/MPN-NOS")
mapi <- c("AML NPM1" = "AML-NPM1", "AML t(8;21)" = "AML t(8;21)", "AML inv(16)" = "AML inv(16)", "AML t(6;9)" = "AML t(6;9)", "AML t(9;11)" = "AML t(9;11)",
          "AML inv(3)" = "AML inv(3)/t(3;3)", "AML CEBPAbi" = "AML-CEBPA", "AML t(9;22)" = "AML t(9;22)", "AML TP53" = "AML-TP53",
          "AML MR-Gen" = "AML-MR-Gen", "AML MR-Cyto" = "AML-MR-Cyto", "AML NOS" = "AML-NOS", "MDS/AML MR-Gen" = "MDS/AML-MR-Gen",
          "MDS/AML MR-Cyto" = "MDS/AML-MR-Cyto", "MDS/AML NOS" = "MDS/AML-NOS", "MDS/AML TP53" = "MDS/AML-TP53", "MDS-TP53" = "MDS-TP53",
          "MDS-5q" = "MDS-del(5q)", "MDS-SF3B1" = "MDS-SF3B1", "MDS-EB" = "MDS-EB", "MDS-LB" = "MDS-NOS", "CMML" = "CMML", "aCML" = "aCML",
          "MDS/MPN-RS-T" = "MDS/MPN-RS-T", "MDS/MPN-U" = "MDS/MPN-NOS")
mw <- function(x) { y <- unname(mapw[x]); y[is.na(y)] <- paste0("src:", x[is.na(y)]); y }
mi <- function(x) { y <- unname(mapi[x]); y[is.na(y)] <- paste0("src:", x[is.na(y)]); y }
# MDS/MPN-RS-T source label vs the rule's SF3B1 split: count both rule variants as the same family
fam_mpn <- function(x) sub("MDS/MPN-SF3B1-T", "MDS/MPN-RS-T", sub("MDS/MPN-T-SF3B1", "MDS/MPN-RS-T", x))
ok_t <- tz$WHO22_assessable & !is.na(tz$WHO_2022_raw)
k_tw <- kappa_u(mw(tz$WHO_2022_raw[ok_t]), as.character(tz$WHO22s[ok_t]))
d_tw <- disc_table(mw(tz$WHO_2022_raw[ok_t]), as.character(tz$WHO22s[ok_t]), "Tazi: source WHO_2022_raw vs rule WHO 2022")
ok_ti <- tz$ICC22_assessable & !is.na(tz$ICC_raw)
k_ti <- kappa_u(mi(tz$ICC_raw[ok_ti]), as.character(tz$ICC22s[ok_ti]))
d_ti <- disc_table(mi(tz$ICC_raw[ok_ti]), as.character(tz$ICC22s[ok_ti]), "Tazi: source ICC_raw vs rule ICC 2022")

# ---------------- (2c) IWG-PM: rules vs source WHO 2016 (tier, RS, MDS/MPN) ----------------
iw <- m[m$cohort == "Bernard", ]
src_tier <- function(x) ifelse(x == "MDS-EB1", "IB1/EB", ifelse(x == "MDS-EB2", "IB2/MDS-AML",
                        ifelse(x %in% c("CMML", "aCML", "MDS/MPN-RS-T", "MDS/MPN-U"), "MDS/MPN", "LB family")))
rule_tier_w <- function(x) ifelse(x == "MDS-IB1", "IB1/EB", ifelse(x == "MDS-IB2", "IB2/MDS-AML",
                          ifelse(x %in% c("MDS-LB", "MDS-SF3B1", "MDS-5q"), "LB family", ifelse(x == "MDS-biTP53", "biTP53",
                          ifelse(grepl("^CMML|^MDS/MPN", x), "MDS/MPN", ifelse(grepl("^AML", x), "AML (genetic)", "other"))))))
# tier agreement among those the rule does not move to a genetically defined entity (biTP53 / AML-defining)
iw$src_tier <- src_tier(iw$WHO_2016_raw); iw$rule_tier <- rule_tier_w(as.character(iw$WHO22s))
okb <- iw$WHO22_assessable & iw$WHO_2016_raw != "other"
tier_tab <- iw[okb, ] %>% count(source_WHO2016 = WHO_2016_raw, source_tier = src_tier, rule_tier, rule_WHO2022 = as.character(WHO22s))
write_tbl(tier_tab, "v3_C1_IWGPM_source_WHO2016_vs_rule_WHO2022.csv")
okb2 <- okb & !iw$rule_tier %in% c("biTP53", "AML (genetic)")
k_bt <- kappa_u(iw$src_tier[okb2], iw$rule_tier[okb2])
d_bt <- disc_table(iw$src_tier[okb2], iw$rule_tier[okb2], "IWG-PM: source WHO 2016 blast tier vs rule WHO 2022 tier")
# PB contribution: tier with BM only
bm_only_tier <- ifelse(iw$BM_BLASTS >= 10, "IB2/MDS-AML", ifelse(iw$BM_BLASTS >= 5, "IB1/EB", "LB family"))
iw$tier_bmonly <- bm_only_tier
k_bt_bm <- kappa_u(iw$src_tier[okb2 & iw$src_tier != "MDS/MPN"], iw$tier_bmonly[okb2 & iw$src_tier != "MDS/MPN"])
k_bt_rule_nompn <- kappa_u(iw$src_tier[okb2 & iw$src_tier != "MDS/MPN"], iw$rule_tier[okb2 & iw$src_tier != "MDS/MPN"])
pb_upgrade <- sum(okb2 & iw$src_tier != "MDS/MPN" & iw$rule_tier != iw$tier_bmonly)
# RS entities: source RS-SLD/RS-MLD/RS-SLD/MLD vs rule MDS-SF3B1
rs_src <- grepl("^MDS-RS", iw$WHO_2016_raw)
rs_tab <- iw %>% filter(grepl("^MDS-RS|^MDS-SLD|^MDS-MLD|^MDS-U", WHO_2016_raw)) %>%
  count(source_RS = ifelse(grepl("^MDS-RS", WHO_2016_raw), "source MDS-RS", "source MDS-SLD/MLD/U"), rule_WHO2022 = as.character(WHO22s), SF3B1)
write_tbl(rs_tab, "v3_C1_IWGPM_RS_vs_rule_SF3B1.csv")
okrs <- iw$WHO22_assessable & grepl("^MDS-RS|^MDS-SLD|^MDS-MLD|^MDS-U", iw$WHO_2016_raw) & iw$WHO22s %in% c("MDS-LB", "MDS-SF3B1")
k_rs <- kappa_u(ifelse(grepl("^MDS-RS", iw$WHO_2016_raw[okrs]), "RS/SF3B1", "LB"), ifelse(iw$WHO22s[okrs] == "MDS-SF3B1", "RS/SF3B1", "LB"))
# IWG-PM vs harmonized WHO_2022_raw / ICC_raw
okw <- iw$WHO22_assessable & !is.na(iw$WHO_2022_raw)
k_bw <- kappa_u(fam_mpn(mw(iw$WHO_2022_raw[okw])), fam_mpn(as.character(iw$WHO22s[okw])))
d_bw <- disc_table(fam_mpn(mw(iw$WHO_2022_raw[okw])), fam_mpn(as.character(iw$WHO22s[okw])), "IWG-PM: harmonized WHO_2022_raw vs rule WHO 2022")
oki <- iw$ICC22_assessable & !is.na(iw$ICC_raw)
k_bi <- kappa_u(fam_mpn(mi(iw$ICC_raw[oki])), fam_mpn(as.character(iw$ICC22s[oki])))
d_bi <- disc_table(fam_mpn(mi(iw$ICC_raw[oki])), fam_mpn(as.character(iw$ICC22s[oki])), "IWG-PM: harmonized ICC_raw vs rule ICC 2022")

# Kewan: source WHO 2016 coarse categories vs rule (descriptive only; source labels NOT trustworthy for WHO_2022_raw)
kw <- m[m$cohort == "Kewan", ]
kw_tab <- kw %>% count(source_WHO2016 = WHO_2016_raw, rule_WHO2022 = as.character(WHO22s)) %>% tidyr::pivot_wider(names_from = rule_WHO2022, values_from = n, values_fill = 0)
write_tbl(kw_tab, "v3_C1_Kewan_source_WHO2016_vs_rule_WHO2022.csv")
kw_raw <- kw %>% count(source_WHO2022_raw = WHO_2022_raw, rule_WHO2022 = as.character(WHO22s)) %>% tidyr::pivot_wider(names_from = rule_WHO2022, values_from = n, values_fill = 0)
write_tbl(kw_raw, "v3_C1_Kewan_source_WHO2022raw_vs_rule_WHO2022.csv")
# the lead's verified problem: Kewan AML-labelled with <20% blasts
kew_aml_old <- sum(grepl("^AML", kw$WHO_2022_preferred)); kew_aml_old_low <- sum(grepl("^AML", kw$WHO_2022_preferred) & kw$BM_BLASTS < 20)
kew_aml_new <- sum(grepl("^AML", kw$WHO22)); kew_aml_new_low <- sum(grepl("^AML", kw$WHO22) & kw$BM_BLASTS < 20)
kew_aml_prov <- sum(grepl("^AML", kw$WHO22_prov))
freeze("v3_C1_Kewan_WHO_AML_old", kew_aml_old, n = 1357, subset = "Kewan", script = S, note = sprintf("%d with BM<20%%", kew_aml_old_low))
freeze("v3_C1_Kewan_WHO_AML_new_assessable", kew_aml_new, n = 1357, subset = "Kewan", script = S, note = sprintf("%d with BM<20%% (all AML-NPM1, no blast threshold); provisional AML incl. not-assessable %d", kew_aml_new_low, kew_aml_prov))
iwg_aml_old <- sum(grepl("^AML", iw$WHO_27) & iw$BM_BLASTS < 20); iwg_aml_new <- sum(grepl("^AML", iw$WHO22))
freeze("v3_C1_IWGPM_WHO_AML_lowblast_old", iwg_aml_old, n = 2281, subset = "IWG-PM", script = S)
freeze("v3_C1_IWGPM_WHO_AML_new", iwg_aml_new, n = 2281, subset = "IWG-PM", script = S, note = "all genetically defined (NPM1, KMT2A, MECOM, DEK::NUP214) — no blast threshold in WHO 2022")

kap <- data.frame(comparison = c("Tazi: source WHO 2016 genetic entity vs rule WHO 2022 (patients with a source genetic entity)",
                                 "Tazi: source WHO_2022_raw vs rule WHO 2022 (assessable)",
                                 "Tazi: source ICC_raw vs rule ICC 2022 (assessable)",
                                 "IWG-PM: source WHO 2016 blast tier vs rule WHO 2022 tier (excl. biTP53 / genetically defined AML)",
                                 "IWG-PM: same, MDS only, BM blasts only (no PB)",
                                 "IWG-PM: same, MDS only, rule tier (BM + PB)",
                                 "IWG-PM: source MDS-RS vs rule MDS-SF3B1 (source SLD/MLD/U/RS with rule LB or SF3B1)",
                                 "IWG-PM: harmonized WHO_2022_raw vs rule WHO 2022 (assessable)",
                                 "IWG-PM: harmonized ICC_raw vs rule ICC 2022 (assessable)"),
                  rbind(k_t16, k_tw, k_ti, k_bt, k_bt_bm, k_bt_rule_nompn, k_rs, k_bw, k_bi))
write_tbl(kap, "v3_C1_concordance_kappa.csv")
disc <- bind_rows(d_t16, d_tw, d_ti, d_bt, d_bw, d_bi)
write_tbl(disc, "v3_C1_discordant_cases_by_type.csv")
for (i in seq_len(nrow(kap))) freeze(paste0("v3_C1_kappa_", i), kap$kappa[i], n = kap$n[i], subset = kap$comparison[i], script = S, note = sprintf("agreement %.4f", kap$agree[i]))
freeze("v3_C1_IWGPM_tier_changed_by_PB", pb_upgrade, n = sum(okb2 & iw$src_tier != "MDS/MPN"), subset = "IWG-PM MDS", script = S)

# ---------------- (4) old -> new ----------------
oldnew_w <- m %>% count(old_WHO_27 = WHO_27, new_WHO2022 = as.character(WHO22s)) %>% arrange(old_WHO_27, -n)
oldnew_i <- m %>% count(old_ICC_27 = ICC_27, new_ICC2022 = as.character(ICC22s)) %>% arrange(old_ICC_27, -n)
write_tbl(oldnew_w, "v3_C1_old_to_new_WHO.csv"); write_tbl(oldnew_i, "v3_C1_old_to_new_ICC.csv")
freeze("v3_C1_old_new_WHO_changed", sum(shortw(m$WHO_27) != as.character(m$WHO22s) & !(m$WHO_27 == "AML MRC" & m$WHO22s == "AML-MR") & !(m$WHO_27 == "AML NOS" & m$WHO22s == "AML-DD")),
       n = 7180, subset = "all", script = S, note = "approximate: name mapping old->new not 1:1")

# ---------------- (5) multi-hit proxy vs IWG-PM allelic state ----------------
tp <- iw[iw$TP53 == 1, ]
tp$proxy <- tp$complex == 1 | tp$X.17 == 1
tp$ck <- tp$complex == 1
pr_tab <- data.frame(predictor = c("TP53 + complex karyotype or -17/17p (proxy)", "TP53 + complex karyotype alone", "TP53 + -17/17p alone",
                                   "TP53-complex class membership", "class membership OR complex karyotype"),
                     do.call(rbind, lapply(list(tp$proxy, tp$ck, tp$X.17 == 1, tp$class == "TP53-complex", tp$class == "TP53-complex" | tp$ck), function(x) {
                       y <- tp$tp53_multi_src == 1
                       c(n = nrow(tp), multi = sum(y), TP = sum(x & y), FP = sum(x & !y), FN = sum(!x & y), TN = sum(!x & !y),
                         sens = mean(x[y]), spec = mean(!x[!y]), ppv = sum(x & y) / sum(x), npv = sum(!x & !y) / sum(!x)) })))
write_tbl(pr_tab, "v3_C1_multihit_proxy_vs_IWGPM_allelic.csv")
freeze("v3_C1_proxy_sens", pr_tab$sens[1], n = nrow(tp), subset = "IWG-PM TP53-mutated", script = S, note = sprintf("spec %.4f", pr_tab$spec[1]))

# per-patient audit file
aud <- m[, c("ID", "cohort", "class", "BM_BLASTS", "pb_blast", "TP53", "tp53_multi_src", "tp53_mh", "complex", "X.5", "X.7", "X.17", "X.8", "NPM1", "CEBPA_level",
             TRANSLOC, "SF3B1", "rs_pct", "history_mds", "therapy_related", "WHO_2016_raw", "WHO_2022_raw", "ICC_raw", "WHO_27", "ICC_27",
             "WHO22", "WHO22_prov", "WHO22_rule", "WHO22_assessable", "WHO22_reason_na", "WHO22_missing",
             "ICC22", "ICC22_prov", "ICC22_rule", "ICC22_assessable", "ICC22_reason_na", "ICC22_missing", "WHO22_noKMT2Ack", "ICC22_noKMT2Ack")]
write_tbl(aud, "v3_C0_labels_patient_level.csv")
print(kap); print(head(disc, 40)); print(pr_tab)
cat("Kewan WHO AML old", kew_aml_old, "low", kew_aml_old_low, "new", kew_aml_new, "new low", kew_aml_new_low, "prov", kew_aml_prov, "\nIWG AML low old", iwg_aml_old, "new", iwg_aml_new, " PB upgrades", pb_upgrade, "\n")
