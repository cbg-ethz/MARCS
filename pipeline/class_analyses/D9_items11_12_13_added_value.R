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
# D9_items11_12_13_added_value.R — added value: Tazi-only ELN2022, ELN2024 subset), 13 (subgroup discrimination forest)
#   engine: D_addedvalue.R::run_av (C6 procedure; 500 resamples; optimism-corrected delta-c with shifted-percentile CI)
source(file.path(MARCS_ROOT, "pipeline/class_analyses/C0v3_setup_labels.R")); source(file.path(MARCS_ROOT, "pipeline/class_analyses/D_helpers.R")); source(file.path(MARCS_ROOT, "pipeline/class_analyses/D_addedvalue.R"))
S <- "D9_items11_12_13_added_value.R"; m <- av_prep(master); B <- 500
REFS <- list("score" = character(), "score + age" = "AGE", "score + age + sex" = c("AGE", "SEXm"), "score + age + blasts + Hb + PLT + WBC" = CLIN)
row <- function(item, set, d, score, ref, terms, reverse = FALSE, add = "class") { r <- run_av(d, score, terms, add = add, reverse = reverse, B = B, need = c(CLIN, "SEXm"))
  message(item, " | ", set, " | ", ref, if (reverse) " [REV]" else "", " | n=", r$n, " dc_corr=", round(r$delta_c_corrected, 4))
  cbind(item = item, set = set, score = score, reference = ref, direction = ifelse(reverse, "reverse: + score", "+ class"), r) }
# ---------------- item 11: definitions and Tazi-only ELN2022 ----------------
e94 <- m[!is.na(m$eln2022_fig4) & is.na(m$eln2022_s6), ]
defs <- bind_rows(
  data.frame(set = "3,311 (eln2022_fig4)", rule = "eln_eligible (Tazi PD ID or source WHO 2016 AML) & not ELN2024-scored", n = sum(!is.na(m$eln2022_fig4)), Tazi = sum(!is.na(m$eln2022_fig4) & m$cohort == "Tazi"), Kewan = sum(!is.na(m$eln2022_fig4) & m$cohort == "Kewan"), Bernard = sum(!is.na(m$eln2022_fig4) & m$cohort == "Bernard")),
  data.frame(set = "3,217 (eln2022_s6)", rule = "3,311 & is_AML_flag", n = sum(!is.na(m$eln2022_s6)), Tazi = sum(!is.na(m$eln2022_s6) & m$cohort == "Tazi"), Kewan = sum(!is.na(m$eln2022_s6) & m$cohort == "Kewan"), Bernard = sum(!is.na(m$eln2022_s6) & m$cohort == "Bernard")))
write_tbl(defs, "D9_item11_ELN_population_definitions.csv")
write_tbl(e94 %>% count(cohort, source_WHO2016 = WHO_2016_raw, WHO2016_preferred = WHO_2016_preferred, BM_ge20 = BM_BLASTS >= 20, v3_WHO = as.character(WHO22s)), "D9_item11_the_94_not_AML_flagged.csv")
tz <- m[!is.na(m$eln2022_s6) & m$cohort == "Tazi", ]; tz3190 <- m[!is.na(m$eln2022_fig4) & m$cohort == "Tazi", ]; d324 <- m[m$use_eln2024, ]; d352 <- m[m$in_3scores, ]
ONLY13 <- Sys.getenv("D9_ONLY13") == "1"
if (!ONLY13) {
R11 <- list()
for (rn in names(REFS)) R11[[length(R11) + 1]] <- row("11", sprintf("Tazi-only, ELN2022 S6 (n=%d)", nrow(tz)), tz, "eln2022_s6", rn, REFS[[rn]])
R11[[length(R11) + 1]] <- row("11", sprintf("Tazi-only, ELN2022 S6 (n=%d)", nrow(tz)), tz, "eln2022_s6", "class + age + blasts + Hb + PLT + WBC", CLIN, reverse = TRUE)
for (rn in c("score + age", "score + age + blasts + Hb + PLT + WBC")) R11[[length(R11) + 1]] <- row("11", sprintf("Tazi-only, ELN2022 Fig4/Table1 (n=%d)", nrow(tz3190)), tz3190, "eln2022_fig4", rn, REFS[[rn]])
# FLT3 bound vs the primary reference (ELN2022 + age + counts), 3,217 and Tazi-only
p3 <- read.csv(PATHS$three_scores, stringsAsFactors = FALSE); tkd_share <- mean(p3$ITD[p3$NPM1 == 1 & p3$FLT3 == 1] == 0)
oth <- c("t.8.21.", "inv.16.", "inv.3.", "t.6.9.", "t.v.11.", "t.9.22.", "complex", "X.5", "X.7", "X.17", "TP53", "ASXL1", "BCOR", "EZH2", "RUNX1", "SF3B1", "SRSF2", "STAG2", "U2AF1", "ZRSR2", "t.9.11.")
for (nm in c("3217", "Tazi")) { el <- if (nm == "3217") m[!is.na(m$eln2022_s6), ] else tz
  mv <- el$NPM1 == 1 & el$FLT3 == 1 & el$eln2022_s6 == "ELN2022_intermediate" & rowSums(el[, oth]) == 0
  el$eln_tkd <- el$eln2022_s6; el$eln_tkd[mv] <- "ELN2022_favorable"; el$eln_tkd <- droplevels(factor(el$eln_tkd, levels = ELN_LEVELS))
  r <- row("11 FLT3 bound", sprintf("%s: all %d NPM1+FLT3 (no other lesion) -> favorable", nm, sum(mv)), el, "eln_tkd", "score + age + blasts + Hb + PLT + WBC", CLIN)
  R11[[length(R11) + 1]] <- r }
R11 <- bind_rows(R11); write_tbl(R11, "D9_item11_TaziOnly_ELN2022_added_value.csv")
# ---------------- item 12: ELN2024 ----------------
e28 <- m[m$in_3scores & !m$use_eln2024, ]
write_tbl(e28 %>% count(source_WHO2016 = WHO_2016_raw, WHO2016_preferred = WHO_2016_preferred, is_AML_flag, eln_eligible, BM_ge20 = BM_BLASTS >= 20), "D9_item12_the_28_excluded.csv")
R12 <- list()
for (dd in list(list("324 (use_eln2024)", d324), list("352 (all ELN2024-scored)", d352))) {
  for (rn in c("score", "score + age", "score + age + blasts + Hb + PLT + WBC")) R12[[length(R12) + 1]] <- row("12", dd[[1]], dd[[2]], "eln2024_cat", rn, REFS[[rn]])
  R12[[length(R12) + 1]] <- row("12", dd[[1]], dd[[2]], "eln2024_cat", "class + age", "AGE", reverse = TRUE) }
R12 <- bind_rows(R12)
calone <- bind_rows(lapply(list(d324, d352), function(z) data.frame(n = nrow(z), deaths = sum(z$OS_STATUS), c_ELN2024 = concordance(coxph(Surv(OS_YEARS, OS_STATUS) ~ eln2024_cat, z))$concordance,
  c_ELN2024_age = concordance(coxph(Surv(OS_YEARS, OS_STATUS) ~ eln2024_cat + AGE, z))$concordance, c_class = concordance(coxph(Surv(OS_YEARS, OS_STATUS) ~ class, z))$concordance)))
write_tbl(R12, "D9_item12_ELN2024_added_value.csv"); write_tbl(calone, "D9_item12_ELN2024_cindex_alone.csv")
} else { R11 <- read.csv(file.path(PATHS$tables, "D9_item11_TaziOnly_ELN2022_added_value.csv")); R12 <- read.csv(file.path(PATHS$tables, "D9_item12_ELN2024_added_value.csv")); calone <- NULL }
# ---------------- item 13: subgroup forest ----------------
AMLset <- tz                                             # primary AML set (item 11): Tazi with ELN2022 (S6)
MDSset <- m[m$in_ipssm_2902, ]                           # IWG-PM 2,201 + Kewan 701 with IPSS-M score
agegrp <- function(a) cut(a, c(-Inf, 60, 70, Inf), right = FALSE, labels = c("<60", "60-69", ">=70"))
G <- list()
# classes with < 10 patients in a subgroup are dropped (sparse classes give non-convergent Cox fits); n reported is after dropping
add <- function(grp, sub, d, score, rev = TRUE) { d <- keep_classes(d, 10); G[[length(G) + 1]] <<- list(grp = grp, sub = sub, d = d, score = score, rev = rev) }
add("(a) cohort", "Tazi (ref ELN2022)", AMLset, "eln2022_s6"); add("(a) cohort", "IWG-PM (ref IPSS-M)", m[m$in_ipssm_2201, ], "IPSSM_score"); add("(a) cohort", "Kewan (ref IPSS-M)", MDSset[MDSset$cohort == "Kewan", ], "IPSSM_score")
for (lv in ELN_LEVELS) add("(b) ELN2022", sub("ELN2022_", "", lv), AMLset[AMLset$eln2022_s6 == lv, ], NA, rev = FALSE)
for (lv in c("<60", "60-69", ">=70")) { add("(c) age, AML (Tazi)", lv, AMLset[agegrp(AMLset$AGE) == lv, ], "eln2022_s6"); add("(c) age, MDS (IPSS-M set)", lv, MDSset[agegrp(MDSset$AGE) == lv, ], "IPSSM_score") }
for (lv in levels(m$TG)) { z <- AMLset[AMLset$TG %in% lv, ]; if (nrow(z) >= 50) add("(d) treatment, AML (Tazi)", lv, z, "eln2022_s6")
  z <- MDSset[MDSset$TG %in% lv, ]; if (nrow(z) >= 50) add("(d) treatment, MDS (IPSS-M set)", lv, z, "IPSSM_score") }
add("(e) ICC MDS/AML", "v3 assessable (IWG-PM; ref IPSS-M)", MDSset[MDSset$icc_tier %in% "MDS/AML", ], "IPSSM_score")
add("(e) ICC MDS/AML", "v3 provisional incl. Kewan 10-19% (ref IPSS-M)", MDSset[grepl("^MDS/AML", as.character(MDSset$ICC22s_prov)), ], "IPSSM_score")
lowc <- c("IPSSM_Very-Low", "IPSSM_Low", "IPSSM_Moderate-Low"); d22 <- m[m$in_ipssm_2201, ]
add("(f) IPSS-M group (IWG-PM)", "lower (VL/L/ML)", d22[d22$ipssm_cat %in% lowc, ], "IPSSM_score"); add("(f) IPSS-M group (IWG-PM)", "higher (MH/H/VH)", d22[!d22$ipssm_cat %in% lowc, ], "IPSSM_score")
add("(g) ELN2024 subset", "324 scored with ELN2024", d324, "eln2024_cat")
R13 <- list()
for (g in G) { sc <- g$score; terms <- CLIN
  if (is.na(sc)) { g$d$const <- 1; R13[[length(R13) + 1]] <- cbind(subgroup_family = g$grp, subgroup = g$sub, row("13", g$sub, g$d, "AGE", "age + blasts + Hb + PLT + WBC (ELN constant within stratum)", setdiff(CLIN, "AGE"))); next }
  R13[[length(R13) + 1]] <- cbind(subgroup_family = g$grp, subgroup = g$sub, row("13", g$sub, g$d, sc, "score + age + blasts + Hb + PLT + WBC", terms))
  if (g$rev) R13[[length(R13) + 1]] <- cbind(subgroup_family = g$grp, subgroup = g$sub, row("13", g$sub, g$d, sc, "class + age + blasts + Hb + PLT + WBC", terms, reverse = TRUE)) }
R13 <- bind_rows(R13); write_tbl(R13, "D9_item13_subgroup_discrimination.csv")
# S13: within-cohort c of reference score alone and class alone
s13 <- bind_rows(lapply(list(list("Tazi (ELN2022 S6)", AMLset, "eln2022_s6"), list("IWG-PM (IPSS-M 2,201)", d22, "IPSSM_score"), list("Kewan (IPSS-M)", MDSset[MDSset$cohort == "Kewan", ], "IPSSM_score")), function(z) {
  d <- z[[2]]; data.frame(cohort = z[[1]], n = nrow(d), deaths = sum(d$OS_STATUS), c_reference_score_alone = concordance(coxph(as.formula(paste("Surv(OS_YEARS, OS_STATUS) ~", z[[3]])), d))$concordance,
                          c_class_alone = concordance(coxph(Surv(OS_YEARS, OS_STATUS) ~ class, d))$concordance) }))
write_tbl(s13, "D9_item13_S13_within_cohort_cindex.csv")
# forest plot
fp <- R13[R13$direction == "+ class", ]
png(file.path(PATHS$figures, "D9_item13_subgroup_delta_c_forest.png"), width = 2000, height = 200 + 70 * nrow(fp), res = 200)
par(mar = c(4, 22, 2, 7)); y <- rev(seq_len(nrow(fp)))
plot(fp$delta_c_corrected, y, xlim = range(c(fp$corrected_ci_lo_shifted, fp$corrected_ci_hi_shifted, 0), na.rm = TRUE), yaxt = "n", pch = ifelse(fp$lt100_events, 1, 19), xlab = "optimism-corrected delta c (+ class)", ylab = "")
segments(fp$corrected_ci_lo_shifted, y, fp$corrected_ci_hi_shifted, y); abline(v = 0, lty = 2)
axis(2, at = y, labels = paste(fp$subgroup_family, fp$subgroup, sep = ": "), las = 1, cex.axis = 0.6)
axis(4, at = y, labels = sprintf("n=%d, ev=%d, P=%s", fp$n, fp$events, fmt_p(fp$LRT_p)), las = 1, cex.axis = 0.55, tick = FALSE); mtext("open symbol: <100 events", side = 3, cex = 0.6); dev.off()
freeze("D9_item11_TaziOnly_ELNage_counts_dc_corr", R11$delta_c_corrected[R11$reference == "score + age + blasts + Hb + PLT + WBC" & grepl("S6", R11$set) & R11$direction == "+ class"], n = nrow(tz), subset = "Tazi-only ELN2022 S6", script = S)
print(R11[, c("set", "reference", "direction", "n", "events", "LRT_chisq", "LRT_df", "LRT_p", "dAIC", "c_ref", "c_ext", "delta_c", "delta_c_corrected", "uno5_ref", "uno5_ext")], digits = 4)
print(R12[, c("set", "reference", "direction", "n", "events", "LRT_chisq", "LRT_df", "LRT_p", "dAIC", "c_ref", "c_ext", "delta_c_corrected")], digits = 4); print(calone)
print(R13[, c("subgroup_family", "subgroup", "direction", "n", "events", "LRT_p", "delta_c", "delta_c_corrected", "corrected_ci_lo_shifted", "corrected_ci_hi_shifted")], digits = 3); print(s13); print(defs)
