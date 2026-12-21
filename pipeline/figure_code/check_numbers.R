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
# =============================================================================
# check_numbers.R — compares every number logged by the figure scripts (numbers/<Figure>_numbers.csv) with the
# reference tables of the analyses. Reference locations are configurable (same variables as 00_style.R):
#   MARCS_TABLES        label-dependent tables (default class_analyses/tables)        MARCS_TABLE_PREFIX  default "v3_"
#   MARCS_TABLES_LI     label-independent tables (default core_analyses/tables)   MARCS_FROZEN_LI     frozen_numbers.json
#   MARCS_LABELS_TABLE  patient-level label table (default class_analyses/tables/C0v3_labels_patient_level.csv)
#   MARCS_TABLES_D      REPORT_D tables (D*_; default class_analyses/tables).  Figure numbers: fig_ids.R (v3).
# Output: numbers/CHECK_RESULTS.csv (one row per compared number) and numbers/CHECK_SUMMARY.md.
# Status: OK (equal; counts exact, statistics to 1e-6 relative), MISMATCH, NO_REFERENCE (printed or logged number with
# no reference table: listed, never hidden). Exit status 1 if any MISMATCH.
# =============================================================================
suppressPackageStartupMessages({ library(jsonlite) })
HAEM <- file.path(MARCS_ROOT, "../figures"); ND <- file.path(Sys.getenv("MARCS_FIG_OUT", HAEM), "numbers")
REF_TABLES <- Sys.getenv("MARCS_TABLES", file.path(MARCS_ROOT, "pipeline/class_analyses/tables")); PFX <- Sys.getenv("MARCS_TABLE_PREFIX", "v3_")
REF_D <- Sys.getenv("MARCS_TABLES_D", file.path(MARCS_ROOT, "pipeline/class_analyses/tables"))
source(file.path(MARCS_ROOT, "pipeline/figure_code/fig_ids.R")); F <- FIGID
REF_T2 <- Sys.getenv("MARCS_TABLES_LI", file.path(MARCS_ROOT, "pipeline/core_analyses/tables")); FROZEN <- fromJSON(Sys.getenv("MARCS_FROZEN_LI", file.path(MARCS_ROOT, "pipeline/core_analyses/frozen_numbers.json")))
LAB_TBL <- Sys.getenv("MARCS_LABELS_TABLE", file.path(MARCS_ROOT, "pipeline/class_analyses/tables/C0v3_labels_patient_level.csv"))
FIGJSON <- file.path(MARCS_ROOT, "journals_v2/Haematologica/article_v2/figures.json")
FALLBACK <- character(0)
t6 <- function(f) { p <- file.path(REF_TABLES, paste0(PFX, f)); if (!file.exists(p)) { p <- file.path(file.path(MARCS_ROOT, "pipeline/label_analyses/tables"), f); FALLBACK <<- union(FALLBACK, f) }
  read.csv(p, stringsAsFactors = FALSE, check.names = FALSE) }
t2 <- function(f) read.csv(file.path(REF_T2, f), stringsAsFactors = FALSE, check.names = FALSE)
td <- function(f) read.csv(file.path(REF_D, f), stringsAsFactors = FALSE, check.names = FALSE)   # REPORT_D tables (no prefix)
L <- do.call(rbind, lapply(list.files(ND, "_numbers\\.csv$", full.names = TRUE), read.csv, stringsAsFactors = FALSE))
L$group[is.na(L$group)] <- ""
CLASS_LEVELS <- c("TP53-complex", "RUNX1/BCOR high-blast", "spliceosome–chromatin myelodysplasia-related", "U2AF1/ASXL1 dysplastic", "NPM1-mutant AML",
                  "oligomutated MDS/AML", "rearrangement-defined AML", "low-blast myelodysplastic/CMML-like", "SF3B1-dominant low-blast MDS")
SHORT <- setNames(c("TP53-complex", "RUNX1/BCOR", "Spliceosome-chromatin", "U2AF1/ASXL1", "NPM1-mutant AML", "Oligomutated", "Rearrangement-defined AML", "CMML-like", "SF3B1-dominant"), CLASS_LEVELS)
R <- list(); used <- rep(FALSE, nrow(L))
fv <- function(fig, panel, item, group = "") { i <- which(L$figure == fig & L$panel == panel & L$item == item & L$group == group); if (length(i) != 1) return(NA_real_); used[i] <<- TRUE; L$value[i] }
chk <- function(fig, panel, item, group, ref, src, kind = c("count", "stat")) {
  kind <- match.arg(kind); v <- fv(fig, panel, item, group)
  st <- if (is.na(v) && is.na(ref)) "OK" else if (is.na(v) || is.na(ref)) "MISMATCH" else if (!is.finite(v) || !is.finite(ref)) { if (identical(v, ref)) "OK" else "MISMATCH" } else if (kind == "count") { if (abs(v - ref) < 1e-9) "OK" else "MISMATCH" } else { if (abs(v - ref) <= 1e-6 * max(1, abs(ref)) || (ref < 1e-12 && v < 1e-12)) "OK" else "MISMATCH" }
  R[[length(R) + 1]] <<- data.frame(figure = fig, panel = panel, item = item, group = group, figure_value = v, reference_value = ref, source = src, status = st, stringsAsFactors = FALSE) }
nref <- function(fig, why) { i <- which(L$figure == fig & !used); for (k in i) { R[[length(R) + 1]] <<- data.frame(figure = fig, panel = L$panel[k], item = L$item[k], group = L$group[k],
  figure_value = L$value[k], reference_value = NA, source = why, status = "NO_REFERENCE", stringsAsFactors = FALSE) }; used[i] <<- TRUE }
km_rows <- function(fig, panel, tab, src, gcol = "group", gmap = identity, n = "n", ev = "events") {
  for (g in unique(L$group[L$figure == fig & L$panel == panel & L$item == "group_n"])) { r <- tab[tab[[gcol]] == gmap(g), ]
    if (nrow(r) == 1) { chk(fig, panel, "group_n", g, r[[n]], src); chk(fig, panel, "group_events", g, r[[ev]], src) } } }
parse_cc <- function(s) { x <- strsplit(s, "; ")[[1]]; setNames(as.integer(sub(".*=", "", x)), sub("=.*", "", x)) }
lr <- function(fig, panel, n_tot, ev_tot, n_disp, ev_disp, chisq, p, src, test = "logrank", scope = "disp") {
  if (!is.null(n_tot)) chk(fig, panel, "n_total", "", n_tot, src); if (!is.null(ev_tot)) chk(fig, panel, "events_total", "", ev_tot, src)
  if (!is.null(n_disp)) chk(fig, panel, "n_displayed", "", n_disp, src); if (!is.null(ev_disp)) chk(fig, panel, "events_displayed", "", ev_disp, src)
  if (!is.null(chisq)) chk(fig, panel, paste0(test, "_chisq_", scope), "", chisq, src, "stat"); if (!is.null(p)) chk(fig, panel, paste0(test, "_p_", scope), "", p, src, "stat") }

# ---------------- Figure 1 ----------------
b6 <- t2("B6_feature_frequency_by_class_long.csv"); S <- "core_analyses/tables/B6_feature_frequency_by_class_long.csv"
for (cl in CLASS_LEVELS) chk("Figure1", "all", "class_n", cl, unique(b6$n_class[b6$class == cl]), S)
for (f in unique(b6$feature)) { chk("Figure1", "B", "carriers", f, sum(b6$n_pos[b6$feature == f]), S)
  for (cl in CLASS_LEVELS) chk("Figure1", "B", "carriers_by_class", paste(f, cl, sep = " | "), b6$n_pos[b6$feature == f & b6$class == cl], S) }
if (file.exists(FIGJSON)) { fj <- fromJSON(FIGJSON); chk("Figure1", "B", "carriers", "CEBPA", as.numeric(sub(".*CEBPA\\* is counted once per mutated patient \\((\\d+) carriers.*", "\\1", fj$main_figures$legend[1])), "article_v2 figures.json legend (CEBPA 351)") }
nref("Figure1", "network edges / nodes from BiDAG sampling re-run (01_sample_networks.R); no reference table")
# ---------------- Figure 2 ----------------
a3 <- t2("A3_within_strata_logrank.csv"); S3 <- "core_analyses/tables/A3_within_strata_logrank.csv"
den <- t2("A1_denominators_definition_to_n.csv")
chk("Figure2", "A", "n_ELN2022", "", den$total[den$definition == "ELN2022 | old Fig 4a-c / new Supp Fig 9"][1], "core_analyses/tables/A1_denominators_definition_to_n.csv")
chk("Figure2", "A", "n_drawn", "", FROZEN$AV_POOLED_7140_n$value, "frozen_numbers.json AV_POOLED_7140_n")
for (lv in c("ELN2022_favorable", "ELN2022_intermediate", "ELN2022_adverse")) { r <- a3[a3$stratum_id == paste0("ELN2022_fig4_", lv) & a3$endpoint == "OS", ]
  chk("Figure2", "A", "risk_n", lv, r$n_total, S3); cc <- parse_cc(r$class_counts); for (cl in CLASS_LEVELS) if (cc[SHORT[cl]] > 0) chk("Figure2", "A", "flow_n", paste(lv, cl, sep = " -> "), cc[[SHORT[cl]]], S3) }
for (lv in c("IPSSM_Very-Low", "IPSSM_Low", "IPSSM_Moderate-Low", "IPSSM_Moderate-High", "IPSSM_High", "IPSSM_Very-High")) { r <- a3[a3$stratum_id == paste0("IPSSM_table1_", lv) & a3$endpoint == "OS", ]
  chk("Figure2", "A", "risk_n", lv, r$n_total, S3); cc <- parse_cc(r$class_counts); for (cl in CLASS_LEVELS) if (cc[SHORT[cl]] > 0) chk("Figure2", "A", "flow_n", paste(lv, cl, sep = " -> "), cc[[SHORT[cl]]], S3) }
chk("Figure2", "A", "n_IPSSM", "", sum(a3$n_total[grepl("^IPSSM_table1_", a3$stratum_id) & a3$endpoint == "OS"]), S3)
lab <- read.csv(LAB_TBL, stringsAsFactors = FALSE, check.names = FALSE); SL <- basename(LAB_TBL)
x16 <- as.data.frame(table(lab$WHO_2016_raw, lab$class)); x16 <- x16[x16$Freq > 0, ]
for (i in seq_len(nrow(x16))) chk("Figure2", "B", "entity_x_class", paste(x16$Var1[i], x16$Var2[i], sep = " | "), x16$Freq[i], paste0(SL, " (WHO_2016_raw x class)"))
xt <- function(fig, panel, item, tabname, totitem) { x <- t6(tabname); x <- x[x$label != "Total", ]; for (r in seq_len(nrow(x))) { chk(fig, panel, totitem, x$label[r], x$Total[r], paste0(PFX, tabname))
    for (cl in CLASS_LEVELS) if (x[[SHORT[cl]]][r] > 0) chk(fig, panel, item, paste(x$label[r], cl, sep = " | "), x[[SHORT[cl]]][r], paste0(PFX, tabname)) } }
xt("Figure2", "C", "entity_x_class", "C2_WHO2022_x_class.csv", "entity_n"); xt("Figure2", "D", "entity_x_class", "C2_ICC2022_x_class.csv", "entity_n")
for (e in unique(x16$Var1)) chk("Figure2", "B", "entity_n", as.character(e), sum(lab$WHO_2016_raw == e), SL)
chk("Figure2", "C", "not_assessable", "", t6("C2_WHO2022_x_class.csv")$Total[t6("C2_WHO2022_x_class.csv")$label == "Not assessable"], paste0(PFX, "C2_WHO2022_x_class.csv"))
chk("Figure2", "D", "not_assessable", "", t6("C2_ICC2022_x_class.csv")$Total[t6("C2_ICC2022_x_class.csv")$label == "Not assessable"], paste0(PFX, "C2_ICC2022_x_class.csv"))
e24 <- den[den$definition == "ELN2024 | patients_3scores.csv (352)", ]
for (i in seq_len(nrow(e24))) chk("Figure2", "A", "risk_n", e24$category[i], e24$n[i], "core_analyses/tables/A1_denominators_definition_to_n.csv (ELN2024 352)")
chk("Figure2", "A", "n_ELN2024", "", e24$total[1], "core_analyses/tables/A1_denominators_definition_to_n.csv")
nref("Figure2", "ELN2024 (352) risk/flow counts and class totals drawn: computed from master (eln2024_cat); no class x ELN2024 reference table")
# ---------------- Figure 3 ----------------
g6 <- t2("A6_global_tests.csv")[1, ]; S6 <- "core_analyses/tables/A6_global_tests.csv / A6_OS_by_class.csv"
lr("Figure3", "A", g6$n, g6$events, g6$n, g6$events, g6$chisq, g6$p, S6, scope = "all")
km_rows("Figure3", "A", t2("A6_OS_by_class.csv"), S6, gmap = function(g) SHORT[[g]])
gt <- t6("C4_global_tests_IWGPM.csv"); S4 <- paste0(PFX, "C4_global_tests_IWGPM.csv / C4_LFS_CIF_OS_by_class_IWGPM.csv")
a <- gt[gt$endpoint == "LFS" & gt$scope == "all 9 classes", ]; d <- gt[gt$endpoint == "LFS" & grepl("n>=40", gt$scope), ]
lr("Figure3", "B", a$n, a$events, d$n, d$events, a$chisq, a$p, S4, scope = "all")
cb <- t6("C4_LFS_CIF_OS_by_class_IWGPM.csv"); km_rows("Figure3", "B", cb, S4, ev = "LFS_events")
for (g in cb$group[cb$n < 40]) chk("Figure3", "B", "omitted_n", g, cb$n[cb$group == g], S4)
gr <- t6("C4_CIF_gray_by_class_IWGPM.csv"); SG <- paste0(PFX, "C4_CIF_gray_by_class_IWGPM.csv")
lr("Figure3", "C", gr$n[1], gr$aml[1], gr$n[2], gr$aml[2], gr$gray_stat[1], gr$gray_p[1], SG, test = "gray", scope = "all")
for (g in cb$group[cb$n >= 40]) { chk("Figure3", "C", "group_n", g, cb$n[cb$group == g], S4); chk("Figure3", "C", "group_events", g, cb$AML_transf[cb$group == g], S4) }
for (g in cb$group[cb$n < 40]) chk("Figure3", "C", "omitted_n", g, cb$n[cb$group == g], S4)
chk("Figure3", "C", "competing_deaths_total", "", sum(cb$death_noAML), S4); chk("Figure3", "B", "lfs_aml_component", "", sum(cb$AML_transf), S4); chk("Figure3", "B", "lfs_death_component", "", sum(cb$death_noAML), S4)
nref("Figure3", "numbers at risk (computed from the same survfit objects; no reference table)")
# ---------------- Figure 4 (v3: LFS / CIF within pooled IPSS-M strata) and S11 (OS within ELN2022 / IPSS-M VH+H) ----------------
pk <- t2("A3_within_strata_per_class_KM.csv"); SP <- "core_analyses/tables/A3_within_strata_logrank.csv / A3_within_strata_per_class_KM.csv"
a3row <- function(fig, panel, sid, endpoint = "OS") { r <- a3[a3$stratum_id == sid & a3$endpoint == endpoint, ]
  lr(fig, panel, r$n_total, r$events, r$n_displayed_ge10, NULL, r$chisq_displayed, r$p_logrank_displayed, SP)
  km_rows(fig, panel, pk[pk$stratum_id == sid & pk$endpoint == endpoint, ], SP, gmap = function(g) SHORT[[g]]) }
a3row(F[["os_strata"]], "A", "ELN2022_fig4_ELN2022_adverse"); a3row(F[["os_strata"]], "B", "ELN2022_fig4_ELN2022_intermediate"); a3row(F[["os_strata"]], "C", "ELN2022_fig4_ELN2022_favorable")
a3row(F[["os_strata"]], "D", "IPSSM_pooled_VH_H_table1")
IPL <- c("IPSSM_Very-Low", "IPSSM_Low", "IPSSM_Moderate-Low", "IPSSM_Moderate-High", "IPSSM_High", "IPSSM_Very-High")
for (i in seq_along(IPL)) a3row(F[["os_strata"]], LETTERS[i + 4], paste0("IPSSM_bernard_", IPL[i]))   # S12 E-J
nref(F[["os_strata"]], "numbers at risk / totals not in the reference tables (events in all classes of a stratum incl. undisplayed; whole-stratum curve)")
ws <- t6("C4_within_IPSSM_strata_LFS_CIF.csv"); SW <- paste0(PFX, "C4_within_IPSSM_strata_LFS_CIF.csv / C4_within_IPSSM_pooled_LFS_KM.csv / C4b_within_IPSSM_counts_CIF5_by_class.csv")
pl <- t6("C4_within_IPSSM_pooled_LFS_KM.csv"); cbb <- t6("C4b_within_IPSSM_counts_CIF5_by_class.csv")
for (z in list(c("A", "B", "Low + Very-Low"), c("C", "D", "Very-High + High"))) { r <- ws[ws$stratum == z[3] & ws$population == "all IWG-PM in stratum", ]
  lr(F[["fig4"]], z[1], r$n_total, NULL, r$n_displayed, r$LFS_events, NULL, r$LFS_p, SW)
  lr(F[["fig4"]], z[2], r$n_total, NULL, r$n_displayed, r$AML_events, NULL, r$CIF_gray_p, SW, test = "gray")
  km_rows(F[["fig4"]], z[1], pl[pl$stratum == z[3], ], SW); km_rows(F[["fig4"]], z[2], cbb[cbb$stratum == z[3], ], SW, gcol = "class", ev = "AML")
  cz <- cbb[cbb$stratum == z[3], ]; for (i in seq_len(nrow(cz))) { chk(F[["fig4"]], z[2], "competing_deaths", cz$class[i], cz$death_noAML[i], SW); chk(F[["fig4"]], z[2], "cif5_AML", cz$class[i], cz$cif5_AML[i], SW, "stat") } }
nref(F[["fig4"]], "numbers at risk / chi-square / events in undrawn classes (not tabulated)")
# ---------------- S13 (v3): ICC MDS/AML interface, OS (A-) and LFS (IWG-PM) ----------------
FM <- F[["mdsaml"]]
mo <- t6("C3_mdsaml_OS_logrank_by_subtype.csv"); mk <- t6("C3_mdsaml_OS_KM_by_subtype_class.csv"); SM <- paste0(PFX, "C3_mdsaml_OS_logrank_by_subtype.csv / C3_mdsaml_OS_KM_by_subtype_class.csv")
sc <- t6("C3_mdsaml_stratified_cox.csv"); chk(FM, "all", "n_total", "", sc$n[2], paste0(PFX, "C3_mdsaml_stratified_cox.csv")); chk(FM, "all", "OS_events", "", sc$events[2], paste0(PFX, "C3_mdsaml_stratified_cox.csv"))
ml <- t6("C3_mdsaml_LFS_logrank_by_subtype_IWGPM.csv"); mlk <- t6("C3_mdsaml_LFS_KM_by_subtype_class_IWGPM.csv"); SL5 <- paste0(PFX, "C3_mdsaml_LFS_logrank_by_subtype_IWGPM.csv / C3_mdsaml_LFS_KM_by_subtype_class_IWGPM.csv")
cnt3 <- t6("C3_mdsaml_subtype_counts.csv"); chk(FM, "all", "n_IWGPM", "", sum(cnt3$new_IWGPM), paste0(PFX, "C3_mdsaml_subtype_counts.csv")); chk(FM, "all", "n_nonIWGPM", "", sum(cnt3$new_Kewan + cnt3$new_Tazi), paste0(PFX, "C3_mdsaml_subtype_counts.csv"))
sub5 <- c("MDS/AML-MR-Gen", "MDS/AML-MR-Cyto", "MDS/AML-TP53", "MDS/AML-NOS"); drawn5 <- sub5[sapply(sub5, function(s) any(mo$subtype == s & mo$scope != "all classes" & mo$n > 0))]; nd5 <- length(drawn5)
for (s5 in sub5) { ra <- mo[mo$subtype == s5 & mo$scope == "all classes", ]; rd <- mo[mo$subtype == s5 & mo$scope != "all classes", ]
  la <- ml[ml$subtype == s5 & ml$scope == "all classes", ]; ld <- ml[ml$subtype == s5 & ml$scope != "all classes", ]
  if (s5 %in% drawn5) { k <- match(s5, drawn5)
    lr(FM, LETTERS[k], ra$n, ra$events, rd$n, rd$events, rd$chisq, rd$p, SM); km_rows(FM, LETTERS[k], mk[mk$subtype == s5, ], SM)
    lr(FM, LETTERS[k + nd5], la$n, la$events, ld$n, ld$events, ld$chisq, ld$p, SL5); km_rows(FM, LETTERS[k + nd5], mlk[mlk$subtype == s5, ], SL5) }
  else { chk(FM, paste0("not drawn OS: ", s5), "n_total_not_drawn", "", ra$n, SM); chk(FM, paste0("not drawn LFS: ", s5), "n_total_not_drawn", "", la$n, SL5) } }
chk(FM, "all", "LFS_events", "", sum(ml$events[ml$scope == "all classes"]), SL5)
d17 <- td("D17_item18_MDSAML_with_without_Kewan_logrank.csv"); S17L <- "class_analyses/tables/D17_item18_MDSAML_with_without_Kewan_logrank.csv"
g7 <- d17[d17$set == "with Kewan MDS/AML (provisional labels)" & d17$subtype == "MDS/AML-MR-Gen", ]
lr(FM, "G", NULL, NULL, g7$n, g7$events, g7$chisq, g7$p, S17L)
d17c <- td("D17_item18_MDSAML_counts.csv"); g7c <- d17c[d17c$set == "with Kewan MDS/AML (provisional labels)" & d17c$subtype == "MDS/AML-MR-Gen", ]
for (co in c("Tazi", "Bernard", "Kewan")) chk(FM, "G", "n_cohort", co, g7c[[co]], "class_analyses/tables/D17_item18_MDSAML_counts.csv")
chk(FM, "G", "n_total", "", g7c$Tazi + g7c$Bernard + g7c$Kewan, "class_analyses/tables/D17_item18_MDSAML_counts.csv")
nref(FM, "numbers at risk / derived count of undrawn subtypes / omitted classes")
# ---------------- S20 (v3; 6 Nov main Figure 6): treatment ----------------
a4 <- t2("A4_fig6_class_within_treatment_logrank.csv"); a4k <- t2("A4_fig6_per_class_KM.csv"); SA4 <- "core_analyses/tables/A4_fig6_class_within_treatment_logrank.csv / A4_fig6_per_class_KM.csv"
c4t <- t6("C4_within_treatment_LFS_CIF_IWGPM.csv"); c4k <- t6("C4_within_treatment_LFS_KM_IWGPM.csv"); SC4 <- paste0(PFX, "C4_within_treatment_LFS_CIF_IWGPM.csv / C4_within_treatment_LFS_KM_IWGPM.csv")
ARMS <- c("Intensive", "Non-Intensive", "Untreated")
for (i in 1:3) { r <- a4[a4$treatment == ARMS[i] & a4$endpoint == "OS", ]; lr(F[["treatment"]], LETTERS[i], r$n_all, r$events, r$n_displayed_ge20, NULL, NULL, r$p_displayed, SA4)
  km_rows(F[["treatment"]], LETTERS[i], a4k[a4k$treatment == ARMS[i] & a4k$endpoint == "OS", ], SA4, gmap = function(g) SHORT[[g]])
  r <- c4t[c4t$treatment == ARMS[i], ]; lr(F[["treatment"]], LETTERS[i + 3], r$n_total, NULL, r$n_displayed, r$LFS_events, NULL, r$LFS_p, SC4)
  km_rows(F[["treatment"]], LETTERS[i + 3], c4k[c4k$treatment == ARMS[i], ], SC4)
  lr(F[["treatment"]], LETTERS[i + 6], r$n_total, NULL, r$n_displayed, r$AML_events, NULL, r$CIF_gray_p, SC4, test = "gray") }
nref(F[["treatment"]], "numbers at risk; chi-square values and per-class AML counts within treatment (not tabulated)")
# ---------------- S1-S3 ----------------
chk(F[["model_selection"]], "A", "k_min_bic_chi0.5", "", 10, "supplementary.md S-M4 text (BIC lowest at k=10)")
chk(F[["model_selection"]], "A", "dBIC_k9_chi0.5", "", round(fv(F[["model_selection"]], "A", "dBIC_k9_chi0.5"), 1), "supplementary.md (6.3; compared at 1 decimal)", "stat"); R[[length(R)]]$figure_value <- round(R[[length(R)]]$figure_value, 1); R[[length(R)]]$reference_value <- 6.3; R[[length(R)]]$status <- ifelse(R[[length(R)]]$figure_value == 6.3, "OK", "MISMATCH")
v11 <- round(L$value[L$figure == F[["model_selection"]] & L$item == "dBIC_k11_chi0.5"], 1); used[L$figure == F[["model_selection"]] & L$item == "dBIC_k11_chi0.5"] <- TRUE
R[[length(R) + 1]] <- data.frame(figure = F[["model_selection"]], panel = "A", item = "dBIC_k11_chi0.5", group = "", figure_value = v11, reference_value = 28.0, source = "supplementary.md (28.0; 1 decimal)", status = ifelse(v11 == 28.0, "OK", "MISMATCH"))
nref(F[["model_selection"]], "grid values read directly from local/BIC_AIC/totIC_filtered.rds (the source); no separate table")
chk(F[["seeds"]], "A", "ARI_median", "", FROZEN$B8_ARI_vs_published_median$value, "frozen_numbers.json B8_ARI_vs_published_median", "stat")
jac <- t2("B8_class_recovery_jaccard.csv"); for (i in seq_len(nrow(jac))) { chk(F[["seeds"]], "B", "jaccard_median", jac$class[i], jac$jaccard_median_all100[i], "core_analyses/tables/B8_class_recovery_jaccard.csv", "stat")
  chk(F[["seeds"]], "B", "pct_restarts_jaccard_gt0.8", jac$class[i], jac$pct_seeds_jaccard_gt0.8[i], "core_analyses/tables/B8_class_recovery_jaccard.csv", "stat") }
chk(F[["seeds"]], "A", "n_restarts", "", FROZEN$B8_n_seeds$value, "frozen_numbers.json B8_n_seeds")
nref(F[["seeds"]], "IQR/min of ARI and per-patient co-clustering summaries: computed from B8_seeds.csv / B8_per_patient_stability.csv")
chk(F[["k10_partition"]], "A", "ARI", "", FROZEN$B4_ARI_k9_k10$value, "frozen_numbers.json B4_ARI_k9_k10", "stat")
cf <- t2("B4_confusion_k9_x_k10.csv"); for (r in seq_len(nrow(cf))) for (k in names(cf)[-1]) if (cf[[k]][r] > 0) chk(F[["k10_partition"]], "A", "k9_x_k10", paste(cf$k9_class[r], k, sep = " | "), cf[[k]][r], "core_analyses/tables/B4_confusion_k9_x_k10.csv")
mp <- t2("B4_k10_to_k9_mapping.csv"); for (i in seq_len(nrow(mp))) chk(F[["k10_partition"]], "A", "k10_n", paste0("k10-", mp$k10[i]), mp$n_k10[i], "core_analyses/tables/B4_k10_to_k9_mapping.csv")
for (cl in CLASS_LEVELS) chk(F[["k10_partition"]], "A", "k9_n", cl, unique(b6$n_class[b6$class == cl]), S)
nref(F[["k10_partition"]], "-")
# ---------------- S4 ----------------
xs <- function(item, tabname, totitem) { x <- t6(tabname); x <- x[x$label != "Total", ]; for (r in seq_len(nrow(x))) { chk(F[["who_icc_flow"]], "A", totitem, x$label[r], x$Total[r], paste0(PFX, tabname))
    for (cl in CLASS_LEVELS) if (x[[SHORT[cl]]][r] > 0) chk(F[["who_icc_flow"]], "A", item, paste(x$label[r], cl, sep = " | "), x[[SHORT[cl]]][r], paste0(PFX, tabname)) } }
xs("WHO_x_class", "C2_WHO2022_x_class.csv", "WHO2022_n"); xs("ICC_x_class", "C2_ICC2022_x_class.csv", "ICC2022_n")
for (cl in CLASS_LEVELS) chk(F[["who_icc_flow"]], "A", "class_n", cl, unique(b6$n_class[b6$class == cl]), S)
nref(F[["who_icc_flow"]], "-")
# ---------------- S6 ----------------
tl <- t6("C2_ICC_TP53_inside_outside_logrank.csv"); tl <- tl[grepl("^NEW ICC 2022 TP53 \\(assessable\\)", tl$set), ]; tk <- t6("C2_ICC_TP53_inside_outside_KM.csv"); tk <- tk[grepl("^NEW ICC 2022 TP53 \\(assessable\\)", tk$set), ]
ST <- paste0(PFX, "C2_ICC_TP53_inside_outside_logrank.csv / _KM.csv")
lr(F[["tp53"]], "A", tl$n, tl$events, tl$n, tl$events, tl$chisq, tl$p, ST); km_rows(F[["tp53"]], "A", tk, ST)
b3 <- t2("B3c_OS_TP53mut_in_vs_out_km.csv"); fz <- FROZEN$B3_TP53mut_OS_logrank_p
lr(F[["tp53"]], "B", fz$n, fz$events, fz$n, fz$events, NULL, fz$value, "frozen_numbers.json B3_TP53mut_OS_logrank_p / B3c_OS_TP53mut_in_vs_out_km.csv")
km_rows(F[["tp53"]], "B", b3, "core_analyses/tables/B3c_OS_TP53mut_in_vs_out_km.csv", gmap = function(g) if (g == "inside") "TP53-mut inside class" else "TP53-mut outside class")
al <- t6("C5_allelic_state_inside_outside.csv"); SA <- paste0(PFX, "C5_allelic_state_inside_outside.csv")
for (s in c("IWG-PM TP53-mutated", "IWG-PM ICC TP53 (new)")) { for (ins in c(TRUE, FALSE)) { r <- al[al$group == s & al$inside == ins, ]; g <- paste(s, if (ins) "inside" else "outside")
  chk(F[["tp53"]], "C", "n", g, r$n, SA); chk(F[["tp53"]], "C", "multi_hit", g, r$multi, SA) }; chk(F[["tp53"]], "C", "fisher_p", s, al$p_fisher[al$group == s][1], SA, "stat") }
nref(F[["tp53"]], "medians (months) and numbers at risk: medians are in the legend from the same fits")
# ---------------- S7-S9 ----------------
for (cl in CLASS_LEVELS) chk(F[["blasts_burden"]], "A", "class_n", cl, unique(b6$n_class[b6$class == cl]), S)
nref(F[["blasts_burden"]], "blast medians and mutation-burden distribution/medians computed from master (BM_BLASTS, n_drivers); no reference table")
for (lv in c("ELN2022_favorable", "ELN2022_intermediate", "ELN2022_adverse")) { r <- a3[a3$stratum_id == paste0("ELN2022_fig4_", lv) & a3$endpoint == "OS", ]; cc <- parse_cc(r$class_counts)
  nm <- sub("_", " ", lv); chk(F[["risk_within_class"]], "A", "category_n", nm, r$n_total, S3); for (cl in CLASS_LEVELS) chk(F[["risk_within_class"]], "A", "class_x_category", paste(cl, nm, sep = " | "), cc[[SHORT[cl]]], S3) }
IPN <- c("IPSSM_Very-Low" = "IPSS-M very low", "IPSSM_Low" = "IPSS-M low", "IPSSM_Moderate-Low" = "IPSS-M moderate low", "IPSSM_Moderate-High" = "IPSS-M moderate high", "IPSSM_High" = "IPSS-M high", "IPSSM_Very-High" = "IPSS-M very high")
for (lv in names(IPN)) { r <- a3[a3$stratum_id == paste0("IPSSM_table1_", lv) & a3$endpoint == "OS", ]; cc <- parse_cc(r$class_counts)
  chk(F[["risk_within_class"]], "C", "category_n", IPN[[lv]], r$n_total, S3); for (cl in CLASS_LEVELS) chk(F[["risk_within_class"]], "C", "class_x_category", paste(cl, IPN[[lv]], sep = " | "), cc[[SHORT[cl]]], S3) }
nref(F[["risk_within_class"]], "ELN2024 (352) class x category counts: computed from master (eln2024_cat); no reference table")
for (lv in c("ELN2022_favorable", "ELN2022_intermediate", "ELN2022_adverse")) chk(F[["risk_composition"]], "A", "stratum_n", sub("_", " ", lv), a3$n_total[a3$stratum_id == paste0("ELN2022_fig4_", lv) & a3$endpoint == "OS"], S3)
chk(F[["risk_composition"]], "A", "stratum_n", "IPSS-M very low/low", a3$n_total[a3$stratum_id == "IPSSM_pooled_L_VL_table1" & a3$endpoint == "OS"], S3)
chk(F[["risk_composition"]], "A", "stratum_n", "IPSS-M high/very high", a3$n_total[a3$stratum_id == "IPSSM_pooled_VH_H_table1" & a3$endpoint == "OS"], S3)
chk(F[["risk_composition"]], "A", "stratum_n", "IPSS-M moderate low/high", sum(a3$n_total[a3$stratum_id %in% c("IPSSM_table1_IPSSM_Moderate-Low", "IPSSM_table1_IPSSM_Moderate-High") & a3$endpoint == "OS"]), S3)
for (i in seq_len(nrow(e24))) chk(F[["risk_composition"]], "A", "stratum_n", sub("_", " ", e24$category[i]), e24$n[i], "core_analyses/tables/A1_denominators_definition_to_n.csv (ELN2024 352)")
for (i in seq_len(nrow(e24))) chk(F[["risk_within_class"]], "B", "category_n", sub("_", " ", e24$category[i]), e24$n[i], "core_analyses/tables/A1_denominators_definition_to_n.csv (ELN2024 352)")
nref(F[["risk_composition"]], "ELN2024 strata n and carrier counts within strata: computed from master; no reference table")
# ---------------- S10-S13 ----------------
ad <- t2("A6_OS_logrank_within_AML_nonAML.csv"); adk <- t2("A6_OS_by_class_within_AML_nonAML.csv"); SAD <- "core_analyses/tables/A6_OS_logrank_within_AML_nonAML.csv / A6_OS_by_class_within_AML_nonAML.csv"
for (z in list(c("A", "AML (is_AML_flag)"), c("B", "non-AML"))) { r <- ad[ad$subset == z[2], ]; lr(F[["os_aml_nonaml"]], z[1], r$n, r$events, r$n, r$events, r$chisq, r$p, SAD, scope = "all")
  km_rows(F[["os_aml_nonaml"]], z[1], adk[adk$subset == z[2], ], SAD, gmap = function(g) SHORT[[g]]) }
nref(F[["os_aml_nonaml"]], "numbers at risk")
tc <- t6("C3_tier_within_class_cox.csv"); tc <- tc[!duplicated(tc$class), ]; tm <- t6("C3_tier_within_class_median.csv"); STc <- paste0(PFX, "C3_tier_within_class_cox.csv / C3_tier_within_class_median.csv")
pans <- unique(L$panel[L$figure == F[["tier_os"]] & L$item == "tier_LRT_p_adjusted"])
for (p in pans) { cl <- L$group[L$figure == F[["tier_os"]] & L$panel == p & L$item == "tier_LRT_p_adjusted"]; r <- tc[tc$class == cl, ]
  chk(F[["tier_os"]], p, "tier_LRT_p_adjusted", cl, r$tier_LRT_p, STc, "stat"); chk(F[["tier_os"]], p, "cox_n", cl, r$n, STc); chk(F[["tier_os"]], p, "events_displayed", "", r$events, STc)
  km_rows(F[["tier_os"]], p, tm[tm$class == cl, ], STc, gcol = "tier3", ev = "deaths") }
nref(F[["tier_os"]], "unadjusted log-rank (not printed; adjusted LRT P is printed), totals incl. undrawn tiers, numbers at risk")
for (z in list(c("A", "B", "Very-High"), c("C", "D", "High"))) { r <- ws[ws$stratum == z[3] & ws$population == "ICC MDS/AML (new labels) in stratum", ]
  lr(F[["vhh_mdsaml"]], z[1], r$n_total, NULL, r$n_displayed, r$LFS_events, NULL, r$LFS_p, SW); lr(F[["vhh_mdsaml"]], z[2], r$n_total, NULL, r$n_displayed, r$AML_events, NULL, r$CIF_gray_p, SW, test = "gray") }
nref(F[["vhh_mdsaml"]], "per-class n/events within the single IPSS-M categories x ICC MDS/AML and numbers at risk: not tabulated")
# ---------------- S14 ----------------
av <- t6("C6_added_value_adjusted_reference.csv")
for (g in unique(L$group[L$figure == F[["added_value"]] & L$item == "LRT_chisq"])) { v <- fv(F[["added_value"]], "A", "LRT_chisq", g); r <- av[abs(av$LRT_chisq - v) < 1e-9, ]
  st <- if (nrow(r) >= 1) "OK" else "MISMATCH"; R[[length(R) + 1]] <- data.frame(figure = F[["added_value"]], panel = "A", item = "LRT_chisq", group = g, figure_value = v, reference_value = if (nrow(r)) r$LRT_chisq[1] else NA, source = paste0(PFX, "C6_added_value_adjusted_reference.csv"), status = st)
  if (nrow(r)) { chk(F[["added_value"]], "A", "delta_c", g, r$delta_c[1], paste0(PFX, "C6_added_value_adjusted_reference.csv"), "stat"); chk(F[["added_value"]], "A", "delta_c_corrected", g, r$delta_c_optimism_corrected[1], paste0(PFX, "C6_added_value_adjusted_reference.csv"), "stat")
    chk(F[["added_value"]], "A", "LRT_df", g, r$LRT_df[1], paste0(PFX, "C6_added_value_adjusted_reference.csv")); chk(F[["added_value"]], "A", "n", g, r$n[1], paste0(PFX, "C6_added_value_adjusted_reference.csv")) } }
nref(F[["added_value"]], "bootstrap CI bounds (read from the same table row)")
# ---------------- S15-S17 ----------------
tw <- t2("A4_treatment_within_class_logrank.csv"); twk <- t2("A4_treatment_within_class_KM.csv"); STW <- "core_analyses/tables/A4_treatment_within_class_logrank.csv / A4_treatment_within_class_KM.csv"
for (i in seq_along(CLASS_LEVELS)) { r <- tw[tw$class == SHORT[[i]] & tw$endpoint == "OS", ]; lr(F[["treatment_within_class"]], LETTERS[i], r$n_all, r$events, r$n_displayed_ge20, NULL, NULL, r$p_displayed_arms, STW)
  km_rows(F[["treatment_within_class"]], LETTERS[i], twk[twk$class == SHORT[[i]] & twk$endpoint == "OS", ], STW) }
nref(F[["treatment_within_class"]], "numbers at risk; chi-square")
vl <- t2("A5_validation_logrank.csv"); vk <- t2("A5_validation_per_class_KM.csv"); SV <- "core_analyses/tables/A5_validation_logrank.csv / A5_validation_per_class_KM.csv"
for (z in list(c("A", "AML+MDS"), c("B", "AML"), c("C", "MDS"))) { ra <- vl[vl$subset == z[2] & vl$threshold == "all", ]; rd <- vl[vl$subset == z[2] & grepl(">=25", vl$threshold), ]
  lr(F[["validation"]], z[1], ra$n, ra$events, rd$n, rd$events, rd$chisq, rd$p, SV); km_rows(F[["validation"]], z[1], vk[vk$subset == z[2], ], SV, gmap = function(g) SHORT[[g]]) }
nref(F[["validation"]], "numbers at risk")
bq <- t2("B3e_blast_quartile_logrank_by_class.csv"); bq <- bq[grepl("PCT", bq$blast_variable), ]; SB <- "core_analyses/tables/B3e_blast_quartile_logrank_by_class.csv"
chk(F[["blast_quartile"]], "all", "n_total", "", sum(bq$n), SB)
for (i in seq_along(CLASS_LEVELS)) { r <- bq[bq$class == CLASS_LEVELS[i], ]; lr(F[["blast_quartile"]], LETTERS[i], r$n, r$events, r$n, r$events, r$logrank_chisq, r$logrank_p, SB) }
nref(F[["blast_quartile"]], "per-quartile n/events, quartile ranges and numbers at risk (ranges match B3e Q*_range columns; not compared here)")

# ---------------- Figure 5 (v3): cause-specific HRs, Lunn-McNeil (REPORT_D items 1 and 15) ----------------
F5 <- F[["fig5"]]; d3 <- td("D3_item01_LunnMcNeil_csHR.csv"); d3t <- td("D3_item01_LunnMcNeil_tests.csv")
h15 <- td("D15_key_conditional_HR.csv"); l15 <- td("D15_key_conditional_LunnMcNeil.csv"); t15 <- td("D15_key_conditional_tests.csv")
LAB5 <- c(A = "IWG-PM whole cohort with IPSS-M score, classes >=40, age + IPSS-M RCS x cause", C = "IWG-PM IPSS-M Very-High + High")
for (pn in c("A", "C")) { tt <- d3t[d3t$label == LAB5[[pn]], ]; hh <- d3[d3$label == LAB5[[pn]], ]; S5 <- "class_analyses/tables/D3_item01_LunnMcNeil_tests.csv / _csHR.csv"
  chk(F5, pn, "n_total", "", tt$n, S5); chk(F5, pn, "AML_total", "", tt$AML, S5); chk(F5, pn, "death_noAML_total", "", tt$death_noAML, S5)
  chk(F5, pn, "interaction_p", "", tt$interaction_p, S5, "stat"); chk(F5, pn, "interaction_chisq", "", tt$interaction_chisq, S5, "stat"); chk(F5, pn, "interaction_df", "", tt$interaction_df, S5)
  for (cl in unique(hh$class)) { a <- hh[hh$class == cl & hh$cause == "AML transformation", ]; e <- hh[hh$class == cl & hh$cause == "death without AML", ]
    chk(F5, pn, "class_n", cl, a$n_class, S5); chk(F5, pn, "events_AML", cl, a$events, S5); chk(F5, pn, "events_death", cl, e$events, S5)
    for (z in list(list("AML", a), list("death", e))) { chk(F5, pn, paste0("csHR_", z[[1]]), cl, z[[2]]$csHR, S5, "stat"); chk(F5, pn, paste0("lo_", z[[1]]), cl, z[[2]]$lo, S5, "stat"); chk(F5, pn, paste0("hi_", z[[1]]), cl, z[[2]]$hi, S5, "stat") } }
  ref <- "oligomutated MDS/AML"; hu <- hh[hh$cause == "AML transformation", ]; he <- hh[hh$cause == "death without AML", ]
  chk(F5, pn, "class_n", ref, tt$n - sum(hu$n_class), paste(S5, "(reference = total minus other classes)"))
  chk(F5, pn, "events_AML", ref, tt$AML - sum(hu$events), paste(S5, "(reference = total minus other classes)")); chk(F5, pn, "events_death", ref, tt$death_noAML - sum(he$events), paste(S5, "(reference = total minus other classes)")) }
SB5 <- "class_analyses/tables/D15_key_conditional_LunnMcNeil.csv / _HR.csv / _tests.csv (VL/L/ML, primary)"
lb <- l15[l15$population == "VL/L/ML", ]; tb <- t15[t15$population == "VL/L/ML" & t15$variant == "primary", ]
chk(F5, "B", "n_total", "", lb$n, SB5); chk(F5, "B", "AML_total", "", lb$AML, SB5); chk(F5, "B", "death_noAML_total", "", lb$death_noAML, SB5)
chk(F5, "B", "n_total", "", tb$n, SB5); R[[length(R)]]$item <- "n_total (D15_tests)"
chk(F5, "B", "interaction_p", "", lb$interaction_p, SB5, "stat"); chk(F5, "B", "interaction_chisq", "", lb$interaction_chisq, SB5, "stat"); chk(F5, "B", "interaction_df", "", lb$interaction_df, SB5)
hb <- h15[h15$population == "VL/L/ML" & h15$variant == "primary", ]
for (i in seq_len(nrow(hb))) { cz <- if (hb$model[i] == "csHR AML") "AML" else if (hb$model[i] == "csHR death w/o AML") "death" else NA; if (is.na(cz)) next
  for (it in c("csHR_", "lo_", "hi_")) chk(F5, "B", paste0(it, cz), hb$term[i], hb[[c(csHR_ = "HR", lo_ = "lo", hi_ = "hi")[[it]]]][i], SB5, "stat")
  # Lunn-McNeil refit on the recomputed population = cause-specific Cox estimate of D15 (identity of the two models); 1e-4 relative
  v <- fv(F5, "B", paste0("reproduced_csHR_", cz), hb$term[i]); ok <- is.finite(v) && abs(v - hb$HR[i]) <= 1e-4 * max(1, hb$HR[i]) || (hb$HR[i] < 1e-5 && v < 1e-5)
  R[[length(R) + 1]] <- data.frame(figure = F5, panel = "B", item = paste0("reproduced_csHR_", cz), group = hb$term[i], figure_value = v, reference_value = hb$HR[i], source = paste(SB5, "(refit; 1e-4 relative)"), status = if (ok) "OK" else "MISMATCH") }
nref(F5, "per-class n and events in panel B (recomputed from the patient data on the D15 population; totals checked)")
# ---------------- Figure 6 (v3): subgroup delta c (REPORT_D items 11-13) ----------------
F6 <- F[["fig6"]]; s13 <- td("D9_item13_subgroup_discrimination.csv"); s13 <- s13[s13$direction == "+ class", ]
s11 <- td("D9_item11_TaziOnly_ELN2022_added_value.csv"); s12 <- td("D9_item12_ELN2024_added_value.csv"); REFF <- "score + age + blasts + Hb + PLT + WBC"
sel6 <- list(
  list("A", "All patients | Tazi cohort (ELN2022)", "D9_item11", s11[s11$item == 11 & s11$set == "Tazi-only, ELN2022 S6 (n=3096)" & s11$reference == REFF & s11$direction == "+ class", ]),
  list("A", "ELN2022 risk | Favorable", "D9_item13", s13[s13$subgroup_family == "(b) ELN2022" & s13$subgroup == "favorable", ]),
  list("A", "ELN2022 risk | Intermediate", "D9_item13", s13[s13$subgroup_family == "(b) ELN2022" & s13$subgroup == "intermediate", ]),
  list("A", "ELN2022 risk | Adverse", "D9_item13", s13[s13$subgroup_family == "(b) ELN2022" & s13$subgroup == "adverse", ]),
  list("A", "Age | <60 years", "D9_item13", s13[s13$subgroup_family == "(c) age, AML (Tazi)" & s13$subgroup == "<60", ]),
  list("A", "Age | 60–69 years", "D9_item13", s13[s13$subgroup_family == "(c) age, AML (Tazi)" & s13$subgroup == "60-69", ]),
  list("A", "Age | ≥70 years", "D9_item13", s13[s13$subgroup_family == "(c) age, AML (Tazi)" & s13$subgroup == ">=70", ]),
  list("A", "ELN2024 subset | ELN2024-scored (ref. ELN2024)", "D9_item12", s12[s12$set == "324 (use_eln2024)" & s12$reference == REFF & s12$direction == "+ class", ]),
  list("B", "Cohort | IWG-PM", "D9_item13", s13[s13$subgroup == "IWG-PM (ref IPSS-M)", ]),
  list("B", "Cohort | Kewan et al", "D9_item13", s13[s13$subgroup == "Kewan (ref IPSS-M)", ]),
  list("B", "IPSS-M group (IWG-PM) | Lower (VL/L/ML)", "D9_item13", s13[s13$subgroup == "lower (VL/L/ML)", ]),
  list("B", "IPSS-M group (IWG-PM) | Higher (MH/H/VH)", "D9_item13", s13[s13$subgroup == "higher (MH/H/VH)", ]),
  list("B", "ICC 2022 | MDS/AML (IWG-PM)", "D9_item13", s13[s13$subgroup == "v3 assessable (IWG-PM; ref IPSS-M)", ]),
  list("B", "Age (IWG-PM + Kewan et al) | <60 years", "D9_item13", s13[s13$subgroup_family == "(c) age, MDS (IPSS-M set)" & s13$subgroup == "<60", ]),
  list("B", "Age (IWG-PM + Kewan et al) | 60–69 years", "D9_item13", s13[s13$subgroup_family == "(c) age, MDS (IPSS-M set)" & s13$subgroup == "60-69", ]),
  list("B", "Age (IWG-PM + Kewan et al) | ≥70 years", "D9_item13", s13[s13$subgroup_family == "(c) age, MDS (IPSS-M set)" & s13$subgroup == ">=70", ]),
  list("B", "Treatment (IWG-PM + Kewan et al) | Intensive", "D9_item13", s13[s13$subgroup_family == "(d) treatment, MDS (IPSS-M set)" & s13$subgroup == "Intensive", ]),
  list("B", "Treatment (IWG-PM + Kewan et al) | Non-intensive", "D9_item13", s13[s13$subgroup_family == "(d) treatment, MDS (IPSS-M set)" & s13$subgroup == "Non-Intensive", ]),
  list("B", "Treatment (IWG-PM + Kewan et al) | Untreated", "D9_item13", s13[s13$subgroup_family == "(d) treatment, MDS (IPSS-M set)" & s13$subgroup == "Untreated", ]))
TBN <- c(D9_item11 = "D9_item11_TaziOnly_ELN2022_added_value.csv", D9_item12 = "D9_item12_ELN2024_added_value.csv", D9_item13 = "D9_item13_subgroup_discrimination.csv (+ class)")
for (z in sel6) { r <- z[[4]]; stopifnot(nrow(r) == 1); src <- paste0("class_analyses/tables/", TBN[[z[[3]]]]); g <- z[[2]]
  chk(F6, z[[1]], "n", g, r$n, src); chk(F6, z[[1]], "events", g, r$events, src); chk(F6, z[[1]], "delta_c_corrected", g, r$delta_c_corrected, src, "stat")
  chk(F6, z[[1]], "ci_lo", g, r$corrected_ci_lo_shifted, src, "stat"); chk(F6, z[[1]], "ci_hi", g, r$corrected_ci_hi_shifted, src, "stat"); chk(F6, z[[1]], "LRT_p", g, r$LRT_p, src, "stat")
  chk(F6, z[[1]], "LRT_chisq", g, r$LRT_chisq, src, "stat"); chk(F6, z[[1]], "LRT_df", g, r$LRT_df, src); chk(F6, z[[1]], "lt100_events_flag", g, as.numeric(r$events < 100), paste(src, "(events < 100)")) }
nref(F6, "-")
# ---------------- S1 (v3): AIC / BIC by k (D_k_selection) ----------------
F1s <- F[["model_selection"]]; ks <- td("D_k_selection.csv"); ks <- ks[ks$file == "totIC_filtered.rds", ]; SK <- "class_analyses/tables/D_k_selection.csv (filtered grid, chi 0.5)"
for (i in seq_len(nrow(ks))) { g <- sprintf("k=%d", ks$k[i]); chk(F1s, "B", "dBIC_vs_min", g, ks$dBIC_vs_min[i], SK, "stat"); chk(F1s, "B", "dAIC_vs_min", g, ks$dAIC_vs_min[i], SK, "stat")
  chk(F1s, "B", "BIC_grid_vs_table", g, 0, paste(SK, "vs totIC_filtered.rds grid (difference 0)"), "stat")
  if (!is.na(ks$AIC_gain_from_previous_k[i])) { chk(F1s, "C", "AIC_gain", g, ks$AIC_gain_from_previous_k[i], SK, "stat"); chk(F1s, "C", "BIC_gain", g, ks$BIC_gain_from_previous_k[i], SK, "stat") } }
nref(F1s, "grid cells at other chi values: read directly from local/BIC_AIC/totIC_filtered.rds (the source)")
# ---------------- S4 (v3): k=9 vs k=10 (D7) ----------------
F4s <- F[["k10_results"]]; SD7 <- "class_analyses/tables/D7_item07_*"
hr7 <- td("D7_item07_Table2_HR_k9_k10.csv"); ci7 <- td("D7_item07_Table2_CIF5_k9_k10.csv"); st7 <- td("D7_item07_Table2_tests_k9_k10.csv")
lm7 <- td("D7_item07_LunnMcNeil_k9_k10.csv"); s87 <- td("D7_item07_S8_within_IPSSM_k9_k10.csv"); s117 <- td("D7_item07_S11_k9_k10.csv")
PAIR <- c("TP53-complex" = "k10-3 TP53-complex-like", "RUNX1/BCOR high-blast" = "k10-5 SRSF2 (RUNX1/BCOR + CMML-like)", "U2AF1/ASXL1 dysplastic" = "k10-2 U2AF1/ASXL1-like",
          "oligomutated MDS/AML" = "k10-4 oligomutated-like", "low-blast myelodysplastic/CMML-like" = NA, "SF3B1-dominant low-blast MDS" = "k10-10 SF3B1-like")
for (cl in names(PAIR)) for (k in c(9, 10)) { term <- if (k == 9) cl else PAIR[[cl]]; if (is.na(term)) next
  for (md in c("csHR AML", "csHR death w/o AML")) { r <- hr7[hr7$k == k & hr7$model == md & hr7$term == term, ]; if (!nrow(r)) next; g <- paste(cl, md, paste0("k=", k), sep = " | ")
    chk(F4s, "A", "HR", g, r$HR, "class_analyses/tables/D7_item07_Table2_HR_k9_k10.csv", "stat"); chk(F4s, "A", "lo", g, r$lo, "class_analyses/tables/D7_item07_Table2_HR_k9_k10.csv", "stat"); chk(F4s, "A", "hi", g, r$hi, "class_analyses/tables/D7_item07_Table2_HR_k9_k10.csv", "stat") }
  r <- ci7[ci7$k == k & ci7$class == term, ]; g <- paste(cl, paste0("k=", k), sep = " | "); chk(F4s, "B", "cif5", g, r$cif5_AML, "class_analyses/tables/D7_item07_Table2_CIF5_k9_k10.csv", "stat"); chk(F4s, "B", "n", g, r$n, "class_analyses/tables/D7_item07_Table2_CIF5_k9_k10.csv") }
it2 <- "item 2: 2,201 continuous IPSS-M (FG / csAML class LRT in the two P columns)"
TS7 <- list("Table 2: Fine–Gray, class" = function(k) st7$FG_p[st7$k == k], "Class × cause: whole IWG-PM + IPSS-M" = function(k) lm7$interaction_p[lm7$k == k & grepl("with IPSS-M", lm7$label, fixed = TRUE)],
  "Class × cause: IPSS-M L+VL" = function(k) lm7$interaction_p[lm7$k == k & grepl("Low + Very-Low", lm7$label, fixed = TRUE)], "Class × cause: IPSS-M VH+H" = function(k) lm7$interaction_p[lm7$k == k & grepl("Very-High + High", lm7$label, fixed = TRUE)],
  "IPSS-M L+VL: CIF of AML (Gray)" = function(k) s87$CIF_gray_p[s87$k == k & s87$stratum == "Low + Very-Low"], "IPSS-M L+VL: cs AML, age-adjusted" = function(k) s87$csAML_ageadj_p[s87$k == k & s87$stratum == "Low + Very-Low"],
  "IPSS-M VH+H: CIF of AML (Gray)" = function(k) s87$CIF_gray_p[s87$k == k & s87$stratum == "Very-High + High"], "IPSS-M VH+H: cs AML, age-adjusted" = function(k) s87$csAML_ageadj_p[s87$k == k & s87$stratum == "Very-High + High"],
  "Continuous IPSS-M: Fine–Gray AML, class" = function(k) s87$CIF_gray_p[s87$k == k & s87$stratum == it2], "Continuous IPSS-M: cs AML, class" = function(k) s87$csAML_ageadj_p[s87$k == k & s87$stratum == it2],
  "MDS OS: class added to IPSS-M + age" = function(k) s117$LRT_p[s117$k == k & s117$subset == "MDS_2201" & s117$reference == "IPSSM_score + age"])
for (nm in names(TS7)) { chk(F4s, "C", "p_k9", nm, TS7[[nm]](9), SD7, "stat"); chk(F4s, "C", "p_k10", nm, TS7[[nm]](10), SD7, "stat") }
DS7 <- list(c("AML_Tazi", "eln2022_s6 + age + counts", "AML, Tazi: ELN2022 + age + counts"), c("AML_3217", "eln2022_s6 + age + counts", "AML, n=3,217: ELN2022 + age + counts"),
            c("MDS_2201", "IPSSM_score + age", "MDS, n=2,201: IPSS-M + age"), c("MDS_2201", "IPSSM_score + age + counts", "MDS, n=2,201: IPSS-M + age + counts"))
for (z in DS7) for (k in c(9, 10)) { r <- s117[s117$k == k & s117$subset == z[1] & s117$reference == z[2], ]; g <- paste(z[3], paste0("k=", k), sep = " | ")
  chk(F4s, "D", "delta_c_corrected", g, r$delta_c_corrected, "class_analyses/tables/D7_item07_S11_k9_k10.csv", "stat"); chk(F4s, "D", "ci_lo", g, r$corrected_ci_lo_shifted, "class_analyses/tables/D7_item07_S11_k9_k10.csv", "stat")
  chk(F4s, "D", "ci_hi", g, r$corrected_ci_hi_shifted, "class_analyses/tables/D7_item07_S11_k9_k10.csv", "stat") }
nref(F4s, "-")
# ---------------- S17 (v3): blast tier within class by cohort (D8) ----------------
F17 <- F[["tier_cohort"]]; c8 <- td("D8_item10_tier_by_cohort_counts.csv"); x8 <- td("D8_item10_tier_within_class_by_cohort_cox.csv")
cn <- read.csv(Sys.getenv("MARCS_CLASS_NAMES", file.path(MARCS_ROOT, "docs/class_names.csv")), stringsAsFactors = FALSE); S2I <- setNames(cn$internal_level, cn$short_6nov)
SC8 <- "class_analyses/tables/D8_item10_tier_by_cohort_counts.csv"; SX8 <- "class_analyses/tables/D8_item10_tier_within_class_by_cohort_cox.csv"
for (i in seq_len(nrow(c8))) { cl <- S2I[[c8$class[i]]]; for (tr in c("<10%", "10-19%", ">=20%")) chk(F17, "A", "n", paste(cl, c8$cohort[i], tr, sep = " | "), c8[[tr]][i], SC8)
  if (c8$cohort[i] == "Tazi") chk(F17, "A", "flagged", paste(cl, "Tazi", "10-19%", sep = " | "), c8$tazi_srcAML_lowBM_in_10_19[i], SC8)
  if (c8$cohort[i] == "Kewan") chk(F17, "A", "flagged", paste(cl, "Kewan", ">=20%", sep = " | "), c8$kewan_ge20_not_assessable[i], SC8) }
MOD8 <- c("pooled: age + strata(cohort) (6 Nov model)" = "Pooled (cohort strata)", "Tazi : age" = "Tazi et al", "Kewan : age" = "Kewan et al", "pooled S1+S2: age + strata(cohort)" = "Pooled, after S1 + S2")
for (cl in c("TP53-complex", "RUNX1/BCOR high-blast", "oligomutated MDS/AML")) for (md in names(MOD8)) { r <- x8[S2I[x8$class] == cl & x8$model == md & x8$interval == "all", ]
  chk(F17, "B", "n", paste(cl, MOD8[[md]], sep = " | "), r$n[1], SX8); chk(F17, "B", "deaths", paste(cl, MOD8[[md]], sep = " | "), r$events[1], SX8)
  for (ct in c(">=20%", "<10%")) { z <- r[r$contrast == ct, ]; pn <- if (ct == ">=20%") "B" else "C"; g <- paste(cl, MOD8[[md]], ct, sep = " | ")
    chk(F17, pn, "HR", g, if (nrow(z)) z$HR else NA, SX8, "stat"); if (nrow(z)) { chk(F17, pn, "lo", g, z$lo, SX8, "stat"); chk(F17, pn, "hi", g, z$hi, SX8, "stat") } } }
nref(F17, "-")

# ---------------- S20 (v3): calibration of the predicted 5-y CIF of AML (D4 item 2) ----------------
F20 <- F[["calibration"]]; c4 <- td("D4_item02_calibration_5y_deciles.csv"); SC4c <- "class_analyses/tables/D4_item02_calibration_5y_deciles.csv"
MLAB <- c(reference = "reference (IPSS-M + age + sex)", extended = "reference + class")
for (i in seq_len(nrow(c4))) { g <- paste(MLAB[[c4$model[i]]], paste0("decile ", c4$decile[i]), sep = " | ")
  chk(F20, "all", "n", g, c4$n[i], SC4c); chk(F20, "all", "AML", g, c4$AML[i], SC4c)
  for (it in c("predicted_5y", "observed_5y", "obs_lo", "obs_hi")) chk(F20, "all", it, g, c4[[it]][i], SC4c, "stat") }
for (md in names(MLAB)) { chk(F20, "all", "n_total", MLAB[[md]], sum(c4$n[c4$model == md]), SC4c); chk(F20, "all", "AML_total", MLAB[[md]], sum(c4$AML[c4$model == md]), SC4c) }
chk(F20, "all", "predicted_range_min", "", min(c4$predicted_5y), SC4c, "stat"); chk(F20, "all", "predicted_range_max", "", max(c4$predicted_5y), SC4c, "stat")
chk(F20, "all", "observed_range_max", "", max(c4$observed_5y), SC4c, "stat")
nref(F20, "-")

# ---------------- write ----------------
RES <- do.call(rbind, R); left <- L[!used, ]
if (nrow(left)) RES <- rbind(RES, data.frame(figure = left$figure, panel = left$panel, item = left$item, group = left$group, figure_value = left$value, reference_value = NA, source = "not compared", status = "NO_REFERENCE"))
write.csv(RES, file.path(ND, "CHECK_RESULTS.csv"), row.names = FALSE)
sm <- as.data.frame.matrix(table(RES$figure, factor(RES$status, levels = c("OK", "MISMATCH", "NO_REFERENCE"))))
ord <- unique(FIG_ORDER); sm <- sm[intersect(ord, rownames(sm)), , drop = FALSE]
mm <- RES[RES$status == "MISMATCH", ]
con <- file(file.path(ND, "CHECK_SUMMARY.md"), "w")
writeLines(c("# Number check", "", sprintf("Run %s. References: MARCS_TABLES=%s (prefix '%s'); MARCS_TABLES_LI=%s; labels table %s.", format(Sys.time()), REF_TABLES, PFX, REF_T2, LAB_TBL), "",
             "| Figure | OK | MISMATCH | NO_REFERENCE |", "|---|---|---|---|", sprintf("| %s | %d | %d | %d |", rownames(sm), sm$OK, sm$MISMATCH, sm$NO_REFERENCE), "",
             sprintf("Total: %d OK, %d MISMATCH, %d NO_REFERENCE (numbers at risk and other values without a reference table; listed in CHECK_RESULTS.csv).", sum(RES$status == "OK"), nrow(mm), sum(RES$status == "NO_REFERENCE")), "",
             if (length(FALLBACK)) paste0("Tables not found under MARCS_TABLES (read from label_analyses/tables instead): ", paste(FALLBACK, collapse = ", ")) else "", "",
             "## Mismatches", if (nrow(mm)) c("| Figure | Panel | Item | Group | Figure | Reference | Source |", "|---|---|---|---|---|---|---|",
               sprintf("| %s | %s | %s | %s | %s | %s | %s |", mm$figure, mm$panel, mm$item, mm$group, signif(mm$figure_value, 6), signif(mm$reference_value, 6), mm$source)) else "None."), con)
close(con)
print(sm); cat(sprintf("\nOK %d  MISMATCH %d  NO_REFERENCE %d\n", sum(RES$status == "OK"), nrow(mm), sum(RES$status == "NO_REFERENCE")))
if (nrow(mm)) { print(head(mm[, 1:7], 40)); quit(status = 1) }
