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
# C2_crosswalks.R — every label-dependent count, old (WHO_27/ICC_27) vs new (rule-based WHO22/ICC22)
#   Supp Tables S4/S5 + Table 2 replacements (WHO 2022 x class, ICC 2022 x class)
#   TP53-complex composition (233 / 277 / 287 / 44 / 21 + MDS-biTP53), ICC TP53 inside/outside (412 / 65)
#   + survival HR, AML-MR dispersion, MDS-5q, NPM1 low-blast members, rearrangement-defined composition,
#   KMT2A-in-CK sensitivity
source(file.path(MARCS_ROOT, "pipeline/class_analyses/C0v3_setup_labels.R"))
S <- "D1_rerun_v3:v3_C2_crosswalks.R"
m <- master
xt <- function(lab, nm) { t <- as.data.frame.matrix(table(lab, m$class)); names(t) <- CLASS_SHORT[names(t)]; t$Total <- rowSums(t)
  t <- t[t$Total > 0, ]; t <- rbind(t, Total = colSums(t)); cbind(label = rownames(t), t) }
write_tbl(xt(m$WHO22s, "WHO"), "v3_C2_WHO2022_x_class.csv")
write_tbl(xt(m$ICC22s, "ICC"), "v3_C2_ICC2022_x_class.csv")
write_tbl(xt(m$WHO22s_prov, "WHO"), "v3_C2_WHO2022_provisional_x_class.csv")
write_tbl(xt(m$ICC22s_prov, "ICC"), "v3_C2_ICC2022_provisional_x_class.csv")
write_tbl(xt(m$WHO_27, "WHO"), "v3_C2_OLD_WHO27_x_class.csv"); write_tbl(xt(m$ICC_27, "ICC"), "v3_C2_OLD_ICC27_x_class.csv")
# by cohort, for the legend
write_tbl(as.data.frame.matrix(table(m$WHO22s, m$cohort)) %>% tibble::rownames_to_column("label"), "v3_C2_WHO2022_x_cohort.csv")
write_tbl(as.data.frame.matrix(table(m$ICC22s, m$cohort)) %>% tibble::rownames_to_column("label"), "v3_C2_ICC2022_x_cohort.csv")

ON <- list()   # old -> new rows
on <- function(item, old, new, n = NA, note = "", key = NULL) {
  ON[[length(ON) + 1]] <<- data.frame(item = item, old = as.character(old), new = as.character(new), n = as.character(n), source_script = S, note = note)
  if (!is.null(key)) freeze(key, new, n = n, subset = item, script = S, note = paste("old:", old, note))
}

# ---------------- TP53-complex composition ----------------
tc <- m[m$class == "TP53-complex", ]
old_mds3 <- sum(tc$WHO_27 %in% c("MDS-LB", "MDS-IB1", "MDS-IB2")); old_anymds <- sum(grepl("^MDS", tc$WHO_27) & !grepl("^MDS/MPN", tc$WHO_27))
old_amlmr <- sum(tc$WHO_27 == "AML MRC"); old_5q <- sum(tc$WHO_27 == "MDS-5q"); old_kmt <- sum(tc$WHO_27 == "AML t(v;11)")
new_mds3 <- sum(tc$WHO22s %in% c("MDS-LB", "MDS-IB1", "MDS-IB2")); new_bi <- sum(tc$WHO22s == "MDS-biTP53")
new_anymds <- sum(grepl("^MDS", tc$WHO22s) & !grepl("^MDS/MPN", tc$WHO22s)); new_amlmr <- sum(tc$WHO22s == "AML-MR"); new_5q <- sum(tc$WHO22s == "MDS-5q")
new_kmt <- sum(tc$WHO22s == "AML-KMT2A"); new_na <- sum(tc$WHO22s == "Not assessable")
on("TP53-complex: WHO MDS-LB/IB1/IB2 members", old_mds3, new_mds3, 613, "remaining after MDS-biTP53 is assigned", "v3_C2_TP53c_WHO_MDS_LB_IB")
on("TP53-complex: WHO MDS-biTP53 members", "0 (category absent)", new_bi, 613, "IWG-PM allelic state; elsewhere proxy TP53 + CK or -17/17p", "v3_C2_TP53c_WHO_biTP53")
on("TP53-complex: any WHO MDS label (excl. MDS/MPN)", old_anymds, new_anymds, 613, "", "v3_C2_TP53c_WHO_anyMDS")
on("TP53-complex: WHO AML-MR", old_amlmr, new_amlmr, 613, "", "v3_C2_TP53c_WHO_AMLMR")
on("TP53-complex: WHO MDS-5q", old_5q, new_5q, 613, "", "v3_C2_TP53c_WHO_MDS5q")
on("TP53-complex: WHO AML-KMT2A (t(v;11)/t(9;11) feature)", old_kmt, new_kmt, 613, "all in complex karyotype; 0 under the 11q23-in-CK sensitivity", "v3_C2_TP53c_WHO_KMT2A")
on("TP53-complex: WHO not assessable", 0, new_na, 613, "Kewan BM>=20% (translocations unmeasured) or source AML with BM<20%", "v3_C2_TP53c_WHO_NA")
# MDS-biTP53 vs the WHO 'discordance' at 20%: biTP53 (<20%) vs AML-MR (>=20%) within the class
bi_tab <- tc %>% count(WHO = as.character(WHO22s), cohort) %>% tidyr::pivot_wider(names_from = cohort, values_from = n, values_fill = 0)
write_tbl(bi_tab, "v3_C2_TP53complex_WHO2022_by_cohort.csv")
write_tbl(tc %>% count(ICC = as.character(ICC22s), cohort) %>% tidyr::pivot_wider(names_from = cohort, values_from = n, values_fill = 0), "v3_C2_TP53complex_ICC2022_by_cohort.csv")
write_tbl(tc %>% count(WHO = as.character(WHO22s), ICC = as.character(ICC22s)), "v3_C2_TP53complex_WHO_x_ICC.csv")
# biTP53 overall + where they sit
bi_all <- m[m$WHO22s == "MDS-biTP53", ]
on("WHO MDS-biTP53, all patients", "0 (category absent)", nrow(bi_all), 7180, sprintf("inside TP53-complex %d, outside %d (%s); IWG-PM %d (allelic), Kewan %d (proxy)", sum(bi_all$class == "TP53-complex"), sum(bi_all$class != "TP53-complex"),
   paste(names(table(droplevels(bi_all$class[bi_all$class != "TP53-complex"]))), table(droplevels(bi_all$class[bi_all$class != "TP53-complex"])), collapse = ", "), sum(bi_all$cohort == "Bernard"), sum(bi_all$cohort == "Kewan")), "v3_C2_WHO_biTP53_all")
# WHO 'TP53 entity' boundary within the class: MDS-biTP53 vs AML-MR at 20%
on("TP53-complex: WHO MDS (any) with TP53 not multi-hit (MDS-LB/IB1/IB2/5q among TP53-mutated)", sum(tc$TP53 == 1 & tc$WHO_27 %in% c("MDS-LB", "MDS-IB1", "MDS-IB2", "MDS-5q")),
   sum(tc$TP53 == 1 & tc$WHO22s %in% c("MDS-LB", "MDS-IB1", "MDS-IB2", "MDS-5q")), 613, "TP53-mutated class members still in a blast-tier WHO MDS label = IWG-PM mono-hit", "v3_C2_TP53c_WHO_MDS_TP53mut_nonbi")

# ---------------- ICC TP53 family inside vs outside ----------------
old_icc <- m$ICC_27 %in% c("AML TP53", "MDS/AML TP53", "MDS-TP53")
new_icc <- m$ICC_TP53_new; prov_icc <- m$ICC_TP53_prov
on("ICC TP53-defined (AML-TP53 + MDS/AML-TP53 + MDS-TP53), all", sprintf("%d (%d/%d/%d)", sum(old_icc), sum(m$ICC_27 == "AML TP53"), sum(m$ICC_27 == "MDS/AML TP53"), sum(m$ICC_27 == "MDS-TP53")),
   sprintf("%d (%d/%d/%d)", sum(new_icc), sum(m$ICC22s == "AML-TP53"), sum(m$ICC22s == "MDS/AML-TP53"), sum(m$ICC22s == "MDS-TP53")), 7180,
   sprintf("provisional (incl. %d Kewan not assessable) %d", sum(prov_icc & !new_icc), sum(prov_icc)))
freeze("v3_C2_ICC_TP53_total", sum(new_icc), n = 7180, subset = "all", script = S, note = sprintf("old %d; provisional %d", sum(old_icc), sum(prov_icc)))
on("ICC TP53-defined outside TP53-complex", sprintf("%d of %d", sum(old_icc & m$class != "TP53-complex"), sum(old_icc)),
   sprintf("%d of %d", sum(new_icc & m$class != "TP53-complex"), sum(new_icc)), sum(new_icc),
   paste("destinations:", paste(names(table(droplevels(m$class[new_icc & m$class != "TP53-complex"]))), table(droplevels(m$class[new_icc & m$class != "TP53-complex"])), collapse = ", ")), "v3_C2_ICC_TP53_outside")
freeze("v3_C2_ICC_TP53_inside", sum(new_icc & m$class == "TP53-complex"), n = sum(new_icc), subset = "ICC TP53 (new)", script = S)
outside_by_cls <- m[new_icc, ] %>% count(inside = class == "TP53-complex", class, ICC = as.character(ICC22s))
write_tbl(outside_by_cls, "v3_C2_ICC_TP53_inside_outside_by_class.csv")
# features inside vs outside
feat_io <- m[new_icc, ] %>% group_by(inside = class == "TP53-complex") %>%
  summarise(n = n(), complex = mean(complex), del5 = mean(X.5), del7 = mean(X.7), del17 = mean(X.17), any5717 = mean(X.5 | X.7 | X.17),
            blasts_med = median(BM_BLASTS), age_med = median(AGE), multihit_IWGPM = sum(tp53_multi_src == 1, na.rm = TRUE), n_IWGPM = sum(cohort == "Bernard"), .groups = "drop")
write_tbl(feat_io, "v3_C2_ICC_TP53_inside_outside_features.csv")
# survival
surv_io <- function(sel, lab) {
  d <- m[sel, ]; d$grp <- factor(ifelse(d$class == "TP53-complex", "inside", "outside"), levels = c("inside", "outside"))
  km <- km_summary(d, "grp"); lr <- logrank(d, "grp")
  fits <- list(unadj = coxph(Surv(OS_YEARS, OS_STATUS) ~ grp, d), age_cohort = coxph(Surv(OS_YEARS, OS_STATUS) ~ grp + AGE + cohort, d),
               age_cohort_TG = coxph(Surv(OS_YEARS, OS_STATUS) ~ grp + AGE + cohort + TG, d),
               age_strata_cohort = coxph(Surv(OS_YEARS, OS_STATUS) ~ grp + AGE + strata(cohort), d))
  hr <- bind_rows(lapply(names(fits), function(f) { s <- summary(fits[[f]]); i <- "grpoutside"
    data.frame(set = lab, model = f, n = fits[[f]]$n, events = fits[[f]]$nevent, HR = s$conf.int[i, 1], lo = s$conf.int[i, 3], hi = s$conf.int[i, 4], p = s$coefficients[i, "Pr(>|z|)"]) }))
  list(km = cbind(set = lab, km), lr = cbind(set = lab, lr), hr = hr)
}
sv <- list(old = surv_io(old_icc, "OLD ICC_27 TP53 (412)"), new = surv_io(new_icc, "NEW ICC 2022 TP53 (assessable)"), prov = surv_io(prov_icc, "NEW ICC 2022 TP53 (provisional incl. Kewan not assessable)"))
write_tbl(bind_rows(lapply(sv, `[[`, "km")), "v3_C2_ICC_TP53_inside_outside_KM.csv")
write_tbl(bind_rows(lapply(sv, `[[`, "lr")), "v3_C2_ICC_TP53_inside_outside_logrank.csv")
hrs <- bind_rows(lapply(sv, `[[`, "hr")); write_tbl(hrs, "v3_C2_ICC_TP53_inside_outside_HR.csv")
g <- function(set, model) hrs[hrs$set == set & hrs$model == model, ]
fh <- function(r) sprintf("%.2f (%.2f-%.2f), P = %s, n = %d", r$HR, r$lo, r$hi, fmt_p(r$p), r$n)
on("ICC TP53 outside vs inside: OS HR adj. age + cohort", fh(g("OLD ICC_27 TP53 (412)", "age_cohort")), fh(g("NEW ICC 2022 TP53 (assessable)", "age_cohort")), g("NEW ICC 2022 TP53 (assessable)", "age_cohort")$n,
   sprintf("provisional: %s", fh(g("NEW ICC 2022 TP53 (provisional incl. Kewan not assessable)", "age_cohort"))))
freeze("v3_C2_ICC_TP53_HR_age_cohort", g("NEW ICC 2022 TP53 (assessable)", "age_cohort")$HR, n = g("NEW ICC 2022 TP53 (assessable)", "age_cohort")$n, events = g("NEW ICC 2022 TP53 (assessable)", "age_cohort")$events,
       subset = "ICC TP53 (new)", script = S, note = fh(g("NEW ICC 2022 TP53 (assessable)", "age_cohort")))
on("ICC TP53 outside vs inside: OS HR adj. age + cohort + treatment", fh(g("OLD ICC_27 TP53 (412)", "age_cohort_TG")), fh(g("NEW ICC 2022 TP53 (assessable)", "age_cohort_TG")), g("NEW ICC 2022 TP53 (assessable)", "age_cohort_TG")$n, "Kewan dropped (no treatment)")
freeze("v3_C2_ICC_TP53_HR_age_cohort_TG", g("NEW ICC 2022 TP53 (assessable)", "age_cohort_TG")$HR, n = g("NEW ICC 2022 TP53 (assessable)", "age_cohort_TG")$n, subset = "ICC TP53 (new)", script = S, note = fh(g("NEW ICC 2022 TP53 (assessable)", "age_cohort_TG")))
kmn <- sv$new$km; kmo <- sv$old$km
on("ICC TP53 median OS outside vs inside (y)", sprintf("%.2f (%.2f-%.2f) vs %.2f (%.2f-%.2f)", kmo$median[2], kmo$median_lo[2], kmo$median_hi[2], kmo$median[1], kmo$median_lo[1], kmo$median_hi[1]),
   sprintf("%.2f (%.2f-%.2f) vs %.2f (%.2f-%.2f); log-rank P = %s", kmn$median[2], kmn$median_lo[2], kmn$median_hi[2], kmn$median[1], kmn$median_lo[1], kmn$median_hi[1], fmt_p(sv$new$lr$p)), sum(new_icc))
freeze("v3_C2_ICC_TP53_median_outside", kmn$median[2], n = kmn$n[2], subset = "ICC TP53 new, outside", script = S)
freeze("v3_C2_ICC_TP53_median_inside", kmn$median[1], n = kmn$n[1], subset = "ICC TP53 new, inside", script = S)

# ---------------- AML-MR dispersion ----------------
amr_old <- m$WHO_27 == "AML MRC"; amr_new <- m$WHO22s == "AML-MR"
disp <- data.frame(class = CLASS_LEVELS, old_WHO_AMLMRC = as.integer(table(m$class[amr_old])), new_WHO_AMLMR = as.integer(table(m$class[amr_new])),
                   new_WHO_AMLMR_prov = as.integer(table(m$class[m$WHO22s_prov == "AML-MR"])),
                   new_ICC_AML_MRGen = as.integer(table(m$class[m$ICC22s == "AML-MR-Gen"])), new_ICC_AML_MRCyto = as.integer(table(m$class[m$ICC22s == "AML-MR-Cyto"])),
                   new_ICC_MDSAML_MRGen = as.integer(table(m$class[m$ICC22s == "MDS/AML-MR-Gen"])), new_ICC_MDSAML_MRCyto = as.integer(table(m$class[m$ICC22s == "MDS/AML-MR-Cyto"])))
write_tbl(disp, "v3_C2_AMLMR_dispersion_by_class.csv")
on("WHO AML-MR: total and number of classes with >=1 member", sprintf("%d; %d classes", sum(amr_old), sum(disp$old_WHO_AMLMRC > 0)),
   sprintf("%d; %d classes (>=10 members: %d)", sum(amr_new), sum(disp$new_WHO_AMLMR > 0), sum(disp$new_WHO_AMLMR >= 10)), 7180,
   sprintf("by class: %s", paste(CLASS_SHORT, disp$new_WHO_AMLMR, collapse = ", ")), "v3_C2_WHO_AMLMR_total")
freeze("v3_C2_WHO_AMLMR_nclasses", sum(disp$new_WHO_AMLMR > 0), n = sum(amr_new), subset = "WHO AML-MR (new)", script = S)
# how AML-MR qualifies (R3 Haematologica #6): rule fired; single MR gene vs MR cytogenetics vs history
mrw <- m[amr_new, ]; mrw$n_mrgene <- rowSums(mrw[, MR_GENES_WHO])
mr_how <- mrw %>% mutate(route = ifelse(grepl("W3a", WHO22_rule), "MR cytogenetics", ifelse(grepl("W3b", WHO22_rule), ifelse(n_mrgene == 1, "single MR gene only", ">=2 MR genes"), "history only"))) %>%
  count(class, route) %>% tidyr::pivot_wider(names_from = route, values_from = n, values_fill = 0)
write_tbl(mr_how, "v3_C2_WHO_AMLMR_route_by_class.csv")
rt <- table(ifelse(grepl("W3a", mrw$WHO22_rule), "cyto", ifelse(grepl("W3b", mrw$WHO22_rule), ifelse(mrw$n_mrgene == 1, "gene1", "gene2"), "hist")))
freeze("v3_C2_WHO_AMLMR_route_cyto", rt[["cyto"]], n = nrow(mrw), subset = "WHO AML-MR", script = S, note = sprintf("single MR gene only %d; >=2 MR genes %d; history only %d", rt[["gene1"]], rt[["gene2"]], ifelse("hist" %in% names(rt), rt[["hist"]], 0)))
on("WHO AML-MR qualifying route", "not reported", sprintf("MR cytogenetics %d; single MR gene only %d; >=2 MR genes %d; history only %d", rt[["cyto"]], rt[["gene1"]], rt[["gene2"]], ifelse("hist" %in% names(rt), rt[["hist"]], 0)), nrow(mrw))
# ICC AML-MR (Gen + Cyto, AML tier)
icc_mr <- m$ICC22s %in% c("AML-MR-Gen", "AML-MR-Cyto"); icc_mr_old <- m$ICC_27 %in% c("AML MR-Gen", "AML MR-Cyto")
on("ICC AML-MR (gene + cytogenetic): total; classes", sprintf("%d; %d classes", sum(icc_mr_old), length(unique(m$class[icc_mr_old]))), sprintf("%d; %d classes", sum(icc_mr), length(unique(m$class[icc_mr]))), 7180)

# ---------------- MDS-5q ----------------
on("WHO MDS-5q: inside / outside TP53-complex", sprintf("%d / %d", sum(m$WHO_27 == "MDS-5q" & m$class == "TP53-complex"), sum(m$WHO_27 == "MDS-5q" & m$class != "TP53-complex")),
   sprintf("%d / %d", sum(m$WHO22s == "MDS-5q" & m$class == "TP53-complex"), sum(m$WHO22s == "MDS-5q" & m$class != "TP53-complex")), 7180,
   sprintf("new MDS-5q classes: %s", paste(names(table(droplevels(m$class[m$WHO22s == "MDS-5q"]))), table(droplevels(m$class[m$WHO22s == "MDS-5q"])), collapse = ", ")), "v3_C2_WHO_MDS5q_total")
on("ICC MDS-del(5q): inside / outside TP53-complex", sprintf("%d / %d", sum(m$ICC_27 == "MDS-5q" & m$class == "TP53-complex"), sum(m$ICC_27 == "MDS-5q" & m$class != "TP53-complex")),
   sprintf("%d / %d", sum(m$ICC22s == "MDS-del(5q)" & m$class == "TP53-complex"), sum(m$ICC22s == "MDS-del(5q)" & m$class != "TP53-complex")), 7180, "", "v3_C2_ICC_MDS5q_total")
old5 <- m[m$ICC_27 == "MDS-5q", ]
write_tbl(old5 %>% count(inside = class == "TP53-complex", new_ICC = as.character(ICC22s), new_WHO = as.character(WHO22s)), "v3_C2_old_MDS5q_to_new.csv")
on("Old ICC MDS-5q in TP53-complex (93) -> new ICC", "93 MDS-5q", paste(names(table(droplevels(old5$ICC22s[old5$class == "TP53-complex"]))), table(droplevels(old5$ICC22s[old5$class == "TP53-complex"])), collapse = ", "), 93)

# ---------------- NPM1-mutant class low-blast members ----------------
np <- m[m$class == "NPM1-mutant AML", ]
on("NPM1-mutant class: ICC AML-NPM1 / MDS or MDS/AML / CMML", sprintf("%d / %d / %d", sum(np$ICC_27 == "AML NPM1"), sum(grepl("^MDS", np$ICC_27) & !grepl("MPN", np$ICC_27)), sum(np$ICC_27 == "CMML")),
   sprintf("%d / %d / %d (not assessable %d)", sum(np$ICC22s == "AML-NPM1"), sum(grepl("^MDS", np$ICC22s) & !grepl("MPN", np$ICC22s)), sum(np$ICC22s == "CMML"), sum(np$ICC22s == "Not assessable")), 1145,
   "ICC requires >=10% blasts for AML-NPM1", "v3_C2_NPM1class_ICC_AMLNPM1")
on("NPM1-mutant class: WHO AML-NPM1", sum(np$WHO_27 == "AML NPM1"), sum(np$WHO22s == "AML-NPM1"), 1145, "WHO: no blast threshold for NPM1")
npm_low <- m[m$NPM1 == 1 & m$BM_BLASTS < 20, ]
write_tbl(npm_low %>% count(class, cohort, ICC = as.character(ICC22s), WHO = as.character(WHO22s)), "v3_C2_NPM1_mutated_lowblast_labels.csv")
on("NPM1-mutated with BM <20%: n; ICC AML-NPM1 / MDS or MDS/AML / CMML / NA", nrow(npm_low),
   sprintf("%d; %d / %d / %d / %d", nrow(npm_low), sum(npm_low$ICC22s == "AML-NPM1"), sum(grepl("^MDS", npm_low$ICC22s) & !grepl("MPN", npm_low$ICC22s)), sum(npm_low$ICC22s == "CMML"), sum(npm_low$ICC22s == "Not assessable")), nrow(npm_low))
# NPM1-mutated patients without WHO AML-NPM1 (R3: 1,147 mutated vs 1,140 labels)
on("NPM1-mutated without WHO AML-NPM1 label", sum(m$NPM1 == 1 & m$WHO_27 != "AML NPM1"), sum(m$NPM1 == 1 & m$WHO22s != "AML-NPM1"), sum(m$NPM1 == 1),
   paste(names(table(m$WHO22_rule[m$NPM1 == 1 & m$WHO22s != "AML-NPM1"])), table(m$WHO22_rule[m$NPM1 == 1 & m$WHO22s != "AML-NPM1"]), collapse = "; "))

# ---------------- rearrangement-defined AML composition ----------------
rd <- m[m$class == "rearrangement-defined AML", ]
rd_old <- rd %>% count(ICC_27) %>% arrange(-n); rd_new <- rd %>% count(ICC = as.character(ICC22s), cohort) %>% tidyr::pivot_wider(names_from = cohort, values_from = n, values_fill = 0)
write_tbl(rd_new, "v3_C2_rearrangement_defined_ICC2022_by_cohort.csv")
rearr_icc <- c("AML t(8;21)", "AML inv(16)", "AML t(6;9)", "AML t(9;11)", "AML other KMT2A-r", "AML inv(3)/t(3;3)", "AML t(9;22)")
rearr_old <- c("AML t(8;21)", "AML inv(16)", "AML t(6;9)", "AML t(9;11)", "AML inv(3)", "AML t(9;22)")
on("Rearrangement-defined AML: ICC rearranged / AML-NOS / AML-CEBPA", sprintf("%d / %d / %d", sum(rd$ICC_27 %in% rearr_old), sum(rd$ICC_27 == "AML NOS"), sum(rd$ICC_27 == "AML CEBPAbi")),
   sprintf("%d / %d / %d (not assessable %d, of which Kewan %d)", sum(rd$ICC22s %in% rearr_icc), sum(rd$ICC22s == "AML-NOS"), sum(rd$ICC22s == "AML-CEBPA"), sum(rd$ICC22s == "Not assessable"), sum(rd$ICC22s == "Not assessable" & rd$cohort == "Kewan")), 870,
   "ICC 'other KMT2A rearrangements' now included", "v3_C2_rearr_ICC_rearranged")
on("Rearrangement-defined AML: WHO genetically defined (translocation entities)", sum(rd$WHO_27 %in% c("AML t(8;21)", "AML inv(16)", "AML t(6;9)", "AML t(v;11)", "AML inv(3)")),
   sum(rd$WHO22s %in% c("AML-RUNX1::RUNX1T1", "AML-CBFB::MYH11", "AML-DEK::NUP214", "AML-KMT2A", "AML-MECOM", "AML-BCR::ABL1")), 870)
rd_k <- rd[rd$cohort == "Kewan", ]
on("Rearrangement-defined AML, Kewan members: new WHO labels", "68 (AML-MRC/NOS etc.)", paste(names(table(droplevels(rd_k$WHO22s))), table(droplevels(rd_k$WHO22s)), collapse = ", "), nrow(rd_k))

# ---------------- KMT2A-in-CK sensitivity ----------------
on("TP53-complex under 11q23-in-CK sensitivity: WHO MDS-LB/IB1/IB2 / biTP53 / AML-MR", "",
   sprintf("%d / %d / %d", sum(tc$WHO22_noKMT2Ack %in% c("MDS with low blasts", "MDS with increased blasts-1", "MDS with increased blasts-2")), sum(tc$WHO22_noKMT2Ack == "MDS with biallelic TP53 inactivation"),
           sum(tc$WHO22_noKMT2Ack == "AML, myelodysplasia-related")), 613)
on("ICC TP53 total under 11q23-in-CK sensitivity", "", sprintf("%d (inside %d)", sum(m$ICC22_noKMT2Ack %in% c("AML with mutated TP53", "MDS/AML with mutated TP53", "MDS with mutated TP53")),
   sum(m$ICC22_noKMT2Ack %in% c("AML with mutated TP53", "MDS/AML with mutated TP53", "MDS with mutated TP53") & m$class == "TP53-complex")), 7180)

# ---------------- Kewan AML labels (verified problem) ----------------
k <- m[m$cohort == "Kewan", ]
on("Kewan: WHO 2022 AML labels (n; with BM <20%)", sprintf("%d; %d", sum(grepl("^AML", k$WHO_2022_preferred)), sum(grepl("^AML", k$WHO_2022_preferred) & k$BM_BLASTS < 20)),
   sprintf("%d assessable AML (all AML-NPM1; %d with BM <20%%); %d not assessable with BM >=20%% (127 source MDS-EB2)", sum(grepl("^AML", k$WHO22)), sum(grepl("^AML", k$WHO22) & k$BM_BLASTS < 20), sum(!k$WHO22_assessable & k$BM_BLASTS >= 20)), 1357)
on("Kewan: WHO MDS-IB1 / ICC MDS-EB (5-9% tier)", sprintf("%d / %d", sum(k$WHO_27 == "MDS-IB1"), sum(k$ICC_27 == "MDS-EB")), sprintf("%d / %d", sum(k$WHO22s == "MDS-IB1"), sum(k$ICC22s == "MDS-EB")), 1357, "", "v3_C2_Kewan_IB1")
on("IWG-PM: WHO AML labels with BM <20%", sum(grepl("^AML", m$WHO_27[isB]) & m$BM_BLASTS[isB] < 20), sum(grepl("^AML", m$WHO22[isB])), 2281, "all remaining are WHO genetically defined AML (NPM1 13, KMT2A, MECOM, DEK::NUP214) which carry no blast threshold")
# AML-labelled in low-blast classes (R3 AJH #1)
for (cl in c("SF3B1-dominant low-blast MDS", "low-blast myelodysplastic/CMML-like"))
  on(sprintf("%s: ICC AML-labelled members", cl), sum(grepl("^AML", m$ICC_27[m$class == cl])), sprintf("%d (+%d not assessable)", sum(grepl("^AML", m$ICC22[m$class == cl])), sum(m$ICC22[m$class == cl] == "Not assessable")), sum(m$class == cl))

write_tbl(bind_rows(ON), "v3_C2_old_to_new_numbers.csv")
print(bind_rows(ON)[, 1:4])
