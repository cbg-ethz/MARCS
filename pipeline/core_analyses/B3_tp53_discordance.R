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
# B3 — TP53-complex class: composition, ICC-TP53 discordance, TP53-mutated outside the class,
#      KMT2A-r / MDS-5q members, within-class blast quartiles, treatment, WHO label, posterior confidence
source(file.path(MARCS_ROOT, "pipeline/core_analyses/00_setup.R"))
source(file.path(MARCS_ROOT, "pipeline/core_analyses/B0_labels_B.R"))
suppressPackageStartupMessages({ library(survminer); library(ggplot2) })
SCRIPT <- "B3_tp53_discordance.R"
b <- function(x) { x <- as.integer(x); x[is.na(x)] <- 0L; x }
for (f in FEAT44) master[[f]] <- b(master[[f]])
master$any_5_7_17 <- as.integer(master$X.5 == 1 | master$X.7 == 1 | master$X.17 == 1)
master$n_other_drivers <- master$n_drivers - master$TP53     # drivers other than TP53
master$in_tp53c <- master$class == "TP53-complex"
tp <- master[master$in_tp53c, ]
stopifnot(nrow(tp) == 613)

summ_geno <- function(d, label) {
  data.frame(group = label, n = nrow(d),
             TP53_n = sum(d$TP53), TP53_pct = 100 * mean(d$TP53),
             complex_n = sum(d$complex), complex_pct = 100 * mean(d$complex),
             del5_n = sum(d$X.5), del5_pct = 100 * mean(d$X.5), del7_n = sum(d$X.7), del7_pct = 100 * mean(d$X.7),
             del17_n = sum(d$X.17), del17_pct = 100 * mean(d$X.17),
             any_5_7_17_n = sum(d$any_5_7_17), any_5_7_17_pct = 100 * mean(d$any_5_7_17),
             TP53_and_complex_n = sum(d$TP53 == 1 & d$complex == 1), TP53_and_complex_pct = 100 * mean(d$TP53 == 1 & d$complex == 1),
             TP53_or_complex_n = sum(d$TP53 == 1 | d$complex == 1), neither_TP53_nor_complex_n = sum(d$TP53 == 0 & d$complex == 0),
             n_drivers_median = median(d$n_drivers), n_drivers_q1 = quantile(d$n_drivers, .25), n_drivers_q3 = quantile(d$n_drivers, .75),
             n_other_drivers_median = median(d$n_other_drivers), n_other_drivers_q1 = quantile(d$n_other_drivers, .25), n_other_drivers_q3 = quantile(d$n_other_drivers, .75),
             n_cyto_median = median(d$n_cyto),
             blasts_median = median(d$BM_BLASTS, na.rm = TRUE), blasts_q1 = quantile(d$BM_BLASTS, .25, na.rm = TRUE), blasts_q3 = quantile(d$BM_BLASTS, .75, na.rm = TRUE),
             blasts_lt10_pct = 100 * mean(d$BM_BLASTS < 10, na.rm = TRUE), blasts_10_19_pct = 100 * mean(d$BM_BLASTS >= 10 & d$BM_BLASTS < 20, na.rm = TRUE),
             blasts_ge20_pct = 100 * mean(d$BM_BLASTS >= 20, na.rm = TRUE), blasts_n = sum(!is.na(d$BM_BLASTS)),
             age_median = median(d$AGE, na.rm = TRUE), hb_median = median(as.numeric(d$HB), na.rm = TRUE), plt_median = median(as.numeric(d$PLT), na.rm = TRUE),
             top1_median = median(d$top1), margin_median = median(d$margin), margin_lt0.10_pct = 100 * mean(d$margin < 0.10), top1_lt0.5_pct = 100 * mean(d$top1 < 0.5),
             OS_events = sum(d$OS_STATUS), stringsAsFactors = FALSE)
}

# ============ (a) composition of the TP53-complex class ============
comp <- summ_geno(tp, "TP53-complex class (all members)")
write_tbl(comp, "B3a_tp53complex_composition.csv")
write_tbl(as.data.frame.matrix(table(tp$WHO_27, tp$ICC_27)) %>% tibble::rownames_to_column("WHO_2022"), "B3a_tp53complex_WHO_x_ICC_crosstab.csv")
write_tbl(tp %>% count(WHO_27, name = "n") %>% arrange(-n), "B3a_tp53complex_WHO_counts.csv")
write_tbl(tp %>% count(ICC_27, name = "n") %>% arrange(-n), "B3a_tp53complex_ICC_counts.csv")
write_tbl(tp %>% count(cohort, name = "n"), "B3a_tp53complex_cohort.csv")
blast_dist <- data.frame(bin = c("<10", "10-19", ">=20"), n = c(sum(tp$BM_BLASTS < 10), sum(tp$BM_BLASTS >= 10 & tp$BM_BLASTS < 20), sum(tp$BM_BLASTS >= 20)))
blast_dist$pct <- 100 * blast_dist$n / nrow(tp); write_tbl(blast_dist, "B3a_tp53complex_blast_bins.csv")
# drivers (other than TP53) distribution
write_tbl(tp %>% count(n_other_drivers, name = "n") %>% mutate(pct = 100 * n / nrow(tp)), "B3a_tp53complex_n_other_drivers.csv")
# feature frequencies in class
write_tbl(data.frame(feature = FEAT44, label = feature_names[FEAT44], n = sapply(FEAT44, function(f) sum(tp[[f]])), pct = sapply(FEAT44, function(f) 100 * mean(tp[[f]]))) %>% arrange(-pct), "B3a_tp53complex_feature_freq.csv")
# genotype architecture cells
arch <- tp %>% mutate(TP53m = ifelse(TP53 == 1, "TP53mut", "TP53wt"), CK = ifelse(complex == 1, "complex", "non-complex"), L = ifelse(any_5_7_17 == 1, "5/7/17p", "no 5/7/17p")) %>% count(TP53m, CK, L) %>% mutate(pct = 100 * n / nrow(tp))
write_tbl(arch, "B3a_tp53complex_architecture_cells.csv")
# the TP53-wild-type members: what do they carry?
tpwt <- tp[tp$TP53 == 0, ]
write_tbl(summ_geno(tpwt, "TP53-complex members WITHOUT TP53 mutation"), "B3a_tp53complex_TP53wt_members.csv")
write_tbl(tpwt %>% count(WHO_27, name = "n") %>% arrange(-n), "B3a_tp53complex_TP53wt_WHO.csv")

# ============ (b) ICC TP53-defined patients outside the class ============
icc_tp53 <- master[master$ICC_27 %in% c("AML TP53", "MDS/AML TP53", "MDS-TP53"), ]
tab_icc <- as.data.frame.matrix(table(icc_tp53$ICC_27, icc_tp53$class)) %>% tibble::rownames_to_column("ICC")
write_tbl(tab_icc, "B3b_iccTP53_by_class.csv")
icc_tp53$discordant <- !icc_tp53$in_tp53c
n_disc <- sum(icc_tp53$discordant)
disc <- icc_tp53[icc_tp53$discordant, ]
conc <- icc_tp53[!icc_tp53$discordant, ]
write_tbl(rbind(summ_geno(conc, "ICC TP53-defined, inside TP53-complex"), summ_geno(disc, "ICC TP53-defined, outside TP53-complex (discordant)")), "B3b_iccTP53_in_vs_out_summary.csv")
write_tbl(disc %>% count(class, name = "n") %>% arrange(-n), "B3b_discordant_destination_classes.csv")
# per-destination-class profile of the discordant
write_tbl(do.call(rbind, lapply(split(disc, droplevels(disc$class)), function(d) summ_geno(d, paste0("discordant -> ", as.character(d$class[1]))))), "B3b_discordant_by_destination_profile.csv")
# per-patient listing of the discordant (no identifiers beyond ID; IDs are study IDs)
write_tbl(disc %>% select(ID, cohort, ICC_27, WHO_27, class, TP53, complex, X.5, X.7, X.17, n_other_drivers, n_cyto, BM_BLASTS, AGE, top1, top2, margin, OS_YEARS, OS_STATUS, TG) %>% arrange(class), "B3b_discordant_patients.csv")
# co-mutation partners among discordant vs concordant (genes with freq >= 5% in either)
cm <- do.call(rbind, lapply(FEAT44, function(f) data.frame(feature = f, label = feature_names[[f]], n_in = sum(conc[[f]]), pct_in = 100 * mean(conc[[f]]), n_out = sum(disc[[f]]), pct_out = 100 * mean(disc[[f]]),
   fisher_p = fisher.test(table(factor(c(conc[[f]], disc[[f]]), levels = 0:1), factor(c(rep("in", nrow(conc)), rep("out", nrow(disc))))))$p.value)))
cm$holm_p <- holm_na(cm$fisher_p); write_tbl(cm %>% arrange(fisher_p), "B3b_discordant_vs_concordant_features.csv")

# OS in vs out (KM + log-rank + Cox adj age/cohort; also adj for disease label)
icc_tp53$grp <- factor(ifelse(icc_tp53$discordant, "ICC TP53 outside class", "ICC TP53 inside class"), levels = c("ICC TP53 inside class", "ICC TP53 outside class"))
km_b <- km_summary(icc_tp53, "grp"); write_tbl(km_b, "B3b_OS_in_vs_out_km.csv")
lr_b <- logrank(icc_tp53, "grp")
cx_b1 <- coxph(Surv(OS_YEARS, OS_STATUS) ~ grp + AGE + cohort, data = icc_tp53, ties = "efron")
cx_b2 <- coxph(Surv(OS_YEARS, OS_STATUS) ~ grp + AGE + cohort + ICC_27, data = icc_tp53, ties = "efron")
cx_b0 <- coxph(Surv(OS_YEARS, OS_STATUS) ~ grp, data = icc_tp53, ties = "efron")
cx_b3 <- coxph(Surv(OS_YEARS, OS_STATUS) ~ grp + AGE + cohort + ICC_27 + TG, data = icc_tp53, ties = "efron")
hrrow <- function(f, lab) { s <- summary(f); data.frame(model = lab, n = f$n, events = f$nevent, HR = s$conf.int["grpICC TP53 outside class", 1], lo = s$conf.int["grpICC TP53 outside class", 3], hi = s$conf.int["grpICC TP53 outside class", 4], p = s$coefficients["grpICC TP53 outside class", 5]) }
cox_b <- rbind(hrrow(cx_b0, "unadjusted"), hrrow(cx_b1, "age + cohort"), hrrow(cx_b2, "age + cohort + ICC subtype"), hrrow(cx_b3, "age + cohort + ICC subtype + treatment group (TG)"))
cox_b$logrank_p <- lr_b$p; write_tbl(cox_b, "B3b_OS_in_vs_out_cox.csv")
# within discordant: oligomutated vs spliceosome-chromatin vs inside
icc_tp53$grp3 <- factor(ifelse(!icc_tp53$discordant, "inside TP53-complex", ifelse(icc_tp53$class == "oligomutated MDS/AML", "outside: oligomutated", ifelse(icc_tp53$class == CLASS_LEVELS[3], "outside: spliceosome-chromatin", "outside: other classes"))),
                        levels = c("inside TP53-complex", "outside: oligomutated", "outside: spliceosome-chromatin", "outside: other classes"))
write_tbl(km_summary(icc_tp53, "grp3"), "B3b_OS_by_destination_km.csv")
s3 <- summary(coxph(Surv(OS_YEARS, OS_STATUS) ~ grp3 + AGE + cohort, data = icc_tp53, ties = "efron"))
write_tbl(data.frame(term = rownames(s3$conf.int), HR = s3$conf.int[, 1], lo = s3$conf.int[, 3], hi = s3$conf.int[, 4], p = s3$coefficients[, 5]), "B3b_OS_by_destination_cox_age_cohort.csv")
# KM figure
fitb <- survfit(Surv(OS_YEARS, OS_STATUS) ~ grp3, data = icc_tp53)
g <- ggsurvplot(fitb, data = icc_tp53, risk.table = TRUE, pval = sprintf("log-rank (in vs out, 2 groups) P = %s", fmt_p(lr_b$p)), pval.size = 3.2, xlim = c(0, 6), break.time.by = 1,
                legend.labs = levels(icc_tp53$grp3), legend.title = "", palette = c("#2f0000", "#EE9B00", "#BB3E03", "grey50"),
                title = sprintf("OS of ICC TP53-defined patients (n = %d) by MARCS assignment", nrow(icc_tp53)), xlab = "Years", ggtheme = theme_classic(base_size = 10), risk.table.height = 0.3)
g$table <- g$table + theme(axis.text.y = element_blank())
png(file.path(PATHS$figures, "B3b_KM_iccTP53_in_vs_out.png"), width = 8, height = 7, units = "in", res = 300); print(g); dev.off()
pdf(file.path(PATHS$figures, "B3b_KM_iccTP53_in_vs_out.pdf"), width = 8, height = 7); print(g); dev.off()

# ---- EXTRA (b2): TP53 allelic state in the Bernard (IWG-PM) subset -----------
# Bernard_IWG-PM_MDS.csv carries TP53multi / TP53mono. Cross-tabulate against class for
# (i) ICC TP53-defined Bernard patients and (ii) all TP53-mutated Bernard patients.
bern <- read.csv(file.path(MARCS_ROOT, "data/source/Bernard_IWG-PM_MDS.csv"), check.names = FALSE, stringsAsFactors = FALSE)
bern <- bern[!duplicated(bern$ID), ]
master$TP53multi <- bern$TP53multi[match(master$ID, bern$ID)]; master$TP53mono <- bern$TP53mono[match(master$ID, bern$ID)]
master$tp53_allelic <- ifelse(is.na(master$TP53multi), NA, ifelse(master$TP53multi == 1, "multi-hit", ifelse(master$TP53mono == 1, "mono-hit", "TP53 wild-type (Bernard call)")))
al <- master[!is.na(master$tp53_allelic), ]
write_tbl(as.data.frame.matrix(table(al$tp53_allelic, al$class)) %>% tibble::rownames_to_column("allelic_state"), "B3b2_bernard_allelic_state_by_class.csv")
al_icc <- al[al$ICC_27 %in% c("AML TP53", "MDS/AML TP53", "MDS-TP53"), ]
write_tbl(as.data.frame.matrix(table(al_icc$tp53_allelic, ifelse(al_icc$in_tp53c, "inside TP53-complex", "outside"))) %>% tibble::rownames_to_column("allelic_state"), "B3b2_bernard_iccTP53_allelic_in_vs_out.csv")
al_mut <- al[al$TP53 == 1, ]
tab_al <- table(al_mut$tp53_allelic, ifelse(al_mut$in_tp53c, "inside TP53-complex", "outside"))
write_tbl(as.data.frame.matrix(tab_al) %>% tibble::rownames_to_column("allelic_state"), "B3b2_bernard_TP53mut_allelic_in_vs_out.csv")
ft_al <- if (all(c("multi-hit", "mono-hit") %in% rownames(tab_al))) fisher.test(tab_al[c("multi-hit", "mono-hit"), ]) else NULL
# agreement between the harmonised binary TP53 feature and the Bernard call
write_tbl(as.data.frame.matrix(table(paste0("feature_TP53=", al$TP53), al$tp53_allelic)) %>% tibble::rownames_to_column("harmonised_feature"), "B3b2_bernard_TP53_feature_vs_call.csv")

# ============ (c) TP53-mutated patients overall ============
tpm <- master[master$TP53 == 1, ]
write_tbl(tpm %>% count(class, .drop = FALSE, name = "n") %>% mutate(pct_of_TP53mut = 100 * n / nrow(tpm)), "B3c_TP53mut_by_class.csv")
tpm$grp <- factor(ifelse(tpm$in_tp53c, "TP53-mut inside class", "TP53-mut outside class"), levels = c("TP53-mut inside class", "TP53-mut outside class"))
write_tbl(rbind(summ_geno(tpm[tpm$in_tp53c, ], "TP53-mutated inside TP53-complex"), summ_geno(tpm[!tpm$in_tp53c, ], "TP53-mutated outside TP53-complex")), "B3c_TP53mut_in_vs_out_summary.csv")
write_tbl(do.call(rbind, lapply(split(tpm[!tpm$in_tp53c, ], droplevels(tpm$class[!tpm$in_tp53c])), function(d) summ_geno(d, paste0("TP53-mut outside -> ", as.character(d$class[1]))))), "B3c_TP53mut_outside_by_class_profile.csv")
write_tbl(as.data.frame.matrix(table(tpm$ICC_27[!tpm$in_tp53c], tpm$class[!tpm$in_tp53c])) %>% tibble::rownames_to_column("ICC_27"), "B3c_TP53mut_outside_ICC_by_class.csv")
km_c <- km_summary(tpm, "grp"); write_tbl(km_c, "B3c_OS_TP53mut_in_vs_out_km.csv")
lr_c <- logrank(tpm, "grp")
c0 <- coxph(Surv(OS_YEARS, OS_STATUS) ~ grp, data = tpm, ties = "efron"); c1 <- coxph(Surv(OS_YEARS, OS_STATUS) ~ grp + AGE + cohort, data = tpm, ties = "efron")
c2 <- coxph(Surv(OS_YEARS, OS_STATUS) ~ grp + AGE + cohort + disease3, data = tpm, ties = "efron"); c3 <- coxph(Surv(OS_YEARS, OS_STATUS) ~ grp + AGE + cohort + disease3 + TG, data = tpm, ties = "efron")
hrrow2 <- function(f, lab) { s <- summary(f); data.frame(model = lab, n = f$n, events = f$nevent, HR = s$conf.int[1, 1], lo = s$conf.int[1, 3], hi = s$conf.int[1, 4], p = s$coefficients[1, 5]) }
cox_c <- rbind(hrrow2(c0, "unadjusted"), hrrow2(c1, "age + cohort"), hrrow2(c2, "age + cohort + disease3"), hrrow2(c3, "age + cohort + disease3 + TG")); cox_c$logrank_p <- lr_c$p
write_tbl(cox_c, "B3c_OS_TP53mut_in_vs_out_cox.csv")
# TP53-mutated outside class: by complex karyotype status
tpo <- tpm[!tpm$in_tp53c, ]; tpo$ck <- factor(ifelse(tpo$complex == 1, "outside, complex", "outside, non-complex"))
write_tbl(km_summary(tpo, "ck"), "B3c_TP53mut_outside_by_complex_km.csv")
fitc <- survfit(Surv(OS_YEARS, OS_STATUS) ~ grp, data = tpm)
g <- ggsurvplot(fitc, data = tpm, risk.table = TRUE, pval = sprintf("log-rank P = %s", fmt_p(lr_c$p)), pval.size = 3.2, xlim = c(0, 6), break.time.by = 1, legend.labs = levels(tpm$grp), legend.title = "", palette = c("#2f0000", "#EE9B00"),
                title = sprintf("OS of all TP53-mutated patients (n = %d) inside vs outside the TP53-complex class", nrow(tpm)), xlab = "Years", ggtheme = theme_classic(base_size = 10), risk.table.height = 0.25)
g$table <- g$table + theme(axis.text.y = element_blank())
png(file.path(PATHS$figures, "B3c_KM_TP53mut_in_vs_out.png"), width = 8, height = 7, units = "in", res = 300); print(g); dev.off()
pdf(file.path(PATHS$figures, "B3c_KM_TP53mut_in_vs_out.pdf"), width = 8, height = 7); print(g); dev.off()

# ============ (d) KMT2A-rearranged and MDS-5q members of the class ============
# (d1) by WHO 2022 label "AML t(v;11)" (the S4 count of 21) and by the binary features
k_who <- tp[tp$WHO_27 == "AML t(v;11)", ]
k_feat <- tp[tp$t.v.11. == 1 | tp$t.9.11. == 1, ]
d1 <- rbind(summ_geno(k_who, "TP53-complex members with WHO-2022 label AML t(v;11) (S4 basis)"),
            summ_geno(k_feat, "TP53-complex members with t(v;11) or t(9;11) binary feature"),
            summ_geno(master[master$WHO_27 == "AML t(v;11)" & master$class == "rearrangement-defined AML", ], "WHO AML t(v;11) in rearrangement-defined AML (comparison)"))
d1$feature_tv11_n <- c(sum(k_who$t.v.11.), sum(k_feat$t.v.11.), NA); d1$feature_t911_n <- c(sum(k_who$t.9.11.), sum(k_feat$t.9.11.), NA)
write_tbl(d1, "B3d_kmt2a_in_tp53complex.csv")
write_tbl(k_who %>% select(ID, cohort, WHO_27, ICC_27, t.v.11., t.9.11., TP53, complex, X.5, X.7, X.17, n_other_drivers, BM_BLASTS, top1, top2, margin, OS_YEARS, OS_STATUS), "B3d_kmt2a_tp53complex_patients.csv")
# 2nd-ranked class for these patients
pr <- fit9$probs; second <- apply(pr, 1, function(r) order(r, decreasing = TRUE)[2]); master$second_class <- CLUSTER_MAP9[second]
write_tbl(master[master$ID %in% k_who$ID, ] %>% count(second_class, name = "n"), "B3d_kmt2a_tp53complex_second_class.csv")
# WHO label vs feature agreement for t(v;11)
write_tbl(as.data.frame.matrix(table(paste0("WHO=", master$WHO_27 == "AML t(v;11)"), paste0("feat_tv11=", master$t.v.11., "_t911=", master$t.9.11.))) %>% tibble::rownames_to_column("who_tv11"), "B3d_who_tv11_vs_feature.csv")
# (d2) MDS-5q: WHO (62) and ICC (136), inside vs outside the class
for (lab in c("WHO", "ICC")) {
  col <- if (lab == "WHO") "WHO_27" else "ICC_27"
  m5 <- master[master[[col]] == "MDS-5q", ]
  m5$grp <- ifelse(m5$in_tp53c, "inside TP53-complex", "other classes")
  out <- rbind(summ_geno(m5, paste0(lab, " MDS-5q, all")), summ_geno(m5[m5$in_tp53c, ], paste0(lab, " MDS-5q inside TP53-complex")), summ_geno(m5[!m5$in_tp53c, ], paste0(lab, " MDS-5q outside TP53-complex")))
  out$ge1_additional_driver_n <- c(sum(m5$n_drivers >= 1), sum(m5$n_drivers[m5$in_tp53c] >= 1), sum(m5$n_drivers[!m5$in_tp53c] >= 1))
  out$ge1_additional_driver_pct <- 100 * out$ge1_additional_driver_n / out$n
  out$ge1_other_cyto_n <- c(sum(m5$n_cyto - m5$X.5 >= 1), sum((m5$n_cyto - m5$X.5)[m5$in_tp53c] >= 1), sum((m5$n_cyto - m5$X.5)[!m5$in_tp53c] >= 1))
  out$ge1_other_cyto_pct <- 100 * out$ge1_other_cyto_n / out$n
  out$TP53_or_complex_or_otherdriver_n <- c(sum(m5$TP53 == 1 | m5$complex == 1 | m5$n_drivers >= 1), sum((m5$TP53 == 1 | m5$complex == 1 | m5$n_drivers >= 1)[m5$in_tp53c]), sum((m5$TP53 == 1 | m5$complex == 1 | m5$n_drivers >= 1)[!m5$in_tp53c]))
  write_tbl(out, paste0("B3d_mds5q_", lab, "_summary.csv"))
  write_tbl(m5 %>% count(class, grp, name = "n"), paste0("B3d_mds5q_", lab, "_by_class.csv"))
  write_tbl(m5[!m5$in_tp53c, ] %>% count(class, n_drivers, name = "n"), paste0("B3d_mds5q_", lab, "_outside_ndrivers.csv"))
}

# ============ (e) within-class blast quartiles (Supp Fig 17) + Cox per 10% ============
quart <- function(d, col, label) {
  d <- d[!is.na(d[[col]]), ]
  d$q <- factor(paste0("Q", dplyr::ntile(d[[col]], 4)), levels = paste0("Q", 1:4))   # ntile as in generate_figures.R
  lr <- logrank(d, "q"); ks <- km_summary(d, "q")
  rng <- tapply(d[[col]], d$q, range)
  data.frame(class = as.character(d$class[1]), blast_variable = label, n = lr$n, events = lr$events, logrank_chisq = lr$chisq, logrank_p = lr$p,
             Q1_range = paste(rng$Q1, collapse = "-"), Q2_range = paste(rng$Q2, collapse = "-"), Q3_range = paste(rng$Q3, collapse = "-"), Q4_range = paste(rng$Q4, collapse = "-"),
             median_Q1 = ks$median[1], median_Q2 = ks$median[2], median_Q3 = ks$median[3], median_Q4 = ks$median[4], stringsAsFactors = FALSE)
}
qres <- do.call(rbind, lapply(CLASS_LEVELS, function(cl) rbind(
  quart(master[master$class == cl, ], "BM_PCT", "BM_BLASTS_PCT (source-reported, Tazi+Bernard; Supp Fig 17 variable)"),
  quart(master[master$class == cl, ], "BM_BLASTS", "BM_BLASTS (master table, all 7,180)"))))
write_tbl(qres, "B3e_blast_quartile_logrank_by_class.csv")
# Cox per 10% blasts within TP53-complex
cxq <- function(d, col, label, adj) {
  d <- d[!is.na(d[[col]]), ]; d$b10 <- d[[col]] / 10
  f <- coxph(as.formula(paste("Surv(OS_YEARS, OS_STATUS) ~ b10", adj)), data = d, ties = "efron")
  s <- summary(f); data.frame(blast_variable = label, model = paste("b10", adj), n = f$n, events = f$nevent, HR_per10 = s$conf.int["b10", 1], lo = s$conf.int["b10", 3], hi = s$conf.int["b10", 4], p = s$coefficients["b10", 5])
}
cq <- rbind(cxq(tp, "BM_PCT", "BM_BLASTS_PCT (n=406)", ""), cxq(tp, "BM_PCT", "BM_BLASTS_PCT (n=406)", "+ AGE + cohort"), cxq(tp, "BM_PCT", "BM_BLASTS_PCT (n=406)", "+ AGE + cohort + TG"),
            cxq(tp, "BM_BLASTS", "BM_BLASTS (all 613)", ""), cxq(tp, "BM_BLASTS", "BM_BLASTS (all 613)", "+ AGE + cohort"), cxq(tp, "BM_BLASTS", "BM_BLASTS (all 613)", "+ AGE + cohort + TG"))
write_tbl(cq, "B3e_tp53complex_cox_blasts_per10.csv")

# (e2) blast effect within TP53-complex BY COHORT and cohort-stratified (cohort is collinear with blast range)
e2 <- do.call(rbind, lapply(c("Tazi", "Bernard", "Kewan"), function(co) { d <- tp[tp$cohort == co, ]; d$q <- factor(dplyr::ntile(d$BM_BLASTS, 4)); lr <- logrank(d, "q")
  f <- coxph(Surv(OS_YEARS, OS_STATUS) ~ I(BM_BLASTS / 10) + AGE, data = d, ties = "efron"); s <- summary(f)
  data.frame(cohort = co, n = lr$n, events = lr$events, quartile_logrank_p = lr$p, quartile_ranges = paste(tapply(d$BM_BLASTS, d$q, function(x) paste(round(range(x), 1), collapse = "-")), collapse = " | "),
             HR_per10_adj_age = s$conf.int[1, 1], lo = s$conf.int[1, 3], hi = s$conf.int[1, 4], p = s$coefficients[1, 5]) }))
write_tbl(e2, "B3e2_tp53complex_blasts_by_cohort.csv")
tp$bbin3 <- cut(tp$BM_BLASTS, c(-1, 9.99, 19.99, 100), labels = c("<10", "10-19", ">=20"))
fs <- coxph(Surv(OS_YEARS, OS_STATUS) ~ bbin3 + AGE + strata(cohort), data = tp, ties = "efron"); ss <- summary(fs)
fs2 <- coxph(Surv(OS_YEARS, OS_STATUS) ~ relevel(bbin3, ref = "10-19") + AGE + strata(cohort), data = tp, ties = "efron"); ss2 <- summary(fs2)
e3 <- data.frame(contrast = c("10-19% vs <10%", ">=20% vs <10%", ">=20% vs 10-19%"), model = "bbin3 + AGE + strata(cohort), TP53-complex n=613",
                 HR = c(ss$conf.int[1, 1], ss$conf.int[2, 1], ss2$conf.int[2, 1]), lo = c(ss$conf.int[1, 3], ss$conf.int[2, 3], ss2$conf.int[2, 3]), hi = c(ss$conf.int[1, 4], ss$conf.int[2, 4], ss2$conf.int[2, 4]),
                 p = c(ss$coefficients[1, 5], ss$coefficients[2, 5], ss2$coefficients[2, 5]))
write_tbl(e3, "B3e2_tp53complex_blastbins_cohort_stratified.csv")
freeze("B3_tp53complex_blasts_Bernard_HR_per10_adj_age", e2$HR_per10_adj_age[2], n = e2$n[2], events = e2$events[2], subset = "TP53-complex, Bernard members (blasts 0-19%)", script = SCRIPT, note = sprintf("95%% CI %.2f-%.2f P=%.2g; quartile log-rank P=%.2g; Tazi: HR %.2f P=%.2f, quartile P=%.2f (n=%d)", e2$lo[2], e2$hi[2], e2$p[2], e2$quartile_logrank_p[2], e2$HR_per10_adj_age[1], e2$p[1], e2$quartile_logrank_p[1], e2$n[1]))
freeze("B3_tp53complex_bins_10_19_vs_lt10_HR_strat_cohort", e3$HR[1], n = 613, events = sum(tp$OS_STATUS), subset = "TP53-complex", script = SCRIPT, note = sprintf("95%% CI %.2f-%.2f P=%.2g; >=20 vs 10-19: HR %.2f (%.2f-%.2f) P=%.2f; >=20 vs <10: HR %.2f P=%.2f", e3$lo[1], e3$hi[1], e3$p[1], e3$HR[3], e3$lo[3], e3$hi[3], e3$p[3], e3$HR[2], e3$p[2]))

# ============ (f) treatment within TP53-complex; WHO label within class ============
tpt <- tp[!is.na(tp$TG), ]; tpt$TG <- droplevels(tpt$TG)
lr_f <- logrank(tpt, "TG"); km_f <- km_summary(tpt, "TG"); write_tbl(km_f, "B3f_tp53complex_treatment_km.csv")
f0 <- coxph(Surv(OS_YEARS, OS_STATUS) ~ TG, data = tpt, ties = "efron"); f1 <- coxph(Surv(OS_YEARS, OS_STATUS) ~ TG + AGE, data = tpt, ties = "efron")
f2 <- coxph(Surv(OS_YEARS, OS_STATUS) ~ TG + AGE + aml2, data = tpt, ties = "efron"); f3 <- coxph(Surv(OS_YEARS, OS_STATUS) ~ TG + AGE + BM_BLASTS, data = tpt, ties = "efron")
f4 <- coxph(Surv(OS_YEARS, OS_STATUS) ~ TG + AGE + BM_BLASTS + cohort, data = tpt, ties = "efron")
tgrow <- function(f, lab) { s <- summary(f); i <- grep("^TG", rownames(s$conf.int)); lrt <- 2 * (f$loglik[2] - coxph(update(formula(f), . ~ . - TG), data = tpt, ties = "efron")$loglik[2])
  data.frame(model = lab, n = f$n, events = f$nevent, term = rownames(s$conf.int)[i], HR = s$conf.int[i, 1], lo = s$conf.int[i, 3], hi = s$conf.int[i, 4], p = s$coefficients[i, 5], LRT_TG_chisq = lrt, LRT_TG_p = pchisq(lrt, 2, lower.tail = FALSE)) }
cox_f <- rbind(tgrow(f0, "unadjusted"), tgrow(f1, "+ age"), tgrow(f2, "+ age + AML flag"), tgrow(f3, "+ age + blasts"), tgrow(f4, "+ age + blasts + cohort")); cox_f$logrank_p <- lr_f$p
write_tbl(cox_f, "B3f_tp53complex_treatment_cox.csv")
write_tbl(as.data.frame.matrix(table(tpt$TG, tpt$cohort)) %>% tibble::rownames_to_column("TG"), "B3f_tp53complex_treatment_by_cohort.csv")
write_tbl(tpt %>% group_by(TG) %>% summarise(n = n(), blasts_median = median(BM_BLASTS), age_median = median(AGE, na.rm = TRUE), pct_AML = 100 * mean(is_AML_flag), pct_TP53 = 100 * mean(TP53), pct_complex = 100 * mean(complex)), "B3f_tp53complex_treatment_groups_profile.csv")
# PH
write_tbl(ph_check(f1, "TP53-complex: TG + AGE"), "B3f_tp53complex_treatment_ph.csv")
# WHO label (MDS vs AML) within class
tp$who2 <- factor(ifelse(grepl("^AML", tp$WHO_27), "AML (WHO 2022)", ifelse(grepl("^MDS", tp$WHO_27), "MDS (WHO 2022)", "other (CMML/MDS-MPN/aCML)")), levels = c("MDS (WHO 2022)", "AML (WHO 2022)", "other (CMML/MDS-MPN/aCML)"))
write_tbl(km_summary(tp, "who2"), "B3f_tp53complex_WHO_MDS_vs_AML_km.csv")
tp2 <- tp[tp$who2 != "other (CMML/MDS-MPN/aCML)", ]; tp2$who2 <- droplevels(tp2$who2)
lr_w <- logrank(tp2, "who2")
w0 <- coxph(Surv(OS_YEARS, OS_STATUS) ~ who2, data = tp2, ties = "efron"); w1 <- coxph(Surv(OS_YEARS, OS_STATUS) ~ who2 + AGE + cohort, data = tp2, ties = "efron"); w2 <- coxph(Surv(OS_YEARS, OS_STATUS) ~ who2 + AGE + cohort + TG, data = tp2, ties = "efron")
w3 <- coxph(Surv(OS_YEARS, OS_STATUS) ~ who2 + AGE + cohort + TP53 + complex + any_5_7_17, data = tp2, ties = "efron")
wA <- coxph(Surv(OS_YEARS, OS_STATUS) ~ who2 + AGE, data = tp2, ties = "efron"); wB <- coxph(Surv(OS_YEARS, OS_STATUS) ~ who2 + AGE + TP53 + complex + any_5_7_17, data = tp2, ties = "efron")
cox_w <- rbind(hrrow2(w0, "unadjusted"), hrrow2(wA, "age only"), hrrow2(wB, "age + TP53 + complex + 5/7/17p (no cohort)"), hrrow2(w1, "age + cohort"), hrrow2(w2, "age + cohort + TG"), hrrow2(w3, "age + cohort + TP53 + complex + 5/7/17p")); cox_w$logrank_p <- lr_w$p; cox_w$term <- "AML vs MDS (WHO 2022) within TP53-complex"
write_tbl(cox_w, "B3f_tp53complex_WHO_MDS_vs_AML_cox.csv")
write_tbl(as.data.frame.matrix(table(tp$who2, tp$cohort)) %>% tibble::rownames_to_column("WHO"), "B3f_tp53complex_WHO_by_cohort.csv")
wc <- do.call(rbind, lapply(c("Tazi", "Kewan"), function(co) { d <- tp2[tp2$cohort == co, ]; f <- coxph(Surv(OS_YEARS, OS_STATUS) ~ who2 + AGE, data = d, ties = "efron"); s <- summary(f)
  data.frame(cohort = co, n = f$n, events = f$nevent, n_AML = sum(d$who2 == "AML (WHO 2022)"), HR_AML_vs_MDS_adj_age = s$conf.int[1, 1], lo = s$conf.int[1, 3], hi = s$conf.int[1, 4], p = s$coefficients[1, 5]) }))
write_tbl(wc, "B3f_tp53complex_WHO_MDS_vs_AML_within_cohort.csv")
# also 3-level blast bins within class
tp$bbin <- factor(ifelse(tp$BM_BLASTS < 10, "<10%", ifelse(tp$BM_BLASTS < 20, "10-19%", ">=20%")), levels = c("<10%", "10-19%", ">=20%"))
write_tbl(km_summary(tp, "bbin"), "B3f_tp53complex_blastbins_km.csv"); lr_bb <- logrank(tp, "bbin")

# ============ (g) posterior confidence ============
post <- rbind(data.frame(group = "TP53-complex members", n = nrow(tp), top1_median = median(tp$top1), top1_q1 = quantile(tp$top1, .25), top1_q3 = quantile(tp$top1, .75), margin_median = median(tp$margin), margin_lt0.10_n = sum(tp$margin < .1), margin_lt0.10_pct = 100 * mean(tp$margin < .1), top1_lt0.5_n = sum(tp$top1 < .5), top1_lt0.5_pct = 100 * mean(tp$top1 < .5)),
              data.frame(group = "ICC TP53-defined inside class", n = nrow(conc), top1_median = median(conc$top1), top1_q1 = quantile(conc$top1, .25), top1_q3 = quantile(conc$top1, .75), margin_median = median(conc$margin), margin_lt0.10_n = sum(conc$margin < .1), margin_lt0.10_pct = 100 * mean(conc$margin < .1), top1_lt0.5_n = sum(conc$top1 < .5), top1_lt0.5_pct = 100 * mean(conc$top1 < .5)),
              data.frame(group = "ICC TP53-defined outside class (65)", n = nrow(disc), top1_median = median(disc$top1), top1_q1 = quantile(disc$top1, .25), top1_q3 = quantile(disc$top1, .75), margin_median = median(disc$margin), margin_lt0.10_n = sum(disc$margin < .1), margin_lt0.10_pct = 100 * mean(disc$margin < .1), top1_lt0.5_n = sum(disc$top1 < .5), top1_lt0.5_pct = 100 * mean(disc$top1 < .5)),
              data.frame(group = "KMT2A (WHO t(v;11)) inside class", n = nrow(k_who), top1_median = median(k_who$top1), top1_q1 = quantile(k_who$top1, .25), top1_q3 = quantile(k_who$top1, .75), margin_median = median(k_who$margin), margin_lt0.10_n = sum(k_who$margin < .1), margin_lt0.10_pct = 100 * mean(k_who$margin < .1), top1_lt0.5_n = sum(k_who$top1 < .5), top1_lt0.5_pct = 100 * mean(k_who$top1 < .5)))
write_tbl(post, "B3g_posterior_confidence.csv")
# posterior prob of TP53-complex class among the 65 discordant
disc$p_tp53c <- pr[match(disc$ID, master$ID), 7]
write_tbl(data.frame(stat = c("median p(TP53-complex) among 65 discordant", "n with p(TP53-complex) > 0.10", "n with p(TP53-complex) > 0.25", "n for which TP53-complex is 2nd-ranked"),
                     value = c(median(disc$p_tp53c), sum(disc$p_tp53c > .1), sum(disc$p_tp53c > .25), sum(master$second_class[match(disc$ID, master$ID)] == "TP53-complex"))), "B3g_discordant_posterior_tp53c.csv")

# ============ freeze headline numbers ============
freeze("B3_tp53complex_n", 613, subset = "TP53-complex", script = SCRIPT)
freeze("B3_tp53complex_TP53mut_pct", comp$TP53_pct, n = 613, subset = "TP53-complex", script = SCRIPT, note = sprintf("n=%d", comp$TP53_n))
freeze("B3_tp53complex_complex_pct", comp$complex_pct, n = 613, subset = "TP53-complex", script = SCRIPT, note = sprintf("n=%d", comp$complex_n))
freeze("B3_tp53complex_any5_7_17_pct", comp$any_5_7_17_pct, n = 613, subset = "TP53-complex", script = SCRIPT, note = sprintf("n=%d", comp$any_5_7_17_n))
freeze("B3_tp53complex_neither_TP53_nor_complex_n", comp$neither_TP53_nor_complex_n, n = 613, subset = "TP53-complex", script = SCRIPT)
freeze("B3_tp53complex_blasts_median", comp$blasts_median, n = 613, subset = "TP53-complex", script = SCRIPT, note = sprintf("IQR %.0f-%.0f; <10%%: %.1f%%, 10-19%%: %.1f%%, >=20%%: %.1f%%", comp$blasts_q1, comp$blasts_q3, comp$blasts_lt10_pct, comp$blasts_10_19_pct, comp$blasts_ge20_pct))
freeze("B3_iccTP53_total", nrow(icc_tp53), subset = "ICC AML-TP53 + MDS/AML-TP53 + MDS-TP53 (ICC_27)", script = SCRIPT, note = paste(capture.output(print(table(icc_tp53$ICC_27))), collapse = " "))
freeze("B3_iccTP53_discordant_n", n_disc, n = nrow(icc_tp53), subset = "ICC TP53-defined", script = SCRIPT)
freeze("B3_discordant_OS_logrank_p", lr_b$p, n = lr_b$n, events = lr_b$events, subset = "ICC TP53-defined, in vs out", script = SCRIPT)
freeze("B3_discordant_OS_HR_adj_age_cohort", cox_b$HR[2], n = cox_b$n[2], events = cox_b$events[2], subset = "ICC TP53-defined, out vs in", script = SCRIPT, note = sprintf("95%% CI %.2f-%.2f, P=%.3g", cox_b$lo[2], cox_b$hi[2], cox_b$p[2]))
freeze("B3_discordant_median_OS_out", km_b$median[2], n = km_b$n[2], events = km_b$events[2], subset = "ICC TP53 outside class", script = SCRIPT, note = sprintf("95%% CI %.2f-%.2f; inside: %.2f (%.2f-%.2f)", km_b$median_lo[2], km_b$median_hi[2], km_b$median[1], km_b$median_lo[1], km_b$median_hi[1]))
freeze("B3_TP53mut_total", nrow(tpm), subset = "TP53 binary feature = 1", script = SCRIPT)
freeze("B3_TP53mut_outside_n", sum(!tpm$in_tp53c), n = nrow(tpm), subset = "TP53-mutated outside TP53-complex", script = SCRIPT)
freeze("B3_TP53mut_OS_logrank_p", lr_c$p, n = lr_c$n, events = lr_c$events, subset = "TP53-mutated in vs out", script = SCRIPT)
freeze("B3_TP53mut_OS_HR_adj_age_cohort", cox_c$HR[2], n = cox_c$n[2], events = cox_c$events[2], subset = "TP53-mutated, out vs in", script = SCRIPT, note = sprintf("95%% CI %.2f-%.2f, P=%.3g; median out %.2f vs in %.2f", cox_c$lo[2], cox_c$hi[2], cox_c$p[2], km_c$median[2], km_c$median[1]))
freeze("B3_kmt2a_who_tv11_in_class_n", nrow(k_who), subset = "TP53-complex", script = SCRIPT, note = sprintf("TP53 %d, complex %d, -5 %d, -7 %d, -17 %d, any5/7/17 %d; median top1 %.3f, margin %.3f; feature t(v;11)=%d", d1$TP53_n[1], d1$complex_n[1], d1$del5_n[1], d1$del7_n[1], d1$del17_n[1], d1$any_5_7_17_n[1], d1$top1_median[1], d1$margin_median[1], d1$feature_tv11_n[1]))
for (i in seq_len(nrow(qres))) if (grepl("PCT", qres$blast_variable[i])) freeze(paste0("B3_blastquartile_logrank_p_", gsub("[^A-Za-z0-9]", "_", qres$class[i])), qres$logrank_p[i], n = qres$n[i], events = qres$events[i], subset = paste0(qres$class[i], "; BM_BLASTS_PCT"), script = SCRIPT)
freeze("B3_tp53complex_cox_blasts_per10_adj", cq$HR_per10[5], n = cq$n[5], events = cq$events[5], subset = "TP53-complex, BM_BLASTS all members, + age + cohort", script = SCRIPT, note = sprintf("95%% CI %.3f-%.3f, P=%.3g; with TG: HR %.3f P=%.3g (n=%d); BM_PCT subset adj: HR %.3f P=%.3g (n=%d)", cq$lo[5], cq$hi[5], cq$p[5], cq$HR_per10[6], cq$p[6], cq$n[6], cq$HR_per10[2], cq$p[2], cq$n[2]))
freeze("B3_tp53complex_treatment_logrank_p", lr_f$p, n = lr_f$n, events = lr_f$events, subset = "TP53-complex with TG", script = SCRIPT, note = paste(capture.output(print(table(tpt$TG))), collapse = " "))
freeze("B3_tp53complex_treatment_LRT_adj_age_blasts_p", cox_f$LRT_TG_p[cox_f$model == "+ age + blasts"][1], n = f3$n, events = f3$nevent, subset = "TP53-complex with TG", script = SCRIPT)
freeze("B3_tp53complex_WHO_AML_vs_MDS_logrank_p", lr_w$p, n = lr_w$n, events = lr_w$events, subset = "TP53-complex, WHO AML vs MDS", script = SCRIPT, note = sprintf("adj age+cohort HR %.2f (%.2f-%.2f) P=%.3g", cox_w$HR[2], cox_w$lo[2], cox_w$hi[2], cox_w$p[2]))
freeze("B3_tp53complex_blastbins_logrank_p", lr_bb$p, n = lr_bb$n, events = lr_bb$events, subset = "TP53-complex, <10/10-19/>=20", script = SCRIPT)
freeze("B3_tp53complex_margin_lt0.10_pct", post$margin_lt0.10_pct[1], n = 613, subset = "TP53-complex", script = SCRIPT)
freeze("B3_discordant_margin_lt0.10_pct", post$margin_lt0.10_pct[3], n = post$n[3], subset = "65 discordant ICC TP53", script = SCRIPT, note = sprintf("median top1 %.3f, median margin %.3f", post$top1_median[3], post$margin_median[3]))
if (!is.null(ft_al)) freeze("B3_bernard_allelic_multi_vs_mono_in_vs_out_fisher_p", ft_al$p.value, n = sum(tab_al[c("multi-hit", "mono-hit"), ]), subset = "Bernard TP53-mutated (feature) with allelic call", script = SCRIPT, note = paste(capture.output(print(tab_al)), collapse = " | "))

message("B3 done")
print(t(comp)); print(tab_icc); print(cox_b); print(km_b); print(cox_c); print(d1[, 1:16]); print(qres[grepl("PCT", qres$blast_variable), c("class", "n", "logrank_p")]); print(cq); print(cox_f); print(cox_w); print(post)
print(as.data.frame.matrix(table(al$tp53_allelic, al$class))); print(tab_al); if (!is.null(ft_al)) print(ft_al$p.value)
