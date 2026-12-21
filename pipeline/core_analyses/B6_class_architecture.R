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
# B6 — class architecture: feature frequencies per class, top-3 enrichments (OR/Fisher/Holm), RUNX1/BCOR co-mutation,
#      rearrangement-defined AML composition, NPM1 class labels, posterior margin per class (S2)
source(file.path(MARCS_ROOT, "pipeline/core_analyses/00_setup.R"))
source(file.path(MARCS_ROOT, "pipeline/core_analyses/B0_labels_B.R"))
SCRIPT <- "B6_class_architecture.R"
b <- function(x) { x <- as.integer(x); x[is.na(x)] <- 0L; x }
for (f in FEAT44) master[[f]] <- b(master[[f]])

# ---- feature frequency table (all 44 binary features) per class ----
freq <- do.call(rbind, lapply(FEAT44, function(f) {
  v <- master[[f]]
  do.call(rbind, lapply(CLASS_LEVELS, function(cl) {
    inn <- master$class == cl
    a <- sum(v[inn]); bb <- sum(inn) - a; cc <- sum(v[!inn]); d <- sum(!inn) - cc
    ft <- fisher.test(matrix(c(a, bb, cc, d), 2))
    data.frame(class = cl, feature = f, label = feature_names[[f]], n_class = sum(inn), n_pos = a, pct_class = 100 * a / sum(inn), pct_rest = 100 * cc / sum(!inn),
               OR = (a * d) / (bb * cc), OR_fisher = unname(ft$estimate), OR_lo = ft$conf.int[1], OR_hi = ft$conf.int[2], fisher_p = ft$p.value, stringsAsFactors = FALSE)
  }))
}))
freq$holm_p <- holm_na(freq$fisher_p)   # Holm over all 44 x 9 = 396 tests
write_tbl(freq, "B6_feature_frequency_by_class_long.csv")
wide <- freq %>% mutate(cell = sprintf("%d (%.1f)", n_pos, pct_class)) %>% select(label, class, cell) %>% pivot_wider(names_from = class, values_from = cell)
write_tbl(wide, "B6_feature_frequency_by_class_wide.csv")
pctw <- freq %>% select(label, class, pct_class) %>% pivot_wider(names_from = class, values_from = pct_class)
write_tbl(pctw, "B6_feature_pct_by_class_wide.csv")
top3 <- freq %>% filter(n_pos >= 5) %>% group_by(class) %>% arrange(desc(OR_fisher), .by_group = TRUE) %>% slice_head(n = 3) %>% ungroup() %>%
  mutate(txt = sprintf("%s %.1f%% vs %.1f%% (OR %.1f, 95%% CI %.1f-%.1f; Holm P %s)", label, pct_class, pct_rest, OR_fisher, OR_lo, OR_hi, fmt_p(holm_p)))
write_tbl(top3, "B6_top3_enriched_features_by_class.csv")
# also top-5 by absolute difference and the DEPLETED features (OR<1 strongest)
dep3 <- freq %>% filter(pct_rest >= 5) %>% group_by(class) %>% arrange(OR_fisher, .by_group = TRUE) %>% slice_head(n = 3) %>% ungroup()
write_tbl(dep3, "B6_top3_depleted_features_by_class.csv")

# ---- heatmap of feature frequencies ----
suppressPackageStartupMessages(library(ggplot2))
hm <- freq %>% mutate(class = factor(class, levels = rev(CLASS_LEVELS)), label = factor(label, levels = feature_names[FEAT44]))
p <- ggplot(hm, aes(label, class, fill = pct_class)) + geom_tile(colour = "white") + geom_text(aes(label = ifelse(pct_class >= 10, sprintf("%.0f", pct_class), "")), size = 2.3) +
  scale_fill_gradient(low = "#f7f7f7", high = "#005F73", name = "% of class") + labs(x = NULL, y = NULL, title = "Frequency of the 44 binary class-learning features by MARCS class (% of class)") +
  theme_minimal(base_size = 9) + theme(axis.text.x = element_text(angle = 60, hjust = 1), panel.grid = element_blank())
ggsave(file.path(PATHS$figures, "B6_feature_heatmap.png"), p, width = 14, height = 5, dpi = 300); ggsave(file.path(PATHS$figures, "B6_feature_heatmap.pdf"), p, width = 14, height = 5)

# ---- RUNX1/BCOR co-mutation (S3) ----
rb <- master %>% group_by(class, .drop = FALSE) %>% summarise(n = n(), both = sum(RUNX1 == 1 & BCOR == 1), RUNX1_only = sum(RUNX1 == 1 & BCOR == 0), BCOR_only = sum(RUNX1 == 0 & BCOR == 1), neither = sum(RUNX1 == 0 & BCOR == 0)) %>%
  mutate(pct_both = 100 * both / n, pct_RUNX1_only = 100 * RUNX1_only / n, pct_BCOR_only = 100 * BCOR_only / n)
write_tbl(rb, "B6_runx1_bcor_cooccurrence.csv")
ref_rb <- read.csv(file.path(PATHS$rev27, "B_runx1_bcor_cooccurrence.csv"), check.names = FALSE)

# ---- rearrangement-defined AML composition ----
rd <- master[master$class == "rearrangement-defined AML", ]
rd$any_rearr_feat <- as.integer(rd$inv.16. == 1 | rd$t.8.21. == 1 | rd$t.9.11. == 1 | rd$t.v.11. == 1 | rd$t.6.9. == 1 | rd$inv.3. == 1 | rd$t.9.22. == 1)
rd_feat <- data.frame(item = c("n", "any AML-defining rearrangement (binary features: inv16, t8;21, t9;11, t(v;11), t6;9, inv3, t9;22)", "no rearrangement feature", "inv(16)", "t(8;21)", "t(9;11)", "t(v;11)", "t(6;9)", "inv(3)", "t(9;22)", "CEBPA (gene-level)", "no rearrangement and no CEBPA", "NPM1", "FLT3", "complex"),
                      n = c(nrow(rd), sum(rd$any_rearr_feat), sum(rd$any_rearr_feat == 0), sum(rd$inv.16.), sum(rd$t.8.21.), sum(rd$t.9.11.), sum(rd$t.v.11.), sum(rd$t.6.9.), sum(rd$inv.3.), sum(rd$t.9.22.), sum(rd$CEBPA), sum(rd$any_rearr_feat == 0 & rd$CEBPA == 0), sum(rd$NPM1), sum(rd$FLT3), sum(rd$complex)))
rd_feat$pct <- 100 * rd_feat$n / nrow(rd); write_tbl(rd_feat, "B6_rearr_defined_composition_features.csv")
rd_icc <- rd %>% count(ICC_27, name = "n") %>% arrange(-n) %>% mutate(pct = 100 * n / nrow(rd)); write_tbl(rd_icc, "B6_rearr_defined_ICC_labels.csv")
rd_who <- rd %>% count(WHO_27, name = "n") %>% arrange(-n) %>% mutate(pct = 100 * n / nrow(rd)); write_tbl(rd_who, "B6_rearr_defined_WHO_labels.csv")
icc_rearr_labels <- c("AML inv(16)", "AML t(8;21)", "AML t(9;11)", "AML t(6;9)", "AML inv(3)", "AML t(9;22)")
rd_icc_summary <- data.frame(item = c("ICC AML-defining rearrangement label (inv16/t8;21/t9;11/t6;9/inv3/t9;22)", "ICC AML NOS", "ICC AML CEBPAbi", "ICC AML MR-Cyto", "ICC AML MR-Gen", "ICC other"),
                             n = c(sum(rd$ICC_27 %in% icc_rearr_labels), sum(rd$ICC_27 == "AML NOS"), sum(rd$ICC_27 == "AML CEBPAbi"), sum(rd$ICC_27 == "AML MR-Cyto"), sum(rd$ICC_27 == "AML MR-Gen"), sum(!rd$ICC_27 %in% c(icc_rearr_labels, "AML NOS", "AML CEBPAbi", "AML MR-Cyto", "AML MR-Gen"))))
write_tbl(rd_icc_summary, "B6_rearr_defined_ICC_summary.csv")
# AML NOS members of the class: what do they carry?
nos <- rd[rd$ICC_27 == "AML NOS", ]
nos_prof <- data.frame(feature = FEAT44, label = feature_names[FEAT44], n = sapply(FEAT44, function(f) sum(nos[[f]])), pct = sapply(FEAT44, function(f) 100 * mean(nos[[f]]))) %>% arrange(-pct)
nos_prof$n_NOS <- nrow(nos); write_tbl(nos_prof, "B6_rearr_defined_AML_NOS_features.csv")
nos_clin <- data.frame(n = nrow(nos), n_drivers_median = median(nos$n_drivers), n_drivers_0 = sum(nos$n_drivers == 0), pct_drivers_0 = 100 * mean(nos$n_drivers == 0), blasts_median = median(nos$BM_BLASTS), age_median = median(nos$AGE, na.rm = TRUE), pct_FLT3 = 100 * mean(nos$FLT3), pct_CEBPA = 100 * mean(nos$CEBPA), pct_Tazi = 100 * mean(nos$cohort == "Tazi"))
write_tbl(nos_clin, "B6_rearr_defined_AML_NOS_clinical.csv")

# ---- NPM1 class label distribution ----
np <- master[master$class == "NPM1-mutant AML", ]
write_tbl(np %>% count(ICC_27, name = "n") %>% arrange(-n), "B6_npm1_class_ICC_labels.csv")
write_tbl(np %>% count(WHO_27, name = "n") %>% arrange(-n), "B6_npm1_class_WHO_labels.csv")
np_low <- np[!grepl("^AML", np$ICC_27), ]
write_tbl(np_low %>% select(ID, cohort, ICC_27, WHO_27, NPM1, FLT3, DNMT3A, TP53, BM_BLASTS, top1, margin), "B6_npm1_class_nonAML_members.csv")
np_sum <- data.frame(n = nrow(np), ICC_AML_NPM1 = sum(np$ICC_27 == "AML NPM1"), ICC_any_AML = sum(grepl("^AML", np$ICC_27)), ICC_MDS_or_MDSAML = sum(grepl("^MDS", np$ICC_27)), ICC_CMML = sum(np$ICC_27 == "CMML"),
                     NPM1_feature_pos = sum(np$NPM1), NPM1_feature_neg = sum(np$NPM1 == 0), blasts_lt20 = sum(np$BM_BLASTS < 20), blasts_median = median(np$BM_BLASTS))
write_tbl(np_sum, "B6_npm1_class_summary.csv")
# the NPM1-negative members of the NPM1 class
np_neg <- np[np$NPM1 == 0, ]
write_tbl(data.frame(feature = FEAT44, label = feature_names[FEAT44], n = sapply(FEAT44, function(f) sum(np_neg[[f]])), pct = sapply(FEAT44, function(f) 100 * mean(np_neg[[f]])), n_group = nrow(np_neg)) %>% arrange(-pct), "B6_npm1_class_NPM1neg_members_features.csv")
# NPM1-mutated patients outside the NPM1 class
np_out <- master[master$NPM1 == 1 & master$class != "NPM1-mutant AML", ]
write_tbl(np_out %>% count(class, ICC_27, name = "n") %>% arrange(-n), "B6_npm1mut_outside_class.csv")

# ---- posterior margin per class (S2) ----
amb <- master %>% group_by(class, .drop = FALSE) %>% summarise(n = n(), top1_median = median(top1), top1_q1 = quantile(top1, .25), top1_q3 = quantile(top1, .75),
   margin_lt0.10_n = sum(margin < 0.10), margin_lt0.10_pct = 100 * mean(margin < 0.10), top1_lt0.5_n = sum(top1 < 0.5), top1_lt0.5_pct = 100 * mean(top1 < 0.5))
amb_all <- data.frame(class = "ALL", n = nrow(master), top1_median = median(master$top1), top1_q1 = quantile(master$top1, .25), top1_q3 = quantile(master$top1, .75),
   margin_lt0.10_n = sum(master$margin < 0.10), margin_lt0.10_pct = 100 * mean(master$margin < 0.10), top1_lt0.5_n = sum(master$top1 < 0.5), top1_lt0.5_pct = 100 * mean(master$top1 < 0.5))
amb <- rbind(as.data.frame(amb), amb_all); write_tbl(amb, "B6_posterior_ambiguity_by_class.csv")
# second-choice class for ambiguous patients (margin < 0.10): which pairs?
second <- CLUSTER_MAP9[apply(fit9$probs, 1, function(r) order(r, decreasing = TRUE)[2])]
pairs <- master %>% mutate(second = second) %>% filter(margin < 0.10) %>% count(class, second, name = "n") %>% arrange(-n)
write_tbl(pairs, "B6_ambiguous_pairs.csv")

# ---- freeze ----
freeze("B6_runx1_bcor_both_pct_RUNX1BCOR_class", rb$pct_both[rb$class == "RUNX1/BCOR high-blast"], n = 475, subset = "RUNX1/BCOR high-blast", script = SCRIPT, note = sprintf("RUNX1-only %.1f%%, BCOR-only %.1f%%; spliceosome-chromatin both %.1f%%", rb$pct_RUNX1_only[rb$class == "RUNX1/BCOR high-blast"], rb$pct_BCOR_only[rb$class == "RUNX1/BCOR high-blast"], rb$pct_both[rb$class == CLASS_LEVELS[3]]))
freeze("B6_rearr_any_rearrangement_feature_n", rd_feat$n[2], n = 870, subset = "rearrangement-defined AML", script = SCRIPT, note = sprintf("%.1f%%; no rearrangement feature %d; no rearrangement and no CEBPA %d", rd_feat$pct[2], rd_feat$n[3], rd_feat$n[12]))
freeze("B6_rearr_ICC_rearrangement_label_n", rd_icc_summary$n[1], n = 870, subset = "rearrangement-defined AML", script = SCRIPT, note = sprintf("ICC AML NOS %d; CEBPAbi %d; MR-Cyto %d; MR-Gen %d", rd_icc_summary$n[2], rd_icc_summary$n[3], rd_icc_summary$n[4], rd_icc_summary$n[5]))
freeze("B6_npm1_ICC_AML_NPM1_n", np_sum$ICC_AML_NPM1, n = 1145, subset = "NPM1-mutant AML", script = SCRIPT, note = sprintf("MDS/MDS-AML labels %d; CMML %d; NPM1 feature negative %d; blasts<20 %d", np_sum$ICC_MDS_or_MDSAML, np_sum$ICC_CMML, np_sum$NPM1_feature_neg, np_sum$blasts_lt20))
freeze("B6_margin_lt0.10_pct_all", amb_all$margin_lt0.10_pct, n = 7180, subset = "all", script = SCRIPT, note = sprintf("range by class %.1f%%-%.1f%%; top1<0.5: %.1f%%", min(amb$margin_lt0.10_pct[amb$class != "ALL"]), max(amb$margin_lt0.10_pct[amb$class != "ALL"]), amb_all$top1_lt0.5_pct))
message("B6 done"); print(top3 %>% select(class, txt), n = 30, width = 250); print(rb); print(ref_rb); print(rd_feat); print(rd_icc_summary); print(rd_icc); print(np_sum); print(np %>% count(ICC_27) %>% arrange(-n)); print(amb)
