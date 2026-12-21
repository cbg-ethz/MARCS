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
# D12_item14_classifiers.R — comparison with existing genomic classifiers
#  (i) Tazi et al. molecular class: searched for in every Tazi-bearing input (see table D12_item14_tazi_class_search.csv) — not in the release
#  (ii) IWG-PM taxonomy (Bernard et al. 2024; Bernard_IWG-PM_MDS.csv MOLECULAR_GROUP, 2,279 of 2,281): cross-tab, ARI/AMI, c alone / + age, each added to the other
#  (iii) boundary-spanning classes (TP53-complex, RUNX1/BCOR, oligomutated): feature frequencies by cohort and by MDS-side (<20%) vs AML-side (>=20%) blasts
source(file.path(MARCS_ROOT, "pipeline/class_analyses/C0v3_setup_labels.R")); source(file.path(MARCS_ROOT, "pipeline/class_analyses/D_helpers.R")); source(file.path(MARCS_ROOT, "pipeline/class_analyses/D_addedvalue.R"))
S <- "D12_item14_classifiers.R"; m <- av_prep(master)
files <- c(master_table = PATHS$master_csv, Tazi_NCRIUK_AML = file.path(MARCS_ROOT, "data/source/Tazi_NCRIUK_AML.csv"), binarized_corrected_data = file.path(MARCS_ROOT, "data/source/binarized_corrected_data.csv"),
           matrix_8k = file.path(MARCS_ROOT, "data/source/undivided_binary_only_matrix_8k_filtered_DiagCorrected.csv"), raw_values = PATHS$raw_values, patients_3scores = PATHS$three_scores)
srch <- bind_rows(lapply(names(files), function(f) { h <- names(read.csv(files[[f]], nrows = 1, check.names = FALSE)); hit <- grep("class|group|cluster|subtype|molec|taxon|genomic|tazi", h, ignore.case = TRUE, value = TRUE)
  data.frame(file = basename(files[[f]]), n_columns = length(h), matching_columns = paste(hit, collapse = "; ")) }))
write_tbl(srch, "D12_item14_tazi_class_search.csv")
# (ii)
b <- m[isB & !is.na(m$iwg_molgroup), ]; b$tax <- factor(b$iwg_molgroup)
ct <- as.data.frame.matrix(table(b$tax, b$class_short)); ct$Total <- rowSums(ct); ct <- cbind(IWGPM_group = rownames(ct), ct); ct <- rbind(ct, c(IWGPM_group = "Total", colSums(ct[, -1])))
write_tbl(ct, "D12_item14_class_x_IWGPM_taxonomy.csv")
modal <- b %>% count(tax, class) %>% group_by(tax) %>% mutate(share = n / sum(n)) %>% slice_max(n, n = 1, with_ties = FALSE) %>% ungroup()
f_t <- coxph(Surv(OS_YEARS, OS_STATUS) ~ tax, b); f_c <- coxph(Surv(OS_YEARS, OS_STATUS) ~ class, b); f_tc <- coxph(Surv(OS_YEARS, OS_STATUS) ~ tax + class, b)
f_ta <- coxph(Surv(OS_YEARS, OS_STATUS) ~ tax + AGE, b); f_ca <- coxph(Surv(OS_YEARS, OS_STATUS) ~ class + AGE, b); f_tca <- coxph(Surv(OS_YEARS, OS_STATUS) ~ tax + class + AGE, b)
cc <- function(f) concordance(f)$concordance; df <- function(a, b) sum(!is.na(coef(a))) - sum(!is.na(coef(b)))
tx <- data.frame(n = nrow(b), deaths = sum(b$OS_STATUS), groups = nlevels(b$tax), ARI = aricode::ARI(b$tax, b$class), AMI = aricode::AMI(b$tax, b$class),
  reclassified_vs_modal = sum(b$class != modal$class[match(b$tax, modal$tax)]),
  c_taxonomy = cc(f_t), c_class = cc(f_c), c_both = cc(f_tc), c_taxonomy_age = cc(f_ta), c_class_age = cc(f_ca), c_both_age = cc(f_tca),
  LRT_class_over_taxonomy = 2 * (f_tc$loglik[2] - f_t$loglik[2]), df_class = df(f_tc, f_t), LRT_taxonomy_over_class = 2 * (f_tc$loglik[2] - f_c$loglik[2]), df_tax = df(f_tc, f_c),
  LRT_class_over_taxonomy_age = 2 * (f_tca$loglik[2] - f_ta$loglik[2]), LRT_taxonomy_over_class_age = 2 * (f_tca$loglik[2] - f_ca$loglik[2]))
tx$p_class_over_tax <- pchisq(tx$LRT_class_over_taxonomy, tx$df_class, lower.tail = FALSE); tx$p_tax_over_class <- pchisq(tx$LRT_taxonomy_over_class, tx$df_tax, lower.tail = FALSE)
tx$p_class_over_tax_age <- pchisq(tx$LRT_class_over_taxonomy_age, tx$df_class, lower.tail = FALSE); tx$p_tax_over_class_age <- pchisq(tx$LRT_taxonomy_over_class_age, tx$df_tax, lower.tail = FALSE)
write_tbl(tx, "D12_item14_IWGPM_taxonomy_concordance.csv")
# same comparisons for AML transformation (cause-specific)
g_t <- coxph(Surv(cr_time, cr_status == 1) ~ tax + AGE, b); g_c <- coxph(Surv(cr_time, cr_status == 1) ~ class + AGE, b); g_tc <- coxph(Surv(cr_time, cr_status == 1) ~ tax + class + AGE, b)
tx2 <- data.frame(endpoint = "cause-specific AML transformation (+ age)", n = nrow(b), AML = sum(b$cr_status == 1), c_taxonomy_age = cc(g_t), c_class_age = cc(g_c), c_both_age = cc(g_tc),
  LRT_class_over_taxonomy = 2 * (g_tc$loglik[2] - g_t$loglik[2]), df_class = df(g_tc, g_t), LRT_taxonomy_over_class = 2 * (g_tc$loglik[2] - g_c$loglik[2]), df_tax = df(g_tc, g_c))
tx2$p_class_over_tax <- pchisq(tx2$LRT_class_over_taxonomy, tx2$df_class, lower.tail = FALSE); tx2$p_tax_over_class <- pchisq(tx2$LRT_taxonomy_over_class, tx2$df_tax, lower.tail = FALSE)
write_tbl(tx2, "D12_item14_IWGPM_taxonomy_transformation.csv")
# (iii)
F <- c(GENES32, CYTO12); fn <- unname(c(setNames(GENES32, GENES32), feature_names[CYTO12])[F])
fe <- bind_rows(lapply(c("TP53-complex", "RUNX1/BCOR high-blast", "oligomutated MDS/AML"), function(cl) { z <- m[m$class == cl, ]; z$side <- ifelse(z$BM_BLASTS >= 20, "AML-side (>=20%)", "MDS-side (<20%)")
  bind_rows(lapply(split(z, list(z$cohort, z$side), drop = TRUE), function(y) data.frame(class = CLASS_SHORT[[cl]], cohort = as.character(y$cohort[1]), side = y$side[1], n = nrow(y), feature = fn,
    pct = sapply(F, function(v) 100 * mean(y[[v]] > 0)), median_drivers = median(y$n_drivers)))) }))
fw <- tidyr::pivot_wider(fe, id_cols = c(class, feature), names_from = c(cohort, side), values_from = pct, names_sep = " | ")
keepf <- fe %>% group_by(class, feature) %>% summarise(mx = max(pct), .groups = "drop") %>% filter(mx >= 10)
fw <- semi_join(fw, keepf, by = c("class", "feature")); write_tbl(fw, "D12_item14_boundary_classes_features_by_cohort_side.csv")
write_tbl(fe %>% distinct(class, cohort, side, n, median_drivers), "D12_item14_boundary_classes_n_by_cohort_side.csv")
print(srch); print(tx, digits = 3); print(tx2, digits = 3); print(as.data.frame(fw), digits = 3)
