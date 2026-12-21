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
# B7 — ICC MDS/AML interface: stratified Cox (strata = ICC MDS/AML subtype), per-subtype log-ranks (Fig 3 panels),
#      PFS within ICC MDS/AML restricted to Bernard patients (resolve the 604 vs 363 discrepancy)
source(file.path(MARCS_ROOT, "pipeline/core_analyses/00_setup.R"))
source(file.path(MARCS_ROOT, "pipeline/core_analyses/B0_labels_B.R"))
suppressPackageStartupMessages({ library(survminer); library(ggplot2) })
SCRIPT <- "B7_mdsaml_interface.R"

ma <- master[grepl("^MDS/AML", master$ICC_27), ]
ma$sub <- factor(sub("^MDS/AML ", "", ma$ICC_27), levels = c("MR-Gen", "MR-Cyto", "TP53", "NOS"))
stopifnot(all(table(ma$sub) == c(299, 127, 122, 102)))
write_tbl(as.data.frame.matrix(table(ma$sub, ma$class)) %>% tibble::rownames_to_column("ICC_MDSAML_subtype"), "B7_mdsaml_subtype_by_class.csv")
write_tbl(as.data.frame.matrix(table(ma$sub, ma$cohort)) %>% tibble::rownames_to_column("ICC_MDSAML_subtype"), "B7_mdsaml_subtype_by_cohort.csv")

# ---- per-subtype log-ranks: (a) all classes present, (b) classes with n>=10 (the Fig 3 / generate_figures rule: min_cluster_n = 10) ----
lr <- do.call(rbind, lapply(levels(ma$sub), function(s) { d <- ma[ma$sub == s, ]
  a <- logrank(d, "class"); a$subtype <- s; a$scope <- "all classes"; a$n_with_OS <- sum(!is.na(d$OS_YEARS))
  b2 <- logrank(d, "class", min_n = 10); b2$subtype <- s; b2$scope <- "classes with n>=10 (Fig 3 rule)"; b2$n_with_OS <- sum(!is.na(d$OS_YEARS)); rbind(a, b2) }))
write_tbl(lr, "B7_mdsaml_per_subtype_logrank.csv")
km <- do.call(rbind, lapply(levels(ma$sub), function(s) { d <- ma[ma$sub == s, ]; k <- km_summary(d, "class"); k$subtype <- s; k }))
write_tbl(km, "B7_mdsaml_per_subtype_km_by_class.csv")

# ---- single stratified Cox: OS ~ class, strata(ICC subtype), + age + cohort ----
ma$class <- droplevels(ma$class); ma$cohort <- droplevels(ma$cohort)
f0 <- coxph(Surv(OS_YEARS, OS_STATUS) ~ AGE + cohort + strata(sub), data = ma, ties = "efron")
f1 <- coxph(Surv(OS_YEARS, OS_STATUS) ~ class + AGE + cohort + strata(sub), data = ma, ties = "efron")
f0u <- coxph(Surv(OS_YEARS, OS_STATUS) ~ strata(sub), data = ma, ties = "efron")
f1u <- coxph(Surv(OS_YEARS, OS_STATUS) ~ class + strata(sub), data = ma, ties = "efron")
f1t <- coxph(Surv(OS_YEARS, OS_STATUS) ~ class + AGE + cohort + TG + strata(sub), data = ma, ties = "efron")
f0t <- coxph(Surv(OS_YEARS, OS_STATUS) ~ AGE + cohort + TG + strata(sub), data = ma, ties = "efron")
lrt <- function(a, b2) { l0 <- if (length(coef(a)) == 0) b2$loglik[1] else a$loglik[2]; chi <- 2 * (b2$loglik[2] - l0); df <- length(coef(b2)) - length(coef(a)); data.frame(chisq = chi, df = df, p = pchisq(chi, df, lower.tail = FALSE)) }
strat <- rbind(cbind(model = "class | strata(subtype) (unadjusted)", n = f1u$n, events = f1u$nevent, lrt(f0u, f1u), c_index = concordance(f1u)$concordance),
               cbind(model = "class + age + cohort | strata(subtype)", n = f1$n, events = f1$nevent, lrt(f0, f1), c_index = concordance(f1)$concordance),
               cbind(model = "class + age + cohort + TG | strata(subtype)", n = f1t$n, events = f1t$nevent, lrt(f0t, f1t), c_index = concordance(f1t)$concordance))
write_tbl(strat, "B7_mdsaml_stratified_cox_LRT.csv")
s1 <- summary(f1); hr <- data.frame(term = rownames(s1$conf.int), HR = s1$conf.int[, 1], lo = s1$conf.int[, 3], hi = s1$conf.int[, 4], p = s1$coefficients[, 5], ref = levels(ma$class)[1], n = f1$n, events = f1$nevent)
write_tbl(hr, "B7_mdsaml_stratified_cox_HR.csv")
write_tbl(ph_check(f1, "MDS/AML: class + AGE + cohort | strata(sub)"), "B7_mdsaml_stratified_cox_ph.csv")
# identification: class x subtype cells (collinearity note)
cells <- as.data.frame.matrix(table(ma$class, ma$sub)); write_tbl(cells %>% tibble::rownames_to_column("class"), "B7_mdsaml_class_x_subtype_cells.csv")
# contribution of each stratum to the class LRT: fit class within MR-Gen + MR-Cyto only vs TP53 + NOS only
mg <- ma[ma$sub %in% c("MR-Gen", "MR-Cyto"), ]; mg$class <- droplevels(mg$class); mg$cohort <- droplevels(mg$cohort)
g0 <- coxph(Surv(OS_YEARS, OS_STATUS) ~ AGE + cohort + strata(sub), data = mg, ties = "efron"); g1 <- coxph(Surv(OS_YEARS, OS_STATUS) ~ class + AGE + cohort + strata(sub), data = mg, ties = "efron")
tn <- ma[ma$sub %in% c("TP53", "NOS"), ]; tn$class <- droplevels(tn$class); tn$cohort <- droplevels(tn$cohort)
t0 <- coxph(Surv(OS_YEARS, OS_STATUS) ~ AGE + cohort + strata(sub), data = tn, ties = "efron"); t1 <- coxph(Surv(OS_YEARS, OS_STATUS) ~ class + AGE + cohort + strata(sub), data = tn, ties = "efron")
part <- rbind(cbind(strata = "MR-Gen + MR-Cyto", n = g1$n, events = g1$nevent, lrt(g0, g1)), cbind(strata = "TP53 + NOS", n = t1$n, events = t1$nevent, lrt(t0, t1)))
write_tbl(part, "B7_mdsaml_stratified_cox_by_strata_pair.csv")
# also: the non-stratified alternative (class + subtype as covariate) for comparison
f2 <- coxph(Surv(OS_YEARS, OS_STATUS) ~ class + sub + AGE + cohort, data = ma, ties = "efron"); f2b <- coxph(Surv(OS_YEARS, OS_STATUS) ~ sub + AGE + cohort, data = ma, ties = "efron")
f2c <- coxph(Surv(OS_YEARS, OS_STATUS) ~ class + AGE + cohort, data = ma, ties = "efron")
alt <- rbind(cbind(comparison = "subtype+age+cohort -> + class", n = f2$n, events = f2$nevent, lrt(f2b, f2)), cbind(comparison = "class+age+cohort -> + subtype", n = f2$n, events = f2$nevent, lrt(f2c, f2)))
write_tbl(alt, "B7_mdsaml_covariate_model_LRT.csv")

# ---- PFS within ICC MDS/AML: Bernard only ----
mb <- ma[ma$cohort == "Bernard", ]
stopifnot(all(!is.na(mb$PFS_YEARS)))
pfs_n <- mb %>% count(sub, name = "n_Bernard_with_PFS")
# the old Supp Fig 13/15 panels used the ICC *matrix* labels (binarized_corrected_data.csv ICC) — reconstruct those n
bz <- read.csv(file.path(MARCS_ROOT, "data/source/binarized_corrected_data.csv"), check.names = FALSE, stringsAsFactors = FALSE)
master$ICC_matrix_fig <- bz$ICC[match(master$ID, bz$ID)]
old <- master[grepl("^MDS/AML", master$ICC_matrix_fig) & !is.na(master$PFS_YEARS), ]
old_n <- old %>% count(ICC_matrix_fig, name = "n_Bernard_with_PFS_matrixICC")
# the old figure also dropped classes with n<10 per panel (make_mdsaml_grid rule)
old_n10 <- do.call(rbind, lapply(unique(old$ICC_matrix_fig), function(l) { d <- old[old$ICC_matrix_fig == l, ]; keep <- names(which(table(d$class) >= 10)); data.frame(ICC_matrix_fig = l, n_after_min10 = sum(d$class %in% keep)) }))
pfs_recon <- data.frame(subtype = c("MR-Gen", "MR-Cyto", "TP53", "NOS"),
                        n_ICC27_all = as.integer(table(ma$sub)), n_ICC27_Bernard_PFS = pfs_n$n_Bernard_with_PFS[match(c("MR-Gen", "MR-Cyto", "TP53", "NOS"), pfs_n$sub)],
                        n_matrixICC_Bernard_PFS = old_n$n_Bernard_with_PFS_matrixICC[match(paste0("MDS/AML ", c("MR-Gen", "MR-Cyto", "TP53", "NOS")), old_n$ICC_matrix_fig)],
                        n_matrixICC_Bernard_PFS_classes_ge10 = old_n10$n_after_min10[match(paste0("MDS/AML ", c("MR-Gen", "MR-Cyto", "TP53", "NOS")), old_n10$ICC_matrix_fig)],
                        n_SuppFig15_panel_as_drafted = c(287, 110, 117, 90))
write_tbl(pfs_recon, "B7_mdsaml_pfs_n_reconciliation.csv")
# PFS log-ranks (ICC_27 labels, Bernard only) per subtype, all classes and n>=10
lrp <- do.call(rbind, lapply(levels(mb$sub), function(s) { d <- mb[mb$sub == s, ]
  a <- logrank(d, "class", time = "PFS_YEARS", status = "PFS_STATUS"); a$subtype <- s; a$scope <- "all classes"
  b2 <- logrank(d, "class", time = "PFS_YEARS", status = "PFS_STATUS", min_n = 10); b2$subtype <- s; b2$scope <- "classes with n>=10"; rbind(a, b2) }))
write_tbl(lrp, "B7_mdsaml_pfs_per_subtype_logrank_Bernard_ICC27.csv")
# PFS log-ranks with the matrix ICC labels (to reproduce the old panels' n and P)
lrp_old <- do.call(rbind, lapply(unique(old$ICC_matrix_fig), function(l) { d <- old[old$ICC_matrix_fig == l, ]
  b2 <- logrank(d, "class", time = "PFS_YEARS", status = "PFS_STATUS", min_n = 10); b2$label_matrix = l; b2 }))
write_tbl(lrp_old, "B7_mdsaml_pfs_per_subtype_logrank_Bernard_matrixICC.csv")
# stratified Cox for PFS (Bernard, ICC_27)
mb$class <- droplevels(mb$class)
p0 <- coxph(Surv(PFS_YEARS, PFS_STATUS) ~ AGE + strata(sub), data = mb, ties = "efron"); p1 <- coxph(Surv(PFS_YEARS, PFS_STATUS) ~ class + AGE + strata(sub), data = mb, ties = "efron")
pfs_strat <- cbind(model = "PFS: class + age | strata(subtype), Bernard ICC MDS/AML", n = p1$n, events = p1$nevent, lrt(p0, p1))
write_tbl(pfs_strat, "B7_mdsaml_pfs_stratified_cox.csv")
# OS in the same Bernard MDS/AML set for comparability
o0 <- coxph(Surv(OS_YEARS, OS_STATUS) ~ AGE + strata(sub), data = mb, ties = "efron"); o1 <- coxph(Surv(OS_YEARS, OS_STATUS) ~ class + AGE + strata(sub), data = mb, ties = "efron")
write_tbl(cbind(model = "OS: class + age | strata(subtype), Bernard ICC MDS/AML", n = o1$n, events = o1$nevent, lrt(o0, o1)), "B7_mdsaml_os_stratified_cox_Bernard.csv")

# ---- figure: KM per subtype (classes n>=10), OS ----
pl <- lapply(levels(ma$sub), function(s) { d <- ma[ma$sub == s, ]; keep <- names(which(table(d$class) >= 10)); dd <- d[d$class %in% keep, ]; dd$class <- droplevels(dd$class)
  fit <- survfit(Surv(OS_YEARS, OS_STATUS) ~ class, data = dd); p_all <- logrank(d, "class")$p; p_k <- logrank(dd, "class")$p
  ggsurvplot(fit, data = dd, risk.table = TRUE, pval = sprintf("P = %s (shown); P = %s (all)", fmt_p(p_k), fmt_p(p_all)), pval.size = 3, xlim = c(0, 5), break.time.by = 1, palette = unname(CLASS_PALETTE[levels(dd$class)]),
             legend.labs = unname(CLASS_SHORT[levels(dd$class)]), legend.title = "", title = sprintf("ICC MDS/AML %s (n = %d; %d shown)", s, nrow(d), nrow(dd)), xlab = "Years", ggtheme = theme_classic(base_size = 9), risk.table.height = 0.35, risk.table.fontsize = 2.6) })
png(file.path(PATHS$figures, "B7_KM_mdsaml_by_subtype.png"), width = 14, height = 9, units = "in", res = 300); print(arrange_ggsurvplots(pl, ncol = 2, nrow = 2, print = FALSE)); dev.off()
pdf(file.path(PATHS$figures, "B7_KM_mdsaml_by_subtype.pdf"), width = 14, height = 9); print(arrange_ggsurvplots(pl, ncol = 2, nrow = 2, print = FALSE)); dev.off()

freeze("B7_mdsaml_stratified_cox_class_LRT_p", strat$p[2], n = strat$n[2], events = strat$events[2], subset = "ICC MDS/AML (n=650), strata = subtype, + age + cohort", script = SCRIPT, note = sprintf("chisq=%.2f df=%d; unadjusted chisq=%.2f P=%.3g; +TG chisq=%.2f P=%.3g (n=%d)", strat$chisq[2], strat$df[2], strat$chisq[1], strat$p[1], strat$chisq[3], strat$p[3], strat$n[3]))
for (i in seq_len(nrow(lr))) if (lr$scope[i] != "all classes") freeze(paste0("B7_logrank_OS_", lr$subtype[i], "_ge10"), lr$p[i], n = lr$n[i], events = lr$events[i], subset = paste0("ICC MDS/AML ", lr$subtype[i], ", classes n>=10"), script = SCRIPT, note = sprintf("all-classes P=%.3g (n=%d)", lr$p[i - 1], lr$n[i - 1]))
freeze("B7_pfs_Bernard_mdsaml_n", nrow(mb), subset = "ICC MDS/AML (ICC_27) in Bernard", script = SCRIPT, note = paste(pfs_recon$subtype, pfs_recon$n_ICC27_Bernard_PFS, collapse = ", "))
freeze("B7_pfs_matrixICC_Bernard_mdsaml_n", nrow(old), subset = "ICC MDS/AML (matrix labels) in Bernard", script = SCRIPT, note = paste(old_n$ICC_matrix_fig, old_n$n_Bernard_with_PFS_matrixICC, collapse = ", "))
freeze("B7_pfs_stratified_cox_class_LRT_p", pfs_strat$p, n = pfs_strat$n, events = pfs_strat$events, subset = "Bernard ICC MDS/AML, strata = subtype, + age", script = SCRIPT, note = sprintf("chisq=%.2f df=%d", pfs_strat$chisq, pfs_strat$df))
message("B7 done"); print(lr); print(strat); print(hr); print(part); print(alt); print(pfs_recon); print(lrp); print(lrp_old); print(pfs_strat); print(cells)
