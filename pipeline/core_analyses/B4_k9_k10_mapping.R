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
# B4 — k=9 vs k=10: confusion matrix, Jaccard mapping, the class that splits, ARI/AMI; compare with 27 Oct A_k9_vs_k10_crosstab.csv
source(file.path(MARCS_ROOT, "pipeline/core_analyses/00_setup.R"))
source(file.path(MARCS_ROOT, "pipeline/core_analyses/B0_labels_B.R"))
suppressPackageStartupMessages({ library(aricode) })
SCRIPT <- "B4_k9_k10_mapping.R"

k10 <- readRDS(file.path(MARCS_ROOT, "data/source/marcs_k10.rds"))
stopifnot(identical(names(k10$clustermembership), names(fit9$clustermembership)), identical(names(k10$clustermembership), master$ID))
stopifnot(isTRUE(all.equal(as.matrix(fit9$data), as.matrix(k10$data))))
inmat <- read.csv(file.path(MARCS_ROOT, "data/source/undivided_binary_only_matrix_8k_filtered_DiagCorrected.csv"), check.names = FALSE)
stopifnot(identical(inmat$ID, master$ID))
stopifnot(all(table(k10$clustermembership) == c(703, 516, 546, 983, 549, 1117, 809, 249, 296, 1412)))
master$k10 <- as.integer(k10$clustermembership)
master$k9 <- as.integer(master$ClusterNum)

conf <- table(k9_class = master$class, k10 = master$k10)
write_tbl(as.data.frame.matrix(conf) %>% tibble::rownames_to_column("k9_class"), "B4_confusion_k9_x_k10.csv")

# Jaccard between every k9 class and k10 cluster
jac <- sapply(1:10, function(j) sapply(CLASS_LEVELS, function(cl) { a <- master$class == cl; bb <- master$k10 == j; sum(a & bb) / sum(a | bb) }))
colnames(jac) <- paste0("k10_", 1:10)
write_tbl(as.data.frame(jac) %>% tibble::rownames_to_column("k9_class"), "B4_jaccard_k9_x_k10.csv")
map <- data.frame(k10 = 1:10, n_k10 = as.integer(table(master$k10)), mapped_k9_class = CLASS_LEVELS[apply(jac, 2, which.max)], jaccard = apply(jac, 2, max),
                  n_overlap = sapply(1:10, function(j) max(conf[, j])), pct_of_k10_in_mapped = sapply(1:10, function(j) 100 * max(conf[, j]) / sum(conf[, j])),
                  pct_of_k9_class_captured = sapply(1:10, function(j) 100 * max(conf[, j]) / sum(master$class == CLASS_LEVELS[which.max(conf[, j])])))
write_tbl(map, "B4_k10_to_k9_mapping.csv")
# which k9 class receives two k10 clusters
dup <- names(which(table(map$mapped_k9_class) > 1))
# per k9 class: how its members distribute over k10 (row %)
rowpct <- 100 * prop.table(conf, 1)
write_tbl(as.data.frame.matrix(round(rowpct, 1)) %>% tibble::rownames_to_column("k9_class"), "B4_confusion_rowpct.csv")
# Stability per k9 class: fraction of members in the single best-matching k10 cluster
stab <- data.frame(k9_class = CLASS_LEVELS, n = as.integer(table(master$class)), max_k10_share_pct = apply(rowpct, 1, max),
                   best_k10 = apply(conf, 1, which.max), n_k10_clusters_with_ge10pct = apply(rowpct, 1, function(r) sum(r >= 10)))
write_tbl(stab, "B4_k9_class_stability.csv")

# ARI / AMI / NMI
ari <- ARI(master$k9, master$k10); ami <- AMI(master$k9, master$k10); nmi <- NMI(master$k9, master$k10)
# ARI/AMI after merging the two k10 subclusters of the split class (how much of the disagreement is the split?)
k10m <- master$k10
if (length(dup) == 1) { js <- map$k10[map$mapped_k9_class == dup]; k10m[k10m %in% js] <- js[1] }
ari_m <- ARI(master$k9, k10m); ami_m <- AMI(master$k9, k10m)
write_tbl(data.frame(ARI = ari, AMI = ami, NMI = nmi, ARI_after_merging_split = ari_m, AMI_after_merging_split = ami_m, n = 7180, pct_patients_in_mapped_k9_class = 100 * sum(sapply(seq_len(nrow(master)), function(i) map$mapped_k9_class[master$k10[i]] == as.character(master$class[i]))) / nrow(master)), "B4_ari_ami.csv")

# The split class: sizes and feature profiles of its two k10 subgroups + survival
# feature profile of every k10 cluster (pct of cluster) + clinical
prof10 <- do.call(rbind, lapply(1:10, function(j) { d <- master[master$k10 == j, ]
  data.frame(k10 = j, n = nrow(d), mapped_k9 = map$mapped_k9_class[j], t(sapply(FEAT44, function(f) 100 * mean(as.integer(d[[f]]), na.rm = TRUE))),
             age_median = median(d$AGE, na.rm = TRUE), blasts_median = median(d$BM_BLASTS), n_drivers_median = median(d$n_drivers), pct_AML = 100 * mean(d$is_AML_flag),
             pct_Tazi = 100 * mean(d$cohort == "Tazi"), pct_Bernard = 100 * mean(d$cohort == "Bernard"), pct_Kewan = 100 * mean(d$cohort == "Kewan"), check.names = FALSE) }))
write_tbl(prof10, "B4_k10_cluster_profiles.csv")
# top-5 enriched features per k10 cluster vs rest
top5 <- do.call(rbind, lapply(1:10, function(j) { inn <- master$k10 == j
  fr <- sapply(FEAT44, function(f) { v <- as.integer(master[[f]]); v[is.na(v)] <- 0L; c(mean(v[inn]), mean(v[!inn])) })
  o <- order(-(fr[1, ] - fr[2, ]))[1:5]
  data.frame(k10 = j, n = sum(inn), mapped_k9 = map$mapped_k9_class[j], top5 = paste(sprintf("%s %.0f%% vs %.0f%%", feature_names[FEAT44[o]], 100 * fr[1, o], 100 * fr[2, o]), collapse = "; ")) }))
write_tbl(top5, "B4_k10_cluster_top5_features.csv")
# class sizes of the 27 Oct BIC_AIC k9 solution vs the published solution (must match if same fit)
ref0 <- read.csv(file.path(PATHS$rev27, "A_k9_vs_k10_crosstab.csv"), check.names = FALSE)
write_tbl(data.frame(solution = c("27 Oct BIC_AIC k9 (A_k9_vs_k10_crosstab rows)", "published marcs_9k.rds"), sizes_sorted = c(paste(sort(rowSums(ref0[, -1])), collapse = "/"), paste(sort(as.integer(table(master$class))), collapse = "/"))), "B4_27oct_vs_published_k9_sizes.csv")

split_out <- NULL
for (dup1 in dup) {
  js <- map$k10[map$mapped_k9_class == dup1]
  sub <- master[master$class == dup1, ]
  sub$sg <- factor(ifelse(sub$k10 == js[1], paste0("k10_", js[1]), ifelse(sub$k10 == js[2], paste0("k10_", js[2]), "other k10")))
  tag <- gsub("[^A-Za-z0-9]", "_", dup1)
  prof <- do.call(rbind, lapply(FEAT44, function(f) { v <- as.integer(sub[[f]]); v[is.na(v)] <- 0L
    a <- v[sub$sg == paste0("k10_", js[1])]; bb <- v[sub$sg == paste0("k10_", js[2])]
    data.frame(feature = f, label = feature_names[[f]], n_sub1 = sum(a), pct_sub1 = 100 * mean(a), n_sub2 = sum(bb), pct_sub2 = 100 * mean(bb), diff_pct = 100 * (mean(a) - mean(bb)),
               fisher_p = if (sum(a) + sum(bb) > 0) fisher.test(table(factor(c(a, bb), levels = 0:1), c(rep(1, length(a)), rep(2, length(bb)))))$p.value else NA) }))
  prof$holm_p <- holm_na(prof$fisher_p); prof <- prof[order(-abs(prof$diff_pct)), ]; prof$class <- dup1; prof$sub1 <- paste0("k10_", js[1]); prof$sub2 <- paste0("k10_", js[2])
  write_tbl(prof, paste0("B4_split_", tag, "_feature_profiles.csv"))
  clin <- sub %>% group_by(sg) %>% summarise(n = n(), age_median = median(AGE, na.rm = TRUE), blasts_median = median(BM_BLASTS, na.rm = TRUE), hb_median = median(as.numeric(HB), na.rm = TRUE), plt_median = median(as.numeric(PLT), na.rm = TRUE), wbc_median = median(as.numeric(WBC), na.rm = TRUE),
                                             n_drivers_median = median(n_drivers), pct_AML = 100 * mean(is_AML_flag), pct_Tazi = 100 * mean(cohort == "Tazi"), pct_Bernard = 100 * mean(cohort == "Bernard"), pct_Kewan = 100 * mean(cohort == "Kewan"), events = sum(OS_STATUS))
  write_tbl(clin, paste0("B4_split_", tag, "_clinical.csv"))
  sub2 <- sub[sub$sg != "other k10", ]; sub2$sg <- droplevels(sub2$sg)
  km <- km_summary(sub2, "sg"); lr <- logrank(sub2, "sg"); km$logrank_p <- lr$p
  f <- coxph(Surv(OS_YEARS, OS_STATUS) ~ sg + AGE + cohort, data = sub2, ties = "efron"); s <- summary(f)
  km$HR_sub2_vs_sub1_adj_age_cohort <- s$conf.int[1, 1]; km$HR_lo <- s$conf.int[1, 3]; km$HR_hi <- s$conf.int[1, 4]; km$HR_p <- s$coefficients[1, 5]; km$class <- dup1
  write_tbl(km, paste0("B4_split_", tag, "_survival.csv"))
  split_out[[dup1]] <- list(dup = dup1, js = js, sizes = table(sub$sg), prof = prof, km = km, clin = clin)
}
if (FALSE) {
  js <- map$k10[map$mapped_k9_class == dup]
  sub <- master[master$class == dup, ]
  sub$sg <- factor(ifelse(sub$k10 == js[1], paste0("k10_", js[1]), ifelse(sub$k10 == js[2], paste0("k10_", js[2]), "other k10")))
  prof <- do.call(rbind, lapply(FEAT44, function(f) { v <- as.integer(sub[[f]]); v[is.na(v)] <- 0L
    a <- v[sub$sg == paste0("k10_", js[1])]; bb <- v[sub$sg == paste0("k10_", js[2])]
    data.frame(feature = f, label = feature_names[[f]], n_sub1 = sum(a), pct_sub1 = 100 * mean(a), n_sub2 = sum(bb), pct_sub2 = 100 * mean(bb), diff_pct = 100 * (mean(a) - mean(bb)),
               fisher_p = if (sum(a) + sum(bb) > 0) fisher.test(table(factor(c(a, bb), levels = 0:1), c(rep(1, length(a)), rep(2, length(bb)))))$p.value else NA) }))
  prof$holm_p <- holm_na(prof$fisher_p)
  prof <- prof[order(-abs(prof$diff_pct)), ]
  write_tbl(prof, "B4_split_class_feature_profiles.csv")
  clin <- sub %>% group_by(sg) %>% summarise(n = n(), age_median = median(AGE, na.rm = TRUE), blasts_median = median(BM_BLASTS, na.rm = TRUE), hb_median = median(as.numeric(HB), na.rm = TRUE), plt_median = median(as.numeric(PLT), na.rm = TRUE), wbc_median = median(as.numeric(WBC), na.rm = TRUE),
                                             n_drivers_median = median(n_drivers), pct_AML = 100 * mean(is_AML_flag), pct_Tazi = 100 * mean(cohort == "Tazi"), pct_Bernard = 100 * mean(cohort == "Bernard"), pct_Kewan = 100 * mean(cohort == "Kewan"), events = sum(OS_STATUS))
  write_tbl(clin, "B4_split_class_clinical.csv")
  write_tbl(as.data.frame.matrix(table(sub$sg, sub$ICC_27)) %>% tibble::rownames_to_column("subgroup"), "B4_split_class_ICC.csv")
  sub2 <- sub[sub$sg != "other k10", ]; sub2$sg <- droplevels(sub2$sg)
  km <- km_summary(sub2, "sg"); lr <- logrank(sub2, "sg"); km$logrank_p <- lr$p
  f <- coxph(Surv(OS_YEARS, OS_STATUS) ~ sg + AGE + cohort, data = sub2, ties = "efron"); s <- summary(f)
  km$HR_sub2_vs_sub1_adj_age_cohort <- s$conf.int[1, 1]; km$HR_lo <- s$conf.int[1, 3]; km$HR_hi <- s$conf.int[1, 4]; km$HR_p <- s$coefficients[1, 5]
  write_tbl(km, "B4_split_class_survival.csv")
  split_out <- list(dup = dup, js = js, sizes = table(sub$sg), prof = prof, km = km)
}
# k10 clusters mapping to the other classes: also check whether any k10 cluster is a NEW mixture (<60% from one k9 class)
mix <- map[map$pct_of_k10_in_mapped < 60, ]
write_tbl(mix, "B4_k10_mixed_clusters.csv")

# Compare with 27 Oct A_k9_vs_k10_crosstab.csv (from an independent BIC_AIC run; numeric labels differ)
ref <- read.csv(file.path(PATHS$rev27, "A_k9_vs_k10_crosstab.csv"), check.names = FALSE)
ref_split <- apply(as.matrix(ref[, -1]), 1, function(r) sum(r / sum(r) > 0.1))
cmp <- data.frame(source = c("27 Oct A_k9_vs_k10_crosstab.csv (BIC_AIC run)", "run_mar26 marcs_k10.rds vs marcs_9k.rds (this analysis)"),
                  n_k9_rows_split_gt10pct = c(sum(ref_split >= 2), sum(stab$n_k10_clusters_with_ge10pct >= 2)),
                  k9_row_sizes = c(paste(rowSums(ref[, -1]), collapse = "/"), paste(as.integer(table(master$class)), collapse = "/")),
                  k10_col_sizes = c(paste(colSums(ref[, -1]), collapse = "/"), paste(as.integer(table(master$k10)), collapse = "/")))
write_tbl(cmp, "B4_compare_with_27oct.csv")

freeze("B4_ARI_k9_k10", ari, n = 7180, subset = "all", script = SCRIPT, note = sprintf("AMI %.4f NMI %.4f; after merging the split: ARI %.4f AMI %.4f", ami, nmi, ari_m, ami_m))
freeze("B4_classes_mapped_by_two_k10_clusters", paste(dup, collapse = "; "), n = 7180, subset = "all", script = SCRIPT,
       note = paste(sapply(split_out, function(o) sprintf("%s: k10 %s sizes %s", o$dup, paste(o$js, collapse = "+"), paste(names(o$sizes), o$sizes, collapse = ", "))), collapse = " | "))
freeze("B4_k9_classes_without_own_k10_cluster", paste(setdiff(CLASS_LEVELS, map$mapped_k9_class), collapse = "; "), n = 7180, subset = "all", script = SCRIPT)
message("B4 done"); print(conf); print(map); print(stab); cat(sprintf("ARI %.4f AMI %.4f NMI %.4f; merged: ARI %.4f AMI %.4f\n", ari, ami, nmi, ari_m, ami_m))
for (o in split_out) { print(o$sizes); print(head(o$prof[, 1:8], 12)); print(o$km[, c("group","n","events","median","logrank_p","HR_sub2_vs_sub1_adj_age_cohort","HR_p")]); print(as.data.frame(o$clin)) }
print(top5)
print(cmp)
