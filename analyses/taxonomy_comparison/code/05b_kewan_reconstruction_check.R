#!/usr/bin/env Rscript
# 05b_kewan_reconstruction_check.R — does the reconstruction reproduce Kewan et al.? Uses all classified patients of the
# public release (mds_final.csv), OS handled as in process_mds.R (OS > 150 months set to missing; > 120 censored at 120).
# Compares (i) median OS of the five risk groups with the published values (Group-1 93, Group-2 62, Group-3 33,
# Group-4 17, Group-5 9 months), (ii) feature prevalence per cluster with Supplementary Table 7 signatures,
# (iii) agreement between the cluster-derived group and the authors' separate risk-group random forest.
ROOT <- Sys.getenv("TAXCOMP_ROOT", "."); setwd(ROOT)
suppressPackageStartupMessages(library(survival))
dir.create("results/kewan", recursive = TRUE, showWarnings = FALSE)
k <- read.csv("data/kewan_all3971_clusters.csv", stringsAsFactors = FALSE, check.names = FALSE)
k$os <- k$os_months_src; k$ev <- k$event_src; k$os[k$os > 150] <- NA; k$ev[!is.na(k$os) & k$os > 120] <- 0; k$os[!is.na(k$os) & k$os > 120] <- 120
pub <- c("Group-1" = 93, "Group-2" = 62, "Group-3" = 33, "Group-4" = 17, "Group-5" = 9)
med <- do.call(rbind, lapply(split(k, k$Group), function(z) { z <- z[!is.na(z$os) & !is.na(z$ev), ]; f <- survfit(Surv(os, ev) ~ 1, z)
  data.frame(group = z$Group[1], n = nrow(z), deaths = sum(z$ev), median_OS_months = unname(summary(f)$table["median"]),
             lcl = unname(summary(f)$table["0.95LCL"]), ucl = unname(summary(f)$table["0.95UCL"]), published_median_months = pub[z$Group[1]]) }))
write.csv(med, "results/kewan/KR1_group_median_OS_vs_published.csv", row.names = FALSE)
sig <- list("MC-1" = "+8", "MC-2" = "Normal Karyotype", "MC-3" = "TET2", "MC-4" = c("Normal Karyotype", "SF3B1"), "MC-5" = "del(20q)",
            "MC-6" = c("Normal Karyotype", "SRSF2"), "MC-7" = "Other", "MC-8" = "-5/del(5q)", "MC-9" = c("Normal Karyotype", "ASXL1"),
            "MC-10" = c("Normal Karyotype", "SF3B1", "TET2"), "MC-11" = "-7/del(7q)", "MC-12" = c("Normal Karyotype", "TET2", "ASXL1"),
            "MC-13" = c("Complex Karyotype", "TP53"), "MC-14" = c("-Y", "SF3B1"))
pubpct <- list("MC-1" = c(100), "MC-2" = c(100), "MC-3" = c(100), "MC-4" = c(100, 100), "MC-5" = c(76), "MC-6" = c(100, 49), "MC-7" = c(100),
               "MC-8" = c(100), "MC-9" = c(100, 100), "MC-10" = c(100, 100, 100), "MC-11" = c(100), "MC-12" = c(100, 100, 100), "MC-13" = c(100, 44), "MC-14" = c(42, 24))
prev <- do.call(rbind, lapply(names(sig), function(mc) { z <- k[k$MC == mc, ]
  data.frame(MC = mc, n = nrow(z), pct_of_cohort = 100 * nrow(z) / nrow(k), feature = sig[[mc]], observed_pct = sapply(sig[[mc]], function(f) 100 * mean(z[[f]] == 1)),
             published_pct = pubpct[[mc]], row.names = NULL) }))
write.csv(prev, "results/kewan/KR2_signature_prevalence_vs_SuppTable7.csv", row.names = FALSE)
write.csv(as.data.frame.matrix(table(cluster_derived = k$Group, risk_RF = k$Group_appRF)), "results/kewan/KR3_group_cluster_vs_riskRF.csv")
cat("patients:", nrow(k), "| group agreement cluster-map vs risk RF:", round(mean(k$Group == k$Group_appRF), 4), "\n"); print(med); print(prev, digits = 3)
