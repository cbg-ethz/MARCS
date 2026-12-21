#!/usr/bin/env Rscript
# 03b_tazi_blast_defined_AML.R — sensitivity requested on 13 Nov 2026: MARCS versus Tazi 2022 after excluding AML with
# defining genetic abnormalities that WHO 2022 recognises WITHOUT a 20% blast threshold (NPM1, RUNX1::RUNX1T1,
# CBFB::MYH11, KMT2A rearrangement, MECOM rearrangement [inv(3)], DEK::NUP214; PML::RARA was already excluded).
# Retained: AML-MR, AML defined by differentiation, and the two genetic entities that still require >=20% blasts in
# WHO 2022 (CEBPA, BCR::ABL1). Diagnoses = frozen v3 WHO 2022 labels (WHO22s). Same patients, models and bootstrap as 03.
# Secondary: AML, myelodysplasia-related (AML-MR) only.
ROOT <- Sys.getenv("TAXCOMP_ROOT", "."); setwd(ROOT)
B <- as.integer(Sys.getenv("TAXCOMP_B", "500"))
source("code/R/compare_engine.R"); suppressPackageStartupMessages(library(splines)); source("code/R/tazi_runpop.R")
dir.create("results/tazi_blast_defined", recursive = TRUE, showWarnings = FALSE)
x <- read.csv("data/tazi_marcs_assignments.csv", stringsAsFactors = FALSE, na.strings = c("", "NA"))
x$SEXm <- as.integer(x$SEX == "M")
x$ELN2022 <- factor(sub("ELN2022_", "", x$eln2022_s6), levels = c("favorable", "intermediate", "adverse"))
GEN_NO_BLAST <- c("AML-NPM1", "AML-RUNX1::RUNX1T1", "AML-CBFB::MYH11", "AML-KMT2A", "AML-MECOM", "AML-DEK::NUP214")
p1 <- x[!is.na(x$ELN2022), ]
flow <- data.frame(step = c("Tazi, ELN2022-scored", paste("excluded:", GEN_NO_BLAST), "retained (blast-defined AML)", "of which AML-MR"),
                   n = c(nrow(p1), sapply(GEN_NO_BLAST, function(g) sum(p1$WHO22s == g)), sum(!p1$WHO22s %in% GEN_NO_BLAST), sum(p1$WHO22s == "AML-MR")))
write.csv(flow, "results/tazi_blast_defined/S0_sample_flow.csv", row.names = FALSE)
pb <- p1[!p1$WHO22s %in% GEN_NO_BLAST, ]; pmr <- p1[p1$WHO22s == "AML-MR", ]
R1 <- run_pop(pb, sprintf("Tazi, blast-defined AML (no WHO 2022 genetic entity without blast threshold) (n=%d)", nrow(pb)), TRUE)
R2 <- run_pop(pmr, sprintf("Tazi, AML myelodysplasia-related only (n=%d)", nrow(pmr)), TRUE)
agree <- do.call(rbind, lapply(list(list("blast-defined AML", pb), list("AML-MR", pmr)), function(p) data.frame(population = p[[1]], n = nrow(p[[2]]),
  MARCS_classes = length(unique(p[[2]]$MARCS)), Tazi_classes = length(unique(p[[2]]$tazi16)), ARI = ari(p[[2]]$MARCS, p[[2]]$tazi16), NMI = nmi(p[[2]]$MARCS, p[[2]]$tazi16))))
write.csv(agree, "results/tazi_blast_defined/S1_agreement.csv", row.names = FALSE)
tab <- as.data.frame.matrix(table(pb$tazi16, pb$MARCS)); write.csv(cbind(Tazi_class = rownames(tab), tab, total = rowSums(tab)), "results/tazi_blast_defined/S2_crosstab.csv", row.names = FALSE)
write.csv(rbind(R1$metrics, R2$metrics), "results/tazi_blast_defined/S3_model_performance.csv", row.names = FALSE)
write.csv(rbind(R1$diffs, R2$diffs), "results/tazi_blast_defined/S4_paired_differences.csv", row.names = FALSE)
write.csv(rbind(R1$lrt, R2$lrt), "results/tazi_blast_defined/S5_likelihood_ratio_tests.csv", row.names = FALSE)
write.csv(rbind(R1$maps, R2$maps), "results/tazi_blast_defined/S6_pooling_maps.csv", row.names = FALSE)
write.csv(rbind(R1$n_groups, R2$n_groups), "results/tazi_blast_defined/S6b_model_group_counts.csv", row.names = FALSE)
cat("done\n")
