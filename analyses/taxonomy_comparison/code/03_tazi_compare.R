#!/usr/bin/env Rscript
# 03_tazi_compare.R — MARCS (9 classes) versus the original Tazi et al. 2022 AML taxonomy (16 classes) on the same patients.
# Primary population: Tazi cohort with ELN2022 (intensively treated, n=3,096; the manuscript's primary AML set).
# Secondary: all Tazi patients (n=3,542), covariate-only models (age, sex).
# Outputs: results/tazi/*.csv
ROOT <- Sys.getenv("TAXCOMP_ROOT", "."); setwd(ROOT)
B <- as.integer(Sys.getenv("TAXCOMP_B", "500"))
source("code/R/compare_engine.R")
suppressPackageStartupMessages(library(splines))
dir.create("results/tazi", recursive = TRUE, showWarnings = FALSE)
x <- read.csv("data/tazi_marcs_assignments.csv", stringsAsFactors = FALSE, na.strings = c("", "NA"))
x$SEXm <- as.integer(x$SEX == "M")
x$ELN2022 <- factor(sub("ELN2022_", "", x$eln2022_s6), levels = c("favorable", "intermediate", "adverse"))

# ---------- agreement (all 3,542) ----------
agree <- data.frame(population = "all Tazi", n = nrow(x), n_MARCS_classes = length(unique(x$MARCS)), n_Tazi_classes = length(unique(x$tazi16)),
                    ARI = ari(x$MARCS, x$tazi16), NMI = nmi(x$MARCS, x$tazi16))
tab <- as.data.frame.matrix(table(x$tazi16, x$MARCS)); tab <- cbind(Tazi_class = rownames(tab), tab, total = rowSums(tab))
write.csv(tab, "results/tazi/T1_crosstab_tazi16_by_MARCS.csv", row.names = FALSE)
# purity: share of each Tazi class in its most frequent MARCS class, and vice versa
pur_t <- do.call(rbind, lapply(split(x, x$tazi16), function(z) { tt <- sort(table(z$MARCS), decreasing = TRUE)
  data.frame(Tazi_class = z$tazi16[1], n = nrow(z), main_MARCS_class = names(tt)[1], share_main = as.numeric(tt[1]) / nrow(z)) }))
pur_m <- do.call(rbind, lapply(split(x, x$MARCS), function(z) { tt <- sort(table(z$tazi16), decreasing = TRUE)
  data.frame(MARCS_class = z$MARCS[1], n = nrow(z), n_Tazi_classes_ge5pct = sum(tt / nrow(z) >= 0.05),
             composition = paste(sprintf("%s %d", names(tt), as.integer(tt))[tt / nrow(z) >= 0.05], collapse = "; ")) }))
write.csv(pur_t, "results/tazi/T2a_tazi_class_main_MARCS.csv", row.names = FALSE)
write.csv(pur_m, "results/tazi/T2b_MARCS_class_tazi_composition.csv", row.names = FALSE)

source("code/R/tazi_runpop.R")

p1 <- x[!is.na(x$ELN2022), ]
R1 <- run_pop(p1, sprintf("Tazi, ELN2022-scored intensively treated AML (n=%d)", nrow(p1)), TRUE)
R2 <- run_pop(x, sprintf("Tazi, all patients (n=%d)", nrow(x)), FALSE)
agree <- rbind(agree, data.frame(population = "Tazi, ELN2022-scored", n = nrow(p1), n_MARCS_classes = length(unique(p1$MARCS)),
                                 n_Tazi_classes = length(unique(p1$tazi16)), ARI = ari(p1$MARCS, p1$tazi16), NMI = nmi(p1$MARCS, p1$tazi16)))
write.csv(agree, "results/tazi/T0_agreement.csv", row.names = FALSE)
write.csv(rbind(R1$metrics, R2$metrics), "results/tazi/T3_model_performance.csv", row.names = FALSE)
write.csv(rbind(R1$diffs, R2$diffs), "results/tazi/T4_paired_differences.csv", row.names = FALSE)
write.csv(rbind(R1$lrt, R2$lrt), "results/tazi/T5_likelihood_ratio_tests.csv", row.names = FALSE)
write.csv(rbind(R1$maps, R2$maps), "results/tazi/T6_pooling_maps.csv", row.names = FALSE)
write.csv(rbind(R1$n_groups, R2$n_groups), "results/tazi/T6b_model_group_counts.csv", row.names = FALSE)

saveRDS(list(R1 = R1, R2 = R2), "results/tazi/tazi_results.rds")
writeLines(capture.output(sessionInfo()), "results/tazi/sessionInfo.txt")
cat("done\n")
