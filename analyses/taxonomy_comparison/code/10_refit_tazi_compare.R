#!/usr/bin/env Rscript
# 10_refit_tazi_compare.R — after the Euler refit without genetically defined AML (euler_refit_noGenAML/):
# repeat the blast-defined AML comparison (03b) with the refit labels, next to the frozen MARCS labels and Tazi 2022.
# Input: data/N6_k7_labels_retained.csv (from euler_refit_noGenAML/results/).
ROOT <- Sys.getenv("TAXCOMP_ROOT", "."); setwd(ROOT)
B <- as.integer(Sys.getenv("TAXCOMP_B", "500")); LAB <- Sys.getenv("TAXCOMP_REFIT_LABELS", "data/N6_k7_labels_retained.csv"); TAG <- Sys.getenv("TAXCOMP_REFIT_TAG", "")   # e.g. _k8
source("code/R/compare_engine.R"); suppressPackageStartupMessages(library(splines))
dir.create("results/refit_noGenAML", recursive = TRUE, showWarnings = FALSE)
GEN <- c("AML-NPM1", "AML-RUNX1::RUNX1T1", "AML-CBFB::MYH11", "AML-KMT2A", "AML-MECOM", "AML-DEK::NUP214")
x <- read.csv("data/tazi_marcs_assignments.csv", stringsAsFactors = FALSE, na.strings = c("", "NA"))
x$SEXm <- as.integer(x$SEX == "M"); x$ELN2022 <- factor(sub("ELN2022_", "", x$eln2022_s6), levels = c("favorable", "intermediate", "adverse"))
r <- read.csv(LAB, stringsAsFactors = FALSE)
d <- x[!is.na(x$ELN2022) & !x$WHO22s %in% GEN, ]
d$REFIT <- r$refit_name[match(d$ID, r$ID)]; stopifnot(!anyNA(d$REFIT))
for (v in c("MARCS", "REFIT", "tazi16")) { p <- pool_rare(d[[v]], d$OS_YEARS, d$OS_STATUS); f <- factor(p$x); d[[paste0("F_", v)]] <- relevel(f, names(which.max(table(f)))) }
AS <- c("ns(AGE, df = 3)", "SEXm"); E <- c("ELN2022", AS)
models <- list("MARCS frozen+age+sex" = c("F_MARCS", AS), "MARCS refit noGenAML+age+sex" = c("F_REFIT", AS), "Tazi+age+sex" = c("F_tazi16", AS),
               "MARCS frozen+ELN2022+age+sex" = c("F_MARCS", E), "MARCS refit noGenAML+ELN2022+age+sex" = c("F_REFIT", E), "Tazi+ELN2022+age+sex" = c("F_tazi16", E))
pairs <- list(c("MARCS refit noGenAML+age+sex", "Tazi+age+sex"), c("MARCS refit noGenAML+age+sex", "MARCS frozen+age+sex"),
              c("MARCS refit noGenAML+ELN2022+age+sex", "Tazi+ELN2022+age+sex"), c("MARCS refit noGenAML+ELN2022+age+sex", "MARCS frozen+ELN2022+age+sex"))
res <- compare_models(d, models, tau = 5, B = B, pairs = pairs)
write.csv(res$metrics, paste0("results/refit_noGenAML/RF1_performance", TAG, ".csv"), row.names = FALSE)
write.csv(res$diffs, paste0("results/refit_noGenAML/RF2_paired_differences", TAG, ".csv"), row.names = FALSE)
write.csv(data.frame(n = nrow(d), ARI_refit_vs_frozen = ari(d$REFIT, d$MARCS), ARI_refit_vs_Tazi = ari(d$REFIT, d$tazi16), ARI_frozen_vs_Tazi = ari(d$MARCS, d$tazi16)),
          paste0("results/refit_noGenAML/RF0_agreement_blast_defined_Tazi", TAG, ".csv"), row.names = FALSE)
cat("done\n")
