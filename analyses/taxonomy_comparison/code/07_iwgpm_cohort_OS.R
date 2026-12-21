#!/usr/bin/env Rscript
# 07_iwgpm_cohort_OS.R — harmonised OS comparison of MARCS versus the ORIGINAL IWG-PM molecular taxonomy labels in the
# IWG-PM cohort (n=2,239 with both labels, IPSS-M, age and sex; the manuscript's comparison set), with the same engine,
# pooling rule and bootstrap as the Tazi and Kewan comparisons, so that the four head-to-head comparisons can be shown
# in one panel. The manuscript's primary IWG-PM comparison (competing-risk Brier for transformation/death) is unchanged.
ROOT <- Sys.getenv("TAXCOMP_ROOT", "."); setwd(ROOT)
B <- as.integer(Sys.getenv("TAXCOMP_B", "500"))
source("code/R/compare_engine.R"); suppressPackageStartupMessages(library(splines))
dir.create("results/iwgpm", recursive = TRUE, showWarnings = FALSE)
m <- read.csv("data/master_v3.csv", stringsAsFactors = FALSE, check.names = FALSE, na.strings = c("", "NA"))
d <- m[m$cohort == "Bernard" & !is.na(m$iwg_molgroup) & !is.na(m$IPSSM_score) & !is.na(m$AGE) & !is.na(m$SEX), ]
d$IWGPM <- gsub('"', "", d$iwg_molgroup); d$MARCS <- d$class_display_v3; d$SEXm <- as.integer(d$SEX == "M")
pm <- pool_rare(d$MARCS, d$OS_YEARS, d$OS_STATUS); pi <- pool_rare(d$IWGPM, d$OS_YEARS, d$OS_STATUS)
d$F_MARCS <- relevel(factor(pm$x), names(which.max(table(pm$x)))); d$F_IWG <- relevel(factor(pi$x), names(which.max(table(pi$x))))
AS <- c("ns(AGE, df = 3)", "SEXm"); IP <- c("ns(IPSSM_score, df = 3)", AS)
models <- list("age+sex" = AS, "MARCS+age+sex" = c("F_MARCS", AS), "IWG-PM+age+sex" = c("F_IWG", AS), "MARCS alone" = "F_MARCS", "IWG-PM alone" = "F_IWG",
               "IPSS-M+age+sex" = IP, "MARCS+IPSS-M+age+sex" = c("F_MARCS", IP), "IWG-PM+IPSS-M+age+sex" = c("F_IWG", IP))
pairs <- list(c("MARCS+age+sex", "IWG-PM+age+sex"), c("MARCS alone", "IWG-PM alone"), c("MARCS+IPSS-M+age+sex", "IWG-PM+IPSS-M+age+sex"),
              c("MARCS+IPSS-M+age+sex", "IPSS-M+age+sex"), c("IWG-PM+IPSS-M+age+sex", "IPSS-M+age+sex"))
lab <- sprintf("IWG-PM cohort, original IWG-PM labels (n=%d)", nrow(d))
out <- lapply(c(5, 2), function(tau) compare_models(d, models, tau = tau, B = B, pairs = pairs))
write.csv(cbind(population = lab, rbind(out[[1]]$metrics, out[[2]]$metrics)), "results/iwgpm/I3_model_performance.csv", row.names = FALSE)
write.csv(rbind(cbind(population = lab, tau = 5, out[[1]]$diffs), cbind(population = lab, tau = 2, out[[2]]$diffs)), "results/iwgpm/I4_paired_differences.csv", row.names = FALSE)
lr <- rbind(lrt_nested(d, c("F_IWG", AS), c("F_IWG", "F_MARCS", AS), label = "MARCS added to IWG-PM+age+sex"),
            lrt_nested(d, c("F_MARCS", AS), c("F_MARCS", "F_IWG", AS), label = "IWG-PM added to MARCS+age+sex"),
            lrt_nested(d, c("F_IWG", IP), c("F_IWG", "F_MARCS", IP), label = "MARCS added to IWG-PM+IPSS-M+age+sex"),
            lrt_nested(d, c("F_MARCS", IP), c("F_MARCS", "F_IWG", IP), label = "IWG-PM added to MARCS+IPSS-M+age+sex"))
write.csv(cbind(population = lab, lr), "results/iwgpm/I5_likelihood_ratio_tests.csv", row.names = FALSE)
write.csv(rbind(cbind(taxonomy = "MARCS", pm$map), cbind(taxonomy = "IWG-PM", pi$map)), "results/iwgpm/I6_pooling_maps.csv", row.names = FALSE)
write.csv(data.frame(population = lab, n = nrow(d), ARI = ari(d$MARCS, d$IWGPM), NMI = nmi(d$MARCS, d$IWGPM),
                     MARCS_groups = length(unique(d$MARCS)), IWGPM_groups = length(unique(d$IWGPM)),
                     MARCS_model_groups = nlevels(d$F_MARCS), IWGPM_model_groups = nlevels(d$F_IWG)), "results/iwgpm/I0_agreement.csv", row.names = FALSE)
cat("done\n")
