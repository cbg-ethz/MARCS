#!/usr/bin/env Rscript
# 03c_tazi_alternatives.R — data for the question "if genetically defined AML are removed
# from the Tazi comparison, why were they used for learning?"
# (1) where the genetically defined AML sit in MARCS: share per class, all cohorts, and posterior certainty (margin)
# (2) two pre-declared variants compared with Tazi on the full ELN2022-scored Tazi set (n=3,096), same engine as 03:
#     A. "MARCS + WHO genetic label": the six WHO 2022 entities without blast threshold keep their WHO label
#        (as in clinical practice the defining lesion is read first); all other patients keep their MARCS class.
#     B. "MARCS, fusion-enriched split": fusion-enriched AML split into a favourable-fusion subgroup
#        (RUNX1::RUNX1T1, CBFB::MYH11, CEBPA) and the remainder: 10 groups.
ROOT <- Sys.getenv("TAXCOMP_ROOT", "."); setwd(ROOT)
B <- as.integer(Sys.getenv("TAXCOMP_B", "500"))
source("code/R/compare_engine.R"); suppressPackageStartupMessages(library(splines))
dir.create("results/tazi_alternatives", recursive = TRUE, showWarnings = FALSE)
GEN <- c("AML-NPM1", "AML-RUNX1::RUNX1T1", "AML-CBFB::MYH11", "AML-KMT2A", "AML-MECOM", "AML-DEK::NUP214")
m <- read.csv("data/master_v3.csv", stringsAsFactors = FALSE, check.names = FALSE, na.strings = c("", "NA"))
m$gen <- m$WHO22s %in% GEN
# (1a) share of genetically defined AML per MARCS class (all 7,180)
s1 <- do.call(rbind, lapply(split(m, m$class_display_v3), function(z) data.frame(MARCS_class = z$class_display_v3[1], n = nrow(z),
  genetically_defined_AML = sum(z$gen), pct = 100 * mean(z$gen), Tazi = sum(z$cohort == "Tazi"), IWGPM = sum(z$cohort == "Bernard"), Kewan = sum(z$cohort == "Kewan"))))
s1 <- s1[order(-s1$pct), ]; write.csv(s1, "results/tazi_alternatives/R1_genetic_AML_share_by_MARCS_class.csv", row.names = FALSE)
s1b <- as.data.frame(table(cohort = m$cohort, genetically_defined_AML = m$gen)); write.csv(s1b, "results/tazi_alternatives/R1b_genetic_AML_by_cohort.csv", row.names = FALSE)
# (1b) posterior certainty (margin = top1 - top2 posterior) by WHO group, Tazi ELN2022-scored
t <- m[m$cohort == "Tazi" & !is.na(m$eln2022_s6), ]
t$grp <- ifelse(t$gen, t$WHO22s, "blast-defined AML")
s2 <- do.call(rbind, lapply(split(t, t$grp), function(z) data.frame(group = z$grp[1], n = nrow(z), margin_median = median(z$margin),
  margin_q1 = quantile(z$margin, .25), margin_q3 = quantile(z$margin, .75), pct_margin_ge_0.9 = 100 * mean(z$margin >= .9),
  main_MARCS_class = names(which.max(table(z$class_display_v3))), pct_in_main_class = 100 * max(table(z$class_display_v3)) / nrow(z), row.names = NULL)))
write.csv(s2, "results/tazi_alternatives/R2_posterior_margin_by_WHO_group.csv", row.names = FALSE)

# (2) variants
x <- read.csv("data/tazi_marcs_assignments.csv", stringsAsFactors = FALSE, na.strings = c("", "NA"))
x$SEXm <- as.integer(x$SEX == "M"); x$ELN2022 <- factor(sub("ELN2022_", "", x$eln2022_s6), levels = c("favorable", "intermediate", "adverse"))
d <- x[!is.na(x$ELN2022), ]
d$MARCS_WHO <- ifelse(d$WHO22s %in% GEN, paste0("WHO ", d$WHO22s), d$MARCS)
d$MARCS_split <- ifelse(d$MARCS == "fusion-enriched AML", ifelse(d$WHO22s %in% c("AML-RUNX1::RUNX1T1", "AML-CBFB::MYH11", "AML-CEBPA"),
                        "fusion-enriched: CBF/CEBPA", "fusion-enriched: other"), d$MARCS)
mk <- function(v) { p <- pool_rare(d[[v]], d$OS_YEARS, d$OS_STATUS); f <- factor(p$x); list(f = relevel(f, names(which.max(table(f)))), map = cbind(taxonomy = v, p$map)) }
L <- lapply(c(MARCS = "MARCS", TAZI = "tazi16", MW = "MARCS_WHO", MS = "MARCS_split"), mk)
for (nm in names(L)) d[[paste0("F_", nm)]] <- L[[nm]]$f
AS <- c("ns(AGE, df = 3)", "SEXm"); E <- c("ELN2022", AS)
models <- list("MARCS+age+sex" = c("F_MARCS", AS), "Tazi+age+sex" = c("F_TAZI", AS), "MARCS+WHO genetic+age+sex" = c("F_MW", AS), "MARCS split+age+sex" = c("F_MS", AS),
               "MARCS+ELN2022+age+sex" = c("F_MARCS", E), "Tazi+ELN2022+age+sex" = c("F_TAZI", E), "MARCS+WHO genetic+ELN2022+age+sex" = c("F_MW", E), "MARCS split+ELN2022+age+sex" = c("F_MS", E))
pairs <- list(c("MARCS+WHO genetic+age+sex", "Tazi+age+sex"), c("MARCS split+age+sex", "Tazi+age+sex"), c("MARCS+WHO genetic+age+sex", "MARCS+age+sex"), c("MARCS split+age+sex", "MARCS+age+sex"),
              c("MARCS+WHO genetic+ELN2022+age+sex", "Tazi+ELN2022+age+sex"), c("MARCS split+ELN2022+age+sex", "Tazi+ELN2022+age+sex"),
              c("MARCS+ELN2022+age+sex", "Tazi+ELN2022+age+sex"), c("MARCS+age+sex", "Tazi+age+sex"))
r <- compare_models(d, models, tau = 5, B = B, pairs = pairs)
lab <- sprintf("Tazi, ELN2022-scored (n=%d)", nrow(d))
write.csv(cbind(population = lab, r$metrics), "results/tazi_alternatives/R3_variant_performance.csv", row.names = FALSE)
write.csv(cbind(population = lab, tau = 5, r$diffs), "results/tazi_alternatives/R4_variant_paired_differences.csv", row.names = FALSE)
write.csv(do.call(rbind, lapply(L, `[[`, "map")), "results/tazi_alternatives/R5_variant_pooling_maps.csv", row.names = FALSE)
write.csv(data.frame(taxonomy = names(L), groups = sapply(names(L), function(n) length(unique(d[[c(MARCS = "MARCS", TAZI = "tazi16", MW = "MARCS_WHO", MS = "MARCS_split")[n]]]))),
                     model_groups = sapply(names(L), function(n) nlevels(d[[paste0("F_", n)]]))), "results/tazi_alternatives/R5b_group_counts.csv", row.names = FALSE)
cat("done\n")
