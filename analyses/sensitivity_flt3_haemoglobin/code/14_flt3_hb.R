MARCS_ROOT <- Sys.getenv("MARCS_ROOT", "../..")   # run from analyses/sensitivity_flt3_haemoglobin/: Rscript code/<script>.R
#!/usr/bin/env Rscript
# 14_flt3_hb.R — FLT3-ITD/TKD and haemoglobin-unit sensitivity analyses
#  (a) FLT3: ELN2022 was reconstructed without separating FLT3-ITD from FLT3-TKD (any FLT3 mutation treated as ITD).
#      This only changes ELN2022 in NPM1-mutated AML. Re-run the ELN2022 comparison (i) excluding NPM1-mutated patients
#      with a FLT3 mutation, (ii) in FLT3-unmutated patients.
#  (b) Haemoglobin: 145 values recorded in g/L (>25) divided by 10; re-assignment with the frozen model (no refit;
#      published DAGs/weights, BDe predictive scoring reimplemented and checked to reproduce all 7,180 published
#      assignments). Primary ELN2022 comparisons re-run with corrected classes, paired with the published classes.
# Same engine, adjustment (L4: age spline, sex, blasts, Hb, log PLT, log WBC), pooling rule and bootstrap seeds as
# 13_score_vs_MARCS.R; B = 500.
B <- as.integer(Sys.getenv("B", "500")); ONLY <- Sys.getenv("ONLY", "")
source(file.path(MARCS_ROOT, "analyses/taxonomy_comparison/code/R/compare_engine.R")); suppressPackageStartupMessages(library(splines))
m <- read.csv(file.path(MARCS_ROOT, "data/curated/master_v3.csv"), stringsAsFactors = FALSE, na.strings = c("", "NA"))
hb <- read.csv("results/HB2_corrected_assignments_7180.csv", stringsAsFactors = FALSE)
kw <- read.csv(file.path(MARCS_ROOT, "analyses/taxonomy_comparison/data/kewan_marcs_assignments.csv"), stringsAsFactors = FALSE, na.strings = c("", "NA"))[, c("ID", "WHO_v3_MDS")]
m <- merge(m, kw, by = "ID", all.x = TRUE)   # same row order as 13_score_vs_MARCS.R (bootstrap resamples index rows)
m$MARCS <- m$MARCS_class
m$MARCSc <- hb$MARCS_class_corrected[match(m$ID, hb$ID)]
stopifnot(identical(m$MARCS, hb$MARCS_class_published[match(m$ID, hb$ID)]))
m$HBc <- hb$HB_corrected[match(m$ID, hb$ID)]
m$SEXm <- as.integer(m$SEX == "M"); m$lPLT <- log(pmax(m$PLT, 1)); m$lWBC <- log(pmax(m$WBC, 0.1))
m$ELN22cat <- factor(m$eln2022_s6, levels = c("ELN2022_favorable", "ELN2022_intermediate", "ELN2022_adverse"))
GEN <- c("AML-NPM1", "AML-RUNX1::RUNX1T1", "AML-CBFB::MYH11", "AML-KMT2A", "AML-MECOM", "AML-DEK::NUP214")
L4 <- c("ns(AGE, df = 3)", "SEXm", "BM_BLASTS", "HB", "lPLT", "lWBC")
L4c <- c("ns(AGE, df = 3)", "SEXm", "BM_BLASTS", "HBc", "lPLT", "lWBC")
eln <- m[!is.na(m$ELN22cat) & m$cohort == "Tazi", ]
P <- list(
  E1 = list("Tazi ELN2022-scored, OS", eln),
  E2 = list("Tazi, blast-defined AML, OS", eln[!eln$WHO22s %in% GEN, ]),
  E3 = list("Tazi, AML-MR, OS", eln[eln$WHO22s %in% "AML-MR", ]),
  E5 = list("Tazi, age >=60, OS", eln[eln$AGE >= 60, ]),
  E9 = list("Tazi, ELN2022 adverse, OS", eln[eln$ELN22cat %in% "ELN2022_adverse", ]),
  F1 = list("Tazi ELN2022-scored, excluding NPM1-mutated with FLT3 mutation, OS", eln[!(eln$NPM1 == 1 & eln$FLT3 == 1), ]),
  F2 = list("Tazi ELN2022-scored, FLT3-unmutated, OS", eln[eln$FLT3 == 0, ]))
if (nzchar(ONLY)) P <- P[strsplit(ONLY, ",")[[1]]]
res <- lapply(names(P), function(id) {
  d <- P[[id]][[2]]
  d <- d[!is.na(d$OS_YEARS) & !is.na(d$OS_STATUS) & complete.cases(d[, c("AGE", "SEXm", "BM_BLASTS", "HB", "lPLT", "lWBC", "ELN22cat")]), ]
  pm <- pool_rare(d$MARCS, d$OS_YEARS, d$OS_STATUS); d$MARCSf <- relevel(factor(pm$x), names(which.max(table(pm$x))))
  pc <- pool_rare(d$MARCSc, d$OS_YEARS, d$OS_STATUS); d$MARCScf <- relevel(factor(pc$x), names(which.max(table(pc$x))))
  pe <- pool_rare(d$ELN22cat, d$OS_YEARS, d$OS_STATUS); d$ELN22catf <- relevel(factor(pe$x), names(which.max(table(pe$x))))
  eln_terms <- if (length(unique(d$ELN22cat)) > 1) "ELN22catf" else character(0)
  mods <- list(base = L4, ELN = c(eln_terms, L4), MARCS = c("MARCSf", L4), "MARCS+ELN" = c("MARCSf", eln_terms, L4),
               MARCSc = c("MARCScf", L4c), "MARCSc+ELN" = c("MARCScf", eln_terms, L4c), basec = L4c, ELNc = c(eln_terms, L4c))
  pairs <- list(c("MARCS", "base"), c("MARCS", "ELN"), c("MARCS+ELN", "ELN"),
                c("MARCSc", "basec"), c("MARCSc", "ELNc"), c("MARCSc+ELN", "ELNc"), c("MARCSc", "MARCS"), c("MARCSc+ELN", "MARCS+ELN"))
  r <- compare_models(d, mods, B = B, pairs = pairs)
  cat(sprintf("%s n=%d deaths=%d changed class=%d\n", id, nrow(d), sum(d$OS_STATUS), sum(d$MARCS != d$MARCSc)))
  list(met = cbind(pop_id = id, population = P[[id]][[1]], n_changed_class = sum(d$MARCS != d$MARCSc), r$metrics),
       dif = cbind(pop_id = id, population = P[[id]][[1]], r$diffs))
})
sfx <- if (nzchar(ONLY)) paste0("_", gsub(",", "-", ONLY)) else ""
write.csv(do.call(rbind, lapply(res, `[[`, "met")), paste0("results/R1_model_performance", sfx, ".csv"), row.names = FALSE)
write.csv(do.call(rbind, lapply(res, `[[`, "dif")), paste0("results/R2_paired_differences", sfx, ".csv"), row.names = FALSE)
cat("done\n")
