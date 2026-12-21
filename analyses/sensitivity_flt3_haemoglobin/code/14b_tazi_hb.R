MARCS_ROOT <- Sys.getenv("MARCS_ROOT", "../..")   # run from analyses/sensitivity_flt3_haemoglobin/: Rscript code/<script>.R
#!/usr/bin/env Rscript
# 14b_tazi_hb.R — MARCS vs Tazi 2022 with haemoglobin-corrected MARCS classes (paired with published classes).
# Same data order, models, pooling and seeds as 03_tazi_compare.R / 03b (tau = 5 years, B = 500).
B <- 500
source(file.path(MARCS_ROOT, "analyses/taxonomy_comparison/code/R/compare_engine.R")); suppressPackageStartupMessages(library(splines))
x <- read.csv(file.path(MARCS_ROOT, "analyses/taxonomy_comparison/data/tazi_marcs_assignments.csv"), stringsAsFactors = FALSE, na.strings = c("", "NA"))
hb <- read.csv("results/HB2_corrected_assignments_7180.csv", stringsAsFactors = FALSE)
disp <- c("rearrangement-defined AML" = "fusion-enriched AML", "low-blast myelodysplastic/CMML-like" = "TET2-dominant low-blast",
          "RUNX1/BCOR high-blast" = "SRSF2-dominant")
dn <- function(v) ifelse(v %in% names(disp), disp[v], v)
pub <- dn(hb$MARCS_class_published[match(x$ID, hb$ID)]); stopifnot(all(pub == x$MARCS))
x$MARCSc <- dn(hb$MARCS_class_corrected[match(x$ID, hb$ID)])
x$SEXm <- as.integer(x$SEX == "M"); x$ELN2022 <- factor(sub("ELN2022_", "", x$eln2022_s6), levels = c("favorable", "intermediate", "adverse"))
GEN <- c("AML-NPM1", "AML-RUNX1::RUNX1T1", "AML-CBFB::MYH11", "AML-KMT2A", "AML-MECOM", "AML-DEK::NUP214")
p1 <- x[!is.na(x$ELN2022), ]
pops <- list(T1 = list("Tazi ELN2022-scored", p1), T2 = list("Tazi blast-defined AML", p1[!p1$WHO22s %in% GEN, ]), T3 = list("Tazi AML-MR", p1[p1$WHO22s == "AML-MR", ]))
res <- lapply(names(pops), function(id) { d <- pops[[id]][[2]]
  pm <- pool_rare(d$MARCS, d$OS_YEARS, d$OS_STATUS); pc <- pool_rare(d$MARCSc, d$OS_YEARS, d$OS_STATUS); pt <- pool_rare(d$tazi16, d$OS_YEARS, d$OS_STATUS)
  d$MARCSf <- relevel(factor(pm$x), names(which.max(table(pm$x)))); d$MARCScf <- relevel(factor(pc$x), names(which.max(table(pc$x))))
  d$TAZIf <- relevel(factor(pt$x), names(which.max(table(pt$x))))
  AS <- c("ns(AGE, df = 3)", "SEXm"); E <- c("ELN2022", AS)
  mods <- list("MARCS+age+sex" = c("MARCSf", AS), "MARCSc+age+sex" = c("MARCScf", AS), "Tazi+age+sex" = c("TAZIf", AS),
               "MARCS+ELN2022+age+sex" = c("MARCSf", E), "MARCSc+ELN2022+age+sex" = c("MARCScf", E), "Tazi+ELN2022+age+sex" = c("TAZIf", E))
  pairs <- list(c("MARCS+age+sex", "Tazi+age+sex"), c("MARCSc+age+sex", "Tazi+age+sex"),
                c("MARCS+ELN2022+age+sex", "Tazi+ELN2022+age+sex"), c("MARCSc+ELN2022+age+sex", "Tazi+ELN2022+age+sex"))
  r <- compare_models(d, mods, tau = 5, B = B, pairs = pairs)
  cat(id, nrow(d), "changed", sum(d$MARCS != d$MARCSc), "\n")
  cbind(pop_id = id, population = pops[[id]][[1]], n = nrow(d), r$diffs) })
write.csv(do.call(rbind, res), "results/R3_tazi_paired_differences_hb.csv", row.names = FALSE)
