#!/usr/bin/env Rscript
# 15_eln2027_vs_MARCS.R — MARCS versus the 2027 ELN-IC genetic risk classification (10 December 2026).
# Same patients, engine, adjustment levels, pooling rule, bootstrap seed and row order as
# analyses/risk_score_comparison/code/13_score_vs_MARCS.R, so MARCS-vs-ELN2022 differences reproduce the manuscript.
# Questions (overall survival, intensively treated Tazi AML scored with ELN2022, n=3,096):
#   (1) does ELN2027 discriminate better than ELN2022?           ELN2027 vs ELN2022
#   (2) does MARCS discriminate better than ELN2027?             MARCS vs ELN2027
#   (3) does MARCS add to ELN2027?                               MARCS + ELN2027 vs ELN2027
#   (4) reproduction of the published ELN2022 comparisons        MARCS vs ELN2022; MARCS + ELN2022 vs ELN2022
# Adjustment: L2 age (natural spline, 3 df) + sex; L4 adds marrow blasts, haemoglobin, log platelets, log WBC.
# Run from analyses/eln2027_comparison:  B=500 Rscript code/15_eln2027_vs_MARCS.R
ROOT <- Sys.getenv("MARCS_ROOT", "../..")
TAXCOMP <- file.path(ROOT, "analyses/taxonomy_comparison")
MASTER <- Sys.getenv("MARCS_MASTER", file.path(ROOT, "data/curated/master_v3.csv"))
B <- as.integer(Sys.getenv("B", "500")); ONLY <- Sys.getenv("ONLY", "")
source(file.path(TAXCOMP, "code/R/compare_engine.R")); source(file.path(ROOT, "R/eln2027.R"))
suppressPackageStartupMessages(library(splines))
OUT <- "results"; dir.create(OUT, showWarnings = FALSE)

m <- read.csv(MASTER, stringsAsFactors = FALSE, na.strings = c("", "NA"))
kw <- read.csv(file.path(TAXCOMP, "data/kewan_marcs_assignments.csv"), stringsAsFactors = FALSE, na.strings = c("", "NA"))[, c("ID", "WHO_v3_MDS")]
m <- merge(m, kw, by = "ID", all.x = TRUE)   # identical row order to 13_score_vs_MARCS.R (resamples index rows)
m$SEXm <- as.integer(m$SEX == "M"); m$lPLT <- log(pmax(m$PLT, 1)); m$lWBC <- log(pmax(m$WBC, 0.1))
m$MARCS <- m$MARCS_class
LV22 <- c("ELN2022_favorable", "ELN2022_intermediate", "ELN2022_adverse")
LV27 <- c("ELN2027_favorable", "ELN2027_intermediate", "ELN2027_adverse")
m$ELN22cat <- factor(m$eln2022_s6, levels = LV22)
m$ELN27cat <- factor(ifelse(is.na(m$ELN22cat), NA, eln2027_ic_proxy(m)), levels = LV27)
m$ELN27_reason <- ifelse(is.na(m$ELN22cat), NA, eln2027_change_reason(m))
GEN <- c("AML-NPM1", "AML-RUNX1::RUNX1T1", "AML-CBFB::MYH11", "AML-KMT2A", "AML-MECOM", "AML-DEK::NUP214")
names_map <- read.csv(file.path(ROOT, "docs/class_names.csv"), stringsAsFactors = FALSE)
eln <- m[!is.na(m$ELN22cat) & m$cohort == "Tazi", ]
stopifnot(nrow(eln) == 3096)

# ---- reclassification ELN2022 -> ELN2027 --------------------------------------------------------------------------
eln$MARCS_display <- names_map$display[match(eln$MARCS, names_map$internal_level)]
write.csv(eln[, c("ID", "MARCS", "MARCS_display", "WHO22s", "ELN22cat", "ELN27cat", "ELN27_reason", "AGE", "OS_YEARS", "OS_STATUS")],
          file.path(OUT, "E27_0_patient_level_ELN2022_ELN2027.csv"), row.names = FALSE)
tr <- as.data.frame(table(ELN2022 = eln$ELN22cat, ELN2027 = eln$ELN27cat)); write.csv(tr, file.path(OUT, "E27_1_transition_ELN2022_ELN2027.csv"), row.names = FALSE)
ch <- eln[as.character(eln$ELN22cat) != sub("2027", "2022", as.character(eln$ELN27cat)), ]
rs <- aggregate(ID ~ ELN27_reason + ELN22cat + ELN27cat, data = transform(ch, ELN27_reason = ifelse(is.na(ELN27_reason), "other", ELN27_reason)), FUN = length)
names(rs)[4] <- "n"; write.csv(rs, file.path(OUT, "E27_2_reclassification_reasons.csv"), row.names = FALSE)
print(table(eln$ELN22cat, eln$ELN27cat)); print(rs)
stopifnot(!any(rs$ELN27_reason == "other"))
mt <- as.data.frame.matrix(table(eln$MARCS_display, eln$ELN27cat)); write.csv(mt, file.path(OUT, "E27_3_MARCS_by_ELN2027.csv"))
# three-way flows for the Sankey
fl <- as.data.frame(table(ELN2022 = eln$ELN22cat, MARCS = eln$MARCS_display, ELN2027 = eln$ELN27cat)); fl <- fl[fl$Freq > 0, ]
write.csv(fl, file.path(OUT, "E27_4_flows_ELN2022_MARCS_ELN2027.csv"), row.names = FALSE)
# median OS (KM) by category
km_med <- function(d, g) do.call(rbind, lapply(split(d, d[[g]]), function(x) { s <- summary(survfit(Surv(OS_YEARS, OS_STATUS) ~ 1, data = x))$table
  data.frame(group = x[[g]][1], n = nrow(x), deaths = sum(x$OS_STATUS), median_OS_months = 12 * s[["median"]]) }))
os <- rbind(cbind(system = "ELN2022", km_med(eln, "ELN22cat")), cbind(system = "ELN2027", km_med(eln, "ELN27cat")))
write.csv(os, file.path(OUT, "E27_5_median_OS_by_category.csv"), row.names = FALSE)
lr <- function(g) { s <- survdiff(as.formula(paste("Surv(OS_YEARS, OS_STATUS) ~", g)), data = eln); c(chisq = s$chisq, df = length(s$n) - 1) }
write.csv(rbind(ELN2022 = lr("ELN22cat"), ELN2027 = lr("ELN27cat")), file.path(OUT, "E27_6_logrank.csv"))

# ---- head-to-head comparisons --------------------------------------------------------------------------------------
LEVELS <- list(L2 = c("ns(AGE, df = 3)", "SEXm"), L4 = c("ns(AGE, df = 3)", "SEXm", "BM_BLASTS", "HB", "lPLT", "lWBC"))
prep <- function(d) {
  d <- d[!is.na(d$OS_YEARS) & !is.na(d$OS_STATUS) & !is.na(d$MARCS), ]
  d <- d[complete.cases(d[, c("AGE", "SEXm", "BM_BLASTS", "HB", "lPLT", "lWBC", "ELN22cat")]), ]
  pm <- pool_rare(d$MARCS, d$OS_YEARS, d$OS_STATUS); d$MARCSf <- relevel(factor(pm$x), names(which.max(table(pm$x))))
  for (cc in c("ELN22cat", "ELN27cat")) { pc <- pool_rare(d[[cc]], d$OS_YEARS, d$OS_STATUS)
    d[[paste0(cc, "f")]] <- relevel(factor(pc$x), names(which.max(table(pc$x)))) }
  list(d = d, map = pm$map)
}
run_pop <- function(id, label, d, within = FALSE) {
  p <- prep(d); d <- p$d
  sc <- c(ELN2022 = "ELN22catf", ELN2027 = "ELN27catf")
  sc <- sc[vapply(sc, function(v) length(unique(d[[v]])) > 1, logical(1))]
  models <- list(); pairs <- list()
  for (L in names(LEVELS)) { adj <- LEVELS[[L]]; tg <- function(x) paste0(x, " | ", L)
    models[[tg("base")]] <- adj; models[[tg("MARCS")]] <- c("MARCSf", adj)
    pairs[[length(pairs) + 1]] <- c(tg("MARCS"), tg("base"))
    for (s in names(sc)) { models[[tg(s)]] <- c(sc[[s]], adj); models[[tg(paste("MARCS +", s))]] <- c("MARCSf", sc[[s]], adj)
      pairs[[length(pairs) + 1]] <- c(tg("MARCS"), tg(s)); pairs[[length(pairs) + 1]] <- c(tg(paste("MARCS +", s)), tg(s)) }
    if (all(c("ELN2022", "ELN2027") %in% names(sc))) pairs[[length(pairs) + 1]] <- c(tg("ELN2027"), tg("ELN2022"))
  }
  r <- compare_models(d, models, B = B, pairs = pairs)
  sp <- function(x) { q <- do.call(rbind, strsplit(x, " | ", fixed = TRUE)); data.frame(model_core = q[, 1], level = q[, 2]) }
  cat(sprintf("%-4s %-45s n=%d deaths=%d\n", id, label, nrow(d), sum(d$OS_STATUS)))
  list(met = cbind(pop_id = id, population = label, sp(r$metrics$model), r$metrics),
       dif = cbind(pop_id = id, population = label, level = sp(r$diffs$model_A)$level, A = sp(r$diffs$model_A)$model_core,
                   B = sp(r$diffs$model_B)$model_core, r$diffs))
}
P <- list(
  E1 = list("All ELN-scored intensively treated AML", eln),
  E2 = list("Blast-defined AML", eln[!eln$WHO22s %in% GEN, ]),
  E3 = list("AML, myelodysplasia-related", eln[eln$WHO22s %in% "AML-MR", ]),
  E4 = list("Genetically defined AML", eln[eln$WHO22s %in% GEN, ]),
  E5 = list("Age >=60 years", eln[eln$AGE >= 60, ]),
  E9 = list("ELN2022 adverse", eln[eln$ELN22cat %in% "ELN2022_adverse", ]),
  E9b = list("ELN2027 adverse", eln[eln$ELN27cat %in% "ELN2027_adverse", ]))
if (nzchar(ONLY)) P <- P[intersect(names(P), strsplit(ONLY, ",")[[1]])]
res <- lapply(names(P), function(id) run_pop(id, P[[id]][[1]], P[[id]][[2]]))
met <- do.call(rbind, lapply(res, `[[`, "met")); dif <- do.call(rbind, lapply(res, `[[`, "dif"))
write.csv(met, file.path(OUT, "E27_7_model_performance.csv"), row.names = FALSE)
write.csv(dif, file.path(OUT, "E27_8_paired_differences.csv"), row.names = FALSE)

# ---- reproduction check against the published ELN2022 comparisons (500 resamples) ----------------------------
pub <- read.csv(file.path(ROOT, "analyses/risk_score_comparison/results/score_vs_MARCS/SV2_paired_differences.csv"), stringsAsFactors = FALSE)
pub <- pub[pub$metric == "C" & pub$pop_id %in% c("E1", "E2", "E3", "E5", "E9") & pub$level %in% c("L2", "L4") &
           ((pub$A == "MARCS" & pub$B == "ELN2022 categories") | (pub$A == "MARCS + ELN2022 categories" & pub$B == "ELN2022 categories")), ]
pub$A <- sub(" categories", "", pub$A); pub$B <- sub(" categories", "", pub$B)
new <- dif[dif$metric == "C", ]
chk <- merge(pub[, c("pop_id", "level", "A", "B", "diff_corrected")], new[, c("pop_id", "level", "A", "B", "diff_corrected")],
             by = c("pop_id", "level", "A", "B"), suffixes = c("_published", "_rerun"))
chk$abs_diff <- abs(chk$diff_corrected_published - chk$diff_corrected_rerun)
write.csv(chk, file.path(OUT, "E27_9_reproduction_check_ELN2022.csv"), row.names = FALSE); print(chk)
if (B == 500) stopifnot(all(chk$abs_diff < 1e-6))

# ---- compact summary (fully adjusted, L4) --------------------------------------------------------------------------
s <- dif[dif$metric == "C" & dif$level == "L4", c("pop_id", "population", "A", "B", "diff_corrected", "ci_lo", "ci_hi")]
cm <- met[met$level == "L4", c("pop_id", "model_core", "n", "deaths", "C_corrected", "IPA_corrected")]
write.csv(s, file.path(OUT, "E27_10_summary_L4_C.csv"), row.names = FALSE)
write.csv(cm, file.path(OUT, "E27_11_C_by_model_L4.csv"), row.names = FALSE)
capture.output(sessionInfo(), file = file.path(OUT, "sessionInfo.txt"))
cat("done\n")
