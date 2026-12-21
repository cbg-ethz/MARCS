#!/usr/bin/env Rscript
# 17_eln2027_LI_vs_ELN2024_MARCS.R — less-intensively treated AML: MARCS versus ELN2024-LI and ELN2027-LI (10 Dec 2026).
# Patients: the 352 ELN2024-scored, non-intensively treated NCRI-UK patients of the Tazi cohort; primary set = the 324 with a
# source AML diagnosis (as in the manuscript), sensitivity = all 352.
# ELN2024-LI: the published category of the Tazi release (reproduced exactly by R/eln2027.R::eln2024_li_rule).
# ELN2027-LI: reconstructed from the same release (FLT3-ITD recorded separately here) by R/eln2027.R::eln2027_li_proxy.
# Questions (overall survival):
#   (1) does ELN2027-LI discriminate better than ELN2024-LI?          ELN2027-LI vs ELN2024-LI
#   (2) does MARCS discriminate better than either?                    MARCS vs ELN2024-LI / ELN2027-LI
#   (3) does MARCS add to either?                                      MARCS + score vs score
# Engine, adjustment levels (L2 age+sex; L4 + blasts, Hb, log platelets, log WBC), pooling rule and bootstrap as in
# 15_eln2027_vs_MARCS.R. Run from analyses/eln2027_comparison:  B=500 Rscript code/17_eln2027_LI_vs_ELN2024_MARCS.R
ROOT <- Sys.getenv("MARCS_ROOT", "../..")
TAXCOMP <- file.path(ROOT, "analyses/taxonomy_comparison")
MASTER <- Sys.getenv("MARCS_MASTER", file.path(ROOT, "data/curated/master_v3.csv"))
B <- as.integer(Sys.getenv("B", "500"))
TAU <- 2   # IPA horizon (years): median OS is about 4 months and resamples may have nobody alive at 5 years; C is unaffected
source(file.path(TAXCOMP, "code/R/compare_engine.R")); source(file.path(ROOT, "R/eln2027.R"))
suppressPackageStartupMessages(library(splines))
OUT <- "results"; dir.create(OUT, showWarnings = FALSE)

m <- read.csv(MASTER, stringsAsFactors = FALSE, na.strings = c("", "NA"))
kw <- read.csv(file.path(TAXCOMP, "data/kewan_marcs_assignments.csv"), stringsAsFactors = FALSE, na.strings = c("", "NA"))[, c("ID", "WHO_v3_MDS")]
m <- merge(m, kw, by = "ID", all.x = TRUE)
m$SEXm <- as.integer(m$SEX == "M"); m$lPLT <- log(pmax(m$PLT, 1)); m$lWBC <- log(pmax(m$WBC, 0.1))
m$MARCS <- m$MARCS_class
src <- read.csv(file.path(ROOT, "data/source/patients_3scores.csv"), stringsAsFactors = FALSE)   # ELN2024 + FLT3-ITD
li <- m[!is.na(m$eln2024_cat), ]
li$ITD <- src$ITD[match(li$ID, src$ID)]
stopifnot(nrow(li) == 352, !anyNA(li$ITD))
LV24 <- c("ELN2024_favorable", "ELN2024_intermediate", "ELN2024_adverse")
LV27 <- c("ELN2027LI_favorable", "ELN2027LI_intermediate", "ELN2027LI_adverse")
li$ELN24cat <- factor(li$eln2024_cat, levels = LV24)
stopifnot(all(eln2024_li_rule(li) == as.character(li$ELN24cat)))          # rule reproduces the published categories
li$ELN27cat <- factor(eln2027_li_proxy(li), levels = LV27)
li$ELN27_reason <- eln2027_li_change_reason(li)
names_map <- read.csv(file.path(ROOT, "docs/class_names.csv"), stringsAsFactors = FALSE)
li$MARCS_display <- names_map$display[match(li$MARCS, names_map$internal_level)]
P <- list(N1 = list("Less-intensively treated source AML (primary)", li[li$use_eln2024, ]),
          N2 = list("All ELN2024-scored patients", li))
stopifnot(nrow(P$N1[[2]]) == 324)

# ---- reclassification ---------------------------------------------------------------------------------------------
pri <- P$N1[[2]]
write.csv(li[, c("ID", "MARCS", "MARCS_display", "WHO22s", "use_eln2024", "ELN24cat", "ELN27cat", "ELN27_reason", "AGE", "OS_YEARS", "OS_STATUS")],
          file.path(OUT, "LI27_0_patient_level_ELN2024_ELN2027LI.csv"), row.names = FALSE)
for (k in c("N1", "N2")) {
  d <- P[[k]][[2]]
  write.csv(as.data.frame(table(ELN2024 = d$ELN24cat, ELN2027LI = d$ELN27cat)), file.path(OUT, sprintf("LI27_1_transition_%s.csv", k)), row.names = FALSE)
}
print(table(ELN2024 = pri$ELN24cat, ELN2027LI = pri$ELN27cat))
rs <- as.data.frame(table(reason = ifelse(is.na(pri$ELN27_reason), "unchanged", pri$ELN27_reason), ELN2024 = pri$ELN24cat, ELN2027LI = pri$ELN27cat))
rs <- rs[rs$Freq > 0, ]; write.csv(rs, file.path(OUT, "LI27_2_reclassification_reasons_N1.csv"), row.names = FALSE); print(rs)
ch <- pri[!is.na(pri$ELN27_reason), ]
stopifnot(sum(as.character(pri$ELN24cat) != sub("2027LI", "2024", as.character(pri$ELN27cat))) == nrow(ch))
mt <- as.data.frame.matrix(table(pri$MARCS_display, pri$ELN27cat)); mt$changed <- as.vector(table(factor(ch$MARCS_display, levels = rownames(mt))))
write.csv(mt, file.path(OUT, "LI27_3_MARCS_by_ELN2027LI_N1.csv")); print(mt)
km_med <- function(d, g) do.call(rbind, lapply(split(d, d[[g]]), function(x) { s <- summary(survfit(Surv(OS_YEARS, OS_STATUS) ~ 1, data = x))$table
  data.frame(group = x[[g]][1], n = nrow(x), deaths = sum(x$OS_STATUS), median_OS_months = 12 * s[["median"]]) }))
os <- rbind(cbind(system = "ELN2024-LI", km_med(pri, "ELN24cat")), cbind(system = "ELN2027-LI", km_med(pri, "ELN27cat")))
write.csv(os, file.path(OUT, "LI27_4_median_OS_by_category_N1.csv"), row.names = FALSE); print(os)
lr <- function(g) { s <- survdiff(as.formula(paste("Surv(OS_YEARS, OS_STATUS) ~", g)), data = pri); c(chisq = s$chisq, df = length(s$n) - 1) }
write.csv(rbind(ELN2024_LI = lr("ELN24cat"), ELN2027_LI = lr("ELN27cat")), file.path(OUT, "LI27_5_logrank_N1.csv"))

# ---- head-to-head comparisons ---------------------------------------------------------------------------------------
LEVELS <- list(L2 = c("ns(AGE, df = 3)", "SEXm"), L4 = c("ns(AGE, df = 3)", "SEXm", "BM_BLASTS", "HB", "lPLT", "lWBC"))
prep <- function(d) {
  d <- d[!is.na(d$OS_YEARS) & !is.na(d$OS_STATUS) & !is.na(d$MARCS), ]
  d <- d[complete.cases(d[, c("AGE", "SEXm", "BM_BLASTS", "HB", "lPLT", "lWBC")]), ]
  pm <- pool_rare(d$MARCS, d$OS_YEARS, d$OS_STATUS); d$MARCSf <- relevel(factor(pm$x), names(which.max(table(pm$x))))
  for (cc in c("ELN24cat", "ELN27cat")) { pc <- pool_rare(as.character(d[[cc]]), d$OS_YEARS, d$OS_STATUS)
    d[[paste0(cc, "f")]] <- relevel(factor(pc$x), names(which.max(table(pc$x)))) }
  d
}
run_pop <- function(id, label, d) {
  d <- prep(d)
  sc <- c("ELN2024-LI" = "ELN24catf", "ELN2027-LI" = "ELN27catf")
  sc <- sc[vapply(sc, function(v) length(unique(d[[v]])) > 1, logical(1))]
  models <- list(); pairs <- list()
  for (L in names(LEVELS)) { adj <- LEVELS[[L]]; tg <- function(x) paste0(x, " | ", L)
    models[[tg("base")]] <- adj; models[[tg("MARCS")]] <- c("MARCSf", adj)
    pairs[[length(pairs) + 1]] <- c(tg("MARCS"), tg("base"))
    for (s in names(sc)) { models[[tg(s)]] <- c(sc[[s]], adj); models[[tg(paste("MARCS +", s))]] <- c("MARCSf", sc[[s]], adj)
      pairs[[length(pairs) + 1]] <- c(tg(s), tg("base"))
      pairs[[length(pairs) + 1]] <- c(tg("MARCS"), tg(s)); pairs[[length(pairs) + 1]] <- c(tg(paste("MARCS +", s)), tg(s)) }
    if (length(sc) == 2) pairs[[length(pairs) + 1]] <- c(tg("ELN2027-LI"), tg("ELN2024-LI"))
  }
  r <- compare_models(d, models, B = B, pairs = pairs, tau = TAU)
  sp <- function(x) { q <- do.call(rbind, strsplit(x, " | ", fixed = TRUE)); data.frame(model_core = q[, 1], level = q[, 2]) }
  cat(sprintf("%-4s %-45s n=%d deaths=%d\n", id, label, nrow(d), sum(d$OS_STATUS)))
  list(met = cbind(pop_id = id, population = label, sp(r$metrics$model), r$metrics),
       dif = cbind(pop_id = id, population = label, level = sp(r$diffs$model_A)$level, A = sp(r$diffs$model_A)$model_core,
                   B = sp(r$diffs$model_B)$model_core, r$diffs))
}
res <- lapply(names(P), function(id) run_pop(id, P[[id]][[1]], P[[id]][[2]]))
met <- do.call(rbind, lapply(res, `[[`, "met")); dif <- do.call(rbind, lapply(res, `[[`, "dif"))
write.csv(met, file.path(OUT, "LI27_6_model_performance.csv"), row.names = FALSE)
write.csv(dif, file.path(OUT, "LI27_7_paired_differences.csv"), row.names = FALSE)
s <- dif[dif$metric == "C", c("pop_id", "level", "A", "B", "diff_corrected", "ci_lo", "ci_hi")]
s[, 5:7] <- round(s[, 5:7], 3); print(s[s$level == "L4", ])
write.csv(s, file.path(OUT, "LI27_8_summary_C.csv"), row.names = FALSE)
cm <- met[, c("pop_id", "level", "model_core", "n", "deaths", "C_corrected", "IPA_corrected")]
write.csv(cm, file.path(OUT, "LI27_9_C_by_model.csv"), row.names = FALSE)
cat("done\n")
