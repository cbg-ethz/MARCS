#!/usr/bin/env Rscript
# 13_score_vs_MARCS.R — is MARCS better than the established risk scores in any situation?
# Head-to-head: MARCS (9 classes) versus IPSS-M (continuous score, linear and spline; six categories), ELN2022 (three categories;
# ordinal trend) and ELN2024 for less-intensive therapy (three categories; ordinal), on the same patients, then with
# increasing adjustment:
#   L0 none | L1 age | L2 age+sex | L3 age+sex+marrow blasts | L4 age+sex+blasts+Hb+log platelets+log WBC
# At every level: MARCS vs score (does MARCS replace the score?) and MARCS+score vs score (does MARCS add to it?).
# Metrics: optimism-corrected Harrell's C and IPA at tau years (Harrell bootstrap, B resamples), paired differences with
# shifted-percentile 95% intervals, AIC. Age as a natural spline (3 df). In pooled populations a cohort term enters every model.
# Paths (run from analyses/risk_score_comparison; defaults point into this repository)
ROOT <- Sys.getenv("SCORECOMP_ROOT", "."); setwd(ROOT)
TAXCOMP <- Sys.getenv("TAXCOMP_DIR", "../taxonomy_comparison")          # compare_engine.R, Tazi and Kewan assignments
MASTER <- Sys.getenv("MARCS_MASTER", "../../data/curated/master_v3.csv")    # frozen MARCS master table (7,180 patients)
B <- as.integer(Sys.getenv("TAXCOMP_B", "200"))   # 500 used for E1, E2, E3, E5, E9, M7, M7b (run_risk_score_comparison.sh)
ONLY <- Sys.getenv("TAXCOMP_ONLY", "")          # comma-separated population ids, for partial reruns
source(file.path(TAXCOMP, "code/R/compare_engine.R"))
suppressPackageStartupMessages(library(splines))
OUT <- "results/score_vs_MARCS"; dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

m <- read.csv(MASTER, stringsAsFactors = FALSE, na.strings = c("", "NA"))
tz <- read.csv(file.path(TAXCOMP, "data/tazi_marcs_assignments.csv"), stringsAsFactors = FALSE, na.strings = c("", "NA"))[, c("ID", "WHO22s")]
kw <- read.csv(file.path(TAXCOMP, "data/kewan_marcs_assignments.csv"), stringsAsFactors = FALSE, na.strings = c("", "NA"))[, c("ID", "WHO_v3_MDS")]
stopifnot(all(tz$WHO22s == m$WHO22s[match(tz$ID, m$ID)], na.rm = TRUE))   # master already carries WHO22s (same values as the Tazi file)
m <- merge(m, kw, by = "ID", all.x = TRUE)
m$SEXm <- as.integer(m$SEX == "M")
m$lPLT <- log(pmax(m$PLT, 1)); m$lWBC <- log(pmax(m$WBC, 0.1))
m$MARCS <- m$MARCS_class
ipssm_lv <- c("IPSSM_Very-Low", "IPSSM_Low", "IPSSM_Moderate-Low", "IPSSM_Moderate-High", "IPSSM_High", "IPSSM_Very-High")
m$IPSSMcat <- factor(m$ipssm_cat, levels = ipssm_lv)
m$ELN22cat <- factor(m$eln2022_s6, levels = c("ELN2022_favorable", "ELN2022_intermediate", "ELN2022_adverse"))
m$ELN22ord <- as.integer(m$ELN22cat)
m$ELN24cat <- factor(m$eln2024_cat, levels = c("ELN2024_favorable", "ELN2024_intermediate", "ELN2024_adverse"))
m$ELN24ord <- as.integer(m$ELN24cat)
m$ELN24Pcat <- factor(m$ELN2024LI_proxy, levels = c("Favorable", "Intermediate", "Adverse"))
m$ELN24Pord <- as.integer(m$ELN24Pcat)
GEN <- c("AML-NPM1", "AML-RUNX1::RUNX1T1", "AML-CBFB::MYH11", "AML-KMT2A", "AML-MECOM", "AML-DEK::NUP214")

LEVELS <- list(L0 = character(0), L1 = "ns(AGE, df = 3)", L2 = c("ns(AGE, df = 3)", "SEXm"),
               L3 = c("ns(AGE, df = 3)", "SEXm", "BM_BLASTS"), L4 = c("ns(AGE, df = 3)", "SEXm", "BM_BLASTS", "HB", "lPLT", "lWBC"))
LEVEL_LABEL <- c(L0 = "none", L1 = "age", L2 = "age+sex", L3 = "age+sex+blasts", L4 = "age+sex+blasts+counts")

# score families: named vector of model terms for each version of the score
FAM <- list(
  IPSSM = c("IPSS-M continuous" = "IPSSM_score", "IPSS-M continuous (spline)" = "ns(IPSSM_score, df = 3)", "IPSS-M categories" = "IPSSMcatf"),
  ELN2022 = c("ELN2022 categories" = "ELN22catf", "ELN2022 ordinal" = "ELN22ord"),
  ELN2024 = c("ELN2024 categories" = "ELN24catf", "ELN2024 ordinal" = "ELN24ord"),
  ELN2024proxy = c("ELN2024 (proxy) categories" = "ELN24Pcatf", "ELN2024 (proxy) ordinal" = "ELN24Pord"))
CATCOL <- c(IPSSM = "IPSSMcat", ELN2022 = "ELN22cat", ELN2024 = "ELN24cat", ELN2024proxy = "ELN24Pcat")

run_one <- function(id, label, d, fam, time = "OS_YEARS", status = "OS_STATUS", tau = 5, extra = character(0)) {
  d <- d[!is.na(d[[time]]) & !is.na(d[[status]]) & !is.na(d$MARCS), ]
  need <- c("AGE", "SEXm", "BM_BLASTS", "HB", "lPLT", "lWBC", if (fam == "IPSSM") "IPSSM_score" else CATCOL[[fam]])
  d <- d[complete.cases(d[, need]), ]
  extra <- extra[vapply(extra, function(v) length(unique(d[[v]])) > 1, logical(1))]
  pm <- pool_rare(d$MARCS, d[[time]], d[[status]]); d$MARCSf <- relevel(factor(pm$x), names(which.max(table(pm$x))))
  sc <- FAM[[fam]]
  cc <- CATCOL[[fam]]; pc <- pool_rare(d[[cc]], d[[time]], d[[status]])
  d[[paste0(cc, "f")]] <- relevel(factor(pc$x), names(which.max(table(pc$x))))
  # drop score versions without variation (e.g. a subgroup inside one category)
  nlev <- length(unique(d[[cc]]))
  if (nlev < 2) sc <- sc[0]
  if (fam == "IPSSM" && nlev >= 2 && length(unique(d$IPSSM_score)) < 10) sc <- sc[names(sc) != "IPSS-M continuous (spline)"]
  models <- list(); pairs <- list()
  for (L in names(LEVELS)) {
    adj <- c(extra, LEVELS[[L]]); tag <- function(x) paste0(x, " | ", L)
    models[[tag("base")]] <- adj
    models[[tag("MARCS")]] <- c("MARCSf", adj)
    pairs[[length(pairs) + 1]] <- c(tag("MARCS"), tag("base"))
    for (s in names(sc)) {
      models[[tag(s)]] <- c(sc[[s]], adj)
      models[[tag(paste("MARCS +", s))]] <- c("MARCSf", sc[[s]], adj)
      pairs[[length(pairs) + 1]] <- c(tag("MARCS"), tag(s))
      pairs[[length(pairs) + 1]] <- c(tag(paste("MARCS +", s)), tag(s))
    }
  }
  # L0 base has no terms unless a cohort term is present: keep it (C = 0.5) for the MARCS-vs-nothing pair
  r <- compare_models(d, models, time = time, status = status, tau = tau, B = B, pairs = pairs)
  lr <- do.call(rbind, lapply(names(LEVELS), function(L) { adj <- c(extra, LEVELS[[L]])
    do.call(rbind, c(list(lrt_nested(d, adj, c("MARCSf", adj), label = paste("MARCS added to", L))),
      lapply(names(sc), function(s) lrt_nested(d, c(sc[[s]], adj), c("MARCSf", sc[[s]], adj), label = paste0("MARCS added to ", s, " | ", L))))) }))
  split <- function(x) { p <- do.call(rbind, strsplit(x, " | ", fixed = TRUE)); data.frame(model_core = p[, 1], level = p[, 2]) }
  met <- cbind(pop_id = id, population = label, family = fam, endpoint = sub("_YEARS", "", time), split(r$metrics$model), r$metrics)
  dif <- cbind(pop_id = id, population = label, family = fam, endpoint = sub("_YEARS", "", time), level = split(r$diffs$model_A)$level,
               A = split(r$diffs$model_A)$model_core, B = split(r$diffs$model_B)$model_core, r$diffs)
  cat(sprintf("%-6s %-60s n=%d events=%d models=%d\n", id, label, nrow(d), sum(d[[status]]), length(models)))
  list(met = met, dif = dif, lrt = cbind(pop_id = id, population = label, lr), map = cbind(pop_id = id, population = label, pm$map))
}

ipm <- m[!is.na(m$IPSSM_score) & !is.na(m$IPSSMcat), ]
bern <- ipm[ipm$cohort == "Bernard", ]; kew <- ipm[ipm$cohort == "Kewan", ]
low <- ipm$IPSSMcat %in% ipssm_lv[1:3]
eln <- m[!is.na(m$ELN22cat) & m$cohort == "Tazi", ]
P <- list(
  # IPSS-M family
  M1 = list("IWG-PM cohort, OS", bern, "IPSSM"),
  M2 = list("IWG-PM cohort, leukaemia-free survival", bern, "IPSSM", "LFS_YEARS", "LFS_STATUS"),
  M3 = list("Kewan cohort, all, OS", kew, "IPSSM"),
  M4 = list("Kewan cohort, WHO 2022 MDS, OS", kew[kew$WHO_v3_MDS %in% TRUE, ], "IPSSM"),
  M5 = list("Pooled IPSS-M-scored (IWG-PM + Kewan), OS", ipm, "IPSSM", extra = "cohort"),
  M6 = list("Pooled, IPSS-M lower risk (VL-ML), OS", ipm[low, ], "IPSSM", extra = "cohort"),
  M7 = list("Pooled, IPSS-M higher risk (MH-VH), OS", ipm[!low, ], "IPSSM", extra = "cohort"),
  M7b = list("Pooled, IPSS-M higher risk (MH-VH), MDS only (Kewan secondary AML excluded), OS", ipm[!low & (ipm$cohort == "Bernard" | ipm$WHO_v3_MDS %in% TRUE), ], "IPSSM", extra = "cohort"),
  M8 = list("Pooled, marrow blasts <5%, OS", ipm[ipm$BM_BLASTS < 5, ], "IPSSM", extra = "cohort"),
  M9 = list("Pooled, marrow blasts 5-9%, OS", ipm[ipm$BM_BLASTS >= 5 & ipm$BM_BLASTS < 10, ], "IPSSM", extra = "cohort"),
  M10 = list("Pooled, marrow blasts 10-19%, OS", ipm[ipm$BM_BLASTS >= 10 & ipm$BM_BLASTS < 20, ], "IPSSM", extra = "cohort"),
  M11 = list("Kewan, marrow blasts >=20% (secondary AML), OS", kew[kew$BM_BLASTS >= 20, ], "IPSSM"),
  M12 = list("Pooled, age >=70, OS", ipm[ipm$AGE >= 70, ], "IPSSM", extra = "cohort"),
  M13 = list("Pooled, age <70, OS", ipm[ipm$AGE < 70, ], "IPSSM", extra = "cohort"),
  M14 = list("IWG-PM cohort, untreated, OS", bern[bern$TreatmentGroup %in% "Untreated", ], "IPSSM"),
  M15 = list("IWG-PM cohort, untreated, leukaemia-free survival", bern[bern$TreatmentGroup %in% "Untreated", ], "IPSSM", "LFS_YEARS", "LFS_STATUS"),
  M16 = list("IWG-PM cohort, lower risk, leukaemia-free survival", bern[bern$IPSSMcat %in% ipssm_lv[1:3], ], "IPSSM", "LFS_YEARS", "LFS_STATUS"),
  M17 = list("IWG-PM cohort, higher risk, leukaemia-free survival", bern[bern$IPSSMcat %in% ipssm_lv[4:6], ], "IPSSM", "LFS_YEARS", "LFS_STATUS"),
  # ELN2022 family (Tazi, intensively treated)
  E1 = list("Tazi ELN2022-scored, OS", eln, "ELN2022"),
  E2 = list("Tazi, blast-defined AML, OS", eln[!eln$WHO22s %in% GEN, ], "ELN2022"),
  E3 = list("Tazi, AML-MR, OS", eln[eln$WHO22s %in% "AML-MR", ], "ELN2022"),
  E4 = list("Tazi, genetically defined AML, OS", eln[eln$WHO22s %in% GEN, ], "ELN2022"),
  E5 = list("Tazi, age >=60, OS", eln[eln$AGE >= 60, ], "ELN2022"),
  E6 = list("Tazi, age <60, OS", eln[eln$AGE < 60, ], "ELN2022"),
  E7 = list("Tazi, ELN2022 favourable, OS", eln[eln$ELN22cat %in% "ELN2022_favorable", ], "ELN2022"),
  E8 = list("Tazi, ELN2022 intermediate, OS", eln[eln$ELN22cat %in% "ELN2022_intermediate", ], "ELN2022"),
  E9 = list("Tazi, ELN2022 adverse, OS", eln[eln$ELN22cat %in% "ELN2022_adverse", ], "ELN2022"),
  E10 = list("Tazi, marrow blasts 20-29%, OS", eln[eln$BM_BLASTS >= 20 & eln$BM_BLASTS < 30, ], "ELN2022"),
  # ELN2024 (less-intensive therapy)
  L1 = list("ELN2024-scored subset (n with published ELN2024), OS", m[!is.na(m$ELN24cat), ], "ELN2024"),
  L2 = list("Tazi ELN2022-scored, ELN2024 proxy (exploratory), OS", eln[!is.na(eln$ELN24Pcat), ], "ELN2024proxy"),
  L3 = list("Tazi, age >=60, ELN2024 proxy (exploratory), OS", eln[!is.na(eln$ELN24Pcat) & eln$AGE >= 60, ], "ELN2024proxy")
)
if (nzchar(ONLY)) P <- P[intersect(names(P), strsplit(ONLY, ",")[[1]])]
res <- lapply(names(P), function(id) { p <- P[[id]]
  a <- list(id = id, label = p[[1]], d = p[[2]], fam = p[[3]])
  if (length(p) >= 5 && is.character(p[[4]]) && grepl("YEARS", p[[4]])) { a$time <- p[[4]]; a$status <- p[[5]] }
  if (!is.null(p$extra)) a$extra <- p$extra
  if (nzchar(Sys.getenv("TAXCOMP_DEBUG"))) do.call(run_one, a) else tryCatch(do.call(run_one, a), error = function(e) { message(id, ": ", conditionMessage(e)); NULL }) })
res <- res[!sapply(res, is.null)]
sfx <- if (nzchar(ONLY)) paste0("_", gsub(",", "-", ONLY)) else ""
write.csv(do.call(rbind, lapply(res, `[[`, "met")), file.path(OUT, paste0("SV1_model_performance", sfx, ".csv")), row.names = FALSE)
write.csv(do.call(rbind, lapply(res, `[[`, "dif")), file.path(OUT, paste0("SV2_paired_differences", sfx, ".csv")), row.names = FALSE)
write.csv(do.call(rbind, lapply(res, `[[`, "lrt")), file.path(OUT, paste0("SV3_likelihood_ratio_tests", sfx, ".csv")), row.names = FALSE)
write.csv(do.call(rbind, lapply(res, `[[`, "map")), file.path(OUT, paste0("SV4_pooling_maps", sfx, ".csv")), row.names = FALSE)
cat("done\n")
