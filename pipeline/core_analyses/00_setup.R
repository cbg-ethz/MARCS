# Paths resolved relative to MARCS_ROOT (repository root).
MARCS_ROOT <- Sys.getenv("MARCS_ROOT", unset = "")
if (!nzchar(MARCS_ROOT)) {
  wd <- normalizePath(getwd(), mustWork=TRUE)
  while (!file.exists(file.path(wd,"MARCS_REPOSITORY")) && dirname(wd)!=wd) wd <- dirname(wd)
  if (!file.exists(file.path(wd,"MARCS_REPOSITORY"))) stop("Run from code_github or set MARCS_ROOT")
  MARCS_ROOT <- wd
}
MARCS_ROOT <- normalizePath(MARCS_ROOT, mustWork=TRUE)
#!/usr/bin/env Rscript
# =============================================================================
# 00_setup.R  —  shared setup for the 2-3 Nov 2026 MARCS analyses (agents A and B)
#
# Source this at the top of every analysis script:
#   source(file.path(MARCS_ROOT, "pipeline/core_analyses/00_setup.R"))
#
# Provides
#   PATHS                 list of absolute paths (publication folder, outputs)
#   master                the frozen cohort: 7,180 rows, one per patient, with
#                         derived columns documented below
#   CLASS_LEVELS          the 9 paper class names, in the paper's order
#   CLASS_SHORT           short labels (same order) for tables/figures
#   subsets               named list of the fixed analysis subsets (see below)
#   helper functions      cox_lrt(), boot_cindex(), km_summary(), freeze(), ...
#
# Derived columns added to `master`
#   cohort        Tazi / Bernard / Kewan  (source cohort; Tazi = IDs starting "PD",
#                 Bernard = IDs present in data/IPSSM_df_clinical.tsv, Kewan = CCF)
#   class         factor, 9 levels, paper names in paper order (from MARCS_class)
#   class_short   factor, short labels, same order
#   in_3scores    TRUE for the 352 Tazi patients in data/patients_3scores.csv
#                 (the ELN2024 less-intensive-scored patients)
#   TG            Table-1 treatment coding (Intensive / Non-Intensive / Untreated / NA):
#                 master$TreatmentGroup with the 352 in_3scores patients moved from
#                 Intensive to Non-Intensive  ->  3,460 / 732 / 1,515 / 1,473
#   eln_eligible  grepl("^PD", ID) | WHO_2016_preferred starts with "AML"
#                 (= ELN_risk_eligible in scripts/generate_figures.R)  n = 3,663
#   use_eln2024   eln_eligible & in_3scores & is_AML_flag                n = 324
#   eln2022_proxy_all   ELN2022 rule-based proxy recomputed from the binary
#                 features for ALL patients (generate_figures.R::eln2022_proxy)
#   eln2022_fig4  ELN2022 category used by old Fig 4 / new Supp Fig 9:
#                 eln2022_proxy_all on eln_eligible & !in_3scores (n = 3,311)
#   eln2022_table1 ELN2022 category used by Table 1: RiskStrat_final on the same
#                 3,311 patients (differs from eln2022_fig4 for 94 non-AML-flagged
#                 Tazi patients whose RiskStrat_final takes the matrix label)
#   eln2022_s6    ELN2022 category used by Supplementary Table S6 (n = 3,217):
#                 ELN2022_plot on eln_eligible & !in_3scores & is_AML_flag
#   ipssm_cat     IPSS-M 6-level factor (IPSSM_risk), ordered Very-Low ... Very-High
#   ipssm_set     "Bernard2201" / "Ext2902" / NA  — membership in the two IPSS-M
#                 added-value sets of the 27 Oct analysis (B_run_analysis.R):
#                 !is_AML_flag & !is.na(IPSSM_risk) & !is.na(IPSSM_score);
#                 Bernard2201 additionally restricts to source_dataset ==
#                 "Bernard_IWG-PM_MDS;IPSSM_df_clinical"
#   pooled_risk   RiskStrat_final as a 12-level factor, NA for IPSSM_NA (n = 7,140):
#                 the pooled 8-df "any annotation" covariate of the old Supp Fig 10/12
#   n_drivers     number of mutated genes among the 32 class-learning genes
#   n_cyto        number of positive cytogenetic features among the 12 lesions
# =============================================================================

suppressPackageStartupMessages({
  library(survminer)
  library(survival)
  library(dplyr)
  library(tidyr)
  library(readr)
  library(jsonlite)
})

PATHS <- list(
  pub      = file.path(MARCS_ROOT, "pipeline"),
  out      = file.path(MARCS_ROOT, "pipeline/core_analyses"),
  tables   = file.path(MARCS_ROOT, "pipeline/core_analyses/tables"),
  figures  = file.path(MARCS_ROOT, "pipeline/core_analyses/figures"),
  frozen   = file.path(MARCS_ROOT, "pipeline/core_analyses/frozen_numbers.json"),
  rev27    = file.path(MARCS_ROOT, "pipeline/model_diagnostics")
)
PATHS$master_csv <- file.path(MARCS_ROOT, "data/curated/MARCS_master_patient_table_7180.csv")
PATHS$three_scores <- file.path(MARCS_ROOT, "data/source/patients_3scores.csv")
PATHS$ipssm_clin  <- file.path(MARCS_ROOT, "data/source/IPSSM_df_clinical.tsv")
PATHS$raw_values  <- file.path(MARCS_ROOT, "data/source/raw_values.csv")
PATHS$val_dir     <- file.path(MARCS_ROOT, "data/source/validation")
PATHS$val_assign  <- file.path(MARCS_ROOT, "data/validation_assignments/validation_cluster_assignments.csv")
PATHS$may_tables  <- file.path(MARCS_ROOT, "data/curated")
for (p in c(PATHS$out, PATHS$tables, PATHS$figures)) dir.create(p, showWarnings = FALSE, recursive = TRUE)

# -----------------------------------------------------------------------------
# Class names (paper order) — from scripts/generate_figures.R cluster_levels9
# -----------------------------------------------------------------------------
CLASS_LEVELS <- c(
  "TP53-complex",
  "RUNX1/BCOR high-blast",
  "spliceosome–chromatin myelodysplasia-related",
  "U2AF1/ASXL1 dysplastic",
  "NPM1-mutant AML",
  "oligomutated MDS/AML",
  "rearrangement-defined AML",
  "low-blast myelodysplastic/CMML-like",
  "SF3B1-dominant low-blast MDS"
)
CLASS_SHORT <- c("TP53-complex", "RUNX1/BCOR", "Spliceosome-chromatin", "U2AF1/ASXL1",
                 "NPM1-mutant AML", "Oligomutated", "Rearrangement-defined AML",
                 "CMML-like", "SF3B1-dominant")
names(CLASS_SHORT) <- CLASS_LEVELS
# ClusterNum -> class name (generate_figures.R cluster_map9)
CLUSTER_MAP9 <- c("rearrangement-defined AML", "low-blast myelodysplastic/CMML-like",
                  "spliceosome–chromatin myelodysplasia-related", "U2AF1/ASXL1 dysplastic",
                  "NPM1-mutant AML", "SF3B1-dominant low-blast MDS", "TP53-complex",
                  "oligomutated MDS/AML", "RUNX1/BCOR high-blast")
CLASS_PALETTE <- c("#2f0000", "#9B2226", "#BB3E03", "#CA6702", "#B08B57", "#EE9B00",
                   "#E9D8A6", "#0A9396", "#005F73")
names(CLASS_PALETTE) <- CLASS_LEVELS

GENES32 <- c("ASXL1","BCOR","CBL","CUX1","DNMT3A","ETV6","EZH2","GATA2","GNAS","IDH1","IDH2",
             "JAK2","KIT","KRAS","MPL","NF1","NPM1","NRAS","PHF6","PTPN11","RAD21","RUNX1",
             "SF3B1","SRSF2","STAG2","TET2","TP53","U2AF1","WT1","ZRSR2","CEBPA","FLT3")
CYTO12 <- c("X.8","complex","X.17","X.5","X.7","inv.16.","inv.3.","t.6.9.","t.8.21.",
            "t.9.11.","t.9.22.","t.v.11.")   # make.names() versions of the matrix columns

# -----------------------------------------------------------------------------
# Read the frozen cohort
# -----------------------------------------------------------------------------
master <- read.csv(PATHS$master_csv, stringsAsFactors = FALSE, check.names = TRUE)
stopifnot(nrow(master) == 7180, !any(duplicated(master$ID)))
stopifnot(identical(unname(CLUSTER_MAP9[master$ClusterNum]), master$MARCS_class))

master$class <- factor(master$MARCS_class, levels = CLASS_LEVELS)
stopifnot(!any(is.na(master$class)))
master$class_short <- factor(unname(CLASS_SHORT[as.character(master$class)]), levels = unname(CLASS_SHORT))

# Source cohort
clin_ids <- read.delim(PATHS$ipssm_clin, stringsAsFactors = FALSE)$ID
master$cohort <- ifelse(grepl("^PD", master$ID), "Tazi",
                 ifelse(master$source_dataset == "CCF", "Kewan",
                 ifelse(master$ID %in% clin_ids, "Bernard", NA_character_)))
stopifnot(!any(is.na(master$cohort)))
master$cohort <- factor(master$cohort, levels = c("Tazi", "Bernard", "Kewan"))
stopifnot(all(table(master$cohort) == c(3542, 2281, 1357)))

# Treatment: Table-1 coding (the 352 ELN2024-scored Tazi patients -> Non-Intensive)
three <- read.csv(PATHS$three_scores, stringsAsFactors = FALSE)
master$in_3scores <- master$ID %in% three$ID
stopifnot(sum(master$in_3scores) == 352)
master$TG <- as.character(master$TreatmentGroup)
master$TG[master$in_3scores] <- "Non-Intensive"
master$TG <- factor(master$TG, levels = c("Intensive", "Non-Intensive", "Untreated"))
stopifnot(all(table(master$TG, useNA = "always") == c(3460, 732, 1515, 1473)))

# Survival
master$OS_YEARS  <- as.numeric(master$OS_YEARS)
master$OS_STATUS <- as.integer(master$OS_STATUS)
stopifnot(!any(is.na(master$OS_YEARS)), all(master$OS_STATUS %in% 0:1))
master$PFS_YEARS  <- as.numeric(master$PFS_YEARS)
master$PFS_STATUS <- as.integer(master$PFS_STATUS)
stopifnot(sum(!is.na(master$PFS_YEARS)) == 2281, all(master$cohort[!is.na(master$PFS_YEARS)] == "Bernard"))

# Sex / age
master$SEX <- factor(master$SEX, levels = c("F", "M"))
master$AGE <- as.numeric(master$AGE)

# Driver counts
for (g in GENES32) master[[g]] <- suppressWarnings(as.integer(master[[g]]))
for (g in CYTO12)  master[[g]] <- suppressWarnings(as.integer(master[[g]]))
# CEBPA is coded 0/1/2 in the model input (2 = second level, 121 patients); the model uses the 3-level
# feature, but every descriptive count (carriers, driver counts) must treat CEBPA as present/absent.
# Fix applied 3 Nov 2026 after audit: earlier sums counted CEBPA=2 twice.
master$CEBPA_level <- master$CEBPA
master$CEBPA <- as.integer(master$CEBPA > 0)
master$n_drivers <- rowSums(master[, GENES32], na.rm = TRUE)
master$n_cyto    <- rowSums(master[, CYTO12],  na.rm = TRUE)

# -----------------------------------------------------------------------------
# ELN2022 definitions
# -----------------------------------------------------------------------------
master$is_AML_flag <- as.logical(master$is_AML_flag)
master$eln_eligible <- grepl("^PD", master$ID) | grepl("^AML", master$WHO_2016_preferred)
stopifnot(sum(master$eln_eligible) == 3663)
master$use_eln2024 <- master$eln_eligible & master$in_3scores & master$is_AML_flag
stopifnot(sum(master$use_eln2024) == 324)

# Rule-based ELN2022 reconstruction (same logic as generate_figures.R::eln2022_proxy),
# applied to every patient (the Mac run computed it for all rows; the master table
# blanked it for non-AML-flagged patients).
g01 <- function(x) { x <- suppressWarnings(as.integer(x)); x[is.na(x)] <- 0L; x }
eln2022_proxy_fun <- function(df) {
  mrg <- c("ASXL1","BCOR","EZH2","RUNX1","SF3B1","SRSF2","STAG2","U2AF1","ZRSR2")
  has_mrg <- rowSums(sapply(mrg, function(g) g01(df[[g]]))) > 0
  fav_cbf_apl <- g01(df[["t.8.21."]]) == 1L | g01(df[["inv.16."]]) == 1L | g01(df[["t.15.17."]]) == 1L
  adv_struct  <- g01(df[["inv.3."]]) == 1L | g01(df[["t.6.9."]]) == 1L | g01(df[["t.v.11."]]) == 1L | g01(df[["t.9.22."]]) == 1L
  adv_cyto    <- g01(df[["complex"]]) == 1L | g01(df[["X.5"]]) == 1L | g01(df[["X.7"]]) == 1L | g01(df[["X.17"]]) == 1L
  adv_tp53    <- g01(df[["TP53"]]) == 1L
  fav_npm1    <- g01(df[["NPM1"]]) == 1L & g01(df[["FLT3"]]) != 1L
  # ELN2022 Table 6 hierarchy: adverse cytogenetics take precedence over NPM1 (footnote c); t(9;11) takes precedence
  # over concurrent adverse-risk gene mutations (footnote f); myelodysplasia-related gene mutations are not adverse
  # with a favourable-risk subtype, i.e. NPM1 without FLT3-ITD (footnote i)
  out <- rep(NA_character_, nrow(df))
  out[fav_cbf_apl] <- "ELN2022_favorable"
  out[is.na(out) & (adv_struct | adv_cyto)] <- "ELN2022_adverse"
  out[is.na(out) & g01(df[["t.9.11."]]) == 1L] <- "ELN2022_intermediate"
  out[is.na(out) & adv_tp53] <- "ELN2022_adverse"
  out[is.na(out) & fav_npm1] <- "ELN2022_favorable"
  out[is.na(out) & has_mrg] <- "ELN2022_adverse"
  out[is.na(out)] <- "ELN2022_intermediate"
  out
}
master$eln2022_proxy_all <- eln2022_proxy_fun(master)
# must reproduce the master's ELN2022_plot wherever that is non-missing
stopifnot(all(master$eln2022_proxy_all[!is.na(master$ELN2022_plot)] == master$ELN2022_plot[!is.na(master$ELN2022_plot)]))

ELN_LEVELS <- c("ELN2022_favorable", "ELN2022_intermediate", "ELN2022_adverse")
master$eln2022_fig4   <- factor(ifelse(master$eln_eligible & !master$in_3scores, master$eln2022_proxy_all, NA), levels = ELN_LEVELS)
master$eln2022_table1 <- factor(ifelse(master$eln_eligible & !master$in_3scores, master$RiskStrat_final, NA), levels = ELN_LEVELS)
master$eln2022_s6     <- factor(ifelse(master$eln_eligible & !master$in_3scores & master$is_AML_flag, master$ELN2022_plot, NA), levels = ELN_LEVELS)
stopifnot(sum(!is.na(master$eln2022_fig4)) == 3311, sum(!is.na(master$eln2022_table1)) == 3311,
          sum(!is.na(master$eln2022_s6)) == 3217)

# ELN2024 less-intensive categories (source file patients_3scores.csv, column ELN2024)
master$eln2024_cat <- factor(ifelse(master$in_3scores, paste0("ELN2024_", sub("favourable", "favorable", master$ELN2024_3scores)), NA),
                             levels = c("ELN2024_favorable", "ELN2024_intermediate", "ELN2024_adverse"))

# -----------------------------------------------------------------------------
# IPSS-M definitions
# -----------------------------------------------------------------------------
IPSSM_LEVELS <- c("IPSSM_Very-Low", "IPSSM_Low", "IPSSM_Moderate-Low", "IPSSM_Moderate-High", "IPSSM_High", "IPSSM_Very-High")
master$ipssm_cat <- factor(master$IPSSM_risk, levels = IPSSM_LEVELS)
master$IPSSM_score <- as.numeric(master$IPSSM_score)
ipssm_eval <- !master$is_AML_flag & !is.na(master$ipssm_cat) & !is.na(master$IPSSM_score)
master$ipssm_set <- ifelse(ipssm_eval & master$source_dataset == "Bernard_IWG-PM_MDS;IPSSM_df_clinical", "Bernard2201",
                    ifelse(ipssm_eval, "Ext2902_only", NA))
stopifnot(sum(master$ipssm_set == "Bernard2201", na.rm = TRUE) == 2201, sum(ipssm_eval) == 2902)
master$in_ipssm_2201 <- ipssm_eval & master$source_dataset == "Bernard_IWG-PM_MDS;IPSSM_df_clinical"
master$in_ipssm_2902 <- ipssm_eval
# Bernard matrix IPSS-M (the 2,241 of old Fig 2A / Table 1 Bernard column)
master$ipssm_bernard_matrix <- factor(ifelse(grepl("^IPSSM_", master$ELN2022_IPSSM_matrix) & master$ELN2022_IPSSM_matrix != "IPSSM_NA",
                                             master$ELN2022_IPSSM_matrix, NA), levels = IPSSM_LEVELS)
stopifnot(sum(!is.na(master$ipssm_bernard_matrix)) == 2241)
# Table-1 IPSS-M: Bernard matrix category + Kewan non-ELN-eligible (3,477)
master$ipssm_table1 <- factor(ifelse(!is.na(master$ipssm_bernard_matrix), as.character(master$ipssm_bernard_matrix),
                              ifelse(master$cohort == "Kewan" & !master$eln_eligible, master$IPSSM_risk, NA)), levels = IPSSM_LEVELS)
stopifnot(sum(!is.na(master$ipssm_table1)) == 3477)

# Pooled "any annotation" covariate (old Supp Fig 10/12; main-text pooled model)
master$pooled_risk <- factor(ifelse(master$RiskStrat_final == "IPSSM_NA", NA, master$RiskStrat_final))
stopifnot(sum(!is.na(master$pooled_risk)) == 7140)

# -----------------------------------------------------------------------------
# Fixed subsets
# -----------------------------------------------------------------------------
subsets <- list(
  all            = master,
  aml_eln2022_s6 = master[!is.na(master$eln2022_s6), ],          # 3,217
  eln2022_3311   = master[!is.na(master$eln2022_fig4), ],        # 3,311
  eln2024_324    = master[master$use_eln2024, ],                 # 324
  mds_ipssm_2201 = master[master$in_ipssm_2201, ],               # 2,201
  mds_ipssm_2902 = master[master$in_ipssm_2902, ],               # 2,902
  pooled_7140    = master[!is.na(master$pooled_risk), ],         # 7,140
  bernard        = master[master$cohort == "Bernard", ],         # 2,281 (PFS)
  treated        = master[!is.na(master$TG), ]                   # 5,707
)

# -----------------------------------------------------------------------------
# Helpers
# -----------------------------------------------------------------------------
surv_os  <- function(df) Surv(df$OS_YEARS, df$OS_STATUS)
surv_pfs <- function(df) Surv(df$PFS_YEARS, df$PFS_STATUS)

# Nested Cox comparison: base vs base + add. Returns one-row data.frame.
cox_lrt <- function(df, base_rhs, add_rhs, time = "OS_YEARS", status = "OS_STATUS", label = "") {
  f0 <- as.formula(sprintf("Surv(%s, %s) ~ %s", time, status, base_rhs))
  f1 <- as.formula(sprintf("Surv(%s, %s) ~ %s + %s", time, status, base_rhs, add_rhs))
  vars <- unique(c(all.vars(f1)))
  d <- df[complete.cases(df[, vars, drop = FALSE]), , drop = FALSE]
  for (v in vars) if (is.factor(d[[v]])) d[[v]] <- droplevels(d[[v]])
  fit0 <- coxph(f0, data = d, ties = "efron")
  fit1 <- coxph(f1, data = d, ties = "efron")
  lr <- 2 * (fit1$loglik[2] - fit0$loglik[2])
  dfd <- length(coef(fit1)) - length(coef(fit0))
  c0 <- concordance(fit0); c1 <- concordance(fit1)
  data.frame(
    label = label, base = base_rhs, added = add_rhs,
    n = fit1$n, events = fit1$nevent,
    LRT_chisq = lr, LRT_df = dfd, LRT_p = pchisq(lr, dfd, lower.tail = FALSE),
    AIC_base = AIC(fit0), AIC_ext = AIC(fit1), delta_AIC = AIC(fit0) - AIC(fit1),
    c_base = c0$concordance, c_base_se = sqrt(c0$var),
    c_ext = c1$concordance, c_ext_se = sqrt(c1$var),
    delta_c = c1$concordance - c0$concordance,
    stringsAsFactors = FALSE
  )
}

# Apparent c-index of a Cox model (Harrell's C, Efron ties; survival::concordance)
cindex_apparent <- function(df, rhs, time = "OS_YEARS", status = "OS_STATUS") {
  f <- as.formula(sprintf("Surv(%s, %s) ~ %s", time, status, rhs))
  fit <- coxph(f, data = df, ties = "efron")
  cc <- concordance(fit)
  c(c = cc$concordance, se = sqrt(cc$var), n = fit$n, events = fit$nevent)
}

# Patient-level bootstrap of c-indices for several models on the same data and of
# all pairwise differences. models = named character vector of RHS formulas.
boot_cindex <- function(df, models, time = "OS_YEARS", status = "OS_STATUS", B = 1000, seed = 20261102, cores = 2) {
  vars <- unique(unlist(lapply(models, function(m) all.vars(as.formula(paste("~", m))))))
  d <- df[complete.cases(df[, c(time, status, vars), drop = FALSE]), , drop = FALSE]
  for (v in vars) if (is.factor(d[[v]])) d[[v]] <- droplevels(d[[v]])
  fits <- lapply(models, function(m) coxph(as.formula(sprintf("Surv(%s, %s) ~ %s", time, status, m)), data = d, ties = "efron"))
  app <- sapply(fits, function(f) concordance(f)$concordance)
  one <- function(b) {
    set.seed(seed + b)
    idx <- sample.int(nrow(d), replace = TRUE)
    db <- d[idx, , drop = FALSE]
    sapply(models, function(m) {
      f <- try(coxph(as.formula(sprintf("Surv(%s, %s) ~ %s", time, status, m)), data = db, ties = "efron"), silent = TRUE)
      if (inherits(f, "try-error")) return(NA_real_)
      concordance(f)$concordance
    })
  }
  bs <- parallel::mclapply(seq_len(B), one, mc.cores = cores)
  bs <- do.call(rbind, bs)
  colnames(bs) <- names(models)
  ci <- function(x) quantile(x, c(0.025, 0.975), na.rm = TRUE)
  out_c <- data.frame(model = names(models), rhs = unname(models), n = nrow(d), events = sum(d[[status]]),
                      c_apparent = unname(app),
                      c_boot_lo = apply(bs, 2, function(x) ci(x)[1]),
                      c_boot_hi = apply(bs, 2, function(x) ci(x)[2]),
                      c_boot_se = apply(bs, 2, sd, na.rm = TRUE), B = B, stringsAsFactors = FALSE)
  pairs <- if (length(models) >= 2) combn(names(models), 2, simplify = FALSE) else list()
  out_d <- if (length(pairs) == 0) NULL else do.call(rbind, lapply(pairs, function(p) {
    dlt <- bs[, p[2]] - bs[, p[1]]
    data.frame(model_a = p[1], model_b = p[2], n = nrow(d), events = sum(d[[status]]),
               delta_c_apparent = unname(app[p[2]] - app[p[1]]),
               delta_lo = unname(ci(dlt)[1]), delta_hi = unname(ci(dlt)[2]), delta_se = sd(dlt, na.rm = TRUE),
               p_boot_two_sided = 2 * min(mean(dlt <= 0, na.rm = TRUE), mean(dlt >= 0, na.rm = TRUE)),
               B = B, stringsAsFactors = FALSE)
  }))
  list(cindex = out_c, delta = out_d, boot = bs)
}

# K-fold cross-validated c-index (repeated), model refit in each training fold,
# concordance of out-of-fold linear predictors pooled across folds.
cv_cindex <- function(df, rhs, time = "OS_YEARS", status = "OS_STATUS", K = 10, repeats = 5, seed = 20261102) {
  f <- as.formula(sprintf("Surv(%s, %s) ~ %s", time, status, rhs))
  vars <- all.vars(f)
  d <- df[complete.cases(df[, vars, drop = FALSE]), , drop = FALSE]
  for (v in vars) if (is.factor(d[[v]])) d[[v]] <- droplevels(d[[v]])
  res <- sapply(seq_len(repeats), function(r) {
    set.seed(seed + r)
    fold <- sample(rep(seq_len(K), length.out = nrow(d)))
    lp <- rep(NA_real_, nrow(d))
    for (k in seq_len(K)) {
      tr <- d[fold != k, , drop = FALSE]; te <- d[fold == k, , drop = FALSE]
      fit <- coxph(f, data = tr, ties = "efron")
      lp[fold == k] <- predict(fit, newdata = te, type = "lp")
    }
    concordance(Surv(d[[time]], d[[status]]) ~ lp, reverse = TRUE)$concordance
  })
  data.frame(rhs = rhs, n = nrow(d), events = sum(d[[status]]), K = K, repeats = repeats,
             cv_c_mean = mean(res), cv_c_sd = sd(res), cv_c_min = min(res), cv_c_max = max(res), stringsAsFactors = FALSE)
}

# KM summary per group: n, events, median (95% CI), survival at fixed times (95% CI), RMST at tau
km_summary <- function(df, group, time = "OS_YEARS", status = "OS_STATUS", times = c(2, 5), tau = 5) {
  d <- df[!is.na(df[[group]]) & !is.na(df[[time]]) & !is.na(df[[status]]), , drop = FALSE]
  d$g <- droplevels(factor(d[[group]]))
  sf <- survfit(as.formula(sprintf("Surv(%s, %s) ~ g", time, status)), data = d)
  tb <- summary(sf, rmean = tau)$table
  if (is.null(dim(tb))) tb <- matrix(tb, nrow = 1, dimnames = list(levels(d$g), names(tb)))
  out <- data.frame(group = sub("^g=", "", rownames(tb)), n = tb[, "records"], events = tb[, "events"],
                    median = tb[, "median"], median_lo = tb[, "0.95LCL"], median_hi = tb[, "0.95UCL"],
                    rmest = tb[, "rmean"], rmest_se = tb[, "se(rmean)"], rmest_tau = tau, stringsAsFactors = FALSE)
  for (tt in times) {
    s <- summary(sf, times = tt, extend = TRUE)
    key <- sub("^g=", "", as.character(s$strata))
    out[[paste0("surv_", tt, "y")]]    <- s$surv[match(out$group, key)]
    out[[paste0("surv_", tt, "y_lo")]] <- s$lower[match(out$group, key)]
    out[[paste0("surv_", tt, "y_hi")]] <- s$upper[match(out$group, key)]
  }
  rownames(out) <- NULL
  out
}

# Log-rank P for a grouping (all groups present), returns list(p, chisq, df, n, events, groups)
logrank <- function(df, group, time = "OS_YEARS", status = "OS_STATUS", min_n = 0) {
  d <- df[!is.na(df[[group]]) & !is.na(df[[time]]) & !is.na(df[[status]]), , drop = FALSE]
  d$g <- droplevels(factor(d[[group]]))
  if (min_n > 0) { keep <- names(which(table(d$g) >= min_n)); d <- d[d$g %in% keep, , drop = FALSE]; d$g <- droplevels(d$g) }
  if (nlevels(d$g) < 2 || sum(d[[status]]) == 0) return(data.frame(n = nrow(d), events = sum(d[[status]]), k = nlevels(d$g), chisq = NA, df = NA, p = NA, groups = paste(levels(d$g), collapse = "; ")))
  sd <- survdiff(as.formula(sprintf("Surv(%s, %s) ~ g", time, status)), data = d)
  data.frame(n = nrow(d), events = sum(d[[status]]), k = nlevels(d$g), chisq = sd$chisq, df = length(sd$n) - 1,
             p = pchisq(sd$chisq, length(sd$n) - 1, lower.tail = FALSE), groups = paste(levels(d$g), collapse = "; "), stringsAsFactors = FALSE)
}

# Reverse Kaplan-Meier median follow-up
reverse_km_followup <- function(df, time = "OS_YEARS", status = "OS_STATUS") {
  sf <- survfit(Surv(df[[time]], 1 - df[[status]]) ~ 1)
  tb <- summary(sf)$table
  c(n = unname(tb["records"]), median_fu = unname(tb["median"]), lo = unname(tb["0.95LCL"]), hi = unname(tb["0.95UCL"]))
}

# Proportional-hazards check (scaled Schoenfeld residuals)
ph_check <- function(fit, label = "") {
  z <- cox.zph(fit, transform = "km", global = TRUE)
  tb <- as.data.frame(z$table)
  data.frame(model = label, term = rownames(tb), chisq = tb$chisq, df = tb$df, p = tb$p, stringsAsFactors = FALSE)
}

# Holm adjustment helper that keeps NA
holm_na <- function(p) { out <- rep(NA_real_, length(p)); ok <- !is.na(p); out[ok] <- p.adjust(p[ok], "holm"); out }

# Frozen-numbers JSON (read-modify-write so that both agents can append)
freeze <- function(key, value, n = NA, events = NA, subset = "", script = "", note = "") {
  cur <- list()
  if (file.exists(PATHS$frozen)) {
    txt <- paste(readLines(PATHS$frozen, warn = FALSE), collapse = "\n")
    if (nzchar(trimws(txt))) cur <- jsonlite::fromJSON(txt, simplifyVector = FALSE)
  }
  nz <- function(x) { x <- unname(x); if (length(x) == 1 && is.na(x)) NA_real_ else x }   # NA -> JSON null (not {})
  cur[[key]] <- list(value = nz(value), n = nz(n), events = nz(events), subset = subset, script = script, note = note)
  writeLines(jsonlite::toJSON(cur, auto_unbox = TRUE, pretty = TRUE, digits = NA, na = "null"), PATHS$frozen)
  invisible(cur)
}

write_tbl <- function(df, name) {
  write_csv(df, file.path(PATHS$tables, name))
  invisible(df)
}

fmt_p <- function(p) ifelse(is.na(p), "NA", ifelse(p < 1e-4, formatC(p, format = "e", digits = 1), formatC(p, format = "g", digits = 2)))

message(sprintf("00_setup.R: master n=%d; TG %s; ELN2022 S6 n=%d, Fig4/Table1 n=%d; IPSS-M 2201/2902 ok; pooled n=%d",
                nrow(master), paste(table(master$TG, useNA = "always"), collapse = "/"),
                nrow(subsets$aml_eln2022_s6), nrow(subsets$eln2022_3311), nrow(subsets$pooled_7140)))
