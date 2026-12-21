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
# D16_items12_30_31_provenance.R — items 12/30 (provenance of the 352 ELN2024-scored patients; Bayer validation-cohort overlap and tuning),
#   item 31 (endpoint variables, time zero, HSCT, missing treatment), item 8 (k-selection evidence pointers; numbers in D_k_selection.csv)
source(file.path(MARCS_ROOT, "pipeline/class_analyses/C0v3_setup_labels.R")); source(file.path(MARCS_ROOT, "pipeline/class_analyses/D_helpers.R"))
S <- "D16_items12_30_31_provenance.R"; m <- master
# ---- 352 ----
p3 <- read.csv(PATHS$three_scores, stringsAsFactors = FALSE); tzf <- taz_src
mm <- m[match(p3$ID, m$ID), ]; t3 <- tzf[match(p3$ID, tzf$ID), ]
lit <- unlist(readRDS(file.path(MARCS_ROOT, "data/source/list_intensively_treated.rds")))
others <- m[m$cohort == "Tazi" & !m$in_3scores, ]
num <- function(x) as.integer(gsub("\\D", "", x))
prov <- data.frame(check = c("rows in patients_3scores.csv", "duplicated IDs", "IDs in the 7,180 master", "master cohort = Tazi (PD ID prefix)", "IDs in Tazi_NCRIUK_AML.csv (NCRI-UK part of the Tazi release)",
    "age identical to Tazi_NCRIUK_AML.csv age", "OS status identical to master", "OS time: patients_3scores OS / master OS_YEARS (ratio, all 352)", "gene calls identical to master (32 genes; CEBPA as 0/1/2)",
    "in list_intensively_treated.rds (1,755 IDs)", "other Tazi patients in list_intensively_treated.rds", "median age (master), 352", "median age, other Tazi-NCRI", "median age, other Tazi (non-NCRI)",
    "ID numeric range, 352", "ID numeric range, other Tazi-NCRI", "Tazi_NCRIUK 'secondary' 1/2/3 among the 352", "patients_3scores Treatment values", "is_AML_flag TRUE / FALSE"),
  value = c(nrow(p3), sum(duplicated(p3$ID)), sum(p3$ID %in% m$ID), sum(mm$cohort == "Tazi"), sum(p3$ID %in% tzf$ID),
    sum(abs(t3$age - mm$AGE) < 0.01, na.rm = TRUE), sum(p3$OS_STATUS == mm$OS_STATUS), paste(range(round(p3$OS / mm$OS_YEARS, 3), na.rm = TRUE), collapse = "-"),
    sum(rowSums(as.matrix(p3[, GENES32]) != as.matrix(mm[, c(setdiff(GENES32, "CEBPA"), "CEBPA_level")][, GENES32 %>% { ifelse(. == "CEBPA", "CEBPA_level", .) }])) == 0),
    sum(p3$ID %in% lit), sum(others$ID %in% lit), median(mm$AGE), median(others$AGE[others$in_Tazi_NCRIUK_AML]), median(others$AGE[!others$in_Tazi_NCRIUK_AML]),
    paste(range(num(p3$ID)), collapse = "-"), paste(range(num(others$ID[others$in_Tazi_NCRIUK_AML])), collapse = "-"), paste(table(factor(t3$secondary, 1:3)), collapse = "/"),
    paste(names(table(p3$Treatment)), table(p3$Treatment), collapse = "; "), paste(sum(mm$is_AML_flag), sum(!mm$is_AML_flag), sep = " / ")))
write_tbl(prov, "D16_item12_30_provenance_352.csv")
# treatment coding of the Tazi cohort: who is in the intensive list?
tz <- m[m$cohort == "Tazi", ]; tz$sub <- ifelse(tz$in_3scores, "352 ELN2024-scored", ifelse(tz$in_Tazi_NCRIUK_AML, "other Tazi-NCRI", "Tazi non-NCRI"))
write_tbl(tz %>% count(sub, in_intensive_list = ID %in% lit, TreatmentGroup_master = TreatmentGroup, TG_table1 = TG), "D16_item12_Tazi_treatment_sources.csv")
# ---- Bayer validation cohort ----
V <- PATHS$val_dir; av <- readRDS(file.path(V, "aml_data.rds"))
rv <- read.csv(PATHS$raw_values, check.names = FALSE, stringsAsFactors = FALSE)
rv$cohort <- ifelse(grepl("^PD", rv$ID), "Tazi", ifelse(grepl("^CCF", rv$ID), "Kewan", "IWG-PM"))
g <- intersect(intersect(names(av), names(rv)), GENES32)
key_c <- function(age, hb, plt, wbc, bm) paste(round(age), round(hb, 1), round(plt), round(wbc, 1), round(bm))
kd <- key_c(as.numeric(rv$AGE), as.numeric(rv$HB), as.numeric(rv$PLT), as.numeric(rv$WBC), as.numeric(rv$BM_BLASTS)); kv <- key_c(av$age, av$PB_HGB, av$PB_PLT, av$PB_WBC, av$BM_Blast)
kgd <- apply(as.matrix(rv[, g]) > 0, 1, function(r) paste(as.integer(r), collapse = "")); kgv <- apply(as.matrix(av[, g]) > 0, 1, function(r) paste(as.integer(r), collapse = ""))
ex_full <- sum(paste(kv, kgv) %in% paste(kd, kgd)); ex_clin <- sum(kv %in% kd); ex_cnt <- sum(paste(round(av$PB_HGB, 1), round(av$PB_PLT), round(av$PB_WBC, 1)) %in% paste(round(as.numeric(rv$HB), 1), round(as.numeric(rv$PLT)), round(as.numeric(rv$WBC), 1)))
hit <- which(paste(kv, kgv) %in% paste(kd, kgd))
ov <- data.frame(check = c("validation patients (aml_data.rds)", "ID namespace", "discovery ID namespaces", sprintf("genes shared for matching (%d)", length(g)),
    "exact match: age + Hb + PLT + WBC + BM blasts + shared-gene profile (vs 7,480 raw_values incl. excluded)", "exact match: age + Hb + PLT + WBC + BM blasts", "exact match: Hb + PLT + WBC only",
    "validation used in model fitting / chi-edgepf tuning", "chi / edge penalty source"),
  value = c(nrow(av), "UPI 'MDA<n>' (MD Anderson)", "Tazi 'PD<n>'; IWG-PM 'E-H-'/'I-H-' anonymised; Kewan 'CCF_<n>'", paste(g, collapse = " "), ex_full, ex_clin, ex_cnt,
    "no: validate_marcs_external.R assigns with the trained marcs_9k.rds (fixed bdepar chi 0.5, edgepf 8); BIC grid (local/BIC_AIC/totIC*.rds) computed on the discovery matrix",
    "BIC_AIC/BIC*.R read totIC*.rds = fits of the discovery matrix only (APL/del(5q) filtered version = 7,180 rows)"))
write_tbl(ov, "D16_item30_validation_overlap.csv")
if (length(hit)) write_tbl(data.frame(UPI = av$UPI[hit], key = kv[hit], discovery_ID = rv$ID[match(paste(kv, kgv)[hit], paste(kd, kgd))]), "D16_item30_validation_exact_matches.csv")
# IWG-PM contributing centres cannot be checked: no site variable in IPSSM_df_clinical / Bernard_IWG-PM_MDS (columns listed)
# ---- item 31 ----
b <- m[isB, ]
ep <- data.frame(item = c("AML transformation event", "AML transformation time", "LFS event / time", "death without AML", "OS", "consistency: LFS status = max(OS status, PFS status)",
    "consistency: AML patients PFS time <= OS time", "time zero (all cohorts)", "HSCT handling in source", "patients without treatment data", "IWG-PM missing treatment group (116): composition"),
  value = c("IPSSM_df_clinical.tsv PFS_STATUS == 1 (360)", "IPSSM_df_clinical.tsv PFS_YEARS", "IPSSM_df_clinical.tsv LFS_STATUS / LFS_YEARS (1,173 events)", "LFS_STATUS == 1 & PFS_STATUS == 0 (813); time LFS_YEARS",
    "OS_YEARS / OS_STATUS (master; IWG-PM = IPSSM_df_clinical)", sprintf("%d of %d", sum(b$LFS_STATUS == pmax(b$OS_STATUS, b$PFS_STATUS)), nrow(b)),
    sprintf("%d of %d", sum(b$PFS_YEARS[b$PFS_STATUS == 1] <= b$OS_YEARS[b$PFS_STATUS == 1] + 1e-9), sum(b$PFS_STATUS == 1)),
    "not stated in any release file (no date variables; times only). Source publications: IWG-PM (Bernard 2022) and Tazi (2022) - to be quoted from the papers, not derivable here",
    sprintf("not censored: %d transplanted (%d with date); 0 censored at the HSCT date; follow-up continues after HSCT", sum(b$iwg_transplant %in% 1), sum(!is.na(b$hsct_years))),
    sprintf("%d (Kewan %d all; IWG-PM %d; Tazi %d): complete-case exclusion in every model with treatment; models without treatment use all patients", sum(is.na(m$TG)), sum(is.na(m$TG) & m$cohort == "Kewan"), sum(is.na(m$TG) & isB), sum(is.na(m$TG) & m$cohort == "Tazi")),
    sprintf("lenalidomide only %d; HMA + lenalidomide %d; transplant only %d; none %d", sum(is.na(b$TG) & b$iwg_lenalidomid %in% 1 & b$iwg_hma %in% 0), sum(is.na(b$TG) & b$iwg_lenalidomid %in% 1 & b$iwg_hma %in% 1),
            sum(is.na(b$TG) & b$iwg_transplant %in% 1 & b$iwg_lenalidomid %in% 0), sum(is.na(b$TG) & rowSums(cbind(b$iwg_hma, b$iwg_lenalidomid, b$iwg_chemotherapy, b$iwg_transplant)) == 0))))
write_tbl(ep, "D16_item31_endpoint_definitions.csv")
print(prov); print(tz %>% count(sub, in_intensive_list = ID %in% lit, TG)); print(ov); print(ep)
