#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(stringr)
  library(tidyr)
})

script_args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", script_args, value = TRUE)
script_path <- if (length(file_arg) > 0) sub("^--file=", "", file_arg[1]) else NA_character_
root <- if (!is.na(script_path)) dirname(dirname(normalizePath(script_path))) else getwd()
if (!dir.exists(file.path(root, "data"))) root <- getwd()

data_dir <- file.path(root, "data")
out_dir <- file.path(root, "results", "tables")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

trim_chr <- function(x) {
  x <- as.character(x)
  x <- str_squish(x)
  x[x == ""] <- NA_character_
  x
}

as01 <- function(x) {
  y <- suppressWarnings(as.numeric(x))
  y[is.na(y)] <- 0
  as.integer(y > 0)
}

get01 <- function(df, col) {
  if (!col %in% names(df)) return(rep(0L, nrow(df)))
  as01(df[[col]])
}

assert_no_row_change <- function(before_n, after_n, label) {
  if (!identical(before_n, after_n)) {
    stop(sprintf("Row count changed after %s: before=%d after=%d", label, before_n, after_n))
  }
}

norm_eln_label <- function(x, prefix) {
  x <- trim_chr(x)
  x2 <- tolower(x)
  dplyr::case_when(
    is.na(x2) ~ NA_character_,
    str_detect(x2, "adverse") ~ paste0(prefix, "_adverse"),
    str_detect(x2, "intermediate") ~ paste0(prefix, "_intermediate"),
    str_detect(x2, "favo") ~ paste0(prefix, "_favorable"),
    TRUE ~ x
  )
}

norm_ipssm_label <- function(x) {
  x <- trim_chr(x)
  x2 <- tolower(str_replace_all(x, "[_\\-]+", " "))
  dplyr::case_when(
    is.na(x2) ~ NA_character_,
    str_detect(x2, "very\\s*low") ~ "IPSSM_Very-Low",
    str_detect(x2, "moderate\\s*low") ~ "IPSSM_Moderate-Low",
    str_detect(x2, "moderate\\s*high") ~ "IPSSM_Moderate-High",
    str_detect(x2, "very\\s*high") ~ "IPSSM_Very-High",
    str_detect(x2, "high") ~ "IPSSM_High",
    str_detect(x2, "low") ~ "IPSSM_Low",
    TRUE ~ x
  )
}

assign_treatment_external <- function(df, workdir) {
  out <- df
  if (!"Treatment3" %in% names(out)) out$Treatment3 <- NA_integer_

  tazi_file <- file.path(workdir, "Tazi_NCRIUK_AML.csv")
  bernard_file <- file.path(workdir, "Bernard_IWG-PM_MDS.csv")
  ncri_int_file <- file.path(workdir, "list_intensively_treated.rds")
  ncri_excl_file <- file.path(workdir, "list_patients_to_exclude.rds")

  eligible <- rep(TRUE, nrow(out))
  eligible <- eligible & !grepl("^CCF_", out$ID)
  if (file.exists(ncri_excl_file)) {
    ncri_excl <- try(readRDS(ncri_excl_file), silent = TRUE)
    if (!inherits(ncri_excl, "try-error")) eligible <- eligible & !(out$ID %in% ncri_excl)
  }

  current <- suppressWarnings(as.integer(out$Treatment3))
  current[eligible & grepl("^PD", out$ID)] <- 2L

  if (file.exists(ncri_int_file)) {
    ncri_int <- try(readRDS(ncri_int_file), silent = TRUE)
    if (!inherits(ncri_int, "try-error")) {
      current[eligible & out$ID %in% ncri_int] <- 2L
    }
  }

  if (file.exists(tazi_file)) {
    tazi <- try(read.csv(tazi_file, stringsAsFactors = FALSE), silent = TRUE)
    if (!inherits(tazi, "try-error") && "ID" %in% names(tazi)) {
      idx <- eligible & out$ID %in% tazi$ID & is.na(current)
      current[idx] <- 1L
    }
  }

  if (file.exists(bernard_file)) {
    bernard <- try(read.csv(bernard_file, stringsAsFactors = FALSE), silent = TRUE)
    if (!inherits(bernard, "try-error") && "ID" %in% names(bernard)) {
      bernard <- bernard[!duplicated(bernard$ID), , drop = FALSE]
      bdat <- bernard[match(out$ID, bernard$ID), , drop = FALSE]
      intensive <- eligible &
        ((!is.na(bdat$chemotherapy) & bdat$chemotherapy == 1) |
           (!is.na(bdat$transplant) & bdat$transplant == 1))
      nonint <- eligible &
        (!is.na(bdat$hma) & bdat$hma == 1) &
        (is.na(bdat$lenalidomid) | bdat$lenalidomid == 0) &
        (is.na(bdat$chemotherapy) | bdat$chemotherapy == 0) &
        (is.na(bdat$transplant) | bdat$transplant == 0)
      untreated <- eligible &
        (!is.na(bdat$hma) & bdat$hma == 0) &
        (is.na(bdat$lenalidomid) | bdat$lenalidomid == 0) &
        (is.na(bdat$chemotherapy) | bdat$chemotherapy == 0) &
        (is.na(bdat$transplant) | bdat$transplant == 0)
      current[intensive] <- 2L
      current[nonint] <- 1L
      current[untreated] <- 0L
    }
  }

  out$Treatment3 <- current
  out$TreatmentGroup <- factor(out$Treatment3, levels = c(2, 1, 0),
                               labels = c("Intensive", "Non-Intensive", "Untreated"))
  out
}

apply_eln_treatment_rules <- function(df) {
  out <- df
  eln_eligible <- if ("ELN_risk_eligible" %in% names(out)) {
    !is.na(out$ELN_risk_eligible) & out$ELN_risk_eligible
  } else {
    !is.na(out$is_AML_flag) & out$is_AML_flag
  }
  out$ELN2022_plot <- norm_eln_label(out$ELN2022_proxy, "ELN2022")
  out$ELN2024_plot <- norm_eln_label(out$ELN2024LI_proxy, "ELN2024")
  out$Use_ELN2024 <- !is.na(out$TreatmentGroup) &
    out$TreatmentGroup == "Non-Intensive" &
    eln_eligible &
    !is.na(out$ELN2024LI_proxy)
  out$Use_ELN2022 <- eln_eligible &
    !out$Use_ELN2024 & !is.na(out$ELN2022_proxy)
  out$AML_guideline_proxy <- ifelse(out$Use_ELN2024, out$ELN2024LI_proxy,
                                    ifelse(out$Use_ELN2022, out$ELN2022_proxy, NA_character_))
  out$AML_guideline_plot <- ifelse(out$Use_ELN2024, out$ELN2024_plot,
                                   ifelse(out$Use_ELN2022, out$ELN2022_plot, NA_character_))
  out$RiskStrat_final <- out$ELN2022_IPSSM_matrix
  aml_idx <- !is.na(out$is_AML_flag) & out$is_AML_flag
  out$RiskStrat_final[aml_idx & out$Use_ELN2024] <- out$ELN2024_plot[aml_idx & out$Use_ELN2024]
  out$RiskStrat_final[aml_idx & out$Use_ELN2022] <- out$ELN2022_plot[aml_idx & out$Use_ELN2022]
  out$RiskModelSource <- dplyr::case_when(
    !is.na(out$RiskStrat_final) & out$RiskStrat_final != "IPSSM_NA" & grepl("^IPSSM_", out$RiskStrat_final) ~ "IPSSM",
    !is.na(out$Use_ELN2024) & out$Use_ELN2024 ~ "ELN2024",
    !is.na(out$Use_ELN2022) & out$Use_ELN2022 ~ "ELN2022",
    TRUE ~ NA_character_
  )
  out
}

blast_tier_who2022 <- function(x) {
  dplyr::case_when(
    is.na(x) ~ NA_character_,
    x < 5 ~ "MDS-LB range (<5%)",
    x < 10 ~ "MDS-IB1 range (5-9%)",
    x < 20 ~ "MDS-IB2 range (10-19%)",
    TRUE ~ "AML range (>=20%)"
  )
}

blast_tier_icc <- function(x) {
  dplyr::case_when(
    is.na(x) ~ NA_character_,
    x < 5 ~ "MDS low-blast range (<5%)",
    x < 10 ~ "MDS-IB1 range (5-9%)",
    x < 20 ~ "MDS/AML range (10-19%)",
    TRUE ~ "AML range (>=20%)"
  )
}

who2022_blast_issue <- function(dx, bm) {
  dx <- trim_chr(dx)
  !is.na(dx) & !is.na(bm) & (
    (dx == "MDS-LB" & bm >= 5) |
      (dx == "MDS-IB1" & !(bm >= 5 & bm < 10)) |
      (dx == "MDS-IB2" & !(bm >= 10 & bm < 20))
  )
}

icc_blast_issue <- function(dx, bm) {
  dx <- trim_chr(dx)
  !is.na(dx) & !is.na(bm) & (
    (dx == "MDS-LB" & bm >= 5) |
      (dx == "MDS-IB1" & !(bm >= 5 & bm < 10)) |
      (dx == "MDS-IB2" & !(bm >= 10 & bm < 20)) |
      (grepl("^MDS/AML", dx) & !(bm >= 10 & bm < 20))
  )
}

master_file <- file.path(data_dir, "undivided_binary_only_matrix_8k_filtered_DiagCorrected.csv")
raw_file <- file.path(data_dir, "raw_values.csv")
score_file <- file.path(data_dir, "binarized_corrected_data.csv")
cluster_file <- file.path(data_dir, "marcs_9k.rds")
three_score_file <- file.path(data_dir, "patients_3scores.csv")
clin_file <- file.path(data_dir, "IPSSM_df_clinical.tsv")
mut_file <- file.path(data_dir, "IPSSM_df_mut.tsv")
tazi_file <- file.path(data_dir, "Tazi_NCRIUK_AML.csv")
bernard_file <- file.path(data_dir, "Bernard_IWG-PM_MDS.csv")

dat <- suppressMessages(read_csv(master_file, show_col_types = FALSE))
raw <- suppressMessages(read_csv(raw_file, show_col_types = FALSE))
scores <- suppressMessages(read_csv(score_file, show_col_types = FALSE))
cl <- readRDS(cluster_file)

if (length(cl$clustermembership) != nrow(dat)) {
  stop("Cluster membership length does not match the 7180-row master matrix.")
}

cluster_map9 <- c(
  "1" = "rearrangement-defined AML",
  "2" = "low-blast myelodysplastic/CMML-like",
  "3" = "spliceosome–chromatin myelodysplasia-related",
  "4" = "U2AF1/ASXL1 dysplastic",
  "5" = "NPM1-mutant AML",
  "6" = "SF3B1-dominant low-blast MDS",
  "7" = "TP53-complex",
  "8" = "oligomutated MDS/AML",
  "9" = "RUNX1/BCOR high-blast"
)

feature_cols <- c(
  "ASXL1", "BCOR", "CBL", "CUX1", "DNMT3A", "ETV6", "EZH2", "GATA2", "GNAS",
  "IDH1", "JAK2", "KIT", "KRAS", "MPL", "NF1", "NPM1", "PHF6", "PTPN11",
  "RAD21", "RUNX1", "SF3B1", "SRSF2", "STAG2", "TET2", "TP53", "U2AF1",
  "WT1", "ZRSR2", "IDH2", "NRAS", "CEBPA", "FLT3", "+8", "complex",
  "-17", "-5", "-7", "inv(16)", "inv(3)", "t(15;17)", "t(6;9)", "t(8;21)",
  "t(9;11)", "t(9;22)", "t(v;11)"
)
feature_cols <- intersect(feature_cols, names(dat))

membership <- tibble(
  ID = dat$ID,
  ClusterNum = as.integer(cl$clustermembership),
  MARCS_class = unname(cluster_map9[as.character(ClusterNum)])
)

matrix_part <- dat %>%
  transmute(
    ID = as.character(ID),
    WHO_2016_matrix = trim_chr(WHO_2016),
    WHO_2022_matrix = trim_chr(WHO_2022),
    ICC_matrix = trim_chr(ICC),
    ELN2022_IPSSM_matrix = trim_chr(ELN2022_IPSSM),
    BM_BLASTS_matrix_code = suppressWarnings(as.numeric(BM_BLASTS)),
    HB_matrix_code = suppressWarnings(as.numeric(HB)),
    PLT_matrix_code = suppressWarnings(as.numeric(PLT)),
    WBC_matrix_code = suppressWarnings(as.numeric(WBC)),
    OS_matrix = suppressWarnings(as.numeric(OS)),
    OS_STATUS_matrix = suppressWarnings(as.numeric(OS_STATUS)),
    AGE_matrix = suppressWarnings(as.numeric(AGE)),
    SEX_matrix = trim_chr(SEX)
  )

feature_part <- dat %>%
  select(ID, all_of(feature_cols))

raw_part <- raw %>%
  transmute(
    ID = as.character(ID),
    WHO_2016_raw = trim_chr(WHO_2016),
    WHO_2022_raw = trim_chr(WHO_2022),
    ICC_raw = trim_chr(ICC),
    IPSSR_ELN_raw = trim_chr(IPSSR_ELN),
    ELN2022_IPSSM_raw = trim_chr(ELN2022_IPSSM),
    AGE_raw = suppressWarnings(as.numeric(AGE)),
    SEX_raw = trim_chr(SEX),
    BM_BLASTS_raw = suppressWarnings(as.numeric(BM_BLASTS)),
    HB_raw = suppressWarnings(as.numeric(HB)),
    PLT_raw = suppressWarnings(as.numeric(PLT)),
    WBC_raw = suppressWarnings(as.numeric(WBC)),
    OS_raw = suppressWarnings(as.numeric(OS)),
    OS_STATUS_raw = suppressWarnings(as.numeric(OS_STATUS))
  )

score_cols <- intersect(
  c(
    "CYTO_IPSSR", "nRes2mean", "nRes2best", "nRes2worst",
    "IPSSMscore_best", "IPSSMscore_mean", "IPSSMscore_worst",
    "IPSSMcat_best", "IPSSMcat_mean", "IPSSMcat_worst",
    "IPSSMscore", "IPSSMcat", "IPSSM_SCORE_CCF", "IPSSM_CATEGORY_CCF"
  ),
  names(scores)
)
score_part <- scores %>%
  select(ID, all_of(score_cols)) %>%
  rename_with(~paste0(.x, "_scorefile"), -ID)

clin_part <- if (file.exists(clin_file)) {
  suppressMessages(read_tsv(clin_file, show_col_types = FALSE)) %>%
    select(
      any_of(c(
        "ID", "MDS_TYPE", "PB_BLAST", "ANC", "MONOCYTES", "RINGED_SIDEROBLASTS",
        "IPSSR", "IPSSR_SCORE", "IPSSRA", "IPSSRA_SCORE", "IPSSM", "IPSSM_SCORE",
        "CYTOGENETICS", "CYTO_IPSSR", "OS_YEARS", "OS_STATUS", "PFS_YEARS",
        "PFS_STATUS", "LFS_YEARS", "LFS_STATUS", "hma", "lenalidomid",
        "chemotherapy", "transplant", "time_to_treatment_days",
        "time_to_transplant_days", "is_ipssm_sample"
      ))
    ) %>%
    rename_with(~paste0(.x, "_ipssm_input"), -ID)
} else {
  tibble(ID = character())
}

mut_part <- if (file.exists(mut_file)) {
  suppressMessages(read_tsv(mut_file, show_col_types = FALSE)) %>%
    rename_with(~paste0("ipssm_mut_", .x), -ID)
} else {
  tibble(ID = character())
}

three_score_part <- if (file.exists(three_score_file)) {
  suppressMessages(read_csv(three_score_file, show_col_types = FALSE)) %>%
    select(
      any_of(c(
        "ID", "Treatment", "Mayo", "Mayo_risk", "ELN2024", "VEN_PRS_OS",
        "VEN_PRS_PFS", "VEN_PRS_OS_risk", "VEN_PRS_PFS_risk"
      ))
    ) %>%
    rename(
      Treatment_3scores = any_of("Treatment"),
      Mayo_score = any_of("Mayo"),
      Mayo_risk = any_of("Mayo_risk"),
      ELN2024_3scores = any_of("ELN2024"),
      VEN_PRS_OS = any_of("VEN_PRS_OS"),
      VEN_PRS_PFS = any_of("VEN_PRS_PFS"),
      VEN_PRS_OS_risk = any_of("VEN_PRS_OS_risk"),
      VEN_PRS_PFS_risk = any_of("VEN_PRS_PFS_risk")
    )
} else {
  tibble(ID = character())
}

source_df <- tibble(ID = dat$ID) %>%
  mutate(
    ID_prefix = case_when(
      grepl("^CCF_", ID) ~ "CCF",
      grepl("^PD", ID) ~ "PD",
      grepl("^E-H", ID) ~ "E-H",
      grepl("^I-H", ID) ~ "I-H",
      TRUE ~ "other"
    ),
    in_raw_values = ID %in% raw$ID,
    in_Tazi_NCRIUK_AML = if (file.exists(tazi_file)) ID %in% suppressMessages(read_csv(tazi_file, show_col_types = FALSE))$ID else FALSE,
    in_Bernard_IWG_PM_MDS = if (file.exists(bernard_file)) ID %in% suppressMessages(read_csv(bernard_file, show_col_types = FALSE))$ID else FALSE,
    in_IPSSM_df_clinical = if (file.exists(clin_file)) ID %in% suppressMessages(read_tsv(clin_file, show_col_types = FALSE))$ID else FALSE,
    in_patients_3scores = if (file.exists(three_score_file)) ID %in% suppressMessages(read_csv(three_score_file, show_col_types = FALSE))$ID else FALSE
  ) %>%
  rowwise() %>%
  mutate(
    source_dataset = paste(
      c(
        if (in_Tazi_NCRIUK_AML) "Tazi_NCRIUK_AML" else NULL,
        if (in_Bernard_IWG_PM_MDS) "Bernard_IWG-PM_MDS" else NULL,
        if (in_IPSSM_df_clinical) "IPSSM_df_clinical" else NULL,
        if (in_patients_3scores) "patients_3scores" else NULL,
        if (grepl("^CCF_", ID)) "CCF" else NULL
      ),
      collapse = ";"
    )
  ) %>%
  ungroup() %>%
  mutate(
    source_dataset = case_when(
      source_dataset != "" ~ source_dataset,
      ID_prefix == "PD" ~ "PD_unmapped_raw_values",
      ID_prefix == "E-H" ~ "E-H_unmapped_raw_values",
      ID_prefix == "I-H" ~ "I-H_unmapped_raw_values",
      ID_prefix == "CCF" ~ "CCF",
      TRUE ~ "unknown"
    )
  )

master <- tibble(ID = dat$ID) %>%
  left_join(source_df, by = "ID") %>%
  left_join(membership, by = "ID") %>%
  left_join(matrix_part, by = "ID") %>%
  left_join(raw_part, by = "ID") %>%
  left_join(score_part, by = "ID") %>%
  left_join(clin_part, by = "ID") %>%
  left_join(mut_part, by = "ID") %>%
  left_join(three_score_part, by = "ID") %>%
  left_join(feature_part, by = "ID")

assert_no_row_change(nrow(dat), nrow(master), "building master table")

mrg_cols <- intersect(c("ASXL1", "BCOR", "EZH2", "RUNX1", "SF3B1", "SRSF2", "STAG2", "U2AF1", "ZRSR2"), names(master))
has_mrg <- if (length(mrg_cols) > 0) rowSums(as.data.frame(lapply(master[mrg_cols], as01)), na.rm = TRUE) > 0 else rep(FALSE, nrow(master))

master <- master %>%
  mutate(
    WHO_2016_preferred = coalesce(WHO_2016_raw, WHO_2016_matrix),
    WHO_2022_preferred = coalesce(WHO_2022_raw, WHO_2022_matrix),
    ICC_preferred = coalesce(ICC_raw, ICC_matrix),
    diagnosis_preferred_source = case_when(
      !is.na(WHO_2022_raw) | !is.na(ICC_raw) ~ "raw_values",
      TRUE ~ "matrix_fallback"
    ),
    AGE = AGE_raw,
    SEX = SEX_raw,
    BM_BLASTS = BM_BLASTS_raw,
    HB = HB_raw,
    PLT = PLT_raw,
    WBC = WBC_raw,
    OS_YEARS = OS_raw,
    OS_STATUS = OS_STATUS_raw,
    PFS_YEARS = suppressWarnings(as.numeric(PFS_YEARS_ipssm_input)),
    PFS_STATUS = suppressWarnings(as.numeric(PFS_STATUS_ipssm_input)),
    LFS_YEARS = suppressWarnings(as.numeric(LFS_YEARS_ipssm_input)),
    LFS_STATUS = suppressWarnings(as.numeric(LFS_STATUS_ipssm_input)),
    WHO2022_blast_tier_from_raw_BM = blast_tier_who2022(BM_BLASTS_raw),
    ICC_blast_tier_from_raw_BM = blast_tier_icc(BM_BLASTS_raw),
    WHO2022_matrix_vs_raw_mismatch = !is.na(WHO_2022_raw) & WHO_2022_matrix != WHO_2022_raw,
    ICC_matrix_vs_raw_mismatch = !is.na(ICC_raw) & ICC_matrix != ICC_raw,
    WHO2022_raw_missing = is.na(WHO_2022_raw),
    ICC_raw_missing = is.na(ICC_raw),
    WHO2022_matrix_blast_tier_issue = who2022_blast_issue(WHO_2022_matrix, BM_BLASTS_raw),
    WHO2022_raw_blast_tier_issue = who2022_blast_issue(WHO_2022_raw, BM_BLASTS_raw),
    ICC_matrix_blast_tier_issue = icc_blast_issue(ICC_matrix, BM_BLASTS_raw),
    ICC_raw_blast_tier_issue = icc_blast_issue(ICC_raw, BM_BLASTS_raw),
    is_AML_flag = (!is.na(WHO_2022_preferred) & str_detect(WHO_2022_preferred, "^AML")) |
      (!is.na(BM_BLASTS_raw) & BM_BLASTS_raw >= 20),
    ELN_risk_eligible = ID_prefix == "PD" |
      (!is.na(WHO_2016_preferred) & str_detect(WHO_2016_preferred, "^AML")),
    ELN2022_proxy = case_when(
      !ELN_risk_eligible ~ NA_character_,
      get01(., "t(8;21)") == 1L | get01(., "inv(16)") == 1L | get01(., "t(15;17)") == 1L ~ "Favorable",
      # ELN2022 Table 6 hierarchy (footnotes c, f and i)
      get01(., "inv(3)") == 1L | get01(., "t(6;9)") == 1L | get01(., "t(v;11)") == 1L |
        get01(., "t(9;22)") == 1L | get01(., "complex") == 1L | get01(., "-5") == 1L |
        get01(., "-7") == 1L | get01(., "-17") == 1L ~ "Adverse",
      get01(., "t(9;11)") == 1L ~ "Intermediate",
      get01(., "TP53") == 1L ~ "Adverse",
      get01(., "NPM1") == 1L & get01(., "FLT3") != 1L ~ "Favorable",
      has_mrg ~ "Adverse",
      TRUE ~ "Intermediate"
    ),
    ELN2024LI_proxy = case_when(
      !ELN_risk_eligible ~ NA_character_,
      get01(., "TP53") == 1L ~ "Adverse",
      get01(., "NPM1") == 1L & get01(., "FLT3") != 1L & get01(., "NRAS") != 1L &
        get01(., "KRAS") != 1L ~ "Favorable",
      get01(., "IDH2") == 1L & get01(., "FLT3") != 1L & get01(., "NRAS") != 1L &
        get01(., "KRAS") != 1L ~ "Favorable",
      get01(., "IDH1") == 1L ~ "Favorable",
      get01(., "FLT3") == 1L | get01(., "NRAS") == 1L | get01(., "KRAS") == 1L ~ "Intermediate",
      TRUE ~ "Favorable"
    ),
    IPSSM_risk = norm_ipssm_label(coalesce(IPSSMcat_mean_scorefile, IPSSMcat_scorefile, IPSSM_CATEGORY_CCF_scorefile, IPSSM_ipssm_input)),
    IPSSM_score = suppressWarnings(as.numeric(coalesce(IPSSMscore_mean_scorefile, IPSSMscore_scorefile, IPSSM_SCORE_CCF_scorefile, IPSSM_SCORE_ipssm_input)))
  )

master <- assign_treatment_external(master, data_dir)
master <- apply_eln_treatment_rules(master)

master <- master %>%
  rowwise() %>%
  mutate(
    diagnosis_audit_flags = paste(
      c(
        if (WHO2022_matrix_vs_raw_mismatch) "WHO2022_matrix_raw_mismatch" else NULL,
        if (ICC_matrix_vs_raw_mismatch) "ICC_matrix_raw_mismatch" else NULL,
        if (WHO2022_raw_missing) "WHO2022_raw_missing" else NULL,
        if (ICC_raw_missing) "ICC_raw_missing" else NULL,
        if (WHO2022_matrix_blast_tier_issue) "WHO2022_matrix_blast_tier_issue" else NULL,
        if (WHO2022_raw_blast_tier_issue) "WHO2022_raw_blast_tier_issue" else NULL,
        if (ICC_matrix_blast_tier_issue) "ICC_matrix_blast_tier_issue" else NULL,
        if (ICC_raw_blast_tier_issue) "ICC_raw_blast_tier_issue" else NULL
      ),
      collapse = ";"
    )
  ) %>%
  ungroup() %>%
  mutate(diagnosis_audit_flags = na_if(diagnosis_audit_flags, ""))

front_cols <- c(
  "ID", "ID_prefix", "source_dataset", "ClusterNum", "MARCS_class",
  "WHO_2016_preferred", "WHO_2022_preferred", "ICC_preferred", "diagnosis_preferred_source",
  "WHO_2016_matrix", "WHO_2022_matrix", "ICC_matrix", "WHO_2016_raw", "WHO_2022_raw", "ICC_raw",
  "WHO2022_blast_tier_from_raw_BM", "ICC_blast_tier_from_raw_BM", "diagnosis_audit_flags",
  "RiskStrat_final", "RiskModelSource", "ELN2022_IPSSM_matrix", "ELN2022_IPSSM_raw",
  "ELN_risk_eligible",
  "ELN2022_proxy", "ELN2022_plot", "ELN2024LI_proxy", "ELN2024_plot", "ELN2024_3scores",
  "IPSSM_risk", "IPSSM_score", "Mayo_score", "Mayo_risk", "VEN_PRS_OS", "VEN_PRS_PFS",
  "VEN_PRS_OS_risk", "VEN_PRS_PFS_risk",
  "AGE", "SEX", "BM_BLASTS", "HB", "PLT", "WBC", "OS_YEARS", "OS_STATUS",
  "PFS_YEARS", "PFS_STATUS", "LFS_YEARS", "LFS_STATUS", "Treatment3", "TreatmentGroup"
)

master <- master %>%
  select(any_of(front_cols), everything())

audit_patient <- master %>%
  filter(!is.na(diagnosis_audit_flags)) %>%
  select(
    ID, MARCS_class, BM_BLASTS, HB, PLT, WBC,
    WHO_2016_matrix, WHO_2022_matrix, ICC_matrix,
    WHO_2016_raw, WHO_2022_raw, ICC_raw,
    WHO2022_blast_tier_from_raw_BM, ICC_blast_tier_from_raw_BM,
    diagnosis_audit_flags,
    all_of(feature_cols)
  )

audit_patterns <- bind_rows(
  master %>%
    filter(WHO2022_matrix_vs_raw_mismatch) %>%
    count(audit = "WHO2022_matrix_vs_raw", matrix = WHO_2022_matrix, raw = WHO_2022_raw, name = "n"),
  master %>%
    filter(ICC_matrix_vs_raw_mismatch) %>%
    count(audit = "ICC_matrix_vs_raw", matrix = ICC_matrix, raw = ICC_raw, name = "n"),
  master %>%
    filter(WHO2022_raw_blast_tier_issue) %>%
    count(audit = "WHO2022_raw_blast_tier_issue", matrix = WHO_2022_matrix, raw = WHO_2022_raw, WHO2022_blast_tier_from_raw_BM, name = "n"),
  master %>%
    filter(ICC_raw_blast_tier_issue) %>%
    count(audit = "ICC_raw_blast_tier_issue", matrix = ICC_matrix, raw = ICC_raw, ICC_blast_tier_from_raw_BM, name = "n")
) %>%
  arrange(audit, desc(n))

audit_summary <- tibble(
  metric = c(
    "patients",
    "raw_BM_BLASTS_missing",
    "raw_HB_missing",
    "raw_PLT_missing",
    "raw_WBC_missing",
    "WHO2022_matrix_vs_raw_mismatch",
    "ICC_matrix_vs_raw_mismatch",
    "WHO2022_raw_missing",
    "ICC_raw_missing",
    "WHO2022_matrix_blast_tier_issue",
    "WHO2022_raw_blast_tier_issue",
    "ICC_matrix_blast_tier_issue",
    "ICC_raw_blast_tier_issue",
    "PFS_available",
    "IPSSM_score_available",
    "ELN2024_3scores_available"
  ),
  value = c(
    nrow(master),
    sum(is.na(master$BM_BLASTS)),
    sum(is.na(master$HB)),
    sum(is.na(master$PLT)),
    sum(is.na(master$WBC)),
    sum(master$WHO2022_matrix_vs_raw_mismatch, na.rm = TRUE),
    sum(master$ICC_matrix_vs_raw_mismatch, na.rm = TRUE),
    sum(master$WHO2022_raw_missing, na.rm = TRUE),
    sum(master$ICC_raw_missing, na.rm = TRUE),
    sum(master$WHO2022_matrix_blast_tier_issue, na.rm = TRUE),
    sum(master$WHO2022_raw_blast_tier_issue, na.rm = TRUE),
    sum(master$ICC_matrix_blast_tier_issue, na.rm = TRUE),
    sum(master$ICC_raw_blast_tier_issue, na.rm = TRUE),
    sum(!is.na(master$PFS_YEARS) & !is.na(master$PFS_STATUS)),
    sum(!is.na(master$IPSSM_score)),
    sum(!is.na(master$ELN2024_3scores))
  )
)

write_csv(master, file.path(out_dir, "MARCS_master_patient_table_7180.csv"))
write_csv(audit_summary, file.path(out_dir, "MARCS_diagnosis_audit_summary.csv"))
write_csv(audit_patterns, file.path(out_dir, "MARCS_diagnosis_audit_patterns.csv"))
write_csv(audit_patient, file.path(out_dir, "MARCS_diagnosis_audit_patient_level.csv"))

message("Wrote master patient table: ", file.path(out_dir, "MARCS_master_patient_table_7180.csv"))
message("Rows: ", nrow(master), "; columns: ", ncol(master))
