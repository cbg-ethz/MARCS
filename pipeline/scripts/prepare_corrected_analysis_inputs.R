#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(stringr)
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
  x <- stringr::str_squish(x)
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

norm_eln <- function(x) {
  x <- trim_chr(x)
  x2 <- tolower(x)
  dplyr::case_when(
    is.na(x2) ~ NA_character_,
    str_detect(x2, "adverse") ~ "ELN2022_adverse",
    str_detect(x2, "intermediate") ~ "ELN2022_intermediate",
    str_detect(x2, "favo") ~ "ELN2022_favorable",
    str_detect(x2, "^eln2022_") ~ x,
    TRUE ~ NA_character_
  )
}

norm_ipssm <- function(x) {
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
    TRUE ~ NA_character_
  )
}

correct_who2022 <- function(dx, bm) {
  dx <- trim_chr(dx)
  dplyr::case_when(
    is.na(dx) ~ dx,
    dx == "MDS-LB" & !is.na(bm) & bm >= 5 & bm < 10 ~ "MDS-IB1",
    dx == "MDS-LB" & !is.na(bm) & bm >= 10 & bm < 20 ~ "MDS-IB2",
    dx %in% c("MDS NOS", "MDS-LB", "MDS-IB1", "MDS-IB2") & !is.na(bm) & bm >= 20 ~ "AML NOS",
    TRUE ~ dx
  )
}

correct_icc <- function(dx, bm) {
  dx <- trim_chr(dx)
  dplyr::case_when(
    is.na(dx) ~ dx,
    str_detect(dx, "^AML") ~ dx,
    !is.na(bm) & bm >= 20 ~ "AML NOS",
    dx == "MDS-LB" & !is.na(bm) & bm >= 5 & bm < 10 ~ "MDS-EB",
    dx == "MDS-LB" & !is.na(bm) & bm >= 10 & bm < 20 ~ "MDS/AML NOS",
    str_detect(dx, "^MDS/AML") & !is.na(bm) & bm < 5 ~ "MDS-LB",
    str_detect(dx, "^MDS/AML") & !is.na(bm) & bm >= 5 & bm < 10 ~ "MDS-EB",
    TRUE ~ dx
  )
}

eln2022_proxy <- function(df) {
  mrg <- c("ASXL1", "BCOR", "EZH2", "RUNX1", "SF3B1", "SRSF2", "STAG2", "U2AF1", "ZRSR2")
  mrg <- intersect(mrg, names(df))
  has_mrg <- if (length(mrg) > 0) rowSums(as.data.frame(lapply(df[mrg], as01)), na.rm = TRUE) > 0 else rep(FALSE, nrow(df))
  out <- rep(NA_character_, nrow(df))
  fav_cbf_apl <- get01(df, "t(8;21)") == 1L | get01(df, "inv(16)") == 1L | get01(df, "t(15;17)") == 1L
  adv_struct <- get01(df, "inv(3)") == 1L | get01(df, "t(6;9)") == 1L | get01(df, "t(v;11)") == 1L | get01(df, "t(9;22)") == 1L
  adv_cyto <- get01(df, "complex") == 1L | get01(df, "-5") == 1L | get01(df, "-7") == 1L | get01(df, "-17") == 1L
  fav_npm1 <- get01(df, "NPM1") == 1L & get01(df, "FLT3") != 1L
  # ELN2022 Table 6 hierarchy: adverse cytogenetics before NPM1 (footnote c); t(9;11) before concurrent adverse-risk
  # gene mutations (footnote f); myelodysplasia-related gene mutations not adverse with NPM1 without FLT3-ITD (footnote i)
  out[fav_cbf_apl] <- "ELN2022_favorable"
  out[is.na(out) & (adv_struct | adv_cyto)] <- "ELN2022_adverse"
  out[is.na(out) & get01(df, "t(9;11)") == 1L] <- "ELN2022_intermediate"
  out[is.na(out) & get01(df, "TP53") == 1L] <- "ELN2022_adverse"
  out[is.na(out) & fav_npm1] <- "ELN2022_favorable"
  out[is.na(out) & has_mrg] <- "ELN2022_adverse"
  out[is.na(out)] <- "ELN2022_intermediate"
  out
}

main_file <- file.path(data_dir, "undivided_binary_only_matrix_8k_filtered_DiagCorrected.csv")
score_file <- file.path(data_dir, "binarized_corrected_data.csv")
raw_file <- file.path(data_dir, "raw_values.csv")
clin_file <- file.path(data_dir, "IPSSM_df_clinical.tsv")

dat <- suppressMessages(read_csv(main_file, show_col_types = FALSE))
scores <- suppressMessages(read_csv(score_file, show_col_types = FALSE))
raw <- suppressMessages(read_csv(raw_file, show_col_types = FALSE))

clin_ipssm <- if (file.exists(clin_file)) {
  suppressMessages(read_tsv(clin_file, show_col_types = FALSE)) %>%
    transmute(ID, IPSSM_risk_clinical = norm_ipssm(IPSSM))
} else {
  tibble(ID = character(), IPSSM_risk_clinical = character())
}

score_ipssm <- scores %>%
  transmute(
    ID,
    IPSSM_risk_scorefile = norm_ipssm(coalesce(
      if ("IPSSMcat_mean" %in% names(scores)) IPSSMcat_mean else NA_character_,
      if ("IPSSMcat" %in% names(scores)) IPSSMcat else NA_character_,
      if ("IPSSM_CATEGORY_CCF" %in% names(scores)) IPSSM_CATEGORY_CCF else NA_character_
    ))
  ) %>%
  left_join(clin_ipssm, by = "ID") %>%
  mutate(IPSSM_risk_corrected = coalesce(IPSSM_risk_scorefile, IPSSM_risk_clinical)) %>%
  select(ID, IPSSM_risk_corrected)

diag_lookup <- dat %>%
  select(ID, WHO_2016_matrix = WHO_2016, WHO_2022_matrix = WHO_2022, ICC_matrix = ICC, ELN2022_IPSSM_matrix = ELN2022_IPSSM) %>%
  left_join(
    raw %>%
      select(ID, WHO_2016_raw = WHO_2016, WHO_2022_raw = WHO_2022, ICC_raw = ICC, BM_BLASTS_raw = BM_BLASTS),
    by = "ID"
  ) %>%
  left_join(score_ipssm, by = "ID") %>%
  mutate(
    WHO_2016_corrected = coalesce(trim_chr(WHO_2016_raw), trim_chr(WHO_2016_matrix)),
    WHO_2022_corrected = correct_who2022(coalesce(trim_chr(WHO_2022_raw), trim_chr(WHO_2022_matrix)), BM_BLASTS_raw),
    ICC_corrected = correct_icc(coalesce(trim_chr(ICC_raw), trim_chr(ICC_matrix)), BM_BLASTS_raw),
    ELN_risk_eligible = grepl("^PD", ID) |
      (!is.na(WHO_2016_corrected) & str_detect(WHO_2016_corrected, "^AML")),
    ELN2022_from_matrix = norm_eln(ELN2022_IPSSM_matrix),
    ELN2022_proxy = eln2022_proxy(dat),
    RiskStrat_corrected = case_when(
      ELN_risk_eligible ~ coalesce(ELN2022_from_matrix, ELN2022_proxy),
      !ELN_risk_eligible ~ coalesce(IPSSM_risk_corrected, "IPSSM_NA"),
      TRUE ~ "IPSSM_NA"
    ),
    RiskModelSource_corrected = case_when(
      ELN_risk_eligible & !is.na(RiskStrat_corrected) ~ "ELN2022",
      !ELN_risk_eligible & !is.na(IPSSM_risk_corrected) ~ "IPSSM",
      TRUE ~ NA_character_
    )
  )

apply_diag <- function(df) {
  n0 <- nrow(df)
  out <- df %>%
    left_join(
      diag_lookup %>%
        select(ID, WHO_2016_corrected, WHO_2022_corrected, ICC_corrected, RiskStrat_corrected),
      by = "ID"
    ) %>%
    mutate(
      WHO_2016 = coalesce(WHO_2016_corrected, trim_chr(WHO_2016)),
      WHO_2022 = coalesce(WHO_2022_corrected, trim_chr(WHO_2022)),
      ICC = coalesce(ICC_corrected, trim_chr(ICC)),
      ELN2022_IPSSM = coalesce(RiskStrat_corrected, trim_chr(ELN2022_IPSSM))
    ) %>%
    select(-WHO_2016_corrected, -WHO_2022_corrected, -ICC_corrected, -RiskStrat_corrected)
  if (nrow(out) != n0) stop("Row count changed while applying corrected diagnoses.")
  out
}

dat_corrected <- apply_diag(dat)
scores_corrected <- apply_diag(scores)
raw_corrected <- raw %>%
  left_join(
    diag_lookup %>% select(ID, WHO_2016_corrected, WHO_2022_corrected, ICC_corrected, RiskStrat_corrected),
    by = "ID"
  ) %>%
  mutate(
    WHO_2016 = coalesce(WHO_2016_corrected, trim_chr(WHO_2016)),
    WHO_2022 = coalesce(WHO_2022_corrected, trim_chr(WHO_2022)),
    ICC = coalesce(ICC_corrected, trim_chr(ICC)),
    ELN2022_IPSSM = coalesce(RiskStrat_corrected, trim_chr(ELN2022_IPSSM))
  ) %>%
  select(-WHO_2016_corrected, -WHO_2022_corrected, -ICC_corrected, -RiskStrat_corrected)

write_csv(dat_corrected, main_file)
write_csv(scores_corrected, score_file)
write_csv(raw_corrected, raw_file)

diagnosis_summary <- tibble(
  metric = c(
    "patients",
    "WHO2022_changed",
    "ICC_changed",
    "RiskStrat_changed",
    "ELN_risk_eligible_PD_or_WHO2016_AML",
    "non_ELN_risk_eligible_with_IPSSM",
    "non_ELN_risk_eligible_without_IPSSM"
  ),
  value = c(
    nrow(diag_lookup),
    sum(trim_chr(diag_lookup$WHO_2022_matrix) != diag_lookup$WHO_2022_corrected, na.rm = TRUE),
    sum(trim_chr(diag_lookup$ICC_matrix) != diag_lookup$ICC_corrected, na.rm = TRUE),
    sum(trim_chr(diag_lookup$ELN2022_IPSSM_matrix) != diag_lookup$RiskStrat_corrected, na.rm = TRUE),
    sum(diag_lookup$ELN_risk_eligible, na.rm = TRUE),
    sum(!diag_lookup$ELN_risk_eligible & !is.na(diag_lookup$IPSSM_risk_corrected), na.rm = TRUE),
    sum(!diag_lookup$ELN_risk_eligible & is.na(diag_lookup$IPSSM_risk_corrected), na.rm = TRUE)
  )
)

patient_audit <- diag_lookup %>%
  transmute(
    ID,
    BM_BLASTS_raw,
    WHO_2016_matrix,
    WHO_2016_raw,
    WHO_2016_corrected,
    WHO_2022_matrix,
    WHO_2022_raw,
    WHO_2022_corrected,
    ICC_matrix,
    ICC_raw,
    ICC_corrected,
    ELN2022_IPSSM_matrix,
    IPSSM_risk_corrected,
    ELN_risk_eligible,
    RiskStrat_corrected,
    RiskModelSource_corrected,
    WHO2022_changed = trim_chr(WHO_2022_matrix) != WHO_2022_corrected,
    ICC_changed = trim_chr(ICC_matrix) != ICC_corrected,
    RiskStrat_changed = trim_chr(ELN2022_IPSSM_matrix) != RiskStrat_corrected
  )

write_csv(diagnosis_summary, file.path(out_dir, "corrected_diagnosis_risk_summary.csv"))
write_csv(patient_audit, file.path(out_dir, "corrected_diagnosis_risk_patient_audit.csv"))

message("Corrected data files in ", data_dir)
message("Wrote audit tables to ", out_dir)
