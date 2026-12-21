#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(tidyr)
})

script_args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", script_args, value = TRUE)
script_path <- if (length(file_arg) > 0) sub("^--file=", "", file_arg[1]) else NA_character_
root <- if (!is.na(script_path)) dirname(dirname(normalizePath(script_path))) else getwd()
if (!dir.exists(file.path(root, "data"))) root <- getwd()

data_file <- file.path(root, "data", "undivided_binary_only_matrix_8k_filtered_DiagCorrected.csv")
raw_values_file <- file.path(root, "data", "raw_values.csv")
cluster_file <- file.path(root, "data", "marcs_9k.rds")
out_dir <- file.path(root, "results", "tables")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

dat <- suppressMessages(read_csv(data_file, show_col_types = FALSE))
raw_values <- suppressMessages(read_csv(raw_values_file, show_col_types = FALSE))
cl <- readRDS(cluster_file)

membership <- data.frame(
  ID = dat$ID,
  ClusterNum = as.integer(cl$clustermembership),
  stringsAsFactors = FALSE
)

cluster_map9 <- c(
  "1" = "rearrangement-defined AML",
  "2" = "low-blast myelodysplastic/CMML-like",
  "3" = "spliceosome-chromatin myelodysplasia-related",
  "4" = "U2AF1/ASXL1 dysplastic",
  "5" = "NPM1-mutant AML",
  "6" = "SF3B1-dominant low-blast MDS",
  "7" = "TP53-complex",
  "8" = "oligomutated MDS/AML",
  "9" = "RUNX1/BCOR high-blast"
)

gene_cols <- c(
  "ASXL1", "BCOR", "CBL", "CUX1", "DNMT3A", "ETV6", "EZH2", "GATA2", "GNAS",
  "IDH1", "JAK2", "KIT", "KRAS", "MPL", "NF1", "NPM1", "PHF6", "PTPN11",
  "RAD21", "RUNX1", "SF3B1", "SRSF2", "STAG2", "TET2", "TP53", "U2AF1",
  "WT1", "ZRSR2", "IDH2", "NRAS", "CEBPA", "FLT3"
)
cyto_cols <- c(
  "+8", "complex", "-17", "-5", "-7", "inv(16)", "inv(3)", "t(15;17)",
  "t(6;9)", "t(8;21)", "t(9;11)", "t(9;22)", "t(v;11)"
)
gene_cols <- intersect(gene_cols, names(dat))
cyto_cols <- intersect(cyto_cols, names(dat))

value_label <- function(value, feature) {
  v <- suppressWarnings(as.numeric(value))
  if (is.na(v) || v <= 0) return(NA_character_)
  if (v == 1) return(feature)
  paste0(feature, "=", v)
}

profile_string <- function(row, cols) {
  vals <- mapply(value_label, row[cols], cols, USE.NAMES = FALSE)
  vals <- vals[!is.na(vals)]
  if (length(vals) == 0) "none" else paste(vals, collapse = "; ")
}

target <- dat %>%
  left_join(membership, by = "ID") %>%
  mutate(
    ClusterPlot = unname(cluster_map9[as.character(ClusterNum)]),
    WHO_2016 = as.character(WHO_2016),
    WHO_2022 = as.character(WHO_2022),
    ICC = as.character(ICC)
  ) %>%
  filter(grepl("MDS", WHO_2016), ClusterPlot == "rearrangement-defined AML") %>%
  arrange(WHO_2016, WHO_2022, ICC, ID)

target_profiles <- target %>%
  rowwise() %>%
  mutate(
    mutated_genes = profile_string(pick(everything()), gene_cols),
    cytogenetic_lesions = profile_string(pick(everything()), cyto_cols),
    molecular_profile = paste0("Genes: ", mutated_genes, " | Cytogenetics: ", cytogenetic_lesions),
    n_mutated_genes = sum(c_across(all_of(gene_cols)) > 0, na.rm = TRUE),
    n_cytogenetic_lesions = sum(c_across(all_of(cyto_cols)) > 0, na.rm = TRUE)
  ) %>%
  ungroup()

raw_clinical <- raw_values %>%
  transmute(
    ID,
    WHO_2016_raw = as.character(WHO_2016),
    WHO_2022_raw = as.character(WHO_2022),
    ICC_raw = as.character(ICC),
    IPSSR_ELN_raw = as.character(IPSSR_ELN),
    ELN2022_IPSSM_raw = as.character(ELN2022_IPSSM),
    AGE_raw = suppressWarnings(as.numeric(AGE)),
    SEX_raw = as.character(SEX),
    BM_BLASTS_raw = suppressWarnings(as.numeric(BM_BLASTS)),
    HB_raw = suppressWarnings(as.numeric(HB)),
    PLT_raw = suppressWarnings(as.numeric(PLT)),
    WBC_raw = suppressWarnings(as.numeric(WBC)),
    OS_raw = suppressWarnings(as.numeric(OS)),
    OS_STATUS_raw = suppressWarnings(as.numeric(OS_STATUS))
  )

# This original CCF IPSS-M input file is present in the local analysis folder, but not
# required for the standalone publication repository. When available, it gives a direct
# check that the raw Hb, platelet and marrow blast values agree with the input file.
ccf_input_candidates <- c(
  file.path(root, "data", "clinical_summary_table_CCF_updated_CCF_ipssm_input.csv"),
  file.path(dirname(root), "BLOODADVANCES", "clinical_summary_table_CCF_updated_CCF_ipssm_input.csv")
)
ccf_input_file <- ccf_input_candidates[file.exists(ccf_input_candidates)][1]
ccf_clinical <- if (!is.na(ccf_input_file)) {
  suppressMessages(read_csv(ccf_input_file, show_col_types = FALSE)) %>%
    transmute(
      ID,
      HB_original = suppressWarnings(as.numeric(HB)),
      PLT_original = suppressWarnings(as.numeric(PLT)),
      BM_BLAST_original = suppressWarnings(as.numeric(BM_BLAST)),
      CYTO_IPSSR_original = as.character(CYTO_IPSSR)
    )
} else {
  tibble(
    ID = character(),
    HB_original = numeric(),
    PLT_original = numeric(),
    BM_BLAST_original = numeric(),
    CYTO_IPSSR_original = character()
  )
}

patient_table <- target_profiles %>%
  rename(
    WHO_2016_matrix = WHO_2016,
    WHO_2022_matrix = WHO_2022,
    ICC_matrix = ICC,
    BM_BLASTS_matrix_code = BM_BLASTS,
    OS_matrix = OS,
    OS_STATUS_matrix = OS_STATUS
  ) %>%
  left_join(raw_clinical, by = "ID") %>%
  left_join(ccf_clinical, by = "ID") %>%
  mutate(
    WHO2016_EB_matrix = grepl("MDS-EB", WHO_2016_matrix),
    ICC_matrix_low_blast = grepl("MDS-LB", ICC_matrix),
    ICC_matrix_vs_raw_mismatch = !is.na(ICC_raw) & ICC_matrix != ICC_raw,
    WHO2022_matrix_vs_raw_mismatch = !is.na(WHO_2022_raw) & WHO_2022_matrix != WHO_2022_raw,
    raw_blast_category = case_when(
      is.na(BM_BLASTS_raw) ~ NA_character_,
      BM_BLASTS_raw < 5 ~ "<5%",
      BM_BLASTS_raw < 10 ~ "5-9%",
      BM_BLASTS_raw < 20 ~ "10-19%",
      TRUE ~ ">=20%"
    ),
    ICC_audit_note = case_when(
      ICC_matrix_low_blast & WHO2016_EB_matrix & !is.na(BM_BLASTS_raw) & BM_BLASTS_raw >= 5 ~
        "Matrix ICC is MDS-LB despite WHO2016 MDS-EB and raw BM blasts >=5%; likely ICC mapping/source mismatch.",
      ICC_matrix_vs_raw_mismatch ~
        "Matrix ICC differs from raw_values ICC.",
      TRUE ~ ""
    )
  ) %>%
  select(
    ID, ClusterNum, ClusterPlot,
    WHO_2016_matrix, WHO_2022_matrix, ICC_matrix,
    WHO_2016_raw, WHO_2022_raw, ICC_raw,
    IPSSR_ELN_raw, ELN2022_IPSSM_raw,
    AGE_raw, SEX_raw, BM_BLASTS_raw, HB_raw, PLT_raw, WBC_raw,
    HB_original, PLT_original, BM_BLAST_original, CYTO_IPSSR_original,
    BM_BLASTS_matrix_code, OS_matrix, OS_STATUS_matrix, OS_raw, OS_STATUS_raw,
    WHO2016_EB_matrix, ICC_matrix_low_blast, ICC_matrix_vs_raw_mismatch,
    WHO2022_matrix_vs_raw_mismatch, raw_blast_category, ICC_audit_note,
    n_mutated_genes, n_cytogenetic_lesions,
    mutated_genes, cytogenetic_lesions, molecular_profile,
    all_of(gene_cols), all_of(cyto_cols)
  )

diagnosis_counts <- bind_rows(
  patient_table %>% count(classification = "WHO_2016_matrix", diagnosis = WHO_2016_matrix, name = "n"),
  patient_table %>% count(classification = "WHO_2022_matrix", diagnosis = WHO_2022_matrix, name = "n"),
  patient_table %>% count(classification = "ICC_matrix", diagnosis = ICC_matrix, name = "n"),
  patient_table %>% count(classification = "WHO_2016_raw", diagnosis = WHO_2016_raw, name = "n"),
  patient_table %>% count(classification = "WHO_2022_raw", diagnosis = WHO_2022_raw, name = "n"),
  patient_table %>% count(classification = "ICC_raw", diagnosis = ICC_raw, name = "n")
) %>%
  arrange(classification, desc(n), diagnosis)

audit_summary <- tibble(
  metric = c(
    "patients",
    "missing_raw_BM_BLASTS",
    "missing_raw_HB",
    "missing_raw_PLT",
    "ICC_matrix_vs_raw_mismatch",
    "ICC_matrix_MDS_LB",
    "ICC_matrix_MDS_LB_with_WHO2016_EB_and_raw_BM_blasts_ge5",
    "ICC_raw_MDS_LB_with_WHO2016_EB_and_raw_BM_blasts_ge5",
    "raw_BM_BLASTS_median",
    "raw_BM_BLASTS_IQR_low",
    "raw_BM_BLASTS_IQR_high",
    "raw_HB_median",
    "raw_HB_IQR_low",
    "raw_HB_IQR_high",
    "raw_PLT_median",
    "raw_PLT_IQR_low",
    "raw_PLT_IQR_high",
    "raw_WBC_median",
    "raw_WBC_IQR_low",
    "raw_WBC_IQR_high"
  ),
  value = c(
    nrow(patient_table),
    sum(is.na(patient_table$BM_BLASTS_raw)),
    sum(is.na(patient_table$HB_raw)),
    sum(is.na(patient_table$PLT_raw)),
    sum(patient_table$ICC_matrix_vs_raw_mismatch, na.rm = TRUE),
    sum(patient_table$ICC_matrix == "MDS-LB", na.rm = TRUE),
    sum(
      patient_table$ICC_matrix == "MDS-LB" &
        patient_table$WHO2016_EB_matrix &
        !is.na(patient_table$BM_BLASTS_raw) &
        patient_table$BM_BLASTS_raw >= 5,
      na.rm = TRUE
    ),
    sum(
      patient_table$ICC_raw == "MDS-LB" &
        patient_table$WHO2016_EB_matrix &
        !is.na(patient_table$BM_BLASTS_raw) &
        patient_table$BM_BLASTS_raw >= 5,
      na.rm = TRUE
    ),
    median(patient_table$BM_BLASTS_raw, na.rm = TRUE),
    as.numeric(quantile(patient_table$BM_BLASTS_raw, 0.25, na.rm = TRUE)),
    as.numeric(quantile(patient_table$BM_BLASTS_raw, 0.75, na.rm = TRUE)),
    median(patient_table$HB_raw, na.rm = TRUE),
    as.numeric(quantile(patient_table$HB_raw, 0.25, na.rm = TRUE)),
    as.numeric(quantile(patient_table$HB_raw, 0.75, na.rm = TRUE)),
    median(patient_table$PLT_raw, na.rm = TRUE),
    as.numeric(quantile(patient_table$PLT_raw, 0.25, na.rm = TRUE)),
    as.numeric(quantile(patient_table$PLT_raw, 0.75, na.rm = TRUE)),
    median(patient_table$WBC_raw, na.rm = TRUE),
    as.numeric(quantile(patient_table$WBC_raw, 0.25, na.rm = TRUE)),
    as.numeric(quantile(patient_table$WBC_raw, 0.75, na.rm = TRUE))
  )
)

feature_counts <- bind_rows(
  target_profiles %>%
    select(all_of(gene_cols)) %>%
    summarise(across(everything(), ~sum(.x > 0, na.rm = TRUE))) %>%
    pivot_longer(everything(), names_to = "feature", values_to = "n") %>%
    mutate(feature_type = "gene"),
  target_profiles %>%
    select(all_of(cyto_cols)) %>%
    summarise(across(everything(), ~sum(.x > 0, na.rm = TRUE))) %>%
    pivot_longer(everything(), names_to = "feature", values_to = "n") %>%
    mutate(feature_type = "cytogenetic")
) %>%
  filter(n > 0) %>%
  mutate(percent = 100 * n / nrow(target_profiles)) %>%
  arrange(feature_type, desc(n), feature)

write_csv(patient_table, file.path(out_dir, "SuppS3_MDS_rearrangement_defined_AML_patient_profiles.csv"))
write_csv(
  patient_table,
  file.path(out_dir, "SuppS3_MDS_rearrangement_defined_AML_clinical_diagnosis_audit.csv")
)
write_csv(diagnosis_counts, file.path(out_dir, "SuppS3_MDS_rearrangement_defined_AML_diagnosis_counts.csv"))
write_csv(audit_summary, file.path(out_dir, "SuppS3_MDS_rearrangement_defined_AML_audit_summary.csv"))
write_csv(feature_counts, file.path(out_dir, "SuppS3_MDS_rearrangement_defined_AML_feature_counts.csv"))

message("Wrote ", nrow(patient_table), " patients to ", file.path(out_dir, "SuppS3_MDS_rearrangement_defined_AML_patient_profiles.csv"))
