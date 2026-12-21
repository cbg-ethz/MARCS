#!/usr/bin/env Rscript
# Harmonised per-cohort tables: the three discovery cohorts (Tazi et al., IWG-PM, Kewan et al.) and the MD Anderson
# validation cohort in one common format (same columns, names, units and codes).
#
#   Rscript scripts/build_cohort_tables.R        (from the repository root)
#
# Inputs : data/curated/master_v3.rds (discovery, 7,180 patients after exclusions)
#          data/source/validation/aml_data.rds, os_data.rds, risk_scores.rds (MD Anderson, 1,323 patients)
#          results/external_and_stability/external_full_1323.csv (frozen-model class of every MD Anderson patient)
# Outputs: data/cohorts/{tazi,iwgpm,kewan,mdanderson}.csv, data/cohorts/data_dictionary.csv,
#          data/cohorts/feature_availability.csv
# Values are not recomputed: every number comes from the files above; only names, units and codes are aligned.

suppressPackageStartupMessages(library(data.table))
ROOT <- Sys.getenv("MARCS_ROOT", normalizePath("."))
OUT <- file.path(ROOT, "data/cohorts"); dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

genes <- c("ASXL1","BCOR","CBL","CEBPA","CUX1","DNMT3A","ETV6","EZH2","FLT3","GATA2","GNAS","IDH1","IDH2","JAK2","KIT",
           "KRAS","MPL","NF1","NPM1","NRAS","PHF6","PTPN11","RAD21","RUNX1","SF3B1","SRSF2","STAG2","TET2","TP53","U2AF1",
           "WT1","ZRSR2")
cyto <- c(cyto_trisomy8 = "X.8", cyto_complex = "complex", cyto_del17p = "X.17", cyto_del5q = "X.5", cyto_del7q = "X.7",
          cyto_inv16 = "inv.16.", cyto_inv3 = "inv.3.", cyto_t6_9 = "t.6.9.", cyto_t8_21 = "t.8.21.", cyto_t9_11 = "t.9.11.",
          cyto_t9_22 = "t.9.22.", cyto_t_v_11 = "t.v.11.")
cls <- read.csv(file.path(ROOT, "docs/class_names.csv"), stringsAsFactors = FALSE, encoding = "UTF-8")
display <- setNames(cls$display, enc2utf8(cls$internal_level))
# earlier display labels found in stored result files -> internal identifier
v3 <- c("SRSF2-dominant" = "RUNX1/BCOR high-blast", "TET2-dominant low-blast" = "low-blast myelodysplastic/CMML-like",
        "fusion-enriched AML" = "rearrangement-defined AML")
to_display <- function(x) { x <- enc2utf8(as.character(x)); x <- ifelse(x %in% names(v3), v3[x], x); unname(display[x]) }

family <- function(x) {
  x <- as.character(x)
  ifelse(is.na(x), NA, ifelse(grepl("^AML", x), "AML", ifelse(grepl("^CMML", x), "CMML",
         ifelse(grepl("^MDS/MPN|^aCML", x), "MDS/MPN", ifelse(grepl("^MPN", x), "MPN", ifelse(x == "other", "other", "MDS"))))))
}
fix_hb <- function(x) ifelse(!is.na(x) & x > 25, x / 10, x)   # g/L recorded as g/dL (Table 1, footnote a)
risk_label <- function(x, prefix) {
  x <- sub(paste0("^", prefix, "_"), "", as.character(x)); x <- gsub("-", " ", x); x <- tolower(x)
  x <- sub("favorable", "favourable", x); ifelse(is.na(x) | x == "" | x == "na", NA, x)
}

common_cols <- c("ID", "cohort", "role", "diagnosis_source", "diagnosis_family", "who2022", "icc2022",
                 "age_years", "sex", "bm_blasts_pct", "pb_blasts_pct", "hb_g_dl", "hb_unit_corrected", "plt_10e9_l",
                 "wbc_10e9_l", genes, "cebpa_biallelic", names(cyto), "os_years", "os_status",
                 "aml_transformation_years", "aml_transformation_status", "treatment", "eln2022", "eln2024",
                 "ipssm_category", "ipssm_score", "marcs_class", "marcs_max_posterior", "in_analysis")

# ---------------- discovery cohorts ----------------
m <- as.data.table(readRDS(file.path(ROOT, "data/curated/master_v3.rds")))
internal <- enc2utf8(as.character(m$class))
stopifnot(all(internal %in% names(display)))
disc <- data.table(
  ID = m$ID,
  cohort = c(Tazi = "Tazi", Bernard = "IWG-PM", Kewan = "Kewan")[as.character(m$cohort)],
  role = "discovery",
  diagnosis_source = m$WHO_2016_preferred,
  diagnosis_family = family(m$WHO_2016_preferred),
  who2022 = m$WHO22, icc2022 = m$ICC22,
  age_years = m$AGE,
  sex = c(F = "female", M = "male")[as.character(m$SEX)],
  bm_blasts_pct = m$BM_BLASTS,
  pb_blasts_pct = as.numeric(m$pb_blast),
  hb_g_dl = fix_hb(m$HB), hb_unit_corrected = !is.na(m$HB) & m$HB > 25,
  plt_10e9_l = m$PLT, wbc_10e9_l = m$WBC
)
for (g in genes) disc[[g]] <- as.integer(m[[g]] > 0)
disc$cebpa_biallelic <- ifelse(m$cohort == "Tazi", as.integer(m$CEBPA_level == 2), NA_integer_)
for (k in names(cyto)) disc[[k]] <- as.integer(m[[cyto[[k]]]])
disc <- copy(disc); disc[, `:=`(os_years = m$OS_YEARS, os_status = as.integer(m$OS_STATUS),
            aml_transformation_years = ifelse(m$cohort == "Bernard", m$PFS_YEARS, NA_real_),
            aml_transformation_status = ifelse(m$cohort == "Bernard", as.integer(m$PFS_STATUS), NA_integer_),
            treatment = tolower(m$TreatmentGroup),
            eln2022 = risk_label(m$eln2022_table1, "ELN2022"),
            eln2024 = risk_label(m$eln2024_cat, "ELN2024"),
            ipssm_category = risk_label(m$ipssm_table1, "IPSSM"),
            ipssm_score = ifelse(is.na(m$ipssm_table1), NA_real_, m$IPSSM_score),
            marcs_class = unname(display[internal]),
            marcs_max_posterior = m$top1,
            in_analysis = TRUE)]

# ---------------- MD Anderson ----------------
a <- as.data.table(readRDS(file.path(ROOT, "data/source/validation/aml_data.rds")))
os <- readRDS(file.path(ROOT, "data/source/validation/os_data.rds"))
rs <- as.data.table(readRDS(file.path(ROOT, "data/source/validation/risk_scores.rds")))
ex <- fread(file.path(ROOT, "results/external_and_stability/external_full_1323.csv"), encoding = "UTF-8")
stopifnot(identical(a$UPI, rs$UPI), length(os$time) == nrow(a), setequal(ex$UPI, a$UPI))
ex <- ex[match(a$UPI, ex$UPI)]
mda_cyto <- c(cyto_trisomy8 = "CG_8", cyto_del5q = "CG_5", cyto_del7q = "CG_7", cyto_inv16 = "CG_inv16", cyto_t8_21 = "CG_8_21")
mda <- data.table(
  ID = a$UPI, cohort = "MD Anderson", role = "external validation",
  diagnosis_source = a$Dx, diagnosis_family = family(a$Dx), who2022 = NA_character_, icc2022 = NA_character_,
  age_years = a$age, sex = tolower(a$Gender), bm_blasts_pct = a$BM_Blast, pb_blasts_pct = a$PB_Blast,
  hb_g_dl = fix_hb(a$PB_HGB), hb_unit_corrected = !is.na(a$PB_HGB) & a$PB_HGB > 25,
  plt_10e9_l = a$PB_PLT, wbc_10e9_l = a$PB_WBC
)
for (g in genes) mda[[g]] <- if (g %in% names(a)) as.integer(a[[g]] > 0) else NA_integer_
mda$cebpa_biallelic <- NA_integer_
for (k in names(cyto)) mda[[k]] <- if (k %in% names(mda_cyto)) as.integer(a[[mda_cyto[[k]]]]) else NA_integer_
ml <- function(x, suffix) { x <- sub(paste0(" \\(", suffix, "\\)$"), "", as.character(x)); x <- tolower(x); sub("favorable", "favourable", x) }
mda <- copy(mda); mda[, `:=`(os_years = os$time / 12, os_status = as.integer(os$event),
           aml_transformation_years = NA_real_, aml_transformation_status = NA_integer_, treatment = NA_character_,
           eln2022 = ml(rs$eln2022, "ELN2022"), eln2024 = NA_character_,
           ipssm_category = ml(rs$ipssm, "IPSSM"), ipssm_score = NA_real_,
           marcs_class = to_display(ex$class),
           marcs_max_posterior = ex$max_posterior,
           in_analysis = a$Dx != "MPN")]
stopifnot(!anyNA(mda$marcs_class), sum(mda$in_analysis) == 1153)

all <- rbind(disc[, ..common_cols], mda[, ..common_cols])
files <- c(Tazi = "tazi.csv", "IWG-PM" = "iwgpm.csv", Kewan = "kewan.csv", "MD Anderson" = "mdanderson.csv")
for (co in names(files)) fwrite(all[cohort == co], file.path(OUT, files[[co]]), na = "NA")

# ---------------- dictionary and availability ----------------
desc <- c(
  ID = "Patient identifier of the source release", cohort = "Source cohort", role = "discovery (class learning) or external validation",
  diagnosis_source = "Diagnosis as recorded in the source (WHO 2016 for the discovery cohorts; AML/MDS/CMML/MPN for MD Anderson)",
  diagnosis_family = "AML, MDS, CMML, MDS/MPN, MPN or other, from diagnosis_source",
  who2022 = "Rule-based WHO 2022 diagnosis (Supplementary Methods S-M3)", icc2022 = "Rule-based ICC 2022 diagnosis (Supplementary Methods S-M3)",
  age_years = "Age at diagnosis, years", sex = "female / male", bm_blasts_pct = "Bone-marrow blasts, %", pb_blasts_pct = "Peripheral-blood blasts, %",
  hb_g_dl = "Haemoglobin, g/dL (values > 25 recorded in g/L divided by 10)", hb_unit_corrected = "TRUE if haemoglobin was converted from g/L",
  plt_10e9_l = "Platelets, 10^9/L", wbc_10e9_l = "White-cell count, 10^9/L",
  cebpa_biallelic = "1 if biallelic CEBPA (allelic state recorded only in the Tazi cohort)",
  os_years = "Overall survival time, years", os_status = "1 = death, 0 = censored",
  aml_transformation_years = "Time to recorded AML transformation or censoring, years (IWG-PM only)",
  aml_transformation_status = "1 = recorded AML transformation (IWG-PM only)",
  treatment = "intensive / non-intensive / untreated", eln2022 = "ELN2022 category (rule-based reconstruction for the discovery AML cohorts; source value for MD Anderson)",
  eln2024 = "ELN2024 category for less-intensive therapy (352 Tazi NCRI-UK patients)", ipssm_category = "IPSS-M category",
  ipssm_score = "Continuous IPSS-M score", marcs_class = "MARCS class (frozen model)", marcs_max_posterior = "Posterior probability of the assigned class",
  in_analysis = "FALSE for the 170 MD Anderson MPN patients, outside the MDS-AML spectrum")
for (g in genes) desc[[g]] <- paste0(g, " mutation: 1 = mutated, 0 = not detected")
for (k in names(cyto)) desc[[k]] <- paste0("Cytogenetic lesion (model input ", cyto[[k]], "): 1 = present, 0 = absent or not detected")
fwrite(data.table(column = common_cols, description = unname(desc[common_cols])), file.path(OUT, "data_dictionary.csv"))

avail <- rbindlist(lapply(names(files), function(co) {
  d <- all[cohort == co]
  data.table(cohort = co, column = common_cols, n = nrow(d), n_recorded = vapply(common_cols, function(v) sum(!is.na(d[[v]])), 1L))
}))
avail[, status := ifelse(n_recorded == n, "recorded", ifelse(n_recorded == 0, "not available (NA)", "partly recorded"))]
# structural zeros of the discovery input matrix (Supplementary Table S3A)
tr <- c("cyto_inv16", "cyto_inv3", "cyto_t6_9", "cyto_t8_21", "cyto_t9_11", "cyto_t9_22", "cyto_t_v_11")
avail[cohort == "Kewan" & column %in% tr, status := "not measured; coded 0 as in the model input"]
avail[cohort == "IWG-PM" & column %in% c("cyto_inv16", "cyto_t8_21"), status := "absent by cohort definition; coded 0"]
avail[cohort == "Kewan" & column %in% c("cyto_del5q", "cyto_del7q", "cyto_del17p"),
      status := "recorded; not coded within a complex karyotype"]
avail[cohort == "MD Anderson" & column == "GNAS", status := "recorded in the release; not used by the frozen-model projection"]
fwrite(dcast(avail, column ~ cohort, value.var = "status")[match(common_cols, column)], file.path(OUT, "feature_availability.csv"))
cat("written:", paste(files, collapse = ", "), "\n")
print(all[, .N, by = .(cohort, in_analysis)])
