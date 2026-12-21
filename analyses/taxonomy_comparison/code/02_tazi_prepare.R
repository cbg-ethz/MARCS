#!/usr/bin/env Rscript
# 02_tazi_prepare.R — attach the original Tazi et al. (Nat Commun 2022) 16 molecular classes to every MARCS patient of the
# Tazi cohort. Source: github Tazi_NatureC_AML, data/aml_prognosis_updated.tsv (training cohort, n=2,113) and
# data/full_data_validation.tsv (validation cohort, n=1,540); column 'princ_comp' = the single class per patient
# (the 'principal_component_*' one-hot columns encode the same assignment).
ROOT <- Sys.getenv("TAXCOMP_ROOT", "."); setwd(ROOT)
m <- read.csv("data/master_v3.csv", stringsAsFactors = FALSE, check.names = FALSE, na.strings = c("", "NA"))
tr <- read.delim("data/source_external/aml_prognosis_updated.tsv", check.names = FALSE)
va <- read.table("data/source_external/full_data_validation.tsv", header = TRUE, check.names = FALSE)
lab <- rbind(data.frame(ID = rownames(tr), tazi_raw = tr$princ_comp, tazi_overlap = tr$overlap, tazi_set = "training (NCRI/UK)"),
             data.frame(ID = rownames(va), tazi_raw = va$princ_comp, tazi_overlap = va$overlap, tazi_set = "validation (AMLSG)"))
# check one-hot consistency
oh <- function(d) { pc <- grep("^principal_component_", names(d), value = TRUE); sub("principal_component_", "", pc[max.col(d[, pc], ties.method = "first")]) }
stopifnot(all(oh(tr) == tr$princ_comp), all(oh(va) == va$princ_comp), !anyDuplicated(lab$ID))
names16 <- c(t_15_17 = "t(15;17)", inv_16 = "inv(16)", t_8_21 = "t(8;21)", t_11 = "t(v;11q23)/KMT2A", t_6_9 = "t(6;9)", inv_3 = "inv(3)",
             NPM1 = "NPM1", CEBPA_bi = "CEBPA biallelic", TP53_complex = "TP53/complex", sAML2 = "s-AML2 (>=2 s-AML genes)",
             sAML1 = "s-AML1 (1 s-AML gene)", WT1 = "WT1", Trisomies = "Trisomies", DNMT3A_IDH1_2 = "DNMT3A-IDH1/2",
             no_events = "No events", mNOS = "mNOS")
lab$tazi16 <- names16[lab$tazi_raw]
mt <- m[m$cohort == "Tazi", ]
x <- merge(mt, lab, by = "ID", all.x = TRUE, sort = FALSE)
stopifnot(sum(is.na(x$tazi16)) == 0)
disp <- c("rearrangement-defined AML" = "fusion-enriched AML", "low-blast myelodysplastic/CMML-like" = "TET2-dominant low-blast",
          "RUNX1/BCOR high-blast" = "SRSF2-dominant")
x$MARCS <- ifelse(x$class %in% names(disp), disp[x$class], x$class)
stopifnot(all(x$MARCS == x$class_display_v3))
keep <- c("ID", "tazi_set", "tazi_raw", "tazi16", "tazi_overlap", "MARCS", "AGE", "SEX", "OS_YEARS", "OS_STATUS", "BM_BLASTS", "HB", "PLT", "WBC",
          "eln2022_s6", "TG", "WHO22s", "ICC22s")
write.csv(x[, keep], "data/tazi_marcs_assignments.csv", row.names = FALSE)
cat("Tazi patients:", nrow(x), "| training:", sum(x$tazi_set == "training (NCRI/UK)"), "| validation:", sum(x$tazi_set != "training (NCRI/UK)"),
    "| with ELN2022:", sum(!is.na(x$eln2022_s6)), "| overlap flag:", sum(x$tazi_overlap == 1, na.rm = TRUE), "\n")
print(table(x$tazi16))
