#!/usr/bin/env Rscript
# Run from the repository root, or set MARCS_ROOT to it.
ROOT <- Sys.getenv("MARCS_ROOT", normalizePath("."))
# Rule-based WHO 6th edition / Classification Advancement Meeting (CAM) diagnoses
# (Arber et al., Blood 2026, BLD-2026-036595-CR1: Tables 11, 13, 18) for all 7,180 MARCS patients.
# Same inputs, proxies and assessability logic as the WHO 2022 / ICC 2022 rules in
# pipeline/class_analyses/C0v3_setup_labels.R, changed where CAM differs:
#  * AML-defining recurrent genetic abnormalities (AML-RGA) at >=5% blasts (BCR::ABL1 >=20%);
#    t(8;21), inv(16) and NPM1 define AML at any blast count; AML-RGA with >=5% blasts excludes MDS/MPN.
#  * MN with biallelic TP53 inactivation (MN-biTP53) at any blast count, with AML / MDS / MDS/MPN qualifier;
#    biallelic = IWG-PM multi-hit allelic state, or TP53 + -17/del(17p), or (integrated interpretation)
#    TP53 + complex karyotype. AML-RGA precede it in AML.
#  * Non-biallelic TP53: monoallelic (IWG-PM single-hit) or allelic state indeterminate (elsewhere);
#    precede AML-MR in AML, follow del(5q)/SF3B1 in MDS.
#  * MN with DDX41 mutation (IWG-PM only, where DDX41 was sequenced).
#  * AML-MR: gene mutations (ASXL1, BCOR, EZH2, SF3B1, SRSF2, STAG2, U2AF1, ZRSR2; RUNX1 removed) before
#    cytogenetics (CK, -5/del(5q), -7/del(7q), -17/del(17p)); history becomes a qualifier only.
#  * MDS: IB1/IB2 merged into MDS-IB (5-19%; 10-19% may be called MDS/AML); MDS-IB with del(5q) and with
#    SF3B1 (RUNX1 not exclusionary); RS >=15% without SF3B1 no longer defines MDS-SF3B1.
# Not available: UBTF-TD, der(1;7), MECOM/KMT2A/DEK::NUP214 in Kewan (residual assumption, as for WHO 2022),
# VAF thresholds, i(17q), CN-LOH outside IWG-PM, morphology and monocyte partitioning.
Sys.setenv(MARCS_ROOT = ROOT,
           MARCS_FIG_OUT = "/private/tmp/claude-501/s/228559783361/scratchpad/camfig")
MARCS_ROOT <- Sys.getenv("MARCS_ROOT")
suppressMessages(source(file.path(MARCS_ROOT, "pipeline/figure_code/00_style.R")))
OUT <- file.path(ROOT, "analyses/cam2026_diagnoses")
df <- master; n <- nrow(df); b <- bl(df); st <- new_state(n)
ge5 <- df$BM_BLASTS >= 5 | (b$pb_known & df$pb_blast >= 2)
s16 <- df$WHO_2016_raw
kmt <- (df$t.9.11. == 1 | df$t.v.11. == 1) & df$complex == 0 & df$NPM1 == 0
ddx <- df$cohort == "Bernard" & df$ipssm_mut_DDX41 %in% 1
bi  <- df$TP53 == 1 & ifelse(df$cohort == "Bernard", df$tp53_multi_src %in% 1, df$X.17 == 1 | df$complex == 1)
mono <- df$TP53 == 1 & !bi & df$cohort == "Bernard"
indet <- df$TP53 == 1 & !bi & df$cohort != "Bernard"
mdsmpn <- df$src_mdsmpn & !b$ge20
qual <- ifelse(b$ge20, "AML", ifelse(mdsmpn, "MDS/MPN", "MDS"))
# 1 AML-RGA
st <- fire(st, df$t.8.21. == 1, "AML-RUNX1::RUNX1T1", "C1 t(8;21), any blasts")
st <- fire(st, df$inv.16. == 1, "AML-CBFB::MYH11", "C1 inv(16), any blasts")
st <- fire(st, df$NPM1 == 1 & (ge5 | !mdsmpn), "AML-NPM1", "C1 NPM1 (any blasts; MDS/MPN needs >=5%)")
st <- fire(st, df$t.6.9. == 1 & ge5, "AML-DEK::NUP214", "C1 t(6;9), blasts >=5%")
st <- fire(st, df$inv.3. == 1 & ge5, "AML-MECOM", "C1 inv(3)/t(3;3), blasts >=5%")
st <- fire(st, kmt & ge5, "AML-KMT2A", "C1 t(9;11)/t(v;11) without CK, blasts >=5%")
st <- fire(st, df$CEBPA_level == 2 & ge5, "AML-CEBPA", "C1 CEBPA biallelic (bZIP proxy), blasts >=5%")
st <- fire(st, df$t.9.22. == 1 & b$ge20, "AML-BCR::ABL1", "C1 t(9;22), blasts >=20%")
st <- fire(st, df$t.9.22. == 1, "Not assessable", "C1x t(9;22) with blasts <20%")
# 2 MN-biTP53 (any blasts), qualifier by blast tier / MDS/MPN
st <- fire(st, bi, paste0("MN-biTP53 (", qual, ")"), ifelse(df$cohort == "Bernard", "C2 MN-biTP53: IWG-PM multi-hit",
             ifelse(df$X.17 == 1, "C2 MN-biTP53: TP53 + -17/del(17p)", "C2 MN-biTP53: TP53 + complex karyotype (integrated)")))
# 3 MDS/MPN (source diagnosis, blasts <20%)
st <- fire(st, mdsmpn & s16 == "CMML", "CMML", "C3 CMML (source)")
st <- fire(st, mdsmpn & s16 == "aCML", "MDS/MPN-N/aCML", "C3 aCML (source)")
st <- fire(st, mdsmpn & s16 == "MDS/MPN-RS-T" & df$SF3B1 == 1, "MDS/MPN-SF3B1-T", "C3 MDS/MPN-RS-T + SF3B1")
st <- fire(st, mdsmpn & s16 == "MDS/MPN-RS-T", "MDS/MPN-RS-T", "C3 MDS/MPN-RS-T, SF3B1 wt")
st <- fire(st, mdsmpn & s16 == "MDS/MPN-U", "MDS/MPN-NOS", "C3 MDS/MPN-U (source)")
# 4 AML >=20%: TP53 non-biallelic > DDX41 > MR genes > MR cytogenetics > NOS
st <- fire(st, b$ge20 & mono, "AML-TP53 monoallelic", "C4 AML monoallelic TP53")
st <- fire(st, b$ge20 & indet, "AML-TP53 indeterminate", "C4 AML TP53 allelic state indeterminate")
st <- fire(st, b$ge20 & ddx, "AML-DDX41", "C4 AML DDX41")
st <- fire(st, b$ge20 & mr_gene(df, MR_GENES_WHO), "AML-MR-Gen", "C4 AML MR gene")
st <- fire(st, b$ge20 & mr_cyto_who(df), "AML-MR-Cyto", "C4 AML MR cytogenetics")
st <- fire(st, b$ge20, "AML-NOS", "C4 AML NOS")
# 5 MDS (<20%)
st <- fire(st, ddx, "MDS-DDX41", "C5 MDS DDX41 (IWG-PM)")
st <- fire(st, iso_del5q(df) & b$low, "MDS-LB-del(5q)", "C5 MDS-LB del(5q)")
st <- fire(st, df$SF3B1 == 1 & b$low & df$RUNX1 == 0 & df$X.7 == 0 & df$inv.3. == 0 & df$complex == 0, "MDS-LB-SF3B1", "C5 MDS-LB SF3B1")
st <- fire(st, b$low & mono, "MDS-LB-TP53 monoallelic", "C5 MDS-LB monoallelic TP53")
st <- fire(st, b$low & indet, "MDS-LB-TP53 indeterminate", "C5 MDS-LB TP53 indeterminate")
st <- fire(st, b$low, "MDS-LB-NOS", "C5 MDS-LB NOS")
st <- fire(st, iso_del5q(df), "MDS-IB-del(5q)", "C5 MDS-IB del(5q)")
st <- fire(st, df$SF3B1 == 1 & df$X.7 == 0 & df$complex == 0, "MDS-IB-SF3B1", "C5 MDS-IB SF3B1")
st <- fire(st, mono, "MDS-IB-TP53 monoallelic", "C5 MDS-IB monoallelic TP53")
st <- fire(st, indet, "MDS-IB-TP53 indeterminate", "C5 MDS-IB TP53 indeterminate")
st <- fire(st, rep(TRUE, n), "MDS-IB-NOS", "C5 MDS-IB NOS (5-19%)")
stopifnot(!any(is.na(st$label)))
# assessability (as WHO 2022 v3): Kewan >=20% not RGA-defined; source AML with BM <20% and PB unknown, not resolved by RGA
defining <- grepl("^C1 ", st$rule)
na1 <- transloc_unmeasured(df) & b$ge20 & !defining & !grepl("^C2", st$rule)
na2 <- df$src_aml & !b$ge20 & !defining & !df$src_mdsmpn & !grepl("^C2", st$rule)
lab <- ifelse(na1 | na2, "Not assessable", st$label)
reason <- ifelse(grepl("^C1x", st$rule), "BCR::ABL1 with <20% blasts", ifelse(na1, "AML-defining translocations not measured (Kewan)",
          ifelse(na2, "source AML with BM blasts <20%; PB blasts not recorded", "")))
CAM_LEVELS <- c("AML-NPM1", "AML-RUNX1::RUNX1T1", "AML-CBFB::MYH11", "AML-DEK::NUP214", "AML-KMT2A", "AML-MECOM", "AML-BCR::ABL1", "AML-CEBPA",
  "MN-biTP53 (AML)", "AML-TP53 monoallelic", "AML-TP53 indeterminate", "AML-DDX41", "AML-MR-Gen", "AML-MR-Cyto", "AML-NOS",
  "MN-biTP53 (MDS)", "MN-biTP53 (MDS/MPN)", "MDS-DDX41", "MDS-LB-del(5q)", "MDS-LB-SF3B1", "MDS-LB-TP53 monoallelic", "MDS-LB-TP53 indeterminate", "MDS-LB-NOS",
  "MDS-IB-del(5q)", "MDS-IB-SF3B1", "MDS-IB-TP53 monoallelic", "MDS-IB-TP53 indeterminate", "MDS-IB-NOS",
  "CMML", "MDS/MPN-N/aCML", "MDS/MPN-SF3B1-T", "MDS/MPN-RS-T", "MDS/MPN-NOS", "Not assessable")
stopifnot(all(lab %in% CAM_LEVELS))
NEW <- c("TP53-complex", "SRSF2-dominant", "secondary-type AML", "ASXL1-dysplastic", "NPM1-mutant AML", "oligomutated", "fusion-enriched AML", "TET2-dominant", "SF3B1-dominant")
cls <- factor(NEW[match(as.character(df$class), CLASS_LEVELS)], levels = NEW)
res <- data.frame(ID = df$ID, cohort = df$cohort, class = cls, BM_BLASTS = df$BM_BLASTS, WHO2016 = s16, WHO2022 = as.character(df$WHO22s), ICC2022 = as.character(df$ICC22s),
                  CAM = lab, CAM_rule = ifelse(na1 | na2, paste0("C0 not assessable; rule: ", st$rule), st$rule), CAM_reason_na = reason)
write.csv(res, file.path(OUT, "CAM1_patient_labels.csv"), row.names = FALSE)
tab <- as.data.frame.matrix(table(factor(lab, levels = CAM_LEVELS), cls)); tab <- cbind(entity = rownames(tab), total = rowSums(tab), tab)
write.csv(tab, file.path(OUT, "CAM2_entity_by_class.csv"), row.names = FALSE)
x <- table(WHO2022 = res$WHO2022, CAM = factor(lab, levels = CAM_LEVELS)); write.csv(as.data.frame(x[, colSums(x) > 0]), file.path(OUT, "CAM3_WHO2022_to_CAM.csv"), row.names = FALSE)
print(tab[, 1:2]); cat("changed vs WHO 2022 (assessable both):", sum(res$WHO2022 != "Not assessable" & lab != "Not assessable" & res$WHO2022 != lab), "\n")
# key summaries for the text
mr <- lab %in% c("AML-MR-Gen", "AML-MR-Cyto"); cat("AML-MR (CAM) n=", sum(mr), "\n"); print(round(100 * prop.table(table(cls[mr])), 1))
bt <- grepl("MN-biTP53", lab); cat("MN-biTP53 n=", sum(bt), "\n"); print(round(100 * prop.table(table(cls[bt])), 1)); print(table(lab[bt]))
cat("TP53-complex members in MN-biTP53:", round(100 * mean(bt[cls == "TP53-complex"]), 1), "%\n")
save(res, tab, CAM_LEVELS, NEW, file = file.path(OUT, "cam_labels.RData"))
