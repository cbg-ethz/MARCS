# eln2027.R — rule-based reconstruction of the 2027 ELN genetic risk classification for patients receiving
# intensive chemotherapy (2027 ELN-IC; Döhner et al., Blood 2026, Table 5), from the harmonised binary features
# of the MARCS master table. Uses exactly the same input conventions as the ELN2022 reconstruction
# (pipeline/core_analyses/00_setup.R::eln2022_proxy_fun), so that differences between the two reflect the rules:
#   * any FLT3 mutation is scored as FLT3-ITD (ITD/TKD not distinguished in the harmonised data);
#   * any TP53 mutation is scored as adverse (variant allele fraction unavailable; ELN requires VAF >=10%);
#   * CEBPA bZIP in-frame InDel versus missense, DDX41 and UBTF-TD are not available; CEBPA is not scored as
#     favourable (as in the ELN2022 reconstruction) and DDX41/UBTF-TD cannot move a patient;
#   * t(9;22)/BCR::ABL1 is scored intermediate as listed in Table 5; tyrosine kinase inhibitor use was not recorded;
#   * t(8;16)/KAT6A::CREBBP and t(3q26.2;v) other than inv(3)/t(3;3) are not coded.
# Hierarchy (Table 5 and footnotes):
#   1. t(8;21) or inv(16)/t(16;16) -> favourable (co-mutations do not alter risk, footnotes c and j)
#   2. adverse cytogenetics: complex karyotype, -5/del(5q), -7, -17/abn(17p), inv(3)/t(3;3), t(6;9), t(v;11q23.3)
#      -> adverse (also with NPM1, footnote d)
#   3. NPM1 without FLT3-ITD -> favourable; NPM1 with FLT3-ITD -> intermediate. Myelodysplasia-related gene
#      mutations and RUNX1 are not adverse with favourable subtypes or with NPM1/FLT3-ITD (footnote j); NPM1 with
#      TP53 is not assigned adverse risk (footnote d)
#   4. t(9;11)/MLLT3::KMT2A -> intermediate (precedence over concurrent adverse gene mutations, footnote f)
#   5. TP53, ASXL1, BCOR, EZH2, SF3B1, SRSF2, STAG2, U2AF1, ZRSR2 or RUNX1 -> adverse
#   6. everything else, including t(9;22) and wild-type NPM1 with FLT3-ITD -> intermediate
g01 <- function(x) { x <- suppressWarnings(as.integer(x)); x[is.na(x)] <- 0L; x }

eln2027_ic_proxy <- function(df, labels = c("ELN2027_favorable", "ELN2027_intermediate", "ELN2027_adverse")) {
  f <- function(v) g01(df[[v]]) == 1L
  mr <- c("ASXL1", "BCOR", "EZH2", "SF3B1", "SRSF2", "STAG2", "U2AF1", "ZRSR2", "RUNX1")
  has_mr <- rowSums(sapply(mr, function(g) g01(df[[g]]))) > 0
  cbf <- f("t.8.21.") | f("inv.16.") | f("t.15.17.")   # t(15;17) kept as in the ELN2022 reconstruction (APL excluded)
  adv_cyto <- f("complex") | f("X.5") | f("X.7") | f("X.17") | f("inv.3.") | f("t.6.9.") | f("t.v.11.")
  npm1 <- f("NPM1"); flt3 <- f("FLT3")
  out <- rep(NA_character_, nrow(df))
  out[cbf] <- labels[1]
  out[is.na(out) & adv_cyto] <- labels[3]
  out[is.na(out) & npm1 & !flt3] <- labels[1]
  out[is.na(out) & npm1 & flt3] <- labels[2]
  out[is.na(out) & f("t.9.11.")] <- labels[2]
  out[is.na(out) & (f("TP53") | has_mr)] <- labels[3]
  out[is.na(out)] <- labels[2]
  out
}

# Reason for a change between the ELN2022 reconstruction and ELN2027 (first applicable reason). ELN2022 already
# applies its own hierarchy (NPM1 without FLT3-ITD favourable despite myelodysplasia-related gene mutations; t(9;11)
# intermediate despite adverse-risk gene mutations), so these patients do not change.
eln2027_change_reason <- function(df) {
  f <- function(v) g01(df[[v]]) == 1L
  mr <- c("ASXL1", "BCOR", "EZH2", "SF3B1", "SRSF2", "STAG2", "U2AF1", "ZRSR2", "RUNX1")
  has_mr <- rowSums(sapply(mr, function(g) g01(df[[g]]))) > 0
  adv_cyto <- f("complex") | f("X.5") | f("X.7") | f("X.17") | f("inv.3.") | f("t.6.9.") | f("t.v.11.")
  cbf <- f("t.8.21.") | f("inv.16.") | f("t.15.17.")
  r <- rep(NA_character_, nrow(df))
  base <- !cbf & !adv_cyto
  r[base & !f("t.9.11.") & f("NPM1") & f("TP53")] <- "NPM1 with TP53 (footnote d)"
  r[is.na(r) & base & !f("t.9.11.") & f("NPM1") & f("FLT3") & has_mr] <- "NPM1 with FLT3-ITD and MR gene/RUNX1 (footnote j)"
  r[is.na(r) & base & f("t.9.22.") & !has_mr & !f("TP53")] <- "t(9;22)/BCR::ABL1 (intermediate with TKI)"
  r
}

# ---------------------------------------------------------------------------------------------------------------------
# Less-intensive therapy (ELN-LI).
# 2024 ELN-LI (Döhner et al., Blood 2024): adverse TP53 mutation; intermediate FLT3-ITD, NRAS or KRAS mutation (TP53
# wild type); favourable all others. The rule reproduces the ELN2024 column of the Tazi release exactly (352/352).
eln2024_li_rule <- function(df, labels = c("ELN2024_favorable", "ELN2024_intermediate", "ELN2024_adverse")) {
  f <- function(v) g01(df[[v]]) == 1L
  ifelse(f("TP53"), labels[3], ifelse(f("ITD") | f("NRAS") | f("KRAS"), labels[2], labels[1]))
}
# 2027 ELN-LI (ELN2027 Table 6 of the PDF):
#   adverse      TP53 mutation; complex or monosomal karyotype; inv(3)/t(3;3) or other MECOM rearrangement
#   favourable   NPM1 or IDH2 mutation (IDH1 only with ivosidenib + azacitidine; DDX41) without FLT3-ITD, NRAS, KRAS
#                or PTPN11 mutation and without adverse factors
#   intermediate all others (including core-binding-factor AML and IDH1 without ivosidenib)
# Not available: DDX41 (not in the panel; would be favourable), TP53 allele fraction (any TP53 mutation is adverse),
# monosomal karyotype outside a complex karyotype, MECOM rearrangements other than inv(3)/t(3;3) and the WHO entity.
# IDH1-mutated AML is intermediate (no patient received ivosidenib).
eln2027_li_proxy <- function(df, labels = c("ELN2027LI_favorable", "ELN2027LI_intermediate", "ELN2027LI_adverse")) {
  f <- function(v) g01(df[[v]]) == 1L
  adverse <- f("TP53") | f("complex") | f("inv.3.") | (!is.na(df$WHO22s) & df$WHO22s == "AML-MECOM")
  signalling <- f("ITD") | f("NRAS") | f("KRAS") | f("PTPN11")
  fav <- (f("NPM1") | f("IDH2")) & !signalling
  ifelse(adverse, labels[3], ifelse(fav, labels[1], labels[2]))
}
eln2027_li_change_reason <- function(df) {
  f <- function(v) g01(df[[v]]) == 1L
  e24 <- eln2024_li_rule(df); e27 <- eln2027_li_proxy(df)
  adv_cyto <- f("complex") | f("inv.3.") | (!is.na(df$WHO22s) & df$WHO22s == "AML-MECOM")
  r <- rep(NA_character_, nrow(df))
  r[e24 != "ELN2024_adverse" & e27 == "ELN2027LI_adverse" & adv_cyto] <- "complex karyotype or MECOM (now adverse)"
  r[is.na(r) & e24 == "ELN2024_favorable" & e27 == "ELN2027LI_intermediate" & f("PTPN11") & (f("NPM1") | f("IDH2"))] <-
    "NPM1/IDH2 with PTPN11 (now intermediate)"
  r[is.na(r) & e24 == "ELN2024_favorable" & e27 == "ELN2027LI_intermediate" & f("IDH1") & !f("NPM1") & !f("IDH2")] <-
    "IDH1 without NPM1/IDH2 (favourable only with ivosidenib)"
  r[is.na(r) & e24 == "ELN2024_favorable" & e27 == "ELN2027LI_intermediate"] <-
    "no NPM1/IDH2 mutation (other subgroups now intermediate)"
  r
}
