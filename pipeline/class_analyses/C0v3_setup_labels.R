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
# C0v3_setup_labels.R — labels v3
#
# DROP-IN REPLACEMENT for label_analyses/C0_setup_labels.R: same objects (master, IWG, PATHS, WHO_SHORT,
# ICC_SHORT, WHO_LEVELS, ICC_LEVELS, shortw/shorti, who2022_classify/icc2022_classify, surv_lfs, ...)
# and the same columns, plus the v3 columns listed below. Outputs go to class_analyses/.
#   source(file.path(MARCS_ROOT, "pipeline/class_analyses/C0v3_setup_labels.R"))
#
# CHANGES v3 vs 6 Nov:
#  [19] KMT2A: an 11q23 feature (t(9;11)/t(v;11)) inside a complex karyotype is NOT a KMT2A fusion in the
#       PRIMARY labels (kmt2a_in_ck = FALSE is now the default). The 6 Nov rule is kept as sensitivity
#       columns WHO22_KMT2Ack_sens / ICC22_KMT2Ack_sens. WHO22_noKMT2Ack / ICC22_noKMT2Ack are kept for
#       backward compatibility and are now identical to WHO22 / ICC22.
#  [18] ICC: Kewan patients with marrow blasts 10-19% are NOT ASSESSABLE (ICC AML with recurrent genetic
#       abnormalities is diagnosed at >=10% and no translocation is recorded in Kewan) unless a measured
#       defining lesion fires (NPM1, CEBPA-bi). ICC22_prov = rule output with unmeasured translocations taken
#       as absent. WHO: the residual assumption (no MECOM / KMT2A / DEK::NUP214 rearrangement in Kewan
#       patients <20% blasts) is flagged in WHO22_missing.
#  [16] WHO MDS-biTP53 split by qualifying evidence (WHO22_biTP53_basis):
#         "allelic state (IWG-PM)" and "TP53 + -17/del(17p)"  -> WHO-conformant, label MDS-biTP53
#         "TP53 + CK only" (outside IWG-PM)                   -> NOT conformant, label "MDS with biallelic TP53
#           inactivation, presumptive (complex-karyotype surrogate)" (short "MDS-biTP53 (presumptive)")
#       Sensitivity column WHO22_biTP53strict: presumptive cases receive the blast-tier MDS entity instead.
#  [25] Documentation/flags: therapy-related qualifier (WHO "post cytotoxic therapy", ICC "therapy-related";
#       Tazi NCRI `secondary` == 3) in WHO22_qualifier / ICC22_qualifier, WHO22_full / ICC22_full;
#       BCR::ABL1 AML flagged provisional (CML-BP not excluded); direction of CEBPA misclassification
#       flagged; ICC MDS-SF3B1 exclusions as coded = del(5q), -7/del(7q), inv(3), complex karyotype, RUNX1;
#       SF3B1 VAF (WHO >=5%, ICC >=10%) assumed met (VAF unavailable); PB blasts used only where recorded
#       (IWG-PM) with the low-blast threshold PB <2% (no PB <1% criterion applied; flagged in ICC22_missing);
#       ICC +8 is an MR-cytogenetic abnormality (mr_cyto_icc), WHO +8 is not.
#  Also added (v3): class display names (class_display_v3; CLASS_DISPLAY_V3), IWG-PM treatment/HSCT variables
#  (iwg_hma, iwg_lenalidomid, iwg_chemotherapy, iwg_transplant, iwg_time_to_transplant_days, hsct_years),
#  IWG-PM karyotype string (iwg_karyotype), IPSS-R cytogenetic category (iwg_cyto_ipssr) and IWG-PM
#  molecular taxonomy group (iwg_molgroup, Bernard_IWG-PM_MDS.csv MOLECULAR_GROUP).
#
# ----- original 6 Nov header (rules otherwise unchanged) -----
# C0_setup_labels.R — 6 Nov 2026 MARCS analyses
#
# 1. Sources the frozen cohort (core_analyses/00_setup.R: `master`, n = 7,180) and the
#    old label helper (B0_labels_B.R: WHO_27 / ICC_27 = the labels behind the 27 Oct
#    S4/S5/Table 2, kept ONLY for old-vs-new comparisons; also top1/margin posteriors).
# 2. Redirects all outputs to label_analyses/ (tables/, figures/, frozen_numbers_C.json).
# 3. Re-derives WHO 2022 (Khoury et al, Leukemia 2022) and ICC 2022 (Arber et al, Blood
#    2022) labels for ALL 7,180 patients with explicit, ordered rules — one function per
#    classification: who2022_classify(), icc2022_classify(). Each returns, per patient,
#      label            the label (or "Not assessable")
#      label_prov       the provisional label = rule output when unmeasured inputs are
#                       taken as absent (used only in sensitivity analyses)
#      rule             the rule that fired (e.g. "W3a AML-MR: MR cytogenetics")
#      assessable       FALSE when a missing input could change the entity
#      reason_na        why not assessable
#      missing          ;-separated list of inputs that were missing / proxied
# 4. Adds endpoint columns: LFS (death or AML; IWG-PM) and the competing-risk coding of
#    AML transformation (cr_status 0 censored / 1 AML / 2 death without AML).
#
# INPUTS USED (per patient)
#   BM blasts (master BM_BLASTS = raw %, all 7,180); PB blasts (IWG-PM only,
#   IPSSM_df_clinical PB_BLAST, 1,982 of 2,281); the 32 genes; the 12 cytogenetic lesions
#   (+8, complex, -17/17p, -5/5q, -7/7q, inv(16), inv(3), t(6;9), t(8;21), t(9;11), t(9;22),
#   t(v;11)); CEBPA level (0 wt / 1 single / 2 biallelic — level 2 = all 108 Tazi "AML
#   CEBPAbi"); TP53 allelic state (IWG-PM: IPSSM_df_mut TP53multi, all 2,281); ring
#   sideroblasts (IWG-PM); history (Tazi NCRI subset: Tazi_NCRIUK_AML.csv `secondary`
#   2 = secondary AML after antecedent haematological disorder, 3 = therapy-related;
#   2,069 of 3,542 Tazi); source WHO 2016 diagnosis (MDS/MPN entities only).
# INPUTS NOT AVAILABLE ANYWHERE: TP53 VAF; CEBPA bZIP status; SF3B1 VAF; Auer rods;
#   monocyte-based CMML criteria (monocytes exist for IWG-PM but CMML is taken from the
#   source diagnosis, as instructed); morphology (dysplasia lineages, hypoplasia, fibrosis);
#   del(11q), del(12p), -13/13q, i(17q), idic(X)(q13), del(20q); germline status.
# =============================================================================

suppressPackageStartupMessages({
  source(file.path(MARCS_ROOT, "pipeline/core_analyses/00_setup.R"))
  source(file.path(MARCS_ROOT, "pipeline/core_analyses/B0_labels_B.R"))
})

PATHS$out     <- file.path(MARCS_ROOT, "pipeline/class_analyses")
PATHS$tables  <- file.path(PATHS$out, "tables")
PATHS$figures <- file.path(PATHS$out, "figures")
PATHS$frozen  <- file.path(PATHS$out, "frozen_numbers_D.json")
PATHS$figs6   <- file.path(PATHS$out, "figures")
LABEL_VERSION <- "v3"
for (p in c(PATHS$out, PATHS$tables, PATHS$figures, PATHS$figs6)) dir.create(p, showWarnings = FALSE, recursive = TRUE)

# -----------------------------------------------------------------------------
# Extra source inputs
# -----------------------------------------------------------------------------
clin_src <- read.delim(PATHS$ipssm_clin, stringsAsFactors = FALSE)
mut_src  <- read.delim(file.path(MARCS_ROOT, "data/source/IPSSM_df_mut.tsv"), stringsAsFactors = FALSE)
taz_src  <- read.csv(file.path(MARCS_ROOT, "data/source/Tazi_NCRIUK_AML.csv"), stringsAsFactors = FALSE)

isB <- master$cohort == "Bernard"; isT <- master$cohort == "Tazi"; isK <- master$cohort == "Kewan"
stopifnot(all(master$ID[isB] %in% mut_src$ID), all(master$ID[isB] %in% clin_src$ID))
ib <- match(master$ID, clin_src$ID); im <- match(master$ID, mut_src$ID); it <- match(master$ID, taz_src$ID)
master$pb_blast   <- ifelse(isB, clin_src$PB_BLAST[ib], NA_real_)
master$rs_pct     <- ifelse(isB, clin_src$RINGED_SIDEROBLASTS[ib], NA_real_)
master$mono_abs   <- ifelse(isB, clin_src$MONOCYTES[ib], NA_real_)
master$tp53_multi_src <- ifelse(isB, mut_src$TP53multi[im], NA_integer_)
master$flt3_itd_src   <- ifelse(isB, mut_src$FLT3_ITD[im], NA_integer_)
stopifnot(all(master$TP53[isB] == as.integer(mut_src$TP53[im[isB]] > 0)))       # harmonized TP53 = source TP53 (any)
master$tazi_secondary <- ifelse(isT & !is.na(it), taz_src$secondary[it], NA_integer_)
master$history_mds    <- ifelse(is.na(master$tazi_secondary), NA, master$tazi_secondary == 2)   # proxy: antecedent haematological disorder
master$therapy_related <- ifelse(is.na(master$tazi_secondary), NA, master$tazi_secondary == 3)
# v3: IWG-PM treatment / HSCT / karyotype / taxonomy (IPSSM_df_clinical.tsv; Bernard_IWG-PM_MDS.csv MOLECULAR_GROUP)
iwg_src <- read.csv(file.path(MARCS_ROOT, "data/source/Bernard_IWG-PM_MDS.csv"), stringsAsFactors = FALSE)
iw2 <- match(master$ID, iwg_src$ID)
for (v in c("hma", "lenalidomid", "chemotherapy", "transplant", "time_to_treatment_days", "time_to_transplant_days"))
  master[[paste0("iwg_", v)]] <- ifelse(isB, clin_src[[v]][ib], NA)
master$iwg_karyotype  <- ifelse(isB, clin_src$CYTOGENETICS[ib], NA_character_)
master$iwg_cyto_ipssr <- ifelse(isB, clin_src$CYTO_IPSSR[ib], NA_character_)
master$iwg_molgroup   <- ifelse(isB, iwg_src$MOLECULAR_GROUP[iw2], NA_character_)
master$hsct_years <- ifelse(isB & master$iwg_transplant %in% 1, master$iwg_time_to_transplant_days / 365.25, NA_real_)

# source WHO 2016 diagnosis families
src16 <- master$WHO_2016_raw
master$src_aml    <- grepl("^AML", src16)
master$src_mdsmpn <- src16 %in% c("CMML", "aCML", "MDS/MPN-RS-T", "MDS/MPN-U")

# -----------------------------------------------------------------------------
# Building blocks (vectorised, documented)
# -----------------------------------------------------------------------------
TRANSLOC <- c("t.8.21.", "inv.16.", "t.6.9.", "t.9.11.", "t.v.11.", "inv.3.", "t.9.22.")
# Measurement status of AML-defining translocations by cohort (B1_feature_coverage_by_cohort):
#   Tazi: all measured. IWG-PM: t(8;21)/inv(16) structural zeros (absent by cohort definition:
#   WHO 2016 MDS cohort, CBF-AML is AML irrespective of blasts) — others from karyotype.
#   Kewan: all seven structural zeros = NOT MEASURED.
transloc_unmeasured <- function(df) df$cohort == "Kewan"
cbf_unmeasured      <- function(df) df$cohort %in% c("Kewan", "Bernard")

MR_GENES_WHO <- c("ASXL1", "BCOR", "EZH2", "SF3B1", "SRSF2", "STAG2", "U2AF1", "ZRSR2")          # WHO 2022 (RUNX1 not MR)
MR_GENES_ICC <- c(MR_GENES_WHO, "RUNX1")                                                       # ICC 2022
mr_gene <- function(df, genes) rowSums(df[, genes]) > 0
# MR cytogenetics among the 12 available lesions
#   WHO 2022: complex, del(5q)/-5, -7/del(7q), del(17p)/-17   (+8 is NOT WHO MR; 11q/12p/13q/i17q/idicX unavailable)
#   ICC 2022: complex, del(5q)/-5, -7/del(7q), +8, del(17p)/-17 (del(20q)/12p/i17q/idicX unavailable)
mr_cyto_who <- function(df) df$complex == 1 | df$X.5 == 1 | df$X.7 == 1 | df$X.17 == 1
mr_cyto_icc <- function(df) mr_cyto_who(df) | df$X.8 == 1
# del(5q) "isolated": -5/5q feature, no complex karyotype, no -7/7q, at most one other lesion
iso_del5q <- function(df) {
  other <- c("X.8", "X.17", "inv.3.", "t.6.9.", "t.9.11.", "t.9.22.", "t.v.11.", "t.8.21.", "inv.16.")
  df$X.5 == 1 & df$complex == 0 & df$X.7 == 0 & rowSums(df[, other]) <= 1
}
# TP53 multi-hit: IWG-PM = source allelic state (Bernard 2020 definition: >=2 mutations, or
# mutation + deletion / cnLOH); elsewhere PROXY = TP53 mutated + (complex karyotype or -17/17p)
tp53_multihit <- function(df) ifelse(df$cohort == "Bernard", df$tp53_multi_src == 1,
                                     df$TP53 == 1 & (df$complex == 1 | df$X.17 == 1))
# blast tiers (BM always; PB only where recorded = IWG-PM)
bl <- function(df) {
  bm <- df$BM_BLASTS; pb <- df$pb_blast; pk <- !is.na(pb)
  list(bm = bm, pb = pb, pb_known = pk,
       ge20 = bm >= 20 | (pk & pb >= 20),
       ge10 = bm >= 10 | (pk & pb >= 10),
       who_ib2 = bm >= 10 | (pk & pb >= 5),
       who_ib1 = bm >= 5  | (pk & pb >= 2),
       icc_eb  = bm >= 5  | (pk & pb >= 2),
       low     = bm < 5 & (!pk | pb < 2))
}

new_state <- function(n) data.frame(label = rep(NA_character_, n), rule = NA_character_, stringsAsFactors = FALSE)
fire <- function(st, cond, label, rule) {
  cond[is.na(cond)] <- FALSE
  idx <- is.na(st$label) & cond
  st$label[idx] <- if (length(label) == 1) label else label[idx]
  st$rule[idx]  <- if (length(rule) == 1) rule else rule[idx]
  st
}
paste_flags <- function(...) { l <- list(...); out <- rep("", length(l[[1]]))
  for (x in l) out <- ifelse(x$cond, ifelse(out == "", x$txt, paste(out, x$txt, sep = "; ")), out); out }

# -----------------------------------------------------------------------------
# WHO 2022 (5th edition) — Khoury et al, Leukemia 2022
#   v3: kmt2a_in_ck = FALSE (PRIMARY): 11q23 + complex karyotype is not taken as a KMT2A fusion;
#   TRUE = the 6 Nov rule, kept as sensitivity.
#   bitp53_presumptive = "label" (primary): TP53 + CK without -17/17p outside IWG-PM -> presumptive biTP53;
#   "blasttier": those patients fall through to the blast-tier MDS entity (sensitivity WHO22_biTP53strict).
# -----------------------------------------------------------------------------
who2022_classify <- function(df, kmt2a_in_ck = FALSE, bitp53_presumptive = c("label", "blasttier")) {
  bitp53_presumptive <- match.arg(bitp53_presumptive)
  n <- nrow(df); b <- bl(df); st <- new_state(n)
  kmt <- (df$t.9.11. == 1 | df$t.v.11. == 1) & (kmt2a_in_ck | df$complex == 0) & df$NPM1 == 0   # NPM1 (molecular) precedes a karyotypic 11q23 feature (2 Tazi patients; source = AML-NPM1)
  # W1 AML with defining genetic abnormalities (no blast threshold, except BCR::ABL1 and CEBPA >= 20%)
  st <- fire(st, df$t.8.21. == 1, "AML with RUNX1::RUNX1T1", "W1 defining genetic abnormality: t(8;21)")
  st <- fire(st, df$inv.16. == 1, "AML with CBFB::MYH11", "W1 defining genetic abnormality: inv(16)")
  st <- fire(st, df$t.6.9. == 1, "AML with DEK::NUP214", "W1 defining genetic abnormality: t(6;9)")
  st <- fire(st, kmt, "AML with KMT2A rearrangement", "W1 defining genetic abnormality: t(9;11)/t(v;11)")
  st <- fire(st, df$inv.3. == 1, "AML with MECOM rearrangement", "W1 defining genetic abnormality: inv(3)/t(3;3)")
  st <- fire(st, df$NPM1 == 1, "AML with NPM1 mutation", "W1 defining genetic abnormality: NPM1")
  st <- fire(st, df$t.9.22. == 1 & b$ge20, "AML with BCR::ABL1", "W1 defining genetic abnormality: t(9;22), blasts >=20%")
  st <- fire(st, df$t.9.22. == 1 & !b$ge20, "Not assessable", "W1x t(9;22) with blasts <20% (CML vs MDS not resolvable)")
  st <- fire(st, df$CEBPA_level == 2 & b$ge20, "AML with CEBPA mutation", "W1 defining genetic abnormality: CEBPA biallelic, blasts >=20%")
  # W2 MDS/MPN (source WHO 2016 diagnosis; monocytosis / proliferative criteria not in the data), blasts < 20%
  s16 <- df$WHO_2016_raw
  st <- fire(st, df$src_mdsmpn & !b$ge20 & s16 == "CMML", "CMML", "W2 MDS/MPN from source WHO 2016: CMML")
  st <- fire(st, df$src_mdsmpn & !b$ge20 & s16 == "aCML", "MDS/MPN with neutrophilia", "W2 MDS/MPN from source WHO 2016: aCML")
  st <- fire(st, df$src_mdsmpn & !b$ge20 & s16 == "MDS/MPN-RS-T" & df$SF3B1 == 1, "MDS/MPN with SF3B1 mutation and thrombocytosis", "W2 MDS/MPN from source: MDS/MPN-RS-T + SF3B1")
  st <- fire(st, df$src_mdsmpn & !b$ge20 & s16 == "MDS/MPN-RS-T", "MDS/MPN with ring sideroblasts and thrombocytosis", "W2 MDS/MPN from source: MDS/MPN-RS-T, SF3B1 wt")
  st <- fire(st, df$src_mdsmpn & !b$ge20 & s16 == "MDS/MPN-U", "MDS/MPN, NOS", "W2 MDS/MPN from source WHO 2016: MDS/MPN-U")
  # W3 AML, >= 20% blasts: MR (cytogenetics > genes > history) else defined by differentiation
  st <- fire(st, b$ge20 & mr_cyto_who(df), "AML, myelodysplasia-related", "W3a AML-MR: MR cytogenetics")
  st <- fire(st, b$ge20 & mr_gene(df, MR_GENES_WHO), "AML, myelodysplasia-related", "W3b AML-MR: MR gene mutation")
  st <- fire(st, b$ge20 & df$history_mds %in% TRUE, "AML, myelodysplasia-related", "W3c AML-MR: history of antecedent haematological disorder")
  st <- fire(st, b$ge20, "AML, defined by differentiation", "W3d AML defined by differentiation")
  # W4 MDS (< 20% blasts)
  mh <- tp53_multihit(df)
  bi_conf <- df$TP53 == 1 & ifelse(df$cohort == "Bernard", df$tp53_multi_src %in% 1, df$X.17 == 1)
  bi_pres <- df$TP53 == 1 & df$cohort != "Bernard" & df$complex == 1 & df$X.17 == 0
  st <- fire(st, bi_conf, "MDS with biallelic TP53 inactivation",
             ifelse(df$cohort == "Bernard", "W4a MDS-biTP53: multi-hit (IWG-PM allelic state)", "W4a MDS-biTP53: TP53 mutation + -17/del(17p) (WHO-conformant)"))
  if (bitp53_presumptive == "label")
    st <- fire(st, bi_pres, "MDS with biallelic TP53 inactivation, presumptive (complex-karyotype surrogate)", "W4a' MDS-biTP53 presumptive: TP53 + complex karyotype only (not WHO-conformant)")
  st <- fire(st, iso_del5q(df) & b$low, "MDS with low blasts and isolated 5q deletion", "W4b MDS-5q: del(5q) +/-1 other (not -7), no CK, BM <5% (PB <2%)")
  st <- fire(st, df$SF3B1 == 1 & b$low & df$X.5 == 0 & df$X.7 == 0 & df$complex == 0, "MDS with low blasts and SF3B1 mutation", "W4c MDS-SF3B1: SF3B1, BM <5%, no del(5q)/-7/CK")
  st <- fire(st, df$SF3B1 == 0 & df$rs_pct >= 15 & b$low & df$X.5 == 0 & df$X.7 == 0 & df$complex == 0, "MDS with low blasts and SF3B1 mutation", "W4c' MDS-LB-RS: ring sideroblasts >=15% (IWG-PM), SF3B1 wt")
  st <- fire(st, b$who_ib2, "MDS with increased blasts-2", "W4d MDS-IB2: BM 10-19% or PB 5-19%")
  st <- fire(st, b$who_ib1, "MDS with increased blasts-1", "W4e MDS-IB1: BM 5-9% or PB 2-4%")
  st <- fire(st, rep(TRUE, n), "MDS with low blasts", "W4f MDS-LB: BM <5% (PB <2% where recorded)")
  stopifnot(!any(is.na(st$label)))
  # assessability
  defining <- grepl("^W1 ", st$rule)
  na1 <- transloc_unmeasured(df) & b$ge20 & !defining
  na2 <- df$src_aml & !b$ge20 & !defining & !df$src_mdsmpn
  na3 <- grepl("^W1x", st$rule)
  reason <- ifelse(na3, "BCR::ABL1 with <20% blasts",
            ifelse(na1, paste0("AML-defining translocations not measured (Kewan)", ifelse(df$WHO_2016_raw == "MDS-EB2", "; source WHO 2016 MDS-EB2 despite BM >=20%", "")),
            ifelse(na2, "source AML diagnosis with BM blasts <20%; PB blasts not recorded", "")))
  prov <- st$label
  prov[na3] <- "BCR::ABL1, blasts <20%"
  if (any(na2)) {   # provisional label for na2 = what BM-only rules give (re-run W4 on them)
    st2 <- new_state(n);
    st2 <- fire(st2, bi_conf, "MDS with biallelic TP53 inactivation", "")
    if (bitp53_presumptive == "label") st2 <- fire(st2, bi_pres, "MDS with biallelic TP53 inactivation, presumptive (complex-karyotype surrogate)", "")
    st2 <- fire(st2, iso_del5q(df) & b$low, "MDS with low blasts and isolated 5q deletion", "")
    st2 <- fire(st2, df$SF3B1 == 1 & b$low & df$X.5 == 0 & df$X.7 == 0 & df$complex == 0, "MDS with low blasts and SF3B1 mutation", "")
    st2 <- fire(st2, b$who_ib2, "MDS with increased blasts-2", ""); st2 <- fire(st2, b$who_ib1, "MDS with increased blasts-1", "")
    st2 <- fire(st2, rep(TRUE, n), "MDS with low blasts", "")
    prov[na2] <- st2$label[na2]
  }
  assess <- !(na1 | na2 | na3)
  lab <- ifelse(assess, st$label, "Not assessable")
  rule <- ifelse(na2, "W0 source AML with BM <20% (PB unknown)", st$rule)
  missing <- paste_flags(
    list(cond = transloc_unmeasured(df), txt = "translocations not measured"),
    list(cond = df$cohort == "Bernard", txt = "t(8;21)/inv(16) absent by cohort definition"),
    list(cond = !b$pb_known, txt = "PB blasts not recorded"),
    list(cond = df$TP53 == 1 & df$cohort != "Bernard", txt = "TP53 allelic state proxied"),
    list(cond = df$CEBPA_level == 1, txt = "single CEBPA mutation: bZIP status unknown"),
    list(cond = b$ge20 & is.na(df$history_mds), txt = "history not recorded"),
    list(cond = df$src_mdsmpn, txt = "MDS/MPN from source diagnosis"),
    list(cond = df$SF3B1 == 1, txt = "SF3B1 VAF unknown"),
    list(cond = (df$t.9.11. == 1 | df$t.v.11. == 1) & df$complex == 1, txt = "11q23 feature in complex karyotype (KMT2A fusion unconfirmed; not KMT2A-r in v3 primary)"),
    list(cond = transloc_unmeasured(df) & !b$ge20, txt = "WHO residual assumption: no MECOM/KMT2A/DEK::NUP214 rearrangement (not measured)"),
    list(cond = df$t.9.22. == 1 & b$ge20, txt = "BCR::ABL1 AML provisional: CML in blast phase not excluded"),
    list(cond = df$CEBPA_level == 2, txt = "CEBPA biallelic used as bZIP proxy (over-call if no bZIP mutation)"),
    list(cond = df$CEBPA_level == 1, txt = "CEBPA single mutation: possible under-call of AML-CEBPA (single bZIP qualifies)"),
    list(cond = bi_pres & bitp53_presumptive == "label", txt = "biTP53 by complex-karyotype surrogate only (not WHO-conformant)"))
  basis <- ifelse(df$TP53 == 1 & df$cohort == "Bernard" & df$tp53_multi_src %in% 1, "allelic state (IWG-PM)",
           ifelse(df$TP53 == 1 & df$cohort != "Bernard" & df$X.17 == 1, "TP53 + -17/del(17p)", ifelse(bi_pres, "TP53 + CK only", "")))
  data.frame(label = lab, label_prov = prov, rule = rule, assessable = assess, reason_na = reason, missing = missing, bitp53_basis = basis, stringsAsFactors = FALSE)
}

# -----------------------------------------------------------------------------
# ICC 2022 — Arber et al, Blood 2022
# -----------------------------------------------------------------------------
icc2022_classify <- function(df, kmt2a_in_ck = FALSE) {
  n <- nrow(df); b <- bl(df); st <- new_state(n)
  k911 <- df$t.9.11. == 1 & (kmt2a_in_ck | df$complex == 0) & df$NPM1 == 0
  kv11 <- df$t.v.11. == 1 & (kmt2a_in_ck | df$complex == 0) & df$NPM1 == 0
  # I1 AML with recurrent genetic abnormalities: >= 10% blasts (BCR::ABL1 >= 20%)
  st <- fire(st, b$ge10 & df$t.8.21. == 1, "AML with t(8;21)/RUNX1::RUNX1T1", "I1 recurrent abnormality: t(8;21), blasts >=10%")
  st <- fire(st, b$ge10 & df$inv.16. == 1, "AML with inv(16)/CBFB::MYH11", "I1 recurrent abnormality: inv(16), blasts >=10%")
  st <- fire(st, b$ge10 & df$t.6.9. == 1, "AML with t(6;9)/DEK::NUP214", "I1 recurrent abnormality: t(6;9), blasts >=10%")
  st <- fire(st, b$ge10 & k911, "AML with t(9;11)/MLLT3::KMT2A", "I1 recurrent abnormality: t(9;11), blasts >=10%")
  st <- fire(st, b$ge10 & kv11, "AML with other KMT2A rearrangements", "I1 recurrent abnormality: t(v;11), blasts >=10%")
  st <- fire(st, b$ge10 & df$inv.3. == 1, "AML with inv(3)/t(3;3)/GATA2;MECOM", "I1 recurrent abnormality: inv(3)/t(3;3), blasts >=10%")
  st <- fire(st, b$ge10 & df$NPM1 == 1, "AML with mutated NPM1", "I1 recurrent abnormality: NPM1, blasts >=10%")
  st <- fire(st, b$ge10 & df$CEBPA_level == 2, "AML with in-frame bZIP CEBPA mutations", "I1 recurrent abnormality: CEBPA biallelic (bZIP proxy), blasts >=10%")
  st <- fire(st, b$ge20 & df$t.9.22. == 1, "AML with t(9;22)/BCR::ABL1", "I1 recurrent abnormality: t(9;22), blasts >=20%")
  st <- fire(st, b$ge10 & !b$ge20 & df$t.9.22. == 1, "Not assessable", "I1x t(9;22) with 10-19% blasts (CML-AP/BP vs MDS/AML)")
  # I2 MDS/MPN from source WHO 2016 diagnosis, < 20% blasts
  s16 <- df$WHO_2016_raw
  st <- fire(st, df$src_mdsmpn & !b$ge20 & s16 == "CMML", "CMML", "I2 MDS/MPN from source WHO 2016: CMML")
  st <- fire(st, df$src_mdsmpn & !b$ge20 & s16 == "aCML", "aCML", "I2 MDS/MPN from source WHO 2016: aCML")
  st <- fire(st, df$src_mdsmpn & !b$ge20 & s16 == "MDS/MPN-RS-T" & df$SF3B1 == 1, "MDS/MPN with thrombocytosis and SF3B1 mutation", "I2 MDS/MPN from source: MDS/MPN-RS-T + SF3B1")
  st <- fire(st, df$src_mdsmpn & !b$ge20 & s16 == "MDS/MPN-RS-T", "MDS/MPN-RS-T, NOS", "I2 MDS/MPN from source: MDS/MPN-RS-T, SF3B1 wt")
  st <- fire(st, df$src_mdsmpn & !b$ge20 & s16 == "MDS/MPN-U", "MDS/MPN, NOS", "I2 MDS/MPN from source WHO 2016: MDS/MPN-U")
  # I3 TP53 family (VAF >= 10% required by ICC: VAF not available in any cohort -> assumed met)
  mh <- tp53_multihit(df)
  st <- fire(st, df$TP53 == 1 & b$ge20, "AML with mutated TP53", "I3a AML-TP53: TP53 mutated, blasts >=20% (VAF unknown)")
  st <- fire(st, df$TP53 == 1 & b$ge10, "MDS/AML with mutated TP53", "I3b MDS/AML-TP53: TP53 mutated, blasts 10-19% (VAF unknown)")
  st <- fire(st, df$TP53 == 1 & (mh | df$complex == 1), "MDS with mutated TP53",
             ifelse(df$cohort == "Bernard", ifelse(df$tp53_multi_src == 1, "I3c MDS-TP53: multi-hit (IWG-PM allelic state)", "I3c MDS-TP53: single-hit + complex karyotype (IWG-PM)"),
                    ifelse(df$complex == 1, "I3c MDS-TP53: TP53 + complex karyotype", "I3c MDS-TP53: multi-hit proxy TP53 + -17/17p")))
  # I4 >= 10% blasts: MR gene > MR cytogenetic > NOS
  tierA <- ifelse(b$ge20, "AML", "MDS/AML")
  st <- fire(st, b$ge10 & mr_gene(df, MR_GENES_ICC), paste(tierA, "with myelodysplasia-related gene mutations"), paste0("I4a ", tierA, " MR gene mutation"))
  st <- fire(st, b$ge10 & mr_cyto_icc(df), paste(tierA, "with myelodysplasia-related cytogenetic abnormalities"), paste0("I4b ", tierA, " MR cytogenetics"))
  st <- fire(st, b$ge10, ifelse(b$ge20, "AML, NOS", "MDS/AML, NOS"), paste0("I4c ", tierA, " NOS"))
  # I5 MDS (< 10%)
  st <- fire(st, iso_del5q(df) & b$low, "MDS with del(5q)", "I5a MDS-del(5q): del(5q) +/-1 other (not -7), no CK, BM <5%")
  st <- fire(st, df$SF3B1 == 1 & b$low & df$X.5 == 0 & df$X.7 == 0 & df$complex == 0 & df$inv.3. == 0 & df$RUNX1 == 0,
             "MDS with mutated SF3B1", "I5b MDS-SF3B1: SF3B1 (VAF unknown), BM <5%, no del(5q)/-7/inv(3)/CK/RUNX1")
  st <- fire(st, b$icc_eb, "MDS with excess blasts", "I5c MDS-EB: BM 5-9% or PB 2-9%")
  st <- fire(st, rep(TRUE, n), "MDS, NOS", "I5d MDS, NOS: BM <5% (PB <2% where recorded)")
  stopifnot(!any(is.na(st$label)))
  defining <- grepl("^I1 ", st$rule)
  na1 <- transloc_unmeasured(df) & b$ge10 & !defining           # v3 [item 18]: ICC acts at >=10%; Kewan translocations not measured
  na2 <- df$src_aml & !b$ge20 & !defining & !df$src_mdsmpn       # source AML, BM <20%, PB unknown -> AML vs MDS/AML vs MDS unresolved
  na3 <- grepl("^I1x", st$rule)
  reason <- ifelse(na3, "BCR::ABL1 with 10-19% blasts",
            ifelse(na1, ifelse(b$ge20, paste0("AML-defining translocations not measured (Kewan)", ifelse(df$WHO_2016_raw == "MDS-EB2", "; source WHO 2016 MDS-EB2 despite BM >=20%", "")),
                               "blasts 10-19%: ICC AML-defining recurrent translocations (threshold 10%) not measured (Kewan)"),
            ifelse(na2, "source AML diagnosis with BM blasts <20%; PB blasts not recorded", "")))
  prov <- st$label; prov[na3] <- "BCR::ABL1, blasts 10-19%"
  assess <- !(na1 | na2 | na3)
  lab <- ifelse(assess, st$label, "Not assessable")
  rule <- ifelse(na2, paste0("I0 source AML with BM <20% (PB unknown); BM-only rule: ", st$rule), st$rule)
  missing <- paste_flags(
    list(cond = transloc_unmeasured(df), txt = "translocations not measured"),
    list(cond = df$cohort == "Bernard", txt = "t(8;21)/inv(16) absent by cohort definition"),
    list(cond = !b$pb_known, txt = "PB blasts not recorded"),
    list(cond = df$TP53 == 1, txt = "TP53 VAF unknown"),
    list(cond = df$TP53 == 1 & df$cohort != "Bernard", txt = "TP53 allelic state proxied"),
    list(cond = df$CEBPA_level >= 1, txt = "CEBPA bZIP status unknown"),
    list(cond = df$src_mdsmpn, txt = "MDS/MPN from source diagnosis"),
    list(cond = df$SF3B1 == 1, txt = "SF3B1 VAF unknown"),
    list(cond = (df$t.9.11. == 1 | df$t.v.11. == 1) & df$complex == 1, txt = "11q23 feature in complex karyotype (KMT2A fusion unconfirmed; not KMT2A-r in v3 primary)"),
    list(cond = df$t.9.22. == 1 & b$ge20, txt = "BCR::ABL1 AML provisional: CML in blast phase not excluded"),
    list(cond = df$SF3B1 == 1 & b$low & !is.na(df$pb_blast) & df$pb_blast >= 1, txt = "MDS-SF3B1 range with PB blasts 1-<2% (PB <1% criterion not applied)"))
  data.frame(label = lab, label_prov = prov, rule = rule, assessable = assess, reason_na = reason, missing = missing, stringsAsFactors = FALSE)
}

# -----------------------------------------------------------------------------
# Apply to all 7,180 patients
# -----------------------------------------------------------------------------
W <- who2022_classify(master); I <- icc2022_classify(master)
master$WHO22 <- W$label; master$WHO22_prov <- W$label_prov; master$WHO22_rule <- W$rule
master$WHO22_assessable <- W$assessable; master$WHO22_reason_na <- W$reason_na; master$WHO22_missing <- W$missing
master$ICC22 <- I$label; master$ICC22_prov <- I$label_prov; master$ICC22_rule <- I$rule
master$ICC22_assessable <- I$assessable; master$ICC22_reason_na <- I$reason_na; master$ICC22_missing <- I$missing
# sensitivity: 11q23 within complex karyotype not taken as KMT2A-r
master$WHO22_biTP53_basis <- W$bitp53_basis
# backward-compatible columns (6 Nov sensitivity = v3 primary) + v3 sensitivity columns
master$WHO22_noKMT2Ack <- W$label
master$ICC22_noKMT2Ack <- I$label
master$WHO22_KMT2Ack_sens <- who2022_classify(master, kmt2a_in_ck = TRUE)$label     # 6 Nov primary rule
master$ICC22_KMT2Ack_sens <- icc2022_classify(master, kmt2a_in_ck = TRUE)$label
master$WHO22_biTP53strict <- who2022_classify(master, bitp53_presumptive = "blasttier")$label
# therapy-related qualifier (WHO 2022 'post cytotoxic therapy'; ICC 2022 'therapy-related'); does not change the entity
master$WHO22_qualifier <- ifelse(master$therapy_related %in% TRUE, "post cytotoxic therapy", "")
master$ICC22_qualifier <- ifelse(master$therapy_related %in% TRUE, "therapy-related", "")
master$WHO22_full <- ifelse(master$WHO22_qualifier != "" & master$WHO22 != "Not assessable", paste0(master$WHO22, ", post cytotoxic therapy"), master$WHO22)
master$ICC22_full <- ifelse(master$ICC22_qualifier != "" & master$ICC22 != "Not assessable", paste0(master$ICC22, ", therapy-related"), master$ICC22)
master$tp53_mh <- tp53_multihit(master) & master$TP53 == 1

# Short labels (tables / figures) — WHO 2022 / ICC 2022 terminology, abbreviated
WHO_SHORT <- c("AML with NPM1 mutation" = "AML-NPM1", "AML with RUNX1::RUNX1T1" = "AML-RUNX1::RUNX1T1", "AML with CBFB::MYH11" = "AML-CBFB::MYH11",
  "AML with DEK::NUP214" = "AML-DEK::NUP214", "AML with KMT2A rearrangement" = "AML-KMT2A", "AML with MECOM rearrangement" = "AML-MECOM",
  "AML with BCR::ABL1" = "AML-BCR::ABL1", "AML with CEBPA mutation" = "AML-CEBPA", "AML, myelodysplasia-related" = "AML-MR",
  "AML, defined by differentiation" = "AML-DD", "MDS with biallelic TP53 inactivation" = "MDS-biTP53",
  "MDS with biallelic TP53 inactivation, presumptive (complex-karyotype surrogate)" = "MDS-biTP53 (presumptive)",
  "MDS with low blasts and isolated 5q deletion" = "MDS-5q", "MDS with low blasts and SF3B1 mutation" = "MDS-SF3B1",
  "MDS with increased blasts-2" = "MDS-IB2", "MDS with increased blasts-1" = "MDS-IB1", "MDS with low blasts" = "MDS-LB",
  "CMML" = "CMML", "MDS/MPN with neutrophilia" = "MDS/MPN-N", "MDS/MPN with SF3B1 mutation and thrombocytosis" = "MDS/MPN-SF3B1-T",
  "MDS/MPN with ring sideroblasts and thrombocytosis" = "MDS/MPN-RS-T", "MDS/MPN, NOS" = "MDS/MPN-NOS", "Not assessable" = "Not assessable")
ICC_SHORT <- c("AML with mutated NPM1" = "AML-NPM1", "AML with t(8;21)/RUNX1::RUNX1T1" = "AML t(8;21)", "AML with inv(16)/CBFB::MYH11" = "AML inv(16)",
  "AML with t(6;9)/DEK::NUP214" = "AML t(6;9)", "AML with t(9;11)/MLLT3::KMT2A" = "AML t(9;11)", "AML with other KMT2A rearrangements" = "AML other KMT2A-r",
  "AML with inv(3)/t(3;3)/GATA2;MECOM" = "AML inv(3)/t(3;3)", "AML with in-frame bZIP CEBPA mutations" = "AML-CEBPA", "AML with t(9;22)/BCR::ABL1" = "AML t(9;22)",
  "AML with mutated TP53" = "AML-TP53", "MDS/AML with mutated TP53" = "MDS/AML-TP53", "MDS with mutated TP53" = "MDS-TP53",
  "AML with myelodysplasia-related gene mutations" = "AML-MR-Gen", "AML with myelodysplasia-related cytogenetic abnormalities" = "AML-MR-Cyto", "AML, NOS" = "AML-NOS",
  "MDS/AML with myelodysplasia-related gene mutations" = "MDS/AML-MR-Gen", "MDS/AML with myelodysplasia-related cytogenetic abnormalities" = "MDS/AML-MR-Cyto",
  "MDS/AML, NOS" = "MDS/AML-NOS", "MDS with del(5q)" = "MDS-del(5q)", "MDS with mutated SF3B1" = "MDS-SF3B1", "MDS with excess blasts" = "MDS-EB",
  "MDS, NOS" = "MDS-NOS", "CMML" = "CMML", "aCML" = "aCML", "MDS/MPN with thrombocytosis and SF3B1 mutation" = "MDS/MPN-T-SF3B1",
  "MDS/MPN-RS-T, NOS" = "MDS/MPN-RS-T", "MDS/MPN, NOS" = "MDS/MPN-NOS", "Not assessable" = "Not assessable")
WHO_LEVELS <- unname(WHO_SHORT); ICC_LEVELS <- unname(ICC_SHORT)
shortw <- function(x) { y <- unname(WHO_SHORT[x]); y[is.na(y)] <- x[is.na(y)]; y }
shorti <- function(x) { y <- unname(ICC_SHORT[x]); y[is.na(y)] <- x[is.na(y)]; y }
master$WHO22s <- factor(shortw(master$WHO22), levels = WHO_LEVELS)
master$ICC22s <- factor(shorti(master$ICC22), levels = ICC_LEVELS)
master$WHO22s_prov <- factor(shortw(master$WHO22_prov), levels = c(WHO_LEVELS, "BCR::ABL1, blasts <20%"))
master$ICC22s_prov <- factor(shorti(master$ICC22_prov), levels = c(ICC_LEVELS, "BCR::ABL1, blasts 10-19%"))
stopifnot(!any(is.na(master$WHO22s)), !any(is.na(master$ICC22s)))
# disease tier from the new ICC labels
master$icc_tier <- factor(ifelse(master$ICC22 == "Not assessable", NA,
                        ifelse(grepl("^AML", master$ICC22), "AML", ifelse(grepl("^MDS/AML", master$ICC22), "MDS/AML",
                        ifelse(grepl("^MDS/MPN|^CMML|^aCML", master$ICC22), "MDS/MPN", "MDS")))), levels = c("MDS", "MDS/AML", "AML", "MDS/MPN"))
master$who_tier <- factor(ifelse(master$WHO22 == "Not assessable", NA,
                        ifelse(grepl("^AML", master$WHO22), "AML", ifelse(grepl("^MDS/MPN|^CMML", master$WHO22), "MDS/MPN", "MDS"))), levels = c("MDS", "AML", "MDS/MPN"))
master$ICC_TP53_new <- master$ICC22s %in% c("AML-TP53", "MDS/AML-TP53", "MDS-TP53")
master$ICC_TP53_prov <- master$ICC22s_prov %in% c("AML-TP53", "MDS/AML-TP53", "MDS-TP53")

# -----------------------------------------------------------------------------
# Endpoints: LFS and competing-risk AML transformation (IWG-PM only)
#   master PFS_* = IPSSM_df_clinical PFS_* = AML transformation with death censored
#   (360 events; verified: 813 deaths without a PFS event). LFS_* = death or AML (1,173 events).
#   cr_status: 1 = AML transformation (PFS_STATUS == 1), 2 = death without AML
#   (LFS_STATUS == 1 & PFS_STATUS == 0), 0 = censored; cr_time = PFS_YEARS for AML events,
#   LFS_YEARS otherwise.
# -----------------------------------------------------------------------------
master$LFS_YEARS  <- as.numeric(master$LFS_YEARS)
master$LFS_STATUS <- as.integer(master$LFS_STATUS)
stopifnot(all(is.na(master$LFS_YEARS) == !isB), sum(master$LFS_STATUS, na.rm = TRUE) == 1173,
          sum(master$PFS_STATUS, na.rm = TRUE) == 360,
          all(master$LFS_STATUS[isB] >= master$PFS_STATUS[isB]))
master$cr_status <- ifelse(!isB, NA, ifelse(master$PFS_STATUS == 1, 1L, ifelse(master$LFS_STATUS == 1, 2L, 0L)))
master$cr_time   <- ifelse(!isB, NA, ifelse(master$PFS_STATUS == 1, master$PFS_YEARS, master$LFS_YEARS))
stopifnot(sum(master$cr_status == 1, na.rm = TRUE) == 360, sum(master$cr_status == 2, na.rm = TRUE) == 813)
surv_lfs <- function(df) Surv(df$LFS_YEARS, df$LFS_STATUS)

# -----------------------------------------------------------------------------
# v3 class display names (author-approved renames; internal levels unchanged)
# -----------------------------------------------------------------------------
CLASS_DISPLAY_V3 <- c("TP53-complex" = "TP53-complex",
  "RUNX1/BCOR high-blast" = "SRSF2-dominant",
  "spliceosome–chromatin myelodysplasia-related" = "spliceosome–chromatin myelodysplasia-related",
  "U2AF1/ASXL1 dysplastic" = "U2AF1/ASXL1 dysplastic",
  "NPM1-mutant AML" = "NPM1-mutant AML",
  "oligomutated MDS/AML" = "oligomutated MDS/AML",
  "rearrangement-defined AML" = "fusion-enriched AML",
  "low-blast myelodysplastic/CMML-like" = "TET2-dominant low-blast",
  "SF3B1-dominant low-blast MDS" = "SF3B1-dominant low-blast MDS")
master$class_display_v3 <- factor(unname(CLASS_DISPLAY_V3[as.character(master$class)]), levels = unname(CLASS_DISPLAY_V3))

# convenience
IWG <- master[isB, ]
message(sprintf("C0v3_setup_labels.R [labels v3]: WHO22 not assessable %d; ICC22 not assessable %d; LFS events %d; AML transformations %d",
                sum(!master$WHO22_assessable), sum(!master$ICC22_assessable), sum(master$LFS_STATUS, na.rm = TRUE), sum(master$cr_status == 1, na.rm = TRUE)))
