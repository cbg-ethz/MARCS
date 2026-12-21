#!/usr/bin/env Rscript
# =============================================================================
# B0_labels_B.R — label helper sourced after 00_setup.R by all B scripts.
#
# WHO 2022 / ICC 2022 labels (ICC_27, WHO_27): the master-table labels re-tiered on the raw
# marrow-blast percentage (audit columns ICC_blast_tier_from_raw_BM / WHO2022_blast_tier_from_raw_BM);
# the script stops if the re-tiered labels do not reproduce the reference cross-tabulations.
#
# Also provides:
#   BM_PCT           source-reported continuous BM blast % (Tazi + Bernard only, n = 4,348)
#                    from results/tables/BM_blasts_by_ID.csv — the variable that
#                    generate_figures.R used for Supp Fig 17 (blast quartiles).
#   posterior columns top1, top2, margin from data/marcs_9k.rds$probs
#   disease3         "AML" / "MDS/AML" / "MDS or other" from ICC_27
#   feature_names    human-readable names for the 44 binary features
# =============================================================================

stopifnot(exists("master"), exists("PATHS"))

# --- raw blast tiers (already in the master table, built from BM_BLASTS_raw) ---
icc_tier <- master$ICC_blast_tier_from_raw_BM
who_tier <- master$WHO2022_blast_tier_from_raw_BM
stopifnot(!any(is.na(icc_tier)), !any(is.na(who_tier)))

master$ICC_27 <- master$ICC_preferred
is_mdsaml <- grepl("^MDS/AML", master$ICC_27)
master$ICC_27[is_mdsaml & icc_tier %in% c("MDS low-blast range (<5%)", "MDS-IB1 range (5-9%)")] <- "MDS-LB"
master$ICC_27[master$ICC_preferred == "MDS-LB" & icc_tier == "MDS/AML range (10-19%)"] <- "MDS/AML NOS"

master$WHO_27 <- master$WHO_2022_preferred
master$WHO_27[master$WHO_2022_preferred == "MDS-LB" & who_tier == "MDS-IB2 range (10-19%)"] <- "MDS-IB2"

# --- verify against the 27 Oct crosswalks (S4 / S5) -------------------------
chk <- function(lab, file, rowname) {
  ref <- read.csv(file.path(PATHS$rev27, file), check.names = FALSE, stringsAsFactors = FALSE)
  ct <- as.data.frame.matrix(table(master[[lab]], master$class))
  ok <- TRUE
  for (i in seq_len(nrow(ref))) {
    r <- ref[[rowname]][i]
    if (!r %in% rownames(ct)) { ok <- FALSE; message("missing row ", r); next }
    for (cl in CLASS_LEVELS) {
      if (ct[r, cl] != ref[i, cl]) { ok <- FALSE; message(sprintf("%s / %s: %d vs ref %d", r, cl, ct[r, cl], ref[i, cl])) }
    }
  }
  if (nrow(ref) != nrow(ct)) { ok <- FALSE; message("row count differs: ", nrow(ct), " vs ", nrow(ref)) }
  ok
}
stopifnot(chk("ICC_27", "B_fig2a_icc_crosswalk.csv", "ICC_preferred"))
stopifnot(chk("WHO_27", "B_fig2a_who2022_crosswalk.csv", "WHO_2022_preferred"))
message("B0_labels_B.R: ICC_27 and WHO_27 reproduce the 27 Oct S5/S4 crosstabs exactly (all cells).")

# disease label at presentation (3-level, from ICC_27)
master$disease3 <- factor(ifelse(grepl("^AML", master$ICC_27), "AML",
                          ifelse(grepl("^MDS/AML", master$ICC_27), "MDS/AML", "MDS or other")),
                          levels = c("MDS or other", "MDS/AML", "AML"))
# AML vs not (WHO-based flag used by the pipeline)
master$aml2 <- factor(ifelse(master$is_AML_flag, "AML", "MDS/other"), levels = c("MDS/other", "AML"))

# --- source-reported continuous BM blasts (the Supp Fig 17 variable) ---------
bm <- read.csv(file.path(PATHS$may_tables, "BM_blasts_by_ID.csv"), stringsAsFactors = FALSE)
master$BM_PCT <- bm$BM_BLASTS_PCT[match(master$ID, bm$ID)]
stopifnot(sum(!is.na(master$BM_PCT)) == 4348)
master$BM_BLASTS <- as.numeric(master$BM_BLASTS)   # raw_values-based, all 7,180

# --- posterior assignment confidence ----------------------------------------
fit9 <- readRDS(file.path(MARCS_ROOT, "data/source/marcs_9k.rds"))
stopifnot(identical(names(fit9$clustermembership), master$ID))
stopifnot(identical(unname(as.integer(fit9$clustermembership)), as.integer(master$ClusterNum)))
pr <- fit9$probs
stopifnot(all(abs(rowSums(pr) - 1) < 1e-6))
master$top1 <- apply(pr, 1, max)
master$top2 <- apply(pr, 1, function(r) sort(r, decreasing = TRUE)[2])
master$margin <- master$top1 - master$top2
stopifnot(all(apply(pr, 1, which.max) == master$ClusterNum))

# --- feature names -----------------------------------------------------------
FEAT44 <- c(GENES32, CYTO12)
feature_names <- c(setNames(GENES32, GENES32),
                   X.8 = "+8", complex = "complex karyotype", X.17 = "-17/del(17p)", X.5 = "-5/del(5q)",
                   X.7 = "-7/del(7q)", inv.16. = "inv(16)", inv.3. = "inv(3)", t.6.9. = "t(6;9)",
                   t.8.21. = "t(8;21)", t.9.11. = "t(9;11)", t.9.22. = "t(9;22)", t.v.11. = "t(v;11)")
stopifnot(all(FEAT44 %in% names(master)))
