#!/usr/bin/env Rscript
# 05_kewan_prepare.R — attach Kewan et al. (Nat Commun 2023) molecular clusters (MC-1..MC-14) and the five OS risk groups
# to the MARCS Kewan cohort, plus the available-feature IWG-PM taxonomy reconstruction (11 Nov 2026 package).
#
# The public repository (github.com/ardadurmaz/mds_latent) does not deposit per-patient cluster labels
# (mut_obs_v6_train_annotated.tsv.gz and the fitted random forest are not in the repository). Clusters were therefore
# obtained from the authors' own deployed random-forest classifier (https://drmz.shinyapps.io/mds_latent), queried with
# each distinct 39-feature binary profile built exactly as in process_mds.R (missing -> 0, as the authors did for their
# validation cohort). The classifier returns the RF vote share for each of the 14 clusters and for the 5 risk groups
# (a second RF). See 04_query_kewan_app.js and data/kewan_app_classification.csv.
# Risk groups (Supplementary Table 9 of Kewan et al.; identical to the mapping in the authors' random_forest_model.R):
#   Group-1: MC-4, MC-10 | Group-2: MC-2, MC-6, MC-8 | Group-3: MC-3, MC-5, MC-7, MC-9, MC-12, MC-14
#   Group-4: MC-1, MC-11 | Group-5: MC-13
ROOT <- Sys.getenv("TAXCOMP_ROOT", "."); setwd(ROOT)
prof <- read.csv("data/kewan_profiles_all3971.csv", stringsAsFactors = FALSE, check.names = FALSE, na.strings = "NA")
prof$profile[is.na(prof$profile)] <- ""
app <- read.csv("data/kewan_app_classification.csv", stringsAsFactors = FALSE, check.names = FALSE, na.strings = "NA")
app$profile[is.na(app$profile)] <- ""
pc <- paste0("p_MC", 1:14); pg <- paste0("p_G", 1:5)
PARTIAL <- Sys.getenv("TAXCOMP_ALLOW_PARTIAL") == "1"
app <- app[!is.na(app$p_MC1), ]
miss <- setdiff(unique(prof$profile), app$profile)
if (length(miss)) { if (!PARTIAL) stop(length(miss), " profiles not yet classified; set TAXCOMP_ALLOW_PARTIAL=1 for a preliminary run")
  message("PRELIMINARY: ", length(miss), " profiles not classified; their patients are dropped") }
app$MC_num <- max.col(as.matrix(app[, pc]), ties.method = "first")
app$MC_vote <- apply(app[, pc], 1, max)
app$MC_second <- apply(app[, pc], 1, function(v) sort(v, decreasing = TRUE)[2])
app$G_app_num <- max.col(as.matrix(app[, pg]), ties.method = "first")
grp_of_mc <- c(4, 2, 3, 1, 3, 2, 3, 2, 3, 1, 4, 3, 5, 3)  # index = MC number
app$G_num <- grp_of_mc[app$MC_num]
k <- merge(prof, app[, c("profile", pc, pg, "MC_num", "MC_vote", "MC_second", "G_num", "G_app_num")], by = "profile", sort = FALSE)
k$MC <- sprintf("MC-%d", k$MC_num); k$Group <- sprintf("Group-%d", k$G_num); k$Group_appRF <- sprintf("Group-%d", k$G_app_num)
src <- read.csv("data/source_external/kewan_mds_final.csv", check.names = FALSE, na.strings = c("", "-", "NA", "NaN", "--", "N/A", "none", "NULL"))
names(src) <- trimws(names(src))
src$num <- as.integer(src[["ID number"]])
os <- data.frame(num = src$num, os_months_src = as.numeric(src[["Overall survival time (months)"]]),
                 event_src = as.integer(src[[grep("^Status", names(src))]]), dx_src = trimws(src[["Diagnosis with Risk"]]))
k <- merge(k, os, by = "num", sort = FALSE)
write.csv(k, "data/kewan_all3971_clusters.csv", row.names = FALSE)

m <- read.csv("data/master_v3.csv", stringsAsFactors = FALSE, check.names = FALSE, na.strings = c("", "NA"))
mk <- m[m$cohort == "Kewan", ]; mk$num <- as.integer(sub("CCF_", "", mk$ID))
pop <- read.csv("data/kewan_adapted/population_membership.csv", stringsAsFactors = FALSE)
iwg <- read.csv("data/kewan_adapted/assignments_gene_level_proxies.csv", stringsAsFactors = FALSE, na.strings = c("", "NA"))
iwg2 <- read.csv("data/kewan_adapted/assignments_structural_omission.csv", stringsAsFactors = FALSE, na.strings = c("", "NA"))
x <- merge(mk[, c("ID", "num", "class_display_v3", "AGE", "SEX", "OS_YEARS", "OS_STATUS", "IPSSM_score", "ipssm_cat", "WHO22s", "BM_BLASTS")],
           k[, c("num", "MC", "MC_vote", "MC_second", "Group", "Group_appRF", "karyotype_missing", "n_missing_features", "dx_src")], by = "num", sort = FALSE)
x <- merge(x, pop[, c("ID", "WHO_v3_MDS", "frozen_MDS")], by = "ID", sort = FALSE)
x <- merge(x, data.frame(ID = iwg$ID, IWGPM = iwg$first_observed_group, IWGPM_unique = !is.na(iwg$conditional_group)), by = "ID", sort = FALSE)
x <- merge(x, data.frame(ID = iwg2$ID, IWGPM_strict = iwg2$conditional_group), by = "ID", sort = FALSE)
names(x)[names(x) == "class_display_v3"] <- "MARCS"
stopifnot(PARTIAL || nrow(x) == 1357, !anyNA(x$MC))
write.csv(x, "data/kewan_marcs_assignments.csv", row.names = FALSE)
cat("Kewan MARCS patients:", nrow(x), "| WHO v3 MDS:", sum(x$WHO_v3_MDS), "| MC distinct:", length(unique(x$MC)), "\n")
print(table(x$MC)); print(table(x$Group)); print(table(x$Group, x$Group_appRF))
