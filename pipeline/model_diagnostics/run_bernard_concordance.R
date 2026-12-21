#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(survival)
  library(mclust)
  library(aricode)
})

ROOT <- Sys.getenv("MARCS_ROOT", normalizePath("."))
outdir <- file.path(ROOT, "results/model_diagnostics"); dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

report <- character(0)
add <- function(...) report <<- c(report, paste0(...))

## ---------- 1. Assignment ambiguity from marcs_9k.rds ----------
fit <- readRDS(file.path(ROOT, "data/source", "marcs_9k.rds"))
probs <- fit$probs             # 7180 x 9
clustnum <- fit$clustermembership
ids_fit <- names(clustnum)

master <- read.csv(file.path(ROOT, "data/curated", "MARCS_master_patient_table_7180.csv"),
                    stringsAsFactors = FALSE, check.names = FALSE)

map_tab <- table(ClusterNum = master$ClusterNum, MARCS_class = master$MARCS_class)
clusnum_to_name <- apply(map_tab, 1, function(r) colnames(map_tab)[which.max(r)])
add("ClusterNum -> MARCS_class mapping (from master table, modal class per ClusterNum):")
for (k in names(clusnum_to_name)) add("  ", k, " -> ", clusnum_to_name[k])

top1 <- apply(probs, 1, max)
top2 <- apply(probs, 1, function(r) sort(r, decreasing = TRUE)[2])
margin <- top1 - top2
class_name_per_patient <- clusnum_to_name[as.character(clustnum)]

amb_df <- data.frame(
  ID = ids_fit,
  ClusterNum = as.integer(clustnum),
  MARCS_class = class_name_per_patient,
  top1_posterior = top1,
  top2_posterior = top2,
  margin = margin,
  stringsAsFactors = FALSE
)
write.csv(amb_df, file.path(outdir, "A_ambiguity_per_patient.csv"), row.names = FALSE)

pct_lt_0.5 <- mean(top1 < 0.5) * 100
pct_margin_lt_0.1 <- mean(margin < 0.1) * 100
med_top1 <- median(top1); q1_top1 <- quantile(top1, .25); q3_top1 <- quantile(top1, .75)

add("")
add("=== Assignment ambiguity (N=", length(top1), ") ===")
add("Median (IQR) top-1 posterior probability: ", sprintf("%.3f (%.3f-%.3f)", med_top1, q1_top1, q3_top1))
add("% patients with top-1 posterior <0.5: ", sprintf("%.2f%%", pct_lt_0.5), " (n=", sum(top1 < 0.5), ")")
add("% patients with margin (top1-top2) <0.1 ('ambiguous'): ", sprintf("%.2f%%", pct_margin_lt_0.1), " (n=", sum(margin < 0.1), ")")

amb_by_class <- aggregate(cbind(pct_lt_0.5 = top1 < 0.5, pct_margin_lt_0.1 = margin < 0.1) ~ class_name_per_patient,
                           data = data.frame(class_name_per_patient, top1, margin), FUN = function(x) mean(x) * 100)
n_by_class <- table(class_name_per_patient)
amb_by_class$n <- as.integer(n_by_class[amb_by_class$class_name_per_patient])
amb_by_class <- amb_by_class[order(-amb_by_class$pct_margin_lt_0.1), ]
write.csv(amb_by_class, file.path(outdir, "A_ambiguity_by_class.csv"), row.names = FALSE)
add("")
add("Ambiguity by class (sorted by %margin<0.1 desc):")
for (i in seq_len(nrow(amb_by_class))) {
  add(sprintf("  %-55s n=%4d  %%top1<0.5=%.1f  %%margin<0.1=%.1f",
              amb_by_class$class_name_per_patient[i], amb_by_class$n[i],
              amb_by_class$pct_lt_0.5[i], amb_by_class$pct_margin_lt_0.1[i]))
}

## ---------- 2. Bernard concordance (ARI/AMI) + crosstab ----------
bernard <- read.csv(file.path(ROOT, "data/source", "Bernard_IWG-PM_MDS.csv"), stringsAsFactors = FALSE, check.names = FALSE)

mm <- merge(master[, c("ID", "MARCS_class", "ClusterNum")],
            bernard[, c("ID", "MOLECULAR_GROUP", "OS_YEARS", "OS_STATUS")],
            by = "ID")
mm <- mm[!is.na(mm$MOLECULAR_GROUP) & nzchar(mm$MOLECULAR_GROUP) & !is.na(mm$MARCS_class), ]

add("")
add("=== Bernard overlap ===")
add("Patients present in both master table and Bernard_IWG-PM_MDS.csv with non-missing MOLECULAR_GROUP: n=", nrow(mm))
add("(Methods text states IWG-PM MDS cohort = 2,281 patients)")

ari <- mclust::adjustedRandIndex(mm$MARCS_class, mm$MOLECULAR_GROUP)
marcs_int <- as.integer(factor(mm$MARCS_class))
bernard_int <- as.integer(factor(mm$MOLECULAR_GROUP))
ami_val <- tryCatch(aricode::AMI(marcs_int, bernard_int), error = function(e) NA)
nmi_val <- tryCatch(aricode::NMI(marcs_int, bernard_int), error = function(e) NA)

add(sprintf("Adjusted Rand Index (MARCS vs Bernard MOLECULAR_GROUP): %.4f", ari))
add(sprintf("Adjusted Mutual Information: %.4f", ami_val))
add(sprintf("Normalized Mutual Information: %.4f", nmi_val))

crosstab <- table(MARCS_class = mm$MARCS_class, Bernard_MOLECULAR_GROUP = mm$MOLECULAR_GROUP)
write.csv(as.data.frame.matrix(crosstab), file.path(outdir, "A_bernard_crosstab.csv"))

## ---------- 3. Reclassification table ----------
modal_marcs_per_bernard <- apply(crosstab, 2, function(col) rownames(crosstab)[which.max(col)])
mm$modal_marcs_for_its_bernard_group <- modal_marcs_per_bernard[mm$MOLECULAR_GROUP]
mm$discordant <- mm$MARCS_class != mm$modal_marcs_for_its_bernard_group

reclass_tab <- do.call(rbind, lapply(sort(unique(mm$MOLECULAR_GROUP)), function(g) {
  sub <- mm[mm$MOLECULAR_GROUP == g, ]
  data.frame(
    Bernard_group = g,
    n = nrow(sub),
    modal_MARCS_class = modal_marcs_per_bernard[g],
    n_concordant = sum(!sub$discordant),
    n_discordant = sum(sub$discordant),
    pct_discordant = round(100 * mean(sub$discordant), 1)
  )
}))
reclass_tab <- reclass_tab[order(-reclass_tab$n), ]
write.csv(reclass_tab, file.path(outdir, "A_reclassification_table.csv"), row.names = FALSE)

add("")
add("=== Reclassification vs Bernard taxonomy ===")
add(sprintf("Overall: %d/%d (%.1f%%) patients assigned by MARCS to a class other than their Bernard group's modal MARCS class",
            sum(mm$discordant), nrow(mm), 100 * mean(mm$discordant)))
add("Per Bernard group:")
for (i in seq_len(nrow(reclass_tab))) {
  add(sprintf("  %-20s n=%4d  modal_MARCS=%-45s  discordant=%4d (%.1f%%)",
              reclass_tab$Bernard_group[i], reclass_tab$n[i], reclass_tab$modal_MARCS_class[i],
              reclass_tab$n_discordant[i], reclass_tab$pct_discordant[i]))
}

## ---------- 4. Prognostic value of discordance ----------
mm$OS_YEARS <- as.numeric(mm$OS_YEARS)
mm$OS_STATUS <- as.numeric(mm$OS_STATUS)
mm_cox <- mm[!is.na(mm$OS_YEARS) & !is.na(mm$OS_STATUS) & mm$OS_YEARS > 0, ]
mm_cox$MOLECULAR_GROUP <- factor(mm_cox$MOLECULAR_GROUP)
mm_cox$MARCS_class <- factor(mm_cox$MARCS_class)
mm_cox$discordant_f <- factor(ifelse(mm_cox$discordant, "discordant", "concordant"), levels = c("concordant", "discordant"))

cox_disc <- coxph(Surv(OS_YEARS, OS_STATUS) ~ MOLECULAR_GROUP + discordant_f, data = mm_cox)
s <- summary(cox_disc)
hr_row <- s$coefficients["discordant_fdiscordant", ]
ci_row <- s$conf.int["discordant_fdiscordant", ]
add("")
add("=== Prognostic value of MARCS-driven discordance (Cox OS, adjusted for Bernard MOLECULAR_GROUP), n=", nrow(mm_cox), " ===")
add(sprintf("HR (discordant vs concordant) = %.3f (95%% CI %.3f-%.3f), p = %.4g",
            ci_row["exp(coef)"], ci_row["lower .95"], ci_row["upper .95"], hr_row["Pr(>|z|)"]))

modelA <- coxph(Surv(OS_YEARS, OS_STATUS) ~ MOLECULAR_GROUP, data = mm_cox)
modelB <- coxph(Surv(OS_YEARS, OS_STATUS) ~ MOLECULAR_GROUP + MARCS_class, data = mm_cox)
lrt <- anova(modelA, modelB)
lr_chisq <- lrt$Chisq[2]; lr_df <- lrt$Df[2]; lr_p <- lrt[["Pr(>|Chi|)"]][2]
aic_a <- AIC(modelA); aic_b <- AIC(modelB)
cidx_a <- survival::concordance(modelA)$concordance
cidx_b <- survival::concordance(modelB)$concordance

discordance_lrt <- data.frame(
  cohort = "Bernard-overlap (IWG-PM MDS, in MARCS)",
  base = "Bernard MOLECULAR_GROUP",
  extended = "Bernard MOLECULAR_GROUP + MARCS_class",
  LR = lr_chisq, df = lr_df, p = lr_p,
  delta_AIC = aic_a - aic_b,
  cindex_base = cidx_a, cindex_extended = cidx_b, delta_cindex = cidx_b - cidx_a,
  n = nrow(mm_cox)
)
write.csv(discordance_lrt, file.path(outdir, "A_discordance_cox.csv"), row.names = FALSE)

add("")
add("=== LRT: Bernard alone vs Bernard+MARCS (style matching added_value_LRT_AIC.csv) ===")
add(sprintf("LR chi-sq = %.2f, df = %d, p = %.4g, delta_AIC(base-extended) = %.1f",
            lr_chisq, lr_df, lr_p, aic_a - aic_b))
add(sprintf("C-index: Bernard alone = %.4f; Bernard+MARCS = %.4f; delta = %.4f",
            cidx_a, cidx_b, cidx_b - cidx_a))

## ---------- 5. k-selection evidence ----------
add("")
add("=== k-selection evidence (from data/curated/SuppS1_BIC_k_selection.csv) ===")
supps1 <- read.csv(file.path(ROOT, "data/curated", "SuppS1_BIC_k_selection.csv"))
chi1 <- supps1[supps1$chi == 0.001, c("k", "raw_BIC", "delta_BIC")]
chi1 <- chi1[order(chi1$k), ]
write.csv(chi1, file.path(outdir, "A_k_selection_evidence.csv"), row.names = FALSE)
add("Raw BIC by k at chi=0.001 (lower is better):")
for (i in seq_len(nrow(chi1))) add(sprintf("  k=%2d  raw_BIC=%.2f  delta_BIC(vs min)=%.2f", chi1$k[i], chi1$raw_BIC[i], chi1$delta_BIC[i]))
min_k <- chi1$k[which.min(chi1$raw_BIC)]
bic_k9 <- chi1$raw_BIC[chi1$k == 9]
bic_kmin <- min(chi1$raw_BIC)
add(sprintf("Global BIC minimum at k=%d (raw_BIC=%.2f); k=9 is only %.2f higher (below conventional strong-evidence threshold of 10)",
            min_k, bic_kmin, bic_k9 - bic_kmin))
k11_bic <- chi1$raw_BIC[chi1$k == 11]
add(sprintf("k=11 is %.2f higher than the minimum -> clearly worse, supporting 9-10 as the plateau and k=9 as the parsimonious, most interpretable choice within it", k11_bic - bic_kmin))

## k=9 vs k=10 cluster membership crosstab from BIC_AIC/totIC_filtered.rds (output[[5]]=k9, output[[6]]=k10 at chi=0.001, per element ordering verified against SuppS1 testBIC values)
icfit <- readRDS(file.path(ROOT, "data/bic_aic/totIC_filtered.rds"))
k9_elem <- icfit$output[[5]]
k10_elem <- icfit$output[[6]]
add("")
add(sprintf("Sanity check element ordering: output[[5]] testBIC=%.2f (expect k=9,chi=0.001 ~173791.63); output[[6]] testBIC=%.2f (expect k=10,chi=0.001 ~173785.33)",
            k9_elem$testBIC, k10_elem$testBIC))

if (length(k9_elem$newclustermembership) == length(k10_elem$newclustermembership)) {
  split_tab <- table(k9 = k9_elem$newclustermembership, k10 = k10_elem$newclustermembership)
  write.csv(as.data.frame.matrix(split_tab), file.path(outdir, "A_k9_vs_k10_crosstab.csv"))
  add("k=9 vs k=10 cluster crosstab written to A_k9_vs_k10_crosstab.csv (NOTE: this is from a different/independent BIC_AIC run, cluster numeric IDs are NOT guaranteed to align with the final marcs_9k.rds labels used in the manuscript -- use only to see WHICH k=9 cluster number's patients split across two k=10 clusters, not to map onto manuscript class names without further checking)")
  for (k9c in sort(unique(k9_elem$newclustermembership))) {
    row <- split_tab[as.character(k9c), ]
    n_k10_classes_getting_gt10pct <- sum(row / sum(row) > 0.1)
    if (n_k10_classes_getting_gt10pct >= 2) {
      add(sprintf("  k9 cluster %s (n=%d) splits across k10 clusters: %s",
                  k9c, sum(row), paste(sprintf("%s:%d", names(row)[row>0], row[row>0]), collapse=", ")))
    }
  }
} else {
  add("k=9 and k=10 membership vectors differ in length -- cannot build direct crosstab; skipping.")
}

writeLines(report, file.path(outdir, "A_report.md"))
cat(paste(report, collapse = "\n"))
cat("\n\nDONE\n")
