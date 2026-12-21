#!/usr/bin/env Rscript
# 03_evaluate_noGenAML.R — does learning WITHOUT genetically defined AML change the classes of the other patients?
# Run after the array, from this folder: Rscript --vanilla 03_evaluate_noGenAML.R. Outputs in results/.
#  1. information criterion by k (if the clustNet object stores it; otherwise run local/BIC_AIC/BIC.R on data/input_noGenAML.rds)
#  2. k = 7 (and the IC-selected k, if different): best restart by likelihood; ARI vs frozen MARCS on the 5,497 retained
#     patients; Hungarian matching; per-class Jaccard; feature-prevalence correlation of matched classes
#  3. projection of the 1,683 excluded patients onto the refit (historical available-feature projection,
#     get_classification_fallback): where would NPM1 / CBF / KMT2A / MECOM / DEK::NUP214 AML be placed by a model
#     that never saw them?
#  4. labels file for ../code/10_refit_tazi_compare.R
suppressPackageStartupMessages({ library(clue) })
HERE <- normalizePath(Sys.getenv("NOGEN_HERE", getwd()))   # run from this folder
OUT <- file.path(HERE, "results"); dir.create(OUT, showWarnings = FALSE)
inp <- readRDS(file.path(HERE, "data/input_noGenAML.rds"))
fro <- read.csv(file.path(HERE, "frozen_labels_7180.csv"), stringsAsFactors = FALSE)
ex <- read.csv(file.path(HERE, "exclude_genetically_defined_AML_1683.csv"), stringsAsFactors = FALSE)
NAMES <- c("fusion-enriched AML", "TET2-dominant low-blast", "spliceosome–chromatin myelodysplasia-related", "U2AF1/ASXL1 dysplastic",
           "NPM1-mutant AML", "SF3B1-dominant low-blast MDS", "TP53-complex", "oligomutated MDS/AML", "SRSF2-dominant")
ari <- function(a, b) { tab <- table(a, b); n <- sum(tab); c2 <- function(x) x * (x - 1) / 2
  sij <- sum(c2(tab)); sa <- sum(c2(rowSums(tab))); sb <- sum(c2(colSums(tab))); e <- sa * sb / c2(n); (sij - e) / (0.5 * (sa + sb) - e) }
ll_of <- function(f) {  # final EM log-likelihood (rule of the published fit, collect_best.R / 99_check_published_best_seed.R)
  ap <- f$assignprogress                                       # EMseeds = 1: numeric vector, one value per EM iteration
  if (is.numeric(ap) && length(ap)) return(tail(ap, 1))
  if (is.list(ap)) { v <- unlist(lapply(ap, function(x) if (is.numeric(x) && length(x)) tail(x, 1))); if (length(v)) return(max(v)) }  # several EM seeds
  NA_real_ }
ic_of <- function(f) c(AIC = if (is.numeric(f$testAIC)) f$testAIC else NA_real_, BIC = if (is.numeric(f$testBIC)) f$testBIC else NA_real_)
ks <- sort(as.integer(sub("k", "", list.files(file.path(HERE, "fits"), pattern = "^k[0-9]+$"))))
summ <- list(); best <- list()
for (k in ks) {
  fs <- list.files(file.path(HERE, "fits", sprintf("k%02d", k)), pattern = "restart_.*rds$", full.names = TRUE)
  sc <- sapply(fs, function(f) { o <- readRDS(f); c(ll = ll_of(o), ic_of(o)) })
  i <- if (all(is.na(sc["ll", ]))) 1 else which.max(sc["ll", ])
  best[[as.character(k)]] <- fs[i]
  summ[[length(summ) + 1]] <- data.frame(k = k, restarts = length(fs), best_restart = basename(fs[i]), best_loglik = sc["ll", i],
                                         AIC_best = sc["AIC", i], BIC_best = sc["BIC", i])
}
# restart-to-restart agreement within the k = 7 configuration (top 5 by likelihood): the instability floor
top_pairs <- function(k, n = 5) { fs <- list.files(file.path(HERE, "fits", sprintf("k%02d", k)), pattern = "restart_.*rds$", full.names = TRUE)
  ll <- sapply(fs, function(f) ll_of(readRDS(f))); fs <- fs[order(-ll)][seq_len(min(n, length(fs)))]
  L <- lapply(fs, function(f) readRDS(f)$clustermembership); cmb <- combn(length(L), 2)
  data.frame(k = k, restart_a = basename(fs[cmb[1, ]]), restart_b = basename(fs[cmb[2, ]]), ARI = apply(cmb, 2, function(z) ari(L[[z[1]]], L[[z[2]]]))) }
summ <- do.call(rbind, summ); if (7 %in% ks) write.csv(top_pairs(7), file.path(OUT, "N1b_k7_top5_restart_pairwise_ARI.csv"), row.names = FALSE)
write.csv(summ, file.path(OUT, "N1_restarts_and_information_criteria_by_k.csv"), row.names = FALSE)
if (7 %in% ks) { fs7 <- list.files(file.path(HERE, "fits", "k07"), pattern = "restart_.*rds$", full.names = TRUE)
  ll7 <- data.frame(restart = basename(fs7), loglik = sapply(fs7, function(f) ll_of(readRDS(f))), row.names = NULL)
  write.csv(ll7[order(-ll7$loglik), ], file.path(OUT, "N1c_k7_loglik_all_restarts.csv"), row.names = FALSE) }
if (all(is.na(summ$best_loglik))) warning("No likelihood found in the clustNet objects: restart selection fell back to restart 1. Check names(fit) and adapt ll_of().")
k_ic <- if (all(is.na(summ$AIC_best))) NA else summ$k[which.min(summ$AIC_best)]
eval_k <- unique(na.omit(c(7, k_ic, suppressWarnings(as.integer(strsplit(Sys.getenv("NOGEN_EVAL_K", ""), ",")[[1]])))))   # NOGEN_EVAL_K=8,9: sensitivity analyses

for (k in eval_k) {
  if (k != 7) write.csv(top_pairs(k), file.path(OUT, sprintf("N1b_k%d_top5_restart_pairwise_ARI.csv", k)), row.names = FALSE)
  fit <- readRDS(best[[as.character(k)]])
  lab <- data.frame(ID = inp$ids, refit = as.integer(fit$clustermembership), stringsAsFactors = FALSE)
  lab$frozen <- fro$ClusterNum[match(lab$ID, fro$ID)]
  tab <- table(lab$refit, lab$frozen)
  M <- as.matrix(unclass(tab))
  map <- if (nrow(M) <= ncol(M)) setNames(as.integer(colnames(M)[solve_LSAP(M, maximum = TRUE)]), rownames(M)) else
         setNames(as.integer(colnames(M)[apply(M, 1, which.max)]), rownames(M))   # k > 9: each refit class to its majority frozen class
  lab$refit_matched <- map[as.character(lab$refit)]; lab$refit_name <- NAMES[lab$refit_matched]; lab$frozen_name <- NAMES[lab$frozen]
  non_gen <- !lab$frozen %in% c(1, 5)
  jac <- do.call(rbind, lapply(names(map), function(r) { p <- lab$frozen == map[r]; q <- lab$refit == as.integer(r)
    data.frame(refit_class = r, matched_frozen = NAMES[map[r]], n_frozen = sum(p), n_refit = sum(q), jaccard = sum(p & q) / sum(p | q)) }))
  feats <- colnames(inp$X)
  prof <- do.call(rbind, lapply(names(map), function(r) { pr <- colMeans(inp$X[lab$refit == as.integer(r), feats, drop = FALSE], na.rm = TRUE)
    pf <- colMeans(inp$X[lab$frozen == map[r], feats, drop = FALSE], na.rm = TRUE)
    data.frame(refit_class = r, matched_frozen = NAMES[map[r]], profile_correlation = suppressWarnings(cor(pr, pf, use = "complete.obs")), max_abs_prevalence_diff = max(abs(pr - pf), na.rm = TRUE)) }))
  met <- data.frame(k = k, n = nrow(lab), ARI_all_retained = ari(lab$refit, lab$frozen),
                    ARI_excluding_frozen_NPM1_fusion = ari(lab$refit[non_gen], lab$frozen[non_gen]),
                    n_excluding_frozen_NPM1_fusion = sum(non_gen), pct_same_class_after_matching = 100 * mean(lab$refit_matched == lab$frozen),
                    pct_same_class_non_genetic_classes = 100 * mean(lab$refit_matched[non_gen] == lab$frozen[non_gen]))
  write.csv(met, file.path(OUT, sprintf("N2_k%d_agreement_with_frozen.csv", k)), row.names = FALSE)
  write.csv(jac, file.path(OUT, sprintf("N3_k%d_jaccard_by_class.csv", k)), row.names = FALSE)
  write.csv(prof, file.path(OUT, sprintf("N4_k%d_profile_concordance.csv", k)), row.names = FALSE)
  write.csv(as.data.frame.matrix(table(refit = lab$refit_name, frozen = lab$frozen_name)), file.path(OUT, sprintf("N5_k%d_crosstab.csv", k)))
  write.csv(lab, file.path(OUT, sprintf("N6_k%d_labels_retained.csv", k)), row.names = FALSE)
  # projection of the excluded patients
  pr <- tryCatch({
    Xe <- inp$X_excluded_full[, colnames(fit$data), drop = FALSE]
    if (is.null(fit$data)) fit$data <- inp$X
    g <- if (exists("get_classification", envir = asNamespace("clustNet"))) clustNet::get_classification(fit, as.data.frame(Xe)) else {
      lv <- Sys.getenv("LEGACY_VALIDATE")   # path to pipeline/scripts/validate_marcs_external.R (code_github) if clustNet lacks it
      for (e in parse(lv)) { s0 <- paste(deparse(e), collapse = " ")
        if (grepl("^(get_classification_fallback|clean_feature_names) <- function", s0)) eval(e, envir = globalenv()) }
      get_classification_fallback(fit, as.data.frame(Xe)) }
    cm <- if (!is.null(g$clustermembership)) g$clustermembership else max.col(g$allrelativeprobabs)
    data.frame(ID = rownames(Xe), WHO22 = ex$WHO22s[match(rownames(Xe), ex$ID)], frozen = ex$class_display_v3[match(rownames(Xe), ex$ID)],
               projected = NAMES[map[as.character(cm)]], projected_refit_num = cm,
               max_posterior = if (!is.null(g$allrelativeprobabs)) apply(g$allrelativeprobabs, 1, max) else NA)
  }, error = function(e) { message("projection skipped: ", conditionMessage(e)); NULL })
  if (!is.null(pr)) { write.csv(pr, file.path(OUT, sprintf("N7_k%d_projection_excluded.csv", k)), row.names = FALSE)
    write.csv(as.data.frame.matrix(table(pr$WHO22, pr$projected)), file.path(OUT, sprintf("N7b_k%d_projection_crosstab.csv", k))) }
  print(met)
}
capture.output(sessionInfo(), file = file.path(OUT, "sessionInfo.txt")); cat("done\n")
