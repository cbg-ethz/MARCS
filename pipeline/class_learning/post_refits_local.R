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
# ============================================================================
# Run this LOCALLY (analysis workspace), NOT on Euler, after copying Euler's
# return/ folder in. Statistics unchanged from the 6 Nov version; only the
# paths are now environment variables.
#
# For each best_<config>.rds: assign the held-out patients (scoreagainstDAG, as
# scripts/get_classification.R), map labels to the published classes (Hungarian),
# and report ARI, agreement, per-class Jaccard, a held-out x published heatmap,
# held-out survival (class LRT / c-index) and, for NOBLAST, the TP53-complex
# blast tiers.
#
# env:  MARCS_SETUP  label setup to source (defines `master`)   [class_analyses/C0v3_setup_labels.R]
#       MARCS_FIT    published fit                             [marcs_9k.rds]
#       MARCS_RET    Euler return/ folder
#       MARCS_OUT    output tables     MARCS_FIG  output figures
#
# NOTE: this needs the class_analyses label setup (`master`, with OS_YEARS,
# OS_STATUS, BM_BLASTS, cohort and CLUSTER_MAP9). Those tables are regenerated
# by class_analyses/C0v3_setup_labels.R; they are not part of this bundle.
# ============================================================================
suppressPackageStartupMessages({ library(clustNet); library(BiDAG); library(aricode); library(clue); library(survival); library(ggplot2) })
SETUP <- Sys.getenv("MARCS_SETUP", file.path(MARCS_ROOT, "pipeline/class_analyses/C0v3_setup_labels.R"))
if (!file.exists(SETUP)) SETUP <- file.path(MARCS_ROOT, "pipeline/label_analyses/C0_setup_labels.R")
if (!file.exists(SETUP)) stop("label setup not found; set MARCS_SETUP")
source(SETUP)                                   # -> master (class, OS, LFS, cr_time/cr_status, cohort, labels)
RET <- Sys.getenv("MARCS_RET", file.path(MARCS_ROOT, "pipeline/class_analyses/euler/return"))
OUT <- Sys.getenv("MARCS_OUT", file.path(MARCS_ROOT, "pipeline/class_analyses/tables"))
FIG <- Sys.getenv("MARCS_FIG", file.path(MARCS_ROOT, "pipeline/class_analyses/figures"))
FIT <- Sys.getenv("MARCS_FIT", file.path(MARCS_ROOT, "data/source/marcs_9k.rds"))
dir.create(OUT, FALSE, TRUE); dir.create(FIG, FALSE, TRUE)
stopifnot(dir.exists(RET), file.exists(FIT))
fit9 <- readRDS(FIT)
X <- fit9$data; pub <- as.integer(fit9$clustermembership); names(pub) <- names(fit9$clustermembership); rownames(X) <- names(pub)
assign_new <- function(Xtr, probs, centers, Xnew, n_bg = 2, bdepar = list(chi = 0.5, edgepf = 8)) {
  n <- ncol(Xtr) - n_bg; st <- if (!all(Xtr < 2)) "bdecat" else "bde"; cv <- apply(rbind(Xtr, Xnew), 2, function(x) length(unique(x)))
  tau <- (colSums(probs) + bdepar$chi); tau <- tau / sum(tau)
  sc <- sapply(seq_along(centers), function(k) { sp <- BiDAG::scoreparameters(st, as.data.frame(Xtr), weightvector = probs[, k], bdepar = bdepar, bgnodes = (n + 1):(n + n_bg)); sp$n <- n
    if (st == "bdecat") BiDAG::scoreagainstDAG(sp, centers[[k]], bdecatCvec = cv, datatoscore = as.data.frame(Xnew)) else BiDAG::scoreagainstDAG(sp, centers[[k]], datatoscore = as.data.frame(Xnew)) })
  pr <- clustNet:::relativeprobswithtau(clustNet:::allrelativeprobs(sc), tau); max.col(pr, ties.method = "first")
}
map_to_pub <- function(newlab, publab) { t <- table(factor(newlab, 1:9), factor(publab, 1:9)); a <- clue::solve_LSAP(t, maximum = TRUE); as.integer(a)[newlab] }
res <- list(); jac <- list()
for (f in list.files(RET, pattern = "^best_.*\\.rds$", full.names = TRUE)) {
  r <- readRDS(f); cfg <- r$pipeline$config; tr <- r$pipeline$train_ids
  lab_tr <- as.integer(r$clustermembership); names(lab_tr) <- tr
  if (grepl("^LOCO", cfg)) {
    Xtr <- as.matrix(X[tr, ])
    ho <- setdiff(rownames(X), tr); lab_ho <- assign_new(Xtr, r$probs, r$DAGs, as.matrix(X[ho, ])); names(lab_ho) <- ho
    lab <- c(lab_tr, lab_ho)
  } else lab <- lab_tr
  ids <- names(lab); held <- !(ids %in% tr); mp <- map_to_pub(lab, pub[ids]); names(mp) <- ids
  o <- data.frame(config = cfg, n_train = length(tr), n_heldout = sum(held), minutes_best_seed = r$pipeline$minutes,
                  ARI_train = ARI(lab[!held], pub[ids][!held]), ARI_heldout = if (any(held)) ARI(lab[held], pub[ids][held]) else NA,
                  agree_train = mean(mp[!held] == pub[ids][!held]), agree_heldout = if (any(held)) mean(mp[held] == pub[ids][held]) else NA)
  sub <- if (any(held)) held else !held
  jac[[cfg]] <- data.frame(config = cfg, class = 1:9, class_name = CLUSTER_MAP9[1:9],
    jaccard = sapply(1:9, function(k) { a <- mp[sub] == k; b <- pub[ids][sub] == k; if (!any(a | b)) NA else sum(a & b) / sum(a | b) }),
    n_published = sapply(1:9, function(k) sum(pub[ids][sub] == k)), n_refit = sapply(1:9, function(k) sum(mp[sub] == k)))
  tab <- as.data.frame(table(refit = factor(mp[sub], 1:9, CLUSTER_MAP9), published = factor(pub[ids][sub], 1:9, CLUSTER_MAP9)))
  g <- ggplot(tab, aes(published, refit, fill = Freq)) + geom_tile() + geom_text(aes(label = Freq), size = 2.5) +
    scale_fill_gradient(low = "white", high = "#2c7fb8") + theme_minimal(base_size = 8) + theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
    labs(title = sprintf("%s: %s patients, refit vs published class", cfg, if (any(held)) "held-out" else "all"))
  ggsave(file.path(FIG, sprintf("D_refit_heatmap_%s.png", cfg)), g, width = 6, height = 5, dpi = 300)
  # held-out survival: does the refit class (mapped) stratify OS in the held-out cohort? (class LRT with age; c-index)
  mm <- master[match(ids[sub], master$ID), ]; mm$refit <- factor(mp[sub])
  f0 <- coxph(Surv(OS_YEARS, OS_STATUS) ~ AGE, mm); f1 <- coxph(Surv(OS_YEARS, OS_STATUS) ~ refit + AGE, mm)
  o$OS_class_LRT_chisq <- 2 * (f1$loglik[2] - f0$loglik[2]); o$OS_class_df <- length(coef(f1)) - 1
  o$OS_class_p <- pchisq(o$OS_class_LRT_chisq, o$OS_class_df, lower.tail = FALSE)
  o$c_class_alone <- concordance(coxph(Surv(OS_YEARS, OS_STATUS) ~ refit, mm))$concordance
  if (cfg == "NOBLAST") { tcm <- match("TP53-complex", CLUSTER_MAP9); bl <- master$BM_BLASTS[match(ids, master$ID)]; inT <- mp == tcm
    o$TP53c_n <- sum(inT); o$TP53c_jaccard <- sum(inT & pub[ids] == tcm) / sum(inT | pub[ids] == tcm)
    o$TP53c_lt10 <- sum(inT & bl < 10); o$TP53c_10_19 <- sum(inT & bl >= 10 & bl < 20); o$TP53c_ge20 <- sum(inT & bl >= 20) }
  res[[cfg]] <- o
}
R <- do.call(rbind, res); J <- do.call(rbind, jac)
write.csv(R, file.path(OUT, "D_refits_summary.csv"), row.names = FALSE); write.csv(J, file.path(OUT, "D_refits_jaccard.csv"), row.names = FALSE)
if (file.exists(file.path(RET, "all_seed_memberships.csv"))) {   # seed stability within each config
  M <- read.csv(file.path(RET, "all_seed_memberships.csv"))
  st <- do.call(rbind, lapply(split(M, M$config), function(d) { w <- split(d$class, d$seed); s <- names(w)
    if (length(s) < 2) return(NULL); pr <- combn(s, 2); a <- apply(pr, 2, function(p) ARI(w[[p[1]]], w[[p[2]]]))
    data.frame(config = d$config[1], n_seeds = length(s), ARI_median = median(a), ARI_min = min(a), ARI_max = max(a)) }))
  write.csv(st, file.path(OUT, "D_refits_seed_stability.csv"), row.names = FALSE); print(st)
}
print(R); print(J)
