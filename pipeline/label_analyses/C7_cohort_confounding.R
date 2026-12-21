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
# C7_cohort_confounding.R — board [TO RUN] c
#   (1) class x cohort table (n, column %), chi-square, Cramer's V
#   (2) within-cohort class HRs (vs TP53-complex; age + sex) and class-alone c-index per cohort; cohort x class interaction
#   (3) leave-one-cohort-out / blast-free refits: reads the time-boxed fits of C7b_refit_timed.R; if a fit finished,
#       assigns the held-out cohort (scoreagainstDAG, as scripts/get_classification.R) and computes ARI vs the published
#       classes; otherwise reports the measured time per EM iteration and the projected cost.
source(file.path(MARCS_ROOT, "pipeline/label_analyses/C0_setup_labels.R"))
suppressPackageStartupMessages({ library(aricode) })
S <- "C7_cohort_confounding.R"
m <- master
# (1)
ct <- table(m$class, m$cohort); chi <- suppressWarnings(chisq.test(ct)); V <- sqrt(chi$statistic / (sum(ct) * (min(dim(ct)) - 1)))
tab <- as.data.frame.matrix(ct); tab <- cbind(class = rownames(tab), tab, total = rowSums(tab))
for (co in levels(m$cohort)) tab[[paste0(co, "_pct_of_class")]] <- round(100 * tab[[co]] / tab$total, 1)
write_tbl(tab, "C7_class_by_cohort.csv")
freeze("C7_cramersV", unname(V), n = 7180, subset = "class x cohort", script = S, note = sprintf("chisq %.1f, df %d", chi$statistic, chi$parameter))
# (2)
wc <- bind_rows(lapply(levels(m$cohort), function(co) { d <- m[m$cohort == co, ]; d$class <- droplevels(d$class)
  f <- coxph(Surv(OS_YEARS, OS_STATUS) ~ class + AGE + SEX, d); s <- summary(f); i <- grep("^class", rownames(s$conf.int))
  f1 <- coxph(Surv(OS_YEARS, OS_STATUS) ~ class, d)
  data.frame(cohort = co, n_cohort = nrow(d), term = sub("^class", "", rownames(s$conf.int)[i]), n_class = as.integer(table(d$class)[sub("^class", "", rownames(s$conf.int)[i])]),
             HR = s$conf.int[i, 1], lo = s$conf.int[i, 3], hi = s$conf.int[i, 4], p = s$coefficients[i, 5], c_class_alone = concordance(f1)$concordance) }))
write_tbl(wc, "C7_within_cohort_class_HR.csv")
# LFS within IWG-PM is in C4. Interaction:
fi0 <- coxph(Surv(OS_YEARS, OS_STATUS) ~ class + AGE + SEX + strata(cohort), m); fi1 <- coxph(Surv(OS_YEARS, OS_STATUS) ~ class * cohort + AGE + SEX + strata(cohort), m)
ich <- 2 * (fi1$loglik[2] - fi0$loglik[2]); idf <- sum(!is.na(coef(fi1))) - sum(!is.na(coef(fi0)))
freeze("C7_interaction_p", pchisq(ich, idf, lower.tail = FALSE), n = 7180, subset = "class x cohort interaction, strata(cohort) + age + sex", script = S, note = sprintf("chisq %.1f df %d", ich, idf))
cpc <- wc %>% distinct(cohort, n_cohort, c_class_alone); write_tbl(cpc, "C7_c_index_class_alone_by_cohort.csv")

# (3) refits
fit9 <- readRDS(file.path(MARCS_ROOT, "data/source/marcs_9k.rds")); X <- fit9$data; pub <- as.integer(fit9$clustermembership); names(pub) <- names(fit9$clustermembership)
coh <- as.character(m$cohort)
assign_new <- function(Xtr, probs, centers, Xnew, n_bg = 2, bdepar = list(chi = 0.5, edgepf = 8)) {
  n <- ncol(Xtr) - n_bg; st <- if (!all(Xtr < 2)) "bdecat" else "bde"; cv <- apply(Xtr, 2, function(x) length(unique(x)))
  tau <- (colSums(probs) + bdepar$chi); tau <- tau / sum(tau)
  sc <- sapply(seq_along(centers), function(k) { sp <- BiDAG::scoreparameters(st, as.data.frame(Xtr), weightvector = probs[, k], bdepar = bdepar, bgnodes = (n + 1):(n + n_bg)); sp$n <- n
    if (st == "bdecat") BiDAG::scoreagainstDAG(sp, centers[[k]], bdecatCvec = cv, datatoscore = as.data.frame(Xnew)) else BiDAG::scoreagainstDAG(sp, centers[[k]], datatoscore = as.data.frame(Xnew)) })
  pr <- clustNet:::relativeprobswithtau(clustNet:::allrelativeprobs(sc), tau); max.col(pr, ties.method = "first")
}
map_to_pub <- function(newlab, publab) { t <- table(factor(newlab, 1:9), factor(publab, 1:9)); a <- clue::solve_LSAP(t, maximum = TRUE); as.integer(a)[newlab] }
out <- list(); timing <- list()
for (cfg in c("LOCO_Kewan", "LOCO_Bernard", "LOCO_Tazi", "NOBLAST")) {
  lg <- file.path(PATHS$tables, sprintf("C7b_refit_%s_log.csv", cfg)); rd <- file.path(PATHS$tables, sprintf("C7b_refit_%s.rds", cfg))
  if (!file.exists(lg)) next
  L <- read.csv(lg); it <- L[L$step == "em_iter", ]
  pre <- L$elapsed_min[L$step == "bernoulli_preclustering_done"]; pre <- if (length(pre)) pre else NA
  timing[[cfg]] <- data.frame(config = cfg, n_train = L$n_train[1], n_feat = L$n_feat[1], bernoulli_min = pre, em_iters_done = nrow(it),
                              mean_sec_per_em_iter = if (nrow(it)) mean(it$iter_sec) else NA, last_elapsed_min = max(L$elapsed_min), finished = any(L$step == "finished"), timed_out = any(L$step == "TIMED_OUT"))
  if (file.exists(rd)) {
    R <- readRDS(rd); runs <- R$runs; best <- which.max(sapply(runs, function(r) tail(r$lik, 1))); rr <- runs[[best]]
    tr_ids <- R$train_ids; tr_lab <- max.col(rr$probs, ties.method = "first")
    if (cfg == "NOBLAST") { lab_all <- tr_lab; ids_all <- tr_ids } else {
      Xtr <- as.matrix(X[match(tr_ids, rownames(X)), ]); ho <- rownames(X)[!rownames(X) %in% tr_ids]; Xho <- as.matrix(X[ho, ])
      ho_lab <- assign_new(Xtr, rr$probs, rr$centers, Xho); lab_all <- c(tr_lab, ho_lab); ids_all <- c(tr_ids, ho) }
    mapped <- map_to_pub(lab_all, pub[ids_all])
    held <- if (cfg == "NOBLAST") rep(FALSE, length(ids_all)) else !ids_all %in% tr_ids
    o <- data.frame(config = cfg, best_run = best, em_converged = rr$converged, em_iters = rr$iters, timed_out = R$timed_out,
                    ARI_train = ARI(lab_all[!held], pub[ids_all][!held]), ARI_heldout = if (any(held)) ARI(lab_all[held], pub[ids_all][held]) else NA,
                    agree_heldout = if (any(held)) mean(mapped[held] == pub[ids_all][held]) else NA)
    if (cfg == "NOBLAST") { tcm <- match("TP53-complex", CLUSTER_MAP9); inT <- mapped == tcm; bl <- m$BM_BLASTS[match(ids_all, m$ID)]
      o$TP53c_size <- sum(inT); o$TP53c_jaccard <- sum(inT & pub[ids_all] == tcm) / sum(inT | pub[ids_all] == tcm)
      o$TP53c_blast_lt10 <- sum(inT & bl < 10); o$TP53c_blast_10_19 <- sum(inT & bl >= 10 & bl < 20); o$TP53c_blast_ge20 <- sum(inT & bl >= 20) }
    out[[cfg]] <- o
  }
}
TT <- bind_rows(timing); write_tbl(TT, "C7_refit_timing.csv")
if (length(out)) write_tbl(bind_rows(out), "C7_refit_ARI.csv")
# projected cost of the full LOCO design (measured: C7b Bernoulli pre-clustering unfinished after 43.1 min wall / 41.9 CPU-min
# on 5,823 patients, while sharing the 2 CPUs with the C6 bootstrap; C7c: one EM iteration 0.97 min). One published "restart" =
# Bernoulli pre-clustering + 3 EM runs x up to 99 iterations (the published fit used all 99: assignprogress has 99 log-likelihoods).
em <- read.csv(file.path(PATHS$tables, "C7c_em_iteration_timing.csv"))
pre_lb <- 43.1
proj <- data.frame(n_train = em$n_train, bernoulli_min_lower_bound = pre_lb, em_iteration_min = em$em_iteration_min,
                   min_per_restart_lower = pre_lb + 3 * 99 * em$em_iteration_min, restarts_per_fit_asked = 5)
proj$hours_one_LOCO_fit_5restarts <- 5 * proj$min_per_restart_lower / 60
proj$hours_LOCO_3_pairs_5restarts <- 3 * proj$hours_one_LOCO_fit_5restarts
proj$hours_LOCO_3_pairs_1restart <- 3 * proj$min_per_restart_lower / 60
proj$hours_blastfree_5restarts_7180 <- 5 * (pre_lb * 7180 / 5823 + 3 * 99 * em$em_iteration_min * 7180 / 5823) / 60
write_tbl(proj, "C7_refit_projected_cost.csv")
freeze("C7_refit_hours_LOCO_3pairs_5restarts", proj$hours_LOCO_3_pairs_5restarts, n = em$n_train, subset = "LOCO projection", script = S,
       note = sprintf("Bernoulli >%.1f min (unfinished at time box); EM iteration %.2f min; per restart >=%.0f min; 1 restart per pair %.1f h; blast-free 5 restarts %.1f h", pre_lb, em$em_iteration_min, proj$min_per_restart_lower, proj$hours_LOCO_3_pairs_1restart, proj$hours_blastfree_5restarts_7180))
print(tab); print(cpc); cat("interaction chisq", ich, idf, pchisq(ich, idf, lower.tail = FALSE), "\n"); print(TT); print(proj)
