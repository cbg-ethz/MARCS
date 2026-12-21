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
# C7b_refit_timed.R — leave-one-cohort-out (LOCO) and blast-free refits of the k = 9 CANClust model,
# time-boxed. Re-implements clustNet::get_clusters (v1.2.0, cbg-ethz/clustNet, R/clusterfns.R ll.182-460)
# line for line with the published settings (k = 9, n_bg = 2, chi = 0.5, edgepf = 8, quick = FALSE ->
# err 1e-10, itLim 100, Bernoulli pre-clustering with nIterations = 30), using clustNet's own internal
# functions, and adds (i) per-EM-iteration timing written to a log and (ii) a wall-clock limit.
# One "restart" of the published run = get_clusters(quick = FALSE, EMseeds = seed) = 3 EM runs
# (seeds seed, seed+1, seed+2) from the same Bernoulli start.
#
# Usage: Rs C7b_refit_timed.R <config> <wall_limit_min> [seed]
#   config: LOCO_Kewan (fit Tazi+IWG-PM, assign Kewan) | LOCO_Bernard | LOCO_Tazi | NOBLAST (all 7,180, BM_BLASTS removed)
suppressPackageStartupMessages({ library(clustNet); library(BiDAG) })
args <- commandArgs(trailingOnly = TRUE)
config <- if (length(args) >= 1) args[1] else "LOCO_Kewan"
wall_min <- if (length(args) >= 2) as.numeric(args[2]) else 45
seed0 <- if (length(args) >= 3) as.integer(args[3]) else 68L        # 68 = published best seed
options(mc.cores = 2)
OUT <- file.path(MARCS_ROOT, "pipeline/label_analyses/tables"); LOG <- file.path(OUT, sprintf("C7b_refit_%s_log.csv", config))
fit9 <- readRDS(file.path(MARCS_ROOT, "data/source/marcs_9k.rds"))
X <- fit9$data; ids <- rownames(X); if (is.null(ids)) ids <- names(fit9$clustermembership)
m <- read.csv(file.path(MARCS_ROOT, "data/curated/MARCS_master_patient_table_7180.csv"), stringsAsFactors = FALSE)
stopifnot(identical(m$ID, names(fit9$clustermembership)))
clin_ids <- read.delim(file.path(MARCS_ROOT, "data/source/IPSSM_df_clinical.tsv"))$ID
coh <- ifelse(grepl("^PD", m$ID), "Tazi", ifelse(m$source_dataset == "CCF", "Kewan", "Bernard"))
held <- switch(config, LOCO_Kewan = "Kewan", LOCO_Bernard = "Bernard", LOCO_Tazi = "Tazi", NOBLAST = NA)
if (config == "NOBLAST") { Xtr <- X[, colnames(X) != "BM_BLASTS"]; tr <- rep(TRUE, nrow(X)) } else { tr <- coh != held; Xtr <- X[tr, ] }
Xtr <- as.matrix(Xtr); storage.mode(Xtr) <- "integer"
k_clust <- 9; n_bg <- 2; bdepar <- list(chi = 0.5, edgepf = 8)
score_type <- if (!all(Xtr < 2)) "bdecat" else "bde"
err <- 1e-10; nIterations <- 30; itLim <- 100; EMseeds <- seed0 + 0:2
t0 <- Sys.time(); deadline <- t0 + wall_min * 60
logrow <- function(...) { d <- data.frame(config = config, ..., elapsed_min = as.numeric(difftime(Sys.time(), t0, units = "mins")))
  write.table(d, LOG, sep = ",", row.names = FALSE, col.names = !file.exists(LOG), append = file.exists(LOG)) }
if (file.exists(LOG)) file.remove(LOG)
logrow(step = "start", em_run = NA, iter = NA, loglik = NA, diff = NA, n_train = nrow(Xtr), n_feat = ncol(Xtr))
binClust <- clustNet:::get_clusters_bernoulli(binaryMatrix = Xtr, chi = 0.5, k_clust = k_clust, startseed = EMseeds[1], nIterations = nIterations, verbose = FALSE)
init <- binClust$relativeweights
logrow(step = "bernoulli_preclustering_done", em_run = NA, iter = NA, loglik = NA, diff = NA, n_train = nrow(Xtr), n_feat = ncol(Xtr))
ss <- nrow(Xtr); nn <- ncol(Xtr); n <- nn - n_bg
bdecatC <- apply(Xtr, 2, function(x) length(unique(x)))
res_runs <- list(); timed_out <- FALSE
for (s in seq_along(EMseeds)) {
  diffy <- 1; cnt <- 1; newp <- init; liks <- numeric()
  centers <- lapply(1:k_clust, function(i) matrix(0, n + n_bg, n + n_bg))
  scores <- matrix(NA_real_, ss, k_clust)
  while (diffy > err & cnt < itLim) {
    ti <- Sys.time()
    allp <- newp; prev <- newp
    centers <- parallel::mclapply(1:k_clust, function(k) {
      sp <- BiDAG::scoreparameters(score_type, as.data.frame(Xtr), weightvector = allp[, k], bdepar = bdepar, bgnodes = (n + 1):(n + n_bg))
      BiDAG::iterativeMCMC(sp, addspace = centers[[k]], verbose = FALSE)$DAG
    })
    for (i in 1:10) {
      allp <- newp; tau <- (colSums(allp) + bdepar$chi); tau <- tau / sum(tau)
      pr <- parallel::mclapply(1:k_clust, function(k) {
        sp <- BiDAG::scoreparameters(score_type, as.data.frame(Xtr), weightvector = allp[, k], bdepar = bdepar, bgnodes = (n + 1):(n + n_bg))
        sp$n <- n
        if (score_type == "bdecat") BiDAG::scoreagainstDAG(sp, centers[[k]], bdecatCvec = bdecatC) else BiDAG::scoreagainstDAG(sp, centers[[k]])
      })
      for (kk in 1:k_clust) scores[, kk] <- pr[[kk]]
      newp <- clustNet:::relativeprobswithtau(clustNet:::allrelativeprobs(scores), tau)
    }
    diffy <- sum((prev - newp)^2); liks[cnt] <- clustNet:::calcloglike(scores, tau)
    logrow(step = "em_iter", em_run = s, iter = cnt, loglik = liks[cnt], diff = diffy, n_train = ss, n_feat = nn,
           iter_sec = as.numeric(difftime(Sys.time(), ti, units = "secs")))
    cnt <- cnt + 1
    if (Sys.time() > deadline) { timed_out <- TRUE; break }
  }
  res_runs[[s]] <- list(probs = newp, centers = centers, lik = liks, tau = tau, converged = diffy <= err, iters = cnt - 1)
  if (timed_out) break
}
saveRDS(list(config = config, runs = res_runs, timed_out = timed_out, train_ids = ids[tr], seed0 = seed0,
             wall_min = as.numeric(difftime(Sys.time(), t0, units = "mins"))), file.path(OUT, sprintf("C7b_refit_%s.rds", config)))
logrow(step = ifelse(timed_out, "TIMED_OUT", "finished"), em_run = length(res_runs), iter = NA, loglik = NA, diff = NA, n_train = ss, n_feat = nn)
