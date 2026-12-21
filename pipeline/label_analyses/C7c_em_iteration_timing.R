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
# C7c_em_iteration_timing.R — measures the cost of ONE EM iteration of the published k = 9 model (9 x BiDAG::iterativeMCMC
# structure searches + 10 internal re-scoring cycles, exactly as clustNet::get_clusters, quick = FALSE) on the
# Tazi + IWG-PM training set of the LOCO design (5,823 patients), initialised at the published posterior (so the
# Bernoulli pre-clustering, measured separately in C7b, is skipped). Used only to project the cost of the refits.
suppressPackageStartupMessages({ library(clustNet); library(BiDAG) }); options(mc.cores = 2)
OUT <- file.path(MARCS_ROOT, "pipeline/label_analyses/tables")
fit9 <- readRDS(file.path(MARCS_ROOT, "data/source/marcs_9k.rds"))
m <- read.csv(file.path(MARCS_ROOT, "data/curated/MARCS_master_patient_table_7180.csv"), stringsAsFactors = FALSE)
tr <- m$source_dataset != "CCF"; X <- as.matrix(fit9$data[tr, ]); storage.mode(X) <- "integer"; P <- fit9$probs[tr, ]
n_bg <- 2; n <- ncol(X) - n_bg; bdepar <- list(chi = 0.5, edgepf = 8); st <- "bdecat"; cv <- apply(X, 2, function(x) length(unique(x)))
t0 <- Sys.time()
centers <- lapply(1:9, function(i) matrix(0, ncol(X), ncol(X)))
centers <- parallel::mclapply(1:9, function(k) { sp <- BiDAG::scoreparameters(st, as.data.frame(X), weightvector = P[, k], bdepar = bdepar, bgnodes = (n + 1):(n + n_bg))
  BiDAG::iterativeMCMC(sp, addspace = centers[[k]], verbose = FALSE)$DAG })
t1 <- Sys.time()
newp <- P; sc <- matrix(NA, nrow(X), 9)
for (i in 1:10) { allp <- newp; tau <- colSums(allp) + 0.5; tau <- tau / sum(tau)
  pr <- parallel::mclapply(1:9, function(k) { sp <- BiDAG::scoreparameters(st, as.data.frame(X), weightvector = allp[, k], bdepar = bdepar, bgnodes = (n + 1):(n + n_bg)); sp$n <- n
    BiDAG::scoreagainstDAG(sp, centers[[k]], bdecatCvec = cv) })
  for (k in 1:9) sc[, k] <- pr[[k]]; newp <- clustNet:::relativeprobswithtau(clustNet:::allrelativeprobs(sc), tau) }
t2 <- Sys.time()
d <- data.frame(n_train = nrow(X), structure_learning_min = as.numeric(difftime(t1, t0, units = "mins")), rescoring_min = as.numeric(difftime(t2, t1, units = "mins")),
                em_iteration_min = as.numeric(difftime(t2, t0, units = "mins")), ARI_after_1_iter_vs_published = aricode::ARI(max.col(newp), max.col(P)))
write.csv(d, file.path(OUT, "C7c_em_iteration_timing.csv"), row.names = FALSE); print(d)
