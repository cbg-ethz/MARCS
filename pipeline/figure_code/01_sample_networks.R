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
# 01_sample_networks.R — BiDAG sampling-based simplification of the nine class networks
# (identical settings to scripts/generate_figures.R::run_sampling_and_plot: score "bdecat",
#  bdepar chi = 0.5, edgepf = 8, 2 background nodes (AGE, SEX), weightvector = posterior class
#  probabilities, learnBN orderIter (hardlimit 20) then 2 x sampleBN partition chains,
#  edge posterior averaged over the two chains (pdag = TRUE), edges kept if posterior > 0.90).
# Usage: Rs 01_sample_networks.R <cluster indices, comma-separated> <iterations>
# Output: cache/networks/cluster_<k>.rds = list(avg_posterior, adj, seconds)
suppressPackageStartupMessages({ library(BiDAG); library(Matrix) })
args <- commandArgs(TRUE)
ks <- as.integer(strsplit(if (length(args)) args[1] else "1", ",")[[1]])
iterations <- if (length(args) > 1) as.numeric(args[2]) else 1e5
outdir <- file.path(MARCS_ROOT, "../figures/cache/networks")
fit <- readRDS(file.path(MARCS_ROOT, "data/source/marcs_9k.rds"))
dat <- as.data.frame(fit$data); n_bg <- as.integer(fit$n_bg); n <- ncol(dat) - n_bg
set.seed(20261106)
for (k in ks) {
  f <- file.path(outdir, sprintf("cluster_%d_it%d.rds", k, iterations))
  if (file.exists(f)) { message("skip ", k); next }
  t0 <- Sys.time(); message(format(t0), " cluster ", k, " start (iterations ", iterations, ")")
  clusterDAG <- as.matrix(fit$DAGs[[k]]); dimnames(clusterDAG) <- list(colnames(dat), colnames(dat))
  scorepar <- scoreparameters("bdecat", dat, weightvector = fit$probs[, k], bdepar = list(chi = 0.5, edgepf = 8), bgnodes = (n + 1):(n + n_bg))
  ord_start <- BiDAG:::orderdag(clusterDAG)
  space <- clusterDAG | t(clusterDAG)
  it <- learnBN(scorepar, algorithm = "orderIter", startpoint = ord_start, hardlimit = 20, iterpar = list(addspace = space))
  message(format(Sys.time()), " cluster ", k, " orderIter done")
  s1 <- sampleBN(scorepar, algorithm = "partition", iterations = iterations, scoretable = it, startpoint = clusterDAG)
  message(format(Sys.time()), " cluster ", k, " chain 1 done")
  s2 <- sampleBN(scorepar, algorithm = "partition", iterations = iterations, scoretable = it, startpoint = clusterDAG)
  message(format(Sys.time()), " cluster ", k, " chain 2 done")
  avg <- Reduce("+", lapply(list(s1, s2), edgep, pdag = TRUE)) / 2
  avg <- as.matrix(avg); dimnames(avg) <- dimnames(clusterDAG)
  adj <- 1 * (avg > 0.90)
  secs <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  saveRDS(list(avg_posterior = avg, adj = adj, seconds = secs, iterations = iterations, threshold = 0.90), f)
  message(format(Sys.time()), sprintf(" cluster %d saved (%d edges; %.0f s)", k, sum((adj + t(adj)) > 0) / 2, secs))
}
