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
# MARCS v3 refits on Euler — one job = one (config, seed).
#
# Same model and same call as the published fit (run_mar26/marcs_k9/cluster_script.R):
#   clustNet::get_clusters(k_clust = 9, n_bg = 2 [AGE, SEX], quick = FALSE,
#                          EMseeds = 1, bdepar = list(chi = 0.5, edgepf = 8))
#   set.seed(seed)
# Nothing about the model is changed here; only the training set (LOCO) or the
# feature set (NOBLAST) differs.
#
# usage: Rscript --vanilla cluster_script.R <CONFIG> <SEED>
#   LOCO_Tazi | LOCO_IWGPM | LOCO_Kewan  fit on the two other cohorts
#                                        (the held-out cohort is assigned later, locally)
#   NOBLAST                              all 7,180 patients, BM_BLASTS removed
#   REPRO                                all 7,180 patients, published inputs
#                                        (environment check; use SEED 68)
#
# env:  MARCS_BASE    bundle root on the cluster
#       MARCS_DRYRUN=1  print the training-set dimensions and exit
#       MARCS_FORCE=1   recompute even if the output .rds already exists
# ============================================================================
suppressPackageStartupMessages(library(clustNet))
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2) stop("usage: cluster_script.R <CONFIG> <SEED>")
config <- args[1]; seednumber <- as.integer(args[2])
base <- Sys.getenv("MARCS_BASE", file.path(MARCS_ROOT, "class_learning"))
source(file.path(base, "_common.R"))
if (!config %in% CONFIGS) stop("unknown config ", config, " (expected one of ", paste(CONFIGS, collapse = ", "), ")")
if (is.na(seednumber)) stop("seed must be an integer")

out_dir <- file.path(base, "euler_results", config)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
out_f <- file.path(out_dir, sprintf("memberships_seed_%d.rds", seednumber))
if (file.exists(out_f) && Sys.getenv("MARCS_FORCE") != "1") {
  cat(sprintf("config %s | seed %d | output already exists, nothing to do (MARCS_FORCE=1 to redo)\n", config, seednumber))
  quit(save = "no", status = 0)
}

X   <- read.csv(file.path(base, "data", "marcs_input_7180.csv"), stringsAsFactors = FALSE)
coh <- read.csv(file.path(base, "data", "cohort_and_published_class.csv"), stringsAsFactors = FALSE)
stopifnot(identical(X$ID, coh$ID), nrow(X) == 7180, ncol(X) == 51)
ids <- X$ID; X$ID <- NULL

keep <- switch(config,
  LOCO_Tazi  = coh$cohort != "Tazi",
  LOCO_IWGPM = coh$cohort != "IWGPM",
  LOCO_Kewan = coh$cohort != "Kewan",
  NOBLAST    = rep(TRUE, nrow(X)),
  REPRO      = rep(TRUE, nrow(X)))
if (config == "NOBLAST") X$BM_BLASTS <- NULL

Xtr <- X[keep, , drop = FALSE]; rownames(Xtr) <- ids[keep]
n_cov <- 2
stopifnot(identical(tail(colnames(Xtr), 2), c("AGE", "SEX")),      # n_bg = 2 -> covariates last
          ncol(Xtr) == if (config == "NOBLAST") 49L else 50L,
          nrow(Xtr) == switch(config, LOCO_Tazi = 3638L, LOCO_IWGPM = 4899L, LOCO_Kewan = 5823L, 7180L),
          !anyNA(Xtr))

cat(sprintf("config %s | seed %d | n = %d | features = %d | start %s\n",
            config, seednumber, nrow(Xtr), ncol(Xtr), format(Sys.time())))
cat("clustNet", as.character(packageVersion("clustNet")),
    "| BiDAG", as.character(packageVersion("BiDAG")),
    "| R", paste0(R.version$major, ".", R.version$minor), "\n")
if (Sys.getenv("MARCS_DRYRUN") == "1") { cat("dry run, exiting\n"); quit(save = "no", status = 0) }

t0 <- Sys.time()
set.seed(seednumber)
res <- get_clusters(Xtr, k_clust = 9, n_bg = n_cov, quick = FALSE, EMseeds = 1,
                    bdepar = list(chi = 0.5, edgepf = 8))
res$pipeline <- list(config = config, seed = seednumber, n_train = nrow(Xtr),
                     features = colnames(Xtr), train_ids = rownames(Xtr),
                     minutes = as.numeric(difftime(Sys.time(), t0, units = "mins")),
                     loglik = final_loglik(res),
                     clustNet = as.character(packageVersion("clustNet")),
                     BiDAG = as.character(packageVersion("BiDAG")),
                     R = paste0(R.version$major, ".", R.version$minor),
                     finished = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"))
saveRDS(res, out_f)
cat(sprintf("done in %.1f min; final loglik %.3f; class sizes %s\n",
            res$pipeline$minutes, res$pipeline$loglik,
            paste(as.vector(table(res$clustermembership)), collapse = "/")))
