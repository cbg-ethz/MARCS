#!/usr/bin/env Rscript
# 02_fit_one.R — one clustNet restart on the noGenAML input, same settings as the published fit
# (n_bg = 2, quick = FALSE, EMseeds = 1, chi = 0.5, edgepf = 8). Usage (from this folder): Rscript 02_fit_one.R <k> <restart>
suppressPackageStartupMessages(library(clustNet))
a <- commandArgs(TRUE); k <- as.integer(a[1]); i <- as.integer(a[2])
HERE <- normalizePath(Sys.getenv("NOGEN_HERE", getwd()))
inp <- readRDS(file.path(HERE, "data/input_noGenAML.rds"))
out <- file.path(HERE, "fits", sprintf("k%02d", k)); dir.create(out, recursive = TRUE, showWarnings = FALSE)
f <- file.path(out, sprintf("restart_%03d.rds", i)); if (file.exists(f)) quit(save = "no")
RNGkind("L'Ecuyer-CMRG"); set.seed(20261113 + 1000 * k + i)
fit <- clustNet::get_clusters(inp$X, k_clust = k, n_bg = 2, quick = FALSE, EMseeds = 1, bdepar = list(chi = .5, edgepf = 8))
fit$refit_meta <- list(k = k, restart = i, seed = 20261113 + 1000 * k + i, ids = inp$ids, time = Sys.time())
saveRDS(fit, f)
