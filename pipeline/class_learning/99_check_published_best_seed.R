#!/usr/bin/env Rscript
# ============================================================================
# OPTIONAL verification, unrelated to the refits but using the same rule.
#
# The published fit was selected from 100 restarts by run_mar26/marcs_k9/
# get_best_seed.tmp.R, and marcs_9k.rds is byte-identical to
# memberships_seed_68.rds. However, in that script `myseed()` is applied to a
# LIST of 100 fits' `assignprogress` objects, whereas clustNet's own
# getBestSeed() expects ONE fit's `assignprogress` (one entry per EM seed).
# As written, `x[length(x)]` therefore returns the whole last EM trace rather
# than its final value, so the index it maximises is not the seed index.
#
# This script recomputes the best seed with the intended rule — highest final
# log-likelihood across EM seeds, per job — and reports whether seed 68 wins.
# If it does not, the published fit is not the maximum-likelihood restart and
# that has to be stated (or the fit changed) before submission.
#
#   usage: Rscript --vanilla 99_check_published_best_seed.R <dir_with_100_rds> [published_seed]
#   e.g.   Rscript --vanilla 99_check_published_best_seed.R run_mar26/marcs_k9/euler_results 68
# ============================================================================
args <- commandArgs(trailingOnly = TRUE)
if (!length(args)) stop("usage: 99_check_published_best_seed.R <dir_with_100_rds> [published_seed]")
dir <- args[1]; pubseed <- if (length(args) > 1) as.integer(args[2]) else 68L
fs <- list.files(dir, pattern = "^memberships_seed_\\d+\\.rds$", full.names = TRUE)
if (!length(fs)) stop("no memberships_seed_*.rds in ", dir)
cat("files:", length(fs), "in", dir, "\n\n")

rows <- do.call(rbind, lapply(fs, function(f) {
  r <- readRDS(f)
  ap <- r$assignprogress
  per_em <- unlist(lapply(ap, function(x) x[length(x)]))       # final loglik of each EM seed
  data.frame(seed = as.integer(sub(".*_(\\d+)\\.rds$", "\\1", f)),
             n_em = length(ap), loglik = if (length(per_em)) max(per_em) else NA_real_,
             k = length(unique(r$clustermembership)), stringsAsFactors = FALSE)
}))
rows <- rows[order(-rows$loglik), ]
cat("EM seeds per job:", paste(sort(unique(rows$n_em)), collapse = "/"),
    "| jobs not returning 9 classes:", sum(rows$k != 9), "\n\n")
cat("top 5 by final log-likelihood:\n"); print(head(rows, 5), row.names = FALSE)
cat("\npublished seed", pubseed, "rank:", which(rows$seed == pubseed), "of", nrow(rows),
    "| loglik", sprintf("%.3f", rows$loglik[rows$seed == pubseed]),
    "| best is seed", rows$seed[1], sprintf("(%.3f)", rows$loglik[1]), "\n")
cat(if (rows$seed[1] == pubseed) "\nOK: the published fit IS the maximum-likelihood restart.\n"
    else sprintf("\nMISMATCH: seed %d has a higher final log-likelihood than the published seed %d (difference %.3f).\n",
                 rows$seed[1], pubseed, rows$loglik[1] - rows$loglik[rows$seed == pubseed]))
write.csv(rows, "published_seed_loglik.csv", row.names = FALSE)   # written in the current directory
cat("\nwritten: published_seed_loglik.csv\n")
