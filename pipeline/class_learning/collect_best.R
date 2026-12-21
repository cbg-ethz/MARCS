#!/usr/bin/env Rscript
# ============================================================================
# Run on Euler after the jobs finish. For each configuration, picks the seed
# with the highest final log-likelihood (the rule used for the published fit,
# run_mar26/marcs_k9/get_best_seed.tmp.R) and writes a small bundle to bring back.
#
# Output in return/:
#   best_<config>.rds          the chosen fit, one per configuration
#   seed_summary.csv           every seed: loglik, minutes, class sizes, best flag
#   all_seed_memberships.csv   every seed's memberships (seed-stability ARI, computed locally)
#   COLLECT_LOG.txt            what was found, what was missing, what was unreadable
#
#   usage: Rscript --vanilla collect_best.R
# ============================================================================
base <- Sys.getenv("MARCS_BASE", getwd())
source(file.path(base, "_common.R"))
res_dir <- file.path(base, "euler_results")
out <- file.path(base, "return"); dir.create(out, showWarnings = FALSE, recursive = TRUE)
log <- c(sprintf("collect_best.R  %s", format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z")), "")
say <- function(...) { m <- sprintf(...); cat(m, "\n"); log <<- c(log, m) }

summ <- list(); mem <- list()
for (cfg in CONFIGS) {
  fs <- list.files(file.path(res_dir, cfg), pattern = "^memberships_seed_\\d+\\.rds$", full.names = TRUE)
  if (!length(fs)) { say("%-11s no result files", cfg); next }
  rows <- list(); bad <- character()
  for (f in fs) {
    r <- tryCatch(readRDS(f), error = function(e) NULL)
    if (is.null(r) || is.null(r$clustermembership)) { bad <- c(bad, basename(f)); next }
    rows[[f]] <- data.frame(
      config = cfg, file = basename(f),
      seed = if (!is.null(r$pipeline$seed)) r$pipeline$seed else as.integer(sub(".*_(\\d+)\\.rds$", "\\1", f)),
      loglik = final_loglik(r),
      minutes = if (!is.null(r$pipeline$minutes)) r$pipeline$minutes else NA_real_,
      n_train = length(r$clustermembership),
      k_found = length(unique(r$clustermembership)),
      class_sizes = paste(as.vector(table(r$clustermembership)), collapse = "/"),
      clustNet = if (!is.null(r$pipeline$clustNet)) r$pipeline$clustNet else NA_character_,
      stringsAsFactors = FALSE)
    mem[[f]] <- data.frame(config = cfg, seed = rows[[f]]$seed,
                           ID = if (!is.null(r$pipeline$train_ids)) r$pipeline$train_ids else names(r$clustermembership),
                           class = as.integer(r$clustermembership), stringsAsFactors = FALSE)
  }
  if (length(bad)) say("%-11s UNREADABLE: %s", cfg, paste(bad, collapse = ", "))
  if (!length(rows)) next
  s <- do.call(rbind, rows)
  if (any(s$k_found != 9L)) say("%-11s WARNING: %d seed(s) did not return 9 classes (seeds %s)",
                                cfg, sum(s$k_found != 9L), paste(s$seed[s$k_found != 9L], collapse = ","))
  if (all(is.na(s$loglik))) { say("%-11s no usable log-likelihood in any seed; not collected", cfg); next }
  wb <- which.max(s$loglik)
  s$best <- seq_len(nrow(s)) == wb
  file.copy(names(rows)[wb], file.path(out, sprintf("best_%s.rds", cfg)), overwrite = TRUE)
  mn <- if (all(is.na(s$minutes))) c(NA_real_, NA_real_) else range(s$minutes, na.rm = TRUE)
  say("%-11s %2d seed(s) | best seed %d | loglik %.2f (range %.2f to %.2f) | %s min",
      cfg, nrow(s), s$seed[wb], max(s$loglik, na.rm = TRUE),
      min(s$loglik, na.rm = TRUE), max(s$loglik, na.rm = TRUE),
      if (anyNA(mn)) "?" else sprintf("%.0f-%.0f", mn[1], mn[2]))
  summ[[cfg]] <- s
}
if (!length(summ)) { writeLines(log, file.path(out, "COLLECT_LOG.txt")); stop("no readable results in ", res_dir) }

S <- do.call(rbind, summ)
write.csv(S, file.path(out, "seed_summary.csv"), row.names = FALSE)
write.csv(do.call(rbind, mem), file.path(out, "all_seed_memberships.csv"), row.names = FALSE)

miss <- setdiff(CONFIGS, names(summ))
if (length(miss)) say("\nMISSING configurations: %s", paste(miss, collapse = ", "))
say("\nreturn/ written. Bring it back with:")
say("  tar czf class_learning_return.tgz return logs")
writeLines(log, file.path(out, "COLLECT_LOG.txt"))
