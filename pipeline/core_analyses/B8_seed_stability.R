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
# B8 — stability of the k=9 solution across the 100 EM restarts (run_mar26/marcs_k9/euler_results)
source(file.path(MARCS_ROOT, "pipeline/core_analyses/00_setup.R"))
suppressPackageStartupMessages({ library(aricode); library(ggplot2) })
SCRIPT <- "B8_seed_stability.R"
SEED_DIR <- file.path(MARCS_ROOT, "data/restart_runs/euler_results")
fit9 <- readRDS(file.path(MARCS_ROOT, "data/source/marcs_9k.rds"))
pub <- as.integer(fit9$clustermembership); stopifnot(identical(names(fit9$clustermembership), master$ID))
pub_ll <- tail(fit9$assignprogress, 1)

# ---- load seeds one at a time; keep membership + final objective only ----
memb <- matrix(NA_integer_, nrow = 7180, ncol = 100); ll <- rep(NA_real_, 100); nit <- rep(NA_integer_, 100); kk <- rep(NA_integer_, 100)
for (s in 1:100) {
  f <- file.path(SEED_DIR, sprintf("memberships_seed_%d.rds", s)); if (!file.exists(f)) next
  x <- readRDS(f)
  stopifnot(identical(names(x$clustermembership), master$ID))
  memb[, s] <- as.integer(x$clustermembership); ll[s] <- tail(x$assignprogress, 1); nit[s] <- length(x$assignprogress); kk[s] <- length(unique(memb[, s]))
  rm(x); gc(verbose = FALSE)
}
ok <- which(!is.na(ll))
# log file values (text) for the seeds that have them
log_txt <- readLines(file.path(MARCS_ROOT, "data/restart_runs/seed1.o"), warn = FALSE)
sd_idx <- grep("^\\[1\\] \"Seed ", log_txt)
log_tab <- data.frame(seed = as.integer(sub(".*Seed (\\d+) .*", "\\1", log_txt[sd_idx])),
                      logLik_txt = as.numeric(sub(".*is ", "", sub("\"$", "", log_txt[sd_idx + 1]))),
                      AIC_txt = as.numeric(sub(".*is ", "", sub("\"$", "", log_txt[sd_idx + 2]))),
                      BIC_txt = as.numeric(sub(".*is ", "", sub("\"$", "", log_txt[sd_idx + 3]))))

ari <- sapply(ok, function(s) ARI(memb[, s], pub)); ami <- sapply(ok, function(s) AMI(memb[, s], pub))
seeds <- data.frame(seed = ok, final_objective = ll[ok], n_iter = nit[ok], k_observed = kk[ok], ARI_vs_published = ari, AMI_vs_published = ami)
seeds <- merge(seeds, log_tab, by = "seed", all.x = TRUE)
seeds$identical_to_published <- seeds$ARI_vs_published > 0.9999
seeds <- seeds[order(-seeds$final_objective), ]; seeds$rank <- seq_len(nrow(seeds))
write_tbl(seeds, "B8_seeds.csv")
best <- max(seeds$final_objective); best_seed <- seeds$seed[1]
n_within1 <- sum(seeds$final_objective >= best - 1); n_within10 <- sum(seeds$final_objective >= best - 10)
# distinct local optima: cluster seeds by objective (within 1 unit) and by partition (ARI > 0.999 between seeds)
opt_id <- cumsum(c(TRUE, diff(-seeds$final_objective) > 1)); seeds$optimum_by_objective <- opt_id
# partition-based grouping among seeds (greedy)
part_id <- rep(NA_integer_, nrow(seeds)); g <- 0
for (i in seq_len(nrow(seeds))) { if (!is.na(part_id[i])) next; g <- g + 1; part_id[i] <- g
  for (j in seq_len(nrow(seeds))) if (is.na(part_id[j]) && ARI(memb[, seeds$seed[i]], memb[, seeds$seed[j]]) > 0.999) part_id[j] <- g }
seeds$partition_group <- part_id
write_tbl(seeds, "B8_seeds.csv")
optima <- seeds %>% group_by(partition_group) %>% summarise(n_seeds = n(), best_objective = max(final_objective), ARI_vs_published = max(ARI_vs_published), seeds = paste(seed, collapse = ",")) %>% arrange(-best_objective)
write_tbl(optima, "B8_local_optima.csv")
cat(sprintf("published objective %.4f; best seed %d (%.4f); seeds within 1 unit: %d; within 10: %d; partition groups: %d\n", pub_ll, best_seed, best, n_within1, n_within10, nrow(optima)))

# ---- ARI among top-10 seeds ----
top10 <- seeds$seed[1:10]
pair <- combn(top10, 2); ari_top <- apply(pair, 2, function(p) ARI(memb[, p[1]], memb[, p[2]]))
ari_all_pairs <- combn(ok, 2); ari_allp <- apply(ari_all_pairs, 2, function(p) ARI(memb[, p[1]], memb[, p[2]]))
write_tbl(data.frame(set = c("top-10 seeds (pairwise)", "all seeds (pairwise)", "all seeds vs published"),
                     n_pairs = c(length(ari_top), length(ari_allp), length(ari)),
                     ARI_median = c(median(ari_top), median(ari_allp), median(ari)), ARI_q1 = c(quantile(ari_top, .25), quantile(ari_allp, .25), quantile(ari, .25)),
                     ARI_q3 = c(quantile(ari_top, .75), quantile(ari_allp, .75), quantile(ari, .75)), ARI_min = c(min(ari_top), min(ari_allp), min(ari)), ARI_max = c(max(ari_top), max(ari_allp), max(ari))), "B8_ari_summary.csv")

# ---- per-patient co-clustering with the published solution: "same class as final" frequency ----
# For each seed, map seed clusters to published classes by maximum overlap (Hungarian-free greedy on the confusion matrix),
# then same_class = mapped seed label == published label. Also label-free: fraction of seeds in which patient i is co-clustered with
# the same partners -> use the consensus definition: for patient i, agreement = mean over seeds of ARI-like? Simpler and standard:
# per-patient stability = fraction of seeds in which the patient's seed cluster maps to its published class.
map_seed <- function(s) { ct <- table(memb[, s], pub); m <- rep(NA_integer_, nrow(ct)); used <- integer(0)
  o <- order(-as.vector(ct)); for (idx in o) { r <- (idx - 1) %% nrow(ct) + 1; cc <- (idx - 1) %/% nrow(ct) + 1; if (is.na(m[r]) && !(cc %in% used)) { m[r] <- cc; used <- c(used, cc) } }
  m[as.character(memb[, s])] -> mm; m[match(memb[, s], as.integer(rownames(ct)))] }
same <- sapply(ok, function(s) map_seed(s) == pub)   # 7180 x n_seeds logical
colnames(same) <- ok
stab_all <- rowMeans(same); stab_top <- rowMeans(same[, as.character(top10)])
# true consensus (label-free): co-clustering frequency of patient i with the members of its published class, averaged
# = mean over seeds of (fraction of its published-class mates that share its seed cluster)
cocl <- sapply(ok, function(s) { m <- memb[, s]; out <- numeric(7180)
  for (cl in 1:9) { idx <- which(pub == cl); tb <- table(m[idx]); out[idx] <- (tb[as.character(m[idx])] - 1) / (length(idx) - 1) }; out })
cocl_all <- rowMeans(cocl); cocl_top <- rowMeans(cocl[, match(top10, ok)])
pat <- data.frame(ID = master$ID, class = master$class, same_class_freq_all100 = stab_all, same_class_freq_top10 = stab_top, coclustering_with_classmates_all100 = cocl_all, coclustering_with_classmates_top10 = cocl_top, top1 = NA)
write_tbl(pat, "B8_per_patient_stability.csv")
q <- function(x) c(median = median(x), q1 = unname(quantile(x, .25)), q3 = unname(quantile(x, .75)), mean = mean(x), pct_lt0.5 = 100 * mean(x < .5))
cls <- do.call(rbind, lapply(c(CLASS_LEVELS, "ALL"), function(cl) { idx <- if (cl == "ALL") rep(TRUE, 7180) else master$class == cl
  data.frame(class = cl, n = sum(idx), t(q(stab_all[idx])) %>% `colnames<-`(paste0("same_all100_", names(q(1)))), t(q(stab_top[idx])) %>% `colnames<-`(paste0("same_top10_", names(q(1)))),
             t(q(cocl_all[idx])) %>% `colnames<-`(paste0("cocl_all100_", names(q(1)))), t(q(cocl_top[idx])) %>% `colnames<-`(paste0("cocl_top10_", names(q(1))))) }))
write_tbl(cls, "B8_class_stability.csv")
# class-level: fraction of seeds in which each published class is recovered with Jaccard > 0.5 / > 0.8
jac_cls <- sapply(ok, function(s) sapply(1:9, function(cl) { a <- pub == cl; max(sapply(unique(memb[, s]), function(j) { b <- memb[, s] == j; sum(a & b) / sum(a | b) })) }))
rownames(jac_cls) <- CLUSTER_MAP9
recov <- data.frame(class = CLUSTER_MAP9, jaccard_median_all100 = apply(jac_cls, 1, median), jaccard_q1 = apply(jac_cls, 1, quantile, .25), jaccard_q3 = apply(jac_cls, 1, quantile, .75),
                    pct_seeds_jaccard_gt0.5 = 100 * rowMeans(jac_cls > .5), pct_seeds_jaccard_gt0.8 = 100 * rowMeans(jac_cls > .8), jaccard_median_top10 = apply(jac_cls[, match(top10, ok)], 1, median))
recov <- recov[match(CLASS_LEVELS, recov$class), ]; write_tbl(recov, "B8_class_recovery_jaccard.csv")

# ---- figures ----
p1 <- ggplot(seeds, aes(final_objective, ARI_vs_published)) + geom_point(alpha = .7, colour = "#005F73") + geom_vline(xintercept = pub_ll, linetype = 2, colour = "grey40") +
  labs(x = "Final EM objective (log-likelihood) per seed", y = "ARI vs published solution", title = sprintf("100 EM restarts, k = 9: %d seeds within 1 log-lik unit of the best; %d partition groups", n_within1, nrow(optima))) + theme_classic(base_size = 10)
pat$class_short <- CLASS_SHORT[as.character(pat$class)]
p2 <- ggplot(pat, aes(factor(class_short, levels = CLASS_SHORT), coclustering_with_classmates_all100, fill = factor(class_short, levels = CLASS_SHORT))) + geom_boxplot(outlier.size = .4) +
  scale_fill_manual(values = unname(CLASS_PALETTE), guide = "none") + labs(x = NULL, y = "Co-clustering frequency with published class-mates (100 seeds)", title = "Per-patient class stability across EM restarts") +
  theme_classic(base_size = 10) + theme(axis.text.x = element_text(angle = 35, hjust = 1))
draw2 <- function() { grid::grid.newpage(); grid::pushViewport(grid::viewport(layout = grid::grid.layout(2, 1)))
  print(p1, vp = grid::viewport(layout.pos.row = 1, layout.pos.col = 1)); print(p2, vp = grid::viewport(layout.pos.row = 2, layout.pos.col = 1)) }
png(file.path(PATHS$figures, "B8_seed_stability.png"), width = 9, height = 9, units = "in", res = 300); draw2(); dev.off()
pdf(file.path(PATHS$figures, "B8_seed_stability.pdf"), width = 9, height = 9); draw2(); dev.off()

freeze("B8_n_seeds", length(ok), subset = "k=9 EM restarts", script = SCRIPT, note = sprintf("published objective %.3f = best seed %d; %d seeds identical to published (ARI>0.9999)", pub_ll, best_seed, sum(seeds$identical_to_published)))
freeze("B8_seeds_within_1_loglik_of_best", n_within1, n = length(ok), subset = "k=9 EM restarts", script = SCRIPT, note = sprintf("within 10 units: %d; distinct partition groups (ARI<0.999): %d; objective-based optima: %d", n_within10, nrow(optima), max(opt_id)))
freeze("B8_ARI_vs_published_median", median(ari), n = length(ok), subset = "all seeds", script = SCRIPT, note = sprintf("IQR %.3f-%.3f; min %.3f; top-10 pairwise median %.3f (min %.3f)", quantile(ari, .25), quantile(ari, .75), min(ari), median(ari_top), min(ari_top)))
freeze("B8_patient_stability_median_all100", median(cocl_all), n = 7180, subset = "all", script = SCRIPT, note = sprintf("IQR %.3f-%.3f; same-class-as-final median %.3f (IQR %.3f-%.3f)", quantile(cocl_all, .25), quantile(cocl_all, .75), median(stab_all), quantile(stab_all, .25), quantile(stab_all, .75)))
freeze("B8_patient_stability_median_top10", median(cocl_top), n = 7180, subset = "all", script = SCRIPT, note = sprintf("IQR %.3f-%.3f", quantile(cocl_top, .25), quantile(cocl_top, .75)))
for (i in seq_len(nrow(cls))) if (cls$class[i] != "ALL") freeze(paste0("B8_class_stability_cocl_all100_median_", gsub("[^A-Za-z0-9]", "_", cls$class[i])), cls$cocl_all100_median[i], n = cls$n[i], subset = cls$class[i], script = SCRIPT, note = sprintf("IQR %.3f-%.3f; top10 median %.3f; Jaccard>0.8 in %.0f%% of seeds", cls$cocl_all100_q1[i], cls$cocl_all100_q3[i], cls$cocl_top10_median[i], recov$pct_seeds_jaccard_gt0.8[i]))
message("B8 done"); print(head(seeds[, c("seed", "rank", "final_objective", "logLik_txt", "BIC_txt", "ARI_vs_published", "AMI_vs_published", "partition_group")], 15)); print(optima); print(cls[, c("class", "n", "same_all100_median", "same_top10_median", "cocl_all100_median", "cocl_all100_q1", "cocl_all100_q3", "cocl_top10_median")]); print(recov)
