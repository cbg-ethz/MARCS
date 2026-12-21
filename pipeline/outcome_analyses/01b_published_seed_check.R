# 01b_published_seed_check.R — is the published fit (seed 68) the max-likelihood restart of the 100?
# Input: the 100 published fits in diagchallenge/newrun/marcs_k9/euler_results (seed 68 byte-identical to marcs_9k.rds, sha256 65ea8910...).
# Step 1 (separately): Rscript ../class_learning/99_check_published_best_seed.R <dir> 68 -> published_seed_loglik.csv
# Step 2 (here): agreement between seed 68 and the max-likelihood seed.
if (nzchar(Sys.getenv("MARCS_R_LIB"))) .libPaths(c(Sys.getenv("MARCS_R_LIB"), .libPaths()))
D <- "/cluster/work/bewi/members/mroncador/diagchallenge/newrun/marcs_k9/euler_results"
ll <- read.csv("published_seed_loglik.csv"); best <- ll$seed[which.max(ll$loglik)]
a <- readRDS(file.path(D, "memberships_seed_68.rds"))$clustermembership; b <- readRDS(file.path(D, sprintf("memberships_seed_%d.rds", best)))$clustermembership
tb <- table(a, b); mt <- clue::solve_LSAP(tb, maximum = TRUE)
out <- data.frame(published_seed = 68, loglik_68 = ll$loglik[ll$seed == 68], rank_68 = rank(-ll$loglik)[ll$seed == 68], best_seed = best, loglik_best = max(ll$loglik),
  ARI = aricode::ARI(a, b), AMI = aricode::AMI(a, b), agreement_matched = sum(tb[cbind(seq_len(nrow(tb)), as.integer(mt))]) / length(a))
write.csv(out, "01b_published_seed_check.csv", row.names = FALSE); write.csv(as.data.frame.matrix(tb), "01b_seed68_vs_best_crosstab.csv"); print(out)
