#!/usr/bin/env Rscript
# Two-dimensional embedding of the nine MARCS classes, following clustNet::density_plot:
# every patient is scored against each class network (BiDAG::scoreagainstDAG), the scores are
# turned into a membership distribution, patients are compared by Jensen-Shannon divergence and
# the divergence matrix is reduced by classical multidimensional scaling. The embedding is cached
# because the pairwise step is the expensive part of Figure 1; 10_fig1_density_features.R reads it.
#
#   Rscript pipeline/figure_code/01b_density_embedding.R
#
# The Jensen-Shannon step is computed blockwise from the identity
# JS(P,Q) = H((P+Q)/2) - (H(P)+H(Q))/2, which is the same quantity clustNet accumulates in its
# double loop, and the reduction squares the divergences exactly as stats::cmdscale does.
MARCS_ROOT <- Sys.getenv("MARCS_ROOT", unset = "")
if (!nzchar(MARCS_ROOT)) {
  wd <- normalizePath(getwd(), mustWork = TRUE)
  while (!file.exists(file.path(wd, "MARCS_REPOSITORY")) && dirname(wd) != wd) wd <- dirname(wd)
  MARCS_ROOT <- wd
}
suppressPackageStartupMessages({library(BiDAG)})
OUT <- file.path(MARCS_ROOT, "figures/cache/density"); dir.create(OUT, FALSE, TRUE)

fit  <- readRDS(file.path(MARCS_ROOT, "data/source/marcs_9k.rds"))
dat  <- as.data.frame(fit$data)
memb <- as.integer(fit$clustermembership)
K    <- length(fit$DAGs)
n    <- nrow(dat)
cvec <- apply(dat, 2, function(x) length(unique(x)))
cat("patients:", n, " features:", ncol(dat), " classes:", K, "\n")

## 1. score every patient against every class network -------------------------
S <- matrix(NA_real_, n, K)
for (k in seq_len(K)) {
  w <- as.numeric(memb == k)
  sp <- BiDAG::scoreparameters("bdecat", dat, weightvector = w)
  S[, k] <- BiDAG::scoreagainstDAG(sp, fit$DAGs[[k]], dat, bdecatCvec = cvec)
  cat("scored against class", k, "\n")
}
saveRDS(S, file.path(OUT, "scores_against_classes_k9.rds"))

## 2. membership distributions ------------------------------------------------
P <- exp(S - apply(S, 1, max)); P <- P / rowSums(P)
LP <- ifelse(P > 0, log(P), 0)
H  <- -rowSums(P * LP)                       # Shannon entropy of each patient's distribution

## 3. pairwise Jensen-Shannon divergence, blockwise ---------------------------
D <- matrix(0, n, n)
BL <- 250L
for (s in seq(1L, n, by = BL)) {
  e <- min(s + BL - 1L, n)
  A <- P[s:e, , drop = FALSE]
  HM <- matrix(0, e - s + 1L, n)
  for (k in seq_len(K)) {                    # M = (A_i + P_j)/2, accumulate -M log M over features
    M <- outer(A[, k], P[, k], "+") / 2
    HM <- HM - ifelse(M > 0, M * log(M), 0)
  }
  D[s:e, ] <- HM - (outer(H[s:e], rep(1, n)) + outer(rep(1, e - s + 1L), H)) / 2
  if (((s - 1L) %/% BL) %% 8L == 0L) cat("  JS rows", s, "-", e, "\n")
}
D[D < 0] <- 0; D <- (D + t(D)) / 2; diag(D) <- 0

## 4. classical multidimensional scaling (top two axes) ------------------------
D2 <- D^2
rm(D); gc()
rmean <- rowMeans(D2); gmean <- mean(rmean)
B <- -0.5 * (D2 - outer(rmean, rep(1, n)) - outer(rep(1, n), rmean) + gmean)
rm(D2); gc()
if (requireNamespace("RSpectra", quietly = TRUE)) {
  ev <- RSpectra::eigs_sym(B, k = 2, which = "LA")
} else {
  e0 <- eigen(B, symmetric = TRUE); ev <- list(values = e0$values[1:2], vectors = e0$vectors[, 1:2])
}
xy <- sweep(ev$vectors, 2, sqrt(pmax(ev$values, 0)), "*")
colnames(xy) <- c("dim1", "dim2")
saveRDS(list(xy = xy, memb = memb, ids = names(fit$clustermembership),
             eigenvalues = ev$values, entropy = H),
        file.path(OUT, "density_embedding_k9.rds"))
cat("\nembedding written to", file.path(OUT, "density_embedding_k9.rds"), "\n")
print(round(ev$values, 4))
