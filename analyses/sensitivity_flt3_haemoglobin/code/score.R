MARCS_ROOT <- Sys.getenv("MARCS_ROOT", "../..")   # run from analyses/sensitivity_flt3_haemoglobin/: Rscript code/<script>.R
suppressPackageStartupMessages(library(Matrix))
f <- readRDS(file.path(MARCS_ROOT, "data/source/marcs_9k.rds"))
Xtr <- as.matrix(f$data); storage.mode(Xtr) <- "integer"
nb <- 2; n <- ncol(Xtr) - nb; chi <- 0.5
cv <- apply(Xtr, 2, function(x) length(unique(x)))
lev0 <- apply(Xtr, 2, min)
probs <- f$probs; K <- ncol(probs)
score_against <- function(Xnew, k, pen = 0) {
  A <- as.matrix(f$DAGs[[k]]); w <- probs[, k]
  out <- numeric(nrow(Xnew))
  for (j in 1:n) {
    pa <- which(A[, j] != 0)
    r <- cv[j]; q <- if (length(pa)) prod(cv[pa]) else 1
    # parent config index
    cfg <- function(M) { if (!length(pa)) return(rep(1L, nrow(M))); idx <- rep(0L, nrow(M)); m <- 1L
      for (p in pa) { idx <- idx + (M[, p] - lev0[p]) * m; m <- m * cv[p] }; idx + 1L }
    ctr <- cfg(Xtr); cnw <- cfg(Xnew)
    N <- matrix(0, q, r); vtr <- Xtr[, j] - lev0[j] + 1L
    agg <- tapply(w, list(factor(ctr, levels = 1:q), factor(vtr, levels = 1:r)), sum); agg[is.na(agg)] <- 0; N <- agg
    a_jk <- chi / (r * q); a_j <- chi / q
    vnw <- Xnew[, j] - lev0[j] + 1L
    out <- out + log((N[cbind(cnw, vnw)] + a_jk) / (rowSums(N)[cnw] + a_j)) - pen * length(pa)
  }
  out
}
assign_probs <- function(Xnew, pen = 0) {
  sc <- sapply(1:K, function(k) score_against(Xnew, k, pen))
  if (is.null(dim(sc))) sc <- matrix(sc, nrow = 1)
  tau <- colSums(probs) + chi; tau <- tau / sum(tau)
  l <- sweep(sc, 2, log(tau), "+"); l <- l - apply(l, 1, max); p <- exp(l); p / rowSums(p)
}
