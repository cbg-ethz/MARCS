#!/usr/bin/env Rscript
# D_addedvalue.R — added-value engine (same procedure as label_analyses/C6_added_value_adjusted.R::run_one), generalised:
#   Cox OS: reference (score + covariates) vs extended (+ add); LRT, dAIC, Harrell c (apparent), Uno c (tau 5 y),
#   500-resample Harrell optimism correction of delta-c (refit in resample, evaluate on original), percentile CI of the
#   resample delta-c and the same interval shifted by the optimism ("shifted percentile" CI for the corrected delta-c).
#   reverse = TRUE: reference = add + covariates, extended = + score.
CLIN <- c("AGE", "BM_BLASTS", "HB", "lPLT", "lWBC")
av_prep <- function(m) { m$lPLT <- log(m$PLT + 1); m$lWBC <- log(m$WBC + 0.1); m$SEXm <- as.integer(m$SEX == "M"); m }
.mm <- function(d, terms) { if (!length(terms)) return(NULL); X <- model.matrix(as.formula(paste("~", paste(terms, collapse = "+"))), d); X[, -1, drop = FALSE] }
.fitc <- function(t, s, X, st) { if (is.null(st)) coxph(Surv(t, s) ~ X, ties = "efron") else coxph(Surv(t, s) ~ X + strata(st), ties = "efron") }
.cidx <- function(t, s, lp, st, uno = FALSE) {
  f <- if (is.null(st)) concordance(Surv(t, s) ~ lp, reverse = TRUE, timewt = if (uno) "n/G2" else "n", ymax = if (uno) 5 else NULL)
       else concordance(Surv(t, s) ~ lp + strata(st), reverse = TRUE, timewt = if (uno) "n/G2" else "n", ymax = if (uno) 5 else NULL)
  f$concordance }
.lpred <- function(f, X) { b <- coef(f); b[is.na(b)] <- 0; drop(X %*% b) }
run_av <- function(d, score, ref_terms, add = "class", reverse = FALSE, strat = FALSE, B = 500, seed = 20261106, time = "OS_YEARS", status = "OS_STATUS", cores = 2, need = NULL) {
  need <- unique(c(time, status, score, ref_terms, add, need))
  d <- d[complete.cases(d[, need, drop = FALSE]), , drop = FALSE]
  for (v in need) if (is.factor(d[[v]])) d[[v]] <- droplevels(d[[v]])
  base_terms <- if (reverse) c(add, ref_terms) else c(score, ref_terms); add_term <- if (reverse) score else add
  X0 <- .mm(d, base_terms); X1 <- cbind(X0, .mm(d, add_term))
  st <- if (strat) d$cohort else NULL; t <- d[[time]]; s <- d[[status]]
  f0 <- .fitc(t, s, X0, st); f1 <- .fitc(t, s, X1, st)
  lr <- 2 * (f1$loglik[2] - f0$loglik[2]); dfd <- sum(!is.na(coef(f1))) - sum(!is.na(coef(f0)))
  aic0 <- -2 * f0$loglik[2] + 2 * sum(!is.na(coef(f0))); aic1 <- -2 * f1$loglik[2] + 2 * sum(!is.na(coef(f1)))
  c0 <- .cidx(t, s, .lpred(f0, X0), st); c1 <- .cidx(t, s, .lpred(f1, X1), st)
  u0 <- .cidx(t, s, .lpred(f0, X0), st, TRUE); u1 <- .cidx(t, s, .lpred(f1, X1), st, TRUE)
  bs <- if (B > 0) do.call(rbind, parallel::mclapply(seq_len(B), function(bb) {
    set.seed(seed + bb); i <- sample.int(nrow(d), replace = TRUE); stb <- if (strat) st[i] else NULL
    g0 <- tryCatch(.fitc(t[i], s[i], X0[i, , drop = FALSE], stb), error = function(e) NULL); g1 <- tryCatch(.fitc(t[i], s[i], X1[i, , drop = FALSE], stb), error = function(e) NULL)
    if (is.null(g0) || is.null(g1)) return(c(NA, NA))
    c(.cidx(t[i], s[i], .lpred(g1, X1[i, , drop = FALSE]), stb) - .cidx(t[i], s[i], .lpred(g0, X0[i, , drop = FALSE]), stb),
      .cidx(t, s, .lpred(g1, X1), st) - .cidx(t, s, .lpred(g0, X0), st)) }, mc.cores = cores)) else matrix(NA_real_, 1, 2)
  opt <- mean(bs[, 1] - bs[, 2], na.rm = TRUE)
  data.frame(n = nrow(d), events = sum(s), stratified_by_cohort = strat, LRT_chisq = lr, LRT_df = dfd, LRT_p = pchisq(lr, dfd, lower.tail = FALSE),
             dAIC = aic0 - aic1, c_ref = c0, c_ext = c1, delta_c = c1 - c0,
             delta_c_boot_lo = quantile(bs[, 1], 0.025, na.rm = TRUE), delta_c_boot_hi = quantile(bs[, 1], 0.975, na.rm = TRUE),
             optimism = opt, delta_c_corrected = (c1 - c0) - opt,
             corrected_ci_lo_shifted = quantile(bs[, 1], 0.025, na.rm = TRUE) - opt, corrected_ci_hi_shifted = quantile(bs[, 1], 0.975, na.rm = TRUE) - opt,
             uno5_ref = u0, uno5_ext = u1, delta_uno5 = u1 - u0, B_ok = sum(!is.na(bs[, 1])), lt100_events = sum(s) < 100, row.names = NULL)
}
