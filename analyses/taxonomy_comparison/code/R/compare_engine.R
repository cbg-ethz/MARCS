# compare_engine.R — head-to-head prognostic comparison of patient partitions (taxonomies) for overall survival.
#
# For each model (covariates + one or more taxonomies) on the SAME patients:
#   * Harrell's C (apparent), Harrell bootstrap optimism (refit in resample, evaluate in original), corrected C
#   * Brier score at tau years (IPCW, Kaplan-Meier censoring distribution) and IPA = 1 - BS/BS(KM null),
#     both optimism-corrected in the same resamples
#   * likelihood-ratio tests for nested models (does taxonomy A add to covariates + taxonomy B?), AIC
#   * paired differences between models (same resamples) with shifted-percentile 95% intervals
# Rare groups are pooled for estimation only (fixed before the bootstrap): < min_n patients or < min_ev deaths.
suppressPackageStartupMessages({ library(survival); library(parallel) })

pool_rare <- function(x, time, status, min_n = 20, min_ev = 5, pooled_label = "pooled (rare groups)") {
  x <- as.character(x)
  tab_n <- table(x); tab_e <- tapply(status, x, sum)
  rare <- names(tab_n)[tab_n < min_n | tab_e[names(tab_n)] < min_ev]
  y <- ifelse(x %in% rare, pooled_label, x)
  # if the pooled group itself is tiny it is still kept (it only absorbs groups too small to estimate)
  list(x = y, rare = rare, map = data.frame(group = names(tab_n), n = as.integer(tab_n), deaths = as.integer(tab_e[names(tab_n)]),
                                            model_group = ifelse(names(tab_n) %in% rare, pooled_label, names(tab_n)), row.names = NULL))
}

.design <- function(d, terms) {
  if (!length(terms)) return(matrix(numeric(0), nrow(d), 0))
  X <- model.matrix(as.formula(paste("~", paste(terms, collapse = "+"))), d); X[, -1, drop = FALSE]
}
.fit <- function(t, s, X) {
  if (ncol(X) == 0) return(list(coef = numeric(0), loglik = c(NA, coxph(Surv(t, s) ~ 1)$loglik[1]), H = NULL))
  f <- coxph(Surv(t, s) ~ X, ties = "breslow", control = coxph.control(iter.max = 50))
  b <- coef(f); b[is.na(b)] <- 0
  lp <- drop(X %*% b)
  # Breslow cumulative baseline hazard (lp not centred)
  ut <- sort(unique(t[s == 1])); r <- exp(lp)
  o <- order(t); cs <- rev(cumsum(rev(r[o]))); ts <- t[o]
  risk_at <- function(u) cs[findInterval(u, ts, left.open = TRUE) + 1]
  d_at <- as.numeric(table(factor(t[s == 1], levels = ut)))
  H <- cumsum(d_at / risk_at(ut))
  list(coef = b, loglik = f$loglik, H = list(time = ut, H = H), ndf = sum(!is.na(coef(f))))
}
.H_at <- function(H, tau) { if (is.null(H)) return(NA); i <- findInterval(tau, H$time); if (i == 0) 0 else H$H[i] }
.harrell <- function(t, s, lp) concordance(Surv(t, s) ~ lp, reverse = TRUE)$concordance
.ipcw_brier <- function(t, s, S_tau, tau) {
  # censoring KM evaluated at T_i- and tau
  G <- survfit(Surv(t, 1 - s) ~ 1)
  Gf <- stepfun(G$time, c(1, G$surv))
  Gt <- Gf(t - 1e-8); Gtau <- Gf(tau)
  w_ev <- (t <= tau & s == 1) / pmax(Gt, 1e-8); w_alive <- (t > tau) / max(Gtau, 1e-8)
  mean(w_ev * S_tau^2 + w_alive * (1 - S_tau)^2)
}
.km_at <- function(t, s, tau) { k <- survfit(Surv(t, s) ~ 1); stepfun(k$time, c(1, k$surv))(tau) }

# evaluate a fitted model (coef, H) on data (t, s, X)
.evalm <- function(fit, t, s, X, tau) {
  lp <- if (ncol(X)) drop(X %*% fit$coef) else rep(0, length(t))
  C <- if (ncol(X)) .harrell(t, s, lp) else 0.5
  S_tau <- if (ncol(X)) exp(-.H_at(fit$H, tau) * exp(lp)) else rep(.km_at(t, s, tau), length(t))
  BS <- .ipcw_brier(t, s, S_tau, tau)
  BS0 <- .ipcw_brier(t, s, rep(.km_at(t, s, tau), length(t)), tau)
  c(C = C, BS = BS, IPA = 1 - BS / BS0)
}

# models: named list of character vectors of terms. d must contain time/status and all terms (complete cases).
compare_models <- function(d, models, time = "OS_YEARS", status = "OS_STATUS", tau = 5, B = 500, seed = 20261113,
                           cores = max(1, parallel::detectCores() - 0), pairs = NULL) {
  t <- d[[time]]; s <- d[[status]]
  Xs <- lapply(models, function(tr) .design(d, tr))
  fits <- lapply(Xs, function(X) .fit(t, s, X))
  app <- t(sapply(names(models), function(m) .evalm(fits[[m]], t, s, Xs[[m]], tau)))
  boot <- mclapply(seq_len(B), function(b) {
    set.seed(seed + b); i <- sample.int(length(t), replace = TRUE)
    out <- sapply(names(models), function(m) {
      Xb <- Xs[[m]][i, , drop = FALSE]
      fb <- tryCatch(.fit(t[i], s[i], Xb), error = function(e) NULL)
      if (is.null(fb)) return(rep(NA, 6))
      c(.evalm(fb, t[i], s[i], Xb, tau), .evalm(fb, t, s, Xs[[m]], tau))
    })
    out # 6 x M: rows 1-3 apparent in resample, 4-6 test on original
  }, mc.cores = cores)
  ok <- !sapply(boot, function(z) any(is.na(z)))
  arr <- simplify2array(boot[ok])            # 6 x M x B
  opt <- apply(arr[1:3, , , drop = FALSE] - arr[4:6, , , drop = FALSE], c(1, 2), mean)  # 3 x M
  metr <- data.frame(model = names(models), n = length(t), deaths = sum(s),
                     n_params = sapply(fits, function(f) if (is.null(f$ndf)) 0 else f$ndf),
                     loglik = sapply(fits, function(f) f$loglik[2]),
                     C_apparent = app[, "C"], C_optimism = opt[1, ], C_corrected = app[, "C"] - opt[1, ],
                     Brier_apparent = app[, "BS"], Brier_optimism = opt[2, ], Brier_corrected = app[, "BS"] - opt[2, ],
                     IPA_apparent = app[, "IPA"], IPA_optimism = opt[3, ], IPA_corrected = app[, "IPA"] - opt[3, ],
                     B_ok = sum(ok), tau = tau, row.names = NULL)
  metr$AIC <- -2 * metr$loglik + 2 * metr$n_params
  dif <- NULL
  if (!is.null(pairs)) {
    dif <- do.call(rbind, lapply(pairs, function(p) {
      a <- p[1]; bm <- p[2]
      do.call(rbind, lapply(1:3, function(k) {
        nm <- c("C", "Brier", "IPA")[k]
        app_d <- app[a, k] - app[bm, k]
        # resample (apparent-in-resample) difference distribution and its optimism
        dres <- arr[k, a, ] - arr[k, bm, ]; dtest <- arr[k + 3, a, ] - arr[k + 3, bm, ]
        o <- mean(dres - dtest)
        data.frame(metric = nm, model_A = a, model_B = bm, diff_apparent = app_d, diff_optimism = o,
                   diff_corrected = app_d - o, ci_lo = quantile(dres, 0.025) - o, ci_hi = quantile(dres, 0.975) - o, row.names = NULL)
      }))
    }))
  }
  list(metrics = metr, diffs = dif, fits = fits)
}

lrt_nested <- function(d, small, big, time = "OS_YEARS", status = "OS_STATUS", label = NULL) {
  t <- d[[time]]; s <- d[[status]]
  f0 <- .fit(t, s, .design(d, small)); f1 <- .fit(t, s, .design(d, big))
  ll0 <- if (length(small)) f0$loglik[2] else coxph(Surv(t, s) ~ 1)$loglik[1]
  chi <- 2 * (f1$loglik[2] - ll0); df <- f1$ndf - (if (length(small)) f0$ndf else 0)
  data.frame(test = if (is.null(label)) paste(paste(small, collapse = "+"), "->", paste(big, collapse = "+")) else label,
             chisq = chi, df = df, p = pchisq(chi, df, lower.tail = FALSE), row.names = NULL)
}

ari <- function(a, b) {
  tab <- table(a, b); n <- sum(tab); c2 <- function(x) x * (x - 1) / 2
  sij <- sum(c2(tab)); sa <- sum(c2(rowSums(tab))); sb <- sum(c2(colSums(tab))); e <- sa * sb / c2(n)
  (sij - e) / (0.5 * (sa + sb) - e)
}
nmi <- function(a, b) {
  tab <- table(a, b) / length(a); pa <- rowSums(tab); pb <- colSums(tab)
  I <- sum(tab[tab > 0] * log(tab[tab > 0] / outer(pa, pb)[tab > 0]))
  Ha <- -sum(pa[pa > 0] * log(pa[pa > 0])); Hb <- -sum(pb[pb > 0] * log(pb[pb > 0]))
  I / sqrt(Ha * Hb)
}
