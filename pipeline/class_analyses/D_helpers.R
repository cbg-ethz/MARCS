#!/usr/bin/env Rscript
# D_helpers.R — shared helpers for the D scripts. Source AFTER C0v3_setup_labels.R.
suppressPackageStartupMessages({ library(cmprsk); library(survival); library(Hmisc, warn.conflicts = FALSE, quietly = TRUE) })
REF_CLASS <- "oligomutated MDS/AML"

# restricted cubic spline basis, 4 knots at Harrell's default quantiles (.05, .35, .65, .95); returns n x 3 matrix
rcs4 <- function(x, prefix) { B <- Hmisc::rcspline.eval(x, nk = 4, inclx = TRUE); colnames(B) <- paste0(prefix, "_s", seq_len(ncol(B))); B }
add_splines <- function(d) { d <- cbind(d, rcs4(d$IPSSM_score, "ipssm"), rcs4(d$AGE, "age")); d }
IPSSM_S <- paste0("ipssm_s", 1:3); AGE_S <- paste0("age_s", 1:3)

keep_classes <- function(d, min_n, ref = REF_CLASS) {
  k <- names(which(table(d$class) >= min_n)); d <- d[d$class %in% k, ]; d$class <- droplevels(d$class)
  if (ref %in% levels(d$class)) d$class <- relevel(d$class, ref = ref); d }

lrt_p <- function(ll1, ll0, df) { ch <- 2 * (ll1 - ll0); c(chisq = ch, df = df, p = pchisq(ch, df, lower.tail = FALSE)) }

# ---- Lunn-McNeil augmented-data cause-specific Cox ------------------------------------------------
# d: one row per patient with cr_time, cr_status (1 = AML, 2 = death without AML), class, and covariates.
# cause-varying covariates `cov_by_cause` (e.g. "AGE", IPSS-M spline columns) enter as cov x cause.
lunn_mcneil <- function(d, cov_by_cause = "AGE", label = "") {
  # explicit dummy coding (avoids R's full-rank expansion of factor:numeric interactions)
  lv <- levels(d$class); nonref <- lv[-1]
  Xc <- sapply(nonref, function(l) as.integer(d$class == l)); if (is.null(dim(Xc))) Xc <- matrix(Xc, ncol = 1)
  colnames(Xc) <- paste0("cl", seq_along(nonref)); Z <- as.matrix(d[, cov_by_cause, drop = FALSE]); colnames(Z) <- paste0("z", seq_len(ncol(Z)))
  mk <- function(cause) { ev <- as.integer(d$cr_status == ifelse(cause == 0, 1, 2))
    data.frame(cr_time = d$cr_time, ev = ev, cause = cause, Xc, Xc * cause, Z, Z * cause, check.names = FALSE) }
  aug <- rbind(mk(0), mk(1)); k <- length(nonref)
  names(aug) <- c("cr_time", "ev", "cause", colnames(Xc), paste0(colnames(Xc), "_d"), colnames(Z), paste0(colnames(Z), "_d"))
  cvt <- c(colnames(Z), paste0(colnames(Z), "_d"))
  fF <- as.formula(paste("Surv(cr_time, ev) ~", paste(c(colnames(Xc), paste0(colnames(Xc), "_d"), cvt), collapse = " + "), "+ strata(cause)"))
  fR <- as.formula(paste("Surv(cr_time, ev) ~", paste(c(colnames(Xc), cvt), collapse = " + "), "+ strata(cause)"))
  fN <- as.formula(paste("Surv(cr_time, ev) ~", paste(cvt, collapse = " + "), "+ strata(cause)"))
  F1 <- coxph(fF, aug, ties = "efron"); F0 <- coxph(fR, aug, ties = "efron"); FN <- coxph(fN, aug, ties = "efron")
  inter <- lrt_p(F1$loglik[2], F0$loglik[2], k); anycls <- lrt_p(F1$loglik[2], FN$loglik[2], 2 * k)
  b <- coef(F1); V <- vcov(F1)
  hr <- do.call(rbind, lapply(seq_along(nonref), function(j) {
    i1 <- paste0("cl", j); i2 <- paste0("cl", j, "_d")
    e1 <- b[i1]; s1 <- sqrt(V[i1, i1]); e2 <- b[i1] + b[i2]; s2 <- sqrt(V[i1, i1] + V[i2, i2] + 2 * V[i1, i2])
    rbind(data.frame(label = label, class = nonref[j], n_class = sum(d$class == nonref[j]), events = sum(d$class == nonref[j] & d$cr_status == 1), cause = "AML transformation", csHR = exp(e1), lo = exp(e1 - 1.96 * s1), hi = exp(e1 + 1.96 * s1), p = 2 * pnorm(-abs(e1 / s1))),
          data.frame(label = label, class = nonref[j], n_class = sum(d$class == nonref[j]), events = sum(d$class == nonref[j] & d$cr_status == 2), cause = "death without AML", csHR = exp(e2), lo = exp(e2 - 1.96 * s2), hi = exp(e2 + 1.96 * s2), p = 2 * pnorm(-abs(e2 / s2)))) }))
  rownames(hr) <- NULL
  test <- data.frame(label = label, n = nrow(d), AML = sum(d$cr_status == 1), death_noAML = sum(d$cr_status == 2), k_classes = nlevels(d$class), ref = lv[1],
                     interaction_chisq = inter[["chisq"]], interaction_df = inter[["df"]], interaction_p = inter[["p"]],
                     class_any_chisq = anycls[["chisq"]], class_any_df = anycls[["df"]], class_any_p = anycls[["p"]], covariates_by_cause = paste(cov_by_cause, collapse = " + "))
  list(test = test, hr = hr, fit = F1)
}

# ---- Fine-Gray via crr with a model matrix ---------------------------------------------------------
mmx <- function(d, terms) { if (!length(terms)) return(NULL); X <- model.matrix(as.formula(paste("~", paste(terms, collapse = " + "))), d); X[, -1, drop = FALSE] }
fg <- function(d, terms, failcode = 1, status = "cr_status", time = "cr_time") {
  X <- mmx(d, terms); crr(d[[time]], d[[status]], cov1 = X, failcode = failcode, cencode = 0) }
fg_hr <- function(fit, label = "", pattern = "^class") { s <- summary(fit); ci <- s$conf.int; i <- grep(pattern, rownames(ci))
  data.frame(label = label, term = sub(pattern, "", rownames(ci)[i]), HR = ci[i, 1], lo = ci[i, 3], hi = ci[i, 4], p = s$coef[i, 5], row.names = NULL) }
cs_hr <- function(fit, label = "", pattern = "^class") { s <- summary(fit); ci <- s$conf.int; i <- grep(pattern, rownames(ci))
  data.frame(label = label, term = sub(pattern, "", rownames(ci)[i]), HR = ci[i, 1], lo = ci[i, 3], hi = ci[i, 4], p = s$coefficients[i, 5], row.names = NULL) }
fg_wald <- function(fit, pattern = "^class") { b <- fit$coef; V <- fit$var; i <- grep(pattern, names(b))
  w <- drop(t(b[i]) %*% solve(V[i, i, drop = FALSE]) %*% b[i]); c(chisq = w, df = length(i), p = pchisq(w, length(i), lower.tail = FALSE)) }

# ---- competing-risk discrimination -----------------------------------------------------------------
# Wolbers' concordance (Wolbers et al., Epidemiology 2009) for cause 1, truncated at tau, without censoring weights:
# pair (i, j) comparable if i has a cause-1 event at T_i <= tau and (T_j > T_i or j had a competing event at T_j <= T_i);
# concordant if risk_i > risk_j; ties in risk count 1/2.
wolbers_c <- function(time, status, risk, tau = Inf, cause = 1) {
  ev <- which(status == cause & time <= tau); num <- 0; den <- 0
  for (i in ev) { comp <- (time > time[i]) | (status != cause & status != 0 & time <= time[i]); comp[i] <- FALSE
    r <- risk[comp]; num <- num + sum(r < risk[i]) + 0.5 * sum(r == risk[i]); den <- den + length(r) }
  num / den }
td_auc <- function(time, status, risk, times = c(2, 5)) {
  a <- suppressWarnings(timeROC::timeROC(T = time, delta = status, marker = risk, cause = 1, weighting = "marginal", times = times, iid = FALSE))
  c(AUC1_2y = unname(a$AUC_1[1]), AUC1_5y = unname(a$AUC_1[2]), AUC2_2y = unname(a$AUC_2[1]), AUC2_5y = unname(a$AUC_2[2])) }
cr_metrics <- function(time, status, lp) c(wolbers_C5 = wolbers_c(time, status, lp, tau = 5), wolbers_Call = wolbers_c(time, status, lp), td_auc(time, status, lp))

# ---- Gray test with optional permutation ----------------------------------------------------------
gray1 <- function(time, status, g, cause = 1) { ci <- cuminc(time, status, group = g, cencode = 0); r <- ci$Tests[as.character(cause), ]; c(stat = unname(r["stat"]), df = unname(r["df"]), p = unname(r["pv"])) }

# ---- Rubin / D2 pooling ---------------------------------------------------------------------------
rubin <- function(est, var) { m <- length(est); q <- mean(est); W <- mean(var); B <- var(est); Tv <- W + (1 + 1 / m) * B
  nu <- if (B > 0) (m - 1) * (1 + W / ((1 + 1 / m) * B))^2 else Inf
  c(est = q, se = sqrt(Tv), lo = q - qt(0.975, nu) * sqrt(Tv), hi = q + qt(0.975, nu) * sqrt(Tv), p = 2 * pt(-abs(q / sqrt(Tv)), nu), fmi = (1 + 1 / m) * B / Tv) }
# D2 (Li, Meng, Raghunathan & Rubin 1991) pooling of m chi-square statistics with k df
d2_pool <- function(chisq, k) { m <- length(chisq); dbar <- mean(chisq); r2 <- (1 + 1 / m) * var(sqrt(chisq))
  D2 <- (dbar / k - (m + 1) / (m - 1) * r2) / (1 + r2); df2 <- k^(-3 / m) * (m - 1) * (1 + 1 / r2)^2
  c(D2 = D2, df1 = k, df2 = df2, p = pf(max(D2, 0), k, df2, lower.tail = FALSE), mean_chisq = dbar) }

fmtci <- function(h, l, u, d = 2) sprintf(paste0("%.", d, "f (%.", d, "f-%.", d, "f)"), h, l, u)

# ---- HSCT handling (IWG-PM; IPSSM_df_clinical transplant / time_to_transplant_days) -------------------
# source LFS/PFS follow-up is NOT censored at HSCT (see D5). hsct_mode:
#   "compete": HSCT before AML/death/censoring is a third competing event (status 3) at the HSCT time
#   "censor" : follow-up censored at HSCT (status 0 at the HSCT time)
# transplanted patients without a transplant date (n = 6) are excluded from both (cannot be placed in time).
hsct_recode <- function(d, mode = c("compete", "censor")) {
  mode <- match.arg(mode); tx <- d$iwg_transplant %in% 1
  d <- d[!(tx & is.na(d$hsct_years)), ]; tx <- d$iwg_transplant %in% 1
  first <- tx & d$hsct_years < d$cr_time
  d$cr_time[first] <- d$hsct_years[first]; d$cr_status[first] <- if (mode == "compete") 3L else 0L
  d$hsct_first <- first; d }
# Aalen-Johansen CIF of cause 1 at time t (est, lower, upper) — robust to missing competing events
aj_at <- function(time, status, t = 5, cause = 1) {
  st <- factor(status, levels = sort(unique(c(0, status))), labels = c("cens", paste0("c", setdiff(sort(unique(c(0, status))), 0))))
  sf <- survfit(Surv(time, st) ~ 1); s <- summary(sf, times = t, extend = TRUE); j <- which(s$states == paste0("c", cause))
  if (!length(j)) return(c(est = 0, lo = NA, hi = NA)); c(est = unname(s$pstate[1, j]), lo = unname(s$lower[1, j]), hi = unname(s$upper[1, j])) }

# ---- assignment under the PUBLISHED model (no refit) -------------------------------------------------
# Same computation as clustNet:::get_classification / scripts/get_classification.R: each new patient is scored against
# the 9 published DAGs (BiDAG::scoreagainstDAG with the published posterior as weights, bdecat, chi 0.5, edgepf 8,
# 2 background nodes), and converted to posterior class probabilities with the published mixing weights tau.
assign_published <- function(Xnew, fit = fit9, return_probs = FALSE) {
  Xtr <- fit$data; probs <- fit$probs; centers <- fit$DAGs; n_bg <- 2; n <- ncol(Xtr) - n_bg; bdepar <- list(chi = 0.5, edgepf = 8)
  stopifnot(identical(colnames(Xnew), colnames(Xtr)))
  cv <- apply(Xtr, 2, function(x) length(unique(x))); tau <- colSums(probs) + bdepar$chi; tau <- tau / sum(tau)
  sc <- sapply(seq_along(centers), function(k) { sp <- BiDAG::scoreparameters("bdecat", as.data.frame(Xtr), weightvector = probs[, k], bdepar = bdepar, bgnodes = (n + 1):(n + n_bg)); sp$n <- n
    BiDAG::scoreagainstDAG(sp, centers[[k]], bdecatCvec = cv, datatoscore = as.data.frame(Xnew)) })
  if (is.null(dim(sc))) sc <- matrix(sc, nrow = 1)
  pr <- clustNet:::relativeprobswithtau(clustNet:::allrelativeprobs(sc), tau)
  if (return_probs) return(pr); max.col(pr, ties.method = "first") }
