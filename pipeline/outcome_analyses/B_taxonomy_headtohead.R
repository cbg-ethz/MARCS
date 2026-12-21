# Paths resolved relative to MARCS_ROOT (repository root).
MARCS_ROOT <- Sys.getenv("MARCS_ROOT", unset = "")
if (!nzchar(MARCS_ROOT)) {
  wd <- normalizePath(getwd(), mustWork=TRUE)
  while (!file.exists(file.path(wd,"MARCS_REPOSITORY")) && dirname(wd)!=wd) wd <- dirname(wd)
  if (!file.exists(file.path(wd,"MARCS_REPOSITORY"))) stop("Run from code_github or set MARCS_ROOT")
  MARCS_ROOT <- wd
}
MARCS_ROOT <- normalizePath(MARCS_ROOT, mustWork=TRUE)
# B_taxonomy_headtohead.R — IWG-PM taxonomy versus MARCS, competing events
# MARCS vs IWG-PM molecular taxonomy (Bernard 2024 MOLECULAR_GROUP), IWG-PM, n = 2,239.
# Primary: optimism-corrected 3-state competing-risk Brier at 5 y (IPCW), M0 + taxonomy, MARCS vs IWG-PM.
# Usage: Rscript --vanilla B_taxonomy_headtohead.R [B=500] [cores=8]
suppressPackageStartupMessages({
  library(survival); library(Hmisc); library(parallel)
})
args <- commandArgs(TRUE)
B     <- if (length(args) >= 1) as.integer(args[1]) else 500L
CORES <- if (length(args) >= 2) as.integer(args[2]) else 8L
SEED  <- 20261108L
ROOT <- MARCS_ROOT
REV  <- file.path(MARCS_ROOT,"pipeline/outcome_outputs")
OUT  <- file.path(REV, "B_outputs"); dir.create(OUT, showWarnings = FALSE)
f_master <- file.path(MARCS_ROOT, "data/curated/MARCS_master_patient_table_7180.csv")
f_bern   <- file.path(MARCS_ROOT, "data/source/Bernard_IWG-PM_MDS.csv")
wcsv <- function(x, f) write.csv(x, file.path(OUT, f), row.names = FALSE)
TAU <- 5; TT <- c(2, 5)

# ---------------- data ----------------
m <- read.csv(f_master, check.names = FALSE, stringsAsFactors = FALSE)
w <- m[grepl("^(E|I)-H-", m$ID), ]; stopifnot(nrow(w) == 2281)
DISPLAY <- c("TP53-complex" = "TP53-complex", "RUNX1/BCOR high-blast" = "SRSF2-myelodysplasia-related",
  "spliceosome–chromatin myelodysplasia-related" = "spliceosome–chromatin myelodysplasia-related",
  "U2AF1/ASXL1 dysplastic" = "U2AF1/ASXL1 dysplastic", "NPM1-mutant AML" = "NPM1-mutant AML",
  "oligomutated MDS/AML" = "oligomutated MDS/AML", "rearrangement-defined AML" = "fusion-enriched AML",
  "low-blast myelodysplastic/CMML-like" = "TET2-dominant low-blast", "SF3B1-dominant low-blast MDS" = "SF3B1-dominant low-blast MDS")
w$marcs <- unname(DISPLAY[w$MARCS_class])
bern <- read.csv(f_bern, stringsAsFactors = FALSE)
w$iwg <- bern$MOLECULAR_GROUP[match(w$ID, bern$ID)]
w$cr_status <- ifelse(w$PFS_STATUS == 1, 1L, ifelse(w$LFS_STATUS == 1, 2L, 0L))
w$cr_time   <- ifelse(w$PFS_STATUS == 1, w$PFS_YEARS, w$LFS_YEARS)
d <- w[!is.na(w$iwg) & !is.na(w$IPSSM_score) & !is.na(w$AGE) & !is.na(w$SEX) & !is.na(w$cr_time), ]
stopifnot(nrow(d) == 2239, all(d$cr_time > 0))
pool <- function(g, min_n = 40) { tb <- table(g); g[g %in% names(tb)[tb < min_n]] <- "other (<40)"; g }
d$marcs_p <- pool(d$marcs); d$iwg_p <- pool(d$iwg)
MLEV <- c("oligomutated MDS/AML", setdiff(names(sort(table(d$marcs_p), decreasing = TRUE)), "oligomutated MDS/AML"))
ILEV <- names(sort(table(d$iwg_p), decreasing = TRUE))
d$marcs_p <- factor(d$marcs_p, levels = MLEV); d$iwg_p <- factor(d$iwg_p, levels = ILEV)
d$male <- as.integer(d$SEX == "M")
pooled_desc <- data.frame(taxonomy = c("MARCS", "IWG-PM"),
  pooled_groups = c(paste(names(which(table(d$marcs) < 40)), collapse = "; "), paste(names(which(table(d$iwg) < 40)), collapse = "; ")),
  n_pooled = c(sum(d$marcs_p == "other (<40)"), sum(d$iwg_p == "other (<40)")), levels = c(nlevels(d$marcs_p), nlevels(d$iwg_p)))

KN_S <- Hmisc::rcspline.eval(d$IPSSM_score, nk = 4, knots.only = TRUE)
KN_A <- Hmisc::rcspline.eval(d$AGE, nk = 4, knots.only = TRUE)
MODELS <- list(M0 = c("ipssm", "age", "sex"), M_MARCS = c("marcs", "ipssm", "age", "sex"), M_IWG = c("iwg", "ipssm", "age", "sex"),
               T_MARCS = c("marcs", "agelin", "sex"), T_IWG = c("iwg", "agelin", "sex"))
dummies <- function(f) { X <- sapply(levels(f)[-1], function(l) as.integer(f == l)); if (is.null(dim(X))) X <- matrix(X, ncol = 1); colnames(X) <- make.names(levels(f)[-1]); X }
design <- function(x, model) {
  parts <- list()
  for (p in MODELS[[model]]) parts[[p]] <- switch(p,
    marcs = { X <- dummies(x$marcs_p); colnames(X) <- paste0("M_", colnames(X)); X },
    iwg   = { X <- dummies(x$iwg_p);   colnames(X) <- paste0("I_", colnames(X)); X },
    ipssm = { X <- Hmisc::rcspline.eval(x$IPSSM_score, knots = KN_S, inclx = TRUE); colnames(X) <- paste0("ipssm", 1:ncol(X)); X },
    age   = { X <- Hmisc::rcspline.eval(x$AGE, knots = KN_A, inclx = TRUE); colnames(X) <- paste0("age", 1:ncol(X)); X },
    agelin = cbind(age1 = x$AGE),
    sex   = cbind(male = x$male))
  do.call(cbind, unname(parts))
}

# ---------------- core (same algorithm as analysis A) ----------------
fit_cs <- function(x, model) {
  X <- design(x, model)
  beta <- lapply(1:2, function(k) { f <- suppressWarnings(coxph(Surv(x$cr_time, x$cr_status == k) ~ X, ties = "efron")); b <- coef(f); b[is.na(b)] <- 0; b })
  if (any(!is.finite(unlist(beta)))) stop("non-finite coefficient")
  tj <- sort(unique(x$cr_time[x$cr_status > 0 & x$cr_time <= max(TT) + 1e-9]))
  ord <- order(x$cr_time); ts <- x$cr_time[ord]; idx <- findInterval(tj, ts, left.open = TRUE) + 1
  dH0 <- sapply(1:2, function(k) { r <- exp(drop(X %*% beta[[k]])); rs <- rev(cumsum(rev(r[ord])))
    tabulate(match(x$cr_time[x$cr_status == k], tj), nbins = length(tj)) / rs[idx] })
  list(beta = beta, tj = tj, dH0 = dH0, model = model)
}
predict_states <- function(fit, x, times = TT) {
  X <- design(x, fit$model)
  e1 <- exp(drop(X %*% fit$beta[[1]])); e2 <- exp(drop(X %*% fit$beta[[2]]))
  n <- nrow(x); S <- rep(1, n); C1 <- C2 <- rep(0, n); res <- array(NA_real_, c(n, 3, length(times))); it <- 1
  for (j in seq_along(fit$tj)) {
    while (it <= length(times) && fit$tj[j] > times[it]) { res[, , it] <- cbind(S, C1, C2); it <- it + 1 }
    if (it > length(times)) break
    h1 <- fit$dH0[j, 1] * e1; h2 <- fit$dH0[j, 2] * e2; tot <- pmin(h1 + h2, 1); sc <- ifelse(h1 + h2 > 0, tot / (h1 + h2), 0)
    C1 <- C1 + S * h1 * sc; C2 <- C2 + S * h2 * sc; S <- S * (1 - tot)
  }
  while (it <= length(times)) { res[, , it] <- cbind(S, C1, C2); it <- it + 1 }
  if (any(!is.finite(res))) stop("non-finite prediction")
  res
}
null_fit <- function(x) { sf <- survfit(Surv(x$cr_time, factor(x$cr_status, 0:2, c("c", "AML", "death"))) ~ 1)
  p <- summary(sf, times = TAU, extend = TRUE)$pstate; st <- sf$states
  c(S = p[match("(s0)", st)], C1 = p[match("AML", st)], C2 = p[match("death", st)]) }

# ---------------- metrics ----------------
ipcw <- function(x) {
  G <- survfit(Surv(x$cr_time, x$cr_status == 0) ~ 1)
  Gm <- function(t) { s <- summary(G, times = t, extend = TRUE)$surv; s }
  # G(T-) : survival of censoring just before T
  Gl <- stepfun(G$time, c(1, G$surv))
  wt <- ifelse(x$cr_time <= TAU & x$cr_status > 0, 1 / Gl(x$cr_time - 1e-10), ifelse(x$cr_time > TAU, 1 / Gm(TAU), 0))
  Y <- cbind(as.numeric(x$cr_time > TAU), as.numeric(x$cr_time <= TAU & x$cr_status == 1), as.numeric(x$cr_time <= TAU & x$cr_status == 2))
  list(w = wt, Y = Y)
}
wolbers_c <- function(time, status, risk, tau = Inf, cause = 1) {   # project definition (D_helpers.R:63)
  ev <- which(status == cause & time <= tau); num <- 0; den <- 0
  for (i in ev) { comp <- (time > time[i]) | (status != cause & status != 0 & time <= time[i]); comp[i] <- FALSE
    r <- risk[comp]; num <- num + sum(r < risk[i]) + 0.5 * sum(r == risk[i]); den <- den + length(r) }
  num / den }
metrics <- function(P, x, W = ipcw(x)) {   # P: n x 3 (alive w/o AML, AML, death w/o AML) at TAU
  se <- (W$Y - P)^2
  c(brier_3state = mean(W$w * rowSums(se)), brier_AML = mean(W$w * se[, 2]), brier_death = mean(W$w * se[, 3]),
    C_AML = wolbers_c(x$cr_time, x$cr_status, P[, 2], TAU, 1), C_death = wolbers_c(x$cr_time, x$cr_status, P[, 3], TAU, 2))
}
eval_all <- function(fits, x, W = ipcw(x)) {
  out <- lapply(fits, function(f) metrics(predict_states(f, x, TAU)[, , 1], x, W))
  nf <- null_fit(x); Pn <- matrix(nf, nrow(x), 3, byrow = TRUE)
  se <- (W$Y - Pn)^2
  out$null <- c(brier_3state = mean(W$w * rowSums(se)), brier_AML = mean(W$w * se[, 2]), brier_death = mean(W$w * se[, 3]), C_AML = 0.5, C_death = 0.5)
  do.call(rbind, out)
}

# ---------------- standardised probabilities (as in A) ----------------
POPS <- list("lower-risk (VL/L/ML)" = c("IPSSM_Very-Low", "IPSSM_Low", "IPSSM_Moderate-Low"),
             "higher-risk (MH/H/VH)" = c("IPSSM_Moderate-High", "IPSSM_High", "IPSSM_Very-High"),
             "VL+L (sensitivity)" = c("IPSSM_Very-Low", "IPSSM_Low"), "H+VH (sensitivity)" = c("IPSSM_High", "IPSSM_Very-High"))
standardise <- function(fit, x, var) {
  levs <- levels(x[[var]]); out <- list()
  for (g in levs) { xx <- x; xx[[var]] <- factor(g, levels = levs); P <- predict_states(fit, xx, TT)
    for (pn in names(POPS)) { inP <- x$IPSSM_risk %in% POPS[[pn]]
      for (i in seq_along(TT)) out[[length(out) + 1]] <- data.frame(population = pn, group = g, t = TT[i],
        state = c("alive without recorded AML", "recorded AML transformation", "death without recorded AML"), p = colMeans(P[inP, , i, drop = FALSE])) } }
  do.call(rbind, out)
}
support <- function(x, var) {
  out <- list()
  for (pn in names(POPS)) { inP <- x$IPSSM_risk %in% POPS[[pn]]
    for (g in levels(x[[var]])) { sc <- x$IPSSM_score[x[[var]] == g]; rng <- quantile(sc, c(.025, .975), names = FALSE)
      s <- x[inP & x[[var]] == g, ]; ov <- mean(x$IPSSM_score[inP] >= rng[1] & x$IPSSM_score[inP] <= rng[2])
      out[[length(out) + 1]] <- data.frame(population = pn, group = g, n_group_in_population = nrow(s), overlap_fraction = ov,
        at_risk_5y = sum(s$cr_time > 5), supported = nrow(s) >= 20 & ov >= 0.8, five_year_reportable = nrow(s) >= 20 & ov >= 0.8 & sum(s$cr_time > 5) >= 10) } }
  do.call(rbind, out)
}

# ---------------- Lunn-McNeil class x cause test ----------------
lunn_mcneil <- function(x, var, covs) {
  Xc <- dummies(x[[var]]); k <- ncol(Xc); colnames(Xc) <- paste0("cl", 1:k)
  Z <- design(x, covs); colnames(Z) <- paste0("z", 1:ncol(Z))
  mk <- function(cause) { ev <- as.integer(x$cr_status == ifelse(cause == 0, 1, 2)); data.frame(cr_time = x$cr_time, ev = ev, cause = cause, Xc, Xc * cause, Z, Z * cause) }
  aug <- rbind(mk(0), mk(1)); names(aug) <- c("cr_time", "ev", "cause", colnames(Xc), paste0(colnames(Xc), "_d"), colnames(Z), paste0(colnames(Z), "_d"))
  cvt <- c(colnames(Z), paste0(colnames(Z), "_d"))
  fF <- suppressWarnings(coxph(as.formula(paste("Surv(cr_time, ev) ~", paste(c(colnames(Xc), paste0(colnames(Xc), "_d"), cvt), collapse = "+"), "+ strata(cause)")), aug, ties = "efron"))
  fR <- suppressWarnings(coxph(as.formula(paste("Surv(cr_time, ev) ~", paste(c(colnames(Xc), cvt), collapse = "+"), "+ strata(cause)")), aug, ties = "efron"))
  chi <- 2 * (fF$loglik[2] - fR$loglik[2])
  data.frame(groups = k + 1, interaction_chisq = chi, df = k, chisq_per_df = chi / k, p = pchisq(chi, k, lower.tail = FALSE))
}
MODELS$cov_full <- c("ipssm", "age", "sex"); MODELS$cov_agesex <- c("agelin", "sex")

# ---------------- calibration (apparent) ----------------
calib <- function(P, x, model, cause) {
  q <- cut(P[, cause + 1], unique(quantile(P[, cause + 1], seq(0, 1, .1))), include.lowest = TRUE, labels = FALSE)
  do.call(rbind, lapply(sort(unique(q)), function(g) { s <- x[q == g, ]
    sf <- survfit(Surv(s$cr_time, factor(s$cr_status, 0:2, c("c", "AML", "death"))) ~ 1)
    ss <- summary(sf, times = TAU, extend = TRUE); nm <- c("AML", "death")[cause]; j <- match(nm, sf$states)
    data.frame(model = model, cause = c("recorded AML", "death without recorded AML")[cause], decile = g, n = nrow(s),
      predicted = mean(P[q == g, cause + 1]), observed = if (is.na(j)) 0 else ss$pstate[, j],
      obs_lo = if (is.na(j)) NA else ss$lower[, j], obs_hi = if (is.na(j)) NA else ss$upper[, j]) }))
}

# ---------------- run ----------------
t0 <- Sys.time()
MN <- c("M0", "M_MARCS", "M_IWG", "T_MARCS", "T_IWG")
fits <- setNames(lapply(MN, function(mn) fit_cs(d, mn)), MN)
W0 <- ipcw(d)
app <- eval_all(fits, d, W0)
std_M <- standardise(fits$M_MARCS, d, "marcs_p"); std_I <- standardise(fits$M_IWG, d, "iwg_p")
cal <- do.call(rbind, lapply(c("M_MARCS", "M_IWG", "M0"), function(mn) { P <- predict_states(fits[[mn]], d, TAU)[, , 1]; rbind(calib(P, d, mn, 1), calib(P, d, mn, 2)) }))
lm_tests <- rbind(cbind(taxonomy = "MARCS", adjustment = "IPSS-M rcs + age rcs + sex (x cause)", lunn_mcneil(d, "marcs_p", "cov_full")),
                  cbind(taxonomy = "IWG-PM", adjustment = "IPSS-M rcs + age rcs + sex (x cause)", lunn_mcneil(d, "iwg_p", "cov_full")),
                  cbind(taxonomy = "MARCS", adjustment = "age + sex (x cause)", lunn_mcneil(d, "marcs_p", "cov_agesex")),
                  cbind(taxonomy = "IWG-PM", adjustment = "age + sex (x cause)", lunn_mcneil(d, "iwg_p", "cov_agesex")))

one <- function(b) {
  set.seed(SEED + b); i <- sample.int(nrow(d), replace = TRUE); xb <- d[i, ]
  tryCatch({
    fb <- setNames(lapply(MN, function(mn) fit_cs(xb, mn)), MN)
    mb <- eval_all(fb, xb); mo <- eval_all(fb, d, W0)
    sM <- standardise(fb$M_MARCS, xb, "marcs_p"); sI <- standardise(fb$M_IWG, xb, "iwg_p")
    list(b = b, boot = mb, orig = mo, sM = sM$p, sI = sI$p)
  }, error = function(e) list(b = b, error = conditionMessage(e)))
}
res <- mclapply(seq_len(B), one, mc.cores = CORES, mc.preschedule = FALSE)
ok <- vapply(res, function(r) is.null(r$error), TRUE)
fails <- vapply(res[!ok], function(r) sprintf("b%d: %s", r$b, r$error), "")
R <- res[ok]; nb <- length(R)

# optimism-corrected metrics
mets <- colnames(app); rows <- rownames(app); out <- list()
for (mn in rows) for (me in mets) {
  bo <- vapply(R, function(r) r$boot[mn, me], 0); or <- vapply(R, function(r) r$orig[mn, me], 0); opt <- mean(bo - or)
  out[[length(out) + 1]] <- data.frame(model = mn, metric = me, apparent = app[mn, me], optimism = opt, corrected = app[mn, me] - opt)
}
O <- do.call(rbind, out)
bn <- O[O$model == "null", c("metric", "apparent")]; names(bn)[2] <- "null_apparent"
O <- merge(O, bn, by = "metric"); O$IPA_corrected <- ifelse(grepl("^brier", O$metric), 1 - O$corrected / O$null_apparent, NA)
# differences
dif <- function(a, b2) do.call(rbind, lapply(mets, function(me) {
  db <- vapply(R, function(r) r$boot[a, me] - r$boot[b2, me], 0); dor <- vapply(R, function(r) r$orig[a, me] - r$orig[b2, me], 0); opt <- mean(db - dor)
  dapp <- app[a, me] - app[b2, me]
  data.frame(contrast = paste(a, "-", b2), metric = me, apparent = dapp, optimism = opt, corrected = dapp - opt,
             lo = quantile(db, .025, names = FALSE) - opt, hi = quantile(db, .975, names = FALSE) - opt, B_ok = nb) }))
D <- rbind(dif("M_MARCS", "M_IWG"), dif("T_MARCS", "T_IWG"), dif("M_MARCS", "M0"), dif("M_IWG", "M0"))

# standardised probability intervals
ci <- function(std, key) { mat <- do.call(cbind, lapply(R, function(r) r[[key]]))
  std$lo <- apply(mat, 1, quantile, .025, names = FALSE); std$hi <- apply(mat, 1, quantile, .975, names = FALSE); std }
std_M <- merge(ci(std_M, "sM"), support(d, "marcs_p"), by = c("population", "group")); std_M$taxonomy <- "MARCS"
std_I <- merge(ci(std_I, "sI"), support(d, "iwg_p"), by = c("population", "group")); std_I$taxonomy <- "IWG-PM"
STD <- rbind(std_M, std_I); STD$suppressed <- !STD$supported | (STD$t == 5 & !STD$five_year_reportable)

wcsv(O, "B_metrics_optimism_corrected.csv"); wcsv(D, "B_metric_differences.csv"); wcsv(lm_tests, "B_class_by_cause_tests.csv")
wcsv(STD, "B_standardised_probabilities_both_taxonomies.csv"); wcsv(cal, "B_calibration_deciles.csv"); wcsv(pooled_desc, "B_pooling.csv")
wcsv(data.frame(B = B, n_ok = nb, failure_rate = 1 - nb / B, fallback_required = (1 - nb / B) > 0.05, failures = paste(head(fails, 20), collapse = "; ")), "B_bootstrap_failures.csv")
wcsv(as.data.frame.matrix(table(MARCS = d$marcs_p, IWG = d$iwg_p)), "B_crosstab.csv")
meta <- data.frame(item = c("n", "AML_events", "death_noAML_events", "B", "n_ok", "seed", "cores", "runtime_min", "R", "survival"),
  value = c(nrow(d), sum(d$cr_status == 1), sum(d$cr_status == 2), B, nb, SEED, CORES, round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1),
            R.version.string, as.character(packageVersion("survival"))))
wcsv(meta, "B_run_metadata.csv")
sha <- function(f) sub(" .*", "", system(paste("sha256sum", shQuote(f)), intern = TRUE))
mf <- file.path(REV, "MANIFEST.csv")
write.table(data.frame(output = "B_outputs/*.csv", script = "scripts/B_taxonomy_headtohead.R", inputs = paste(basename(c(f_master, f_bern)), collapse = ";"),
  run_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"), n = nrow(d), events = sprintf("AML %d; death w/o AML %d", sum(d$cr_status == 1), sum(d$cr_status == 2)),
  input_sha256 = paste(substr(c(sha(f_master), sha(f_bern)), 1, 16), collapse = ";")), mf, append = TRUE, sep = ",", col.names = FALSE, row.names = FALSE, qmethod = "double")
print(meta); print(O[O$metric == "brier_3state", ], digits = 4); print(D[D$contrast == "M_MARCS - M_IWG", ], digits = 4); print(lm_tests, digits = 4)
