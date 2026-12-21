# Paths resolved relative to MARCS_ROOT (repository root).
MARCS_ROOT <- Sys.getenv("MARCS_ROOT", unset = "")
if (!nzchar(MARCS_ROOT)) {
  wd <- normalizePath(getwd(), mustWork=TRUE)
  while (!file.exists(file.path(wd,"MARCS_REPOSITORY")) && dirname(wd)!=wd) wd <- dirname(wd)
  if (!file.exists(file.path(wd,"MARCS_REPOSITORY"))) stop("Run from code_github or set MARCS_ROOT")
  MARCS_ROOT <- wd
}
MARCS_ROOT <- normalizePath(MARCS_ROOT, mustWork=TRUE)
# A_standardized_probabilities.R — standardised first-event probabilities
# Standardised absolute probabilities at 2 and 5 years of (i) alive without recorded AML transformation,
# (ii) recorded AML transformation, (iii) death without recorded AML transformation, by MARCS class, IWG-PM.
# Cause-specific Cox (class + rcs4(IPSS-M score) + rcs4(age) + sex) -> model-based Aalen-Johansen g-computation.
# Bootstrap 500 (whole pipeline, partition frozen). Raw Aalen-Johansen alongside. HSCT sensitivities.
# Usage: Rscript --vanilla A_standardized_probabilities.R [B=500] [spec=spline|linear]
suppressPackageStartupMessages({
  library(survival); library(Hmisc)
})
args <- commandArgs(TRUE)
B    <- if (length(args) >= 1) as.integer(args[1]) else 500L
SPEC <- if (length(args) >= 2) args[2] else "spline"
SEED <- 20261108L
ROOT <- MARCS_ROOT
REV  <- file.path(MARCS_ROOT,"pipeline/outcome_outputs")
OUT  <- file.path(REV, "A_outputs"); dir.create(OUT, showWarnings = FALSE)
f_master <- file.path(MARCS_ROOT, "data/curated/MARCS_master_patient_table_7180.csv")
f_bern   <- file.path(MARCS_ROOT, "data/source/Bernard_IWG-PM_MDS.csv")
TAG  <- if (SPEC == "spline") "" else paste0("_", SPEC)
wcsv <- function(x, f) write.csv(x, file.path(OUT, paste0(sub("\\.csv$", "", f), TAG, ".csv")), row.names = FALSE)
TT <- c(2, 5)

# ---------------- data ----------------
m <- read.csv(f_master, check.names = FALSE, stringsAsFactors = FALSE)
w <- m[grepl("^(E|I)-H-", m$ID), ]
stopifnot(nrow(w) == 2281, sum(w$PFS_STATUS == 1) == 360)
DISPLAY <- c("TP53-complex" = "TP53-complex", "RUNX1/BCOR high-blast" = "SRSF2-myelodysplasia-related",
  "spliceosome–chromatin myelodysplasia-related" = "spliceosome–chromatin myelodysplasia-related",
  "U2AF1/ASXL1 dysplastic" = "U2AF1/ASXL1 dysplastic", "NPM1-mutant AML" = "NPM1-mutant AML",
  "oligomutated MDS/AML" = "oligomutated MDS/AML", "rearrangement-defined AML" = "fusion-enriched AML",
  "low-blast myelodysplastic/CMML-like" = "TET2-dominant low-blast", "SF3B1-dominant low-blast MDS" = "SF3B1-dominant low-blast MDS")
w$cls <- unname(DISPLAY[w$MARCS_class]); stopifnot(!anyNA(w$cls))
w$cr_status <- ifelse(w$PFS_STATUS == 1, 1L, ifelse(w$LFS_STATUS == 1, 2L, 0L))
w$cr_time   <- ifelse(w$PFS_STATUS == 1, w$PFS_YEARS, w$LFS_YEARS)
stopifnot(sum(w$cr_status == 1) == 360, sum(w$cr_status == 2) == 813)
# HSCT (project convention, C0v3_setup_labels.R:112): IPSSM_df_clinical transplant / time_to_transplant_days / 365.25
w$tx <- w$transplant_ipssm_input %in% 1
w$hsct_years <- ifelse(w$tx, w$time_to_transplant_days_ipssm_input / 365.25, NA_real_)
bern <- read.csv(f_bern, stringsAsFactors = FALSE)
bx <- bern[match(w$ID, bern$ID), ]
hsct_xcheck <- data.frame(check = c("IWG-PM in Bernard file", "transplant flag agrees", "transplant date agrees (transplanted)"),
  n = c(sum(!is.na(bx$ID)), sum((bx$transplant %in% 1) == w$tx, na.rm = TRUE),
        sum(abs(bx$time_to_transplant_days - w$time_to_transplant_days_ipssm_input) < 1e-9 & w$tx, na.rm = TRUE)),
  of = c(nrow(w), nrow(w), sum(w$tx)))

ORDER <- c("TP53-complex", "SRSF2-myelodysplasia-related", "U2AF1/ASXL1 dysplastic", "oligomutated MDS/AML",
           "TET2-dominant low-blast", "SF3B1-dominant low-blast MDS")
REF <- "oligomutated MDS/AML"
cls_n <- table(w$cls)
stopifnot(setequal(names(cls_n)[cls_n >= 40], ORDER))
excl <- data.frame(step = c("IWG-PM (ID prefix E-H-/I-H-)", "class with < 40 IWG-PM patients", "missing IPSS-M score",
                            "missing age/sex/event time"), n_removed = NA_integer_, n_remaining = NA_integer_)
d <- w; excl$n_remaining[1] <- nrow(d); excl$n_removed[1] <- 0
k <- d$cls %in% ORDER; excl$n_removed[2] <- sum(!k); d <- d[k, ]; excl$n_remaining[2] <- nrow(d)
k <- !is.na(d$IPSSM_score); excl$n_removed[3] <- sum(!k); d <- d[k, ]; excl$n_remaining[3] <- nrow(d)
k <- !is.na(d$AGE) & !is.na(d$SEX) & !is.na(d$cr_time) & d$cr_time >= 0; excl$n_removed[4] <- sum(!k); d <- d[k, ]; excl$n_remaining[4] <- nrow(d)
d$cls <- factor(d$cls, levels = c(REF, setdiff(ORDER, REF)))
d$male <- as.integer(d$SEX == "M")
# event at time 0: shift to half a day so the first-event process is well defined (count reported)
n_t0 <- sum(d$cr_time == 0); d$cr_time[d$cr_time == 0] <- 0.5 / 365.25

POPS <- list(
  "lower-risk (VL/L/ML)"  = c("IPSSM_Very-Low", "IPSSM_Low", "IPSSM_Moderate-Low"),
  "higher-risk (MH/H/VH)" = c("IPSSM_Moderate-High", "IPSSM_High", "IPSSM_Very-High"),
  "VL+L (sensitivity)"    = c("IPSSM_Very-Low", "IPSSM_Low"),
  "H+VH (sensitivity)"    = c("IPSSM_High", "IPSSM_Very-High"))
stopifnot(!anyNA(d$IPSSM_risk))

# fixed spline knots (Harrell 4-knot quantiles 5/35/65/95, eligible sample)
KN_S <- Hmisc::rcspline.eval(d$IPSSM_score, nk = 4, knots.only = TRUE)
KN_A <- Hmisc::rcspline.eval(d$AGE,         nk = 4, knots.only = TRUE)
design <- function(x) {
  cl <- model.matrix(~ cls, data = x)[, -1, drop = FALSE]
  if (SPEC == "spline") {
    s <- Hmisc::rcspline.eval(x$IPSSM_score, knots = KN_S, inclx = TRUE); colnames(s) <- paste0("ipssm", 1:ncol(s))
    a <- Hmisc::rcspline.eval(x$AGE,         knots = KN_A, inclx = TRUE); colnames(a) <- paste0("age", 1:ncol(a))
  } else { s <- cbind(ipssm1 = x$IPSSM_score); a <- cbind(age1 = x$AGE) }
  cbind(cl, s, a, male = x$male)
}

# ---------------- core: fit two CS-Cox, Breslow baselines, model-based AJ for each class over all rows ----------------
fit_cs <- function(x) {
  X <- design(x)
  f <- lapply(1:2, function(k) {
    ft <- tryCatch(withCallingHandlers(coxph(Surv(x$cr_time, x$cr_status == k) ~ X, ties = "efron"),
                   warning = function(wn) stop("coxph warning: ", conditionMessage(wn))), error = function(e) e)
    ft })
  if (any(vapply(f, inherits, TRUE, "error"))) return(list(ok = FALSE, msg = paste(vapply(f, function(z) if (inherits(z, "error")) conditionMessage(z) else "", ""), collapse = " | ")))
  beta <- lapply(f, function(z) { b <- coef(z); names(b) <- sub("^X", "", names(b)); b })
  if (any(!is.finite(unlist(beta)))) return(list(ok = FALSE, msg = "non-finite coefficient"))
  # Breslow baseline hazard increments at the distinct event times (any cause), with covariates uncentred
  tj <- sort(unique(x$cr_time[x$cr_status > 0 & x$cr_time <= max(TT) + 1e-9]))
  ord <- order(x$cr_time)
  dH0 <- sapply(1:2, function(k) {
    r <- exp(drop(X %*% beta[[k]]))
    # risk-set sums: sum of r over cr_time >= t
    rs <- rev(cumsum(rev(r[ord]))); tsorted <- x$cr_time[ord]
    idx <- findInterval(tj, tsorted, left.open = TRUE) + 1  # first position with time >= tj
    S0 <- rs[idx]
    dk <- tabulate(match(x$cr_time[x$cr_status == k], tj), nbins = length(tj))
    dk / S0 })
  list(ok = TRUE, beta = beta, tj = tj, dH0 = dH0, colnames = colnames(X))
}
# individual model-based AJ: S(t) = prod(1 - dH1 - dH2); CIF_k(t) = sum S(s-) dH_k(s)
predict_cls <- function(fit, x, cl) {
  x$cls <- factor(cl, levels = levels(d$cls))
  X <- design(x)
  e1 <- exp(drop(X %*% fit$beta[[1]])); e2 <- exp(drop(X %*% fit$beta[[2]]))
  n <- nrow(x); S <- rep(1, n); C1 <- C2 <- rep(0, n)
  res <- array(NA_real_, c(n, 3, length(TT)))
  it <- 1
  for (j in seq_along(fit$tj)) {
    while (it <= length(TT) && fit$tj[j] > TT[it]) { res[, , it] <- cbind(S, C1, C2); it <- it + 1 }
    if (it > length(TT)) break
    h1 <- fit$dH0[j, 1] * e1; h2 <- fit$dH0[j, 2] * e2
    tot <- pmin(h1 + h2, 1); sc <- ifelse(h1 + h2 > 0, tot / (h1 + h2), 0)
    C1 <- C1 + S * h1 * sc; C2 <- C2 + S * h2 * sc; S <- S * (1 - tot)
  }
  while (it <= length(TT)) { res[, , it] <- cbind(S, C1, C2); it <- it + 1 }
  res
}
standardise <- function(fit, x) {
  out <- list()
  for (cl in ORDER) {
    P <- predict_cls(fit, x, cl)
    for (pn in names(POPS)) {
      inP <- x$IPSSM_risk %in% POPS[[pn]]
      for (i in seq_along(TT)) {
        mu <- colMeans(P[inP, , i, drop = FALSE])
        out[[length(out) + 1]] <- data.frame(population = pn, class = cl, t = TT[i],
          state = c("alive without recorded AML", "recorded AML transformation", "death without recorded AML"), p = mu)
      }
    }
  }
  do.call(rbind, out)
}
contrasts <- function(s) {
  r <- s[s$class == REF, c("population", "t", "state", "p")]; names(r)[4] <- "p_ref"
  z <- merge(s, r, by = c("population", "t", "state")); z$RD <- z$p - z$p_ref; z$RR <- z$p / z$p_ref; z
}
bad_resample <- function(x) any(table(factor(x$cls[x$cr_status == 1], levels = levels(d$cls))) == 0) ||
                            any(table(factor(x$cls[x$cr_status == 2], levels = levels(d$cls))) == 0)

run_all <- function(dd, label) {
  fit <- fit_cs(dd); if (!fit$ok) stop("point fit failed: ", fit$msg)
  est <- contrasts(standardise(fit, dd))
  set.seed(SEED); fails <- character(0); boots <- vector("list", B)
  for (b in seq_len(B)) {
    xb <- dd[sample.int(nrow(dd), replace = TRUE), ]
    if (bad_resample(xb)) { fails <- c(fails, sprintf("b%d: zero events of a cause in a class", b)); next }
    fb <- fit_cs(xb); if (!fb$ok) { fails <- c(fails, sprintf("b%d: %s", b, fb$msg)); next }
    sb <- contrasts(standardise(fb, xb)); sb$b <- b; boots[[b]] <- sb
  }
  bt <- do.call(rbind, boots[!vapply(boots, is.null, TRUE)])
  key <- c("population", "class", "t", "state")
  q <- function(v, p) quantile(v, p, na.rm = TRUE, names = FALSE)
  ag <- do.call(rbind, lapply(split(bt, interaction(bt[, key], drop = TRUE)), function(g)
    data.frame(g[1, key], p_lo = q(g$p, .025), p_hi = q(g$p, .975), RD_lo = q(g$RD, .025), RD_hi = q(g$RD, .975),
               RR_lo = q(g$RR[is.finite(g$RR)], .025), RR_hi = q(g$RR[is.finite(g$RR)], .975), n_boot = nrow(g))))
  res <- merge(est, ag, by = key, all.x = TRUE)
  res$analysis <- label
  list(res = res, fit = fit, fails = fails, n_ok = B - length(fails))
}

# ---------------- raw Aalen-Johansen by class within population ----------------
raw_aj <- function(x, pops = POPS, label = "primary (HSCT ignored)") {
  out <- list()
  for (pn in names(pops)) for (cl in ORDER) {
    s <- x[x$IPSSM_risk %in% pops[[pn]] & x$cls == cl, ]
    if (nrow(s) == 0) next
    lv <- sort(unique(c(0L, s$cr_status)))
    ev <- factor(s$cr_status, levels = lv, labels = c("cens", c("AML", "death", "HSCT")[lv[lv > 0]]))
    sf <- survfit(Surv(s$cr_time, ev) ~ 1)
    for (tt in TT) {
      ss <- summary(sf, times = tt, extend = TRUE)
      st <- sf$states; pr <- ss$pstate; lo <- ss$lower; hi <- ss$upper
      # a cause with no events in the cell has probability 0 (CI undefined)
      get <- function(nm, M) if (nm %in% st) M[, match(nm, st)] else if (identical(M, pr) && nm != "HSCT") 0 else NA_real_
      out[[length(out) + 1]] <- data.frame(analysis = label, population = pn, class = cl, t = tt, n = nrow(s),
        n_AML_total = sum(s$cr_status == 1), n_death_noAML_total = sum(s$cr_status == 2), n_HSCT_first_total = sum(s$cr_status == 3),
        n_AML_by_t = sum(s$cr_status == 1 & s$cr_time <= tt), n_death_by_t = sum(s$cr_status == 2 & s$cr_time <= tt),
        n_at_risk_t = sum(s$cr_time > tt),
        AML = get("AML", pr), AML_lo = get("AML", lo), AML_hi = get("AML", hi),
        death = get("death", pr), death_lo = get("death", lo), death_hi = get("death", hi),
        HSCT = get("HSCT", pr), alive_noAML = 1 - sum(c(get("AML", pr), get("death", pr), get("HSCT", pr)), na.rm = TRUE))
    }
  }
  do.call(rbind, out)
}

# ---------------- support diagnostics (support rules) ----------------
support <- function(x) {
  out <- list()
  for (pn in names(POPS)) {
    inP <- x$IPSSM_risk %in% POPS[[pn]]
    for (cl in ORDER) {
      sc <- x$IPSSM_score[x$cls == cl]; rng <- quantile(sc, c(.025, .975), names = FALSE)
      s <- x[inP & x$cls == cl, ]
      ov <- mean(x$IPSSM_score[inP] >= rng[1] & x$IPSSM_score[inP] <= rng[2])
      ar5 <- sum(s$cr_time > 5)
      out[[length(out) + 1]] <- data.frame(population = pn, class = cl, n_population = sum(inP), n_class_in_population = nrow(s),
        age_median = median(s$AGE), age_q1 = quantile(s$AGE, .25, names = FALSE), age_q3 = quantile(s$AGE, .75, names = FALSE),
        ipssm_median = median(s$IPSSM_score), ipssm_q1 = quantile(s$IPSSM_score, .25, names = FALSE), ipssm_q3 = quantile(s$IPSSM_score, .75, names = FALSE),
        pop_ipssm_median = median(x$IPSSM_score[inP]), class_ipssm_p2.5 = rng[1], class_ipssm_p97.5 = rng[2],
        overlap_fraction = ov, at_risk_5y_in_population = ar5,
        supported = nrow(s) >= 20 & ov >= 0.80, five_year_reportable = nrow(s) >= 20 & ov >= 0.80 & ar5 >= 10)
    }
  }
  do.call(rbind, out)
}

# ---------------- run ----------------
t0 <- Sys.time()
sup <- support(d)
prim <- run_all(d, paste0("primary: treatment-policy (HSCT ignored), ", SPEC))
fail_rate <- 1 - prim$n_ok / B
res <- merge(prim$res, sup[, c("population", "class", "supported", "five_year_reportable")], by = c("population", "class"))
res$suppressed <- !res$supported | (res$t == 5 & !res$five_year_reportable)

# HSCT sensitivity (i): censoring at HSCT (project hsct_recode: transplanted without date removed); negative dates removed and counted
hs <- d
neg <- hs$tx & !is.na(hs$hsct_years) & hs$hsct_years < 0
nodate <- hs$tx & is.na(hs$hsct_years)
hs <- hs[!(neg | nodate), ]
first <- hs$tx & hs$hsct_years < hs$cr_time
hs_c <- hs; hs_c$cr_time[first] <- pmax(hs_c$hsct_years[first], 0.5 / 365.25); hs_c$cr_status[first] <- 0L
sens_c <- run_all(hs_c, paste0("sensitivity: censored at HSCT, ", SPEC))
hs_k <- hs; hs_k$cr_time[first] <- pmax(hs_k$hsct_years[first], 0.5 / 365.25); hs_k$cr_status[first] <- 3L
raw <- rbind(raw_aj(d), raw_aj(hs_k, label = "sensitivity: HSCT as competing event"))

# illustrative contrast check (raw AJ, 5 y) quoted in brief: VL+L SF3B1 vs oligomutated
chk <- raw[raw$analysis == "primary (HSCT ignored)" & raw$t == 5 & raw$population %in% c("VL+L (sensitivity)", "lower-risk (VL/L/ML)") &
           raw$class %in% c("SF3B1-dominant low-blast MDS", REF), c("population", "class", "n", "AML", "AML_lo", "AML_hi", "death", "death_lo", "death_hi", "n_at_risk_t")]

# ---------------- write ----------------
coefs <- do.call(rbind, lapply(1:2, function(k) data.frame(cause = c("recorded AML", "death without recorded AML")[k],
  term = names(prim$fit$beta[[k]]), coef = prim$fit$beta[[k]], HR = exp(prim$fit$beta[[k]]))))
wcsv(res, "A_standardised_probabilities.csv")
wcsv(sens_c$res, "A_standardised_probabilities_HSCT_censored.csv")
wcsv(raw, "A_raw_aalen_johansen.csv")
wcsv(sup, "A_support_diagnostics.csv")
wcsv(coefs, "A_cause_specific_cox_coefficients.csv")
wcsv(excl, "A_sample_flow.csv")
wcsv(chk, "A_check_SF3B1_vs_oligomutated_raw.csv")
wcsv(hsct_xcheck, "A_hsct_crosscheck.csv")
wcsv(data.frame(analysis = c(prim$res$analysis[1], sens_c$res$analysis[1]), B = B, n_ok = c(prim$n_ok, sens_c$n_ok),
  failure_rate = 1 - c(prim$n_ok, sens_c$n_ok) / B, fallback_required = (1 - c(prim$n_ok, sens_c$n_ok) / B) > 0.05,
  failures = c(paste(head(prim$fails, 20), collapse = "; "), paste(head(sens_c$fails, 20), collapse = "; "))), "A_bootstrap_failures.csv")
meta <- data.frame(item = c("n_eligible", "AML_events", "death_noAML_events", "events_at_time0_shifted", "HSCT_removed_no_date", "HSCT_removed_negative_date",
  "HSCT_first_before_event", "knots_ipssm", "knots_age", "B", "seed", "spec", "runtime_min", "R", "survival", "Hmisc"),
  value = c(nrow(d), sum(d$cr_status == 1), sum(d$cr_status == 2), n_t0, sum(nodate), sum(neg), sum(first),
  paste(signif(KN_S, 5), collapse = ","), paste(signif(KN_A, 5), collapse = ","), B, SEED, SPEC,
  round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), R.version.string, as.character(packageVersion("survival")), as.character(packageVersion("Hmisc"))))
wcsv(meta, "A_run_metadata.csv")

# manifest row
sha <- function(f) sub(" .*", "", system(paste("sha256sum", shQuote(f)), intern = TRUE))
mf <- file.path(REV, "MANIFEST.csv")
row <- data.frame(output = paste0("A_outputs/*", TAG, ".csv"), script = "scripts/A_standardized_probabilities.R",
  inputs = paste(basename(c(f_master, f_bern)), collapse = ";"), run_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"),
  n = nrow(d), events = sprintf("AML %d; death w/o AML %d", sum(d$cr_status == 1), sum(d$cr_status == 2)),
  input_sha256 = paste(substr(c(sha(f_master), sha(f_bern)), 1, 16), collapse = ";"))
write.table(row, mf, append = TRUE, sep = ",", col.names = !file.exists(mf), row.names = FALSE, qmethod = "double")

cat("failure rate primary:", fail_rate, " HSCT-censored:", 1 - sens_c$n_ok / B, "\n")
print(meta); print(excl)
