# Paths resolved relative to MARCS_ROOT (repository root).
MARCS_ROOT <- Sys.getenv("MARCS_ROOT", unset = "")
if (!nzchar(MARCS_ROOT)) {
  wd <- normalizePath(getwd(), mustWork=TRUE)
  while (!file.exists(file.path(wd,"MARCS_REPOSITORY")) && dirname(wd)!=wd) wd <- dirname(wd)
  if (!file.exists(file.path(wd,"MARCS_REPOSITORY"))) stop("Run from code_github or set MARCS_ROOT")
  MARCS_ROOT <- wd
}
MARCS_ROOT <- normalizePath(MARCS_ROOT, mustWork=TRUE)
# C_illness_death.R — illness–death analysis; supplementary
# Illness-death: 0 alive w/o recorded AML, 1 alive after recorded AML, 2 dead w/o recorded AML, 3 dead after recorded AML.
# 0->1, 0->2: cause-specific Cox as analysis A; 1->3: Cox on time since AML (clock reset) ~ class + age + time-to-AML.
# Usage: Rscript --vanilla C_illness_death.R [B=500] [ties=a|b] [sample=all|noAMLbaseline] [cores=8]
suppressPackageStartupMessages({
  library(survival); library(Hmisc); library(parallel)
})
args <- commandArgs(TRUE)
B      <- if (length(args) >= 1) as.integer(args[1]) else 500L
TIES   <- if (length(args) >= 2) args[2] else "a"
SAMPLE <- if (length(args) >= 3) args[3] else "all"
CORES  <- if (length(args) >= 4) as.integer(args[4]) else 8L
SEED <- 20261108L; TT <- c(2, 5); EPS <- 0.5 / 365.25
ROOT <- MARCS_ROOT
REV  <- file.path(MARCS_ROOT,"pipeline/outcome_outputs")
OUT  <- file.path(REV, "C_outputs"); dir.create(OUT, showWarnings = FALSE)
TAG  <- sprintf("_ties%s_%s", TIES, SAMPLE)
f_master <- file.path(MARCS_ROOT, "data/curated/MARCS_master_patient_table_7180.csv")
wcsv <- function(x, f) write.csv(x, file.path(OUT, paste0(f, TAG, ".csv")), row.names = FALSE)

m <- read.csv(f_master, check.names = FALSE, stringsAsFactors = FALSE)
w <- m[grepl("^(E|I)-H-", m$ID), ]; stopifnot(nrow(w) == 2281)
DISPLAY <- c("TP53-complex" = "TP53-complex", "RUNX1/BCOR high-blast" = "SRSF2-myelodysplasia-related",
  "U2AF1/ASXL1 dysplastic" = "U2AF1/ASXL1 dysplastic", "oligomutated MDS/AML" = "oligomutated MDS/AML",
  "low-blast myelodysplastic/CMML-like" = "TET2-dominant low-blast", "SF3B1-dominant low-blast MDS" = "SF3B1-dominant low-blast MDS")
ORDER <- c("TP53-complex", "SRSF2-myelodysplasia-related", "U2AF1/ASXL1 dysplastic", "oligomutated MDS/AML", "TET2-dominant low-blast", "SF3B1-dominant low-blast MDS")
REF <- "oligomutated MDS/AML"
w$cls <- unname(DISPLAY[w$MARCS_class])
d <- w[!is.na(w$cls) & !is.na(w$IPSSM_score), ]; stopifnot(nrow(d) == 2205)
n_base_excl <- 0L
if (SAMPLE == "noAMLbaseline") {
  ex <- grepl("AML", d$WHO_2022_preferred) | grepl("AML", d$ICC_preferred); n_base_excl <- sum(ex); d <- d[!ex, ]
}
d$cls <- factor(d$cls, levels = c(REF, setdiff(ORDER, REF))); d$male <- as.integer(d$SEX == "M")
# first-event coding (as A) + post-AML follow-up
d$cr_status <- ifelse(d$PFS_STATUS == 1, 1L, ifelse(d$LFS_STATUS == 1, 2L, 0L))
d$cr_time   <- ifelse(d$PFS_STATUS == 1, d$PFS_YEARS, d$LFS_YEARS)
d$post_time <- ifelse(d$cr_status == 1, d$OS_YEARS - d$PFS_YEARS, NA); d$post_status <- ifelse(d$cr_status == 1, d$OS_STATUS, NA)
stopifnot(all(d$post_time[d$cr_status == 1] >= 0))
tie <- d$cr_status == 1 & d$post_time == 0
n_tie_dead <- sum(tie & d$post_status == 1); n_tie_alive <- sum(tie & d$post_status == 0)
if (TIES == "b") { k <- tie & d$post_status == 1; d$cr_status[k] <- 2L; d$post_time[k] <- NA; d$post_status[k] <- NA }
d$post_time[d$cr_status == 1 & d$post_time == 0] <- EPS

KN_S <- Hmisc::rcspline.eval(d$IPSSM_score, nk = 4, knots.only = TRUE); KN_A <- Hmisc::rcspline.eval(d$AGE, nk = 4, knots.only = TRUE)
design <- function(x) { cl <- model.matrix(~ cls, data = x)[, -1, drop = FALSE]
  s <- Hmisc::rcspline.eval(x$IPSSM_score, knots = KN_S, inclx = TRUE); a <- Hmisc::rcspline.eval(x$AGE, knots = KN_A, inclx = TRUE)
  colnames(s) <- paste0("ipssm", 1:ncol(s)); colnames(a) <- paste0("age", 1:ncol(a)); cbind(cl, s, a, male = x$male) }
breslow <- function(time, status, lp, tj) { ord <- order(time); rs <- rev(cumsum(rev(exp(lp)[ord]))); idx <- findInterval(tj, time[ord], left.open = TRUE) + 1
  tabulate(match(time[status == 1], tj), nbins = length(tj)) / rs[idx] }
fit_all <- function(x) {
  X <- design(x)
  beta <- lapply(1:2, function(k) { b <- coef(suppressWarnings(coxph(Surv(x$cr_time, x$cr_status == k) ~ X, ties = "efron"))); b[is.na(b)] <- 0; b })
  tj <- sort(unique(x$cr_time[x$cr_status > 0 & x$cr_time <= max(TT) + 1e-9]))
  dH0 <- sapply(1:2, function(k) breslow(x$cr_time, as.integer(x$cr_status == k), drop(X %*% beta[[k]]), tj))
  a <- x[x$cr_status == 1, ]
  Z <- cbind(model.matrix(~ cls, data = a)[, -1, drop = FALSE], age = a$AGE, t_aml = a$cr_time)
  g <- suppressWarnings(coxph(Surv(a$post_time, a$post_status) ~ Z, ties = "efron")); gam <- coef(g); gam[is.na(gam)] <- 0
  uj <- sort(unique(a$post_time[a$post_status == 1])); dG0 <- breslow(a$post_time, a$post_status, drop(Z %*% gam), uj)
  if (any(!is.finite(c(unlist(beta), gam)))) stop("non-finite coefficient")
  list(beta = beta, tj = tj, dH0 = dH0, gam = gam, uj = uj, G0 = cumsum(dG0))
}
# state occupancy for every row of x with class set to cl, at TT
occupancy <- function(f, x, cl) {
  x$cls <- factor(cl, levels = levels(d$cls)); X <- design(x)
  e1 <- exp(drop(X %*% f$beta[[1]])); e2 <- exp(drop(X %*% f$beta[[2]]))
  Zc <- model.matrix(~ cls, data = x)[, -1, drop = FALSE]; lpz <- drop(Zc %*% f$gam[seq_len(ncol(Zc))]) + f$gam["Zage"] * x$AGE; bt <- f$gam["Zt_aml"]
  G0at <- function(u) { i <- findInterval(u, f$uj); ifelse(i == 0, 0, f$G0[pmax(i, 1)]) }
  n <- nrow(x); S <- rep(1, n); C1 <- C2 <- rep(0, n); P1 <- matrix(0, n, length(TT)); SNAP <- array(NA_real_, c(n, 3, length(TT)))
  for (j in seq_along(f$tj)) {
    h1 <- f$dH0[j, 1] * e1; h2 <- f$dH0[j, 2] * e2; tot <- pmin(h1 + h2, 1); sc <- ifelse(h1 + h2 > 0, tot / (h1 + h2), 0)
    dF1 <- S * h1 * sc; C1 <- C1 + dF1; C2 <- C2 + S * h2 * sc; S <- S * (1 - tot)
    for (k in seq_along(TT)) if (f$tj[j] <= TT[k]) P1[, k] <- P1[, k] + dF1 * exp(-G0at(TT[k] - f$tj[j]) * exp(lpz + bt * f$tj[j]))
    # snapshot after the last jump <= TT[k]
    for (k in seq_along(TT)) if (f$tj[j] <= TT[k] && (j == length(f$tj) || f$tj[j + 1] > TT[k])) SNAP[, , k] <- cbind(S, C1, C2)
  }
  out <- array(NA_real_, c(n, 4, length(TT)))
  for (k in seq_along(TT)) out[, , k] <- cbind(SNAP[, 1, k], P1[, k], SNAP[, 3, k], SNAP[, 2, k] - P1[, k])
  if (any(!is.finite(out))) stop("non-finite prediction")
  out
}
POPS <- list("lower-risk (VL/L/ML)" = c("IPSSM_Very-Low", "IPSSM_Low", "IPSSM_Moderate-Low"),
             "higher-risk (MH/H/VH)" = c("IPSSM_Moderate-High", "IPSSM_High", "IPSSM_Very-High"))
STATES <- c("alive without recorded AML", "alive after recorded AML", "dead without recorded AML", "dead after recorded AML")
standardise <- function(f, x) { out <- list()
  for (cl in ORDER) { P <- occupancy(f, x, cl)
    for (pn in names(POPS)) { inP <- x$IPSSM_risk %in% POPS[[pn]]
      for (k in seq_along(TT)) out[[length(out) + 1]] <- data.frame(population = pn, class = cl, t = TT[k], state = STATES, p = colMeans(P[inP, , k, drop = FALSE])) } }
  do.call(rbind, out) }
support <- function(x) do.call(rbind, lapply(names(POPS), function(pn) { inP <- x$IPSSM_risk %in% POPS[[pn]]
  do.call(rbind, lapply(ORDER, function(cl) { sc <- x$IPSSM_score[x$cls == cl]; rng <- quantile(sc, c(.025, .975), names = FALSE); s <- x[inP & x$cls == cl, ]
    ov <- mean(x$IPSSM_score[inP] >= rng[1] & x$IPSSM_score[inP] <= rng[2])
    data.frame(population = pn, class = cl, n = nrow(s), overlap = ov, at_risk_5y = sum(s$cr_time > 5), supported = nrow(s) >= 20 & ov >= .8,
               five_year_reportable = nrow(s) >= 20 & ov >= .8 & sum(s$cr_time > 5) >= 10) })) }))

t0 <- Sys.time()
fit <- fit_all(d); est <- standardise(fit, d)
one <- function(b) { set.seed(SEED + b); xb <- d[sample.int(nrow(d), replace = TRUE), ]
  tryCatch({ fb <- fit_all(xb); standardise(fb, xb)$p }, error = function(e) conditionMessage(e)) }
res <- mclapply(seq_len(B), one, mc.cores = CORES, mc.preschedule = FALSE)
ok <- vapply(res, is.numeric, TRUE); M <- do.call(cbind, res[ok])
est$lo <- apply(M, 1, quantile, .025, names = FALSE); est$hi <- apply(M, 1, quantile, .975, names = FALSE)
est <- merge(est, support(d), by = c("population", "class")); est$suppressed <- !est$supported | (est$t == 5 & !est$five_year_reportable)
# unadjusted post-AML survival by class (clock reset)
a <- d[d$cr_status == 1, ]
km <- do.call(rbind, lapply(ORDER, function(cl) { s <- a[a$cls == cl, ]; if (nrow(s) == 0) return(NULL)
  sf <- survfit(Surv(s$post_time, s$post_status) ~ 1); s1 <- summary(sf, times = 1, extend = TRUE)
  data.frame(class = cl, n_AML = nrow(s), deaths_after_AML = sum(s$post_status), median_post_AML_years = unname(summary(sf)$table["median"]),
             surv_1y = s1$surv, surv_1y_lo = s1$lower, surv_1y_hi = s1$upper) }))
post_cox <- data.frame(term = names(fit$gam), coef = fit$gam, HR = exp(fit$gam))
wcsv(est, "C_standardised_state_occupancy"); wcsv(km, "C_post_AML_survival_KM"); wcsv(post_cox, "C_post_AML_cox")
meta <- data.frame(item = c("n", "baseline_AML_or_MDSAML_excluded", "AML", "deaths_after_AML", "death_noAML", "tie_dead_same_date", "tie_alive_same_date",
  "ties_coding", "B", "n_ok", "failures", "runtime_min"),
  value = c(nrow(d), n_base_excl, sum(d$cr_status == 1), sum(a$post_status), sum(d$cr_status == 2), n_tie_dead, n_tie_alive, TIES, B, sum(ok),
            paste(head(unlist(res[!ok]), 5), collapse = "; "), round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1)))
wcsv(meta, "C_run_metadata")
sha <- function(f) sub(" .*", "", system(paste("sha256sum", shQuote(f)), intern = TRUE))
write.table(data.frame(output = paste0("C_outputs/*", TAG, ".csv"), script = "scripts/C_illness_death.R", inputs = basename(f_master),
  run_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z"), n = nrow(d), events = sprintf("AML %d; deaths after AML %d; death w/o AML %d", sum(d$cr_status == 1), sum(a$post_status), sum(d$cr_status == 2)),
  input_sha256 = substr(sha(f_master), 1, 16)), file.path(REV, "MANIFEST.csv"), append = TRUE, sep = ",", col.names = FALSE, row.names = FALSE, qmethod = "double")
print(meta); print(km, digits = 3)
