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
# C6_added_value_adjusted.R — board [TO RUN] a: added value of MARCS class over ELN2022 / IPSS-M with clinical
# covariates in the reference model.
#   Subsets (fixed in 00_setup.R): AML ELN2022 3,217 (S6) and 3,311 (Fig 4 denominator); MDS IPSS-M 2,201 (IWG-PM) and
#   2,902 (IWG-PM + Kewan), continuous IPSS-M score (categorical for reference).
#   Reference models: score; + age; + age + sex; + age + blasts + Hb + log PLT + log WBC ("fair comparator": the inputs
#   the class is learned from); + sex; cohort-stratified versions where >1 cohort.
#   For each: + class -> LRT, dAIC, Harrell c (apparent), Uno c truncated at 5 y, delta-c with 500-bootstrap percentile CI
#   (refit in each resample, apparent in resample = authors' procedure) and Harrell optimism-corrected delta-c
#   (refit in resample, evaluate on original). Reverse direction: class + age + counts -> + score.
source(file.path(MARCS_ROOT, "pipeline/label_analyses/C0_setup_labels.R"))
S <- "C6_added_value_adjusted.R"
B <- 500; set.seed(20261106)
m <- master
m$lPLT <- log(m$PLT + 1); m$lWBC <- log(m$WBC + 0.1); m$SEXm <- as.integer(m$SEX == "M")
subs <- list(AML_3217 = list(d = m[!is.na(m$eln2022_s6), ], score = "eln2022_s6"),
             AML_3311 = list(d = m[!is.na(m$eln2022_fig4), ], score = "eln2022_fig4"),
             MDS_2201_cont = list(d = m[m$in_ipssm_2201, ], score = "IPSSM_score"),
             MDS_2902_cont = list(d = m[m$in_ipssm_2902, ], score = "IPSSM_score"),
             MDS_2201_cat = list(d = m[m$in_ipssm_2201, ], score = "ipssm_cat"))
CLIN <- c("AGE", "BM_BLASTS", "HB", "lPLT", "lWBC")
refs <- list("score" = character(), "score + age" = "AGE", "score + age + sex" = c("AGE", "SEXm"),
             "score + age + blasts + Hb + PLT + WBC" = CLIN, "score + age + sex + blasts + Hb + PLT + WBC" = c(CLIN, "SEXm"))
mm <- function(d, terms) { if (!length(terms)) return(NULL); X <- model.matrix(as.formula(paste("~", paste(terms, collapse = "+"))), d); X[, -1, drop = FALSE] }
fitc <- function(t, s, X, st) { if (is.null(st)) coxph(Surv(t, s) ~ X, ties = "efron") else coxph(Surv(t, s) ~ X + strata(st), ties = "efron") }
cidx <- function(t, s, lp, st, uno = FALSE) {
  if (is.null(st)) f <- concordance(Surv(t, s) ~ lp, reverse = TRUE, timewt = if (uno) "n/G2" else "n", ymax = if (uno) 5 else NULL)
  else f <- concordance(Surv(t, s) ~ lp + strata(st), reverse = TRUE, timewt = if (uno) "n/G2" else "n", ymax = if (uno) 5 else NULL)
  f$concordance }
lpred <- function(f, X) { b <- coef(f); b[is.na(b)] <- 0; drop(X %*% b) }
run_one <- function(d, score, ref_terms, strat, add = "class", reverse = FALSE) {
  d <- d[complete.cases(d[, c("OS_YEARS", "OS_STATUS", score, CLIN, "SEXm", "class")]), ]
  d$class <- droplevels(d$class); if (is.factor(d[[score]])) d[[score]] <- droplevels(d[[score]])
  base_terms <- if (reverse) c("class", ref_terms) else c(score, ref_terms)
  add_term <- if (reverse) score else add
  X0 <- mm(d, base_terms); X1 <- cbind(X0, mm(d, add_term))
  st <- if (strat) d$cohort else NULL; t <- d$OS_YEARS; s <- d$OS_STATUS
  f0 <- fitc(t, s, X0, st); f1 <- fitc(t, s, X1, st)
  lr <- 2 * (f1$loglik[2] - f0$loglik[2]); dfd <- sum(!is.na(coef(f1))) - sum(!is.na(coef(f0)))
  aic0 <- -2 * f0$loglik[2] + 2 * sum(!is.na(coef(f0))); aic1 <- -2 * f1$loglik[2] + 2 * sum(!is.na(coef(f1)))
  c0 <- cidx(t, s, lpred(f0, X0), st); c1 <- cidx(t, s, lpred(f1, X1), st)
  u0 <- cidx(t, s, lpred(f0, X0), st, TRUE); u1 <- cidx(t, s, lpred(f1, X1), st, TRUE)
  bs <- parallel::mclapply(seq_len(B), function(bb) {
    set.seed(20261106 + bb); i <- sample.int(nrow(d), replace = TRUE); stb <- if (strat) st[i] else NULL
    g0 <- tryCatch(fitc(t[i], s[i], X0[i, , drop = FALSE], stb), error = function(e) NULL); g1 <- tryCatch(fitc(t[i], s[i], X1[i, , drop = FALSE], stb), error = function(e) NULL)
    if (is.null(g0) || is.null(g1)) return(c(NA, NA))
    db <- cidx(t[i], s[i], lpred(g1, X1[i, , drop = FALSE]), stb) - cidx(t[i], s[i], lpred(g0, X0[i, , drop = FALSE]), stb)
    do <- cidx(t, s, lpred(g1, X1), st) - cidx(t, s, lpred(g0, X0), st)
    c(db, do) }, mc.cores = 1)
  bs <- do.call(rbind, bs); opt <- mean(bs[, 1] - bs[, 2], na.rm = TRUE)
  data.frame(n = nrow(d), events = sum(s), stratified_by_cohort = strat, LRT_chisq = lr, LRT_df = dfd, LRT_p = pchisq(lr, dfd, lower.tail = FALSE),
             dAIC = aic0 - aic1, c_ref = c0, c_ext = c1, delta_c = c1 - c0, delta_c_boot_lo = quantile(bs[, 1], 0.025, na.rm = TRUE), delta_c_boot_hi = quantile(bs[, 1], 0.975, na.rm = TRUE),
             optimism = opt, delta_c_optimism_corrected = (c1 - c0) - opt, uno5_ref = u0, uno5_ext = u1, delta_uno5 = u1 - u0, B_ok = sum(!is.na(bs[, 1])))
}
res <- list()
for (sn in names(subs)) {
  sb <- subs[[sn]]; multi_coh <- length(unique(sb$d$cohort)) > 1
  for (rn in names(refs)) {
    for (strat in c(FALSE, if (multi_coh) TRUE)) {
      if (strat && !rn %in% c("score + age + sex", "score + age + blasts + Hb + PLT + WBC")) next
      if (sn == "MDS_2201_cat" && !rn %in% c("score", "score + age", "score + age + blasts + Hb + PLT + WBC")) next
      r <- run_one(sb$d, sb$score, refs[[rn]], strat)
      res[[length(res) + 1]] <- cbind(subset = sn, score = sb$score, direction = "score-based reference + class", reference = sub("score", sb$score, rn), r)
      message(sn, " | ", rn, " | strat=", strat, " | dc=", round(r$delta_c, 4), " corr=", round(r$delta_c_optimism_corrected, 4), " P=", signif(r$LRT_p, 3))
    }
  }
  # reverse direction: class + age + counts -> + score
  r <- run_one(sb$d, sb$score, CLIN, FALSE, reverse = TRUE)
  res[[length(res) + 1]] <- cbind(subset = sn, score = sb$score, direction = "reverse: class + age + counts, + score", reference = "class + age + blasts + Hb + PLT + WBC", r)
}
R <- bind_rows(res); rownames(R) <- NULL
write_tbl(R, "C6_added_value_adjusted_reference.csv")
for (i in seq_len(nrow(R))) freeze(sprintf("C6_%s_%s%s%s", R$subset[i], gsub("[^A-Za-z]", "", sub(R$score[i], "S", R$reference[i])), ifelse(R$stratified_by_cohort[i], "_strat", ""), ifelse(grepl("reverse", R$direction[i]), "_REV", "")),
                                   R$delta_c[i], n = R$n[i], events = R$events[i], subset = paste(R$subset[i], R$reference[i], R$direction[i]), script = S,
                                   note = sprintf("LRT %.1f (%d df) P=%s; dAIC %.1f; c %.4f->%.4f; dc %.4f (boot %.4f to %.4f); optimism-corrected dc %.4f; Uno5 dc %.4f",
                                                  R$LRT_chisq[i], R$LRT_df[i], fmt_p(R$LRT_p[i]), R$dAIC[i], R$c_ref[i], R$c_ext[i], R$delta_c[i], R$delta_c_boot_lo[i], R$delta_c_boot_hi[i], R$delta_c_optimism_corrected[i], R$delta_uno5[i]))
print(R[, c("subset", "reference", "direction", "stratified_by_cohort", "n", "LRT_chisq", "LRT_df", "LRT_p", "dAIC", "c_ref", "c_ext", "delta_c", "delta_c_boot_lo", "delta_c_boot_hi", "delta_c_optimism_corrected")], digits = 4)
