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
# D10_item09_posterior_MI.R — posterior multiple imputation of class (50 draws from marcs_9k.rds$probs; seed 20261106)
#   Models re-fitted per draw (hard-label analysis class sets kept fixed; patients drawn into a class outside the set are dropped
#   from that draw, n range reported): Table 2 Fine-Gray (IWG-PM, classes >=40, + age); item 1 Lunn-McNeil interaction (pooled
#   IPSS-M strata; whole cohort + IPSS-M RCS); item 2 FG / cause-specific (2,201; IPSS-M RCS + age RCS + sex); S11 LRTs
#   (Tazi ELN2022 + age + counts; MDS 2,201 IPSS-M + age + counts). Estimates pooled by Rubin's rules (log HR), LRTs by D2.
source(file.path(MARCS_ROOT, "pipeline/class_analyses/C0v3_setup_labels.R")); source(file.path(MARCS_ROOT, "pipeline/class_analyses/D_helpers.R")); source(file.path(MARCS_ROOT, "pipeline/class_analyses/D_addedvalue.R"))
S <- "D10_item09_posterior_MI.R"; D <- 50; set.seed(20261106)
pr <- fit9$probs; stopifnot(identical(names(fit9$clustermembership), master$ID))
cp <- t(apply(pr, 1, cumsum)); cp[, ncol(cp)] <- 1
draws <- sapply(seq_len(D), function(i) { u <- runif(nrow(pr)); max.col((cp >= u) * 1, ties.method = "first") })
# (cp >= u) first TRUE column = sampled cluster; convert to class names
draws_cls <- apply(draws, 2, function(k) CLUSTER_MAP9[k])
cat("share of patients whose drawn class differs from the hard label (mean over draws):", mean(draws_cls != as.character(master$class)), "\n")
m <- av_prep(master)
setcls <- function(d, i, keep) { d$class <- factor(draws_cls[match(d$ID, m$ID), i], levels = CLASS_LEVELS); d <- d[d$class %in% keep, ]; d$class <- relevel(droplevels(d$class), ref = REF_CLASS); d }
hard <- list()
b <- m[isB, ]; K40 <- names(which(table(b$class) >= 40))
ip <- b[!is.na(b$ipssm_bernard_matrix), ]; VH <- ip[ip$ipssm_bernard_matrix %in% c("IPSSM_Very-High", "IPSSM_High"), ]; LV <- ip[ip$ipssm_bernard_matrix %in% c("IPSSM_Low", "IPSSM_Very-Low"), ]
KVH <- names(which(table(VH$class) >= 10)); KLV <- names(which(table(LV$class) >= 10))
d22 <- add_splines(m[m$in_ipssm_2201, ]); d22$SEXm <- as.integer(d22$SEX == "M"); K22 <- names(which(table(d22$class) >= 10)); R2 <- c(IPSSM_S, AGE_S, "SEXm")
bw <- add_splines(b[!is.na(b$IPSSM_score), ])
tz <- m[!is.na(m$eln2022_s6) & m$cohort == "Tazi", ]
fit_all <- function(get) {   # get(d, keep) returns the analysis data with class set
  out <- list()
  d <- get(b, K40); f0 <- fg(d, "AGE"); f1 <- fg(d, c("class", "AGE")); h <- fg_hr(f1)
  out$t2 <- list(lrt = 2 * (f1$loglik - f0$loglik), k = nlevels(d$class) - 1, n = nrow(d), est = setNames(log(h$HR), h$term), var = setNames(diag(f1$var)[grep("^class", names(f1$coef))], h$term))
  for (nm in c("VH", "LV")) { dd <- get(if (nm == "VH") VH else LV, if (nm == "VH") KVH else KLV); r <- lunn_mcneil(dd, "AGE"); out[[paste0("lm_", nm)]] <- list(lrt = r$test$interaction_chisq, k = r$test$interaction_df, n = nrow(dd)) }
  dd <- get(bw, K40); r <- lunn_mcneil(dd, c("AGE", IPSSM_S)); out$lm_whole <- list(lrt = r$test$interaction_chisq, k = r$test$interaction_df, n = nrow(dd))
  d2 <- get(d22, K22); g0 <- fg(d2, R2); g1 <- fg(d2, c(R2, "class")); h <- fg_hr(g1)
  out$i2_fg <- list(lrt = 2 * (g1$loglik - g0$loglik), k = nlevels(d2$class) - 1, n = nrow(d2), est = setNames(log(h$HR), h$term), var = setNames(diag(g1$var)[grep("^class", names(g1$coef))], h$term))
  for (cs in 1:2) { fr <- function(t) as.formula(paste("Surv(cr_time, cr_status ==", cs, ") ~", paste(t, collapse = " + "))); c0 <- coxph(fr(R2), d2); c1 <- coxph(fr(c(R2, "class")), d2); h <- cs_hr(c1)
    out[[paste0("i2_cs", cs)]] <- list(lrt = 2 * (c1$loglik[2] - c0$loglik[2]), k = nlevels(d2$class) - 1, n = nrow(d2), est = setNames(log(h$HR), h$term), var = setNames(diag(vcov(c1))[grep("^class", names(coef(c1)))], h$term)) }
  for (nm in c("tazi", "mds")) { dd <- if (nm == "tazi") get(tz, levels(tz$class)) else get(m[m$in_ipssm_2201, ], K22); sc <- if (nm == "tazi") "eln2022_s6" else "IPSSM_score"
    dd <- dd[complete.cases(dd[, c(CLIN, sc)]), ]; f0 <- coxph(as.formula(paste("Surv(OS_YEARS, OS_STATUS) ~", paste(c(sc, CLIN), collapse = "+"))), dd); f1 <- update(f0, . ~ . + class)
    out[[paste0("s11_", nm)]] <- list(lrt = 2 * (f1$loglik[2] - f0$loglik[2]), k = sum(!is.na(coef(f1))) - sum(!is.na(coef(f0))), n = nrow(dd)) }
  out }
hardget <- function(d, keep) { d <- d[d$class %in% keep, ]; d$class <- relevel(droplevels(d$class), ref = REF_CLASS); d }
H <- fit_all(hardget)
MI <- lapply(seq_len(D), function(i) fit_all(function(d, keep) setcls(d, i, keep)))
lab <- c(t2 = "Table 2 Fine-Gray (IWG-PM, classes >=40, + age)", lm_VH = "item 1 Lunn-McNeil class x cause, IPSS-M VH+H", lm_LV = "item 1 Lunn-McNeil class x cause, IPSS-M L+VL",
         lm_whole = "item 1 Lunn-McNeil class x cause, whole IWG-PM + IPSS-M RCS", i2_fg = "item 2 Fine-Gray AML class LRT (IPSS-M RCS + age RCS + sex)", i2_cs1 = "item 2 cause-specific AML class LRT",
         i2_cs2 = "item 2 cause-specific death w/o AML class LRT", s11_tazi = "S11 Tazi ELN2022 + age + counts: + class LRT", s11_mds = "S11 IWG-PM IPSS-M + age + counts: + class LRT")
TT <- bind_rows(lapply(names(lab), function(k) { ch <- sapply(MI, function(x) x[[k]]$lrt); kk <- H[[k]]$k; p2 <- d2_pool(pmax(ch, 0), kk); ns <- sapply(MI, function(x) x[[k]]$n)
  data.frame(model = lab[[k]], hard_n = H[[k]]$n, hard_chisq = H[[k]]$lrt, df = kk, hard_p = pchisq(H[[k]]$lrt, kk, lower.tail = FALSE), MI_mean_chisq = mean(ch), MI_D2 = p2[["D2"]], MI_df2 = p2[["df2"]], MI_p = p2[["p"]],
             MI_n_min = min(ns), MI_n_max = max(ns), draws = D) }))
HR <- bind_rows(lapply(c("t2", "i2_fg", "i2_cs1", "i2_cs2"), function(k) { terms <- names(H[[k]]$est)
  bind_rows(lapply(terms, function(tm) { e <- sapply(MI, function(x) x[[k]]$est[tm]); v <- sapply(MI, function(x) x[[k]]$var[tm]); ok <- !is.na(e) & !is.na(v); r <- rubin(e[ok], v[ok])
    data.frame(model = lab[[k]], term = tm, hard_HR = exp(H[[k]]$est[tm]), hard_lo = exp(H[[k]]$est[tm] - 1.96 * sqrt(H[[k]]$var[tm])), hard_hi = exp(H[[k]]$est[tm] + 1.96 * sqrt(H[[k]]$var[tm])),
               MI_HR = exp(r[["est"]]), MI_lo = exp(r[["lo"]]), MI_hi = exp(r[["hi"]]), MI_p = r[["p"]], fmi = r[["fmi"]], draws_ok = sum(ok)) })) }))
write_tbl(TT, "D10_item09_MI_LRT_D2.csv"); write_tbl(HR, "D10_item09_MI_HR_Rubin.csv")
for (i in seq_len(nrow(TT))) freeze(sprintf("D10_item09_%d", i), TT$MI_p[i], n = TT$hard_n[i], subset = TT$model[i], script = S, note = sprintf("hard chisq %.2f (%d df) P=%s; MI D2 %.2f P=%s", TT$hard_chisq[i], TT$df[i], fmt_p(TT$hard_p[i]), TT$MI_D2[i], fmt_p(TT$MI_p[i])))
print(TT, digits = 3); print(HR, digits = 3)
