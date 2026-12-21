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
# D4_item02_ipssm_adjusted.R — transformation adjusted for the continuous IPSS-M score
#   population: 2,201 IWG-PM MDS with continuous IPSS-M score (in_ipssm_2201), classes >= 10 (-> 2,200; 7 classes; ref oligomutated)
#   models: (i) Fine-Gray AML (death w/o AML competing); (ii) cause-specific Cox AML; (iii) cause-specific Cox death w/o AML
#   reference = IPSS-M score RCS(4) + age RCS(4) + sex; extended = + class; interaction = extended + class x IPSS-M group (VL/L/ML vs MH/H/VH)
#   apparent discrimination for transformation (Wolbers C, Blanche td-AUC 2/5 y) — optimism correction in D4b (500 resamples)
#   calibration of 5-y predicted CIF by decile; sensitivity: HSCT as 3rd competing event, censoring at HSCT, + treatment group
source(file.path(MARCS_ROOT, "pipeline/class_analyses/C0v3_setup_labels.R")); source(file.path(MARCS_ROOT, "pipeline/class_analyses/D_helpers.R"))
S <- "D4_item02_ipssm_adjusted.R"
base <- master[master$in_ipssm_2201, ]
prep <- function(dd) { dd <- add_splines(keep_classes(dd, 10)); dd$SEXm <- as.integer(dd$SEX == "M")
  dd$hi <- as.integer(dd$ipssm_cat %in% c("IPSSM_Moderate-High", "IPSSM_High", "IPSSM_Very-High"))
  for (j in seq_len(nlevels(dd$class) - 1)) { lv <- levels(dd$class)[j + 1]; dd[[paste0("cx", j)]] <- as.integer(dd$class == lv) * dd$hi }
  dd }
d <- prep(base)
REF <- c(IPSSM_S, AGE_S, "SEXm"); EXT <- c(REF, "class"); INTX <- function(dd) { cx <- grep("^cx", names(dd), value = TRUE); cx[colSums(dd[, cx, drop = FALSE]) > 0] }
write_tbl(as.data.frame.matrix(table(d$class, ifelse(d$hi == 1, "higher (MH/H/VH)", "lower (VL/L/ML)"))) %>% tibble::rownames_to_column("class"), "D4_item02_class_by_IPSSM_group.csv")
run_models <- function(d, lab, extra = character(), compete_codes = 2) {
  out <- list(); hr <- list()
  R <- c(REF, extra); E <- c(R, "class"); I <- c(E, INTX(d)); kI <- length(INTX(d))
  # (i) Fine-Gray
  f0 <- fg(d, R); f1 <- fg(d, E); f2 <- fg(d, I)
  l1 <- lrt_p(f1$loglik, f0$loglik, nlevels(d$class) - 1); l2 <- lrt_p(f2$loglik, f1$loglik, kI); w1 <- fg_wald(f1)
  out[[1]] <- data.frame(set = lab, endpoint = "AML transformation (Fine-Gray)", n = nrow(d), events = sum(d$cr_status == 1), class_LRT_chisq = l1[["chisq"]], class_df = l1[["df"]], class_LRT_p = l1[["p"]],
                         class_Wald_p = w1[["p"]], interaction_LRT_chisq = l2[["chisq"]], interaction_df = l2[["df"]], interaction_LRT_p = l2[["p"]])
  hr[[1]] <- cbind(set = lab, endpoint = "AML transformation (Fine-Gray sHR)", fg_hr(f1))
  # (ii)/(iii) cause-specific
  for (cs in list(c(1, "AML transformation (cause-specific)"), c(2, "death without AML (cause-specific)"))) {
    code <- as.integer(cs[1]); fr <- function(t) as.formula(paste("Surv(cr_time, cr_status ==", code, ") ~", paste(t, collapse = " + ")))
    g0 <- coxph(fr(R), d); g1 <- coxph(fr(E), d); g2 <- coxph(fr(I), d)
    l1 <- lrt_p(g1$loglik[2], g0$loglik[2], nlevels(d$class) - 1); l2 <- lrt_p(g2$loglik[2], g1$loglik[2], sum(!is.na(coef(g2))) - sum(!is.na(coef(g1))))
    out[[length(out) + 1]] <- data.frame(set = lab, endpoint = cs[2], n = nrow(d), events = sum(d$cr_status == code), class_LRT_chisq = l1[["chisq"]], class_df = l1[["df"]], class_LRT_p = l1[["p"]],
                                         class_Wald_p = NA, interaction_LRT_chisq = l2[["chisq"]], interaction_df = l2[["df"]], interaction_LRT_p = l2[["p"]])
    hr[[length(hr) + 1]] <- cbind(set = lab, endpoint = sub("\\)", " csHR)", cs[2]), cs_hr(g1))
  }
  list(tests = bind_rows(out), hr = bind_rows(hr), f0 = f0, f1 = f1)
}
M <- run_models(d, "primary: 2,200 (classes >=10)")
# apparent discrimination for AML (FG linear predictors)
X0 <- mmx(d, REF); X1 <- mmx(d, EXT); lp0 <- drop(X0 %*% M$f0$coef); lp1 <- drop(X1 %*% M$f1$coef)
disc <- rbind(c(model = "reference: IPSS-M RCS + age RCS + sex", cr_metrics(d$cr_time, d$cr_status, lp0)), c(model = "extended: + class", cr_metrics(d$cr_time, d$cr_status, lp1)))
disc <- as.data.frame(disc); for (j in 2:ncol(disc)) disc[[j]] <- as.numeric(disc[[j]])
write_tbl(disc, "D4_item02_discrimination_apparent.csv")
# calibration: 5-y predicted CIF (extended and reference) by decile vs Aalen-Johansen observed
pcif <- function(fit, X, t = 5) { p <- predict(fit, cov1 = X); j <- max(which(p[, 1] <= t)); p[j, -1] }
cal <- bind_rows(lapply(list(reference = list(M$f0, X0), extended = list(M$f1, X1)), function(z) {
  pr <- pcif(z[[1]], z[[2]]); dec <- cut(pr, unique(quantile(pr, 0:10 / 10)), include.lowest = TRUE, labels = FALSE)
  bind_rows(lapply(sort(unique(dec)), function(q) { i <- dec == q; a <- aj_at(d$cr_time[i], d$cr_status[i], 5)
    data.frame(decile = q, n = sum(i), AML = sum(d$cr_status[i] == 1), predicted_5y = mean(pr[i]), observed_5y = a[["est"]], obs_lo = a[["lo"]], obs_hi = a[["hi"]]) })) }), .id = "model")
write_tbl(cal, "D4_item02_calibration_5y_deciles.csv")
png(file.path(PATHS$figures, "D4_item02_calibration_5y_CIF_AML.png"), width = 1400, height = 1400, res = 200)
mx <- max(c(cal$predicted_5y, cal$obs_hi), na.rm = TRUE) * 1.05
plot(NA, xlim = c(0, mx), ylim = c(0, mx), xlab = "predicted 5-year CIF of AML (Fine-Gray)", ylab = "observed 5-year CIF (Aalen-Johansen)", main = "IWG-PM, n = 2,200: calibration by decile")
abline(0, 1, lty = 2, col = "grey50")
for (mo in c("reference", "extended")) { z <- cal[cal$model == mo, ]; col <- ifelse(mo == "extended", "#9B2226", "#005F73")
  segments(z$predicted_5y, z$obs_lo, z$predicted_5y, z$obs_hi, col = col); points(z$predicted_5y, z$observed_5y, pch = ifelse(mo == "extended", 19, 1), col = col) }
legend("topleft", c("IPSS-M + age + sex", "+ class"), pch = c(1, 19), col = c("#005F73", "#9B2226"), bty = "n"); dev.off()
# sensitivity analyses
dh <- hsct_recode(d, "compete"); Mh <- run_models(dh, "sensitivity: HSCT as 3rd competing event")
dc <- hsct_recode(d, "censor"); Mc <- run_models(dc, "sensitivity: censored at HSCT")
dt <- d[!is.na(d$TG), ]; Mt <- run_models(dt, "sensitivity: + treatment group (complete cases)", extra = "TG")
TT <- bind_rows(M$tests, Mh$tests, Mc$tests, Mt$tests); HH <- bind_rows(M$hr, Mh$hr, Mc$hr, Mt$hr)
TT$note <- c(rep("", 3), rep(sprintf("%d HSCT before AML/death (event 3); %d transplanted without date excluded", sum(dh$hsct_first), nrow(d) - nrow(dh)), 3),
             rep(sprintf("%d censored at HSCT", sum(dc$hsct_first)), 3), rep(sprintf("%d with missing treatment excluded", nrow(d) - nrow(dt)), 3))
write_tbl(TT, "D4_item02_class_tests.csv"); write_tbl(HH, "D4_item02_class_HR.csv")
for (i in seq_len(nrow(TT))) freeze(sprintf("D4_item02_%d", i), TT$class_LRT_p[i], n = TT$n[i], events = TT$events[i], subset = paste(TT$set[i], TT$endpoint[i]), script = S,
  note = sprintf("class LRT chisq %.2f (%d df) P=%s; class x IPSS-M group LRT %.2f (%d df) P=%s", TT$class_LRT_chisq[i], TT$class_df[i], fmt_p(TT$class_LRT_p[i]), TT$interaction_LRT_chisq[i], TT$interaction_df[i], fmt_p(TT$interaction_LRT_p[i])))
saveRDS(list(d = d, REF = REF, EXT = EXT), file.path(PATHS$out, "scratch/D4_data.rds"))
print(TT[, c("set", "endpoint", "n", "events", "class_LRT_chisq", "class_df", "class_LRT_p", "interaction_LRT_chisq", "interaction_df", "interaction_LRT_p")], digits = 3)
print(HH[HH$set == HH$set[1], ], digits = 3); print(disc); print(cal)
