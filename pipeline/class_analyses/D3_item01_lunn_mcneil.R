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
# D3_item01_lunn_mcneil.R — formal test of the "dissociation"
#   Lunn-McNeil augmented-data cause-specific Cox: class + class x cause + age x cause, strata(cause); ref oligomutated.
#   (a) pooled IPSS-M VH+H and L+VL (IWG-PM matrix IPSS-M category, as C4/C4b), classes >= 10 patients;
#   (b) whole IWG-PM cohort, classes >= 40 patients: age x cause; and + IPSS-M score (RCS, 4 knots) x cause (patients with a score);
#   (c) age-adjusted LFS: Cox class + age LRT (and unadjusted log-rank) in both strata.
source(file.path(MARCS_ROOT, "pipeline/class_analyses/C0v3_setup_labels.R")); source(file.path(MARCS_ROOT, "pipeline/class_analyses/D_helpers.R"))
S <- "D3_item01_lunn_mcneil.R"
b <- master[isB, ]; ip <- b[!is.na(b$ipssm_bernard_matrix), ]
strata <- list("Very-High + High" = c("IPSSM_Very-High", "IPSSM_High"), "Low + Very-Low" = c("IPSSM_Low", "IPSSM_Very-Low"))
T1 <- list(); H1 <- list(); L1 <- list()
for (nm in names(strata)) {
  d <- keep_classes(ip[ip$ipssm_bernard_matrix %in% strata[[nm]], ], 10)
  r <- lunn_mcneil(d, "AGE", paste("IWG-PM IPSS-M", nm)); T1[[nm]] <- r$test; H1[[nm]] <- r$hr
  f0 <- coxph(Surv(LFS_YEARS, LFS_STATUS) ~ AGE, d); f1 <- coxph(Surv(LFS_YEARS, LFS_STATUS) ~ class + AGE, d)
  lr <- lrt_p(f1$loglik[2], f0$loglik[2], nlevels(d$class) - 1); sd <- survdiff(Surv(LFS_YEARS, LFS_STATUS) ~ class, d)
  L1[[nm]] <- data.frame(stratum = nm, n = nrow(d), LFS_events = sum(d$LFS_STATUS), k = nlevels(d$class), logrank_unadj_p = pchisq(sd$chisq, nlevels(d$class) - 1, lower.tail = FALSE),
                         cox_age_adj_chisq = lr[["chisq"]], cox_age_adj_df = lr[["df"]], cox_age_adj_p = lr[["p"]])
}
# individual IPSS-M Low (age-adjusted LFS as in S8)
d <- keep_classes(ip[ip$ipssm_bernard_matrix == "IPSSM_Low", ], 10); f0 <- coxph(Surv(LFS_YEARS, LFS_STATUS) ~ AGE, d); f1 <- coxph(Surv(LFS_YEARS, LFS_STATUS) ~ class + AGE, d)
lr <- lrt_p(f1$loglik[2], f0$loglik[2], nlevels(d$class) - 1); sd <- survdiff(Surv(LFS_YEARS, LFS_STATUS) ~ class, d)
L1[["Low"]] <- data.frame(stratum = "Low", n = nrow(d), LFS_events = sum(d$LFS_STATUS), k = nlevels(d$class), logrank_unadj_p = pchisq(sd$chisq, nlevels(d$class) - 1, lower.tail = FALSE),
                          cox_age_adj_chisq = lr[["chisq"]], cox_age_adj_df = lr[["df"]], cox_age_adj_p = lr[["p"]])
# (b) whole cohort
w <- keep_classes(b, 40)
r <- lunn_mcneil(w, "AGE", "IWG-PM whole cohort, classes >=40, age x cause"); T1[["whole_age"]] <- r$test; H1[["whole_age"]] <- r$hr
ws <- w[!is.na(w$IPSSM_score), ]; ws <- add_splines(ws); ws$class <- droplevels(ws$class)
r <- lunn_mcneil(ws, c("AGE", IPSSM_S), "IWG-PM whole cohort with IPSS-M score, classes >=40, age + IPSS-M RCS x cause"); T1[["whole_ipssm"]] <- r$test; H1[["whole_ipssm"]] <- r$hr
# (b') item-2 population (2,201 with continuous score), classes >= 10: age RCS + sex + IPSS-M RCS x cause
d2 <- add_splines(keep_classes(b[b$in_ipssm_2201, ], 10)); d2$SEXm <- as.integer(d2$SEX == "M")
r <- lunn_mcneil(d2, c(AGE_S, "SEXm", IPSSM_S), "IWG-PM 2,201 (continuous IPSS-M), classes >=10, IPSS-M RCS + age RCS + sex x cause"); T1[["2201"]] <- r$test; H1[["2201"]] <- r$hr
TT <- bind_rows(T1); HH <- bind_rows(H1); LL <- bind_rows(L1)
write_tbl(TT, "D3_item01_LunnMcNeil_tests.csv"); write_tbl(HH, "D3_item01_LunnMcNeil_csHR.csv"); write_tbl(LL, "D3_item01_LFS_age_adjusted.csv")
for (i in seq_len(nrow(TT))) freeze(sprintf("D3_item01_interaction_%d", i), TT$interaction_p[i], n = TT$n[i], events = TT$AML[i] + TT$death_noAML[i], subset = TT$label[i], script = S,
  note = sprintf("class x cause LRT chisq %.2f (%d df) P=%s; AML %d, deaths w/o AML %d; classes %d", TT$interaction_chisq[i], TT$interaction_df[i], fmt_p(TT$interaction_p[i]), TT$AML[i], TT$death_noAML[i], TT$k_classes[i]))
for (i in seq_len(nrow(LL))) freeze(sprintf("D3_item01_LFS_ageadj_%s", gsub("[^A-Za-z]", "", LL$stratum[i])), LL$cox_age_adj_p[i], n = LL$n[i], events = LL$LFS_events[i], subset = LL$stratum[i], script = S,
  note = sprintf("age-adjusted Cox LRT chisq %.2f (%d df); unadjusted log-rank P=%s", LL$cox_age_adj_chisq[i], LL$cox_age_adj_df[i], fmt_p(LL$logrank_unadj_p[i])))
# forest plot (both causes, same model)
png(file.path(PATHS$figures, "D3_item01_forest_csHR_LunnMcNeil.png"), width = 2400, height = 1500, res = 200)
labs <- unique(HH$label); par(mfrow = c(1, length(labs)), mar = c(4, 1, 3, 1), oma = c(0, 13, 0, 0))
for (j in seq_along(labs)) { h <- HH[HH$label == labs[j], ]; cls <- unique(h$class); y <- seq_along(cls)
  plot(NA, xlim = c(0.05, 8), ylim = c(0.5, length(cls) + 0.5), log = "x", yaxt = "n", xlab = "cause-specific HR vs oligomutated", main = strwrap(labs[j], 30)[1], cex.main = 0.7)
  abline(v = 1, lty = 2, col = "grey50")
  for (cs in c("AML transformation", "death without AML")) { hh <- h[h$cause == cs, ]; off <- ifelse(cs == "AML transformation", 0.15, -0.15); yy <- match(hh$class, cls) + off
    col <- ifelse(cs == "AML transformation", "#9B2226", "#005F73"); segments(pmax(hh$lo, 0.05), yy, pmin(hh$hi, 8), yy, col = col); points(hh$csHR, yy, pch = 19, col = col) }
  tst <- TT[TT$label == labs[j], ]; mtext(sprintf("class x cause P = %s", fmt_p(tst$interaction_p)), side = 3, line = 0.2, cex = 0.6)
  if (j == 1) { axis(2, at = y, labels = CLASS_SHORT[cls], las = 1, outer = TRUE, cex.axis = 0.8); legend("bottomright", c("AML", "death w/o AML"), col = c("#9B2226", "#005F73"), pch = 19, cex = 0.6, bty = "n") } }
dev.off()
print(TT[, c("label", "n", "AML", "death_noAML", "k_classes", "interaction_chisq", "interaction_df", "interaction_p")]); print(LL); print(HH, digits = 3)
