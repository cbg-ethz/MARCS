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
# D17_items18_23_sensitivity.R
#  item 18: ICC MDS/AML interface (Figure 5 / Supp Table S9 models) WITHOUT (v3 primary: Kewan 10-19% not assessable) and WITH the Kewan
#           MDS/AML patients (provisional labels). The IWG-PM-only LFS/CIF rows (S8 MDS/AML) contain no Kewan patients and are unchanged.
#  item 23: structural zeros — primary analyses excluding the 242 Kewan patients with >=20% blasts. Table 2 CIF/Fine-Gray and item 2 are
#           IWG-PM-only (identical by construction); affected: all-cohort OS class model (Table 2A) and the S11 rows containing Kewan.
#           A refit with unmeasured translocations as missing is not possible: clustNet/BiDAG bde/bdecat scores require complete data (no NA handling).
source(file.path(MARCS_ROOT, "pipeline/class_analyses/C0v3_setup_labels.R")); source(file.path(MARCS_ROOT, "pipeline/class_analyses/D_helpers.R")); source(file.path(MARCS_ROOT, "pipeline/class_analyses/D_addedvalue.R"))
S <- "D17_items18_23_sensitivity.R"; m <- av_prep(master)
SUBS <- c("MDS/AML-MR-Gen", "MDS/AML-MR-Cyto", "MDS/AML-TP53", "MDS/AML-NOS")
mk <- function(lab) { d <- m[as.character(lab) %in% SUBS, ]; d$sub <- factor(as.character(lab[as.character(lab) %in% SUBS]), levels = SUBS); d$class <- droplevels(d$class); d }
sets <- list("v3 primary (Kewan 10-19% not assessable)" = mk(m$ICC22s), "with Kewan MDS/AML (provisional labels)" = mk(m$ICC22s_prov))
R <- list(); L <- list()
for (sn in names(sets)) { d <- sets[[sn]]
  for (spec in list(c("strata(sub)", "class | strata(subtype)"), c("AGE + strata(sub)", "class + age | strata(subtype)"), c("AGE + cohort + strata(sub)", "class + age + cohort | strata(subtype)"), c("AGE + cohort + TG + strata(sub)", "class + age + cohort + treatment | strata(subtype)"))) {
    rhs <- spec[1]; if (length(unique(d$cohort)) == 1) rhs <- gsub(" \\+ cohort", "", rhs)
    vars <- unique(c("OS_YEARS", "OS_STATUS", all.vars(as.formula(paste("~", rhs))), "class")); dd <- d[complete.cases(d[, vars]), ]; dd$class <- droplevels(dd$class)
    f0 <- coxph(as.formula(paste("Surv(OS_YEARS, OS_STATUS) ~", rhs)), dd); f1 <- coxph(as.formula(paste("Surv(OS_YEARS, OS_STATUS) ~ class +", rhs)), dd)
    l <- lrt_p(f1$loglik[2], f0$loglik[2], sum(!is.na(coef(f1))) - sum(!is.na(coef(f0))))
    R[[length(R) + 1]] <- data.frame(set = sn, model = paste("OS:", spec[2], if (rhs != spec[1]) "(single cohort: cohort term dropped)" else ""), n = nrow(dd), events = sum(dd$OS_STATUS),
      by_cohort = paste(names(table(dd$cohort)), table(dd$cohort), collapse = "/"), chisq = l[["chisq"]], df = l[["df"]], p = l[["p"]]) }
  for (s in SUBS) { z <- d[d$sub == s, ]; L[[length(L) + 1]] <- cbind(set = sn, subtype = s, logrank(z, "class", min_n = 10)) } }
write_tbl(bind_rows(R), "D17_item18_MDSAML_with_without_Kewan_cox.csv"); write_tbl(bind_rows(L), "D17_item18_MDSAML_with_without_Kewan_logrank.csv")
write_tbl(bind_rows(lapply(names(sets), function(sn) as.data.frame.matrix(table(sets[[sn]]$sub, sets[[sn]]$cohort)) %>% tibble::rownames_to_column("subtype") %>% mutate(set = sn))), "D17_item18_MDSAML_counts.csv")
# ---- item 23 ----
k20 <- m$cohort == "Kewan" & m$BM_BLASTS >= 20; cat("Kewan >=20%:", sum(k20), "\n")
o <- list()
for (sn in c("all", "excluding Kewan >=20%")) { d <- if (sn == "all") m else m[!k20, ]
  f0 <- coxph(Surv(OS_YEARS, OS_STATUS) ~ AGE + strata(cohort), d); f1 <- coxph(Surv(OS_YEARS, OS_STATUS) ~ class + AGE + strata(cohort), d); s1 <- summary(f1)$conf.int
  o[[length(o) + 1]] <- data.frame(set = sn, analysis = "Table 2A all-cohort OS: class + age | strata(cohort)", n = f1$n, events = f1$nevent, LRT = 2 * (f1$loglik[2] - f0$loglik[2]), df = 8,
    detail = paste(sprintf("%s %.2f", CLASS_SHORT[sub("^class", "", rownames(s1)[1:8])], s1[1:8, 1]), collapse = "; "))
  for (ss in list(list("AML 3,217 ELN2022 + age + counts (strata cohort)", d[!is.na(d$eln2022_s6), ], "eln2022_s6", TRUE), list("MDS 2,902 IPSS-M + age + counts (strata cohort)", d[d$in_ipssm_2902, ], "IPSSM_score", TRUE))) {
    r <- run_av(ss[[2]], ss[[3]], CLIN, strat = ss[[4]], B = 500, need = c(CLIN, "SEXm"))
    o[[length(o) + 1]] <- data.frame(set = sn, analysis = paste("S11:", ss[[1]]), n = r$n, events = r$events, LRT = r$LRT_chisq, df = r$LRT_df,
      detail = sprintf("P=%s; c %.4f->%.4f; dc %.4f; corrected %.4f", fmt_p(r$LRT_p), r$c_ref, r$c_ext, r$delta_c, r$delta_c_corrected)) } }
O <- bind_rows(o); O$p <- pchisq(O$LRT, O$df, lower.tail = FALSE); write_tbl(O, "D17_item23_excluding_Kewan_ge20.csv")
print(bind_rows(R)); print(bind_rows(L)[, c("set", "subtype", "n", "k", "p")]); print(O)
