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
# D15_key_conditional.R — the board's key conditional (section 5): does the LOWER-RISK transformation signal survive adjustment for the
#   continuous IPSS-M score (and treatment / HSCT), and is the class x cause interaction supported there?
#   populations: 2,201 IWG-PM with continuous score: IPSS-M VL/L/ML (item 3 population) and VL/L only (= the L+VL stratum restricted to the 2,201 set);
#   higher-risk MH/H/VH for contrast. Classes >= 10 within each population; ref oligomutated.
#   models: cause-specific Cox and Fine-Gray for AML: IPSS-M RCS(4) + age RCS(4) + sex (+ class); variants + treatment group, HSCT competing, censored at HSCT;
#   Lunn-McNeil class x cause with IPSS-M RCS + age RCS + sex x cause.
source(file.path(MARCS_ROOT, "pipeline/class_analyses/C0v3_setup_labels.R")); source(file.path(MARCS_ROOT, "pipeline/class_analyses/D_helpers.R"))
S <- "D15_key_conditional.R"; m <- master
pops <- list("VL/L/ML" = c("IPSSM_Very-Low", "IPSSM_Low", "IPSSM_Moderate-Low"), "VL/L" = c("IPSSM_Very-Low", "IPSSM_Low"), "MH/H/VH" = c("IPSSM_Moderate-High", "IPSSM_High", "IPSSM_Very-High"))
TT <- list(); HH <- list(); LM <- list()
for (pn in names(pops)) {
  base <- m[m$in_ipssm_2201 & m$ipssm_cat %in% pops[[pn]], ]
  vars <- list("primary" = list(d = base, extra = character()), "+ treatment group (complete cases)" = list(d = base[!is.na(base$TG), ], extra = "TG"),
               "HSCT as competing event" = list(d = hsct_recode(base, "compete"), extra = character()), "censored at HSCT" = list(d = hsct_recode(base, "censor"), extra = character()))
  for (vn in names(vars)) { d <- add_splines(keep_classes(vars[[vn]]$d, 10)); d$SEXm <- as.integer(d$SEX == "M"); if ("TG" %in% vars[[vn]]$extra) d$TG <- droplevels(d$TG)
    R <- c(IPSSM_S, AGE_S, "SEXm", vars[[vn]]$extra)
    c0 <- coxph(as.formula(paste("Surv(cr_time, cr_status == 1) ~", paste(R, collapse = "+"))), d); c1 <- update(c0, . ~ . + class); lc <- lrt_p(c1$loglik[2], c0$loglik[2], nlevels(d$class) - 1)
    e0 <- coxph(as.formula(paste("Surv(cr_time, cr_status == 2) ~", paste(R, collapse = "+"))), d); e1 <- update(e0, . ~ . + class); le <- lrt_p(e1$loglik[2], e0$loglik[2], nlevels(d$class) - 1)
    f0 <- fg(d, R); f1 <- fg(d, c(R, "class")); lf <- lrt_p(f1$loglik, f0$loglik, nlevels(d$class) - 1)
    TT[[length(TT) + 1]] <- data.frame(population = pn, variant = vn, n = nrow(d), AML = sum(d$cr_status == 1), deaths_noAML = sum(d$cr_status == 2), classes = nlevels(d$class),
      csAML_LRT = lc[["chisq"]], df = lc[["df"]], csAML_p = lc[["p"]], FG_AML_LRT = lf[["chisq"]], FG_AML_p = lf[["p"]], csDeath_LRT = le[["chisq"]], csDeath_p = le[["p"]])
    HH[[length(HH) + 1]] <- bind_rows(cbind(population = pn, variant = vn, model = "csHR AML", cs_hr(c1)), cbind(population = pn, variant = vn, model = "sHR AML", fg_hr(f1)), cbind(population = pn, variant = vn, model = "csHR death w/o AML", cs_hr(e1)))
    if (vn == "primary") LM[[length(LM) + 1]] <- cbind(population = pn, lunn_mcneil(d, c(IPSSM_S, AGE_S, "SEXm"), paste("IWG-PM", pn, "continuous IPSS-M"))$test) } }
TT <- bind_rows(TT); HH <- bind_rows(HH); LM <- bind_rows(LM)
write_tbl(TT, "D15_key_conditional_tests.csv"); write_tbl(HH, "D15_key_conditional_HR.csv"); write_tbl(LM, "D15_key_conditional_LunnMcNeil.csv")
for (i in seq_len(nrow(TT))) freeze(sprintf("D15_%s_%s", gsub("[^A-Za-z]", "", TT$population[i]), gsub("[^A-Za-z]", "", TT$variant[i])), TT$csAML_p[i], n = TT$n[i], events = TT$AML[i], subset = paste(TT$population[i], TT$variant[i]), script = S,
  note = sprintf("cs AML class LRT %.2f (%d df) P=%s; FG P=%s; cs death P=%s", TT$csAML_LRT[i], TT$df[i], fmt_p(TT$csAML_p[i]), fmt_p(TT$FG_AML_p[i]), fmt_p(TT$csDeath_p[i])))
print(TT, digits = 3); print(LM[, c("population", "n", "AML", "death_noAML", "interaction_chisq", "interaction_df", "interaction_p")], digits = 3)
print(HH[HH$variant == "primary" & HH$model != "sHR AML", c("population", "model", "term", "HR", "lo", "hi", "p")], digits = 3)
