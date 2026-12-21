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
# B2 — IDH-mutant subgroup: class distribution, KM/log-rank, adjusted Cox, IDH1/IDH2 separately, ELN2022 subset
source(file.path(MARCS_ROOT, "pipeline/core_analyses/00_setup.R"))
source(file.path(MARCS_ROOT, "pipeline/core_analyses/B0_labels_B.R"))
suppressPackageStartupMessages({ library(survminer); library(ggplot2) })
SCRIPT <- "B2_idh_subgroup.R"
b <- function(x) { x <- as.integer(x); x[is.na(x)] <- 0L; x }
master$IDH1 <- b(master$IDH1); master$IDH2 <- b(master$IDH2)
master$IDHmut <- master$IDH1 == 1 | master$IDH2 == 1

idh <- master[master$IDHmut, ]
n_idh <- nrow(idh)
# (i) distribution across classes
dist <- idh %>% count(class, .drop = FALSE) %>% mutate(pct_of_IDH = 100 * n / n_idh,
        n_class = as.integer(table(master$class)[as.character(class)]), pct_of_class = 100 * n / n_class,
        n_IDH1 = as.integer(table(factor(idh$class[idh$IDH1 == 1], levels = CLASS_LEVELS))),
        n_IDH2 = as.integer(table(factor(idh$class[idh$IDH2 == 1], levels = CLASS_LEVELS))),
        n_both = as.integer(table(factor(idh$class[idh$IDH1 == 1 & idh$IDH2 == 1], levels = CLASS_LEVELS))))
write_tbl(dist, "B2_idh_distribution_by_class.csv")
write_tbl(as.data.frame.matrix(table(idh$class, idh$disease3)) %>% tibble::rownames_to_column("class"), "B2_idh_class_by_disease3.csv")
write_tbl(as.data.frame.matrix(table(idh$class, idh$cohort)) %>% tibble::rownames_to_column("class"), "B2_idh_class_by_cohort.csv")
tg_tab <- as.data.frame.matrix(table(idh$class, addNA(idh$TG))); names(tg_tab)[is.na(names(tg_tab)) | names(tg_tab) == ""] <- "NA"; write_tbl(tg_tab %>% tibble::rownames_to_column("class"), "B2_idh_class_by_treatment.csv")

# ---- generic block: KM + log-rank + Cox models for a subset ----------------
run_block <- function(d, tag, ref_class = "oligomutated MDS/AML", min_n = 0) {
  out <- list()
  d$class <- droplevels(d$class)
  # KM summary and log-rank (all classes present)
  km <- km_summary(d, "class"); km$subset <- tag
  out$km <- km
  lr_all <- logrank(d, "class"); lr_all$subset <- tag; lr_all$scope <- "all classes present"
  lr_20 <- logrank(d, "class", min_n = 20); lr_20$subset <- tag; lr_20$scope <- "classes with n>=20"
  out$lr <- rbind(lr_all, lr_20)
  # Cox models. Reference = the largest class in the subset unless specified
  d$class <- relevel(d$class, ref = ref_class)
  d$cohort <- droplevels(d$cohort)
  models <- c(unadj = "class",
              adj_age_dis_coh = "class + AGE + disease3 + cohort",
              adj_age_aml_coh = "class + AGE + aml2 + cohort",
              adj_age_dis_coh_tg = "class + AGE + disease3 + cohort + TG")
  res <- do.call(rbind, lapply(names(models), function(m) {
    rhs <- models[[m]]; vars <- all.vars(as.formula(paste("~", rhs)))
    dd <- d[complete.cases(d[, vars, drop = FALSE]), ]
    for (v in vars) if (is.factor(dd[[v]])) dd[[v]] <- droplevels(dd[[v]])
    # drop covariates that are constant in this subset (e.g. disease3 within an AML-only set)
    const <- vars[sapply(vars, function(v) is.factor(dd[[v]]) && nlevels(dd[[v]]) < 2)]
    if (length(const)) { vars <- setdiff(vars, const); rhs <- paste(vars, collapse = " + ") }
    base_rhs <- sub("^class \\+ ", "", rhs)
    f1 <- coxph(as.formula(paste("Surv(OS_YEARS, OS_STATUS) ~", rhs)), data = dd, ties = "efron")
    if (base_rhs != "class") {
      f0 <- coxph(as.formula(paste("Surv(OS_YEARS, OS_STATUS) ~", base_rhs)), data = dd, ties = "efron")
      lr <- 2 * (f1$loglik[2] - f0$loglik[2]); dfd <- length(coef(f1)) - length(coef(f0))
    } else { lr <- 2 * (f1$loglik[2] - f1$loglik[1]); dfd <- length(coef(f1)) }
    # also Wald for class
    w <- try(anova(f1), silent = TRUE)
    hr <- summary(f1)$conf.int; co <- summary(f1)$coefficients
    cls_rows <- grep("^class", rownames(hr))
    data.frame(subset = tag, model = m, rhs = rhs, n = f1$n, events = f1$nevent,
               LRT_class_chisq = lr, LRT_class_df = dfd, LRT_class_p = pchisq(lr, dfd, lower.tail = FALSE),
               c_index = concordance(f1)$concordance,
               term = rownames(hr)[cls_rows], HR = hr[cls_rows, 1], HR_lo = hr[cls_rows, 3], HR_hi = hr[cls_rows, 4], p = co[cls_rows, 5],
               ref = ref_class, stringsAsFactors = FALSE)
  }))
  out$cox <- res
  # PH check for the primary adjusted model
  vars <- c("class","AGE","disease3","cohort"); dd <- d[complete.cases(d[, vars]), ]; for (v in vars) if (is.factor(dd[[v]])) dd[[v]] <- droplevels(dd[[v]])
  vars <- vars[!sapply(vars, function(v) is.factor(dd[[v]]) && nlevels(dd[[v]]) < 2)]
  f <- coxph(as.formula(paste("Surv(OS_YEARS, OS_STATUS) ~", paste(vars, collapse = " + "))), data = dd, ties = "efron")
  out$ph <- ph_check(f, paste0(tag, ": class + AGE + disease3 + cohort"))
  out
}

blocks <- list(IDH_any = run_block(idh, "IDH1 or IDH2 (n=all)"))
if (sum(idh$IDH1 == 1) >= 200) blocks$IDH1 <- run_block(idh[idh$IDH1 == 1, ], "IDH1-mutant")
if (sum(idh$IDH2 == 1) >= 200) blocks$IDH2 <- run_block(idh[idh$IDH2 == 1, ], "IDH2-mutant")
# ELN2022-evaluable AML subset (S6 definition, n=3,217 overall): class + ELN2022
eln <- idh[!is.na(idh$eln2022_s6), ]
blocks$IDH_ELN <- run_block(eln, "IDH-mutant within ELN2022-evaluable AML (S6 set)", ref_class = "NPM1-mutant AML")
# additional model: class + ELN2022 (+ age, cohort) within the ELN set
eln$class <- droplevels(relevel(eln$class, ref = "NPM1-mutant AML")); eln$cohort <- droplevels(eln$cohort)
f_e0 <- coxph(Surv(OS_YEARS, OS_STATUS) ~ eln2022_s6 + AGE + cohort, data = eln, ties = "efron")
f_e1 <- coxph(Surv(OS_YEARS, OS_STATUS) ~ eln2022_s6 + AGE + cohort + class, data = eln, ties = "efron")
f_e2 <- coxph(Surv(OS_YEARS, OS_STATUS) ~ AGE + cohort + class, data = eln, ties = "efron")
f_e3 <- coxph(Surv(OS_YEARS, OS_STATUS) ~ AGE + cohort + class + eln2022_s6, data = eln, ties = "efron")
eln_lrt <- data.frame(subset = "IDH-mutant, ELN2022-evaluable AML",
  comparison = c("ELN2022+age+cohort -> + class", "class+age+cohort -> + ELN2022"),
  n = c(f_e1$n, f_e3$n), events = c(f_e1$nevent, f_e3$nevent),
  chisq = c(2 * (f_e1$loglik[2] - f_e0$loglik[2]), 2 * (f_e3$loglik[2] - f_e2$loglik[2])),
  df = c(length(coef(f_e1)) - length(coef(f_e0)), length(coef(f_e3)) - length(coef(f_e2))))
eln_lrt$p <- pchisq(eln_lrt$chisq, eln_lrt$df, lower.tail = FALSE)
eln_lrt$c_base <- c(concordance(f_e0)$concordance, concordance(f_e2)$concordance)
eln_lrt$c_ext <- c(concordance(f_e1)$concordance, concordance(f_e3)$concordance)
eln_lrt$delta_AIC <- c(AIC(f_e0) - AIC(f_e1), AIC(f_e2) - AIC(f_e3))
write_tbl(eln_lrt, "B2_idh_eln2022_lrt.csv")
write_tbl(as.data.frame.matrix(table(eln$class, eln$eln2022_s6)) %>% tibble::rownames_to_column("class"), "B2_idh_eln_class_by_eln2022.csv")

write_tbl(do.call(rbind, lapply(blocks, `[[`, "km")), "B2_idh_km_summary.csv")
write_tbl(do.call(rbind, lapply(blocks, `[[`, "lr")), "B2_idh_logrank.csv")
write_tbl(do.call(rbind, lapply(blocks, `[[`, "cox")), "B2_idh_cox_hr.csv")
write_tbl(do.call(rbind, lapply(blocks, `[[`, "ph")), "B2_idh_ph_check.csv")
cox_sum <- do.call(rbind, lapply(blocks, `[[`, "cox")) %>% distinct(subset, model, rhs, n, events, LRT_class_chisq, LRT_class_df, LRT_class_p, c_index)
write_tbl(cox_sum, "B2_idh_cox_class_LRT_summary.csv")

# ---- KM figure with risk table (IDH any; classes with n>=20 shown; P on all) ----
km_fig <- function(d, title, file, min_n = 20) {
  keep <- names(which(table(d$class) >= min_n))
  dd <- d[d$class %in% keep, ]; dd$class <- droplevels(dd$class)
  p_all <- logrank(d, "class")$p; p_shown <- logrank(dd, "class")$p
  fit <- survfit(Surv(OS_YEARS, OS_STATUS) ~ class, data = dd)
  g <- ggsurvplot(fit, data = dd, risk.table = TRUE, pval = sprintf("log-rank P = %s (shown classes); P = %s (all %d classes)", fmt_p(p_shown), fmt_p(p_all), nlevels(droplevels(d$class))),
                  pval.size = 3.2, xlim = c(0, 10), break.time.by = 1, palette = unname(CLASS_PALETTE[levels(dd$class)]),
                  legend.labs = unname(CLASS_SHORT[levels(dd$class)]), legend.title = "MARCS class",
                  title = sprintf("%s (n = %d; classes with n >= %d shown)", title, nrow(d), min_n), xlab = "Years", risk.table.height = 0.33, risk.table.fontsize = 3,
                  ggtheme = theme_classic(base_size = 10))
  g$table <- g$table + theme(axis.text.y = element_blank())
  png(file.path(PATHS$figures, paste0(file, ".png")), width = 9, height = 8, units = "in", res = 300); print(g); dev.off()
  pdf(file.path(PATHS$figures, paste0(file, ".pdf")), width = 9, height = 8); print(g); dev.off()
}
km_fig(idh, "OS by MARCS class among IDH1/2-mutant patients", "B2_KM_IDH_any_by_class")
if (!is.null(blocks$IDH1)) km_fig(idh[idh$IDH1 == 1, ], "OS by MARCS class among IDH1-mutant patients", "B2_KM_IDH1_by_class")
if (!is.null(blocks$IDH2)) km_fig(idh[idh$IDH2 == 1, ], "OS by MARCS class among IDH2-mutant patients", "B2_KM_IDH2_by_class")

# ---- freeze ----
freeze("B2_IDH_n", n_idh, n = n_idh, events = sum(idh$OS_STATUS), subset = "IDH1 and/or IDH2 mutated", script = SCRIPT)
freeze("B2_IDH1_n", sum(idh$IDH1 == 1), subset = "IDH1", script = SCRIPT); freeze("B2_IDH2_n", sum(idh$IDH2 == 1), subset = "IDH2", script = SCRIPT)
freeze("B2_IDH_both_n", sum(idh$IDH1 == 1 & idh$IDH2 == 1), subset = "IDH1 and IDH2", script = SCRIPT)
for (nm in names(blocks)) {
  lr <- blocks[[nm]]$lr; cx <- blocks[[nm]]$cox
  freeze(paste0("B2_", nm, "_logrank_p_all"), lr$p[1], n = lr$n[1], events = lr$events[1], subset = lr$subset[1], script = SCRIPT, note = paste0(lr$k[1], " classes"))
  for (m in unique(cx$model)) { r <- cx[cx$model == m, ][1, ]
    freeze(paste0("B2_", nm, "_cox_", m, "_LRT_p"), r$LRT_class_p, n = r$n, events = r$events, subset = r$subset, script = SCRIPT, note = sprintf("chisq=%.2f df=%d; model: %s", r$LRT_class_chisq, r$LRT_class_df, r$rhs)) }
}
freeze("B2_IDH_ELN_class_added_to_ELN2022_p", eln_lrt$p[1], n = eln_lrt$n[1], events = eln_lrt$events[1], subset = eln_lrt$subset[1], script = SCRIPT, note = sprintf("chisq=%.2f df=%d", eln_lrt$chisq[1], eln_lrt$df[1]))
freeze("B2_IDH_ELN_ELN2022_added_to_class_p", eln_lrt$p[2], n = eln_lrt$n[2], events = eln_lrt$events[2], subset = eln_lrt$subset[2], script = SCRIPT, note = sprintf("chisq=%.2f df=%d", eln_lrt$chisq[2], eln_lrt$df[2]))
message("B2 done"); print(dist); print(do.call(rbind, lapply(blocks, `[[`, "lr"))); print(cox_sum); print(eln_lrt)
