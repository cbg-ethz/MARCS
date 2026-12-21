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
# A2b — adds iid (Blanche) 95% CIs for the Uno AUC of the AML/ELN2022 n=3,217 models
# (skipped in A2 because timeROC's iid step takes ~3 min per model at this n).
source(file.path(MARCS_ROOT, "pipeline/core_analyses/00_setup.R"))
suppressPackageStartupMessages(library(timeROC))
d <- subsets$aml_eln2022_s6; d$score <- droplevels(d$eln2022_s6); d$class <- droplevels(d$class)
auc <- read.csv(file.path(PATHS$tables, "A2_timeROC_AUC.csv"), stringsAsFactors = FALSE)
for (m in c("score", "class", "score + class")) {
  fit <- coxph(as.formula(paste("Surv(OS_YEARS, OS_STATUS) ~", m)), data = d, ties = "efron")
  lp <- predict(fit, type = "lp")
  tr <- timeROC(T = d$OS_YEARS, delta = d$OS_STATUS, marker = lp, cause = 1, weighting = "marginal", times = c(1, 2, 5), iid = TRUE)
  ci <- confint(tr, level = 0.95)$CI_AUC / 100
  idx <- which(auc$key == "AML_ELN2022_3217" & auc$model == m)
  auc$AUC_lo[idx] <- ci[, 1]; auc$AUC_hi[idx] <- ci[, 2]; auc$se[idx] <- as.numeric(tr$inference$vect_sd_1); auc$iid[idx] <- TRUE
  message(m, " done")
}
write.csv(auc, file.path(PATHS$tables, "A2_timeROC_AUC.csv"), row.names = FALSE)
a <- auc[auc$key == "AML_ELN2022_3217", ]
for (i in seq_len(nrow(a))) freeze(sprintf("AV_AML_ELN2022_AUC_%s_%gy", gsub("[^a-z]", "", a$model[i]), a$time_years[i]), a$AUC[i], n = a$n[i], script = "A2b_timeROC_iid_3217.R", note = sprintf("Uno IPCW AUC; 95%% CI %.4f-%.4f", a$AUC_lo[i], a$AUC_hi[i]))
message("A2b done")
