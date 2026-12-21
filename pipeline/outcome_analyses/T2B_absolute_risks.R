# Paths resolved relative to MARCS_ROOT (repository root).
MARCS_ROOT <- Sys.getenv("MARCS_ROOT", unset = "")
if (!nzchar(MARCS_ROOT)) {
  wd <- normalizePath(getwd(), mustWork=TRUE)
  while (!file.exists(file.path(wd,"MARCS_REPOSITORY")) && dirname(wd)!=wd) wd <- dirname(wd)
  if (!file.exists(file.path(wd,"MARCS_REPOSITORY"))) stop("Run from code_github or set MARCS_ROOT")
  MARCS_ROOT <- wd
}
MARCS_ROOT <- normalizePath(MARCS_ROOT, mustWork=TRUE)
# T2B_absolute_risks.R — Table 2B (main): events and absolute 5-year first-event risks by class, IWG-PM (n = 2,281), Aalen-Johansen
suppressPackageStartupMessages(library(survival))
ROOT <- MARCS_ROOT; REV <- file.path(MARCS_ROOT,"pipeline/outcome_outputs")
f <- file.path(MARCS_ROOT, "data/curated/MARCS_master_patient_table_7180.csv")
m <- read.csv(f, check.names = FALSE); w <- m[grepl("^(E|I)-H-", m$ID), ]; stopifnot(nrow(w) == 2281)
w$cr_status <- ifelse(w$PFS_STATUS == 1, 1L, ifelse(w$LFS_STATUS == 1, 2L, 0L)); w$cr_time <- ifelse(w$PFS_STATUS == 1, w$PFS_YEARS, w$LFS_YEARS)
w$tx <- w$transplant_ipssm_input %in% 1
ORD <- c("TP53-complex", "RUNX1/BCOR high-blast", "spliceosome–chromatin myelodysplasia-related", "U2AF1/ASXL1 dysplastic", "NPM1-mutant AML",
         "oligomutated MDS/AML", "rearrangement-defined AML", "low-blast myelodysplastic/CMML-like", "SF3B1-dominant low-blast MDS")
f1 <- function(x, l, h) sprintf("%.1f (%.1f–%.1f)", 100 * x, 100 * l, 100 * h)
rows <- lapply(ORD, function(cl) { s <- w[w$MARCS_class == cl, ]
  r <- data.frame(class = cl, n = nrow(s), hsct = sum(s$tx), hsct_pct = 100 * mean(s$tx), aml = sum(s$cr_status == 1), death = sum(s$cr_status == 2), cif_aml = NA, cif_death = NA, alive = NA)
  if (nrow(s) >= 40) { sf <- survfit(Surv(s$cr_time, factor(s$cr_status, 0:2, c("c", "AML", "death"))) ~ 1); ss <- summary(sf, times = 5, extend = TRUE)
    j1 <- match("AML", sf$states); j2 <- match("death", sf$states)
    r$cif_aml <- f1(ss$pstate[, j1], ss$lower[, j1], ss$upper[, j1]); r$cif_death <- f1(ss$pstate[, j2], ss$lower[, j2], ss$upper[, j2])
    r$alive <- sprintf("%.1f", 100 * (1 - ss$pstate[, j1] - ss$pstate[, j2])); r$p_aml <- ss$pstate[, j1]; r$p_death <- ss$pstate[, j2] }
  r })
t2 <- do.call(rbind, lapply(rows, function(r) { for (k in c("p_aml", "p_death")) if (is.null(r[[k]])) r[[k]] <- NA; r }))
write.csv(t2, file.path(REV, "tables_out/T2B_absolute_risks.csv"), row.names = FALSE); print(t2[, c("class", "n", "hsct", "aml", "death", "cif_aml", "cif_death", "alive")])
