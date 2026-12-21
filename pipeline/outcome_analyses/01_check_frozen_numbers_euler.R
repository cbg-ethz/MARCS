# Paths resolved relative to MARCS_ROOT (repository root).
MARCS_ROOT <- Sys.getenv("MARCS_ROOT", unset = "")
if (!nzchar(MARCS_ROOT)) {
  wd <- normalizePath(getwd(), mustWork=TRUE)
  while (!file.exists(file.path(wd,"MARCS_REPOSITORY")) && dirname(wd)!=wd) wd <- dirname(wd)
  if (!file.exists(file.path(wd,"MARCS_REPOSITORY"))) stop("Run from code_github or set MARCS_ROOT")
  MARCS_ROOT <- wd
}
MARCS_ROOT <- normalizePath(MARCS_ROOT, mustWork=TRUE)
# Checks the manuscript's Table 1 / Table 2A numbers that are derivable from the
# refit bundle on Euler (raw release matrix + published k=9 classes). Read-only.
suppressPackageStartupMessages(library(survival))
b <- file.path(MARCS_ROOT, "pipeline/class_learning/data")
raw <- read.csv(file.path(b, "raw/undivided_binary_only_matrix_8k_filtered.csv"), check.names = FALSE)
cl  <- read.csv(file.path(b, "cohort_and_published_class.csv"))
cat("cohort_and_published_class columns:", names(cl), "\n")
d <- merge(raw[, c("ID","OS","OS_STATUS","AGE","SEX","BM_BLASTS","HB","PLT","WBC")], cl, by = "ID")
cat("n merged:", nrow(d), "\n"); print(summary(d$OS)); print(table(d$OS_STATUS, useNA="ifany")); print(table(d$SEX, useNA="ifany"))
cls <- grep("class", names(cl), value = TRUE)[1]; coh <- grep("cohort", names(cl), value = TRUE)[1]
d$class <- d[[cls]]; d$cohort <- d[[coh]]
cat("\n-- class sizes\n"); print(table(d$class))
cat("\n-- deaths by cohort / total\n"); print(tapply(d$OS_STATUS, d$cohort, sum)); print(sum(d$OS_STATUS))
cat("\n-- deaths by class\n"); print(tapply(d$OS_STATUS, d$class, sum))
cat("\n-- age (as coded in matrix) by cohort\n"); print(tapply(d$AGE, d$cohort, function(x) table(x)))
fit <- survfit(Surv(OS, OS_STATUS) ~ class, d)
cat("\n-- median OS by class (units of OS column)\n"); print(summary(fit)$table[, c("records","events","median","0.95LCL","0.95UCL")])
lr <- survdiff(Surv(OS, OS_STATUS) ~ class, d); cat("\nlog-rank chi2:", round(lr$chisq, 1), "\n")
rev <- survfit(Surv(OS, 1 - OS_STATUS) ~ cohort, d); cat("\n-- reverse-KM median follow-up by cohort\n"); print(summary(rev)$table[, "median"])
cat("overall:", summary(survfit(Surv(OS, 1 - OS_STATUS) ~ 1, d))$table["median"], "\n")
# RMST: OS unit detection — months if max > 60
tau_scale <- if (max(d$OS, na.rm = TRUE) > 60) 12 else 1
for (tau in c(2, 5)) { r <- summary(fit, rmean = tau * tau_scale)$table[, "rmean"] / tau_scale
  cat("\n-- RMST to", tau, "years\n"); print(round(r, 2)) }
cx <- coxph(Surv(OS, OS_STATUS) ~ relevel(factor(class), ref = names(which.max(tapply(d$OS_STATUS/1, d$class, mean)))), d)
cat("\n-- PH test global\n"); print(cox.zph(cx)$table["GLOBAL", ])
