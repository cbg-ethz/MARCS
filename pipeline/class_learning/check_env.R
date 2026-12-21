#!/usr/bin/env Rscript
# ============================================================================
# Preflight on Euler. Run this ONCE after copying the bundle, before launching.
# Checks the R environment against the published fit, the data files and the
# five configurations. Exits non-zero if anything would make the jobs fail or
# make the refits non-comparable to the published fit.
#   usage: Rscript --vanilla check_env.R
# ============================================================================
base <- Sys.getenv("MARCS_BASE", getwd())
fail <- 0L
ok <- function(cond, msg, hard = TRUE) {
  cat(sprintf("[%s] %s\n", if (cond) " OK " else if (hard) "FAIL" else "WARN", msg))
  if (!cond && hard) fail <<- fail + 1L
}
cat("MARCS v3 refits — preflight\nbase:", base, "\n\n")

cat("-- R and packages --\n")
cat("R", paste0(R.version$major, ".", R.version$minor), "\n")
for (p in c("clustNet", "BiDAG")) {
  has <- requireNamespace(p, quietly = TRUE)
  ok(has, sprintf("%s installed", p))
  if (has) cat("    version:", as.character(packageVersion(p)), "\n")
}
# the published fit used clustNet 1.2.0 / BiDAG 2.1.4; a different version is not
# fatal but must be reported in the Methods, so it is a warning, not a failure
if (requireNamespace("clustNet", quietly = TRUE))
  ok(as.character(packageVersion("clustNet")) == "1.2.0",
     "clustNet version matches the published fit (1.2.0)", hard = FALSE)
if (requireNamespace("BiDAG", quietly = TRUE))
  ok(as.character(packageVersion("BiDAG")) == "2.1.4",
     "BiDAG version matches the published fit (2.1.4)", hard = FALSE)

cat("\n-- files --\n")
for (f in c("_common.R", "cluster_script.R", "collect_best.R", "prepare_launcher.sh",
            "data/marcs_input_7180.csv", "data/cohort_and_published_class.csv"))
  ok(file.exists(file.path(base, f)), f)
if (fail) { cat("\n", fail, "failure(s); stopping before the data checks\n"); quit(save = "no", status = 1) }

cat("\n-- data --\n")
X   <- read.csv(file.path(base, "data", "marcs_input_7180.csv"), stringsAsFactors = FALSE)
coh <- read.csv(file.path(base, "data", "cohort_and_published_class.csv"), stringsAsFactors = FALSE)
ok(nrow(X) == 7180 && ncol(X) == 51, sprintf("input is 7,180 x 51 (ID + 50 features) [%d x %d]", nrow(X), ncol(X)))
ok(identical(X$ID, coh$ID), "the two data files are in the same ID order")
ok(identical(tail(colnames(X), 2), c("AGE", "SEX")), "AGE and SEX are the last two columns (n_bg = 2)")
ok(!anyNA(X), "no missing value in the input")
ok(!anyDuplicated(X$ID), "no duplicate ID")
tb <- table(coh$cohort)
ok(identical(as.vector(tb[c("IWGPM", "Kewan", "Tazi")]), c(2281L, 1357L, 3542L)),
   sprintf("cohort sizes Tazi 3,542 / IWGPM 2,281 / Kewan 1,357 [%s]",
           paste(sprintf("%s %d", names(tb), as.vector(tb)), collapse = " / ")))
ok(identical(sort(unique(coh$published_class)), 1:9), "published classes are 1..9")

cat("\n-- configurations --\n")
for (cfg in c("LOCO_Tazi", "LOCO_IWGPM", "LOCO_Kewan", "NOBLAST", "REPRO")) {
  n <- switch(cfg, LOCO_Tazi = sum(coh$cohort != "Tazi"), LOCO_IWGPM = sum(coh$cohort != "IWGPM"),
                   LOCO_Kewan = sum(coh$cohort != "Kewan"), nrow(coh))
  p <- ncol(X) - 1L - (cfg == "NOBLAST")
  exp_n <- switch(cfg, LOCO_Tazi = 3638L, LOCO_IWGPM = 4899L, LOCO_Kewan = 5823L, 7180L)
  exp_p <- if (cfg == "NOBLAST") 49L else 50L
  ok(n == exp_n && p == exp_p, sprintf("%-11s n = %d, features = %d", cfg, n, p))
}

cat("\n-- writable output paths --\n")
for (d in c("euler_results", "logs", "return")) {
  dir.create(file.path(base, d), showWarnings = FALSE, recursive = TRUE)
  ok(dir.exists(file.path(base, d)) && file.access(file.path(base, d), 2) == 0, sprintf("%s/ writable", d))
}

cat("\n", if (fail) sprintf("%d FAILURE(S) — do not launch\n", fail) else "all checks passed — ready to launch\n", sep = "")
quit(save = "no", status = if (fail) 1L else 0L)
