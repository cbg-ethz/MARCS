#!/usr/bin/env Rscript
# ============================================================================
# MARCS v3 refits — step 0: build the model input from the INITIAL data.
#
# Rebuilds, from the raw release matrix, the two files the refit jobs read:
#   data/marcs_input_7180.csv            7,180 x (ID + 50 features), AGE and SEX last
#   data/cohort_and_published_class.csv  ID, cohort, published class (k = 9 fit)
#
# The column selection reproduces the published fit exactly
# (run_mar26/marcs_k9/cluster_script.R): every column of the raw matrix is kept
# except ID, the two survival columns, the four classification columns,
# IPSSR_ELN (absent in this release) and t(15;17) (APL excluded a priori).
#
# Verification performed and written to data/BUILD_LOG.txt:
#   1. 7,180 rows, 50 features, AGE and SEX in the last two positions
#   2. the matrix is identical to marcs_9k.rds$data (the published fit's input)
#   3. the DiagCorrected release gives an identical model matrix (the corrections
#      touch only WHO_2016 / WHO_2022 / ICC, all of which are dropped)
#   4. if the previously committed CSVs are present, byte-level comparison
#
# usage:  Rscript --vanilla 00_build_input.R
# ============================================================================
get_base <- function() {                       # MARCS_BASE, else the script's own folder, else cwd
  b <- Sys.getenv("MARCS_BASE")
  if (nzchar(b)) return(b)
  a <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(a)) return(dirname(normalizePath(sub("^--file=", "", a[1]))))
  getwd()
}
base <- get_base()
D <- file.path(base, "data"); R <- file.path(D, "raw")
log <- c(sprintf("00_build_input.R  %s", format(Sys.time(), "%Y-%m-%dT%H:%M:%S%z")), sprintf("base: %s", base), "")
say <- function(...) { m <- sprintf(...); cat(m, "\n"); log <<- c(log, m) }

RAW  <- file.path(R, "undivided_binary_only_matrix_8k_filtered.csv")
RAWD <- file.path(R, "undivided_binary_only_matrix_8k_filtered_DiagCorrected.csv")
FIT  <- file.path(D, "marcs_9k.rds")
stopifnot("raw release matrix not found" = file.exists(RAW))

DROP <- c("ID", "OS", "OS_STATUS", "IPSSR_ELN", "WHO_2016", "WHO_2022",
          "ICC", "ELN2022_IPSSM", "t(15;17)")

build <- function(path) {                      # check.names = TRUE, as the published run
  a <- read.csv(path, stringsAsFactors = FALSE)
  idx <- match(make.names(DROP), names(a)); idx <- idx[!is.na(idx)]
  list(ids = a$ID, X = a[, -idx, drop = FALSE], dropped = names(a)[idx])
}

b <- build(RAW)
X <- b$X; ids <- b$ids
say("raw matrix      : %s", basename(RAW))
say("dropped columns : %s", paste(b$dropped, collapse = ", "))
say("model matrix    : %d patients x %d features", nrow(X), ncol(X))
say("last two columns: %s", paste(tail(colnames(X), 2), collapse = ", "))

# --- check 1 -----------------------------------------------------------------
stopifnot(nrow(X) == 7180, ncol(X) == 50,
          identical(tail(colnames(X), 2), c("AGE", "SEX")),
          !anyDuplicated(ids), !anyNA(X))
say("check 1 OK      : 7,180 x 50, AGE/SEX last, no NA, no duplicate ID")

# --- check 3 (DiagCorrected equivalence) -------------------------------------
if (file.exists(RAWD)) {
  d <- build(RAWD)
  same <- identical(d$ids, ids) && isTRUE(all.equal(d$X, X, check.attributes = FALSE))
  say("check 3 %s : DiagCorrected release gives %s model matrix",
      if (same) "OK     " else "FAILED ", if (same) "an identical" else "a DIFFERENT")
  if (!same) stop("the two raw releases disagree on a column the model uses")
} else say("check 3 skipped : %s not present", basename(RAWD))

# --- check 2 (published fit input) + published class -------------------------
pub <- NULL
if (file.exists(FIT)) {
  fit <- readRDS(FIT)
  Xp <- as.data.frame(fit$data)
  ok <- isTRUE(all.equal(X, Xp, check.attributes = FALSE)) && identical(colnames(X), colnames(Xp))
  say("check 2 %s : matrix %s marcs_9k.rds$data (%d x %d)",
      if (ok) "OK     " else "FAILED ", if (ok) "==" else "!=", nrow(Xp), ncol(Xp))
  if (!ok) stop("the rebuilt matrix is not the published fit's input")
  pub <- as.integer(fit$clustermembership)
  nm <- names(fit$clustermembership)
  if (!is.null(nm) && !identical(nm, ids)) {
    stopifnot(all(ids %in% nm)); pub <- pub[match(ids, nm)]
    say("note            : class vector reordered to the raw-matrix ID order")
  }
  say("published classes: k = %d, sizes %s", length(unique(pub)),
      paste(as.vector(table(pub)), collapse = "/"))
} else {
  say("check 2 skipped : %s not present -- published class taken from the committed CSV", basename(FIT))
}

# --- cohort ------------------------------------------------------------------
# Cohort from the ID namespace of the three releases:
#   PD*    Tazi (NCRI-UK / Delphi AML)      CCF_*  Kewan (Cleveland Clinic)
#   E-H-* / I-H-*  IWG-PM (Bernard MDS)
cohort <- ifelse(grepl("^PD", ids), "Tazi",
          ifelse(grepl("^CCF_", ids), "Kewan",
          ifelse(grepl("^[EI]-H-", ids), "IWGPM", NA_character_)))
stopifnot("unrecognised ID namespace" = !anyNA(cohort))
say("cohorts         : %s", paste(sprintf("%s %d", names(table(cohort)), table(cohort)), collapse = " / "))

OLD_C <- file.path(D, "cohort_and_published_class.csv")
if (is.null(pub)) {
  stopifnot("no marcs_9k.rds and no committed class file" = file.exists(OLD_C))
  o <- read.csv(OLD_C, stringsAsFactors = FALSE)
  pub <- o$published_class[match(ids, o$ID)]; stopifnot(!anyNA(pub))
}

# --- write -------------------------------------------------------------------
out_X <- file.path(D, "marcs_input_7180.csv")
out_C <- OLD_C
prev <- lapply(c(out_X, out_C), function(f) if (file.exists(f)) tools::md5sum(f) else NA)

write.csv(cbind(ID = ids, X), out_X, row.names = FALSE)
write.csv(data.frame(ID = ids, cohort = cohort, published_class = pub), out_C, row.names = FALSE)

# --- check 4 -----------------------------------------------------------------
for (i in seq_along(c(out_X, out_C))) {
  f <- c(out_X, out_C)[i]
  if (!is.na(prev[[i]])) say("check 4         : %-34s %s", basename(f),
      if (identical(unname(prev[[i]]), unname(tools::md5sum(f)))) "byte-identical to the committed file" else "CHANGED vs the committed file")
}
say("")
say("md5 %s  %s", tools::md5sum(out_X), basename(out_X))
say("md5 %s  %s", tools::md5sum(out_C), basename(out_C))
say("md5 %s  %s", tools::md5sum(RAW), basename(RAW))
writeLines(c(log, "", capture.output(sessionInfo())), file.path(D, "BUILD_LOG.txt"))
cat("\nwritten:", out_X, "\n        ", out_C, "\n         data/BUILD_LOG.txt\n")
