#!/usr/bin/env Rscript
# 01_build_input_noGenAML.R — learning input WITHOUT the 1,683 patients with a WHO 2022 AML entity that needs no blast
# threshold (NPM1, RUNX1::RUNX1T1, CBFB::MYH11, KMT2A, MECOM, DEK::NUP214; frozen v3 WHO 2022 labels).
# Uses the published learning matrix itself (marcs_9k.rds $data), so the input is exactly what the frozen fit saw.
# Row identity: IDs from data/marcs_input_7180.csv, verified by checking that the frozen memberships in that row order
# equal the published class numbers (frozen_labels_7180.csv). Constant columns after exclusion are dropped and logged.
# Layout on Euler:  <marcs>/euler_refit_noGenAML/ (this folder)  and  <marcs>/pipeline/class_learning/ (published refit base)
# Usage: cd <marcs>/euler_refit_noGenAML && Rscript --vanilla 01_build_input_noGenAML.R
HERE <- normalizePath(Sys.getenv("NOGEN_HERE", getwd()))
BASE <- normalizePath(Sys.getenv("MARCS_REFIT_BASE", file.path(HERE, "..", "..", "..", "pipeline", "class_learning")))
model <- readRDS(file.path(BASE, "data/marcs_9k.rds"))
D <- as.matrix(model$data); stopifnot(nrow(D) == 7180)
inp <- read.csv(file.path(BASE, "data/marcs_input_7180.csv"), check.names = FALSE, stringsAsFactors = FALSE)
stopifnot(nrow(inp) == 7180, !anyDuplicated(inp$ID))
fro <- read.csv(file.path(HERE, "frozen_labels_7180.csv"), stringsAsFactors = FALSE)
ids <- inp$ID
ok_order <- identical(as.integer(model$clustermembership), as.integer(fro$ClusterNum[match(ids, fro$ID)]))
# second check: the shared feature columns of the input csv equal the model data in this order
shared <- intersect(colnames(D), names(inp))
ok_values <- length(shared) > 0 && isTRUE(all.equal(unname(D[, shared]), unname(as.matrix(inp[, shared])), check.attributes = FALSE))
cat("row order verified by published memberships:", ok_order, "| feature values identical on", length(shared), "shared columns:", ok_values, "\n")
if (!ok_order) stop("Row order of marcs_9k$data could not be matched to marcs_input_7180.csv IDs; stop and check before fitting.")
ex <- read.csv(file.path(HERE, "exclude_genetically_defined_AML_1683.csv"), stringsAsFactors = FALSE)
stopifnot(all(ex$ID %in% ids))
keep <- !ids %in% ex$ID
X0 <- D[keep, , drop = FALSE]; rownames(X0) <- ids[keep]
const <- colnames(X0)[apply(X0, 2, function(v) length(unique(v[!is.na(v)])) <= 1)]
X0 <- X0[, setdiff(colnames(X0), const), drop = FALSE]
dir.create(file.path(HERE, "data"), showWarnings = FALSE)
Xe <- D[!keep, , drop = FALSE]; rownames(Xe) <- ids[!keep]
saveRDS(list(X = X0, ids = rownames(X0), dropped_constant = const, excluded = ex$ID, X_excluded_full = Xe), file.path(HERE, "data/input_noGenAML.rds"))
writeLines(c(sprintf("retained patients: %d (excluded %d)", nrow(X0), sum(!keep)), sprintf("features: %d of %d", ncol(X0), ncol(D)),
             paste("dropped constant features:", if (length(const)) paste(const, collapse = ", ") else "none"),
             paste("row order verified:", ok_order, "| values identical:", ok_values)), file.path(HERE, "data/input_log.txt"))
cat(readLines(file.path(HERE, "data/input_log.txt")), sep = "\n")
