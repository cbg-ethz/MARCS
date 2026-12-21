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
# D1_compare_6nov_v3.R — which 6 Nov output tables change under labels v3 (cell-level diff)
suppressPackageStartupMessages({ library(readr); library(dplyr) })
o <- file.path(MARCS_ROOT, "pipeline/label_analyses/tables"); n <- file.path(MARCS_ROOT, "pipeline/class_analyses/tables")
fs <- list.files(o, pattern = "^C[0-5]b?_.*csv$")
res <- lapply(fs, function(f) {
  g <- file.path(n, paste0("v3_", f)); if (!file.exists(g)) return(data.frame(table = f, status = "no v3 counterpart", n_cells_diff = NA, rows_old = NA, rows_new = NA))
  a <- suppressMessages(read_csv(file.path(o, f), show_col_types = FALSE, guess_max = 1e5)); b <- suppressMessages(read_csv(g, show_col_types = FALSE, guess_max = 1e5))
  if (!identical(dim(a), dim(b)) || !identical(names(a), names(b))) return(data.frame(table = f, status = "shape/columns differ", n_cells_diff = NA, rows_old = nrow(a), rows_new = nrow(b)))
  d <- 0; for (j in seq_along(a)) { x <- a[[j]]; y <- b[[j]]
    if (is.numeric(x) && is.numeric(y)) d <- d + sum(!((is.na(x) & is.na(y)) | (!is.na(x) & !is.na(y) & abs(x - y) <= 1e-9 * pmax(1, abs(x)))))
    else d <- d + sum(!((is.na(x) & is.na(y)) | (!is.na(x) & !is.na(y) & as.character(x) == as.character(y)))) }
  data.frame(table = f, status = ifelse(d == 0, "identical", "values differ"), n_cells_diff = d, rows_old = nrow(a), rows_new = nrow(b)) })
R <- bind_rows(res); write_csv(R, file.path(n, "D1_6nov_vs_v3_table_diff.csv")); print(as.data.frame(R))
