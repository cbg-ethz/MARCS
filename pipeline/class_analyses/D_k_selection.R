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
# D_k_selection.R — item 8: exact AIC/BIC by k at chi = 0.5 from local/BIC_AIC/totIC.rds and totIC_filtered.rds
# Grid layout as in local/BIC_AIC/BIC.R: output[[x]], x = 1..45, row = k (5..13), column = chi (0.001, 0.5, 1, 2, 3)
suppressPackageStartupMessages(library(jsonlite))
out <- list()
for (f in c("totIC.rds", "totIC_filtered.rds")) {
  s <- readRDS(file.path(file.path(MARCS_ROOT, "data/bic_aic"), f))
  nm <- names(s$output[[1]])
  for (x in seq_along(s$output)) {
    o <- s$output[[x]]; k <- 5 + (x - 1) %% 9; chi <- c(0.001, 0.5, 1, 2, 3)[(x - 1) %/% 9 + 1]
    out[[length(out) + 1]] <- data.frame(file = f, k = k, chi = chi, BIC = if (!is.null(o$testBIC)) o$testBIC else NA, AIC = if (!is.null(o$testAIC)) o$testAIC else NA,
                                         loglik = if (!is.null(o$testLL)) o$testLL else NA)
  }
}
d <- do.call(rbind, out); d <- d[d$chi == 0.5, ]
d <- do.call(rbind, lapply(split(d, d$file), function(z) { z <- z[order(z$k), ]
  z$dBIC_vs_min <- z$BIC - min(z$BIC, na.rm = TRUE); z$dAIC_vs_min <- z$AIC - min(z$AIC, na.rm = TRUE)
  z$AIC_gain_from_previous_k <- c(NA, -diff(z$AIC)); z$BIC_gain_from_previous_k <- c(NA, -diff(z$BIC)); z }))
write.csv(d, file.path(MARCS_ROOT, "pipeline/class_analyses/tables/D_k_selection.csv"), row.names = FALSE)
print(names(readRDS(file.path(MARCS_ROOT, "data/bic_aic/totIC.rds"))$output[[1]])); print(d, digits = 7)
