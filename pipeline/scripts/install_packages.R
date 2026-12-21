#!/usr/bin/env Rscript

cran_packages <- c(
  "BiDAG",
  "clustNet",
  "digest",
  "dplyr",
  "entropy",
  "ggalluvial",
  "ggplot2",
  "ggpubr",
  "ggtext",
  "htmlwidgets",
  "mclust",
  "networkD3",
  "optparse",
  "patchwork",
  "png",
  "readr",
  "reshape2",
  "scales",
  "stringr",
  "survival",
  "survminer",
  "tableone",
  "tidyr",
  "timeROC",
  "webshot"
)

installed <- rownames(installed.packages())
missing <- setdiff(cran_packages, installed)

if (length(missing) > 0) {
  install.packages(missing, repos = "https://cloud.r-project.org")
}

if (!requireNamespace("ipssm", quietly = TRUE)) {
  message("Package 'ipssm' is optional. IPSS-M recalculation is skipped if it is unavailable.")
}

message("Dependency check complete.")
