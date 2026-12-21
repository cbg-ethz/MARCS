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
# Supplementary Figure S10 (published numbering; working S18/S20) — OS, LFS and CIF of AML by class within treatment groups, IWG-PM (exploratory).
# Treatment = Table-1 coding (master$TG). Display rule: classes with <20 patients in a panel not drawn or tested.
# Output directory follows MARCS_FIG6 ("main" or "supp"), because the figure may move to the supplement.
source(file.path(MARCS_ROOT, "pipeline/figure_code/00_style.R"))
FIG <- if (FIG6_DIR_KIND == "supp") FIGID[["treatment"]] else "Figure6_treatment"; OUT <- if (FIG6_DIR_KIND == "supp") DIR_SUPP else DIR_MAIN
m <- master[!is.na(master$TG), ]; b <- m[m$cohort == "Bernard", ]
ARMS <- c("Intensive", "Non-Intensive", "Untreated")
# Published Supplementary Figure S10: all three rows in IWG-PM (the only cohort with all three treatment groups and with
# recorded transformation), so that overall survival, LFS and AML incidence describe the same patients.
fo <- lapply(ARMS, function(a) km_fit(b[b$TG == a, ], "OS_YEARS", "OS_STATUS", min_n = 20))
fl <- lapply(ARMS, function(a) km_fit(b[b$TG == a, ], "LFS_YEARS", "LFS_STATUS", min_n = 20))
fc <- lapply(ARMS, function(a) cif_fit(b[b$TG == a, ], min_n = 20))
for (i in 1:3) { log_fit(FIG, LETTERS[i], fo[[i]], "disp", paste("OS IWG-PM", ARMS[i])); log_fit(FIG, LETTERS[i + 3], fl[[i]], "disp", paste("LFS IWG-PM", ARMS[i]))
                 log_fit(FIG, LETTERS[i + 6], fc[[i]], "disp", paste("CIF IWG-PM", ARMS[i])) }
rr <- function(fs) max(sapply(fs, function(f) length(f$groups)))
r1 <- rr(fo); r2 <- rr(fl); r3 <- rr(fc)
pp <- c(lapply(1:3, function(i) km_panel_grob(fo[[i]], LETTERS[i], "Overall survival", "Log-rank", fo[[i]]$lr_disp["p"], rows_max = r1)),
        lapply(1:3, function(i) km_panel_grob(fl[[i]], LETTERS[i + 3], "Leukemia-free\nsurvival", "Log-rank", fl[[i]]$lr_disp["p"], rows_max = r2)),
        lapply(1:3, function(i) km_panel_grob(fc[[i]], LETTERS[i + 6], "Cumulative incidence\nof AML", "Gray", fc[[i]]$gray_disp["p"], y_max = 0.6, rows_max = r3)))
shown <- CLASS_LEVELS[CLASS_LEVELS %in% unique(unlist(lapply(c(fo, fl, fc), `[[`, "groups")))]
hr <- function(r) PLOT_H + RT_ROW * (r + RT_PAD)
fig <- wrap_plots(pp, ncol = 3) / class_legend(shown, ncol = 2) + plot_layout(heights = c(hr(r1) + hr(r2) + hr(r3), 1.6))
save_haem(fig, FIG, OUT, W2, 22.5)
write_numbers(FIG, OUT)
