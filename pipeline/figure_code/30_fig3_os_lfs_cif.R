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
# Figure 3 — OS (all cohorts), LFS and cumulative incidence of AML (IWG-PM) by class.
source(file.path(MARCS_ROOT, "pipeline/figure_code/00_style.R"))
FIG <- "Figure3"; b <- master[master$cohort == "Bernard", ]
fa <- km_fit(master, "OS_YEARS", "OS_STATUS")
fb <- km_fit(b, "LFS_YEARS", "LFS_STATUS", min_n = 40)
fc <- cif_fit(b, min_n = 40)
log_fit(FIG, "A", fa, "all", "all cohorts"); log_fit(FIG, "B", fb, "all", "IWG-PM; classes <40 not drawn; test on all nine")
log_fit(FIG, "C", fc, "all", "IWG-PM; classes <40 not drawn; Gray on all nine")
num(FIG, "C", "competing_deaths_total", sum(b$cr_status == 2)); num(FIG, "B", "lfs_aml_component", sum(b$cr_status == 1)); num(FIG, "B", "lfs_death_component", sum(b$cr_status == 2))
nr <- max(length(fa$groups), length(fb$groups))
pa <- km_panel_grob(fa, "A", "Overall survival", "Log-rank", fa$lr_all["p"], rows_max = nr)
pb <- km_panel_grob(fb, "B", "Leukemia-free\nsurvival", "Log-rank", fb$lr_all["p"], rows_max = nr)
pc <- km_panel_grob(fc, "C", "Cumulative incidence\nof AML", "Gray", fc$gray_all["p"], y_max = 0.6, rows_max = nr)
fig <- wrap_plots(pa, pb, pc, nrow = 1) / class_legend() + plot_layout(heights = c(PLOT_H + RT_ROW * (nr + RT_PAD), 1.25))
save_haem(fig, FIG, DIR_MAIN, W2, 10)
write_numbers(FIG, DIR_MAIN)
