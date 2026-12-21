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
# Supplementary Figures S10-S13
#   S10 OS by class within source-AML and non-AML patients (is_AML_flag; label-independent; 29 Sep Supp Fig 6)
#   S11 OS by bone marrow blast tier (<10%, 10-19%, >=20%) within class (replaces 29 Sep Supp Fig 7, "OS by disease type")
#   (the six IPSS-M categories are now panels E-J of Supplementary Figure S12, built in 40_fig4_within_strata.R)
#   S13 LFS and CIF of AML by class within IPSS-M very-high and high, ICC 2022 MDS/AML only (IWG-PM; replaces 29 Sep Supp Fig 9, PFS)
source(file.path(MARCS_ROOT, "pipeline/figure_code/00_style.R"))
m <- master
hrow <- function(r) PLOT_H + RT_ROW * (r + RT_PAD)
# ---------------- S10 ----------------
FIG <- FIGID[["os_aml_nonaml"]]; PANEL_W_CM <- 6.3
fa <- km_fit(m[m$is_AML_flag, ], "OS_YEARS", "OS_STATUS"); fb <- km_fit(m[!m$is_AML_flag, ], "OS_YEARS", "OS_STATUS")
log_fit(FIG, "A", fa, "all", "source AML (is_AML_flag)"); log_fit(FIG, "B", fb, "all", "non-AML")
r <- max(length(fa$groups), length(fb$groups))
fig <- wrap_plots(km_panel_grob(fa, "A", "Overall survival", "Log-rank", fa$lr_all["p"], rows_max = r), km_panel_grob(fb, "B", "Overall survival", "Log-rank", fb$lr_all["p"], rows_max = r), nrow = 1) /
  class_legend(CLASS_LEVELS, ncol = 2) + plot_layout(heights = c(hrow(r), 1.9))
save_haem(fig, FIG, DIR_SUPP, W2, 11.5)
write_numbers(FIG, DIR_SUPP)

# ---------------- S11 ----------------
FIG <- FIGID[["tier_os"]]; PANEL_W_CM <- 4.0
TIERS <- c("MDS (<10%)", "MDS/AML (10-19%)", "AML (>=20%)"); TPAL <- setNames(c("#7FA7C9", "#6A3D9A", "#B2182B"), TIERS)
m$tier3 <- factor(ifelse(m$BM_BLASTS >= 20, TIERS[3], ifelse(m$BM_BLASTS >= 10, TIERS[2], TIERS[1])), levels = TIERS)
ks <- list()
for (cl in CLASS_LEVELS) { d <- m[m$class == cl & !m$src_mdsmpn, ]; tb <- table(d$tier3); ok <- names(tb)[tb >= 20]; if (length(ok) < 2) next
  dd <- d[d$tier3 %in% ok, ]; dd$tier3 <- droplevels(dd$tier3); ref <- if (TIERS[2] %in% ok) TIERS[2] else ok[1]; dd$tier3 <- relevel(dd$tier3, ref = ref)
  f1 <- coxph(Surv(OS_YEARS, OS_STATUS) ~ tier3 + AGE + strata(cohort), dd); f0 <- coxph(Surv(OS_YEARS, OS_STATUS) ~ AGE + strata(cohort), dd)
  pl <- pchisq(2 * (f1$loglik[2] - f0$loglik[2]), length(ok) - 1, lower.tail = FALSE)
  k <- km_fit(d, "OS_YEARS", "OS_STATUS", grp = "tier3", levels_all = TIERS, min_n = 20); k$p_adj <- pl; k$cls <- cl; ks[[cl]] <- k }
for (i in seq_along(ks)) { k <- ks[[i]]; log_fit(FIG, LETTERS[i], k, "disp", k$cls, printed_test = FALSE); num(FIG, LETTERS[i], "tier_LRT_p_adjusted", k$p_adj, k$cls, printed = paste0("P", fmtP_txt(k$p_adj)))
  num(FIG, LETTERS[i], "cox_n", k$n_disp, k$cls) }
SHOW_TEST_NAME <- TRUE
pp <- lapply(seq_along(ks), function(i) { k <- ks[[i]]
  km_panel_grob(k, LETTERS[i], "Overall survival", "Adjusted", k$p_adj, palette = TPAL, rows_max = 3) })
SHOW_TEST_NAME <- FALSE
# class name inside each panel's legend cell is not a header: the class is given in the figure legend (panel order = class order)
leg <- group_legend(TIERS, TPAL, labels = c("<10% blasts", "10–19% blasts", "≥20% blasts"), ncol = 1, title = "Bone marrow blasts")
fig <- wrap_plots(c(pp, list(leg)), ncol = 3)
save_haem(fig, FIG, DIR_SUPP, W2, 3 * hrow(3) + 0.5)
write_numbers(FIG, DIR_SUPP)

# ---------------- S13 ----------------
FIG <- FIGID[["vhh_mdsaml"]]; PANEL_W_CM <- 6.3
b <- m[m$cohort == "Bernard" & m$icc_tier %in% "MDS/AML", ]
vh <- b[b$ipssm_bernard_matrix %in% "IPSSM_Very-High", ]; hi <- b[b$ipssm_bernard_matrix %in% "IPSSM_High", ]
fA <- km_fit(vh, "LFS_YEARS", "LFS_STATUS", min_n = 10); fB <- cif_fit(vh, min_n = 10); fC <- km_fit(hi, "LFS_YEARS", "LFS_STATUS", min_n = 10); fD <- cif_fit(hi, min_n = 10)
log_fit(FIG, "A", fA, "disp", "IPSS-M very high, ICC MDS/AML"); log_fit(FIG, "B", fB, "disp", "IPSS-M very high, ICC MDS/AML")
log_fit(FIG, "C", fC, "disp", "IPSS-M high, ICC MDS/AML"); log_fit(FIG, "D", fD, "disp", "IPSS-M high, ICC MDS/AML")
r1 <- max(length(fA$groups), length(fB$groups)); r2 <- max(length(fC$groups), length(fD$groups))
CIL <- "Cumulative incidence\nof AML"
fig <- wrap_plots(km_panel_grob(fA, "A", "Leukemia-free survival", "Log-rank", fA$lr_disp["p"], rows_max = r1), km_panel_grob(fB, "B", CIL, "Gray", fB$gray_disp["p"], y_max = 0.6, rows_max = r1),
                  km_panel_grob(fC, "C", "Leukemia-free survival", "Log-rank", fC$lr_disp["p"], rows_max = r2), km_panel_grob(fD, "D", CIL, "Gray", fD$gray_disp["p"], y_max = 0.6, rows_max = r2), ncol = 2) /
  class_legend(CLASS_LEVELS[CLASS_LEVELS %in% unique(c(fA$groups, fC$groups))], ncol = 2) + plot_layout(heights = c(hrow(r1) + hrow(r2), 1.1))
save_haem(fig, FIG, DIR_SUPP, W2, 15.5)
write_numbers(FIG, DIR_SUPP)
