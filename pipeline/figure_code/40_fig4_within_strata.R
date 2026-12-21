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
# Figure 4 (v3) — IWG-PM: LFS and cumulative incidence of AML by class within pooled IPSS-M lower (Low + Very-Low) and
#   higher (Very-High + High) strata (IWG-PM matrix IPSS-M category, as C4/C4b/D3). 4 panels.
# Supplementary Figure S12 (v3) — OS within ELN2022 strata (rule-based, n = 3,311), pooled very-high/high IPSS-M (IWG-PM +
#   Kewan, Table-1 categories) (A-D; 6 Nov main Figure 4A-D) and the six IPSS-M categories, IWG-PM (E-J; 6 Nov S12).
# Display rule (both): classes with <10 patients in a stratum are not drawn or tested (tests on displayed classes).
source(file.path(MARCS_ROOT, "pipeline/figure_code/00_style.R"))
m <- master; b <- m[m$cohort == "Bernard", ]
hrow <- function(r) PLOT_H + RT_ROW * (r + RT_PAD)
OSL <- "Overall survival"; LFL <- "Leukemia-free\nsurvival"; CIL <- "Cumulative incidence\nof AML"

# ---------------- Figure 4 ----------------
FIG <- FIGID[["fig4"]]; PANEL_W_CM <- 6.3
lv <- b[b$ipssm_bernard_matrix %in% c("IPSSM_Low", "IPSSM_Very-Low"), ]; vh <- b[b$ipssm_bernard_matrix %in% c("IPSSM_Very-High", "IPSSM_High"), ]
fA <- km_fit(lv, "LFS_YEARS", "LFS_STATUS", min_n = 10); fB <- cif_fit(lv, min_n = 10)
fC <- km_fit(vh, "LFS_YEARS", "LFS_STATUS", min_n = 10); fD <- cif_fit(vh, min_n = 10)
log_fit(FIG, "A", fA, "disp", "IWG-PM IPSS-M L+VL"); log_fit(FIG, "B", fB, "disp", "IWG-PM IPSS-M L+VL")
log_fit(FIG, "C", fC, "disp", "IWG-PM IPSS-M VH+H"); log_fit(FIG, "D", fD, "disp", "IWG-PM IPSS-M VH+H")
for (k in list(list("B", fB), list("D", fD))) { f <- k[[2]]; for (i in seq_len(nrow(f$per))) { num(FIG, k[[1]], "competing_deaths", f$per$competing[i], f$per$group[i])
  num(FIG, k[[1]], "cif5_AML", f$per$cif5[i], f$per$group[i], note = "legend/text only") } }
r1 <- max(length(fA$groups), length(fB$groups)); r2 <- max(length(fC$groups), length(fD$groups))
pA <- km_panel_grob(fA, "A", LFL, "Log-rank", fA$lr_disp["p"], rows_max = r1)
pB <- km_panel_grob(fB, "B", CIL, "Gray", fB$gray_disp["p"], y_max = 0.6, rows_max = r1)
pC <- km_panel_grob(fC, "C", LFL, "Log-rank", fC$lr_disp["p"], rows_max = r2)
pD <- km_panel_grob(fD, "D", CIL, "Gray", fD$gray_disp["p"], y_max = 0.6, rows_max = r2)
shown <- CLASS_LEVELS[CLASS_LEVELS %in% unique(c(fA$groups, fC$groups))]
fig <- wrap_plots(pA, pB, pC, pD, ncol = 2) / class_legend(shown, ncol = 2) + plot_layout(heights = c(hrow(r1) + hrow(r2), 1.5))
save_haem(fig, FIG, DIR_MAIN, W2, 19.5)
write_numbers(FIG, DIR_MAIN)

# ---------------- Supplementary Figure S12 (v3 manuscript numbering) ----------------
# A-D: OS within ELN2022 adverse / intermediate / favorable and pooled IPSS-M very-high/high (IWG-PM + Kewan; 6 Nov main Figure 4A-D)
# E-J: OS within the six IPSS-M categories, IWG-PM matrix category (6 Nov S12). Whole-stratum dashed curve in A-D only.
FIG <- FIGID[["os_strata"]]; PANEL_W_CM <- 4.0; PH <- 3.1
hrow2 <- function(r) PH + RT_ROW * (r + RT_PAD)
st <- list(A = m[m$eln2022_fig4 %in% "ELN2022_adverse", ], B = m[m$eln2022_fig4 %in% "ELN2022_intermediate", ], C = m[m$eln2022_fig4 %in% "ELN2022_favorable", ],
           D = m[m$ipssm_table1 %in% c("IPSSM_Very-High", "IPSSM_High"), ])
pop <- c(A = "ELN2022 adverse", B = "ELN2022 intermediate", C = "ELN2022 favorable", D = "IPSS-M VH+H pooled (IWG-PM + Kewan, ipssm_table1)")
fk <- lapply(names(st), function(k) km_fit(st[[k]], "OS_YEARS", "OS_STATUS", min_n = 10, overall = TRUE)); names(fk) <- names(st)
IPL <- c("IPSSM_Very-Low", "IPSSM_Low", "IPSSM_Moderate-Low", "IPSSM_Moderate-High", "IPSSM_High", "IPSSM_Very-High")
fs <- lapply(IPL, function(lv) km_fit(m[m$ipssm_bernard_matrix %in% lv, ], "OS_YEARS", "OS_STATUS", min_n = 10)); names(fs) <- LETTERS[5:10]
for (k in names(fk)) log_fit(FIG, k, fk[[k]], "disp", pop[k])
for (i in seq_along(IPL)) log_fit(FIG, LETTERS[i + 4], fs[[i]], "disp", IPL[i])
# Published Supplementary Figure S14 shows panels A-D; the six IPSS-M categories (E-J) are logged above but not drawn.
allf <- fk; nrow_f <- function(f) length(f$groups) + !is.null(f$overall)
rowsets <- list(c("A", "B", "C"), "D"); rmax <- sapply(rowsets, function(z) max(sapply(allf[z], nrow_f)))
pp <- lapply(names(allf), function(k) { r <- rmax[which(sapply(rowsets, function(z) k %in% z))]
  km_panel_grob(allf[[k]], k, OSL, "Log-rank", allf[[k]]$lr_disp["p"], rows_max = r, plot_h = PH, p_pos = if (k == "C") "bottomleft" else NULL) })
shown <- CLASS_LEVELS[CLASS_LEVELS %in% unique(unlist(lapply(allf, `[[`, "groups")))]
leg <- class_legend(shown, ncol = 1, overall = TRUE)
fig <- wrap_plots(c(pp, list(leg)), ncol = 3, design = "ABC\nDEE", heights = hrow2(rmax))
save_haem(fig, FIG, DIR_SUPP, W2, sum(hrow2(rmax)) + 0.4)
write_numbers(FIG, DIR_SUPP)
