# Paths resolved relative to MARCS_ROOT (repository root).
MARCS_ROOT <- Sys.getenv("MARCS_ROOT", unset = "")
if (!nzchar(MARCS_ROOT)) {
  wd <- normalizePath(getwd(), mustWork=TRUE)
  while (!file.exists(file.path(wd,"MARCS_REPOSITORY")) && dirname(wd)!=wd) wd <- dirname(wd)
  if (!file.exists(file.path(wd,"MARCS_REPOSITORY"))) stop("Run from code_github or set MARCS_ROOT")
  MARCS_ROOT <- wd
}
MARCS_ROOT <- normalizePath(MARCS_ROOT, mustWork=TRUE)
# B_figure_calibration.R — Supplementary Figure S24: apparent calibration of predicted 5-year risks (deciles), M0 / +MARCS / +IWG-PM
REV <- file.path(MARCS_ROOT, "pipeline/outcome_outputs")
k <- read.csv(file.path(REV, "B_outputs/B_calibration_deciles.csv"))
COL <- c(M0 = "#1baf7a", M_MARCS = "#2a78d6", M_IWG = "#eb6834"); PCH <- c(M0 = 22, M_MARCS = 21, M_IWG = 24)
LAB <- c(M0 = "IPSS-M score + age + sex", M_MARCS = "+ MARCS class", M_IWG = "+ IWG-PM group")
INK <- "#1f1f1e"; MUTED <- "#6b6a63"; GRID <- "#e4e3de"
draw <- function() {
  par(mfrow = c(1, 2), mar = c(3.4, 3.6, 2.2, 0.6), mgp = c(2.2, 0.6, 0), family = "Helvetica", col.axis = "black", fg = "black", tcl = -0.3)
  for (cs in c("recorded AML", "death without recorded AML")) {
    x <- k[k$cause == cs, ]; lim <- c(0, ceiling(max(c(x$predicted, x$obs_hi), na.rm = TRUE) * 10) / 10)
    plot(NA, xlim = lim, ylim = lim, xlab = "Predicted 5-year probability", ylab = "Observed (Aalen–Johansen)", las = 1, bty = "n", col.lab = INK, cex.axis = 0.95)
    abline(h = pretty(lim), v = pretty(lim), col = GRID); abline(0, 1, lty = 2, col = MUTED)
    off <- c(M0 = -0.004, M_MARCS = 0, M_IWG = 0.004) * diff(lim) / 0.6
    for (mn in names(COL)) { y <- x[x$model == mn, ]
      segments(y$predicted + off[mn], y$obs_lo, y$predicted + off[mn], y$obs_hi, col = COL[mn], lwd = 1.5)
      points(y$predicted + off[mn], y$observed, pch = PCH[mn], bg = COL[mn], col = "white", cex = 1.2, lwd = 0.8) }
    title(main = paste0(toupper(substring(cs, 1, 1)), substring(cs, 2)), adj = 0, font.main = 1, col.main = INK, cex.main = 1)
    mtext(if (cs == "recorded AML") "A" else "B", side = 3, line = 0.9, adj = -0.15, font = 2, cex = 1.5)   # 12-pt panel letters
    if (cs == "recorded AML") legend("topleft", legend = LAB, pch = PCH, pt.bg = COL, col = "white", pt.cex = 1.1, bty = "n", text.col = INK, cex = 0.95)
  }
}
dir.create(file.path(REV, "figs_out"), showWarnings = FALSE)
# published as Supplementary Figure S11: 16 cm wide, 600 dpi, 8-pt type at final size
OUTF <- Sys.getenv("MARCS_FIG_OUT", ""); OUTF <- if (nzchar(OUTF)) file.path(OUTF, "supplementary") else file.path(REV, "figs_out")
dir.create(OUTF, showWarnings = FALSE, recursive = TRUE)
png(file.path(OUTF, "FigureS24.png"), width = 16, height = 8, units = "cm", res = 600, pointsize = 8, type = "cairo-png", bg = "white"); draw(); dev.off()
cairo_pdf(file.path(OUTF, "FigureS24.pdf"), width = 16 / 2.54, height = 8 / 2.54, pointsize = 8, bg = "white"); draw(); dev.off()
