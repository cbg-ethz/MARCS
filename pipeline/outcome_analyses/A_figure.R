# Paths resolved relative to MARCS_ROOT (repository root).
MARCS_ROOT <- Sys.getenv("MARCS_ROOT", unset = "")
if (!nzchar(MARCS_ROOT)) {
  wd <- normalizePath(getwd(), mustWork=TRUE)
  while (!file.exists(file.path(wd,"MARCS_REPOSITORY")) && dirname(wd)!=wd) wd <- dirname(wd)
  if (!file.exists(file.path(wd,"MARCS_REPOSITORY"))) stop("Run from code_github or set MARCS_ROOT")
  MARCS_ROOT <- wd
}
MARCS_ROOT <- normalizePath(MARCS_ROOT, mustWork=TRUE)
# A_figure.R — figure for analysis A: standardised 3-state probabilities by MARCS class (IWG-PM)
# rows: lower-risk IPSS-M at 5 y; higher-risk IPSS-M at 2 y. columns: recorded AML / death without recorded AML / alive without recorded AML.
# Estimates failing the support rule are not drawn (row labelled). Palette validated (dataviz validate_palette, light).
REV <- file.path(MARCS_ROOT, "pipeline/outcome_outputs")
s <- read.csv(file.path(REV, "A_outputs/A_standardised_probabilities.csv"), stringsAsFactors = FALSE)
FIG <- file.path(REV, "A_outputs");
ORDER <- c("SF3B1-dominant low-blast MDS", "TET2-dominant low-blast", "U2AF1/ASXL1 dysplastic", "SRSF2-myelodysplasia-related",
           "TP53-complex", "oligomutated MDS/AML")
ROWS <- list(list(pop = "lower-risk (VL/L/ML)", t = 5, lab = "Lower-risk IPSS-M (very low, low, moderate low) — 5 years"),
             list(pop = "higher-risk (MH/H/VH)", t = 2, lab = "Higher-risk IPSS-M (moderate high, high, very high) — 2 years"))
COLS <- list(list(st = "recorded AML transformation", lab = "Recorded AML", col = "#2a78d6"),
             list(st = "death without recorded AML", lab = "Death without recorded AML", col = "#eb6834"),
             list(st = "alive without recorded AML", lab = "Alive without recorded AML", col = "#1baf7a"))
INK <- "#1f1f1e"; MUTED <- "#6b6a63"; GRID <- "#e4e3de"
draw <- function(caption = TRUE) {
  layout(matrix(c(1, 2, 3, 4, 5, 6, 7, 8), 2, 4, byrow = TRUE), widths = c(1.55, 1, 1, 1))
  par(oma = c(if (caption) 3.2 else 0.5, 0.5, 0.5, 0.5), family = "sans", col.axis = MUTED, fg = MUTED)
  for (r in ROWS) {
    sub <- s[s$population == r$pop & s$t == r$t, ]
    par(mar = c(2, 0.2, 3.2, 0.2)); plot.new(); plot.window(c(0, 1), c(0.5, length(ORDER) + 0.5))
    for (i in seq_along(ORDER)) {
      supp <- any(sub$suppressed[sub$class == ORDER[i]])
      text(1, i, ORDER[i], adj = 1, cex = 0.95, col = if (supp) MUTED else INK, font = if (ORDER[i] == "oligomutated MDS/AML") 2 else 1)
      if (supp) text(1, i - 0.32, "not shown: insufficient support", adj = 1, cex = 0.72, col = MUTED, font = 3)
    }
    mtext(r$lab, side = 3, line = 1.6, adj = 0, cex = 0.95, col = INK, font = 2, at = 0.02)
    for (cc in COLS) {
      x <- sub[sub$state == cc$st, ]; x <- x[match(ORDER, x$class), ]
      xl <- if (cc$st == "alive without recorded AML") c(0, 100) else c(0, max(70, ceiling(max(100 * x$p_hi[!x$suppressed]) / 10) * 10))
      par(mar = c(2, 0.8, 3.2, 1.2)); plot.new(); plot.window(xl, c(0.5, length(ORDER) + 0.5))
      abline(v = pretty(xl), col = GRID, lwd = 1)
      ref <- 100 * x$p[ORDER == "oligomutated MDS/AML"]; abline(v = ref, col = MUTED, lty = 2, lwd = 1)
      axis(1, at = pretty(xl), labels = paste0(pretty(xl), "%"), lwd = 0, lwd.ticks = 0, cex.axis = 0.85, line = -0.6)
      for (i in seq_along(ORDER)) if (!x$suppressed[i]) {
        segments(100 * x$p_lo[i], i, 100 * x$p_hi[i], i, col = cc$col, lwd = 2.2, lend = 1)
        points(100 * x$p[i], i, pch = 21, bg = cc$col, col = "white", cex = 1.7, lwd = 1.2)
        text(100 * x$p_hi[i] + diff(xl) * 0.02, i, sprintf("%.1f", 100 * x$p[i]), adj = c(0, 0.5), cex = 0.78, col = INK)
      }
      mtext(cc$lab, side = 3, line = 0.4, cex = if (caption) 0.78 else 0.68, col = INK, adj = 0)
    }
  }
  if (caption) mtext(paste0("Standardized probability (95% bootstrap interval, 500 resamples). Cause-specific Cox models (class, IPSS-M score and age as restricted cubic splines, sex) fitted in IWG-PM (n = 2,205);\n",
              "every member of the IPSS-M population assigned each class in turn. Dashed line: oligomutated MDS/AML. The three probabilities sum to 100%."),
        side = 1, outer = TRUE, line = 1.9, cex = 0.62, col = MUTED, adj = 0, at = 0.01)
}
png(file.path(FIG, "A_figure_standardised_probabilities.png"), width = 13, height = 7.2, units = "in", res = 300, bg = "white"); draw(); dev.off()
cairo_pdf(file.path(FIG, "A_figure_standardised_probabilities.pdf"), width = 13, height = 7.2, bg = "white"); draw(); dev.off()
# portrait working version; the figure printed as Supplementary Figure S23 is rendered by scripts/10_readability_panels.R
for (dst in file.path(REV, "figs_out")) {
  dir.create(dst, FALSE, TRUE)
  png(file.path(dst, "A_figure_portrait.png"), width = 7.5, height = 8.4, units = "in", res = 600, bg = "white", pointsize = 10); draw(FALSE); dev.off()
  cairo_pdf(file.path(dst, "A_figure_portrait.pdf"), width = 7.5, height = 8.4, bg = "white", pointsize = 10); draw(FALSE); dev.off()
}
cat("written\n")
