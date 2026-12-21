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
# =============================================================================
# 00_style.R — shared data + Haematologica house style for every MARCS figure (haem_v3)
#
# Sourced at the top of every figure script. Provides
#   * the frozen cohort with rule-based WHO 2022 / ICC 2022 labels, LFS and competing-risk
#     coding (label_analyses/C0_setup_labels.R -> `master`). The superseded PFS endpoint and
#     the old WHO_27 / ICC_27 labels exist in `master` but are NEVER plotted (guard below).
#   * class order / colours of figures_6nov/code/F00_helpers_6nov.R (CLASS_LEVELS, PAL)
#   * Haematologica geometry (STYLE.md): 16 cm double-column / 8 cm single-column width,
#     600 dpi, RGB, sans-serif type 8-12 pt at final size, no panel headers, bold capital
#     panel letters, uniform letter size within a figure.
#   * km_fit()/cif_fit() (numbers + curves), km_plot()/risk_table()/km_panel_grob(),
#     class_legend(), save_haem() (PNG + TIFF-LZW + PDF), write_numbers().
# =============================================================================
# ---- configurable inputs (re-run with the v3 label rules: MARCS_SETUP=.../class_analyses/C0v3_setup_labels.R
#      MARCS_TABLES=.../class_analyses/tables) --------------------------------------------------------
# v3 defaults (6 Nov 2026, v3 figure set): labels v3, v3_ tables, v3 display names. The 6 Nov (v2) set is reproduced with
# MARCS_SETUP=.../label_analyses/C0_setup_labels.R MARCS_TABLES=.../label_analyses/tables MARCS_TABLE_PREFIX="" MARCS_CLASS_NAMES="".
SETUP     <- Sys.getenv("MARCS_SETUP",     file.path(MARCS_ROOT, "pipeline/class_analyses/C0v3_setup_labels.R"))   # label-dependent setup
REF_TABLES <- Sys.getenv("MARCS_TABLES",   file.path(MARCS_ROOT, "pipeline/class_analyses/tables"))                 # label-dependent reference tables
REF_D     <- Sys.getenv("MARCS_TABLES_D",  file.path(MARCS_ROOT, "pipeline/class_analyses/tables"))                 # REPORT_D tables (D*_, no prefix): Figures 5, 6, S1, S4, S17
REF_T2    <- Sys.getenv("MARCS_TABLES_LI", file.path(MARCS_ROOT, "pipeline/core_analyses/tables"))               # label-independent reference tables
REF_FROZEN <- Sys.getenv("MARCS_FROZEN_LI", file.path(MARCS_ROOT, "pipeline/core_analyses/frozen_numbers.json")) # label-independent frozen numbers
REF_PREFIX <- Sys.getenv("MARCS_TABLE_PREFIX", "v3_")                                           # "" for label_analyses/tables
FIG6_DIR_KIND <- Sys.getenv("MARCS_FIG6", "supp")                                                  # treatment figure: "supp" (v3: Supplementary Figure S20) or "main"
source(file.path(MARCS_ROOT, "pipeline/figure_code/fig_ids.R"))                                        # FIGID: v3 figure numbering
suppressPackageStartupMessages({
  source(SETUP)
  library(ggplot2); library(patchwork); library(stringr); library(scales); library(cmprsk); library(grid); library(ggtext)
})
message("00_style.R: SETUP = ", SETUP, "; REF_TABLES = ", REF_TABLES)
HAEM <- file.path(if(dir.exists(file.path(MARCS_ROOT,"../manuscript")))dirname(MARCS_ROOT) else MARCS_ROOT,"figures")                                 # code + network cache live here
OUT_ROOT <- Sys.getenv("MARCS_FIG_OUT", HAEM)                                 # outputs (main/, supp/, numbers/) can be redirected
DIR_MAIN <- file.path(OUT_ROOT, "main"); DIR_SUPP <- file.path(OUT_ROOT, "supplementary"); DIR_NUM <- file.path(OUT_ROOT, "numbers")
for (d in c(DIR_MAIN, DIR_SUPP, DIR_NUM)) dir.create(d, showWarnings = FALSE, recursive = TRUE)
T6 <- REF_TABLES; T2 <- REF_T2
td <- function(name) { f <- file.path(REF_D, name); if (!file.exists(f)) stop("REPORT_D table not found: ", f); read.csv(f, stringsAsFactors = FALSE, check.names = FALSE) }
# label-dependent reference table (prefix-aware); a table that the label version did not re-run (e.g. C6, label-independent)
# falls back to label_analyses/tables, with a message
ref6 <- function(name) { f <- file.path(T6, paste0(REF_PREFIX, name)); if (file.exists(f)) return(f)
  f0 <- file.path(file.path(MARCS_ROOT, "pipeline/label_analyses/tables"), name); message("ref6: ", basename(f), " not found; using ", f0); f0 }

# ---- guard: superseded variables must not reach a plot --------------------------------------
FORBIDDEN_COLS <- c("PFS_YEARS", "PFS_STATUS", "WHO_27", "ICC_27")
guard_vars <- function(...) { v <- c(...); bad <- intersect(v, FORBIDDEN_COLS); if (length(bad)) stop("superseded variable requested for plotting: ", paste(bad, collapse = ", ")); invisible(TRUE) }

# ---- geometry and type (all sizes are at final print size) ----------------------------------
W2 <- 16; W1 <- 8; H_MAX <- 22.5                     # cm; H_MAX = our ceiling for a single portrait page
DPI <- 600
FONT <- "Helvetica"                             # metric-compatible with Arial/Helvetica
PT_TICK <- 8; PT_AXIS <- 8.5; PT_LEG <- 8; PT_RISK <- 8; PT_ANNOT <- 8; PT_LETTER <- 12
GT <- function(pt) pt / .pt                           # pt -> ggplot geom_text size (mm)
LW_CURVE <- 0.45; LW_AXIS <- 0.3                      # ggplot linewidth units (~1.0 pt and ~0.6 pt)

theme_haem <- function() {
  theme_classic(base_size = PT_TICK, base_family = FONT) +
    theme(axis.text = element_text(size = PT_TICK, colour = "black"),
          axis.title = element_text(size = PT_AXIS, colour = "black"),
          axis.line = element_line(linewidth = LW_AXIS, colour = "black"),
          axis.ticks = element_line(linewidth = LW_AXIS, colour = "black"),
          axis.ticks.length = unit(1.2, "mm"),
          legend.text = element_text(size = PT_LEG), legend.title = element_text(size = PT_LEG, face = "bold"),
          legend.key.size = unit(3.2, "mm"), legend.background = element_blank(),
          plot.title = element_blank(), plot.subtitle = element_blank(), plot.caption = element_blank(),
          strip.background = element_blank(), strip.text = element_text(size = PT_TICK, face = "bold"),
          plot.tag = element_text(size = PT_LETTER, face = "bold", family = FONT),
          plot.tag.position = "topleft", plot.tag.location = "margin",
          plot.margin = margin(4, 4, 2, 4))
}
tag_theme <- theme(plot.tag = element_text(size = PT_LETTER, face = "bold", family = FONT, hjust = 0, vjust = 0.5, margin = margin(r = 0, b = 0)),
                   plot.tag.position = "topleft", plot.tag.location = "margin")

# ---- classes -----------------------------------------------------------------------------
PAL <- CLASS_PALETTE                                  # figures_6nov palette, unchanged (fills)
# All classes, including the light fusion-enriched AML colour (#E9D8A6, internal level rearrangement-defined AML), are drawn
# the same way: no class has an outline in curves, risk-table keys, legends or bars. (Set PASTEL to a class name to case it.)
PAL_LINE <- PAL; PASTEL <- character(0); CASE_COL <- "#6E5E35"
CLASS_LAB <- setNames(CLASS_LEVELS, CLASS_LEVELS)     # full names in legends
CLASS_SHORT2 <- setNames(c("TP53-complex", "RUNX1/BCOR", "Splic.–chrom.", "U2AF1/ASXL1", "NPM1-mut.", "Oligomut.", "Rearr.-def.", "CMML-like", "SF3B1-dom."), CLASS_LEVELS)
# class names with gene symbols in italics (plotmath), for legends
CLASS_EXPR <- list(
  "TP53-complex" = quote(italic("TP53")*"-complex"),
  "RUNX1/BCOR high-blast" = quote(italic("RUNX1/BCOR")*" high-blast"),
  "spliceosome–chromatin myelodysplasia-related" = quote("spliceosome–chromatin myelodysplasia-related"),
  "U2AF1/ASXL1 dysplastic" = quote(italic("U2AF1/ASXL1")*" dysplastic"),
  "NPM1-mutant AML" = quote(italic("NPM1")*"-mutant AML"),
  "oligomutated MDS/AML" = quote("oligomutated MDS/AML"),
  "rearrangement-defined AML" = quote("rearrangement-defined AML"),
  "low-blast myelodysplastic/CMML-like" = quote("low-blast myelodysplastic/CMML-like"),
  "SF3B1-dominant low-blast MDS" = quote(italic("SF3B1")*"-dominant low-blast MDS"))
class_expr <- function(x) as.expression(unname(CLASS_EXPR[x]))
OVERALL <- "Whole stratum"; OVERALL_COL <- "#555555"

# ---- formatting ---------------------------------------------------------------------------
comma0 <- function(x) format(x, big.mark = ",", trim = TRUE, scientific = FALSE)
# P value as printed in figures (Haematologica text style "P<0.001"/"P=0.03"; we keep the article_v2
# legend thresholds: <0.0001, otherwise 2 significant digits, and 2 decimals from 0.1 upwards)
fmtP_txt <- function(p) ifelse(!is.finite(p), "NA", ifelse(p < 0.0001, "<0.0001",
             ifelse(p < 0.1, paste0("=", formatC(signif(p, 2), format = "fg", digits = 2, flag = "#")), paste0("=", formatC(round(p, 2), format = "f", digits = 2)))))
# In-panel test annotation shows the P value only ("P<0.0001"); the test (log-rank / Gray) is named in the
# figure legend. Set SHOW_TEST_NAME <- TRUE to print "Log-rank P..." instead.
SHOW_TEST_NAME <- FALSE
p_expr <- function(test, p) if (SHOW_TEST_NAME) sprintf('"%s"~italic(P)*"%s"', test, fmtP_txt(p)) else sprintf('italic(P)*"%s"', fmtP_txt(p))

# ---- numbers ledger: every printed number goes to numbers/<figure>.csv ------------------------
.ledger <- new.env(); .ledger$rows <- list()
num <- function(figure, panel, item, value, group = "", printed = NA, note = "") {
  .ledger$rows[[length(.ledger$rows) + 1]] <- data.frame(figure = figure, panel = panel, item = item, group = group,
    value = as.numeric(value), printed = as.character(printed), note = note, stringsAsFactors = FALSE); invisible(value) }
write_numbers <- function(figure, dir) {
  r <- do.call(rbind, .ledger$rows); r <- r[r$figure == figure, ]
  f <- file.path(dir, paste0(figure, "_numbers.csv")); write.csv(r, f, row.names = FALSE)
  file.copy(f, file.path(DIR_NUM, basename(f)), overwrite = TRUE); message("numbers: ", f, " (", nrow(r), " rows)"); invisible(r) }

# ---- Kaplan-Meier ---------------------------------------------------------------------------
# time in years in the data; plotted in months (0-60, ticks every 12; numbers at risk yearly)
X_MAX_M <- 60; X_BRK <- seq(0, 60, 12)
km_fit <- function(df, time, status, grp = "class", levels_all = CLASS_LEVELS, min_n = 0, overall = FALSE) {
  guard_vars(time, status, grp)
  d <- df[!is.na(df[[time]]) & !is.na(df[[status]]) & !is.na(df[[grp]]), , drop = FALSE]
  d$g <- factor(as.character(d[[grp]]), levels = levels_all); d <- d[!is.na(d$g), ]
  cnt <- table(d$g); keep <- names(cnt)[cnt >= max(min_n, 1)]
  dd <- d[d$g %in% keep, , drop = FALSE]; dd$g <- factor(as.character(dd$g), levels = levels_all[levels_all %in% keep])
  dd$time <- dd[[time]] * 12; dd$status <- dd[[status]]; gl <- levels(dd$g)
  if (!nrow(dd)) return(list(groups = character(0), n_total = nrow(d), n_disp = 0, ev_total = sum(d[[status]]), ev_disp = 0, omitted = cnt[cnt > 0], kind = "km"))
  fit <- survfit(Surv(time, status) ~ g, data = dd)
  lr <- function(x) if (length(unique(x$g)) >= 2) { s <- survdiff(Surv(time, status) ~ g, data = x); c(chisq = s$chisq, df = length(unique(x$g)) - 1, p = pchisq(s$chisq, length(unique(x$g)) - 1, lower.tail = FALSE)) } else c(chisq = NA, df = NA, p = NA)
  da <- d; da$time <- da[[time]] * 12; da$status <- da[[status]]; da$g <- droplevels(da$g)
  s <- summary(fit, censored = TRUE)
  st <- if (length(gl) == 1) rep(gl, length(s$time)) else sub("^g=", "", as.character(s$strata))
  cur <- rbind(data.frame(time = 0, y = 1, n.censor = 0, group = gl), data.frame(time = s$time, y = s$surv, n.censor = s$n.censor, group = st))
  cur$group <- factor(cur$group, levels = gl); cur <- cur[order(cur$group, cur$time), ]
  rs <- summary(fit, times = seq(0, X_MAX_M, 12), extend = TRUE)
  rst <- if (length(gl) == 1) rep(gl, length(rs$time)) else sub("^g=", "", as.character(rs$strata))
  risk <- data.frame(time = rs$time, n = rs$n.risk, group = factor(rst, levels = gl))
  tb <- summary(fit)$table; if (is.null(dim(tb))) tb <- matrix(tb, nrow = 1, dimnames = list(gl, names(tb)))
  per <- data.frame(group = gl, n = as.integer(tb[, "records"]), events = as.integer(tb[, "events"]), median_m = unname(tb[, "median"]))
  om <- cnt[cnt > 0 & cnt < min_n]
  ov <- NULL
  if (overall) { fo <- survfit(Surv(time, status) ~ 1, data = da); so <- summary(fo, censored = TRUE)
    ov <- rbind(data.frame(time = 0, y = 1), data.frame(time = so$time, y = so$surv))
    ro <- summary(fo, times = seq(0, X_MAX_M, 12), extend = TRUE); ov_risk <- data.frame(time = ro$time, n = ro$n.risk)
    attr(ov, "risk") <- ov_risk }
  list(curve = cur, risk = risk, per = per, groups = gl, omitted = om, n_total = nrow(d), n_disp = nrow(dd),
       ev_total = sum(d[[status]]), ev_disp = sum(dd$status), lr_disp = lr(dd), lr_all = lr(da), kind = "km", overall = ov)
}
# Aalen-Johansen CIF of AML transformation (cr_status 1), death without AML (2) competing
cif_fit <- function(df, grp = "class", levels_all = CLASS_LEVELS, min_n = 0) {
  d <- df[!is.na(df$cr_time) & !is.na(df[[grp]]), , drop = FALSE]
  d$g <- factor(as.character(d[[grp]]), levels = levels_all); d <- d[!is.na(d$g), ]
  cnt <- table(d$g); keep <- names(cnt)[cnt >= max(min_n, 1)]
  dd <- d[d$g %in% keep, , drop = FALSE]; dd$g <- factor(as.character(dd$g), levels = levels_all[levels_all %in% keep]); gl <- levels(dd$g)
  dd$time <- dd$cr_time * 12
  sf <- survfit(Surv(time, factor(cr_status, 0:2, c("cens", "AML", "death"))) ~ g, data = dd)
  gray <- function(x) { x$g <- droplevels(x$g); if (nlevels(x$g) < 2) return(c(chisq = NA, df = NA, p = NA)); ci <- cuminc(x$cr_time, x$cr_status, group = x$g, cencode = 0)
    c(chisq = unname(ci$Tests[1, "stat"]), df = unname(ci$Tests[1, "df"]), p = unname(ci$Tests[1, "pv"])) }
  s <- summary(sf, censored = TRUE); j <- which(s$states == "AML")
  cur <- rbind(data.frame(time = 0, y = 0, n.censor = 0, group = gl), data.frame(time = s$time, y = s$pstate[, j], n.censor = 0, group = sub("^g=", "", as.character(s$strata))))
  cur$group <- factor(cur$group, levels = gl); cur <- cur[order(cur$group, cur$time), ]
  rs <- summary(survfit(Surv(time, cr_status > 0) ~ g, data = dd), times = seq(0, X_MAX_M, 12), extend = TRUE)
  risk <- data.frame(time = rs$time, n = rs$n.risk, group = factor(sub("^g=", "", as.character(rs$strata)), levels = gl))
  per <- do.call(rbind, lapply(gl, function(x) { y <- dd[dd$g == x, ]; data.frame(group = x, n = nrow(y), events = sum(y$cr_status == 1), competing = sum(y$cr_status == 2)) }))
  s5 <- summary(sf, times = 60, extend = TRUE); per$cif5 <- s5$pstate[, j]
  om <- cnt[cnt > 0 & cnt < min_n]
  list(curve = cur, risk = risk, per = per, groups = gl, omitted = om, n_total = nrow(d), n_disp = nrow(dd),
       ev_total = sum(d$cr_status == 1), ev_disp = sum(dd$cr_status == 1), gray_disp = gray(dd), gray_all = gray(d), kind = "cif")
}

km_plot <- function(f, ylab, palette = PAL_LINE, test_label = NULL, p = NULL, y_max = 1, p_pos = NULL, note = NULL) {
  cur <- f$curve; gl <- f$groups
  g <- ggplot(cur, aes(time, y, colour = group))
  cased <- intersect(gl, PASTEL)
  if (length(cased) && identical(unname(palette[cased]), unname(PAL[cased]))) g <- g + geom_step(data = cur[cur$group %in% cased, ], colour = CASE_COL, linewidth = LW_CURVE + 0.4)
  if (!is.null(f$overall)) g <- g + geom_step(data = f$overall, aes(time, y), inherit.aes = FALSE, colour = OVERALL_COL, linetype = "22", linewidth = LW_CURVE)
  g <- g + geom_step(linewidth = LW_CURVE)
  if (f$kind == "km") { cens <- cur[cur$n.censor > 0 & cur$time <= X_MAX_M, ]; g <- g + geom_point(data = cens, shape = 3, size = 0.55, stroke = 0.25) }
  g <- g + scale_colour_manual(values = palette[gl], limits = gl, guide = "none") +
    scale_x_continuous(breaks = X_BRK, expand = expansion(mult = c(0.02, 0.03))) +
    coord_cartesian(xlim = c(0, X_MAX_M), ylim = c(0, y_max)) +
    labs(x = "Months", y = ylab) + theme_haem()
  g <- g + if (f$kind == "km") scale_y_continuous(breaks = seq(0, 1, 0.25), labels = function(x) sprintf("%.2f", x), expand = expansion(mult = c(0.01, 0.02)))
           else scale_y_continuous(breaks = seq(0, y_max, 0.1), labels = function(x) sprintf("%.1f", x), expand = expansion(mult = c(0.01, 0.02)))
  # test annotation: KM bottom-left (curves start at 1), CIF top-left (curves start at 0)
  lab_txt <- if (is.null(p) || !is.finite(p)) test_label else paste0(if (SHOW_TEST_NAME) paste0(test_label, " ") else "", "P", fmtP_txt(p))
  if (is.null(p_pos)) ap <- auto_pos(f, lab_txt, y_max)
  else ap <- list(side = if (grepl("left", p_pos)) "left" else "right", y = if (grepl("top", p_pos)) y_max else 0.13 * y_max)
  px <- if (ap$side == "left") 2 else X_MAX_M; ph <- if (ap$side == "left") 0 else 1; py <- ap$y; pv <- 1
  if (isTRUE(ap$head)) g <- g + coord_cartesian(xlim = c(0, X_MAX_M), ylim = c(0, y_max * 1.13))
  if (!is.null(test_label)) {
    if (is.null(p) || !is.finite(p)) g <- g + annotate("text", x = px, y = py, label = test_label, hjust = ph, vjust = pv, size = GT(PT_ANNOT), family = FONT)
    else g <- g + annotate("text", x = px, y = py, label = p_expr(test_label, p), parse = TRUE, hjust = ph, vjust = pv, size = GT(PT_ANNOT), family = FONT)
  }
  if (!is.null(note)) g <- g + annotate("text", x = px, y = if (pv == 1) py - 0.09 * y_max else py + 0.09 * y_max, label = note, hjust = ph, vjust = pv, size = GT(PT_ANNOT), family = FONT)
  g
}
# choose the corner whose label box no curve passes through (fewest sampled curve points)
PANEL_W_CM <- 4.0      # approximate plotting-area width; set per figure before building panels
auto_pos <- function(f, label, y_max) {
  w <- min(0.97, nchar(label) * 0.16 / PANEL_W_CM) * X_MAX_M; h <- 0.13 * y_max; pad <- 0.015 * y_max
  curves <- c(split(f$curve, f$curve$group), if (!is.null(f$overall)) list(f$overall))
  hits <- function(x0, x1, y0, y1) { xs <- seq(x0, x1, length.out = 80)
    sum(sapply(curves, function(cv) { cv <- cv[order(cv$time), ]; if (!nrow(cv)) return(0); i <- findInterval(xs, cv$time); ok <- i > 0 & xs <= max(cv$time)
      yy <- cv$y[i[ok]]; sum(yy >= y0 - pad & yy <= y1 + pad) })) }
  ys <- seq(y_max, h, by = -0.025 * y_max)                         # top of the label box, scanning downwards
  sides <- if (f$kind == "cif") c("left", "right") else c("right", "left")
  best <- NULL; bh <- Inf
  for (yt in ys) for (sd in sides) {
    x0 <- if (sd == "left") 0 else X_MAX_M - w; hh <- hits(x0, x0 + w, yt - h, yt)
    if (hh == 0) return(list(side = sd, y = yt, head = FALSE)) }
  list(side = "right", y = y_max * 1.13, head = TRUE)              # no free spot: headroom above the curves
}
# risk table: rows keyed by a coloured line segment (full names are in the shared figure legend,
# rows always in the canonical class order); numbers at 0, 12, ..., 60 months
risk_table <- function(f, palette = PAL_LINE, title = "No. at risk", row_labels = NULL, label_w = 0) {
  r <- f$risk; gl <- f$groups
  if (!is.null(f$overall)) { r <- rbind(data.frame(time = attr(f$overall, "risk")$time, n = attr(f$overall, "risk")$n, group = OVERALL), transform(r, group = as.character(group))); gl <- c(OVERALL, gl) }
  r$gy <- factor(as.character(r$group), levels = rev(gl))
  g <- ggplot(r, aes(time, gy)) + geom_text(aes(label = n), size = GT(PT_RISK), family = FONT, colour = "black") +
    scale_x_continuous(breaks = X_BRK, expand = expansion(mult = c(0.02, 0.03))) +
    labs(x = NULL, y = NULL) + theme_haem() +
    theme(axis.line = element_blank(), axis.ticks = element_blank(), axis.text.x = element_blank(),
          axis.text.y = element_text(size = PT_RISK, colour = "black", hjust = 1, margin = margin(r = 1)), plot.margin = margin(0, 4, 2, 4))
  if (is.null(row_labels)) {
    keys <- data.frame(gy = factor(gl, levels = rev(gl)), group = gl)
    keys$yn <- as.integer(keys$gy); kc <- keys[keys$group != OVERALL, ]; ko <- keys[keys$group == OVERALL, ]
    g <- g + geom_rect(data = kc, aes(xmin = -12.5, xmax = -8, ymin = yn - 0.22, ymax = yn + 0.22, fill = group), colour = ifelse(kc$group %in% PASTEL, CASE_COL, NA), linewidth = 0.2, inherit.aes = FALSE) +
      scale_fill_manual(values = palette[setdiff(gl, OVERALL)], guide = "none") + scale_y_discrete(labels = NULL) + theme(axis.text.y = element_blank())
    if (nrow(ko)) g <- g + geom_segment(data = ko, aes(x = -12.5, xend = -8, y = yn, yend = yn), colour = OVERALL_COL, linetype = "22", linewidth = 0.5, inherit.aes = FALSE)
  } else g <- g + scale_y_discrete(labels = function(x) row_labels[x])
  g + annotate("text", x = -12.5, y = length(gl) + 0.75, label = title, hjust = 0, vjust = 0, size = GT(PT_RISK), family = FONT, fontface = "bold") +
    coord_cartesian(xlim = c(0, X_MAX_M), ylim = c(0.6, length(gl) + 0.4), clip = "off")
}
# one KM/CIF panel: curve over risk table; tag = panel letter
# rows_max: number of risk-table rows of the tallest panel in the same figure row, so that curves
# and row spacing are identical across panels (shorter tables are padded with a spacer)
RT_ROW <- 0.36; RT_PAD <- 1.5; PLOT_H <- 3.6
km_panel_grob <- function(f, tag, ylab, test_label, p, palette = PAL_LINE, y_max = 1, rows_max = NULL, row_labels = NULL, note = NULL, plot_h = PLOT_H, p_pos = NULL) {
  pl <- km_plot(f, ylab, palette, test_label, p, y_max, p_pos = p_pos, note = note) + labs(tag = tag) + tag_theme
  rt <- risk_table(f, palette, row_labels = row_labels)
  nr <- length(f$groups) + !is.null(f$overall); if (is.null(rows_max)) rows_max <- nr
  wrap_plots(pl, rt, plot_spacer(), ncol = 1, heights = c(plot_h, RT_ROW * (nr + RT_PAD), RT_ROW * max(rows_max - nr, 0) + 0.001))
}
# ledger helper for a km/cif fit
log_fit <- function(figure, panel, f, test = c("disp", "all"), population = "", printed_test = TRUE) {
  test <- match.arg(test)
  if (!length(f$groups)) { num(figure, panel, "n_total_not_drawn", f$n_total, note = paste(population, "- no group reaches the display threshold"))
    for (i in seq_along(f$omitted)) num(figure, panel, "omitted_n", f$omitted[[i]], names(f$omitted)[i], note = "not drawn / not tested"); return(invisible(NULL)) }
  num(figure, panel, "n_total", f$n_total, note = population); num(figure, panel, "n_displayed", f$n_disp)
  num(figure, panel, "events_total", f$ev_total); num(figure, panel, "events_displayed", f$ev_disp)
  tt <- if (f$kind == "km") (if (test == "disp") f$lr_disp else f$lr_all) else (if (test == "disp") f$gray_disp else f$gray_all)
  num(figure, panel, paste0(if (f$kind == "km") "logrank" else "gray", "_p_", test), tt["p"], printed = if (printed_test) paste0("P", fmtP_txt(tt["p"])) else NA)
  num(figure, panel, paste0(if (f$kind == "km") "logrank" else "gray", "_chisq_", test), tt["chisq"]); num(figure, panel, paste0("df_", test), tt["df"])
  for (i in seq_len(nrow(f$per))) { num(figure, panel, "group_n", f$per$n[i], f$per$group[i]); num(figure, panel, "group_events", f$per$events[i], f$per$group[i]) }
  for (i in seq_along(f$omitted)) num(figure, panel, "omitted_n", f$omitted[[i]], names(f$omitted)[i], note = "not drawn / not tested")
  for (i in seq_len(nrow(f$risk))) num(figure, panel, "n_at_risk", f$risk$n[i], paste0(f$risk$group[i], " @", f$risk$time[i], "m"), printed = f$risk$n[i])
  if (!is.null(f$overall)) { ro <- attr(f$overall, "risk"); for (i in seq_len(nrow(ro))) num(figure, panel, "n_at_risk", ro$n[i], paste0(OVERALL, " @", ro$time[i], "m"), printed = ro$n[i]) }
  invisible(tt)
}

# ---- legends ---------------------------------------------------------------------------------
# legend labels as markdown, derived from the class names of SETUP (gene symbols italic; optional line break for
# narrow cells), so that renamed classes in a later label/naming version need no code change
md_wrap <- function(x, w = 24) vapply(x, function(s) { if (nchar(s) <= w) return(s); sp <- gregexpr("[ /]", s)[[1]]; sp <- sp[sp > 0]; if (!length(sp)) return(s)
  k <- sp[which.min(abs(sp - nchar(s) / 2))]; if (substr(s, k, k) == "/") paste0(substr(s, 1, k), "<br>", substr(s, k + 1, nchar(s))) else paste0(substr(s, 1, k - 1), "<br>", substr(s, k + 1, nchar(s))) }, "")
md_genes <- function(x) { for (g in GENES32) x <- gsub(paste0("\\b", g, "\\b"), paste0("*", g, "*"), x, perl = TRUE); x <- gsub("\\*/\\*", "/", x); x }
# display names: internal level names unless MARCS_CLASS_NAMES points to a CSV with columns internal_level, display_v3 (or display)
CLASS_DISPLAY <- setNames(CLASS_LEVELS, CLASS_LEVELS)
.cn <- Sys.getenv("MARCS_CLASS_NAMES", file.path(MARCS_ROOT, "docs/class_names.csv"))   # "" = internal names
if (nzchar(.cn)) { .t <- read.csv(.cn, stringsAsFactors = FALSE, check.names = FALSE); .dc <- intersect(c("display", "display_v3"), names(.t))[1]
  stopifnot(!is.na(.dc), all(CLASS_LEVELS %in% .t$internal_level)); CLASS_DISPLAY <- setNames(.t[[.dc]][match(CLASS_LEVELS, .t$internal_level)], CLASS_LEVELS)
  message("class display names from ", .cn) }
CLASS_MD <- setNames(md_genes(CLASS_DISPLAY), CLASS_LEVELS)
# two-line abbreviations for axis/stratum labels (narrow columns); known display names map to fixed abbreviations,
# any other display name falls back to its wrapped full form. The figure legends spell the abbreviations out.
ABBR <- c("secondary-type AML" = "secondary-<br>type AML", "ASXL1-dominant dysplastic" = "ASXL1-<br>dominant", "oligomutated" = "oligo-<br>mutated", "TP53-complex" = "TP53-<br>complex", "RUNX1/BCOR high-blast" = "RUNX1/<br>BCOR", "spliceosome–chromatin myelodysplasia-related" = "splic.–<br>chrom.",
          "U2AF1/ASXL1 dysplastic" = "U2AF1/<br>ASXL1", "NPM1-mutant AML" = "NPM1-<br>mutant", "oligomutated MDS/AML" = "oligo-<br>mutated",
          "rearrangement-defined AML" = "rearr.-<br>defined", "low-blast myelodysplastic/CMML-like" = "CMML-<br>like", "SF3B1-dominant low-blast MDS" = "SF3B1-<br>dominant",
          "SRSF2-dominant" = "SRSF2-<br>dominant", "ASXL1-dysplastic" = "ASXL1-<br>dysplastic", "TET2-dominant" = "TET2-<br>dominant", "SF3B1-dominant" = "SF3B1-<br>dominant", "TET2-dominant low-blast" = "TET2-<br>dominant", "fusion-enriched AML" = "fusion-<br>enriched")
CLASS_ABBR_MD <- setNames(md_genes(ifelse(CLASS_DISPLAY %in% names(ABBR), ABBR[CLASS_DISPLAY], md_wrap(CLASS_DISPLAY, 10))), CLASS_LEVELS)
CLASS_MD_WRAP <- setNames(md_genes(md_wrap(CLASS_DISPLAY)), CLASS_LEVELS)
class_legend <- function(classes = CLASS_LEVELS, ncol = 2, title = NULL, wrap = FALSE, overall = FALSE, just = c(0.5, 0.5)) {
  labs_md <- if (wrap) CLASS_MD_WRAP[classes] else CLASS_MD[classes]
  outl <- ifelse(classes %in% PASTEL, CASE_COL, NA)
  d <- data.frame(x = seq_along(classes), y = 1, k = factor(classes, levels = classes))
  # invisible data: the cell is a void plot whose legend is drawn inside it, built on the output device
  g <- ggplot(d, aes(x, y, fill = k)) + geom_tile(alpha = 0) +
    scale_fill_manual(values = PAL[classes], labels = unname(labs_md), name = title, drop = FALSE) +
    guides(fill = guide_legend(ncol = ncol, byrow = TRUE, order = 1, override.aes = list(colour = outl, linewidth = 0.25, alpha = 1)))
  if (overall) { d2 <- data.frame(x = 1:2, y = 1, o = OVERALL)
    g <- g + geom_line(data = d2, aes(x, y, linetype = o), colour = OVERALL_COL, linewidth = LW_CURVE, alpha = 0, inherit.aes = FALSE) +
      scale_linetype_manual(values = setNames("22", OVERALL), name = NULL, labels = "whole stratum") +
      guides(linetype = guide_legend(order = 2, override.aes = list(linewidth = 0.5, alpha = 1))) }
  g <- g + theme_void(base_family = FONT) + theme(legend.position = "inside", legend.position.inside = just, legend.justification = just,
      legend.direction = "vertical", legend.box = "vertical", legend.box.just = "left",
      legend.text = element_markdown(size = PT_LEG, lineheight = 1.05, family = FONT), legend.title = element_text(size = PT_LEG, face = "bold"),
      legend.key.width = unit(4.5, "mm"), legend.key.height = unit(2.2, "mm"), legend.key.spacing.y = unit(1, "mm"), legend.key.spacing.x = unit(1.5, "mm"),
      legend.spacing.y = unit(1.5, "mm"), legend.margin = margin(0, 0, 0, 0), plot.margin = margin(0, 0, 0, 0))
  free(g)   # excluded from patchwork panel alignment; still converted on the output device
}

# markdown text (ggtext/gridtext) is measured when the grob is built: build legends on a Cairo device
# with the figure font so that the metrics match the final PNG/TIFF/PDF devices
get_legend_cairo <- function(g) {
  tf <- tempfile(fileext = ".png"); png(tf, width = 4, height = 4, units = "in", res = 72, type = "cairo-png", family = FONT)
  on.exit({ dev.off(); unlink(tf) })
  wrap_elements(full = cowplot::get_legend(g))
}

# generic legend for non-class groupings (treatment arms, blast tiers, quartiles, inside/outside)
group_legend <- function(groups, palette, labels = groups, ncol = 1, title = NULL, just = c(0, 0.5)) {
  d <- data.frame(x = seq_along(groups), y = 1, k = factor(groups, levels = groups))
  g <- ggplot(d, aes(x, y, fill = k)) + geom_tile(alpha = 0) +
    scale_fill_manual(values = palette[groups], labels = unname(labels), name = title, drop = FALSE) +
    guides(fill = guide_legend(ncol = ncol, byrow = TRUE, override.aes = list(alpha = 1))) +
    theme_void(base_family = FONT) + theme(legend.position = "inside", legend.position.inside = just, legend.justification = just,
      legend.text = element_markdown(size = PT_LEG, family = FONT), legend.title = element_text(size = PT_LEG, face = "bold"),
      legend.key.width = unit(4.5, "mm"), legend.key.height = unit(2.2, "mm"), legend.key.spacing.y = unit(1, "mm"), legend.key.spacing.x = unit(2, "mm"), plot.margin = margin(0, 0, 0, 0))
  free(g)
}

# ---- forest plot helper (for the planned cause-specific HR and subgroup delta-c figures) -------------
# d: data.frame(label, est, lo, hi, group (optional facet / colour key), txt (optional right-hand text));
# log = TRUE for hazard ratios (reference line at 1), FALSE for differences (reference line at 0)
forest_panel <- function(d, xlab, log = TRUE, ref = if (log) 1 else 0, colour = NULL, facet = NULL, txt_x = NULL, xlim = NULL) {
  d$label <- factor(d$label, levels = rev(unique(d$label)))
  g <- ggplot(d, aes(est, label)) + geom_vline(xintercept = ref, linetype = "22", linewidth = LW_AXIS, colour = "grey40") +
    geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0, linewidth = LW_CURVE, colour = "black")
  g <- if (is.null(colour)) g + geom_point(shape = 22, size = 1.8, fill = "black", colour = "black")
       else g + geom_point(aes(fill = .data[[colour]]), shape = 22, size = 1.8, colour = "black") + scale_fill_manual(values = PAL, guide = "none")
  if (log) g <- g + scale_x_log10()
  if (!is.null(xlim)) g <- g + coord_cartesian(xlim = xlim, clip = "off")
  if (!is.null(d$txt) && !is.null(txt_x)) g <- g + geom_text(aes(x = txt_x, label = txt), hjust = 0, size = GT(PT_ANNOT), family = FONT)
  if (!is.null(facet)) g <- g + facet_grid(rows = vars(.data[[facet]]), scales = "free_y", space = "free_y", switch = "y")
  g + labs(x = xlab, y = NULL) + theme_haem() + theme(axis.text.y = element_markdown(size = PT_TICK, colour = "black"), strip.placement = "outside")
}

# ---- output -----------------------------------------------------------------------------------
# PNG (600 dpi, RGB), TIFF (600 dpi, LZW), PDF (cairo, vector) at exact print size (cm)
save_haem <- function(p, name, dir, w_cm = W2, h_cm) {
  stopifnot(h_cm <= 26)
  wi <- w_cm / 2.54; hi <- h_cm / 2.54
  png(file.path(dir, paste0(name, ".png")), width = wi, height = hi, units = "in", res = DPI, type = "cairo-png", family = FONT, bg = "white"); print(p); dev.off()
  tiff(file.path(dir, paste0(name, ".tiff")), width = wi, height = hi, units = "in", res = DPI, type = "cairo", compression = "lzw", family = FONT, bg = "white"); print(p); dev.off()
  cairo_pdf(file.path(dir, paste0(name, ".pdf")), width = wi, height = hi, family = FONT); print(p); dev.off()
  message(sprintf("saved %s/%s (%.1f x %.1f cm, %d dpi)", basename(dir), name, w_cm, h_cm, DPI))
}
