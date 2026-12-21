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
# Figure 5 (v3) — cause-specific hazard ratios (AML transformation; death without AML) by class versus oligomutated MDS/AML,
#   Lunn–McNeil class x cause models (REPORT_D items 1 and 15). Values are read from the REPORT_D tables; per-class n and
#   events are recomputed from the patient data on the same populations and checked against the tables (check_numbers.R).
#   (A) whole IWG-PM cohort with an IPSS-M score, classes >=40 patients in IWG-PM; cause-varying age + IPSS-M RCS(4)
#       [D3_item01_LunnMcNeil_csHR / _tests, label "IWG-PM whole cohort with IPSS-M score, ..."; n = 2,205]
#   (B) lower-risk IPSS-M VL/L/ML, 2,201 continuous-score set, classes >=10; cause-varying IPSS-M RCS(4) + age RCS(4) + sex
#       [D15_key_conditional_HR (population VL/L/ML, variant primary; cause-specific Cox = fully interacted Lunn–McNeil),
#        D15_key_conditional_LunnMcNeil (interaction), D15_key_conditional_tests; n = 1,231]
#   (C) higher-risk IPSS-M VH+H (IWG-PM matrix category), classes >=10; cause-varying age
#       [D3_item01_LunnMcNeil_csHR / _tests, label "IWG-PM IPSS-M Very-High + High"; n = 757]
#   Sparse rule: a class-cause estimate based on fewer than 5 events is not drawn (marked with a dagger).
source(file.path(MARCS_ROOT, "pipeline/figure_code/00_style.R"))
source(file.path(MARCS_ROOT, "pipeline/figure_code/forest_tools.R"))
suppressPackageStartupMessages(library(Hmisc, warn.conflicts = FALSE, quietly = TRUE))
FIG <- FIGID[["fig5"]]; REF <- "oligomutated MDS/AML"; MIN_EV <- 5; XL <- c(0.1, 6)
keep_classes <- function(d, min_n) { k <- names(which(table(d$class) >= min_n)); d <- d[d$class %in% k, ]; d$class <- droplevels(d$class); d }
m <- master; b <- m[m$cohort == "Bernard", ]
popA <- keep_classes(b, 40); popA <- popA[!is.na(popA$IPSSM_score), ]
popB <- keep_classes(m[m$in_ipssm_2201 & m$ipssm_cat %in% c("IPSSM_Very-Low", "IPSSM_Low", "IPSSM_Moderate-Low"), ], 10)
popC <- keep_classes(b[!is.na(b$ipssm_bernard_matrix) & b$ipssm_bernard_matrix %in% c("IPSSM_Very-High", "IPSSM_High"), ], 10)
d3 <- td("D3_item01_LunnMcNeil_csHR.csv"); d3t <- td("D3_item01_LunnMcNeil_tests.csv")
h15 <- td("D15_key_conditional_HR.csv"); l15 <- td("D15_key_conditional_LunnMcNeil.csv"); t15 <- td("D15_key_conditional_tests.csv")
LA <- "IWG-PM whole cohort with IPSS-M score, classes >=40, age + IPSS-M RCS x cause"; LC <- "IWG-PM IPSS-M Very-High + High"
hr_tab <- function(panel) {
  if (panel == "B") { h <- h15[h15$population == "VL/L/ML" & h15$variant == "primary" & h15$model %in% c("csHR AML", "csHR death w/o AML"), ]
    data.frame(class = h$term, cause = ifelse(h$model == "csHR AML", "AML", "death"), hr = h$HR, lo = h$lo, hi = h$hi, stringsAsFactors = FALSE) }
  else { h <- d3[d3$label == (if (panel == "A") LA else LC), ]
    data.frame(class = h$class, cause = ifelse(h$cause == "AML transformation", "AML", "death"), hr = h$csHR, lo = h$lo, hi = h$hi, stringsAsFactors = FALSE) } }
inter <- list(A = d3t[d3t$label == LA, ], B = l15[l15$population == "VL/L/ML", ], C = d3t[d3t$label == LC, ])
pops <- list(A = popA, B = popB, C = popC)
# verification of panel B: Lunn-McNeil fit on the recomputed population reproduces the D15 cause-specific Cox HRs
source(file.path(MARCS_ROOT, "pipeline/class_analyses/D_helpers.R"))
pb <- add_splines(popB); pb$SEXm <- as.integer(pb$SEX == "M"); pb$class <- relevel(pb$class, ref = REF)
lmB <- lunn_mcneil(pb, c(IPSSM_S, AGE_S, "SEXm"), "check")
fmt_hr <- function(h, l, u) sprintf("%.2f (%.2f–%.2f)", h, l, u)
blocks <- list(); YL <- list()
for (pn in c("A", "B", "C")) {
  d <- pops[[pn]]; ht <- hr_tab(pn); it <- inter[[pn]]
  cls <- CLASS_LEVELS[CLASS_LEVELS %in% levels(d$class)]; cls <- c(REF, setdiff(cls, REF))
  num(FIG, pn, "n_total", nrow(d)); num(FIG, pn, "AML_total", sum(d$cr_status == 1)); num(FIG, pn, "death_noAML_total", sum(d$cr_status == 2))
  num(FIG, pn, "interaction_p", it$interaction_p, printed = paste0("P", fmtP_txt(it$interaction_p))); num(FIG, pn, "interaction_chisq", it$interaction_chisq); num(FIG, pn, "interaction_df", it$interaction_df)
  SP <- 2.7; rows <- list(); y0 <- SP * length(cls) - 1
  for (j in seq_along(cls)) { cl <- cls[j]; dd <- d[d$class == cl, ]; ya <- y0 - SP * (j - 1); ev <- c(AML = sum(dd$cr_status == 1), death = sum(dd$cr_status == 2))
    num(FIG, pn, "class_n", nrow(dd), cl, printed = nrow(dd))
    for (cz in c("AML", "death")) { r <- ht[ht$class == cl & ht$cause == cz, ]; yy <- if (cz == "AML") ya else ya - 1
      num(FIG, pn, paste0("events_", cz), ev[[cz]], cl, printed = ev[[cz]])
      isref <- cl == REF; sparse <- !isref && ev[[cz]] < MIN_EV
      if (!isref) { num(FIG, pn, paste0("csHR_", cz), r$hr, cl, printed = if (sparse) "†" else sprintf("%.2f", r$hr), note = if (sparse) "not drawn (<5 events)" else "")
        num(FIG, pn, paste0("lo_", cz), r$lo, cl); num(FIG, pn, paste0("hi_", cz), r$hi, cl) }
      rows[[length(rows) + 1]] <- data.frame(y = yy, class = cl, cause = cz, n = if (cz == "AML") comma0(nrow(dd)) else NA, ev = comma0(ev[[cz]]),
        causelab = if (cz == "AML") "AML" else "Death w/o AML", hr = if (isref || sparse) NA else r$hr, lo = if (isref || sparse) NA else r$lo, hi = if (isref || sparse) NA else r$hi,
        hrtxt = if (isref) (if (cz == "AML") "1 (reference)" else "") else if (sparse) "† (<5 events)" else fmt_hr(r$hr, r$lo, r$hi),
        lab = if (cz == "AML") paste0(CLASS_MD_WRAP[cl], if (isref) "<br>(reference)" else "") else NA, key = if (cz == "AML") cl else NA, stringsAsFactors = FALSE) } }
  rows <- do.call(rbind, rows)
  if (pn == "B") for (i in seq_len(nrow(lmB$hr))) num(FIG, "B", paste0("reproduced_csHR_", ifelse(lmB$hr$cause[i] == "AML transformation", "AML", "death")), lmB$hr$csHR[i], lmB$hr$class[i], note = "Lunn-McNeil refit (verification, not printed)")
  # labels sit between the two cause lines
  rows$ylab <- rows$y - 0.5
  ylim <- c(-0.9, y0 + 2.0); YL[[pn]] <- diff(ylim)
  lr <- rows; lr$y <- lr$ylab
  cA <- txt_col(lr, "lab", "Class", x = 0.08, header_x = 0.12, ylim = ylim, md = TRUE, tag = pn, key = "key")
  cN <- txt_col(lr, "n", "n", hjust = 1, ylim = ylim)
  cC <- txt_col(rows, "causelab", "Cause", ylim = ylim)
  cE <- txt_col(rows, "ev", "Events", hjust = 1, ylim = ylim)
  cH <- txt_col(rows, "hrtxt", "csHR (95% CI)", ylim = ylim)
  fd <- clip_ci(rows[!is.na(rows$hr), ], XL)
  ptxt <- sprintf('"Class × cause interaction "*italic(P)*"%s"', fmtP_txt(it$interaction_p))
  fp <- ggplot(fd, aes(hr, y)) + annotate("segment", x = 1, xend = 1, y = ylim[1], yend = y0 + 0.6, linetype = "22", linewidth = LW_AXIS, colour = "grey40") +
    geom_segment(aes(x = lo_c, xend = hi_c, yend = y), linewidth = LW_CURVE, colour = "black") +
    geom_segment(data = fd[fd$arr_hi, ], aes(x = hi_c / 1.25, xend = hi_c, yend = y), linewidth = LW_CURVE, arrow = arrow(length = unit(1.1, "mm"), type = "closed")) +
    geom_segment(data = fd[fd$arr_lo, ], aes(x = lo_c * 1.25, xend = lo_c, yend = y), linewidth = LW_CURVE, arrow = arrow(length = unit(1.1, "mm"), type = "closed")) +
    geom_point(aes(shape = cause), size = 1.9, stroke = 0.45, fill = "black", colour = "black", data = fd[fd$cause == "AML", ]) +
    geom_point(aes(shape = cause), size = 1.9, stroke = 0.45, fill = "white", colour = "black", data = fd[fd$cause == "death", ]) +
    scale_shape_manual(values = c(AML = 22, death = 21), guide = "none") +
    annotate("text", x = sqrt(XL[1] * XL[2]), y = ylim[2] - 0.15, label = ptxt, parse = TRUE, vjust = 1, size = GT(PT_ANNOT), family = FONT) +
    scale_x_log10(limits = XL, breaks = c(0.1, 0.25, 0.5, 1, 2, 4), labels = c("0.1", "0.25", "0.5", "1", "2", "4"), expand = c(0, 0)) +
    scale_y_continuous(limits = ylim, expand = c(0, 0)) + coord_cartesian(clip = "off") +
    labs(x = if (pn == "C") "Cause-specific hazard ratio vs oligomutated (log scale)" else NULL, y = NULL) + theme_haem() +
    theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), axis.line.y = element_blank(), plot.margin = margin(0, 6, 0, 2))
  blocks[[pn]] <- wrap_plots(cA, cN, cC, cE, fp, cH, nrow = 1, widths = c(4.3, 1.1, 1.9, 1.0, 5.0, 2.6))
}
legd <- data.frame(x = c(1, 2), y = 1, cause = c("AML transformation", "death without AML"))
leg <- ggplot(legd, aes(x, y, shape = cause, fill = cause)) + geom_point(size = 1.9, stroke = 0.45, alpha = 0) +
  scale_shape_manual(values = c(22, 21), name = NULL) + scale_fill_manual(values = c("black", "white"), name = NULL) +
  guides(shape = guide_legend(override.aes = list(alpha = 1, size = 2.2, fill = c("black", "white"))), fill = "none") +
  theme_void(base_family = FONT) + theme(legend.position = "inside", legend.position.inside = c(0.5, 0.5), legend.direction = "horizontal",
    legend.text = element_text(size = PT_LEG), legend.key.spacing.x = unit(4, "mm"))
hh <- unlist(YL); fig <- wrap_plots(blocks$A, blocks$B, blocks$C, free(leg), ncol = 1, heights = c(hh, 2.2))
save_haem(fig, FIG, DIR_MAIN, W2, 0.34 * sum(hh) + 2.4)
write_numbers(FIG, DIR_MAIN)
