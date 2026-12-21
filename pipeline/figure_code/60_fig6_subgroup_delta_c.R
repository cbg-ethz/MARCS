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
# Figure 6 (v3) — subgroup forest of the optimism-corrected gain in Harrell's c (delta c, shifted-percentile 95% CI, 500 resamples)
#   when class is added to a clinical reference model (score + age + marrow blasts + Hb + log PLT + log WBC); endpoint OS.
#   (A) AML, reference ELN2022 (Tazi cohort, S6 coding): all Tazi [D9_item11_TaziOnly_ELN2022_added_value, n = 3,096];
#       ELN2022 favorable / intermediate / adverse (ELN constant within stratum: reference age + blasts + counts) and age groups
#       [D9_item13_subgroup_discrimination, direction "+ class"]; ELN2024 subset, reference ELN2024 [D9_item12_ELN2024_added_value, n = 324].
#       All S6 Tazi patients were intensively treated, so the AML treatment subgroup has one level (= all Tazi) and is not repeated.
#   (B) MDS, reference continuous IPSS-M: cohorts, IPSS-M lower/higher (IWG-PM), ICC 2022 MDS/AML (v3, IWG-PM), age and treatment
#       groups (IPSS-M set; age IWG-PM + Kewan; treatment IWG-PM only, Kewan has no treatment data) [D9_item13_subgroup_discrimination, direction "+ class"].
#   Subgroups with <100 events would be flagged (double dagger, open symbol); none has.
source(file.path(MARCS_ROOT, "pipeline/figure_code/00_style.R"))
source(file.path(MARCS_ROOT, "pipeline/figure_code/forest_tools.R"))
FIG <- FIGID[["subgroup_delta_c"]]; XL <- c(-0.03, 0.18); MIN_EV <- 100
s13 <- td("D9_item13_subgroup_discrimination.csv"); s13 <- s13[s13$direction == "+ class", ]
s11 <- td("D9_item11_TaziOnly_ELN2022_added_value.csv"); s12 <- td("D9_item12_ELN2024_added_value.csv")
REFF <- "score + age + blasts + Hb + PLT + WBC"
pick13 <- function(fam, sg) { r <- s13[s13$subgroup_family == fam & s13$subgroup == sg, ]; stopifnot(nrow(r) == 1); cbind(r, src = "D9_item13_subgroup_discrimination.csv") }
r11 <- s11[s11$item == 11 & s11$set == "Tazi-only, ELN2022 S6 (n=3096)" & s11$reference == REFF & s11$direction == "+ class", ]; stopifnot(nrow(r11) == 1)
r12 <- s12[s12$set == "324 (use_eln2024)" & s12$reference == REFF & s12$direction == "+ class", ]; stopifnot(nrow(r12) == 1)
cols <- c("n", "events", "LRT_chisq", "LRT_df", "LRT_p", "delta_c_corrected", "corrected_ci_lo_shifted", "corrected_ci_hi_shifted", "src")
row <- function(panel, sec, lab, r) data.frame(panel = panel, sec = sec, lab = lab, r[, cols], stringsAsFactors = FALSE)
A <- rbind(row("A", "All patients", "Tazi cohort (ELN2022)", cbind(r11, src = "D9_item11_TaziOnly_ELN2022_added_value.csv")),
           row("A", "ELN2022 risk", "Favorable", pick13("(b) ELN2022", "favorable")),
           row("A", "ELN2022 risk", "Intermediate", pick13("(b) ELN2022", "intermediate")),
           row("A", "ELN2022 risk", "Adverse", pick13("(b) ELN2022", "adverse")),
           row("A", "Age", "<60 years", pick13("(c) age, AML (Tazi)", "<60")),
           row("A", "Age", "60–69 years", pick13("(c) age, AML (Tazi)", "60-69")),
           row("A", "Age", "≥70 years", pick13("(c) age, AML (Tazi)", ">=70")),
           row("A", "ELN2024 subset", "ELN2024-scored (ref. ELN2024)", cbind(r12, src = "D9_item12_ELN2024_added_value.csv")))
B <- rbind(row("B", "Cohort", "IWG-PM", pick13("(a) cohort", "IWG-PM (ref IPSS-M)")),
           row("B", "Cohort", "Kewan et al.", pick13("(a) cohort", "Kewan (ref IPSS-M)")),
           row("B", "IPSS-M group (IWG-PM)", "Lower (VL/L/ML)", pick13("(f) IPSS-M group (IWG-PM)", "lower (VL/L/ML)")),
           row("B", "IPSS-M group (IWG-PM)", "Higher (MH/H/VH)", pick13("(f) IPSS-M group (IWG-PM)", "higher (MH/H/VH)")),
           row("B", "ICC 2022", "MDS/AML (IWG-PM)", pick13("(e) ICC MDS/AML", "v3 assessable (IWG-PM; ref IPSS-M)")),
           row("B", "Age (IWG-PM + Kewan et al.)", "<60 years", pick13("(c) age, MDS (IPSS-M set)", "<60")),
           row("B", "Age (IWG-PM + Kewan et al.)", "60–69 years", pick13("(c) age, MDS (IPSS-M set)", "60-69")),
           row("B", "Age (IWG-PM + Kewan et al.)", "≥70 years", pick13("(c) age, MDS (IPSS-M set)", ">=70")),
           row("B", "Treatment (IWG-PM)", "Intensive", pick13("(d) treatment, MDS (IPSS-M set)", "Intensive")),
           row("B", "Treatment (IWG-PM)", "Non-intensive", pick13("(d) treatment, MDS (IPSS-M set)", "Non-Intensive")),
           row("B", "Treatment (IWG-PM)", "Untreated", pick13("(d) treatment, MDS (IPSS-M set)", "Untreated")))
f3 <- function(x) ifelse(abs(x) < 0.0005, "0.000", sub("^-", "\u2212", sprintf("%.3f", x)))
blk <- list(); YL <- list()
for (D in list(A, B)) {
  pn <- D$panel[1]; secs <- unique(D$sec); ry <- list(); y <- 0
  for (sc in secs) { y <- y - 1; ry[[length(ry) + 1]] <- data.frame(y = y, lab = sc, ff = "bold", n = NA, ev = NA, txt = NA, p = NA, est = NA, lo = NA, hi = NA, sparse = FALSE)
    for (i in which(D$sec == sc)) { y <- y - 1; r <- D[i, ]; sp <- r$events < MIN_EV
      ry[[length(ry) + 1]] <- data.frame(y = y, lab = paste0("   ", r$lab), ff = "plain", n = comma0(r$n), ev = paste0(comma0(r$events), if (sp) "‡" else ""),
        txt = sprintf("%s (%s to %s)", f3(r$delta_c_corrected), f3(r$corrected_ci_lo_shifted), f3(r$corrected_ci_hi_shifted)), p = sub("^=", "", fmtP_txt(r$LRT_p)),
        est = r$delta_c_corrected, lo = r$corrected_ci_lo_shifted, hi = r$corrected_ci_hi_shifted, sparse = sp)
      g <- paste(sc, r$lab, sep = " | ")
      num(FIG, pn, "n", r$n, g, printed = comma0(r$n), note = r$src); num(FIG, pn, "events", r$events, g, printed = comma0(r$events))
      num(FIG, pn, "delta_c_corrected", r$delta_c_corrected, g, printed = f3(r$delta_c_corrected)); num(FIG, pn, "ci_lo", r$corrected_ci_lo_shifted, g, printed = f3(r$corrected_ci_lo_shifted))
      num(FIG, pn, "ci_hi", r$corrected_ci_hi_shifted, g, printed = f3(r$corrected_ci_hi_shifted)); num(FIG, pn, "LRT_p", r$LRT_p, g, printed = fmtP_txt(r$LRT_p))
      num(FIG, pn, "LRT_chisq", r$LRT_chisq, g); num(FIG, pn, "LRT_df", r$LRT_df, g); num(FIG, pn, "lt100_events_flag", as.numeric(sp), g) } }
  ry <- do.call(rbind, ry); ry$y <- ry$y - min(ry$y) + 1; ylim <- c(0.3, max(ry$y) + 1.6); YL[[pn]] <- diff(ylim)
  c1 <- txt_col(ry, "lab", "Subgroup", x = 0, header_x = 0.1, ylim = ylim, fontface_var = "ff", tag = pn)
  c2 <- txt_col(ry, "n", "n", hjust = 1, ylim = ylim); c3 <- txt_col(ry, "ev", "Deaths", hjust = 1, ylim = ylim)
  c5 <- txt_col(ry, "txt", "Corrected Δc (95% CI)", ylim = ylim); c6 <- txt_col(ry, "p", 'bold("LRT")~bolditalic(P)', hjust = 1, ylim = ylim, header_parse = TRUE)
  fd <- clip_ci(ry[!is.na(ry$est), ], XL)
  fp <- ggplot(fd, aes(est, y)) + annotate("segment", x = 0, xend = 0, y = ylim[1], yend = max(ry$y) + 0.5, linetype = "22", linewidth = LW_AXIS, colour = "grey40") +
    geom_segment(aes(x = lo_c, xend = hi_c, yend = y), linewidth = LW_CURVE) +
    geom_point(aes(fill = sparse), shape = 23, size = 2.1, stroke = 0.45, colour = "black") + scale_fill_manual(values = c(`FALSE` = "black", `TRUE` = "white"), guide = "none") +
    scale_x_continuous(limits = XL, breaks = c(0, 0.05, 0.10, 0.15), labels = c("0", "0.05", "0.10", "0.15"), expand = c(0, 0)) +
    scale_y_continuous(limits = ylim, expand = c(0, 0)) + coord_cartesian(clip = "off") +
    labs(x = if (pn == "B") "Optimism-corrected gain in Harrell's c from adding class" else NULL, y = NULL) + theme_haem() +
    theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), axis.line.y = element_blank(), plot.margin = margin(0, 6, 0, 2))
  blk[[pn]] <- wrap_plots(c1, c2, c3, fp, c5, c6, nrow = 1, widths = c(5.0, 1.1, 1.2, 4.4, 3.1, 1.3))
}
hh <- unlist(YL) + c(1.6, 2.6)
fig <- wrap_plots(blk$A, blk$B, ncol = 1, heights = hh)
save_haem(fig, FIG, DIR_SUPP, W2, 0.36 * sum(hh) + 0.4)
write_numbers(FIG, DIR_SUPP)
