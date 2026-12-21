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
# Supplementary Figure S14 — gain in discrimination from adding class to clinical reference models (label_analyses C6;
# replaces 29 Sep Supp Fig 10, which compared against ELN2022 / IPSS-M alone without age or blood counts).
# Apparent delta-c with percentile bootstrap 95% CI (500 resamples) and optimism-corrected delta-c; LRT chi-square (df) on the right.
source(file.path(MARCS_ROOT, "pipeline/figure_code/00_style.R"))
FIG <- FIGID[["added_value"]]
av <- read.csv(ref6("C6_added_value_adjusted_reference.csv"), stringsAsFactors = FALSE)
sel <- list(
  list("AML_3217", "eln2022_s6", FALSE, "AML", "ELN2022"),
  list("AML_3217", "eln2022_s6 + age", FALSE, "AML", "ELN2022 + age"),
  list("AML_3217", "eln2022_s6 + age + sex", TRUE, "AML", "ELN2022 + age + sex, cohort-stratified"),
  list("AML_3217", "eln2022_s6 + age + blasts + Hb + PLT + WBC", FALSE, "AML", "ELN2022 + age + blasts + Hb + PLT + WBC"),
  list("AML_3217", "class + age + blasts + Hb + PLT + WBC", FALSE, "AML", "Reverse: ELN2022 added to class + age + counts"),
  list("MDS_2201_cont", "IPSSM_score", FALSE, "MDS", "IPSS-M score"),
  list("MDS_2201_cont", "IPSSM_score + age", FALSE, "MDS", "IPSS-M score + age"),
  list("MDS_2201_cont", "IPSSM_score + age + blasts + Hb + PLT + WBC", FALSE, "MDS", "IPSS-M score + age + blasts + Hb + PLT + WBC"),
  list("MDS_2201_cat", "ipssm_cat + age", FALSE, "MDS", "IPSS-M category + age"),
  list("MDS_2201_cont", "class + age + blasts + Hb + PLT + WBC", FALSE, "MDS", "Reverse: IPSS-M added to class + age + counts"),
  list("MDS_2902_cont", "IPSSM_score + age", FALSE, "MDSX", "IPSS-M score + age"),
  list("MDS_2902_cont", "IPSSM_score + age + blasts + Hb + PLT + WBC", TRUE, "MDSX", "IPSS-M score + age + counts, cohort-stratified"))
d <- do.call(rbind, lapply(sel, function(s) { r <- av[av$subset == s[[1]] & av$reference == s[[2]] & av$stratified_by_cohort == s[[3]], ]; stopifnot(nrow(r) == 1)
  data.frame(grp = s[[4]], label = s[[5]], n = r$n, events = r$events, chisq = r$LRT_chisq, df = r$LRT_df, p = r$LRT_p, dc = r$delta_c, lo = r$delta_c_boot_lo, hi = r$delta_c_boot_hi, corr = r$delta_c_optimism_corrected) }))
GL <- c(AML = sprintf("**AML** (n = %s)", comma0(unique(d$n[d$grp == "AML"]))), MDS = sprintf("**MDS, IWG-PM** (n = %s)", comma0(unique(d$n[d$grp == "MDS"]))),
        MDSX = sprintf("**MDS, IWG-PM + Kewan et al** (n = %s)", comma0(unique(d$n[d$grp == "MDSX"]))))
d$label <- sub("^(ELN2022|IPSS-M score|IPSS-M category) \\+ ", "\\1 + ", d$label)
fmt_dc <- function(x) ifelse(abs(x) < 0.001, sprintf("%.4f", x), sprintf("%.3f", x))
for (i in seq_len(nrow(d))) { g <- paste(d$grp[i], d$label[i], sep = " | ")
  num(FIG, "A", "n", d$n[i], g); num(FIG, "A", "LRT_chisq", d$chisq[i], g, printed = sprintf("%.1f", d$chisq[i])); num(FIG, "A", "LRT_df", d$df[i], g, printed = d$df[i])
  num(FIG, "A", "delta_c", d$dc[i], g, printed = fmt_dc(d$dc[i])); num(FIG, "A", "delta_c_corrected", d$corr[i], g, printed = fmt_dc(d$corr[i])); num(FIG, "A", "delta_c_lo", d$lo[i], g); num(FIG, "A", "delta_c_hi", d$hi[i], g) }
# rows: a header row per group, then its models
rows <- do.call(rbind, lapply(names(GL), function(g) rbind(data.frame(grp = g, label = GL[[g]], hdr = TRUE, dc = NA, lo = NA, hi = NA, corr = NA, chisq = NA, df = NA),
                                                         transform(d[d$grp == g, c("grp", "label", "dc", "lo", "hi", "corr", "chisq", "df")], hdr = FALSE)[, c("grp", "label", "hdr", "dc", "lo", "hi", "corr", "chisq", "df")])))
rows$y <- rev(seq_len(nrow(rows))); rows$lab <- ifelse(rows$hdr, rows$label, paste0("&nbsp;&nbsp;&nbsp;", rows$label))
YL <- c(0.4, nrow(rows) + 0.9)
pl <- ggplot(rows, aes(0, y)) + ggtext::geom_richtext(aes(label = lab), hjust = 0, vjust = 0.5, size = GT(PT_TICK), family = FONT, fill = NA, label.colour = NA, label.padding = unit(0, "pt")) +
  scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) + scale_y_continuous(limits = YL, expand = c(0, 0)) + theme_void(base_family = FONT) + coord_cartesian(clip = "off")
it <- rows[!rows$hdr, ]
pf <- ggplot(it, aes(dc, y)) + geom_vline(xintercept = 0, linetype = "22", linewidth = LW_AXIS, colour = "grey40") +
  geom_errorbar(aes(xmin = lo, xmax = hi), width = 0, linewidth = LW_CURVE, orientation = "y") +
  geom_point(shape = 22, size = 2, fill = "black") + geom_point(aes(x = corr), shape = 23, size = 1.8, fill = "white", colour = "black", stroke = 0.4) +
  scale_x_continuous(limits = c(-0.004, 0.036), breaks = seq(0, 0.03, 0.01), expand = c(0, 0)) + scale_y_continuous(limits = YL, expand = c(0, 0)) +
  labs(x = "\u0394c", y = NULL) + theme_haem() + theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), axis.line.y = element_blank())
tx <- function(col, head, w) ggplot(it, aes(1, y)) + geom_text(aes(label = .data[[col]]), hjust = 1, size = GT(PT_TICK), family = FONT) +
  annotate("text", x = 1, y = nrow(rows) + 0.75, label = head, hjust = 1, vjust = 1, size = GT(PT_TICK), family = FONT, fontface = "bold") +
  scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) + scale_y_continuous(limits = YL, expand = c(0, 0)) + theme_void(base_family = FONT) + coord_cartesian(clip = "off")
it$t1 <- sprintf("%.1f (%d)", it$chisq, it$df); it$t2 <- fmt_dc(it$dc); it$t3 <- fmt_dc(it$corr)
p <- wrap_plots(pl, pf, tx("t1", "LRT \u03c7\u00b2 (df)", 1), tx("t2", "\u0394c", 1), tx("t3", "Corrected \u0394c", 1), nrow = 1, widths = c(6.9, 3.7, 2.0, 1.2, 2.1)) &
  theme(plot.margin = margin(4, 2, 2, 2))
save_haem(p, FIG, DIR_SUPP, W2, 8.5)
write_numbers(FIG, DIR_SUPP)
