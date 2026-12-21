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
# Supplementary Figure S17 (v3, new) — bone marrow blast tier within class, by cohort (REPORT_D item 10; D8_item10_* tables).
#   (A) patients per class x cohort x blast tier (<10%, 10-19%, >=20%); in brackets, Tazi 10-19%: source-AML diagnosis with marrow
#       blasts <20%; Kewan >=20%: ICC/WHO not assessable. (B) OS HR >=20% vs 10-19% and (C) <10% vs 10-19%, within TP53-complex,
#       SRSF2-dominant and oligomutated MDS/AML (the classes with both contrasts in two cohorts), from age-adjusted Cox
#       models: pooled (strata = cohort; the 6 Nov model), Tazi alone, Kewan alone, pooled after S1 (Tazi source-AML <20% removed)
#       and S2 (Kewan >=20% not-assessable removed).
source(file.path(MARCS_ROOT, "pipeline/figure_code/00_style.R"))
source(file.path(MARCS_ROOT, "pipeline/figure_code/forest_tools.R"))
FIG <- FIGID[["tier_cohort"]]
cn <- read.csv(Sys.getenv("MARCS_CLASS_NAMES", file.path(MARCS_ROOT, "docs/class_names.csv")), stringsAsFactors = FALSE, check.names = FALSE)
S2I <- setNames(cn$internal_level, cn$short_6nov)
cnt <- td("D8_item10_tier_by_cohort_counts.csv"); cox <- td("D8_item10_tier_within_class_by_cohort_cox.csv")
stopifnot(all(cnt$class %in% names(S2I)), all(cox$class %in% names(S2I)))
cnt$cl <- S2I[cnt$class]; cox$cl <- S2I[cox$class]
COH <- c(Tazi = "Tazi et al", Bernard = "IWG-PM", Kewan = "Kewan et al"); TIER <- c("<10%", "10-19%", ">=20%"); TLAB <- c("<10", "10–19", "≥20")
# ---- A: counts ----
a <- do.call(rbind, lapply(seq_len(nrow(cnt)), function(i) data.frame(cl = cnt$cl[i], cohort = cnt$cohort[i], tier = TIER, n = unlist(cnt[i, TIER]),
  flag = c(NA, if (cnt$cohort[i] == "Tazi") cnt$tazi_srcAML_lowBM_in_10_19[i] else NA, if (cnt$cohort[i] == "Kewan") cnt$kewan_ge20_not_assessable[i] else NA))))
for (i in seq_len(nrow(a))) { g <- paste(a$cl[i], a$cohort[i], a$tier[i], sep = " | "); num(FIG, "A", "n", a$n[i], g, printed = a$n[i]); if (!is.na(a$flag[i])) num(FIG, "A", "flagged", a$flag[i], g, printed = a$flag[i]) }
a$col <- factor(paste(a$cohort, a$tier), levels = as.vector(t(outer(names(COH), TIER, paste))))
a$cl <- factor(a$cl, levels = rev(CLASS_LEVELS)); a$lab <- ifelse(!is.na(a$flag) & a$flag > 0, sprintf("%s\n(%s)", comma0(a$n), comma0(a$flag)), comma0(a$n))
xl <- setNames(rep(TLAB, 3), levels(a$col))
pA <- ggplot(a, aes(col, cl, fill = pmin(n, 300))) + geom_tile(colour = "white", linewidth = 0.4) +
  geom_text(aes(label = lab, colour = n > 150), size = GT(PT_TICK), family = FONT, lineheight = 0.85) +
  scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "black"), guide = "none") +
  scale_fill_gradient(low = "#F4F1EA", high = "#005F73", limits = c(0, 300), guide = "none") +
  scale_x_discrete(labels = xl, position = "top") + scale_y_discrete(labels = CLASS_MD) +
  annotate("text", x = c(2, 5, 8), y = length(CLASS_LEVELS) + 2.1, label = COH, fontface = "bold", size = GT(PT_TICK), family = FONT) +
  annotate("segment", x = c(3.5, 6.5), xend = c(3.5, 6.5), y = 0.5, yend = length(CLASS_LEVELS) + 0.5, colour = "black", linewidth = 0.4) +
  coord_cartesian(clip = "off", ylim = c(0.5, length(CLASS_LEVELS) + 0.5)) + labs(x = NULL, y = NULL, tag = "A") + theme_haem() + tag_theme +
  theme(axis.text.y = element_markdown(size = PT_TICK), axis.line = element_blank(), axis.ticks = element_blank(), plot.margin = margin(30, 4, 2, 4))
# ---- B, C: HRs ----
CLS <- c("TP53-complex", "RUNX1/BCOR high-blast", "oligomutated MDS/AML")
MOD <- c("pooled: age + strata(cohort) (6 Nov model)" = "Pooled (cohort strata)", "Tazi : age" = "Tazi et al", "Kewan : age" = "Kewan et al",
         "pooled S1+S2: age + strata(cohort)" = "Pooled, after S1 + S2")
rows <- list(); y <- 0
for (cl in CLS) { y <- y - 1; rows[[length(rows) + 1]] <- data.frame(y = y, lab = paste0("**", CLASS_MD[[cl]], "**"), ff = "plain", n = NA, ev = NA, stringsAsFactors = FALSE)
  for (md in names(MOD)) { y <- y - 1; r <- cox[cox$cl == cl & cox$model == md & cox$interval == "all", ]; stopifnot(nrow(r) >= 1)
    rows[[length(rows) + 1]] <- data.frame(y = y, lab = paste0("&nbsp;&nbsp;&nbsp;", MOD[[md]]), ff = "plain", n = comma0(r$n[1]), ev = comma0(r$events[1]), stringsAsFactors = FALSE)
    for (ct in c(">=20%", "<10%")) { z <- r[r$contrast == ct, ]; g <- paste(cl, MOD[[md]], ct, sep = " | ")
      num(FIG, if (ct == ">=20%") "B" else "C", "HR", if (nrow(z)) z$HR else NA, g, printed = if (nrow(z) && is.finite(z$HR)) sprintf("%.2f", z$HR) else "not estimable")
      if (nrow(z)) { num(FIG, if (ct == ">=20%") "B" else "C", "lo", z$lo, g); num(FIG, if (ct == ">=20%") "B" else "C", "hi", z$hi, g) } }
    num(FIG, "B", "n", r$n[1], paste(cl, MOD[[md]], sep = " | "), printed = r$n[1]); num(FIG, "B", "deaths", r$events[1], paste(cl, MOD[[md]], sep = " | "), printed = r$events[1]) } }
rows <- do.call(rbind, rows); rows$y <- rows$y - min(rows$y) + 1; yl <- c(0.4, max(rows$y) + 1.6)
XL <- c(0.15, 8)
est <- function(ct) { d <- do.call(rbind, lapply(CLS, function(cl) do.call(rbind, lapply(names(MOD), function(md) { z <- cox[cox$cl == cl & cox$model == md & cox$interval == "all" & cox$contrast == ct, ]
  data.frame(cl = cl, md = MOD[[md]], hr = if (nrow(z)) z$HR else NA, lo = if (nrow(z)) z$lo else NA, hi = if (nrow(z)) z$hi else NA) }))))
  d$lab <- paste0("&nbsp;&nbsp;&nbsp;", d$md); d$y <- NA
  k <- 0; for (cl in CLS) { k <- k + 1; for (md in MOD) { k <- k + 1; d$y[d$cl == cl & d$md == md] <- max(rows$y) - k + 1 } }
  f2 <- function(x) ifelse(x >= 10, sprintf("%.1f", x), sprintf("%.2f", x)); d$txt <- ifelse(is.finite(d$hr), sprintf("%s (%s–%s)", f2(d$hr), f2(d$lo), f2(d$hi)), "not estimable"); d }
fpan <- function(d, xlab) { fd <- clip_ci(d[is.finite(d$hr), ], XL)
  ggplot(fd, aes(hr, y)) + annotate("segment", x = 1, xend = 1, y = yl[1], yend = max(rows$y) + 0.5, linetype = "22", linewidth = LW_AXIS, colour = "grey40") +
    geom_segment(aes(x = lo_c, xend = hi_c, yend = y), linewidth = LW_CURVE) +
    geom_segment(data = fd[fd$arr_hi, ], aes(x = hi_c / 1.3, xend = hi_c, yend = y), linewidth = LW_CURVE, arrow = arrow(length = unit(1.1, "mm"), type = "closed")) +
    geom_point(shape = 22, size = 1.8, fill = "black") +
    scale_x_log10(limits = XL, breaks = c(0.25, 1, 4), labels = c("0.25", "1", "4"), expand = c(0, 0)) +
    scale_y_continuous(limits = yl, expand = c(0, 0)) + coord_cartesian(clip = "off") + labs(x = xlab, y = NULL) + theme_haem() +
    theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), axis.line.y = element_blank(), plot.margin = margin(0, 5, 0, 2)) }
dB <- est(">=20%"); dC <- est("<10%")
c1 <- txt_col(rows, "lab", "Class / model", header_x = 0.1, ylim = yl, md = TRUE, tag = "B")
c2 <- txt_col(rows, "n", "n", hjust = 1, ylim = yl); c3 <- txt_col(rows, "ev", "Deaths", hjust = 1, ylim = yl)
tB <- txt_col(dB, "txt", "HR (95% CI)", ylim = yl); tC <- txt_col(dC, "txt", "HR (95% CI)", ylim = yl)
fB <- fpan(dB, "HR, ≥20% vs 10–19%"); fC <- fpan(dC, "HR, <10% vs 10–19%") + labs(tag = "C") +
  theme(plot.tag = element_text(size = PT_LETTER, face = "bold", family = FONT), plot.tag.position = c(0.02, 1), plot.tag.location = "panel", plot.tag.justification = c(0, 1))
bc <- wrap_plots(c1, c2, c3, fB, tB, fC, tC, nrow = 1, widths = c(3.9, 0.8, 1.0, 2.7, 2.4, 2.7, 2.4))
fig <- wrap_plots(wrap_elements(full = pA), wrap_elements(full = bc), ncol = 1, heights = c(8.5, 7.5))
save_haem(fig, FIG, DIR_SUPP, W2, 17)
write_numbers(FIG, DIR_SUPP)
