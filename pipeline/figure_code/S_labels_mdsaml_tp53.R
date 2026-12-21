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
# Supplementary Figures (rule-based labels from SETUP; v3 numbers in fig_ids.R):
#   S7 WHO 2022 -> class <- ICC 2022 flow; S13 OS and LFS by class within ICC MDS/AML subtypes;
#   S15 TP53-mutated patients inside versus outside the TP53-complex class.
source(file.path(MARCS_ROOT, "pipeline/figure_code/00_style.R"))
library(ggalluvial); library(ggrepel)
m <- master
fam_fill <- function(x) ifelse(x == "Not assessable", "#D9D9D9", ifelse(grepl("^MDS/AML", x), "#6A3D9A", ifelse(grepl("^AML", x), "#B2182B",
                        ifelse(grepl("^MDS/MPN|^CMML|^aCML", x), "#1B7837", "#2166AC"))))
# ---------------- S4 ----------------
FIG <- FIGID[["who_icc_flow"]]
ord_by_class <- function(lab) { s <- tapply(as.integer(m$class), lab, mean); s <- s[!is.na(s)]; o <- names(sort(s)); c(setdiff(o, "Not assessable"), intersect(o, "Not assessable")) }
m$WHO <- factor(as.character(m$WHO22s), levels = ord_by_class(as.character(m$WHO22s)))
m$ICC <- factor(as.character(m$ICC22s), levels = ord_by_class(as.character(m$ICC22s)))
cb <- m %>% count(WHO, class, ICC, name = "n")
lv <- unique(c(levels(m$WHO), levels(m$ICC))); dcol <- setNames(fam_fill(lv), lv)
tw <- table(m$WHO); ti <- table(m$ICC)
for (e in names(tw)) num(FIG, "A", "WHO2022_n", tw[[e]], e, printed = tw[[e]]); for (e in names(ti)) num(FIG, "A", "ICC2022_n", ti[[e]], e, printed = ti[[e]])
for (cl in CLASS_LEVELS) num(FIG, "A", "class_n", sum(m$class == cl), cl)
for (i in seq_len(nrow(x <- m %>% count(WHO, class)))) num(FIG, "A", "WHO_x_class", x$n[i], paste(x$WHO[i], x$class[i], sep = " | "))
for (i in seq_len(nrow(x <- m %>% count(ICC, class)))) num(FIG, "A", "ICC_x_class", x$n[i], paste(x$ICC[i], x$class[i], sep = " | "))
labw <- setNames(sprintf("%s (%s)", names(tw), comma0(as.integer(tw))), names(tw)); labi <- setNames(sprintf("%s (%s)", names(ti), comma0(as.integer(ti))), names(ti))
CLS_STRAT <- CLASS_ABBR_MD
p4 <- ggplot(cb, aes(axis1 = WHO, axis2 = class, axis3 = ICC, y = n)) +
  geom_alluvium(aes(fill = class), width = 0.18, alpha = 0.7, knot.pos = 0.3) +
  geom_stratum(aes(fill = after_stat(stratum)), width = 0.18, colour = "white", linewidth = 0.2) +
  ggtext::geom_richtext(stat = "stratum", aes(label = after_stat(ifelse(x == 2, CLS_STRAT[as.character(stratum)], NA)),
                        colour = after_stat(ifelse(as.character(stratum) %in% c("NPM1-mutant AML", "oligomutated MDS/AML", "rearrangement-defined AML"), "dark", "light"))),
                        size = GT(PT_TICK), family = FONT, fill = NA, label.colour = NA, label.padding = unit(0, "pt"), lineheight = 0.95, na.rm = TRUE, show.legend = FALSE) +
  scale_colour_manual(values = c(dark = "black", light = "white"), guide = "none") +
  ggrepel::geom_text_repel(stat = "stratum", aes(label = after_stat(ifelse(x == 1, labw[as.character(stratum)], NA))), direction = "y", hjust = 1, nudge_x = -0.13,
                           size = GT(PT_TICK), family = FONT, segment.size = 0.2, segment.colour = "grey45", min.segment.length = 0.15, box.padding = 0.05, force = 0.5, xlim = c(-Inf, 0.9), na.rm = TRUE, seed = 1) +
  ggrepel::geom_text_repel(stat = "stratum", aes(label = after_stat(ifelse(x == 3, labi[as.character(stratum)], NA))), direction = "y", hjust = 0, nudge_x = 0.13,
                           size = GT(PT_TICK), family = FONT, segment.size = 0.2, segment.colour = "grey45", min.segment.length = 0.15, box.padding = 0.05, force = 0.5, xlim = c(3.1, Inf), na.rm = TRUE, seed = 1) +
  scale_fill_manual(values = c(PAL, dcol), guide = "none") +
  scale_x_discrete(limits = c("WHO 2022", "Class", "ICC 2022"), expand = expansion(add = c(1.32, 0.98))) + coord_cartesian(clip = "off") +
  annotate("text", x = 1:3, y = nrow(m) * 1.025, label = c("WHO 2022", "Class", "ICC 2022"), fontface = "bold", size = GT(PT_AXIS), family = FONT) +
  theme_void(base_family = FONT) + theme(plot.margin = margin(4, 4, 4, 4))
save_haem(p4, FIG, DIR_SUPP, W2, 22)
write_numbers(FIG, DIR_SUPP)

# ---------------- S5 (v3 manuscript numbering): ICC 2022 MDS/AML interface — OS (6 Nov main Figure 5), LFS (6 Nov S5), G sensitivity ----------------
# Under labels v3 the ICC MDS/AML patients are all IWG-PM (Kewan 10-19% not assessable), so OS and LFS share one population.
# Display rule: classes with <10 patients in a subtype are not drawn or tested; subtypes without such a class are not drawn.
FIG <- FIGID[["mdsaml"]]
SUBS <- c("MDS/AML-MR-Gen", "MDS/AML-MR-Cyto", "MDS/AML-TP53", "MDS/AML-NOS")
ma <- m[as.character(m$ICC22s) %in% SUBS, ]; mb <- ma[ma$cohort == "Bernard", ]
num(FIG, "all", "n_total", nrow(ma), note = "ICC MDS/AML, all cohorts"); num(FIG, "all", "OS_events", sum(ma$OS_STATUS)); num(FIG, "all", "n_IWGPM", nrow(mb))
num(FIG, "all", "LFS_events", sum(mb$LFS_STATUS)); num(FIG, "all", "n_nonIWGPM", nrow(ma) - nrow(mb), note = "0 expected under v3")
fo <- lapply(SUBS, function(s) km_fit(ma[as.character(ma$ICC22s) == s, ], "OS_YEARS", "OS_STATUS", min_n = 10)); names(fo) <- SUBS
fl <- lapply(SUBS, function(s) km_fit(mb[as.character(mb$ICC22s) == s, ], "LFS_YEARS", "LFS_STATUS", min_n = 10)); names(fl) <- SUBS
drawn <- SUBS[sapply(fo, function(f) length(f$groups) >= 1)]; nd <- length(drawn)
for (s in SUBS) { if (s %in% drawn) { k <- match(s, drawn); log_fit(FIG, LETTERS[k], fo[[s]], "disp", paste("OS", s)); log_fit(FIG, LETTERS[k + nd], fl[[s]], "disp", paste("LFS", s)) }
  else { log_fit(FIG, paste0("not drawn OS: ", s), fo[[s]], "disp", s); log_fit(FIG, paste0("not drawn LFS: ", s), fl[[s]], "disp", s) } }
num(FIG, "all", "n_subtype_not_drawn", sum(!SUBS %in% drawn))
PANEL_W_CM <- 4.0; rmax <- max(sapply(c(fo[drawn], fl[drawn]), function(f) length(f$groups)))
mk <- function(f, tag, yl) { one <- length(f$groups) < 2; km_panel_grob(f, tag, yl, if (one) "No test (one class)" else "Log-rank", if (one) NA else f$lr_disp["p"], rows_max = rmax) }
pp <- c(lapply(seq_len(nd), function(i) mk(fo[[drawn[i]]], LETTERS[i], "Overall survival")),
        lapply(seq_len(nd), function(i) mk(fl[[drawn[i]]], LETTERS[i + nd], "Leukemia-free\nsurvival")))
# (G) sensitivity: OS within MDS/AML-MR-Gen including the provisional ICC labels of Kewan (10-19% blasts, translocations
#     not recorded) and Tazi (source AML, BM <20%, PB not recorded) patients (= D17_item18 "with Kewan MDS/AML (provisional labels)")
icc_any <- ifelse(as.character(m$ICC22s) == "Not assessable", as.character(m$ICC22_prov), as.character(m$ICC22s))
mg <- m[icc_any %in% c("MDS/AML-MR-Gen", "MDS/AML with myelodysplasia-related gene mutations"), ]
for (co in c("Tazi", "Bernard", "Kewan")) num(FIG, "G", "n_cohort", sum(mg$cohort == co), co)
fg <- km_fit(mg, "OS_YEARS", "OS_STATUS", min_n = 10); log_fit(FIG, "G", fg, "disp", "OS MDS/AML-MR-Gen incl. provisional Kewan/Tazi labels")
pG <- km_panel_grob(fg, "G", "Overall survival", "Log-rank", fg$lr_disp["p"], rows_max = length(fg$groups))
shown <- CLASS_LEVELS[CLASS_LEVELS %in% unique(unlist(lapply(c(fo[drawn], fl[drawn], list(fg)), `[[`, "groups")))]
hr <- PLOT_H + RT_ROW * (rmax + RT_PAD); hg <- PLOT_H + RT_ROW * (length(fg$groups) + RT_PAD)
fig <- wrap_plots(c(pp, list(pG, class_legend(shown, ncol = 1))), design = "ABC\nDEF\nGHH", heights = c(hr, hr, hg))
save_haem(fig, FIG, DIR_SUPP, W2, 2 * hr + hg + 0.4)
write_numbers(FIG, DIR_SUPP)

# ---------------- S6 ----------------
FIG <- FIGID[["tp53"]]
IN <- "inside"; OUT <- "outside"; P2 <- c(inside = "#2f0000", outside = "#EE9B00")
icc <- m[m$ICC_TP53_new, ]; icc$grp <- ifelse(icc$class == "TP53-complex", IN, OUT)
mut <- m[m$TP53 == 1, ]; mut$grp <- ifelse(mut$class == "TP53-complex", IN, OUT)
ka <- km_fit(icc, "OS_YEARS", "OS_STATUS", grp = "grp", levels_all = c(IN, OUT)); kb <- km_fit(mut, "OS_YEARS", "OS_STATUS", grp = "grp", levels_all = c(IN, OUT))
log_fit(FIG, "A", ka, "disp", "ICC 2022 TP53 entities"); log_fit(FIG, "B", kb, "disp", "all TP53-mutated")
for (k in list(list("A", ka), list("B", kb))) for (i in 1:2) num(FIG, k[[1]], "median_OS_months", k[[2]]$per$median_m[i], k[[2]]$per$group[i], note = "legend only")
rl <- c(inside = "*TP53*-complex", outside = "other class")
PANEL_W_CM <- 4.2
pa <- km_panel_grob(ka, "A", "Overall survival", "Log-rank", ka$lr_disp["p"], palette = P2, rows_max = 2)
pb <- km_panel_grob(kb, "B", "Overall survival", "Log-rank", kb$lr_disp["p"], palette = P2, rows_max = 2)
al <- read.csv(ref6("C5_allelic_state_inside_outside.csv")); al <- al[al$group %in% c("IWG-PM TP53-mutated", "IWG-PM ICC TP53 (new)"), ]
al <- bind_rows(lapply(seq_len(nrow(al)), function(i) data.frame(set = al$group[i], side = ifelse(al$inside[i], IN, OUT), state = c("multi-hit", "single-hit"),
                 n = c(al$multi[i], al$n[i] - al$multi[i]), tot = al$n[i], p = al$p_fisher[i])))
# recompute from the patient data and log both (check_numbers compares)
bw <- m[m$cohort == "Bernard", ]
for (s in unique(al$set)) for (sd in c(IN, OUT)) { d <- if (s == "IWG-PM TP53-mutated") bw[bw$TP53 == 1, ] else bw[bw$ICC_TP53_new, ]
  d <- d[(d$class == "TP53-complex") == (sd == IN), ]; num(FIG, "C", "n", nrow(d), paste(s, sd), printed = nrow(d)); num(FIG, "C", "multi_hit", sum(d$tp53_multi_src == 1, na.rm = TRUE), paste(s, sd), printed = sum(d$tp53_multi_src == 1, na.rm = TRUE)) }
for (s in unique(al$set)) num(FIG, "C", "fisher_p", al$p[al$set == s][1], s, printed = paste0("P", fmtP_txt(al$p[al$set == s][1])))
al$pct <- 100 * al$n / al$tot; al$state <- factor(al$state, levels = c("single-hit", "multi-hit")); al$side <- factor(al$side, levels = c(IN, OUT))
al$set <- factor(ifelse(al$set == "IWG-PM TP53-mutated", "all *TP53*-<br>mutated", "ICC 2022<br>*TP53* entities"), levels = c("all *TP53*-<br>mutated", "ICC 2022<br>*TP53* entities"))
lab_df <- al %>% filter(state == "multi-hit") %>% mutate(lab = sprintf("%d/\n%d", n, tot))
pdf_ <- al %>% distinct(set, p) %>% mutate(lab = sprintf('italic(P)*"%s"', fmtP_txt(p)))
pc <- ggplot(al, aes(side, pct, fill = state)) + geom_col(width = 0.7, colour = "white", linewidth = 0.2) +
  geom_text(data = lab_df, aes(y = pct / 2, label = lab), colour = "white", size = GT(PT_ANNOT), family = FONT, lineheight = 0.9) +
  geom_text(data = pdf_, aes(x = 1.5, y = 108, label = lab), parse = TRUE, inherit.aes = FALSE, size = GT(PT_ANNOT), family = FONT) +
  facet_wrap(~set) + scale_fill_manual(values = c("single-hit" = "#D9B26F", "multi-hit" = "#5B1A10"), name = NULL) +
  scale_x_discrete(labels = c(inside = "*TP53*-<br>complex", outside = "other<br>class")) + scale_y_continuous(limits = c(0, 112), breaks = seq(0, 100, 25), expand = c(0, 0)) +
  labs(x = NULL, y = "IWG-PM patients (%)", tag = "C") + theme_haem() + tag_theme +
  theme(strip.text = element_markdown(size = PT_TICK, face = "bold", lineheight = 1.05), axis.text.x = element_markdown(size = PT_TICK, lineheight = 1), legend.position = "bottom",
        legend.key.size = unit(3, "mm"), legend.margin = margin(0, 0, 0, 0))
leg <- group_legend(c(IN, OUT), P2, labels = c("in the *TP53*-complex class", "in another class"), ncol = 2, just = c(0.5, 0.5))
fig <- (wrap_plots(pa, pb, pc, nrow = 1, widths = c(1, 1, 1.45))) / leg + plot_layout(heights = c(PLOT_H + RT_ROW * (2 + RT_PAD), 0.5))
save_haem(fig, FIG, DIR_SUPP, W2, 8.5)
write_numbers(FIG, DIR_SUPP)
