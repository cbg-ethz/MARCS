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
# Figure 2 — (A) risk category -> class flow (ELN2022 rule-based 3,311; ELN2024 less-intensive 352; IPSS-M 3,477 = 7,140);
# (B-D) diagnoses by class: WHO 2016 as recorded in the source cohorts; WHO 2022 and ICC 2022 re-derived by rule (SETUP).
# B-D are drawn as bubble matrices: one row per entity (text and bubbles coloured by family), one column per class
# (headed by the class colour), bubble area proportional to the number of patients.
source(file.path(MARCS_ROOT, "pipeline/figure_code/00_style.R"))
library(ggalluvial); library(ggrepel)
FIG <- "Figure2"; m <- master
# ---------------- (A) ----------------
m$risk <- ifelse(!is.na(m$eln2022_fig4), as.character(m$eln2022_fig4), ifelse(!is.na(m$eln2024_cat), as.character(m$eln2024_cat), ifelse(!is.na(m$ipssm_table1), as.character(m$ipssm_table1), NA)))
stopifnot(max((!is.na(m$eln2022_fig4)) + (!is.na(m$eln2024_cat)) + (!is.na(m$ipssm_table1))) == 1)
RISK_LEVELS <- c("ELN2022_favorable", "ELN2022_intermediate", "ELN2022_adverse", "ELN2024_favorable", "ELN2024_intermediate", "ELN2024_adverse",
                 "IPSSM_Very-Low", "IPSSM_Low", "IPSSM_Moderate-Low", "IPSSM_Moderate-High", "IPSSM_High", "IPSSM_Very-High")
RISK_PAL <- c("ELN2022_favorable" = "#C9A27A", "ELN2022_intermediate" = "#8C5A2B", "ELN2022_adverse" = "#3A2A1E",
              "ELN2024_favorable" = "#4E9A7A", "ELN2024_intermediate" = "#C46A1F", "ELN2024_adverse" = "#7A1F1F",
              "IPSSM_Very-Low" = "#7FBF7B", "IPSSM_Low" = "#4DAA8A", "IPSSM_Moderate-Low" = "#2C8C99", "IPSSM_Moderate-High" = "#34618D",
              "IPSSM_High" = "#453581", "IPSSM_Very-High" = "#3B0F4F")
ra <- m[!is.na(m$risk), ]; ra$risk <- factor(ra$risk, levels = RISK_LEVELS)
ca <- ra %>% count(risk, class, name = "n")
nr <- table(ra$risk); ncl <- table(ra$class)
num(FIG, "A", "n_drawn", nrow(ra)); num(FIG, "A", "n_ELN2022", sum(!is.na(m$eln2022_fig4))); num(FIG, "A", "n_ELN2024", sum(!is.na(m$eln2024_cat)))
num(FIG, "A", "n_IPSSM", sum(!is.na(m$ipssm_table1))); num(FIG, "A", "n_IPSSM_IWGPM", sum(!is.na(m$ipssm_table1) & m$cohort == "Bernard")); num(FIG, "A", "n_IPSSM_Kewan", sum(!is.na(m$ipssm_table1) & m$cohort == "Kewan"))
for (r in names(nr)) num(FIG, "A", "risk_n", nr[[r]], r, printed = nr[[r]])
for (cl in names(ncl)) num(FIG, "A", "class_n_drawn", ncl[[cl]], cl, printed = ncl[[cl]])
for (i in seq_len(nrow(ca))) num(FIG, "A", "flow_n", ca$n[i], paste(ca$risk[i], ca$class[i], sep = " -> "))
risk_lab <- setNames(sprintf("%s %s (%s)", sub("_.*", "", sub("IPSSM", "IPSS-M", names(nr))), sub("^[^_]*_", "", names(nr)), comma0(as.integer(nr))), names(nr))
# display labels keep American spelling (favorable)
cls_md <- ifelse(nchar(CLASS_DISPLAY) > 32, CLASS_MD_WRAP, CLASS_MD)
cls_lab <- setNames(sprintf("%s (%s)", cls_md[names(ncl)], comma0(as.integer(ncl))), names(ncl))
TH <- 250
pa <- ggplot(ca, aes(axis1 = risk, axis2 = class, y = n)) +
  geom_alluvium(aes(fill = class), width = 0.16, alpha = 0.7, curve_type = "sigmoid", knot.pos = 0.35) +
  geom_stratum(aes(fill = after_stat(stratum)), width = 0.16, colour = "white", linewidth = 0.2) +
  ggrepel::geom_text_repel(stat = "stratum", aes(label = after_stat(ifelse(x == 1, risk_lab[as.character(stratum)], NA))), direction = "y", hjust = 1, nudge_x = -0.14,
                           size = GT(PT_TICK), family = FONT, segment.size = 0.2, segment.colour = "grey45", min.segment.length = 0.15, box.padding = 0.06, point.padding = 0,
                           force = 0.6, na.rm = TRUE, seed = 1, xlim = c(-Inf, 0.9)) +
  ggtext::geom_richtext(stat = "stratum", aes(label = after_stat(ifelse(x == 2, cls_lab[as.character(stratum)], NA))), hjust = 0, nudge_x = 0.1, size = GT(PT_TICK), family = FONT,
                        fill = NA, label.colour = NA, label.padding = unit(0, "pt"), lineheight = 1, na.rm = TRUE) +
  scale_fill_manual(values = c(PAL, RISK_PAL), guide = "none") +
  scale_x_discrete(limits = c("Risk category", "Class"), expand = expansion(add = c(1.05, 1.75))) + coord_cartesian(clip = "off") +
  annotate("text", x = c(1, 2), y = sum(ca$n) * 1.035, label = c("Risk category", "Class"), fontface = "bold", size = GT(PT_AXIS), family = FONT) +
  labs(tag = "A") + theme_void(base_family = FONT) + tag_theme + theme(plot.margin = margin(2, 2, 2, 2))
# ---------------- (B-D) ----------------
FAM_COL <- c(AML = "#B2182B", `MDS/AML` = "#6A3D9A", MDS = "#2166AC", `MDS/MPN` = "#1B7837", Other = "#7A7A7A")
fam_of <- function(x) ifelse(x %in% c("Not assessable", "other"), "Other", ifelse(grepl("^MDS/AML", x), "MDS/AML", ifelse(grepl("^AML", x), "AML",
                     ifelse(grepl("^MDS/MPN|^CMML|^aCML", x), "MDS/MPN", "MDS"))))
W16_ORDER <- c("AML NPM1", "AML t(8;21)", "AML inv(16)", "AML t(9;11)", "AML t(6;9)", "AML inv(3)", "AML CEBPAbi", "AML RUNX1", "AML MRC", "AML NOS",
               "MDS-EB2", "MDS-EB1", "HR-MDS", "MDS-SLD", "MDS-MLD", "MDS-SLD/MLD", "MDS-RS-SLD", "MDS-RS-MLD", "MDS-RS-SLD/MLD", "MDS-U", "LR-MDS",
               "CMML", "aCML", "MDS/MPN-RS-T", "MDS/MPN-U", "other")
SZ_RANGE <- c(0.35, 3.6)
N_ROWS <- max(length(unique(m$WHO_2016_raw)), length(unique(m$WHO22s)), length(unique(m$ICC22s)))
bubble <- function(lab, levels_pref, panel, name) {
  lv <- levels_pref[levels_pref %in% unique(lab)]; lv <- c(lv, setdiff(sort(unique(lab)), lv))
  fam <- fam_of(lv); lv <- lv[order(match(fam, names(FAM_COL)), seq_along(lv))]
  d <- as.data.frame(table(entity = factor(lab, levels = lv), class = m$class)); d <- d[d$Freq > 0, ]
  d$fam <- fam_of(as.character(d$entity)); d$y <- factor(d$entity, levels = rev(lv)); d$x <- as.integer(d$class)
  for (i in seq_len(nrow(d))) num(FIG, panel, "entity_x_class", d$Freq[i], paste(d$entity[i], d$class[i], sep = " | "))
  tot <- table(factor(lab, levels = lv)); for (e in lv) num(FIG, panel, "entity_n", tot[[e]], e)
  ylab <- setNames(sprintf("<span style='color:%s'>%s</span>", FAM_COL[fam_of(lv)], gsub("\\*", "\\\\*", lv)), lv)
  pad <- if (N_ROWS > length(lv)) paste0("pad", seq_len(N_ROWS - length(lv))) else character(0); NPAD <- length(pad)
  hdr <- data.frame(x = 1:9, y = N_ROWS + 1.1, class = CLASS_LEVELS)
  ggplot(d, aes(x, y)) +
    geom_hline(yintercept = NPAD + seq_along(lv), colour = "grey92", linewidth = 0.2) +
    geom_point(aes(size = Freq, colour = fam), alpha = 0.9, stroke = 0) +
    geom_tile(data = hdr, aes(x, y, fill = class), width = 0.8, height = 0.8, colour = ifelse(hdr$class %in% PASTEL, CASE_COL, NA), linewidth = 0.2, inherit.aes = FALSE) +
    scale_fill_manual(values = PAL, guide = "none") + scale_colour_manual(values = FAM_COL, guide = "none") +
    scale_size(range = SZ_RANGE, limits = c(1, 1200), breaks = c(10, 100, 500, 1000), name = "Patients") +
    scale_y_discrete(labels = c(ylab, setNames(rep("", NPAD), pad)), limits = c(pad, rev(lv), " "), drop = FALSE) +
    scale_x_continuous(limits = c(0.5, 9.5), expand = c(0, 0)) +
    labs(x = NULL, y = NULL, tag = panel) + theme_haem() + tag_theme +
    theme(axis.text.y = element_markdown(size = PT_TICK), axis.text.x = element_blank(), axis.ticks.x = element_blank(), axis.line = element_blank(),
          axis.ticks.y = element_blank(), legend.position = "none", plot.margin = margin(2, 3, 2, 2))
}
pb <- bubble(m$WHO_2016_raw, W16_ORDER, "B", "WHO 2016 (source)")
pc <- bubble(as.character(m$WHO22s), WHO_LEVELS, "C", "WHO 2022")
pd <- bubble(as.character(m$ICC22s), ICC_LEVELS, "D", "ICC 2022")
num(FIG, "C", "not_assessable", sum(m$WHO22s == "Not assessable")); num(FIG, "D", "not_assessable", sum(m$ICC22s == "Not assessable"))
# shared size + family legend
sz <- data.frame(x = 1:4, y = 1, n = c(10, 100, 500, 1000), f = factor(names(FAM_COL)[1:4], levels = names(FAM_COL)))
sl <- ggplot(data.frame(x = 1:4, y = 1, n = c(10, 100, 500, 1000)), aes(x, y)) +
  geom_point(aes(size = n), alpha = 0) +
  scale_size(range = SZ_RANGE, limits = c(1, 1200), breaks = c(10, 100, 500, 1000), name = "Patients") +
  guides(size = guide_legend(nrow = 1, title.position = "left", override.aes = list(alpha = 1, colour = "grey30"))) +
  theme_void(base_family = FONT) + theme(legend.position = "inside", legend.position.inside = c(0.5, 0.5), legend.box = "horizontal", legend.text = element_text(size = PT_LEG),
                                         legend.title = element_text(size = PT_LEG, face = "bold"), legend.key.spacing.x = unit(1, "mm"))
bottom <- wrap_plots(pb, pc, pd, nrow = 1)
fig <- pa / bottom / free(sl) / class_legend(CLASS_LEVELS, ncol = 2) + plot_layout(heights = c(8.3, 9.6, 0.75, 2.0))
save_haem(fig, FIG, DIR_MAIN, W2, 22.5)
write_numbers(FIG, DIR_MAIN)
