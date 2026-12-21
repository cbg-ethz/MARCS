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
# Supplementary Figures S7-S9 (label-independent):
#   S7 bone marrow blasts and mutation burden by class (29 Sep Supp Fig 2);
#   S8 ELN2022 / ELN2024 / IPSS-M categories within each class (29 Sep Supp Fig 3);
#   S9 carriers of each genetic feature, stacked by class, within risk categories (29 Sep Supp Figs 4 and 5).
source(file.path(MARCS_ROOT, "pipeline/figure_code/00_style.R"))
m <- master
XLAB_MD <- CLASS_ABBR_MD
x_theme <- theme(axis.text.x = element_markdown(size = PT_TICK, lineheight = 1.05))
# ---------------- S7 ----------------
FIG <- FIGID[["blasts_burden"]]
cnt <- m %>% group_by(class) %>% summarise(n = n(), med = median(BM_BLASTS), q1 = quantile(BM_BLASTS, .25), q3 = quantile(BM_BLASTS, .75), .groups = "drop")
for (i in seq_len(nrow(cnt))) { num(FIG, "A", "class_n", cnt$n[i], as.character(cnt$class[i]), printed = comma0(cnt$n[i])); num(FIG, "A", "blast_median", cnt$med[i], as.character(cnt$class[i])) }
set.seed(20261106)
pa <- ggplot(m, aes(class, BM_BLASTS)) +
  geom_jitter(aes(colour = class), width = 0.3, height = 0, size = 0.15, alpha = 0.35) +
  geom_boxplot(aes(fill = class), width = 0.55, outlier.shape = NA, alpha = 0.6, colour = "black", linewidth = 0.3) +
  geom_hline(yintercept = c(10, 20), linetype = "22", colour = "grey30", linewidth = LW_AXIS) +
  geom_text(data = cnt, aes(class, 106, label = comma0(n)), size = GT(PT_TICK), family = FONT) +
  scale_fill_manual(values = PAL, guide = "none") + scale_colour_manual(values = PAL, guide = "none") +
  scale_x_discrete(labels = XLAB_MD) + scale_y_continuous(breaks = seq(0, 100, 20), limits = c(0, 110), expand = c(0, 0)) +
  labs(x = NULL, y = "Bone marrow blasts (%)", tag = "A") + theme_haem() + tag_theme + x_theme
m$burden <- factor(ifelse(m$n_drivers >= 5, "≥5", as.character(m$n_drivers)), levels = c("0", "1", "2", "3", "4", "≥5"))
bur <- m %>% count(class, burden) %>% group_by(class) %>% mutate(pct = 100 * n / sum(n)) %>% ungroup()
bmed <- m %>% group_by(class) %>% summarise(med = median(n_drivers), .groups = "drop")
for (i in seq_len(nrow(bur))) num(FIG, "B", "burden_n", bur$n[i], paste(bur$class[i], bur$burden[i], sep = " | "))
for (i in seq_len(nrow(bmed))) num(FIG, "B", "burden_median", bmed$med[i], as.character(bmed$class[i]), printed = bmed$med[i])
pb <- ggplot(bur, aes(class, pct, fill = burden)) + geom_col(width = 0.72, colour = "white", linewidth = 0.15) +
  geom_text(data = bmed, aes(class, 104, label = med), inherit.aes = FALSE, size = GT(PT_TICK), family = FONT) +
  scale_fill_manual(values = c("0" = "#E8E8E8", "1" = "#C5D3DE", "2" = "#93AEC2", "3" = "#5F86A3", "4" = "#3A5F7D", "≥5" = "#1B3550"), name = "Mutated genes\n(of 32)") +
  scale_x_discrete(labels = XLAB_MD) + scale_y_continuous(limits = c(0, 108), breaks = seq(0, 100, 25), expand = c(0, 0)) +
  labs(x = NULL, y = "Patients (%)", tag = "B") + theme_haem() + tag_theme + x_theme +
  guides(fill = guide_legend(nrow = 1, title.position = "left")) + theme(legend.key.size = unit(3, "mm"), legend.position = "bottom", legend.margin = margin(0, 0, 0, 0))
fig <- pa / pb + plot_layout(heights = c(1, 0.85))
save_haem(fig, FIG, DIR_SUPP, W2, 15)
write_numbers(FIG, DIR_SUPP)

# ---------------- S8 ----------------
FIG <- FIGID[["risk_within_class"]]
mk_cat <- function(v, lv, labs, pal, tag, ylab) {
  d <- m[!is.na(m[[v]]), ]; d$cat <- factor(as.character(d[[v]]), levels = lv, labels = labs)
  x <- d %>% count(class, cat, .drop = FALSE) %>% mutate(class = factor(class, levels = CLASS_LEVELS))
  for (i in seq_len(nrow(x))) num(FIG, tag, "class_x_category", x$n[i], paste(x$class[i], x$cat[i], sep = " | "))
  tc <- table(d$cat); for (k in names(tc)) num(FIG, tag, "category_n", tc[[k]], k)
  ggplot(x, aes(class, n, fill = cat)) + geom_col(width = 0.72, colour = "white", linewidth = 0.15) +
    scale_fill_manual(values = setNames(pal, labs), name = sub(" .*", "", labs[1]), labels = function(z) sub("^(ELN202[24]|IPSS-M) ", "", z), drop = FALSE) + scale_x_discrete(labels = XLAB_MD, drop = FALSE) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.04)), labels = comma0) +
    labs(x = NULL, y = ylab, tag = tag) + theme_haem() + tag_theme + x_theme +
    # legend inside the empty upper-left corner, so that the bars use the full width and the two-line class labels do not touch
    theme(legend.key.size = unit(3, "mm"), legend.position = "inside", legend.position.inside = c(0.01, 0.99), legend.justification = c(0, 1))
}
ELNP <- c("#C9A27A", "#8C5A2B", "#3A2A1E"); ELN4P <- c("#4E9A7A", "#C46A1F", "#7A1F1F"); IPP <- c("#7FBF7B", "#4DAA8A", "#2C8C99", "#34618D", "#453581", "#3B0F4F")
s8a <- mk_cat("eln2022_fig4", c("ELN2022_favorable", "ELN2022_intermediate", "ELN2022_adverse"), c("ELN2022 favorable", "ELN2022 intermediate", "ELN2022 adverse"), ELNP, "A", "Patients")
s8b <- mk_cat("eln2024_cat", c("ELN2024_favorable", "ELN2024_intermediate", "ELN2024_adverse"), c("ELN2024 favorable", "ELN2024 intermediate", "ELN2024 adverse"), ELN4P, "B", "Patients")
s8c <- mk_cat("ipssm_table1", c("IPSSM_Very-Low", "IPSSM_Low", "IPSSM_Moderate-Low", "IPSSM_Moderate-High", "IPSSM_High", "IPSSM_Very-High"),
              c("IPSS-M very low", "IPSS-M low", "IPSS-M moderate low", "IPSS-M moderate high", "IPSS-M high", "IPSS-M very high"), IPP, "C", "Patients")
fig <- s8a / s8b / s8c
save_haem(fig, FIG, DIR_SUPP, W2, 20)
write_numbers(FIG, DIR_SUPP)

# ---------------- S9 ----------------
FIG <- FIGID[["risk_composition"]]
fb <- c(GENES32, CYTO12)
DISP <- c(X.8 = "+8", complex = "CK", X.17 = "-17", X.5 = "-5", X.7 = "-7", inv.16. = "inv(16)", inv.3. = "inv(3)", t.6.9. = "t(6;9)", t.8.21. = "t(8;21)", t.9.11. = "t(9;11)", t.9.22. = "t(9;22)", t.v.11. = "t(v;11)")
carriers <- function(v, d) if (v == "CEBPA") d$CEBPA > 0 else d[[v]] == 1
tot <- sapply(fb, function(v) sum(carriers(v, m))); lev <- fb[order(-tot, fb)]
strata <- list("ELN2022 favorable" = m$eln2022_fig4 %in% "ELN2022_favorable", "ELN2022 intermediate" = m$eln2022_fig4 %in% "ELN2022_intermediate", "ELN2022 adverse" = m$eln2022_fig4 %in% "ELN2022_adverse",
               "ELN2024 favorable" = m$eln2024_cat %in% "ELN2024_favorable", "ELN2024 intermediate" = m$eln2024_cat %in% "ELN2024_intermediate", "ELN2024 adverse" = m$eln2024_cat %in% "ELN2024_adverse",
               "IPSS-M very low/low" = m$ipssm_table1 %in% c("IPSSM_Very-Low", "IPSSM_Low"), "IPSS-M moderate low/high" = m$ipssm_table1 %in% c("IPSSM_Moderate-Low", "IPSSM_Moderate-High"),
               "IPSS-M high/very high" = m$ipssm_table1 %in% c("IPSSM_High", "IPSSM_Very-High"))
cc <- do.call(rbind, lapply(names(strata), function(s) { d <- m[strata[[s]], ]
  do.call(rbind, lapply(fb, function(v) data.frame(stratum = sprintf("%s (n = %s)", s, comma0(nrow(d))), s0 = s, feature = v, class = CLASS_LEVELS,
                                                   n = as.integer(table(factor(d$class[carriers(v, d)], levels = CLASS_LEVELS)))))) }))
for (s in names(strata)) num(FIG, "A", "stratum_n", sum(strata[[s]]), s, printed = comma0(sum(strata[[s]])))
for (i in which(cc$n > 0)) num(FIG, "A", "carriers", cc$n[i], paste(cc$s0[i], cc$feature[i], cc$class[i], sep = " | "))
cc$feature <- factor(cc$feature, levels = lev); cc$class <- factor(cc$class, levels = CLASS_LEVELS); cc$stratum <- factor(cc$stratum, levels = unique(cc$stratum))
xl <- setNames(ifelse(lev %in% GENES32, paste0("*", lev, "*"), DISP[lev]), lev)
p9 <- ggplot(cc, aes(feature, n, fill = class)) + geom_col(width = 0.78, colour = ifelse(cc$class %in% PASTEL, CASE_COL, NA), linewidth = 0.1) +
  facet_wrap(~stratum, ncol = 1, scales = "free_y", strip.position = "top") +
  scale_fill_manual(values = PAL, guide = "none") + scale_x_discrete(labels = xl) + scale_y_continuous(expand = expansion(mult = c(0, 0.08)), n.breaks = 3) +
  labs(x = NULL, y = "Patients with the feature") + theme_haem() +
  theme(axis.text.x = element_markdown(angle = 90, hjust = 1, vjust = 0.5, size = PT_TICK), strip.text = element_text(hjust = 0, size = PT_TICK, face = "bold", margin = margin(1, 0, 1, 0)),
        panel.spacing.y = unit(1.5, "mm"))
fig <- p9 / class_legend(CLASS_LEVELS, ncol = 2) + plot_layout(heights = c(19.5, 1.9))
save_haem(fig, FIG, DIR_SUPP, W2, 22.5)
write_numbers(FIG, DIR_SUPP)
