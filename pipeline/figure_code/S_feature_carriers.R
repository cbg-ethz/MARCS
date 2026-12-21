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
# Supplementary Figure S21 — how many patients carry each genetic feature, stacked by class.
# This was panel B of Figure 1 up to v4; Figure 1B now shows the per-class profile instead, which gives
# frequencies within a class but not the absolute number of carriers, so the counts are kept here.
# Counts carriers (CEBPA: any mutation, once per patient) of the 32 genes and 12 cytogenetic lesions.
source(file.path(MARCS_ROOT, "pipeline/figure_code/00_style.R"))
FIG <- "FigureS21"
DISP <- c(X.8 = "+8", complex = "CK", X.17 = "-17", X.5 = "-5", X.7 = "-7", inv.16. = "inv(16)", inv.3. = "inv(3)",
          t.6.9. = "t(6;9)", t.8.21. = "t(8;21)", t.9.11. = "t(9;11)", t.9.22. = "t(9;22)", t.v.11. = "t(v;11)")
fb <- c(GENES32, CYTO12)
cnt <- do.call(rbind, lapply(fb, function(v) { x <- if (v == "CEBPA") master$CEBPA > 0 else master[[v]] == 1
  data.frame(feature = v, class = CLASS_LEVELS, n = as.integer(table(factor(master$class[x], levels = CLASS_LEVELS)))) }))
tot <- tapply(cnt$n, cnt$feature, sum); lev <- fb[order(-tot[fb], fb)]
cnt$feature <- factor(cnt$feature, levels = lev); cnt$class <- factor(cnt$class, levels = CLASS_LEVELS)
xlab_b <- setNames(ifelse(lev %in% GENES32, paste0("*", lev, "*"), ifelse(lev %in% names(DISP), DISP[lev], lev)), lev)
for (v in lev) num(FIG, "", "carriers", tot[v], v, printed = NA)
for (i in seq_len(nrow(cnt))) num(FIG, "", "carriers_by_class", cnt$n[i], paste(cnt$feature[i], cnt$class[i], sep = " | "))
pb <- ggplot(cnt, aes(feature, n, fill = class)) +
  geom_col(width = 0.78, colour = ifelse(cnt$class %in% PASTEL, CASE_COL, NA), linewidth = 0.12) +
  scale_fill_manual(values = PAL, guide = "none") + scale_x_discrete(labels = xlab_b) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.03)), breaks = seq(0, 1600, 400), labels = comma0) +
  labs(x = NULL, y = "Patients with the feature") + theme_haem() +
  theme(axis.text.x = element_markdown(angle = 90, hjust = 1, vjust = 0.5, size = PT_TICK), plot.margin = margin(4, 4, 0, 4))
leg <- class_legend(CLASS_LEVELS, ncol = 3)
fig <- pb / leg + plot_layout(heights = c(4.2, 1.6))
save_haem(fig, FIG, DIR_SUPP, W2, 9.5)
write_numbers(FIG, DIR_SUPP)
