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
# Supplementary Figure S12 (published numbering) — overall survival within MARCS fusion-enriched AML, Tazi cohort,
# by Tazi et al. 2022 class (classes with >=20 patients; the rest pooled as "other Tazi classes").
# House style of the other Kaplan-Meier figures (months 0-60, numbers at risk, 16 cm, 600 dpi).
# Replaces panel D of analyses/taxonomy_comparison/code/08_figures.R (same patients and grouping).
source(file.path(MARCS_ROOT, "pipeline/figure_code/00_style.R"))
FIG <- "FigureS12_fusion_tazi"
tz <- read.csv(file.path(MARCS_ROOT, "analyses/taxonomy_comparison/data/tazi_marcs_assignments.csv"), stringsAsFactors = FALSE, na.strings = c("", "NA"))
TORD <- c("inv(16)", "t(8;21)", "t(v;11q23)/KMT2A", "t(6;9)", "inv(3)", "NPM1", "CEBPA biallelic", "DNMT3A-IDH1/2", "WT1", "Trisomies",
          "No events", "mNOS", "s-AML1 (1 s-AML gene)", "s-AML2 (>=2 s-AML genes)", "TP53/complex")
fe <- tz[tz$MARCS == "fusion-enriched AML", ]; tt <- table(fe$tazi16); keep <- names(tt)[tt >= 20]
fe$grp <- ifelse(fe$tazi16 %in% keep, fe$tazi16, "other Tazi classes")
lv <- intersect(c(TORD, "other Tazi classes"), unique(fe$grp))
pal <- setNames(c("#0072B2", "#56B4E9", "#D55E00", "#E69F00", "#CC79A7", "#009E73", "#8C6D1F", "#999999", "#000000", "#882255")[seq_along(lv)], lv)
f <- km_fit(fe, "OS_YEARS", "OS_STATUS", grp = "grp", levels_all = lv)
log_fit(FIG, "A", f, "all", sprintf("Tazi cohort, MARCS fusion-enriched AML (n=%d)", nrow(fe)))
for (g in lv) num(FIG, "A", "n", sum(fe$grp == g), g)
lab <- sprintf("%s (n=%s)", gsub("KMT2A", "*KMT2A*", gsub("CEBPA", "*CEBPA*", gsub("^WT1$", "*WT1*", lv))), comma0(as.integer(table(factor(fe$grp, lv)))))
pl <- km_plot(f, "Overall survival", palette = pal)
rt <- risk_table(f, palette = pal)
nr <- length(f$groups)
leg <- group_legend(lv, pal, labels = lab, ncol = 1, just = c(0, 0.5))
fig <- (plot_spacer() | wrap_plots(pl, rt, ncol = 1, heights = c(5.2, RT_ROW * (nr + RT_PAD))) | leg) + plot_layout(widths = c(0.6, 9.6, 5.8))
save_haem(fig, FIG, DIR_SUPP, W2, 5.2 + RT_ROW * (nr + RT_PAD) + 0.6)
write_numbers(FIG, DIR_SUPP)
