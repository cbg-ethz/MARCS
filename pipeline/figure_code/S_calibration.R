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
# Supplementary Figure S20 (v3) — calibration of the predicted 5-year cumulative incidence of AML by decile of prediction,
#   IWG-PM, n = 2,200 (classes >= 10), Fine-Gray: continuous IPSS-M score (RCS) + age + sex, without (reference) and with class.
#   Data: REPORT_D item 2, class_analyses/tables/D4_item02_calibration_5y_deciles.csv (observed = Aalen-Johansen, 95% CI).
#   Decile 1 of the extended model has 0 transformations: observed 0%, no CI (drawn as a point without interval).
source(file.path(MARCS_ROOT, "pipeline/figure_code/00_style.R"))
FIG <- FIGID[["calibration"]]
d <- td("D4_item02_calibration_5y_deciles.csv")
d$model <- factor(d$model, levels = c("reference", "extended"), labels = c("reference (IPSS-M + age + sex)", "reference + class"))
for (i in seq_len(nrow(d))) { g <- paste(d$model[i], paste0("decile ", d$decile[i]), sep = " | ")
  num(FIG, "all", "n", d$n[i], g); num(FIG, "all", "AML", d$AML[i], g); num(FIG, "all", "predicted_5y", d$predicted_5y[i], g)
  num(FIG, "all", "observed_5y", d$observed_5y[i], g); num(FIG, "all", "obs_lo", d$obs_lo[i], g); num(FIG, "all", "obs_hi", d$obs_hi[i], g) }
for (md in levels(d$model)) { num(FIG, "all", "n_total", sum(d$n[d$model == md]), md); num(FIG, "all", "AML_total", sum(d$AML[d$model == md]), md) }
num(FIG, "all", "predicted_range_min", min(d$predicted_5y), printed = sprintf("%.1f%%", 100 * min(d$predicted_5y)), note = "legend only")
num(FIG, "all", "predicted_range_max", max(d$predicted_5y), printed = sprintf("%.1f%%", 100 * max(d$predicted_5y)), note = "legend only")
num(FIG, "all", "observed_range_max", max(d$observed_5y), printed = sprintf("%.1f%%", 100 * max(d$observed_5y)), note = "legend only")
dodge <- c(-0.6, 0.6); d$x <- 100 * d$predicted_5y + dodge[as.integer(d$model)]
MPAL <- setNames(c("#7A7A7A", "#1B3A57"), levels(d$model)); MSH <- setNames(c(21, 15), levels(d$model))
p <- ggplot(d, aes(x, 100 * observed_5y, colour = model, shape = model)) +
  geom_abline(slope = 1, intercept = 0, linetype = "22", linewidth = LW_AXIS, colour = "grey40") +
  geom_errorbar(aes(ymin = 100 * obs_lo, ymax = 100 * obs_hi), width = 0, linewidth = LW_AXIS, na.rm = TRUE) +
  geom_point(size = 1.7, fill = "white", stroke = 0.5) +
  scale_colour_manual(values = MPAL, name = NULL) + scale_shape_manual(values = MSH, name = NULL) +
  scale_x_continuous(limits = c(0, 70), breaks = seq(0, 70, 10), expand = expansion(add = c(0.5, 1))) +
  scale_y_continuous(limits = c(0, 70), breaks = seq(0, 70, 10), expand = expansion(add = c(0.5, 1))) + coord_fixed() +
  labs(x = "Predicted 5-year incidence of AML (%)", y = "Observed 5-year incidence of AML (%)") + theme_haem() +
  theme(legend.position = "inside", legend.position.inside = c(0.02, 0.98), legend.justification = c(0, 1), legend.text = element_text(size = PT_LEG),
        legend.key.size = unit(3, "mm"), legend.background = element_blank())
save_haem(p, FIG, DIR_SUPP, W1, 8.4)
write_numbers(FIG, DIR_SUPP)
