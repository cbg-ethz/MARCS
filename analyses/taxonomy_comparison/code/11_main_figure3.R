#!/usr/bin/env Rscript
# 11_main_figure3.R — proposed main Figure 3: MARCS versus disease-specific taxonomies on the same patients (ΔC, OS).
# Sources: results/iwgpm/I4, results/tazi/T4, results/tazi_alternatives/R4, results/tazi_blast_defined/S4, results/kewan/K4.
ROOT <- Sys.getenv("TAXCOMP_ROOT", "."); setwd(ROOT); invisible(Sys.setlocale("LC_ALL", "C.UTF-8"))
suppressPackageStartupMessages({ library(ggplot2) })
KEWAN_FINAL <- Sys.getenv("TAXCOMP_KEWAN_FINAL") == "1"
theme_set(theme_classic(base_size = 8, base_family = "Liberation Sans") + theme(axis.text = element_text(colour = "#242424"),
  panel.grid.major.x = element_line(colour = "#eeeeee", linewidth = .2), legend.position = "bottom", legend.title = element_blank(),
  plot.title = element_text(face = "bold", size = 9), strip.background = element_blank(), strip.text.y = element_text(angle = 0, face = "bold", hjust = 0)))
rd <- function(f) if (file.exists(f)) read.csv(f, stringsAsFactors = FALSE) else NULL
pick <- function(d, pop, A, B) { if (is.null(d)) return(NULL); z <- d[d$tau == 5 & d$metric == "C" & grepl(pop, d$population) & d$model_A == A & d$model_B == B, ]; z[1, c("diff_corrected", "ci_lo", "ci_hi")] }
I4 <- rd("results/iwgpm/I4_paired_differences.csv"); T4 <- rd("results/tazi/T4_paired_differences.csv"); R4 <- rd("results/tazi_alternatives/R4_variant_paired_differences.csv")
S4 <- rd("results/tazi_blast_defined/S4_paired_differences.csv"); K4 <- rd("results/kewan/K4_paired_differences.csv")
row <- function(panel, label, groups, d, pop, A1, B1, A2, B2) rbind(
  cbind(panel = panel, row = label, groups = groups, adj = "Class + age + sex", pick(d, pop, A1, B1)),
  cbind(panel = panel, row = label, groups = groups, adj = "+ disease-specific score", pick(d, pop, A2, B2)))
kp <- "WHO 2022 MDS \\(n="
D <- rbind(
  row("MDS", "IWG-PM taxonomy, IWG-PM cohort (n=2,239)", "8 vs 18", I4, "IWG-PM cohort", "MARCS+age+sex", "IWG-PM+age+sex", "MARCS+IPSS-M+age+sex", "IWG-PM+IPSS-M+age+sex"),
  row("AML", "Tazi et al., all ELN2022-scored AML (n=3,096)", "7 vs 15", T4, "ELN2022-scored", "MARCS+age+sex", "Tazi+age+sex", "MARCS+ELN2022+age+sex", "Tazi+ELN2022+age+sex"),
  row("AML", "Tazi et al., MARCS + WHO genetic label (n=3,096)", "13 vs 15", R4, "ELN2022-scored", "MARCS+WHO genetic+age+sex", "Tazi+age+sex", "MARCS+WHO genetic+ELN2022+age+sex", "Tazi+ELN2022+age+sex"),
  row("AML", "Tazi et al., blast-defined AML (n=1,556)", "7 vs 10", S4, "blast-defined", "MARCS+age+sex", "Tazi+age+sex", "MARCS+ELN2022+age+sex", "Tazi+ELN2022+age+sex"),
  row("AML", "Tazi et al., AML-MR only (n=844)", "6 vs 5", S4, "myelodysplasia-related", "MARCS+age+sex", "Tazi+age+sex", "MARCS+ELN2022+age+sex", "Tazi+ELN2022+age+sex"),
  row("MDS, Kewan cohort", "Kewan et al., 14 clusters (Kewan MDS)", "7 vs 14", K4, kp, "MARCS+age+sex", "Kewan MC (14)+age+sex", "MARCS+IPSS-M+age+sex", "Kewan MC (14)+IPSS-M+age+sex"),
  row("MDS, Kewan cohort", "Kewan et al., 5 risk groups (Kewan MDS)", "7 vs 5", K4, kp, "MARCS+age+sex", "Kewan risk groups (5)+age+sex", "MARCS+IPSS-M+age+sex", "Kewan risk groups (5)+IPSS-M+age+sex"),
  row("MDS, Kewan cohort", "IWG-PM taxonomy reconstructed (Kewan MDS)", "7 vs 13", K4, kp, "MARCS+age+sex", "IWG-PM (adapted)+age+sex", "MARCS+IPSS-M+age+sex", "IWG-PM (adapted)+IPSS-M+age+sex"))
D <- D[!is.na(D$diff_corrected), ]
if (!KEWAN_FINAL) D$row[D$panel == "MDS, Kewan cohort"] <- paste0(D$row[D$panel == "MDS, Kewan cohort"], " [PRELIMINARY]")
D$row <- factor(D$row, rev(unique(D$row))); D$panel <- factor(D$panel, c("MDS", "AML", "MDS, Kewan cohort"))
D$adj <- factor(D$adj, c("Class + age + sex", "+ disease-specific score"))
write.csv(D, "results/Figure3_source.csv", row.names = FALSE)
lab <- unique(D[, c("panel", "row", "groups")])
p <- ggplot(D, aes(diff_corrected, row, colour = adj)) + geom_vline(xintercept = 0, linetype = 2, linewidth = .3, colour = "#777777") +
  geom_errorbarh(aes(xmin = ci_lo, xmax = ci_hi), height = .25, linewidth = .4, position = position_dodge(width = .55)) +
  geom_point(size = 1.7, position = position_dodge(width = .55)) +
  geom_text(data = lab, aes(x = Inf, y = row, label = groups), inherit.aes = FALSE, hjust = 1.05, size = 2.3, colour = "#555555") +
  facet_grid(panel ~ ., scales = "free_y", space = "free_y") +
  scale_colour_manual(values = c("Class + age + sex" = "#0072B2", "+ disease-specific score" = "#D55E00"),
                      labels = c("Class + age + sex", "Class + IPSS-M (MDS) or ELN2022 (AML) + age + sex")) +
  scale_x_continuous(expand = expansion(mult = c(.05, .25))) +
  labs(x = "ΔC, MARCS minus comparator (optimism-corrected Harrell's C, overall survival; 95% interval)", y = NULL,
       title = "MARCS (9 classes) versus disease-specific taxonomies, same patients", caption = "Right: model groups, MARCS vs comparator (after pooling of rare groups)") +
  theme(plot.caption = element_text(size = 6.5, colour = "#555555"), plot.title.position = "plot")
dir.create("figures", showWarnings = FALSE)
ggsave("figures/Figure3_taxonomy_comparison.pdf", p, width = 18, height = 11, units = "cm", device = cairo_pdf)
ggsave("figures/Figure3_taxonomy_comparison.png", p, width = 18, height = 11, units = "cm", dpi = 300)
cat("Figure 3 done\n")
