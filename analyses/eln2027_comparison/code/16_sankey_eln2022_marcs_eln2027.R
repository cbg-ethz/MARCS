#!/usr/bin/env Rscript
# 16_sankey_eln2022_marcs_eln2027.R — Supplementary Figure: ELN2022 -> MARCS -> ELN2027 (2027 ELN-IC) in the
# 3,096 intensively treated, ELN-scored AML patients (Tazi cohort). Panel A: all patients; panel B: the patients
# whose risk category changes between the two ELN versions. Ribbons keep the MARCS class colours of main Figure 2.
# Input: results/E27_0_patient_level_ELN2022_ELN2027.csv (written by 15_eln2027_vs_MARCS.R).
# Run from analyses/eln2027_comparison:  Rscript code/16_sankey_eln2022_marcs_eln2027.R
suppressPackageStartupMessages({ library(ggplot2); library(ggalluvial); library(patchwork); library(ggtext) })
md <- function(x) sub("^(TP53|SRSF2|ASXL1|NPM1|TET2|SF3B1)-", "*\\1*-", x)   # gene symbols in italics (legend)
d <- read.csv("results/E27_0_patient_level_ELN2022_ELN2027.csv", stringsAsFactors = FALSE)
stopifnot(nrow(d) == 3096)
cls <- c("TP53-complex", "SRSF2-dominant", "secondary-type AML", "ASXL1-dysplastic", "NPM1-mutant AML",
         "oligomutated", "fusion-enriched AML", "TET2-dominant", "SF3B1-dominant")
pal <- c("TP53-complex" = "#2f0000", "SRSF2-dominant" = "#9B2226", "secondary-type AML" = "#BB3E03",
         "ASXL1-dysplastic" = "#CA6702", "NPM1-mutant AML" = "#B08B57", "oligomutated" = "#EE9B00",
         "fusion-enriched AML" = "#E9D8A6", "TET2-dominant" = "#0A9396", "SF3B1-dominant" = "#005F73")
dark <- c("TP53-complex", "SRSF2-dominant", "secondary-type AML", "TET2-dominant", "SF3B1-dominant")
rk <- function(x) factor(sub("^ELN20(22|27)_", "", x), levels = c("favorable", "intermediate", "adverse"),
                         labels = c("Favorable", "Intermediate", "Adverse"))
d$E22 <- rk(d$ELN22cat); d$E27 <- rk(d$ELN27cat)
d$MARCS_display <- factor(d$MARCS_display, levels = cls)
d$changed <- as.character(d$E22) != as.character(d$E27)

flows <- function(x) { a <- aggregate(list(n = rep(1L, nrow(x))), by = list(E22 = x$E22, MARCS = x$MARCS_display, E27 = x$E27), FUN = sum)
  a$MARCS <- factor(a$MARCS, levels = cls); a }
panel <- function(x, title, label_min, tag) {
  a <- flows(x)
  ggplot(a, aes(y = n, axis1 = E22, axis2 = MARCS, axis3 = E27)) +
    geom_alluvium(aes(fill = MARCS), width = 0.34, alpha = 0.72, knot.pos = 0.35, colour = NA, curve_type = "sigmoid") +
    geom_stratum(aes(fill = after_stat(ifelse(as.character(stratum) %in% cls, as.character(stratum), "ELN"))),
                 width = 0.34, colour = "grey35", linewidth = 0.3) +
    geom_richtext(stat = "stratum", aes(label = ifelse(after_stat(count) >= label_min,
                                                   paste0(md(as.character(after_stat(stratum))), "<br>", format(after_stat(count), big.mark = ",")), ""),
                                    colour = after_stat(ifelse(as.character(stratum) %in% dark, "white", "grey10"))),
              size = 7 / .pt, lineheight = 0.95, family = "Helvetica", fill = NA, label.colour = NA,
              label.padding = unit(0, "pt")) +   # 7-pt labels at final size; gene symbols in italics
    scale_colour_identity() +
    scale_x_discrete(limits = c("ELN2022", "MARCS", "ELN2027"), expand = c(0.1, 0.1)) +
    scale_fill_manual(values = c(pal, ELN = "grey96"), breaks = cls, limits = c(cls, "ELN"), labels = md(cls), name = "MARCS class") +
    labs(title = title, x = NULL, y = NULL, tag = tag) +
    theme_void(base_size = 8, base_family = "Helvetica") +
    theme(axis.text.x = element_text(face = "bold", size = 8, colour = "black", margin = margin(t = 2)),
          plot.title = element_text(face = "bold", size = 8, hjust = 0, margin = margin(b = 3)), plot.tag = element_text(size = 12, face = "bold"),
          plot.margin = margin(4, 4, 2, 4), legend.position = "bottom",
          legend.key.size = unit(3.2, "mm"), legend.text = element_markdown(size = 7.5), legend.title = element_text(size = 8, face = "bold"))
}
pA <- panel(d, sprintf("All intensively treated, ELN-scored AML (n=%s)", format(nrow(d), big.mark = ",")), 25, "A")
ch <- d[d$changed, ]
pB <- panel(ch, sprintf("Patients whose risk category changes (n=%d)", nrow(ch)), 3, "B")
p <- (pA + guides(fill = guide_legend(nrow = 3, byrow = TRUE)) | pB + guides(fill = "none")) +
  plot_layout(widths = c(1.2, 1), guides = "collect") & theme(legend.position = "bottom")
dir.create("figures", showWarnings = FALSE)
# published as Supplementary Figure S16: 16 cm wide, 600 dpi
ggsave("figures/FigureS_ELN2022_MARCS_ELN2027_sankey.pdf", p, width = 160, height = 145, units = "mm", device = cairo_pdf)
ggsave("figures/FigureS_ELN2022_MARCS_ELN2027_sankey.png", p, width = 160, height = 145, units = "mm", dpi = 600, bg = "white")
# numbers behind the figure
write.csv(flows(d), "figures/FigureS_ELN2022_MARCS_ELN2027_sankey_numbers_panelA.csv", row.names = FALSE)
write.csv(flows(ch), "figures/FigureS_ELN2022_MARCS_ELN2027_sankey_numbers_panelB.csv", row.names = FALSE)
cat("Changed:", nrow(ch), "\n"); print(table(ch$MARCS_display, ch$E27))
