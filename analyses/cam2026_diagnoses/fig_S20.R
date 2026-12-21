#!/usr/bin/env Rscript
# Run from the repository root, or set MARCS_ROOT to it.
ROOT <- Sys.getenv("MARCS_ROOT", normalizePath("."))
# Supplementary figure: Figure 2B-style bubble matrix of rule-based WHO 6th edition / CAM diagnoses by MARCS class.
suppressPackageStartupMessages({library(ggplot2); library(ggtext); library(patchwork)})
OUT <- file.path(ROOT, "analyses/cam2026_diagnoses")
load(file.path(OUT, "cam_labels.RData"))
PAL <- c("TP53-complex"="#2f0000","SRSF2-dominant"="#9B2226","secondary-type AML"="#BB3E03","ASXL1-dysplastic"="#CA6702",
 "NPM1-mutant AML"="#B08B57","oligomutated"="#EE9B00","fusion-enriched AML"="#E9D8A6","TET2-dominant"="#0A9396","SF3B1-dominant"="#005F73")
ITAL <- c("TP53-complex"="*TP53*-complex","SRSF2-dominant"="*SRSF2*-dominant","secondary-type AML"="secondary-type AML","ASXL1-dysplastic"="*ASXL1*-dysplastic",
 "NPM1-mutant AML"="*NPM1*-mutant AML","oligomutated"="oligomutated","fusion-enriched AML"="fusion-enriched AML","TET2-dominant"="*TET2*-dominant","SF3B1-dominant"="*SF3B1*-dominant")
FAM_COL <- c(AML = "#B2182B", `MN-biTP53` = "#6A3D9A", MDS = "#2166AC", `MDS/MPN` = "#1B7837", Other = "#7A7A7A")
fam_of <- function(x) ifelse(x == "Not assessable", "Other", ifelse(grepl("^MN-biTP53", x), "MN-biTP53", ifelse(grepl("^AML", x), "AML",
                     ifelse(grepl("^MDS/MPN|^CMML", x), "MDS/MPN", "MDS"))))
lv <- CAM_LEVELS[CAM_LEVELS %in% unique(res$CAM)]
d <- as.data.frame(table(entity = factor(res$CAM, levels = lv), class = res$class)); d <- d[d$Freq > 0, ]
d$fam <- fam_of(as.character(d$entity)); d$y <- factor(d$entity, levels = rev(lv)); d$x <- as.integer(d$class)
tot <- table(factor(res$CAM, levels = lv))
ylab <- setNames(sprintf("<span style='color:%s'>%s</span> <span style='color:grey40'>(%s)</span>", FAM_COL[fam_of(lv)], lv, trimws(format(as.integer(tot), big.mark = ","))), lv)
hdr <- data.frame(x = 1:9, y = length(lv) + 1.1, class = factor(levels(res$class), levels = levels(res$class)))  # one header tile per class
p <- ggplot(d, aes(x, y)) +
  geom_hline(yintercept = seq_along(lv), colour = "grey92", linewidth = 0.2) +
  geom_point(aes(size = Freq, colour = fam), alpha = 0.9, stroke = 0) +
  geom_text(aes(label = format(Freq, big.mark = ",", trim = TRUE)), size = 6.5 / .pt, colour = "grey15", nudge_x = 0.3, hjust = 0, family = "Helvetica") +   # 6.5-pt counts at final size
  geom_tile(data = hdr, aes(x, y, fill = class), width = 0.8, height = 0.8, colour = NA, inherit.aes = FALSE) +
  scale_fill_manual(values = PAL, labels = ITAL, name = NULL) + scale_colour_manual(values = FAM_COL, guide = "none") +
  scale_size(range = c(0.35, 4.2), limits = c(1, 1200), breaks = c(10, 100, 500, 1000), name = "Patients") +
  scale_y_discrete(labels = c(ylab, " " = ""), limits = c(rev(lv), " "), drop = FALSE) +
  scale_x_continuous(limits = c(0.5, 9.9), expand = c(0, 0)) +
  labs(x = NULL, y = NULL) + theme_classic(base_size = 8, base_family = "Helvetica") +
  theme(axis.text.y = element_markdown(size = 7.5), axis.text.x = element_blank(), axis.ticks = element_blank(), axis.line = element_blank(),
        legend.position = "bottom", legend.box = "vertical", legend.text = element_markdown(size = 7.5), legend.title = element_text(size = 7.5, face = "bold"),
        plot.margin = margin(4, 6, 2, 2)) +
  guides(size = guide_legend(order = 1, nrow = 1, override.aes = list(colour = "grey30")), fill = guide_legend(order = 2, ncol = 3))
# published as Supplementary Figure S23; 16 cm wide, 600 dpi
FIGOUT <- file.path(Sys.getenv("MARCS_FIG_OUT", file.path(ROOT, "figures")), "supplementary")
ggsave(file.path(FIGOUT, "FigureS23_cam2026.png"), p, width = 16, height = 19, units = "cm", dpi = 600, bg = "white")
ggsave(file.path(FIGOUT, "FigureS23_cam2026.pdf"), p, width = 16, height = 19, units = "cm", device = cairo_pdf)
