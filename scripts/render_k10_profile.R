# Supplementary Figure S18D: molecular and clinical profile of the ten-class solution (k=10, solution B).
# Input: data/figure_inputs/k10_class_profiles.csv (class profiles of the ten classes, k10B rows of table T6 of the
# k=10 analysis: percentage of each class with each feature, class medians and counts).
# Two blocks side by side (genetics | clinical, diagnosis, cohort and risk) so that the type stays 6.5-7.5 pt at 16 cm.
ROOT <- normalizePath(Sys.getenv("MARCS_ROOT", getwd()))
OUT <- file.path(Sys.getenv("MARCS_FIG_OUT", file.path(ROOT, "figures")), "supplementary")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
suppressPackageStartupMessages({ library(ggplot2); library(ggtext); library(patchwork) })
P <- read.csv(file.path(ROOT, "data/figure_inputs/k10_class_profiles.csv"), stringsAsFactors = FALSE, check.names = FALSE)
cls <- c("TP53-complex", "SRSF2-dominant", "secondary-type AML", "RAS/−7-enriched", "ASXL1-dysplastic", "NPM1-mutant AML",
         "oligomutated", "fusion-enriched AML", "TET2-dominant", "SF3B1-dominant")
stopifnot(setequal(unique(P$class), cls))
md_cls <- function(x) sub("^(TP53|SRSF2|ASXL1|NPM1|TET2|SF3B1|RAS)(-|/)", "*\\1*\\2", x)
GENES <- unique(P$feature[P$group == "Genes"])
# genes ordered by their highest share in any class; the other groups keep the order of the table
gmax <- tapply(P$value[P$group == "Genes"], P$feature[P$group == "Genes"], max); GORD <- names(sort(-gmax))
fmt <- function(v, type, feature) {
  if (type == "n") return(as.character(round(v)))
  if (type == "med") return(if (grepl("Hemoglobin", feature)) sprintf("%.1f", v) else format(round(v), big.mark = ",", trim = TRUE))
  if (v > 0 && round(v) < 1) "<1" else as.character(round(v)) }
P$lab <- mapply(fmt, P$value, P$type, P$feature)
# shading: share of the class for percentages; for medians, position within the range across classes; counts unshaded
P$shade <- NA_real_
P$shade[P$type == "pct"] <- P$value[P$type == "pct"] / 100
for (f in unique(P$feature[P$type == "med"])) { i <- P$feature == f; r <- range(P$value[i]); P$shade[i] <- (P$value[i] - r[1]) / diff(r) }
P$class <- factor(P$class, levels = cls)
grp_lab <- c("Genes" = "Genes", "Cytogenetics" = "Cytogenetics", "Clinical" = "Clinical", "Diagnosis" = "Diagnosis",
             "Cohort" = "Cohort", "IPSS-M (of scored)" = "IPSS-M\n(of scored)", "ELN2027 (of scored AML)" = "ELN2027\n(scored AML)")
# class sizes go into the column labels; the long row labels are shortened (units unchanged)
NCLS <- setNames(P$value[P$feature == "Patients, n"], as.character(P$class[P$feature == "Patients, n"]))
SHORT <- c("Age, years (median)" = "Age, years", "Hemoglobin, g/dL (median)" = "Hemoglobin, g/dL", "Platelets, ×10⁹/L (median)" = "Platelets, ×10<sup>9</sup>/L",
           "WBC, ×10⁹/L (median)" = "WBC, ×10<sup>9</sup>/L", "Marrow blasts, % (median)" = "Marrow blasts, %", "MDS/AML (10–19% blasts)" = "MDS/AML, 10–19% blasts",
           "Scored, n" = "Scored, n", "Scored AML, n" = "Scored, n")
feat_md <- function(f, g) ifelse(g == "Genes", paste0("*", f, "*"), ifelse(f %in% names(SHORT), SHORT[f], f))
block <- function(groups, feat_order = NULL, top = TRUE) {
  d <- P[P$group %in% groups, ]
  ord <- unlist(lapply(groups, function(g) if (g == "Genes") GORD else unique(P$feature[P$group == g])))
  d$fkey <- paste(d$group, d$feature, sep = "::"); keys <- unlist(lapply(groups, function(g) paste(g, if (g == "Genes") GORD else unique(P$feature[P$group == g]), sep = "::")))
  d$fkey <- factor(d$fkey, levels = rev(keys)); d$grp <- factor(grp_lab[d$group], levels = unique(grp_lab[groups]))
  ylab <- setNames(feat_md(sub("^.*::", "", keys), sub("::.*$", "", keys)), keys)
  ggplot(d, aes(class, fkey)) + geom_tile(aes(fill = shade), colour = "white", linewidth = 0.3) +
    geom_text(aes(label = lab, colour = !is.na(shade) & shade > 0.55, size = ifelse(type == "n", 5.8, 6.5) / .pt), family = "Helvetica") +
    scale_size_identity() +
    scale_fill_gradient(low = "#F2F2F2", high = "#2E3B4E", limits = c(0, 1), na.value = "white", breaks = c(0, 0.5, 1),
                        labels = c("0%", "50%", "100%"), name = "Share of class (clinical rows:\nrange across classes)") +
    scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "grey10"), guide = "none") +
    scale_x_discrete(position = "top", labels = function(x) sprintf("%s (%s)", md_cls(x), format(NCLS[x], big.mark = ",", trim = TRUE))) + scale_y_discrete(labels = ylab) +
    facet_grid(grp ~ ., scales = "free_y", space = "free_y") + labs(x = NULL, y = NULL) +
    theme_classic(base_size = 8, base_family = "Helvetica") +
    theme(axis.line = element_blank(), axis.ticks = element_blank(),
          axis.text.x.top = if (top) element_markdown(angle = 50, hjust = 0, vjust = 0, size = 7, colour = "black") else element_blank(),
          axis.text.y = element_markdown(size = 7, colour = "black"), strip.background = element_blank(),
          strip.text.y.right = element_text(angle = -90, face = "bold", size = 7, lineheight = 0.95), panel.spacing.y = unit(1.2, "mm"),
          legend.position = "bottom", legend.title = element_text(size = 7.5), legend.text = element_text(size = 7),
          legend.key.width = unit(9, "mm"), legend.key.height = unit(2.5, "mm"), plot.margin = margin(2, 3, 2, 2))
}
left <- block("Genes")
right <- block(c("Cytogenetics", "Clinical", "Diagnosis", "Cohort", "IPSS-M (of scored)", "ELN2027 (of scored AML)"))
right <- right + theme(plot.margin = margin(2, 26, 2, 2))   # room for the last rotated column label
fig <- (left | right) + plot_layout(guides = "collect", widths = c(1, 1)) & theme(legend.position = "bottom") &
  guides(fill = guide_colourbar(title.position = "left", title.vjust = 1))
ggsave(file.path(OUT, "FigureS18_D.png"), fig, width = 16, height = 20, units = "cm", dpi = 600, bg = "white")
ggsave(file.path(OUT, "FigureS18_D.pdf"), fig, width = 16, height = 20, units = "cm", device = cairo_pdf)
