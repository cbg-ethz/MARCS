# Summary figure for the SRSF2 sub-characterisation: prognostic effect of co-mutations in the discovery cohorts
# and in Beat AML (A), clonal order relative to SRSF2 (B), and the diagnosis axis (C).
ROOT <- Sys.getenv("MARCS_ROOT", normalizePath("."))
suppressPackageStartupMessages({library(data.table); library(ggplot2); library(patchwork)})
OUT <- file.path(ROOT, "analyses/srsf2_dominant/results")
FIG <- file.path(ROOT, "analyses/srsf2_dominant/figures"); dir.create(FIG, FALSE, TRUE)
LAB <- c(RAS = "RAS pathway", "RAS pathway" = "RAS pathway", cyto_trisomy8 = "+8")
lab <- function(x) ifelse(x %in% names(LAB), LAB[x], x)
COL <- c("discovery (SRSF2-dominant)" = "#2E5A87", "Beat AML (SRSF2-mutated)" = "#A4453A")

## A. overall survival by co-mutation
d1 <- fread(file.path(OUT, "S1_comutation_OS_within_SRSF2.csv"))[population == "SRSF2-dominant"]
d1 <- d1[, .(feature, HR, lo, hi, set = "discovery (SRSF2-dominant)")]
d2 <- fread(file.path(OUT, "E3_public_BeatAML_OS.csv"))[, .(feature, HR, lo, hi, set = "Beat AML (SRSF2-mutated)")]
d2[feature == "RAS", feature := "RAS"]
a <- rbind(d1, d2)[feature %in% c("STAG2", "RAS", "NRAS", "ETV6", "ASXL1", "RUNX1", "BCOR", "TET2", "IDH2", "IDH1")]
a[, feature := factor(lab(feature), rev(c("STAG2", "RAS pathway", "NRAS", "ETV6", "BCOR", "ASXL1", "RUNX1", "TET2", "IDH1", "IDH2")))]
a[, set := factor(set, names(COL))]
pA <- ggplot(a, aes(HR, feature, colour = set)) +
  geom_vline(xintercept = 1, linetype = 2, colour = "grey55") +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0, position = position_dodge(0.55), linewidth = 0.5) +
  geom_point(position = position_dodge(0.55), size = 1.9) +
  scale_x_continuous(trans = "log", breaks = c(0.25, 0.5, 1, 2, 4), limits = c(0.2, 4.2)) +
  scale_colour_manual(values = COL, name = NULL) +
  labs(x = "hazard ratio for overall survival (95% CI)", y = NULL,
       title = "A  Co-mutations and survival within SRSF2-mutated disease") +
  theme_minimal(base_size = 9) + theme(legend.position = "top", panel.grid.minor = element_blank(),
                                       axis.text.y = element_text(face = "italic"))

## B. clonal order
b1 <- fread(file.path(OUT, "V2_SRSF2_partner_clonal_order.csv"))[grp == "SRSF2-dominant" & n >= 10]
b1 <- b1[, .(gene, smaller = partner_subclonal, similar, larger = partner_larger, cohort = "IWG-PM (SRSF2-dominant)")]
b2 <- fread(file.path(OUT, "E1_public_clonal_order.csv"))[!(x_linked) | cohort == "Beat AML"]
b2 <- b2[, .(gene, smaller = partner_smaller, similar, larger = partner_larger, cohort)]
b <- rbind(b1, b2)[gene %in% c("ASXL1", "RUNX1", "STAG2", "BCOR", "NRAS", "RAS pathway", "TET2", "IDH2", "SETBP1")]
b[gene == "NRAS", gene := "RAS pathway"]
b <- melt(b, id.vars = c("gene", "cohort"), variable.name = "order", value.name = "pct")
b[, order := factor(order, c("larger", "similar", "smaller"),
                    c("partner larger than SRSF2", "similar", "partner smaller than SRSF2"))]
b[, gene := factor(lab(gene), rev(c("RAS pathway", "SETBP1", "BCOR", "ASXL1", "RUNX1", "STAG2", "IDH2", "TET2")))]
b <- b[!is.na(gene)]
pB <- ggplot(b, aes(pct, gene, fill = order)) +
  geom_col(width = 0.72) + facet_wrap(~ cohort, nrow = 1) +
  scale_fill_manual(values = c("partner larger than SRSF2" = "#7D9BBA", similar = "#D9D2C5",
                               "partner smaller than SRSF2" = "#A4453A"), name = NULL) +
  labs(x = "% of patients carrying both mutations", y = NULL,
       title = "B  Clonal order: variant allele fraction of the partner relative to SRSF2") +
  theme_minimal(base_size = 9) + theme(legend.position = "top", panel.grid.minor = element_blank(),
                                       axis.text.y = element_text(face = "italic"), strip.text = element_text(size = 7.5))

## C. diagnosis axis
c1 <- fread(file.path(OUT, "S2_comutation_by_diagnosis_adjusted.csv"))[grepl("all SRSF2", contrast)]
c1 <- c1[, .(feature, OR, lo, hi, set = "discovery, IWG-PM")]
c2 <- fread(file.path(OUT, "E2_public_MSK_CMML_vs_MDS.csv"))[, .(feature, OR, lo, hi, set = "MSK")]
cc <- rbind(c1, c2)[feature %in% c("TET2", "RAS", "STAG2", "ASXL1", "RUNX1", "IDH2")]
cc[, feature := factor(lab(feature), rev(c("TET2", "RAS pathway", "ASXL1", "RUNX1", "IDH2", "STAG2")))]
cc <- cc[is.finite(lo) & is.finite(hi) & lo > 0]
pC <- ggplot(cc, aes(OR, feature, colour = set)) +
  geom_vline(xintercept = 1, linetype = 2, colour = "grey55") +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0, position = position_dodge(0.55), linewidth = 0.5) +
  geom_point(position = position_dodge(0.55), size = 1.9) +
  scale_x_continuous(trans = "log", breaks = c(0.03, 0.1, 0.3, 1, 3, 10)) +
  scale_colour_manual(values = c("discovery, IWG-PM" = "#2E5A87", "MSK" = "#6F8F5F"), name = NULL) +
  labs(x = "odds ratio, CMML versus MDS (SRSF2-mutated patients)", y = NULL,
       title = "C  Co-mutations and monocytic presentation") +
  theme_minimal(base_size = 9) + theme(legend.position = "top", panel.grid.minor = element_blank(),
                                       axis.text.y = element_text(face = "italic"))

p <- (pA / pB / pC) + plot_layout(heights = c(1.15, 1, 0.9))
ggsave(file.path(FIG, "SRSF2_subgroups.pdf"), p, width = 7.4, height = 9.2)
ggsave(file.path(FIG, "SRSF2_subgroups.png"), p, width = 7.4, height = 9.2, dpi = 200)
cat("written", file.path(FIG, "SRSF2_subgroups.pdf"), "\n")
