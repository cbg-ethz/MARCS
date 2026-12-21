#!/usr/bin/env Rscript
# 08_figures.R — additional supplementary figures (13 Nov 2026): MARCS versus Tazi 2022, Kewan 2023 and IWG-PM taxonomies.
ROOT <- Sys.getenv("TAXCOMP_ROOT", "."); setwd(ROOT)
invisible(Sys.setlocale("LC_ALL", "C.UTF-8"))
suppressPackageStartupMessages({ library(ggplot2); library(patchwork); library(survival); library(scales) })
dir.create("figures", showWarnings = FALSE)
theme_set(theme_classic(base_size = 8, base_family = "Liberation Sans") + theme(axis.text = element_text(colour = "#242424"),
  plot.title = element_text(face = "bold", size = 9), plot.tag = element_text(face = "bold", size = 10),
  panel.grid.major.x = element_line(colour = "#eeeeee", linewidth = .2), legend.position = "bottom", legend.title = element_blank()))
C1 <- "#0072B2"; C2 <- "#D55E00"; C3 <- "#009E73"; C4 <- "#CC79A7"; CG <- "#7a7a7a"
MARCS_ORDER <- c("SF3B1-dominant low-blast MDS", "TET2-dominant low-blast", "ASXL1-dominant dysplastic", "oligomutated",
                 "secondary-type AML", "SRSF2-dominant", "TP53-complex", "NPM1-mutant AML", "fusion-enriched AML")
# class names of 13 Nov 2026 (frozen labels in the data files keep the former names)
NEWNAME <- c("U2AF1/ASXL1 dysplastic" = "ASXL1-dominant dysplastic", "oligomutated MDS/AML" = "oligomutated",
             "spliceosome–chromatin myelodysplasia-related" = "secondary-type AML")
rename_marcs <- function(x) unname(ifelse(x %in% names(NEWNAME), NEWNAME[x], x))
it <- function(x) x  # labels kept plain (class names italicised in Word legends where gene symbols occur)

heat <- function(x, rowvar, rowlab, roworder = NULL, title) {
  tab <- as.data.frame(table(R = x[[rowvar]], M = x$MARCS)); names(tab) <- c("R", "M", "n")
  tot <- aggregate(n ~ R, tab, sum); tab$share <- tab$n / tot$n[match(tab$R, tot$R)]
  if (is.null(roworder)) roworder <- names(sort(tapply(as.integer(factor(x$MARCS, MARCS_ORDER)), x[[rowvar]], mean)))
  tab$R <- factor(tab$R, rev(roworder)); tab$M <- factor(tab$M, MARCS_ORDER)
  rl <- setNames(sprintf("%s (n=%d)", tot$R, tot$n), tot$R)
  ggplot(tab, aes(M, R, fill = share)) + geom_tile(colour = "white", linewidth = .3) +
    geom_text(aes(label = ifelse(n > 0, n, ""), colour = share > .5), size = 2.1) +
    scale_fill_gradient(low = "#f3f6fa", high = "#125a8a", limits = c(0, 1), labels = percent, name = "Row share") +
    scale_colour_manual(values = c(`FALSE` = "#202020", `TRUE` = "white"), guide = "none") +
    scale_y_discrete(labels = rl) + labs(x = "MARCS class", y = rowlab, title = title) +
    theme(axis.text.x = element_text(angle = 40, hjust = 1), legend.position = "right", legend.title = element_text(size = 7), panel.grid = element_blank(),
          axis.line = element_blank())
}

perf_plot <- function(met, models, labels, groups, title, metric = "C_corrected", xl = "Optimism-corrected C") {
  d <- met[met$tau == 5 & met$model %in% models, ]
  d$lab <- factor(labels[match(d$model, models)], rev(unique(labels))); d$grp <- groups[match(d$model, models)]
  ggplot(d, aes(.data[[metric]], lab, colour = grp)) + geom_segment(aes(x = min(.data[[metric]]) - .01, xend = .data[[metric]], yend = lab), linewidth = .3, colour = "#cccccc") +
    geom_point(size = 2) + geom_text(aes(label = sprintf("%.3f", .data[[metric]])), hjust = -.35, size = 2.2, show.legend = FALSE) +
    scale_colour_manual(values = c("reference" = CG, "MARCS" = C1, "comparator" = C2, "both" = C3, "Kewan groups" = C4, "IWG-PM" = "#E69F00")) +
    scale_x_continuous(expand = expansion(mult = c(.02, .28))) + labs(x = xl, y = NULL, title = title)
}

# ---------------------------------------------------------------- Figure A1: Tazi
tz <- read.csv("data/tazi_marcs_assignments.csv", stringsAsFactors = FALSE, na.strings = c("", "NA")); tz$MARCS <- rename_marcs(tz$MARCS)
met <- read.csv("results/tazi/T3_model_performance.csv", stringsAsFactors = FALSE); met1 <- met[grepl("ELN2022-scored", met$population), ]
TORD <- c("inv(16)", "t(8;21)", "t(v;11q23)/KMT2A", "t(6;9)", "inv(3)", "NPM1", "CEBPA biallelic", "DNMT3A-IDH1/2", "WT1", "Trisomies",
          "No events", "mNOS", "s-AML1 (1 s-AML gene)", "s-AML2 (>=2 s-AML genes)", "TP53/complex")
pA <- heat(tz, "tazi16", "Tazi et al. 2022 class", TORD, "Tazi cohort (n=3,542): 15 Tazi classes observed (no t(15;17))")
mods <- c("age+sex", "MARCS+age+sex", "Tazi+age+sex", "MARCS+Tazi+age+sex", "ELN2022+age+sex", "MARCS+ELN2022+age+sex", "Tazi+ELN2022+age+sex", "MARCS+Tazi+ELN2022+age+sex")
labs_ <- c("Age + sex", "+ MARCS (9)", "+ Tazi (16)", "+ MARCS + Tazi", "ELN2022 + age + sex", "+ MARCS (9) ", "+ Tazi (16) ", "+ MARCS + Tazi ")
grps <- c("reference", "MARCS", "comparator", "both", "reference", "MARCS", "comparator", "both")
pB <- perf_plot(met1, mods, labs_, grps, "C index (n=3,096)")
pC <- perf_plot(met1, mods, labs_, grps, "IPA at 5 years", "IPA_corrected", "Optimism-corrected IPA") + theme(axis.text.y = element_blank())
# KM within fusion-enriched AML by Tazi class
fe <- tz[tz$MARCS == "fusion-enriched AML", ]; tt <- table(fe$tazi16); keep <- names(tt)[tt >= 20]
fe$grp <- ifelse(fe$tazi16 %in% keep, fe$tazi16, "other Tazi classes")
fe$grp <- factor(fe$grp, intersect(c(TORD, "other Tazi classes"), unique(fe$grp)))
km <- survfit(Surv(OS_YEARS, OS_STATUS) ~ grp, fe)
kd <- data.frame(time = km$time, surv = km$surv, strata = rep(sub("grp=", "", names(km$strata)), km$strata))
kd <- rbind(data.frame(time = 0, surv = 1, strata = unique(kd$strata)), kd)
kd$strata <- factor(kd$strata, levels(fe$grp)); nlab <- table(fe$grp)
pal <- c("#0072B2", "#56B4E9", "#D55E00", "#E69F00", "#CC79A7", "#009E73", "#F0E442", "#999999", "#000000", "#882255")
pD <- ggplot(kd, aes(time, surv, colour = strata)) + geom_step(linewidth = .45) + coord_cartesian(xlim = c(0, 8)) +
  scale_colour_manual(values = setNames(pal[seq_along(levels(kd$strata))], levels(kd$strata)), labels = sprintf("%s (n=%d)", levels(kd$strata), as.integer(nlab[levels(kd$strata)]))) +
  scale_y_continuous(labels = percent, limits = c(0, 1)) + labs(x = "Years", y = "Overall survival", title = sprintf("Fusion-enriched AML (n=%d) by Tazi class", nrow(fe))) +
  guides(colour = guide_legend(ncol = 1)) + theme(legend.text = element_text(size = 6), legend.position = "right") + theme(legend.key.height = unit(3, "mm"))
# E: MARCS minus Tazi by AML population (all ELN2022-scored; blast-defined AML; AML-MR)
dd <- rbind(read.csv("results/tazi/T4_paired_differences.csv", stringsAsFactors = FALSE), read.csv("results/tazi_blast_defined/S4_paired_differences.csv", stringsAsFactors = FALSE),
            read.csv("results/tazi_alternatives/R4_variant_paired_differences.csv", stringsAsFactors = FALSE))
dd <- dd[dd$tau == 5 & dd$metric %in% c("C", "IPA") & grepl("Tazi\\+", dd$model_B) & !grepl("Tazi", dd$model_A) & !grepl("all patients", dd$population), ]
dd <- dd[!duplicated(dd[, c("population", "metric", "model_A", "model_B")]), ]
dd$row <- with(dd, ifelse(grepl("blast-defined", population), "Blast-defined AML* (n=1,556): MARCS 9",
               ifelse(grepl("myelodysplasia-related", population), "AML-MR only (n=844): MARCS 9",
               ifelse(grepl("WHO genetic", model_A), "All AML (n=3,096): MARCS 9 + WHO genetic label",
               ifelse(grepl("split", model_A), "All AML (n=3,096): MARCS 10 (fusion-enriched split)", "All AML (n=3,096): MARCS 9")))))
dd$pop <- factor(dd$row, rev(c("All AML (n=3,096): MARCS 9", "All AML (n=3,096): MARCS 10 (fusion-enriched split)", "All AML (n=3,096): MARCS 9 + WHO genetic label",
                               "Blast-defined AML* (n=1,556): MARCS 9", "AML-MR only (n=844): MARCS 9")))
dd$adj <- factor(ifelse(grepl("ELN2022", dd$model_A), "Class + ELN2022 + age + sex", "Class + age + sex"), c("Class + age + sex", "Class + ELN2022 + age + sex"))
dd$metric <- factor(ifelse(dd$metric == "C", "Delta C (Harrell)", "Delta IPA at 5 years"), c("Delta C (Harrell)", "Delta IPA at 5 years"))
write.csv(dd, "results/FigA1E_source.csv", row.names = FALSE)
pE <- ggplot(dd, aes(diff_corrected, pop, colour = adj)) + geom_vline(xintercept = 0, linetype = 2, linewidth = .3, colour = "#777777") +
  geom_errorbarh(aes(xmin = ci_lo, xmax = ci_hi), height = .25, linewidth = .4, position = position_dodge(width = .5)) +
  geom_point(size = 1.6, position = position_dodge(width = .5)) + facet_wrap(~metric, scales = "free_x") +
  scale_colour_manual(values = c(C1, C2)) + labs(x = "MARCS minus Tazi (optimism-corrected; 95% interval)", y = NULL,
  title = "MARCS minus Tazi, by AML population") +
  scale_x_continuous(breaks = scales::breaks_pretty(n = 4)) + theme(strip.background = element_blank(), strip.text = element_text(face = "bold"), legend.position = "right")
fA1 <- pA / ((pB | pC) + plot_layout(guides = "collect")) / pD / pE + plot_layout(heights = c(1.45, 0.9, 0.8, 0.95)) + plot_annotation(tag_levels = "A")
ggsave("figures/FigA1_Tazi_comparison.pdf", fA1, width = 18, height = 28, units = "cm", device = cairo_pdf)
ggsave("figures/FigA1_Tazi_comparison.png", fA1, width = 18, height = 28, units = "cm", dpi = 300)

# ---------------------------------------------------------------- Figure A2: Kewan (if available)
if (file.exists("results/kewan/K3_model_performance.csv")) {
  kw <- read.csv("data/kewan_marcs_assignments.csv", stringsAsFactors = FALSE, na.strings = c("", "NA")); kw$MARCS <- rename_marcs(kw$MARCS)
  km_ <- read.csv("results/kewan/K3_model_performance.csv", stringsAsFactors = FALSE); k1 <- km_[grepl("WHO 2022 MDS \\(n=", km_$population), ]
  kA <- heat(kw, "MC", "Kewan et al. 2023 molecular cluster", paste0("MC-", c(4, 10, 2, 6, 8, 3, 5, 7, 9, 12, 14, 1, 11, 13)),
             sprintf("Kewan cohort (n=%s): 14 molecular clusters (ordered by risk group)", format(nrow(kw), big.mark = ",")))
  mods <- c("age+sex", "MARCS+age+sex", "Kewan MC (14)+age+sex", "Kewan risk groups (5)+age+sex", "IWG-PM (adapted)+age+sex",
            "IPSS-M+age+sex", "MARCS+IPSS-M+age+sex", "Kewan MC (14)+IPSS-M+age+sex", "Kewan risk groups (5)+IPSS-M+age+sex", "IWG-PM (adapted)+IPSS-M+age+sex")
  labs_ <- c("Age + sex", "+ MARCS (9)", "+ Kewan MC (14)", "+ Kewan groups (5)", "+ IWG-PM adapted", "IPSS-M + age + sex", "+ MARCS (9) ", "+ Kewan MC (14) ", "+ Kewan groups (5) ", "+ IWG-PM adapted ")
  grps <- c("reference", "MARCS", "comparator", "Kewan groups", "IWG-PM", "reference", "MARCS", "comparator", "Kewan groups", "IWG-PM")
  kB <- perf_plot(k1, mods, labs_, grps, sprintf("C index, MDS (n=%s)", format(k1$n[1], big.mark = ",")))
  kC <- perf_plot(k1, mods, labs_, grps, "IPA at 5 years", "IPA_corrected", "Optimism-corrected IPA") + theme(axis.text.y = element_blank())
  fA2 <- kA / ((kB | kC) + plot_layout(guides = "collect")) + plot_layout(heights = c(1.4, 1)) + plot_annotation(tag_levels = "A")
  ggsave("figures/FigA2_Kewan_comparison.pdf", fA2, width = 18, height = 19, units = "cm", device = cairo_pdf)
  ggsave("figures/FigA2_Kewan_comparison.png", fA2, width = 18, height = 19, units = "cm", dpi = 300)
}

# ---------------------------------------------------------------- Figure A3: one panel for all head-to-head comparisons
rows <- list()
addrow <- function(file, pop_pat, A, Bm, cmp, setting, adj) { if (!file.exists(file)) return(NULL); d <- read.csv(file, stringsAsFactors = FALSE)
  d <- d[d$tau == 5 & d$metric == "C" & grepl(pop_pat, d$population) & d$model_A == A & d$model_B == Bm, ]
  if (nrow(d)) rows[[length(rows) + 1]] <<- data.frame(comparison = cmp, setting = setting, adjustment = adj, d[1, c("diff_corrected", "ci_lo", "ci_hi")]) }
addrow("results/iwgpm/I4_paired_differences.csv", "IWG-PM cohort", "MARCS+age+sex", "IWG-PM+age+sex", "vs IWG-PM (16+2 groups)\nIWG-PM cohort, MDS", "MDS", "age + sex")
addrow("results/iwgpm/I4_paired_differences.csv", "IWG-PM cohort", "MARCS+IPSS-M+age+sex", "IWG-PM+IPSS-M+age+sex", "vs IWG-PM (16+2 groups)\nIWG-PM cohort, MDS", "MDS", "+ disease risk score")
addrow("results/tazi/T4_paired_differences.csv", "ELN2022-scored", "MARCS+age+sex", "Tazi+age+sex", "vs Tazi 2022 (16 classes)\nTazi cohort, AML", "AML", "age + sex")
addrow("results/tazi/T4_paired_differences.csv", "ELN2022-scored", "MARCS+ELN2022+age+sex", "Tazi+ELN2022+age+sex", "vs Tazi 2022 (16 classes)\nTazi cohort, AML", "AML", "+ disease risk score")
addrow("results/kewan/K4_paired_differences.csv", "WHO 2022 MDS \\(n=", "MARCS+age+sex", "Kewan MC (14)+age+sex", "vs Kewan 2023 (14 clusters)\nKewan cohort, MDS", "MDS", "age + sex")
addrow("results/kewan/K4_paired_differences.csv", "WHO 2022 MDS \\(n=", "MARCS+IPSS-M+age+sex", "Kewan MC (14)+IPSS-M+age+sex", "vs Kewan 2023 (14 clusters)\nKewan cohort, MDS", "MDS", "+ disease risk score")
addrow("results/kewan/K4_paired_differences.csv", "WHO 2022 MDS \\(n=", "MARCS+age+sex", "Kewan risk groups (5)+age+sex", "vs Kewan 2023 (5 risk groups)\nKewan cohort, MDS", "MDS", "age + sex")
addrow("results/kewan/K4_paired_differences.csv", "WHO 2022 MDS \\(n=", "MARCS+IPSS-M+age+sex", "Kewan risk groups (5)+IPSS-M+age+sex", "vs Kewan 2023 (5 risk groups)\nKewan cohort, MDS", "MDS", "+ disease risk score")
addrow("results/kewan/K4_paired_differences.csv", "WHO 2022 MDS \\(n=", "MARCS+age+sex", "IWG-PM (adapted)+age+sex", "vs IWG-PM adapted (16 groups)\nKewan cohort, MDS", "MDS", "age + sex")
addrow("results/kewan/K4_paired_differences.csv", "WHO 2022 MDS \\(n=", "MARCS+IPSS-M+age+sex", "IWG-PM (adapted)+IPSS-M+age+sex", "vs IWG-PM adapted (16 groups)\nKewan cohort, MDS", "MDS", "+ disease risk score")
S <- do.call(rbind, rows); write.csv(S, "results/FigA3_summary_deltaC.csv", row.names = FALSE)
S$comparison <- factor(S$comparison, rev(unique(S$comparison))); S$adjustment <- factor(S$adjustment, c("age + sex", "+ disease risk score"))
f3 <- ggplot(S, aes(diff_corrected, comparison, colour = adjustment)) + geom_vline(xintercept = 0, linetype = 2, linewidth = .3, colour = "#777777") +
  geom_errorbarh(aes(xmin = ci_lo, xmax = ci_hi), height = .2, linewidth = .4, position = position_dodge(width = .55)) +
  geom_point(size = 1.8, position = position_dodge(width = .55)) +
  scale_colour_manual(values = c("age + sex" = C1, "+ disease risk score" = C2),
                      labels = c("Class + age + sex", "Class + risk score (IPSS-M or ELN2022) + age + sex")) +
  labs(x = "ΔC, MARCS minus comparator taxonomy (optimism-corrected Harrell's C, overall survival; 95% interval)", y = NULL,
       title = "MARCS (9 classes) versus disease-specific taxonomies, same patients") + guides(colour = guide_legend(reverse = FALSE))
ggsave("figures/FigA3_summary_deltaC.pdf", f3, width = 18, height = 9, units = "cm", device = cairo_pdf)
ggsave("figures/FigA3_summary_deltaC.png", f3, width = 18, height = 9, units = "cm", dpi = 300)
cat("figures done\n")
