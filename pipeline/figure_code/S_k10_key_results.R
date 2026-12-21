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
# Supplementary Figure S4 (v3, new) — key results with the k = 10 partition next to k = 9 (REPORT_D item 7; D7_item07_* tables).
#   k = 10 clusters are named by maximum-Jaccard mapping to the k = 9 classes (D7_item07_k10_names.csv); reference = the
#   oligomutated(-like) class. (A) cause-specific HR for AML and for death without AML, whole IWG-PM, age-adjusted (Table 2B model);
#   (B) 5-year cumulative incidence of AML (Aalen–Johansen, 95% CI); (C) P values of the key tests; (D) optimism-corrected delta c
#   of class over the clinical references (S19 / item 11 models).
source(file.path(MARCS_ROOT, "pipeline/figure_code/00_style.R"))
source(file.path(MARCS_ROOT, "pipeline/figure_code/forest_tools.R"))
FIG <- FIGID[["k10_results"]]
hr <- td("D7_item07_Table2_HR_k9_k10.csv"); cif <- td("D7_item07_Table2_CIF5_k9_k10.csv"); tst <- td("D7_item07_Table2_tests_k9_k10.csv")
lm <- td("D7_item07_LunnMcNeil_k9_k10.csv"); s8 <- td("D7_item07_S8_within_IPSSM_k9_k10.csv"); s11 <- td("D7_item07_S11_k9_k10.csv"); nm <- td("D7_item07_k10_names.csv")
REF <- "oligomutated MDS/AML"
pairs <- data.frame(k9 = c("TP53-complex", "RUNX1/BCOR high-blast", "U2AF1/ASXL1 dysplastic", REF, "low-blast myelodysplastic/CMML-like", "SF3B1-dominant low-blast MDS"),
                    k10 = c("k10-3 TP53-complex-like", "k10-5 SRSF2 (RUNX1/BCOR + CMML-like)", "k10-2 U2AF1/ASXL1-like", "k10-4 oligomutated-like", NA, "k10-10 SF3B1-like"), stringsAsFactors = FALSE)
# k = 10 display labels in the v3 class names (the composite cluster joins the SRSF2-dominant and TET2-dominant low-blast classes)
K10LAB <- c("k10-3 TP53-complex-like" = "*TP53*-complex-like", "k10-5 SRSF2 (RUNX1/BCOR + CMML-like)" = "*SRSF2*-like (SRSF2-dominant + TET2-dominant)",
            "k10-2 U2AF1/ASXL1-like" = "*U2AF1/ASXL1*-like", "k10-4 oligomutated-like" = "oligomutated-like", "k10-10 SF3B1-like" = "*SF3B1*-like")
stopifnot(all(na.omit(pairs$k10) %in% nm$name))
pairs$lab <- paste0(CLASS_MD[pairs$k9], "<br><span style='color:#555555'>k=10: ", ifelse(is.na(pairs$k10), "no counterpart", K10LAB[pairs$k10]), "</span>")
KPAL <- c(`9` = "black", `10` = "white"); KSH <- c(`9` = 22, `10` = 21)
# ---- A: cause-specific HRs ----
a <- do.call(rbind, lapply(seq_len(nrow(pairs)), function(i) { p <- pairs[i, ]; if (p$k9 == REF) return(NULL)
  do.call(rbind, lapply(c("csHR AML", "csHR death w/o AML"), function(md) { r9 <- hr[hr$k == 9 & hr$model == md & hr$term == p$k9, ]; r10 <- hr[hr$k == 10 & hr$model == md & hr$term %in% p$k10, ]
    rbind(data.frame(lab = p$lab, k9 = p$k9, model = md, k = "9", HR = r9$HR, lo = r9$lo, hi = r9$hi),
          if (nrow(r10)) data.frame(lab = p$lab, k9 = p$k9, model = md, k = "10", HR = r10$HR, lo = r10$lo, hi = r10$hi)) })) }))
for (i in seq_len(nrow(a))) { g <- paste(a$k9[i], a$model[i], paste0("k=", a$k[i]), sep = " | "); num(FIG, "A", "HR", a$HR[i], g); num(FIG, "A", "lo", a$lo[i], g); num(FIG, "A", "hi", a$hi[i], g) }
a$lab <- factor(a$lab, levels = rev(pairs$lab)); a$k <- factor(a$k, levels = c("9", "10"))
a$model <- factor(ifelse(a$model == "csHR AML", "AML transformation", "Death without AML"), levels = c("AML transformation", "Death without AML"))
refd <- data.frame(model = factor(levels(a$model), levels = levels(a$model)), lab = factor(pairs$lab[pairs$k9 == REF], levels = levels(a$lab)))
pA <- ggplot(a, aes(HR, lab, shape = k, fill = k)) + geom_vline(xintercept = 1, linetype = "22", linewidth = LW_AXIS, colour = "grey40") +
  geom_linerange(aes(xmin = lo, xmax = hi), position = position_dodge(width = 0.6), linewidth = LW_CURVE) +
  geom_point(position = position_dodge(width = 0.6), size = 1.8, stroke = 0.45) + facet_wrap(~model, nrow = 1) +
  geom_label(data = refd, aes(x = 1, y = lab, label = "reference"), inherit.aes = FALSE, size = GT(PT_ANNOT), family = FONT, fill = "white", label.size = 0) +
  scale_shape_manual(values = KSH, name = NULL, labels = c("k = 9", "k = 10")) + scale_fill_manual(values = KPAL, name = NULL, labels = c("k = 9", "k = 10")) +
  scale_x_log10(breaks = c(0.1, 0.3, 1, 3), labels = c("0.1", "0.3", "1", "3")) + scale_y_discrete(drop = FALSE) +
  labs(x = "Cause-specific HR (log scale)", y = NULL, tag = "A") + theme_haem() + tag_theme +
  theme(axis.text.y = element_markdown(size = PT_TICK, lineheight = 1.05), legend.position = "top", legend.margin = margin(0, 0, 0, 0), strip.text = element_text(size = PT_TICK, face = "plain"))
# ---- B: 5-year CIF of AML ----
bb <- do.call(rbind, lapply(seq_len(nrow(pairs)), function(i) { p <- pairs[i, ]; r9 <- cif[cif$k == 9 & cif$class == p$k9, ]; r10 <- cif[cif$k == 10 & cif$class %in% p$k10, ]
  rbind(data.frame(lab = p$lab, k9 = p$k9, k = "9", est = r9$cif5_AML, lo = r9$lo, hi = r9$hi, n = r9$n), if (nrow(r10)) data.frame(lab = p$lab, k9 = p$k9, k = "10", est = r10$cif5_AML, lo = r10$lo, hi = r10$hi, n = r10$n)) }))
for (i in seq_len(nrow(bb))) { g <- paste(bb$k9[i], paste0("k=", bb$k[i]), sep = " | "); num(FIG, "B", "cif5", bb$est[i], g); num(FIG, "B", "n", bb$n[i], g) }
bb$lab <- factor(bb$lab, levels = rev(pairs$lab)); bb$k <- factor(bb$k, levels = c("9", "10"))
pB <- ggplot(bb, aes(100 * est, lab, shape = k, fill = k)) + geom_linerange(aes(xmin = 100 * lo, xmax = 100 * hi), position = position_dodge(width = 0.6), linewidth = LW_CURVE) +
  geom_point(position = position_dodge(width = 0.6), size = 1.8, stroke = 0.45) + scale_shape_manual(values = KSH, guide = "none") + scale_fill_manual(values = KPAL, guide = "none") +
  scale_x_continuous(limits = c(0, 50), breaks = seq(0, 50, 10)) + labs(x = "Percent", y = NULL, tag = "B") + theme_haem() + tag_theme +
  facet_wrap(~"5-year CIF of AML") + theme(axis.text.y = element_blank(), strip.text = element_text(size = PT_TICK, face = "plain"))
# ---- C: P values of key tests ----
lmr <- function(k, pat) lm$interaction_p[lm$k == k & grepl(pat, lm$label, fixed = TRUE)]
s8r <- function(k, st, col) s8[[col]][s8$k == k & s8$stratum == st]
it2 <- "item 2: 2,201 continuous IPSS-M (FG / csAML class LRT in the two P columns)"
md11 <- function(k, ref) s11$LRT_p[s11$k == k & s11$subset == "MDS_2201" & s11$reference == ref]
tests <- list(
  list("Table 2: Fine–Gray, class", function(k) tst$FG_p[tst$k == k]),
  list("Class × cause: whole IWG-PM + IPSS-M", function(k) lmr(k, "with IPSS-M")),
  list("Class × cause: IPSS-M L+VL", function(k) lmr(k, "Low + Very-Low")),
  list("Class × cause: IPSS-M VH+H", function(k) lmr(k, "Very-High + High")),
  list("IPSS-M L+VL: CIF of AML (Gray)", function(k) s8r(k, "Low + Very-Low", "CIF_gray_p")),
  list("IPSS-M L+VL: cs AML, age-adjusted", function(k) s8r(k, "Low + Very-Low", "csAML_ageadj_p")),
  list("IPSS-M VH+H: CIF of AML (Gray)", function(k) s8r(k, "Very-High + High", "CIF_gray_p")),
  list("IPSS-M VH+H: cs AML, age-adjusted", function(k) s8r(k, "Very-High + High", "csAML_ageadj_p")),
  list("Continuous IPSS-M: Fine–Gray AML, class", function(k) s8r(k, it2, "CIF_gray_p")),
  list("Continuous IPSS-M: cs AML, class", function(k) s8r(k, it2, "csAML_ageadj_p")),
  list("MDS OS: class added to IPSS-M + age", function(k) md11(k, "IPSSM_score + age")))
cc <- do.call(rbind, lapply(seq_along(tests), function(i) data.frame(i = i, lab = tests[[i]][[1]], p9 = tests[[i]][[2]](9), p10 = tests[[i]][[2]](10))))
for (i in seq_len(nrow(cc))) { num(FIG, "C", "p_k9", cc$p9[i], cc$lab[i], printed = fmtP_txt(cc$p9[i])); num(FIG, "C", "p_k10", cc$p10[i], cc$lab[i], printed = fmtP_txt(cc$p10[i])) }
cc$y <- rev(seq_len(nrow(cc))); yl <- c(0.4, nrow(cc) + 1.4)
cl <- function(p) sub("^=", "", fmtP_txt(p))
cc$t9 <- cl(cc$p9); cc$t10 <- cl(cc$p10)
pts <- rbind(data.frame(y = cc$y, k = "9", lp = pmin(-log10(pmax(cc$p9, 1e-300)), 45)), data.frame(y = cc$y, k = "10", lp = pmin(-log10(pmax(cc$p10, 1e-300)), 45)))
pts$k <- factor(pts$k, levels = c("9", "10")); pts$yy <- pts$y + ifelse(pts$k == "9", 0.15, -0.15)
c1 <- txt_col(cc, "lab", "Test", header_x = 0.08, ylim = yl, tag = "C"); c2 <- txt_col(cc, "t9", "k = 9", hjust = 1, ylim = yl); c3 <- txt_col(cc, "t10", "k = 10", hjust = 1, ylim = yl)
fpC <- ggplot(pts, aes(lp, yy, shape = k, fill = k)) + annotate("segment", x = -log10(0.05), xend = -log10(0.05), y = yl[1], yend = nrow(cc) + 0.5, linetype = "22", linewidth = LW_AXIS, colour = "grey40") +
  geom_point(size = 1.8, stroke = 0.45) + scale_shape_manual(values = KSH, guide = "none") + scale_fill_manual(values = KPAL, guide = "none") +
  scale_x_continuous(trans = "sqrt", limits = c(0, 45), breaks = c(0, -log10(0.05), 5, 10, 20, 40), labels = c("1", "0.05", "1e−5", "1e−10", "1e−20", "1e−40"), expand = c(0.01, 0)) +
  scale_y_continuous(limits = yl, expand = c(0, 0)) + labs(x = expression(italic(P)~"(square-root scale of"~-log[10]*italic(P)*")"), y = NULL) + theme_haem() +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(), axis.line.y = element_blank(), axis.text.x = element_text(size = PT_TICK))
pC <- wrap_plots(c1, c2, c3, fpC, nrow = 1, widths = c(5.6, 1.4, 1.4, 7.4))
# ---- D: corrected delta c ----
dsel <- list(c("AML_Tazi", "eln2022_s6 + age + counts", "AML, Tazi: ELN2022 + age + counts"), c("AML_3217", "eln2022_s6 + age + counts", "AML, n=3,217: ELN2022 + age + counts"),
             c("MDS_2201", "IPSSM_score + age", "MDS, n=2,201: IPSS-M + age"), c("MDS_2201", "IPSSM_score + age + counts", "MDS, n=2,201: IPSS-M + age + counts"))
dd <- do.call(rbind, lapply(dsel, function(z) do.call(rbind, lapply(c(9, 10), function(k) { r <- s11[s11$k == k & s11$subset == z[1] & s11$reference == z[2], ]
  data.frame(lab = z[3], k = as.character(k), est = r$delta_c_corrected, lo = r$corrected_ci_lo_shifted, hi = r$corrected_ci_hi_shifted) }))))
for (i in seq_len(nrow(dd))) { g <- paste(dd$lab[i], paste0("k=", dd$k[i]), sep = " | "); num(FIG, "D", "delta_c_corrected", dd$est[i], g); num(FIG, "D", "ci_lo", dd$lo[i], g); num(FIG, "D", "ci_hi", dd$hi[i], g) }
dd$lab <- factor(dd$lab, levels = rev(sapply(dsel, `[`, 3))); dd$k <- factor(dd$k, levels = c("9", "10"))
pD <- ggplot(dd, aes(est, lab, shape = k, fill = k)) + geom_vline(xintercept = 0, linetype = "22", linewidth = LW_AXIS, colour = "grey40") +
  geom_linerange(aes(xmin = lo, xmax = hi), position = position_dodge(width = 0.6), linewidth = LW_CURVE) + geom_point(position = position_dodge(width = 0.6), size = 1.8, stroke = 0.45) +
  scale_shape_manual(values = KSH, guide = "none") + scale_fill_manual(values = KPAL, guide = "none") +
  scale_x_continuous(breaks = c(0, 0.01, 0.02)) + labs(x = "Optimism-corrected Δc (OS)", y = NULL, tag = "D") + theme_haem() + tag_theme
top <- wrap_plots(pA, pB, nrow = 1, widths = c(2, 1))
fig <- wrap_plots(wrap_elements(full = top), wrap_elements(full = pC), wrap_elements(full = pD), ncol = 1, heights = c(7.6, 6.2, 3.8))
save_haem(fig, FIG, DIR_SUPP, W2, 21)
write_numbers(FIG, DIR_SUPP)
