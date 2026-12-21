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
# Supplementary Figures S1-S3 (label-independent): AIC/BIC model selection; stability over 100 EM restarts; k = 9 versus k = 10 partition.
source(file.path(MARCS_ROOT, "pipeline/figure_code/00_style.R"))
# ---------------- S1: BIC grid (data/totIC_filtered.rds; generate_figures.R::make_bic_k_selection_figure) ----------------
FIG <- FIGID[["model_selection"]]
st <- readRDS(file.path(MARCS_ROOT, "data/bic_aic/totIC_filtered.rds"))
k_values <- 5:13; chi_vec <- c(0.001, 0.5, 1, 2, 3)
bm <- matrix(NA_real_, length(k_values), length(chi_vec), dimnames = list(k_values, chi_vec))
for (idx in seq_len(min(length(st$output), 35, length(bm)))) bm[((idx - 1) %% length(k_values)) + 1, ((idx - 1) %/% length(k_values)) + 1] <- st$output[[idx]]$testBIC
dm <- sweep(bm, 2, apply(bm, 2, function(x) if (all(is.na(x))) NA else min(x, na.rm = TRUE)), "-")
bd <- as.data.frame(as.table(pmin(dm, 100)), stringsAsFactors = FALSE); names(bd) <- c("k", "chi", "dBIC"); bd$k <- as.integer(bd$k); bd$chi <- factor(bd$chi, levels = as.character(chi_vec))
bd$raw <- as.vector(dm)
for (i in seq_len(nrow(bd))) num(FIG, "A", "delta_BIC", bd$raw[i], sprintf("k=%d chi=%s", bd$k[i], bd$chi[i]))
num(FIG, "A", "k_min_bic_chi0.5", k_values[which.min(bm[, "0.5"])]); num(FIG, "A", "dBIC_k9_chi0.5", dm["9", "0.5"]); num(FIG, "A", "dBIC_k11_chi0.5", dm["11", "0.5"])
p1 <- ggplot(bd, aes(chi, k, fill = dBIC)) + geom_tile(colour = "white", linewidth = 0.4) +
  geom_tile(data = bd[bd$k == 9, ], fill = NA, colour = "#C0392B", linewidth = 0.8) +
  scale_y_continuous(breaks = k_values, expand = c(0, 0)) + scale_x_discrete(expand = c(0, 0)) +
  scale_fill_gradient2(high = "#F4F4FA", low = "#0F6B6B", mid = "#7FB3B3", midpoint = 50, limits = c(0, 100), na.value = "grey70",
                       name = "ΔBIC", breaks = c(0, 25, 50, 75, 100), labels = c("0", "25", "50", "75", "≥100")) +
  labs(x = expression("Clustering penalty "*chi), y = "Number of classes (k)") + theme_haem() +
  theme(axis.line = element_blank(), axis.ticks = element_blank(), legend.key.height = unit(6, "mm"), legend.key.width = unit(3, "mm")) +
  labs(tag = "A") + tag_theme
# (B, C) AIC and BIC by k at chi = 0.5, filtered grid (= the 7,180-patient cohort); class_analyses/tables/D_k_selection.csv
ks <- td("D_k_selection.csv"); ks <- ks[ks$file == "totIC_filtered.rds", ]; ks <- ks[order(ks$k), ]
for (i in seq_len(nrow(ks))) { num(FIG, "B", "dBIC_vs_min", ks$dBIC_vs_min[i], sprintf("k=%d", ks$k[i])); num(FIG, "B", "dAIC_vs_min", ks$dAIC_vs_min[i], sprintf("k=%d", ks$k[i]))
  num(FIG, "B", "BIC_grid_vs_table", bm[as.character(ks$k[i]), "0.5"] - ks$BIC[i], sprintf("k=%d", ks$k[i]), note = "grid testBIC minus D_k_selection BIC (0 expected)")
  if (i > 1) { num(FIG, "C", "AIC_gain", ks$AIC_gain_from_previous_k[i], sprintf("k=%d", ks$k[i]), printed = comma0(round(ks$AIC_gain_from_previous_k[i])))
    num(FIG, "C", "BIC_gain", ks$BIC_gain_from_previous_k[i], sprintf("k=%d", ks$k[i]), printed = comma0(round(ks$BIC_gain_from_previous_k[i]))) } }
kl <- rbind(data.frame(k = ks$k, d = ks$dBIC_vs_min, crit = "BIC"), data.frame(k = ks$k, d = ks$dAIC_vs_min, crit = "AIC"))
CPAL <- c(BIC = "#0F6B6B", AIC = "#BB3E03")
lab_b <- ks[ks$k %in% 8:11, ]
p2 <- ggplot(kl, aes(k, d, colour = crit, shape = crit)) + geom_vline(xintercept = 9, colour = "#C0392B", linewidth = LW_AXIS, linetype = "22") +
  geom_line(linewidth = LW_CURVE) + geom_point(size = 1.4, fill = "white", stroke = 0.5) +
  geom_label(data = lab_b, aes(k, dBIC_vs_min + 230, label = sprintf("%.1f", dBIC_vs_min)), inherit.aes = FALSE, size = GT(PT_ANNOT), family = FONT, colour = CPAL[["BIC"]],
             fill = "white", label.size = 0, label.padding = unit(0.6, "pt")) +
  scale_colour_manual(values = CPAL, name = NULL) + scale_shape_manual(values = c(AIC = 21, BIC = 22), name = NULL) +
  scale_x_continuous(breaks = 5:13) + scale_y_continuous(labels = comma0, expand = expansion(mult = c(0.03, 0.06))) +
  labs(x = "Number of classes (k)", y = "Difference from the minimum", tag = "B") + theme_haem() + tag_theme +
  theme(legend.position = "inside", legend.position.inside = c(0.97, 0.97), legend.justification = c(1, 1))
gl <- rbind(data.frame(k = ks$k[-1], g = ks$AIC_gain_from_previous_k[-1], crit = "AIC"), data.frame(k = ks$k[-1], g = ks$BIC_gain_from_previous_k[-1], crit = "BIC"))
p3 <- ggplot(gl, aes(factor(k), g, fill = crit)) + geom_hline(yintercept = 0, linewidth = LW_AXIS) +
  geom_col(position = position_dodge(width = 0.8), width = 0.75) +
  geom_text(data = gl[gl$crit == "AIC", ], aes(label = comma0(round(g))), position = position_nudge(x = -0.2), vjust = -0.35, size = GT(PT_ANNOT), family = FONT, angle = 0) +
  scale_fill_manual(values = CPAL, name = NULL) + 
  scale_y_continuous(labels = comma0, expand = expansion(mult = c(0.05, 0.1))) +
  labs(x = "Number of classes k (decrease from k \u2212 1 to k)", y = "Decrease in criterion", tag = "C") + theme_haem() + tag_theme +
  theme(legend.position = "inside", legend.position.inside = c(0.97, 0.97), legend.justification = c(1, 1))
p1 <- (p1 | (p2 / p3)) + plot_layout(widths = c(0.8, 1.2))
save_haem(p1, FIG, DIR_SUPP, W2, 12)
write_numbers(FIG, DIR_SUPP)

# ---------------- S2: stability over 100 EM restarts (core_analyses B8 tables) ----------------
FIG <- FIGID[["seeds"]]
sd <- read.csv(file.path(T2, "B8_seeds.csv")); jac <- read.csv(file.path(T2, "B8_class_recovery_jaccard.csv"), check.names = FALSE)
pps <- read.csv(file.path(T2, "B8_per_patient_stability.csv")); sd$published <- sd$identical_to_published
# summaries over all 100 restarts (B8_seed_stability.R definition: the published restart included)
num(FIG, "A", "n_restarts", nrow(sd)); num(FIG, "A", "ARI_median", median(sd$ARI_vs_published))
num(FIG, "A", "ARI_q1", quantile(sd$ARI_vs_published, 0.25)); num(FIG, "A", "ARI_q3", quantile(sd$ARI_vs_published, 0.75)); num(FIG, "A", "ARI_min", min(sd$ARI_vs_published))
pa <- ggplot(sd, aes(final_objective, ARI_vs_published)) +
  geom_point(data = sd[!sd$published, ], shape = 21, size = 1.3, fill = "#4F8FB0", colour = "white", stroke = 0.2) +
  geom_point(data = sd[sd$published, ], shape = 23, size = 2.4, fill = "#9B2226", colour = "black", stroke = 0.3) +
  annotate("text", x = sd$final_objective[sd$published], y = 1.0, label = "published fit", hjust = 1.1, vjust = 0.2, size = GT(PT_ANNOT), family = FONT) +
  scale_y_continuous(limits = c(min(sd$ARI_vs_published) - 0.02, 1.01)) + scale_x_continuous(labels = comma0) +
  labs(x = "Final EM objective (log-likelihood)", y = "Adjusted Rand index\nwith the published partition", tag = "A") + theme_haem() + tag_theme
jac$class <- factor(jac$class, levels = rev(CLASS_LEVELS)); pps$class <- factor(pps$class, levels = rev(CLASS_LEVELS))
pst <- pps %>% group_by(class) %>% summarise(med = median(coclustering_with_classmates_all100), q1 = quantile(coclustering_with_classmates_all100, .25),
                                            q3 = quantile(coclustering_with_classmates_all100, .75), lt05 = 100 * mean(coclustering_with_classmates_all100 < 0.5), n = n(), .groups = "drop")
for (i in seq_len(nrow(jac))) { num(FIG, "B", "jaccard_median", jac$jaccard_median_all100[i], as.character(jac$class[i])); num(FIG, "B", "pct_restarts_jaccard_gt0.8", jac$pct_seeds_jaccard_gt0.8[i], as.character(jac$class[i]), printed = paste0(jac$pct_seeds_jaccard_gt0.8[i], "%")) }
for (i in seq_len(nrow(pst))) { num(FIG, "C", "cocluster_median", pst$med[i], as.character(pst$class[i])); num(FIG, "C", "pct_patients_lt0.5", pst$lt05[i], as.character(pst$class[i]), printed = sprintf("%.1f%%", pst$lt05[i])) }
ylab_md <- setNames(CLASS_MD, CLASS_LEVELS)
pb <- ggplot(jac, aes(jaccard_median_all100, class)) + geom_errorbarh(aes(xmin = jaccard_q1, xmax = jaccard_q3), height = 0, linewidth = LW_CURVE) +
  geom_point(aes(fill = class), shape = 21, size = 2, stroke = 0.3, colour = ifelse(jac$class %in% PASTEL, CASE_COL, "black")) + scale_fill_manual(values = PAL, guide = "none") +
  geom_text(aes(x = 1.012, label = paste0(pct_seeds_jaccard_gt0.8, "%")), hjust = 0, size = GT(PT_ANNOT), family = FONT) +
  scale_x_continuous(limits = c(0.85, 1.05), breaks = seq(0.85, 1, 0.05)) + scale_y_discrete(labels = ylab_md) +
  labs(x = "Best-matching Jaccard index", y = NULL, tag = "B") + theme_haem() + tag_theme + theme(axis.text.y = element_markdown(size = PT_TICK))
pc <- ggplot(pst, aes(med, class)) + geom_errorbarh(aes(xmin = q1, xmax = q3), height = 0, linewidth = LW_CURVE) +
  geom_point(aes(fill = class), shape = 21, size = 2, stroke = 0.3, colour = ifelse(pst$class %in% PASTEL, CASE_COL, "black")) + scale_fill_manual(values = PAL, guide = "none") +
  geom_text(aes(x = 1.012, label = sprintf("%.1f%%", lt05)), hjust = 0, size = GT(PT_ANNOT), family = FONT) +
  scale_x_continuous(limits = c(0.85, 1.05), breaks = seq(0.85, 1, 0.05)) + scale_y_discrete(labels = NULL) +
  labs(x = "Fraction of restarts co-clustered\nwith class-mates", y = NULL, tag = "C") + theme_haem() + tag_theme
fig <- free(pa) / (pb | pc) + plot_layout(heights = c(1, 1.1))
save_haem(fig, FIG, DIR_SUPP, W2, 15)
write_numbers(FIG, DIR_SUPP)

# ---------------- S3: k = 9 versus k = 10 (core_analyses B4 tables) ----------------
FIG <- FIGID[["k10_partition"]]
cf <- read.csv(file.path(T2, "B4_confusion_k9_x_k10.csv"), check.names = FALSE); mp <- read.csv(file.path(T2, "B4_k10_to_k9_mapping.csv")); ari <- read.csv(file.path(T2, "B4_ari_ami.csv"))
mat <- as.matrix(cf[, -1]); rownames(mat) <- cf$k9_class
ord <- mp$k10[order(match(mp$mapped_k9_class, CLASS_LEVELS), -mp$jaccard)]
lng <- as.data.frame(as.table(mat)); names(lng) <- c("k9", "k10", "n")
lng$k9 <- factor(lng$k9, levels = rev(CLASS_LEVELS)); lng$k10 <- factor(lng$k10, levels = as.character(ord))
lng <- lng %>% group_by(k9) %>% mutate(row_pct = 100 * n / sum(n)) %>% ungroup()
for (i in seq_len(nrow(lng))) if (lng$n[i] > 0) num(FIG, "A", "k9_x_k10", lng$n[i], paste(lng$k9[i], lng$k10[i], sep = " | "), printed = lng$n[i])
for (i in seq_len(nrow(mp))) num(FIG, "A", "k10_n", mp$n_k10[i], paste0("k10-", mp$k10[i]), printed = mp$n_k10[i])
num(FIG, "A", "ARI", ari$ARI)
k10lab <- setNames(sprintf("%d\n(%s)", seq_along(ord), comma0(mp$n_k10[match(ord, mp$k10)])), as.character(ord))
rs <- rowSums(mat); for (cl in names(rs)) num(FIG, "A", "k9_n", rs[[cl]], cl, printed = rs[[cl]])
pk <- ggplot(lng, aes(k10, k9, fill = row_pct)) + geom_tile(colour = "white", linewidth = 0.3) +
  geom_text(aes(label = ifelse(n > 0, comma0(n), ""), colour = row_pct > 50), size = GT(PT_TICK), family = FONT) +
  scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "black"), guide = "none") +
  scale_fill_gradient(low = "#F4F1EA", high = "#005F73", limits = c(0, 100), name = "% of k = 9\nclass") +
  scale_x_discrete(labels = k10lab, position = "top") + scale_y_discrete(labels = function(x) sprintf("%s (%s)", CLASS_MD_WRAP[x], comma0(rs[x]))) +
  labs(x = "k = 10 cluster (patients)", y = NULL) + theme_haem() +
  theme(axis.text.y = element_markdown(size = PT_TICK, lineheight = 1.05), axis.line = element_blank(), axis.ticks = element_blank(), legend.key.height = unit(5, "mm"), legend.key.width = unit(3, "mm"))
save_haem(pk, FIG, DIR_SUPP, W2, 10)
write_numbers(FIG, DIR_SUPP)
