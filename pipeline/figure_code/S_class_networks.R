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
# Figure 1 — (A) two-dimensional density map of the nine classes; (B) class profile of genes, cytogenetic lesions and blood values.
# Supplementary figure — sampling-based Bayesian networks of the nine MARCS classes.
# Edge posteriors come from 01_sample_networks.R (BiDAG; an edge is kept when its averaged posterior exceeds
# 0.90 over two 100,000-iteration partition-MCMC chains). Node size follows plot_clusters2_sampling(): the class
# frequency of the feature divided by its maximum over the nine classes. Drawn with ggplot2
# (clustNet::nice_DAG_plot needs ggraph and clipped long labels at +-1.2).
source(file.path(MARCS_ROOT, "pipeline/figure_code/00_style.R"))
suppressPackageStartupMessages({library(data.table); library(ggnewscale)})
FIG <- FIGID[["networks"]]
fit <- readRDS(file.path(MARCS_ROOT, "data/source/marcs_9k.rds"))
stopifnot(identical(names(fit$clustermembership), master$ID), identical(as.integer(fit$clustermembership), as.integer(master$ClusterNum)))
dat <- as.data.frame(fit$data); feats <- colnames(dat)
NET_DIR <- file.path(HAEM, "cache/networks")
adjs <- lapply(1:9, function(k) { f <- file.path(NET_DIR, sprintf("cluster_%d_it100000.rds", k)); if (!file.exists(f)) stop("missing ", f, " - run 01_sample_networks.R"); readRDS(f)$adj })
# display names (legend explains: CK complex karyotype; -5/-7/-17 = del(5q)/-5, del(7q)/-7, del(17p)/-17)
DISP <- c(X.8 = "+8", complex = "CK", X.17 = "-17", X.5 = "-5", X.7 = "-7", inv.16. = "inv(16)", inv.3. = "inv(3)", t.6.9. = "t(6;9)", t.8.21. = "t(8;21)",
          t.9.11. = "t(9;11)", t.9.22. = "t(9;22)", t.v.11. = "t(v;11)", BM_BLASTS = "Blasts", HB = "Hb", PLT = "PLT", WBC = "WBC", AGE = "Age", SEX = "Sex")
disp <- ifelse(feats %in% names(DISP), DISP[feats], feats)
type <- ifelse(feats %in% GENES32, "Gene", ifelse(feats %in% CYTO12, "Cytogenetic lesion", ifelse(feats %in% c("AGE", "SEX"), "Covariate", "Hematological variable")))
TYPE_COL <- c("Gene" = "#7F97C2", "Cytogenetic lesion" = "#064273", "Hematological variable" = "#E8505B", "Covariate" = "#3F3F3F")
# node size: plot_clusters2_sampling() rule (binary_frequency / column max over classes)
memb <- fit$clustermembership
freq <- t(sapply(1:9, function(k) colSums(dat[memb == k, ]) / sum(memb == k)))
rel <- sweep(freq, 2, apply(freq, 2, max), "/")
# circle layout (igraph "circle": node i at angle 2*pi*(i-1)/n, counter-clockwise from 3 o'clock)
n <- length(feats); ang <- 2 * pi * (seq_len(n) - 1) / n
nodes <- data.frame(id = seq_len(n), feat = feats, lab = disp, type = type, x = cos(ang), y = sin(ang), deg = ang * 180 / pi)
nodes$hj <- ifelse(nodes$deg > 90 & nodes$deg < 270, 1, 0); nodes$rot <- ifelse(nodes$hj == 1, nodes$deg + 180, nodes$deg)
nodes$face <- ifelse(nodes$type == "Gene", "italic", "plain")
bez <- function(p0, p2, ctrl = 0.15, m = 40) { c1 <- (p0 + p2) / 2 * ctrl; t <- seq(0, 1, length.out = m)
  data.frame(x = (1 - t)^2 * p0[1] + 2 * (1 - t) * t * c1[1] + t^2 * p2[1], y = (1 - t)^2 * p0[2] + 2 * (1 - t) * t * c1[2] + t^2 * p2[2]) }
# 50 labels on one ring do not fit legibly in a 5.3-cm cell (tested: overlapping at 7 pt). Each class is drawn on
# its own ring holding the features with >=1 retained edge plus the features for which this class has the highest
# frequency of all classes (rel == 1), in the canonical feature order, so that every label is 8 pt and complete.
NODE_PT <- 8
ring <- function(sel) { idx <- which(sel); m <- length(idx); an <- 2 * pi * (seq_len(m) - 1) / m + pi / 2
  d <- nodes[idx, ]; d$x <- cos(an); d$y <- sin(an); d$deg <- (an * 180 / pi) %% 360
  d$hj <- ifelse(d$deg > 90 & d$deg < 270, 1, 0); d$rot <- ifelse(d$hj == 1, d$deg + 180, d$deg); d }
net_plot <- function(k, cls) {
  a <- adjs[[k]]; a <- (a + t(a)) > 0; sel <- rowSums(a) > 0 | rel[k, ] >= 0.999
  nd <- ring(sel); pos <- match(seq_len(n), nd$id)
  e <- which(upper.tri(a) & a, arr.ind = TRUE)
  ed <- if (nrow(e)) do.call(rbind, lapply(seq_len(nrow(e)), function(i) { u <- pos[e[i, 1]]; v <- pos[e[i, 2]]; cbind(bez(c(nd$x[u], nd$y[u]), c(nd$x[v], nd$y[v])), eid = i) })) else NULL
  nd$size <- 0.6 + rel[k, nd$id] * 2.4
  L <- if (nrow(nd) > 22) 1.62 else 1.8          # the 29-node ring is drawn larger so that its labels stay apart
  num(FIG, "A", "nodes_shown", nrow(nd), cls)
  num(FIG, "A", "edges", nrow(e), cls)
  g <- ggplot() + { if (!is.null(ed)) geom_path(data = ed, aes(x, y, group = eid), linewidth = 0.3, colour = "grey15", alpha = 0.85) } +
    geom_point(data = nd, aes(x, y, size = size, fill = type), shape = 21, colour = "white", stroke = 0.15) +
    geom_text(data = nd, aes(x * 1.09, y * 1.09, label = lab, angle = rot, hjust = hj, fontface = face), size = GT(NODE_PT), family = FONT, colour = "black") +
    scale_size_identity() + scale_fill_manual(values = TYPE_COL, guide = "none") +
    coord_fixed(xlim = c(-L, L), ylim = c(-L - 0.12, L - 0.05), clip = "off") + theme_void(base_family = FONT) +
    annotate("richtext", x = 0, y = -L - 0.3, label = paste0("**", CLASS_MD_WRAP[cls], "**"), size = GT(8), family = FONT, fill = NA, label.colour = NA, vjust = 1, lineheight = 1, label.padding = unit(0, "pt")) +
    theme(plot.margin = margin(2, 2, 20, 2))
  g
}
ord <- match(CLASS_LEVELS, CLUSTER_MAP9)     # class k (paper order) -> cluster index
nets <- lapply(seq_along(CLASS_LEVELS), function(i) net_plot(ord[i], CLASS_LEVELS[i]))
# node-type legend
tl <- ggplot(data.frame(x = 1:4, y = 1, t = factor(names(TYPE_COL), levels = names(TYPE_COL))), aes(x, y, fill = t)) + geom_point(shape = 21, size = 2.2, colour = "white", alpha = 0) +
  scale_fill_manual(values = TYPE_COL, name = NULL) + guides(fill = guide_legend(nrow = 1, override.aes = list(alpha = 1, size = 2.4))) + theme_void(base_family = FONT) +
  theme(legend.position = "inside", legend.position.inside = c(0.5, 0.5), legend.text = element_text(size = PT_LEG), legend.key.spacing.x = unit(2, "mm"))

netgrid <- wrap_plots(nets, ncol = 3)
fig <- netgrid / tl + plot_layout(heights = c(15.4, 0.45))
save_haem(fig, FIG, DIR_SUPP, W2, 16.5)
write_numbers(FIG, DIR_SUPP)
