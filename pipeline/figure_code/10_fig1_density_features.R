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
# (A) follows clustNet::density_plot: each patient is scored against every class network, the scores give a
#     membership distribution, patients are compared by Jensen-Shannon divergence and the matrix is reduced by
#     classical multidimensional scaling (01b_density_embedding.R writes the cached embedding). Each class is
#     drawn as its 50% kernel-density contour over its own patients, in the class colours of Figure 2.
# (B) counts carriers (CEBPA: any mutation, once per patient) of the 32 genes and 12 cytogenetic lesions.
source(file.path(MARCS_ROOT, "pipeline/figure_code/00_style.R"))
suppressPackageStartupMessages({library(data.table); library(ggnewscale)})
FIG <- "Figure1"
fit <- readRDS(file.path(MARCS_ROOT, "data/source/marcs_9k.rds"))
stopifnot(identical(names(fit$clustermembership), master$ID), identical(as.integer(fit$clustermembership), as.integer(master$ClusterNum)))
dat <- as.data.frame(fit$data); feats <- colnames(dat)

# ---- (A) density map of the nine classes ------------------------------------
suppressPackageStartupMessages({library(ggrepel)})
EMB <- file.path(HAEM, "cache/density/density_embedding_k9.rds")
if (!file.exists(EMB)) stop("missing ", EMB, " - run pipeline/figure_code/01b_density_embedding.R")
emb <- readRDS(EMB)
stopifnot(identical(emb$ids, master$ID), identical(as.integer(emb$memb), as.integer(master$ClusterNum)))
dens <- data.table(x = emb$xy[, 1], y = emb$xy[, 2], class = factor(master$class, levels = CLASS_LEVELS))
dark <- function(h, f = 0.62) { r <- grDevices::col2rgb(h) * f; grDevices::rgb(r[1], r[2], r[3], maxColorValue = 255) }
PAL_D <- setNames(vapply(PAL[CLASS_LEVELS], dark, ""), CLASS_LEVELS)

# 50% contour of a two-dimensional kernel density estimate, one class at a time (ks::kde, cont = 50).
# The plug-in bandwidth is widened (x1.6) so that each contour reads as one region at print size; the
# narrower default traces the same cores as a set of slivers.
SMOOTH <- 1.6
kde_of <- function(cl) { p <- as.matrix(dens[class == cl, .(x, y)]); ks::kde(p, H = ks::Hpi(p) * SMOOTH^2, gridsize = c(401, 401)) }
contour50 <- function(cl) {
  z <- kde_of(cl); lev <- ks::contourLevels(z, cont = 50)
  cl_lines <- grDevices::contourLines(z$eval.points[[1]], z$eval.points[[2]], z$estimate, levels = lev)
  if (!length(cl_lines)) return(NULL)
  rbindlist(lapply(seq_along(cl_lines), function(i)
    data.table(class = cl, piece = i, x = cl_lines[[i]]$x, y = cl_lines[[i]]$y)))
}
ctr <- rbindlist(lapply(CLASS_LEVELS, contour50))
ctr[, class := factor(class, levels = CLASS_LEVELS)]
ctr[, grp := paste(class, piece)]

# label each class at the mode of its density; ggrepel moves a label only as far as it must
pm <- function(txt, n) {                       # plotmath label, gene name in italic
  g <- sub("^([A-Z0-9]+)(-|–).*$", "\\1", txt)
  if (grepl("^[A-Z][A-Z0-9]+$", g) && g %in% c(GENES32, "TP53")) {
    sprintf("italic('%s')*'%s (n=%s)'", g, substring(txt, nchar(g) + 1), format(n, big.mark = ","))
  } else sprintf("'%s (n=%s)'", txt, format(n, big.mark = ","))
}
mode_of <- function(cl) {
  z <- kde_of(cl); w <- which(z$estimate == max(z$estimate), arr.ind = TRUE)[1, ]
  n <- sum(dens$class == cl)
  data.table(class = cl, x = z$eval.points[[1]][w[1]], y = z$eval.points[[2]][w[2]], n = n,
             label = pm(as.character(CLASS_DISPLAY[[cl]]), n))
}
lab <- rbindlist(lapply(CLASS_LEVELS, mode_of))
lab[, class := factor(class, levels = CLASS_LEVELS)]
for (i in seq_len(nrow(lab))) {
  num(FIG, "A", "class_mode_dim1", round(lab$x[i], 4), as.character(lab$class[i]))
  num(FIG, "A", "class_mode_dim2", round(lab$y[i], 4), as.character(lab$class[i]))
  num(FIG, "A", "class_n", lab$n[i], as.character(lab$class[i]))
}
num(FIG, "A", "patients_embedded", nrow(dens), "all classes")
num(FIG, "A", "mds_eigenvalue_1", round(emb$eigenvalues[1], 2), "")
num(FIG, "A", "mds_eigenvalue_2", round(emb$eigenvalues[2], 2), "")

# Display-only radial rescaling: each distance r from the map centre (median of both axes) becomes RAD_A*log(1 + r/RAD_A),
# which magnifies the crowded centre (by up to ~3.5x relative to the periphery) while keeping directions and the order of
# distances from the centre. Contours and label anchors are computed on the original embedding, then rescaled.
RAD_A <- as.numeric(Sys.getenv("MARCS_FIG1_RADA", "0.15")); c0 <- c(median(dens$x), median(dens$y))
radial <- function(x, y) { dx <- x - c0[1]; dy <- y - c0[2]; r <- sqrt(dx^2 + dy^2); s <- ifelse(r > 0, RAD_A * log1p(r / RAD_A) / r, 1); list(x = c0[1] + dx * s, y = c0[2] + dy * s) }
dens <- copy(dens); .t <- radial(dens$x, dens$y); dens[, `:=`(x = .t$x, y = .t$y)]
ctr  <- copy(ctr);  .t <- radial(ctr$x, ctr$y);   ctr[, `:=`(x = .t$x, y = .t$y)]
lab  <- copy(lab);  .t <- radial(lab$x, lab$y);   lab[, `:=`(x = .t$x, y = .t$y)]
pa <- ggplot() +
  geom_point(data = dens, aes(x, y, colour = class), size = 0.8, alpha = 0.45, stroke = 0) +
  geom_polygon(data = ctr, aes(x, y, group = grp, fill = class, colour = class),
               linewidth = 0.4, alpha = 0.25) +
  geom_text_repel(data = lab, aes(x, y, label = label, colour = class), parse = TRUE,
                  size = GT(9), family = FONT, fontface = "bold", seed = 1,
                  bg.colour = "white", bg.r = 0.18, segment.size = 0.25, segment.colour = "grey40",
                  min.segment.length = 0, box.padding = 0.7, point.padding = 0.2,
                  force = 12, max.overlaps = Inf, max.iter = 20000) +
  scale_colour_manual(values = PAL_D, guide = "none") +
  scale_fill_manual(values = PAL[CLASS_LEVELS], guide = "none") +
  coord_fixed(clip = "off") +
  labs(x = NULL, y = NULL) +
  theme_void(base_family = FONT) + tag_theme +
  theme(plot.margin = margin(2, 4, 2, 4))

# (B) class profile: per-class frequency of each gene and cytogenetic lesion, and median blood values.
# Genes reaching 10% in at least one class (less CBL and PHF6, the two rarest of those) are shown, so that every
# cytogenetic lesion fits; t(9;11) is pooled with the other 11q23/KMT2A rearrangements and t(9;22) is omitted
# (one carrier). The complete profile, with the rarer genes and the ICC 2022 diagnoses, is Supplementary Figure S2.
RED  <- c("#FBF3EE", "#D98C78", "#9B2226")            # class-palette red (#9B2226)
TEAL <- c("#EEF3F4", "#005F73")                       # class-palette teal (#005F73)
KMT2A <- c("t.9.11.", "t.v.11.")                      # pooled: patients with either rearrangement
CYTO_B <- c(complex = "CK", X.5 = "-5/5q", X.7 = "-7/7q", X.17 = "-17/17p", X.8 = "+8", inv.16. = "inv(16)",
            t.8.21. = "t(8;21)", t.v.11. = "t(v;11)", inv.3. = "inv(3)", t.6.9. = "t(6;9)")
has <- function(v) if (v == "CEBPA") master$CEBPA > 0 else if (v == "t.v.11.") Reduce(`|`, lapply(KMT2A, function(z) master[[z]] == 1)) else master[[v]] == 1
featB <- c(setNames(GENES32, GENES32), CYTO_B)
pr <- rbindlist(lapply(names(featB), function(v) { x <- has(v)
  data.table(class = CLASS_LEVELS, feature = featB[[v]], type = if (v %in% GENES32) "Gene" else "Cytogenetics",
             n = as.integer(table(factor(master$class[x], levels = CLASS_LEVELS))),
             N = as.integer(table(factor(master$class, levels = CLASS_LEVELS)))) }))
pr[, pct := 100 * n / N]
hb <- master$HB; hb[hb > 25] <- hb[hb > 25] / 10
cl <- data.table(class = master$class, Blasts = master$BM_BLASTS, WBC = master$WBC, Hb = hb, PLT = master$PLT)
CVB <- c(Blasts = "Blasts, %", WBC = "WBC", Hb = "Hb, g/dL", PLT = "PLT")
med <- rbindlist(lapply(names(CVB), function(v) cl[, .(feature = CVB[[v]], med = median(get(v), na.rm = TRUE)), by = class]))
med[, sc := (med - min(med)) / (max(med) - min(med)), by = feature]
med[, lab := fifelse(feature == "Hb, g/dL" | (feature == "WBC" & med < 10), sprintf("%.1f", med), sprintf("%.0f", med))]
med[, type := "Clinical"]
keepG <- pr[type == "Gene", .(mx = max(pct), tot = sum(n) / sum(N)), by = feature][mx >= 10][order(-tot)]$feature
keepG <- setdiff(keepG, c("CBL", "PHF6"))
levB <- c(keepG, pr[type == "Cytogenetics", .(tot = sum(n) / sum(N)), by = feature][order(-tot)]$feature, unname(CVB))
pr <- pr[feature %in% levB]
for (D in list(pr, med)) D[, feature := factor(as.character(feature), levels = levB)]
pr[, type := factor(type, c("Gene", "Cytogenetics", "Clinical"))]; med[, type := factor(type, levels(pr$type))]
pr[, class := factor(CLASS_DISPLAY[class], rev(unname(CLASS_DISPLAY)))]
med[, class := factor(CLASS_DISPLAY[class], levels(pr$class))]
ylabB <- setNames(mapply(pm, unname(CLASS_DISPLAY), as.integer(table(factor(master$class, levels = CLASS_LEVELS)))), unname(CLASS_DISPLAY))   # plotmath: gene in italic
UNITB <- c(WBC = "'WBC, '*10^9*'/L'", PLT = "'PLT, '*10^9*'/L'")   # the superscript has no glyph in the device font
labB <- function(v) ifelse(v %in% GENES32, paste0("italic('", v, "')"), ifelse(v %in% names(UNITB), UNITB[v], paste0("'", v, "'")))
for (i in seq_len(nrow(pr))) num(FIG, "B", "pct_by_class", round(pr$pct[i], 1), paste(pr$feature[i], pr$class[i], sep = " | "))
for (i in seq_len(nrow(med))) num(FIG, "B", "median_by_class", med$med[i], paste(med$feature[i], med$class[i], sep = " | "))
for (cl2 in CLASS_LEVELS) num(FIG, "all", "class_n", sum(master$class == cl2), cl2)
PT_CELL <- 5.5
pb <- ggplot(pr, aes(feature, class, fill = pct)) + geom_tile(colour = "white", linewidth = 0.35) +
  geom_text(aes(label = sprintf("%.0f", pct), colour = pct > 55), size = GT(PT_CELL), family = FONT) +
  scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "grey15"), guide = "none") +
  scale_fill_gradientn(colours = RED, limits = c(0, 100), name = "% of class",
                       guide = guide_colourbar(title.position = "top", title.hjust = 0, order = 1)) +
  new_scale_fill() + new_scale_colour() +
  geom_tile(data = med, aes(feature, class, fill = sc), colour = "white", linewidth = 0.35, inherit.aes = FALSE) +
  geom_text(data = med, aes(feature, class, label = lab, colour = sc > 0.6), size = GT(PT_CELL - 0.7), family = FONT, inherit.aes = FALSE) +
  scale_fill_gradient(low = TEAL[1], high = TEAL[2], limits = c(0, 1), breaks = c(0, 1), labels = c("lowest", "highest"),
                      name = "Median, scaled within row", guide = guide_colourbar(title.position = "top", title.hjust = 0, order = 2)) +
  scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = "grey15"), guide = "none") +
  scale_y_discrete(labels = function(v) parse(text = ylabB[v])) + scale_x_discrete(labels = function(v) parse(text = labB(v))) +
  facet_grid(. ~ type, scales = "free_x", space = "free_x") + labs(x = NULL, y = NULL, tag = "B") +
  theme_minimal(base_size = PT_TICK - 0.5, base_family = FONT) + tag_theme +
  theme(panel.grid = element_blank(),
        strip.text.x = element_text(face = "bold", size = PT_TICK - 0.5, margin = margin(0, 0, 1, 0)),
        axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = PT_TICK - 0.5),
        axis.text.y = element_text(size = PT_TICK - 0.5, hjust = 1),
        legend.position = "bottom", legend.box = "horizontal", legend.margin = margin(0, 0, 0, 0),
        legend.spacing.x = unit(0.9, "cm"), legend.box.spacing = unit(0.1, "cm"),
        legend.title = element_text(size = PT_TICK - 0.5), legend.text = element_text(size = PT_TICK - 1),
        legend.key.height = unit(0.17, "cm"), legend.key.width = unit(0.62, "cm"),
        plot.margin = margin(4, 6, 0, 6))

# panel A is wrapped so that it spans the full width (not aligned to the heatmap's tile area) and is centred
# the tag "A" belongs to the full-width wrapper, so it sits at the left edge of the figure, like "B"
fig <- (wrap_elements(full = pa) + labs(tag = "A") + tag_theme) / pb + plot_layout(heights = c(12.6, 6.4))
save_haem(fig, FIG, DIR_MAIN, W2, 21.5)
write_numbers(FIG, DIR_MAIN)
