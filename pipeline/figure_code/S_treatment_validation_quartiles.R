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
# Supplementary Figures S15-S17 (label-independent)
#   S15 OS by treatment group within each class (arms with <20 patients not drawn or tested; 29 Sep Supp Fig 14)
#   S16 OS by class in the external validation cohort (Bayer et al; classes <25 patients not drawn or tested; 29 Sep Supp Fig 16)
#   S17 OS by within-class quartile of source-reported bone marrow blasts (Tazi + IWG-PM, n = 4,348; 29 Sep Supp Fig 17)
source(file.path(MARCS_ROOT, "pipeline/figure_code/00_style.R"))
hrow <- function(r) PLOT_H + RT_ROW * (r + RT_PAD)
# ---------------- S15 ----------------
FIG <- FIGID[["treatment_within_class"]]; PANEL_W_CM <- 4.0
m <- master[!is.na(master$TG), ]; ARMS <- c("Intensive", "Non-Intensive", "Untreated")
TPAL <- c(Intensive = "#1B3D58", `Non-Intensive` = "#C46A1F", Untreated = "#8C8C8C")
ks <- lapply(CLASS_LEVELS, function(cl) km_fit(m[m$class == cl, ], "OS_YEARS", "OS_STATUS", grp = "TG", levels_all = ARMS, min_n = 20))
for (i in seq_along(ks)) log_fit(FIG, LETTERS[i], ks[[i]], "disp", CLASS_LEVELS[i])
pp <- lapply(seq_along(ks), function(i) km_panel_grob(ks[[i]], LETTERS[i], "Overall survival", "Log-rank", ks[[i]]$lr_disp["p"], palette = TPAL, rows_max = 3))
fig <- wrap_plots(pp, ncol = 3) / group_legend(ARMS, TPAL, labels = c("intensive", "non-intensive", "untreated"), ncol = 3, just = c(0.5, 0.5)) + plot_layout(heights = c(3 * hrow(3), 0.6))
save_haem(fig, FIG, DIR_SUPP, W2, 3 * hrow(3) + 1.1)
write_numbers(FIG, DIR_SUPP)

# ---------------- S16 ----------------
FIG <- FIGID[["validation"]]; PANEL_W_CM <- 4.0
vd <- file.path(MARCS_ROOT, "data/source/validation")
aml_data <- readRDS(file.path(vd, "aml_data.rds")); os_obj <- readRDS(file.path(vd, "os_data.rds"))
assign <- read.csv(file.path(MARCS_ROOT, "data/validation_assignments/validation_cluster_assignments.csv"), stringsAsFactors = FALSE)
stopifnot(nrow(aml_data) == 1323, identical(assign$UPI, aml_data$UPI))
v <- data.frame(Dx = aml_data$Dx, class = factor(assign$Cluster, levels = CLASS_LEVELS), OS_YEARS = as.numeric(os_obj$time) / 12, OS_STATUS = as.integer(os_obj$event > 0))
vm <- v[v$Dx %in% c("AML", "MDS") & !is.na(v$OS_YEARS) & !is.na(v$OS_STATUS), ]
sets <- list(A = vm, B = vm[vm$Dx == "AML", ], C = vm[vm$Dx == "MDS", ])
fs <- lapply(sets, function(d) km_fit(d, "OS_YEARS", "OS_STATUS", min_n = 25))
for (k in names(fs)) log_fit(FIG, k, fs[[k]], "disp", c(A = "validation AML+MDS", B = "validation AML", C = "validation MDS")[k])
r <- max(sapply(fs, function(f) length(f$groups)))
pp <- lapply(names(fs), function(k) km_panel_grob(fs[[k]], k, "Overall survival", "Log-rank", fs[[k]]$lr_disp["p"], rows_max = r))
shown <- CLASS_LEVELS[CLASS_LEVELS %in% unique(unlist(lapply(fs, `[[`, "groups")))]
fig <- wrap_plots(pp, nrow = 1) / class_legend(shown, ncol = 2) + plot_layout(heights = c(hrow(r), 1.9))
save_haem(fig, FIG, DIR_SUPP, W2, 11.5)
write_numbers(FIG, DIR_SUPP)

# ---------------- S17 ----------------
FIG <- FIGID[["blast_quartile"]]; PANEL_W_CM <- 4.0
b <- master[!is.na(master$BM_PCT), ]; stopifnot(nrow(b) == 4348)
num(FIG, "all", "n_total", nrow(b))
QL <- c("Q1", "Q2", "Q3", "Q4"); QPAL <- setNames(c("#9FC5D6", "#4F8FB0", "#C46A1F", "#5B1A10"), QL)
ks <- lapply(CLASS_LEVELS, function(cl) { d <- b[b$class == cl, ]; d$q <- paste0("Q", dplyr::ntile(d$BM_PCT, 4))   # as B3_tp53_discordance.R
  k <- km_fit(d, "OS_YEARS", "OS_STATUS", grp = "q", levels_all = QL)
  k$rng <- tapply(d$BM_PCT, d$q, function(x) sprintf("%s–%s", format(round(min(x), 1)), format(round(max(x), 1)))); k })
for (i in seq_along(ks)) { log_fit(FIG, LETTERS[i], ks[[i]], "disp", CLASS_LEVELS[i]); for (q in QL) num(FIG, LETTERS[i], "quartile_range", NA, paste(CLASS_LEVELS[i], q), note = ks[[i]]$rng[[q]]) }
# risk-table rows labelled with the quartile range (% blasts), keyed by colour
pp <- lapply(seq_along(ks), function(i) km_panel_grob(ks[[i]], LETTERS[i], "Overall survival", "Log-rank", ks[[i]]$lr_disp["p"], palette = QPAL, rows_max = 4))
fig <- wrap_plots(pp, ncol = 3) / group_legend(QL, QPAL, labels = c("first (lowest)", "second", "third", "fourth (highest)"), ncol = 4, title = "Within-class blast quartile", just = c(0.5, 0.5)) +
  plot_layout(heights = c(3 * hrow(4), 0.6))
save_haem(fig, FIG, DIR_SUPP, W2, 3 * hrow(4) + 1.1)
write_numbers(FIG, DIR_SUPP)
