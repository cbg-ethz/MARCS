# Paths resolved relative to MARCS_ROOT (repository root).
MARCS_ROOT <- Sys.getenv("MARCS_ROOT", unset = "")
if (!nzchar(MARCS_ROOT)) {
  wd <- normalizePath(getwd(), mustWork=TRUE)
  while (!file.exists(file.path(wd,"MARCS_REPOSITORY")) && dirname(wd)!=wd) wd <- dirname(wd)
  if (!file.exists(file.path(wd,"MARCS_REPOSITORY"))) stop("Run from code_github or set MARCS_ROOT")
  MARCS_ROOT <- wd
}
MARCS_ROOT <- normalizePath(MARCS_ROOT, mustWork=TRUE)
# D_refits_post.R — post-processing of the Euler LOCO / NOBLAST / REPRO refits (S-M8, Table S26, Figure S21).
# Euler port of pipeline/class_learning/post_refits_local.R (same assignment and Hungarian matching), extended with the
# analyses S-M8 lists: (iii) held-out class LRT and delta-c against the S21 reference (IPSS-M score + age), (iv) the
# continuous-IPSS-M transformation analysis (D4 primary model) and the very-low/low class x cause test (D3/D7 model),
# NOBLAST TP53-complex blast tiers (D8 pooled model). Every refit estimate is paired with the same estimate from the
# PUBLISHED labels on the identical reconstructed population, so the comparison does not depend on how closely the
# population reconstruction matches the class_analyses one (see 'population' rows in D_population_check.csv).
# Usage: Rscript --vanilla D_refits_post.R [B=500] [cores=4]
suppressPackageStartupMessages({
  library(survival); library(cmprsk); library(Hmisc); library(aricode); library(clue); library(ggplot2); library(parallel)
  library(clustNet); library(BiDAG)
})
args <- commandArgs(TRUE)
B     <- if (length(args) >= 1) as.integer(args[1]) else 500L
CORES <- if (length(args) >= 2) as.integer(args[2]) else 4L
ROOT <- MARCS_ROOT
REV  <- file.path(MARCS_ROOT,"pipeline/outcome_outputs")
RET  <- file.path(MARCS_ROOT, "pipeline/class_learning/return")
OUT  <- file.path(REV, "D_outputs"); dir.create(OUT, showWarnings = FALSE)
source(file.path(MARCS_ROOT, "pipeline/class_analyses/D_helpers.R"))     # lunn_mcneil, fg, lrt_p, keep_classes, add_splines, ...
source(file.path(MARCS_ROOT, "pipeline/class_analyses/D_addedvalue.R"))  # run_av, av_prep
wcsv <- function(x, f) write.csv(x, file.path(OUT, f), row.names = FALSE)

# ---------------- data ----------------
f_master <- file.path(MARCS_ROOT, "data/curated/MARCS_master_patient_table_7180.csv")
fit9 <- readRDS(file.path(MARCS_ROOT, "pipeline/class_learning/data/marcs_9k.rds"))
m <- read.csv(f_master, check.names = FALSE, stringsAsFactors = FALSE)
stopifnot(identical(names(fit9$clustermembership), m$ID), all(as.integer(fit9$clustermembership) == m$ClusterNum))
m$cohort <- ifelse(grepl("^PD", m$ID), "Tazi", ifelse(grepl("^CCF_", m$ID), "Kewan", ifelse(grepl("^(E|I)-H-", m$ID), "IWGPM", NA)))
stopifnot(!anyNA(m$cohort), sum(m$cohort == "Tazi") == 3542, sum(m$cohort == "Kewan") == 1357, sum(m$cohort == "IWGPM") == 2281)
NAME <- tapply(m$MARCS_class, m$ClusterNum, unique); NAME <- setNames(as.character(NAME), names(NAME))   # class number -> internal name
DISPLAY <- c("TP53-complex" = "TP53-complex", "RUNX1/BCOR high-blast" = "SRSF2-myelodysplasia-related",
  "spliceosome–chromatin myelodysplasia-related" = "spliceosome–chromatin myelodysplasia-related",
  "U2AF1/ASXL1 dysplastic" = "U2AF1/ASXL1 dysplastic", "NPM1-mutant AML" = "NPM1-mutant AML",
  "oligomutated MDS/AML" = "oligomutated MDS/AML", "rearrangement-defined AML" = "fusion-enriched AML",
  "low-blast myelodysplastic/CMML-like" = "TET2-dominant low-blast", "SF3B1-dominant low-blast MDS" = "SF3B1-dominant low-blast MDS")
isB <- m$cohort == "IWGPM"
m$cr_status <- ifelse(!isB, NA, ifelse(m$PFS_STATUS == 1, 1L, ifelse(m$LFS_STATUS == 1, 2L, 0L)))
m$cr_time   <- ifelse(!isB, NA, ifelse(m$PFS_STATUS == 1, m$PFS_YEARS, m$LFS_YEARS))
stopifnot(sum(m$cr_status == 1, na.rm = TRUE) == 360, sum(m$cr_status == 2, na.rm = TRUE) == 813)
m$ipssm_cat  <- ifelse(m$IPSSM_risk == "", NA, m$IPSSM_risk)
m$src_mdsmpn <- m$WHO_2016_raw %in% c("CMML", "aCML", "MDS/MPN-RS-T", "MDS/MPN-U")
# MDS with continuous IPSS-M score: approximation of class_analyses in_ipssm_2201 / in_ipssm_2902 (no AML diagnosis);
# WHO_2022_matrix is used because the v3 labeller (core_analyses tree) is not on Euler.
m$mds_ipssm <- !is.na(m$IPSSM_score) & !grepl("^AML", m$WHO_2022_matrix) & m$cohort != "Tazi"
m$tier <- factor(ifelse(m$BM_BLASTS >= 20, ">=20%", ifelse(m$BM_BLASTS >= 10, "10-19%", "<10%")), levels = c("10-19%", "<10%", ">=20%"))
m <- av_prep(m)
pub <- as.integer(fit9$clustermembership); names(pub) <- m$ID
X <- fit9$data; rownames(X) <- m$ID

popchk <- data.frame(population = c("IWG-PM MDS with continuous IPSS-M (published 2,201)", "Kewan MDS with continuous IPSS-M (published 701)",
                                    "IWG-PM very-low/low IPSS-M (published 993 after classes >=10; 42 AML, 264 deaths)"),
                     n_here = c(sum(m$mds_ipssm & isB), sum(m$mds_ipssm & m$cohort == "Kewan"), sum(isB & m$ipssm_cat %in% c("IPSSM_Very-Low", "IPSSM_Low"))))
wcsv(popchk, "D_population_check.csv"); print(popchk)

# ---------------- assignment (as post_refits_local.R) ----------------
assign_new <- function(Xtr, probs, centers, Xnew, n_bg = 2, bdepar = list(chi = 0.5, edgepf = 8)) {
  n <- ncol(Xtr) - n_bg; st <- if (!all(Xtr < 2)) "bdecat" else "bde"; cv <- apply(rbind(Xtr, Xnew), 2, function(x) length(unique(x)))
  tau <- (colSums(probs) + bdepar$chi); tau <- tau / sum(tau)
  sc <- sapply(seq_along(centers), function(k) { sp <- BiDAG::scoreparameters(st, as.data.frame(Xtr), weightvector = probs[, k], bdepar = bdepar, bgnodes = (n + 1):(n + n_bg)); sp$n <- n
    if (st == "bdecat") BiDAG::scoreagainstDAG(sp, centers[[k]], bdecatCvec = cv, datatoscore = as.data.frame(Xnew)) else BiDAG::scoreagainstDAG(sp, centers[[k]], datatoscore = as.data.frame(Xnew)) })
  pr <- clustNet:::relativeprobswithtau(clustNet:::allrelativeprobs(sc), tau); max.col(pr, ties.method = "first")
}
map_to_pub <- function(newlab, publab) { t <- table(factor(newlab, 1:9), factor(publab, 1:9)); a <- clue::solve_LSAP(t, maximum = TRUE); as.integer(a)[newlab] }

# LOCO_Tazi added 8 Nov 2026: refit with inv(16) and t(8;21) dropped (constant without Tazi; cluster_script_dropconst.R).
# assign_new uses colnames(r$data), so held-out Tazi patients are scored on the 48 modelled features.
CFG <- c("LOCO_Tazi", "LOCO_IWGPM", "LOCO_Kewan", "NOBLAST", "REPRO")
HELD <- c(LOCO_Tazi = "Tazi", LOCO_IWGPM = "IWGPM", LOCO_Kewan = "Kewan")
LAB <- list(published = pub); SUMM <- list(); JAC <- list(); HEAT <- list()
for (cfg in CFG) {
  f <- file.path(RET, sprintf("best_%s.rds", cfg)); r <- readRDS(f); stopifnot(r$pipeline$config == cfg)
  tr <- r$pipeline$train_ids; lab_tr <- as.integer(r$clustermembership); names(lab_tr) <- tr
  if (cfg %in% names(HELD)) {
    ho <- setdiff(m$ID, tr); stopifnot(all(m$cohort[match(ho, m$ID)] == HELD[[cfg]]))
    lab_ho <- assign_new(as.matrix(X[tr, colnames(r$data)]), r$probs, r$DAGs, as.matrix(X[ho, colnames(r$data)])); names(lab_ho) <- ho
    lab <- c(lab_tr, lab_ho)[m$ID]
  } else lab <- lab_tr[m$ID]
  stopifnot(!anyNA(lab)); held <- !(m$ID %in% tr)
  mp <- map_to_pub(lab, pub); names(mp) <- m$ID; LAB[[cfg]] <- mp
  sub <- if (any(held)) held else !held
  jj <- sapply(1:9, function(k) { a <- mp[sub] == k; b <- pub[sub] == k; if (!any(a | b)) NA else sum(a & b) / sum(a | b) })
  JAC[[cfg]] <- data.frame(config = cfg, class = 1:9, class_name = DISPLAY[NAME[as.character(1:9)]], n_published = sapply(1:9, function(k) sum(pub[sub] == k)),
                           n_refit = sapply(1:9, function(k) sum(mp[sub] == k)), jaccard = jj, row.names = NULL)
  SUMM[[cfg]] <- data.frame(config = cfg, seed = r$pipeline$seed, loglik = r$pipeline$loglik, n_train = length(tr), n_heldout = sum(held),
    evaluated_on = if (any(held)) paste("held-out", HELD[[cfg]]) else "all 7,180",
    ARI_eval = ARI(lab[sub], pub[sub]), AMI_eval = AMI(lab[sub], pub[sub]), agree_eval = mean(mp[sub] == pub[sub]),
    ARI_train = if (any(held)) ARI(lab[!held], pub[!held]) else NA, agree_train = if (any(held)) mean(mp[!held] == pub[!held]) else NA,
    jaccard_median = median(jj, na.rm = TRUE), jaccard_min = min(jj, na.rm = TRUE), jaccard_max = max(jj, na.rm = TRUE),
    jaccard_min_class = DISPLAY[NAME[as.character(which.min(jj))]], n_classes_eval = length(unique(mp[sub])), row.names = NULL)
  t <- table(refit = factor(mp[sub], 1:9), published = factor(pub[sub], 1:9))
  HEAT[[cfg]] <- data.frame(config = cfg, refit = rep(1:9, 9), published = rep(1:9, each = 9), n = as.vector(t),
                            pct_of_published = as.vector(sweep(t, 2, pmax(colSums(t), 1), "/")) * 100)
}
S <- do.call(rbind, SUMM); J <- do.call(rbind, JAC); H <- do.call(rbind, HEAT)
wcsv(S, "D_refits_summary.csv"); wcsv(J, "D_refits_jaccard.csv"); wcsv(H, "D_refits_heatmap_counts.csv")
lab_df <- data.frame(ID = m$ID, cohort = m$cohort, sapply(LAB, function(x) as.integer(x[m$ID])), check.names = FALSE); wcsv(lab_df, "D_refits_labels_matched.csv")
print(S, digits = 3)

# seed stability within each configuration (all 20 restarts; pairwise ARI on training patients)
M <- read.csv(file.path(RET, "all_seed_memberships.csv"), stringsAsFactors = FALSE)
st <- do.call(rbind, lapply(split(M, M$config), function(d) { w <- split(d$class, d$seed); s <- names(w); if (length(s) < 2) return(NULL)
  pr <- combn(s, 2); a <- apply(pr, 2, function(p) ARI(w[[p[1]]], w[[p[2]]]))
  data.frame(config = d$config[1], n_seeds = length(s), ARI_median = median(a), ARI_min = min(a), ARI_max = max(a)) }))
wcsv(st, "D_refits_seed_stability.csv"); print(st)

# ---------------- outcome analyses: refit labels vs published labels on the same patients ----------------
with_lab <- function(d, labname) { d$class <- factor(NAME[as.character(LAB[[labname]][d$ID])]); d }
fmt <- function(x, d = 3) formatC(x, digits = d, format = "g")

# (iii) held-out OS: class added to IPSS-M score + age (S21 MDS reference), MDS with continuous IPSS-M in the held-out cohort;
#       plus post_refits_local.R's class + age vs age over all held-out patients.
OS <- list()
for (cfg in names(HELD)) for (ln in c(cfg, "published")) {
  d <- with_lab(m[m$cohort == HELD[[cfg]], ], ln)
  a <- if (any(d$mds_ipssm)) run_av(d[d$mds_ipssm, ], "IPSSM_score", "AGE", B = B, cores = CORES) else   # Tazi (AML): no IPSS-M reference
    data.frame(n = 0L, events = NA, LRT_chisq = NA, LRT_df = NA, LRT_p = NA, c_ref = NA, c_ext = NA, delta_c = NA,
               delta_c_boot_lo = NA, delta_c_boot_hi = NA, delta_c_corrected = NA)
  f0 <- coxph(Surv(OS_YEARS, OS_STATUS) ~ AGE, d); f1 <- coxph(Surv(OS_YEARS, OS_STATUS) ~ class + AGE, d)
  OS[[length(OS) + 1]] <- data.frame(config = cfg, labels = ifelse(ln == "published", "published", "refit"), cohort = HELD[[cfg]],
    a[, c("n", "events", "LRT_chisq", "LRT_df", "LRT_p", "c_ref", "c_ext", "delta_c", "delta_c_boot_lo", "delta_c_boot_hi", "delta_c_corrected")],
    allheld_n = f1$n, allheld_classage_vs_age_chisq = 2 * (f1$loglik[2] - f0$loglik[2]), allheld_df = sum(!is.na(coef(f1))) - 1,
    allheld_c_class_alone = concordance(coxph(Surv(OS_YEARS, OS_STATUS) ~ class, d))$concordance)
}
OS <- do.call(rbind, OS); OS$allheld_p <- pchisq(OS$allheld_classage_vs_age_chisq, OS$allheld_df, lower.tail = FALSE)
wcsv(OS, "D_refits_heldout_OS.csv"); print(OS, digits = 3)

# (iv) IWG-PM transformation: D4 primary (continuous IPSS-M RCS + age RCS + sex; classes >= 10; FG and cause-specific class LRT)
#      and D3/D7 very-low/low class x cause (Lunn-McNeil, age x cause; classes >= 10). Run for every label set.
TR <- list(); LM <- list(); HRo <- list()
for (ln in c("published", CFG)) {
  b <- with_lab(m[isB, ], ln)
  d <- add_splines(keep_classes(b[b$mds_ipssm, ], 10)); d$SEXm <- as.integer(d$SEX == "M"); R <- c(IPSSM_S, AGE_S, "SEXm")
  f0 <- fg(d, R); f1 <- fg(d, c(R, "class")); l <- lrt_p(f1$loglik, f0$loglik, nlevels(d$class) - 1)
  q0 <- coxph(as.formula(paste("Surv(cr_time, cr_status == 1) ~", paste(R, collapse = "+"))), d); q1 <- update(q0, . ~ . + class)
  e0 <- coxph(as.formula(paste("Surv(cr_time, cr_status == 2) ~", paste(R, collapse = "+"))), d); e1 <- update(e0, . ~ . + class)
  lq <- lrt_p(q1$loglik[2], q0$loglik[2], nlevels(d$class) - 1); le <- lrt_p(e1$loglik[2], e0$loglik[2], nlevels(d$class) - 1)
  sh <- fg_hr(f1, ln); sf <- sh[sh$term == "SF3B1-dominant low-blast MDS", ]; ch <- cs_hr(q1, ln); cf <- ch[ch$term == "SF3B1-dominant low-blast MDS", ]
  TR[[ln]] <- data.frame(labels = ln, n = nrow(d), AML = sum(d$cr_status == 1), classes = nlevels(d$class), n_SF3B1dom = sum(d$class == "SF3B1-dominant low-blast MDS"),
    FG_class_chisq = l[["chisq"]], FG_df = l[["df"]], FG_p = l[["p"]], csAML_class_chisq = lq[["chisq"]], csAML_p = lq[["p"]], csDeath_class_chisq = le[["chisq"]], csDeath_p = le[["p"]],
    SF3B1dom_sHR = sf$HR, sHR_lo = sf$lo, sHR_hi = sf$hi, sHR_p = sf$p, SF3B1dom_csHR_AML = cf$HR, csHR_lo = cf$lo, csHR_hi = cf$hi)
  ip <- b[b$ipssm_cat %in% c("IPSSM_Very-Low", "IPSSM_Low") & !is.na(b$cr_time), ]
  dl <- keep_classes(ip, 10); lmr <- lunn_mcneil(dl, "AGE", ln)
  LM[[ln]] <- cbind(labels = ln, lmr$test[, c("n", "AML", "death_noAML", "k_classes", "interaction_chisq", "interaction_df", "interaction_p")])
  HRo[[ln]] <- cbind(labels = ln, lmr$hr)
}
TR <- do.call(rbind, TR); LM <- do.call(rbind, LM); HRo <- do.call(rbind, HRo)
wcsv(TR, "D_refits_IWGPM_transformation_continuousIPSSM.csv"); wcsv(LM, "D_refits_VLL_class_x_cause.csv"); wcsv(HRo, "D_refits_VLL_cause_specific_HR.csv")
print(TR, digits = 3); print(LM, digits = 3); print(HRo[HRo$class == "SF3B1-dominant low-blast MDS", ], digits = 3)

# NOBLAST: TP53-complex OS by blast tier (D8 pooled: tier + age + strata(cohort), MDS/MPN source excluded)
BT <- list()
for (ln in c("published", "NOBLAST", "REPRO")) {
  d <- with_lab(m, ln); d <- d[d$class == "TP53-complex" & !d$src_mdsmpn, ]
  f <- coxph(Surv(OS_YEARS, OS_STATUS) ~ tier + AGE + strata(cohort), d); s <- summary(f); i <- grep("^tier", rownames(s$conf.int))
  f0 <- coxph(Surv(OS_YEARS, OS_STATUS) ~ AGE + strata(cohort), d)
  BT[[ln]] <- data.frame(labels = ln, n = f$n, deaths = f$nevent, n_lt10 = sum(d$tier == "<10%"), n_10_19 = sum(d$tier == "10-19%"), n_ge20 = sum(d$tier == ">=20%"),
    contrast = sub("^tier", "", rownames(s$conf.int)[i]), HR = s$conf.int[i, 1], lo = s$conf.int[i, 3], hi = s$conf.int[i, 4], p = s$coefficients[i, 5],
    tier_LRT_p = pchisq(2 * (f$loglik[2] - f0$loglik[2]), length(i), lower.tail = FALSE), row.names = NULL)
}
BT <- do.call(rbind, BT); wcsv(BT, "D_refits_NOBLAST_TP53c_blast_tier.csv"); print(BT, digits = 3)
TPN <- as.integer(names(NAME)[NAME == "TP53-complex"])
tpc <- as.data.frame.matrix(table(NOBLAST = ifelse(LAB$NOBLAST == TPN, "TP53-complex", "other"), published = ifelse(pub == TPN, "TP53-complex", "other")))
wcsv(cbind(NOBLAST = rownames(tpc), tpc), "D_refits_NOBLAST_TP53c_crosstab.csv")

# ---------------- Figure S21 ----------------
ORD <- c("TP53-complex", "RUNX1/BCOR high-blast", "spliceosome–chromatin myelodysplasia-related", "U2AF1/ASXL1 dysplastic", "oligomutated MDS/AML",
         "low-blast myelodysplastic/CMML-like", "SF3B1-dominant low-blast MDS", "NPM1-mutant AML", "rearrangement-defined AML")
lv <- DISPLAY[ORD]
PAN <- c(LOCO_IWGPM = "A  Held-out IWG-PM (training Tazi + Kewan, n=4,899)", LOCO_Kewan = "B  Held-out Kewan (training Tazi + IWG-PM, n=5,823)",
         LOCO_Tazi = "C  Held-out Tazi (training IWG-PM + Kewan, n=3,638)", NOBLAST = "D  Blast-free refit, all 7,180 patients")
hh <- H[H$config %in% names(PAN), ]
hh$panel <- factor(PAN[hh$config], levels = PAN)
hh$refit <- factor(DISPLAY[NAME[as.character(hh$refit)]], levels = rev(lv)); hh$published <- factor(DISPLAY[NAME[as.character(hh$published)]], levels = lv)
ari_lab <- setNames(sprintf("ARI %.2f", S$ARI_eval), S$config)
hh$panel <- factor(paste0(PAN[hh$config], "; ", ari_lab[hh$config]), levels = paste0(PAN, "; ", ari_lab[names(PAN)]))
g <- ggplot(hh, aes(published, refit, fill = pct_of_published)) + geom_tile(colour = "grey85", linewidth = 0.2) +
  geom_text(aes(label = ifelse(n > 0, n, "")), size = 2.3) + facet_wrap(~ panel, ncol = 2) +
  scale_fill_gradient(low = "white", high = "#2c7fb8", limits = c(0, 100), name = "% of published class") +
  labs(x = "Published class", y = "Refit class (Hungarian-matched)") + theme_minimal(base_size = 8) +
  theme(axis.text.x = element_text(angle = 40, hjust = 1), panel.grid = element_blank(), strip.text = element_text(hjust = 0, face = "bold"), legend.position = "bottom")
ggsave(file.path(OUT, "FigS21_refit_heatmaps.png"), g, width = 12, height = 11, dpi = 300)
ggsave(file.path(OUT, "FigS21_refit_heatmaps.pdf"), g, width = 12, height = 11)
writeLines(capture.output(sessionInfo()), file.path(OUT, "D_sessionInfo.txt"))
cat("done\n")
