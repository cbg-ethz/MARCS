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
# D5_item03_sf3b1.R — does the lower-risk transformation signal go beyond SF3B1 status?
#   population: IWG-PM, continuous IPSS-M available (2,201 set), IPSS-M VL/L/ML; classes >= 10; ref oligomutated
#   reference = IPSS-M score + age + "SF3B1-simple" (SF3B1 mutated and none of SRSF2, RUNX1, BCOR, EZH2, STAG2, ASXL1, -7/del(7q), CK)
#   extended = reference + class; cause-specific Cox and Fine-Gray for AML; class LRT, csHR/sHR.
#   also: reference without SF3B1-simple (IPSS-M + age), and RCS(4) IPSS-M/age version (sensitivity)
#   descriptive: SF3B1-wild-type members of the SF3B1-dominant class: features and 5-y CIF of AML vs SF3B1-mutated members
source(file.path(MARCS_ROOT, "pipeline/class_analyses/C0v3_setup_labels.R")); source(file.path(MARCS_ROOT, "pipeline/class_analyses/D_helpers.R"))
S <- "D5_item03_sf3b1.R"; m <- master
m$sf3b1_simple <- as.integer(m$SF3B1 == 1 & rowSums(m[, c("SRSF2", "RUNX1", "BCOR", "EZH2", "STAG2", "ASXL1", "X.7", "complex")]) == 0)
low <- m[m$in_ipssm_2201 & m$ipssm_cat %in% c("IPSSM_Very-Low", "IPSSM_Low", "IPSSM_Moderate-Low"), ]
d <- add_splines(keep_classes(low, 10))
cnt <- d %>% group_by(class) %>% summarise(n = n(), AML = sum(cr_status == 1), death_noAML = sum(cr_status == 2), sf3b1_simple = sum(sf3b1_simple), SF3B1_mut = sum(SF3B1), .groups = "drop")
write_tbl(cnt, "D5_item03_lowerrisk_counts.csv")
specs <- list("IPSS-M + age + SF3B1-simple (board spec)" = c("IPSSM_score", "AGE", "sf3b1_simple"),
              "IPSS-M + age (no SF3B1 term)" = c("IPSSM_score", "AGE"),
              "IPSS-M RCS + age RCS + SF3B1-simple (sensitivity)" = c(IPSSM_S, AGE_S, "sf3b1_simple"))
TT <- list(); HH <- list()
for (nm in names(specs)) { R <- specs[[nm]]; E <- c(R, "class")
  g0 <- coxph(as.formula(paste("Surv(cr_time, cr_status == 1) ~", paste(R, collapse = " + "))), d); g1 <- coxph(as.formula(paste("Surv(cr_time, cr_status == 1) ~", paste(E, collapse = " + "))), d)
  l <- lrt_p(g1$loglik[2], g0$loglik[2], nlevels(d$class) - 1)
  f0 <- fg(d, R); f1 <- fg(d, E); lf <- lrt_p(f1$loglik, f0$loglik, nlevels(d$class) - 1)
  s0 <- summary(g0)$conf.int
  TT[[nm]] <- data.frame(reference = nm, n = nrow(d), AML = sum(d$cr_status == 1), k = nlevels(d$class),
     cs_class_LRT_chisq = l[["chisq"]], cs_df = l[["df"]], cs_class_LRT_p = l[["p"]], fg_class_LRT_chisq = lf[["chisq"]], fg_class_LRT_p = lf[["p"]], fg_class_Wald_p = fg_wald(f1)[["p"]],
     csHR_sf3b1_simple_in_reference = if ("sf3b1_simple" %in% rownames(s0)) s0["sf3b1_simple", 1] else NA,
     csHR_sf3b1_simple_lo = if ("sf3b1_simple" %in% rownames(s0)) s0["sf3b1_simple", 3] else NA, csHR_sf3b1_simple_hi = if ("sf3b1_simple" %in% rownames(s0)) s0["sf3b1_simple", 4] else NA)
  HH[[nm]] <- bind_rows(cbind(reference = nm, model = "cause-specific csHR", cs_hr(g1)), cbind(reference = nm, model = "Fine-Gray sHR", fg_hr(f1))) }
TT <- bind_rows(TT); HH <- bind_rows(HH); write_tbl(TT, "D5_item03_class_beyond_SF3B1simple_tests.csv"); write_tbl(HH, "D5_item03_class_beyond_SF3B1simple_HR.csv")
for (i in seq_len(nrow(TT))) freeze(sprintf("D5_item03_%d", i), TT$cs_class_LRT_p[i], n = TT$n[i], events = TT$AML[i], subset = paste("IWG-PM VL/L/ML;", TT$reference[i]), script = S,
  note = sprintf("cause-specific class LRT %.2f (%d df) P=%s; Fine-Gray LRT %.2f P=%s", TT$cs_class_LRT_chisq[i], TT$cs_df[i], fmt_p(TT$cs_class_LRT_p[i]), TT$fg_class_LRT_chisq[i], fmt_p(TT$fg_class_LRT_p[i])))
# descriptive: SF3B1-dominant class, SF3B1 wt vs mut
sc <- m[m$class == "SF3B1-dominant low-blast MDS", ]; sc$grp <- ifelse(sc$SF3B1 == 1, "SF3B1-mutated", "SF3B1-wild-type")
F <- c(GENES32, CYTO12)
feat <- bind_rows(lapply(split(sc, sc$grp), function(z) data.frame(group = z$grp[1], n = nrow(z), feature = unname(c(setNames(GENES32, GENES32), feature_names[CYTO12])[F]),
  pct = sapply(F, function(v) 100 * mean(z[[v]] > 0)))))
feat <- tidyr::pivot_wider(feat, names_from = group, values_from = c(n, pct)); feat <- feat[order(-feat$`pct_SF3B1-wild-type`), ]
other <- sc %>% group_by(grp) %>% summarise(n = n(), IWGPM = sum(cohort == "Bernard"), Kewan = sum(cohort == "Kewan"), Tazi = sum(cohort == "Tazi"), zero_drivers = sum(n_drivers == 0), zero_drivers_zero_cyto = sum(n_drivers == 0 & n_cyto == 0),
  median_drivers = median(n_drivers), BM_lt5 = sum(BM_BLASTS < 5), RS15_IWGPM = sum(rs_pct >= 15, na.rm = TRUE), median_age = median(AGE), median_HB = median(HB), median_PLT = median(PLT), .groups = "drop")
write_tbl(feat, "D5_item03_SF3B1dominant_wt_vs_mut_features.csv"); write_tbl(other, "D5_item03_SF3B1dominant_wt_vs_mut_summary.csv")
cif <- bind_rows(lapply(list("IWG-PM, all" = sc[sc$cohort == "Bernard", ], "IWG-PM, IPSS-M VL/L/ML" = sc[sc$in_ipssm_2201 & sc$ipssm_cat %in% c("IPSSM_Very-Low", "IPSSM_Low", "IPSSM_Moderate-Low"), ]), function(z)
  bind_rows(lapply(split(z, z$grp), function(y) { a <- aj_at(y$cr_time, y$cr_status, 5); data.frame(group = y$grp[1], n = nrow(y), AML = sum(y$cr_status == 1), cif5_AML = a[["est"]], lo = a[["lo"]], hi = a[["hi"]]) }))), .id = "set")
gt <- bind_rows(lapply(list("IWG-PM, all" = sc[sc$cohort == "Bernard", ], "IWG-PM, IPSS-M VL/L/ML" = sc[sc$in_ipssm_2201 & sc$ipssm_cat %in% c("IPSSM_Very-Low", "IPSSM_Low", "IPSSM_Moderate-Low"), ]), function(z) {
  g <- gray1(z$cr_time, z$cr_status, z$grp); data.frame(gray_stat = g[["stat"]], gray_p = g[["p"]]) }), .id = "set")
cif <- left_join(cif, gt, by = "set"); write_tbl(cif, "D5_item03_SF3B1dominant_wt_vs_mut_CIF5.csv")
print(cnt); print(TT, digits = 3); print(HH[HH$model == "cause-specific csHR", ], digits = 3); print(head(feat, 12)); print(other); print(cif)
