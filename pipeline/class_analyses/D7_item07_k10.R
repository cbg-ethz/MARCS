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
# D7_item07_k10.R — robustness to k using the EXISTING k = 10 partition (data/source/marcs_k10.rds; no new clustering)
#   k10 clusters named by their max-Jaccard k9 counterpart (core_analyses B4_k10_to_k9_mapping.csv); reference = k10-4 (oligomutated-like)
#   (a) Table 2: IWG-PM CIF 5 y, Gray, Fine-Gray sHR + cause-specific HR both causes (class + age, clusters >= 40); all-cohort OS medians, RMST
#   (b) item 1 Lunn-McNeil interaction in pooled IPSS-M strata and whole cohort (age; + IPSS-M RCS)
#   (c) S8: within IPSS-M strata LFS log-rank / age-adjusted LFS / Gray / cause-specific AML LRT
#   (d) S11: added value over ELN2022 (3,217; + Tazi-only 3,190) and continuous IPSS-M (2,201), 500 resamples — k10 vs k9 side by side
source(file.path(MARCS_ROOT, "pipeline/class_analyses/C0v3_setup_labels.R")); source(file.path(MARCS_ROOT, "pipeline/class_analyses/D_helpers.R")); source(file.path(MARCS_ROOT, "pipeline/class_analyses/D_addedvalue.R"))
S <- "D7_item07_k10.R"
k10 <- readRDS(file.path(MARCS_ROOT, "data/source/marcs_k10.rds")); stopifnot(identical(names(k10$clustermembership), master$ID))
mp <- read.csv(file.path(MARCS_ROOT, "pipeline/core_analyses/tables/B4_k10_to_k9_mapping.csv"), stringsAsFactors = FALSE)
nm10 <- c("1" = "k10-1 spliceosome-like", "2" = "k10-2 U2AF1/ASXL1-like", "3" = "k10-3 TP53-complex-like", "4" = "k10-4 oligomutated-like", "5" = "k10-5 SRSF2 (RUNX1/BCOR + CMML-like)",
          "6" = "k10-6 NPM1-like", "7" = "k10-7 rearrangement-like", "8" = "k10-8 IDH2", "9" = "k10-9 -7/RAS", "10" = "k10-10 SF3B1-like")
master$class9 <- master$class
master$class10 <- factor(nm10[as.character(k10$clustermembership)], levels = nm10)
write_tbl(data.frame(k10 = 1:10, name = nm10, n = as.integer(table(master$class10)), mapped_k9 = mp$mapped_k9_class, jaccard = mp$jaccard), "D7_item07_k10_names.csv")
REF10 <- "k10-4 oligomutated-like"
use <- function(m, k) { m$class <- if (k == 10) m$class10 else m$class9; m }
ref_of <- function(k) if (k == 10) REF10 else REF_CLASS
b0 <- master[isB, ]
T2 <- list(); HR <- list(); LM <- list(); S8 <- list(); RM <- list()
for (k in c(9, 10)) {
  b <- use(b0, k); bk <- keep_classes(b, 40, ref_of(k))
  cif <- bind_rows(lapply(levels(bk$class), function(cl) { z <- bk[bk$class == cl, ]; a <- aj_at(z$cr_time, z$cr_status, 5); km <- survfit(Surv(LFS_YEARS, LFS_STATUS) ~ 1, z)
    data.frame(k = k, class = cl, n = nrow(z), AML = sum(z$cr_status == 1), death_noAML = sum(z$cr_status == 2), cif5_AML = a[["est"]], lo = a[["lo"]], hi = a[["hi"]], LFS_median = unname(summary(km)$table["median"])) }))
  g <- gray1(bk$cr_time, bk$cr_status, bk$class); f0 <- fg(bk, "AGE"); f1 <- fg(bk, c("class", "AGE")); l <- lrt_p(f1$loglik, f0$loglik, nlevels(bk$class) - 1)
  lfs0 <- coxph(Surv(LFS_YEARS, LFS_STATUS) ~ AGE, bk); lfs1 <- coxph(Surv(LFS_YEARS, LFS_STATUS) ~ class + AGE, bk); ll <- lrt_p(lfs1$loglik[2], lfs0$loglik[2], nlevels(bk$class) - 1)
  cs1 <- coxph(Surv(cr_time, cr_status == 1) ~ class + AGE, bk); cs2 <- coxph(Surv(cr_time, cr_status == 2) ~ class + AGE, bk)
  T2[[length(T2) + 1]] <- data.frame(k = k, n = nrow(bk), classes = nlevels(bk$class), AML = sum(bk$cr_status == 1), gray_stat = g[["stat"]], gray_p = g[["p"]], FG_LRT = l[["chisq"]], FG_df = l[["df"]], FG_p = l[["p"]],
                                     LFS_ageadj_LRT = ll[["chisq"]], LFS_ageadj_p = ll[["p"]])
  HR[[length(HR) + 1]] <- bind_rows(cbind(k = k, model = "Fine-Gray sHR AML", fg_hr(f1)), cbind(k = k, model = "csHR AML", cs_hr(cs1)), cbind(k = k, model = "csHR death w/o AML", cs_hr(cs2)))
  RM[[length(RM) + 1]] <- cif
  # (b) Lunn-McNeil
  ip <- b[!is.na(b$ipssm_bernard_matrix), ]
  for (st in list(c("Very-High + High", "IPSSM_Very-High", "IPSSM_High"), c("Low + Very-Low", "IPSSM_Low", "IPSSM_Very-Low"))) {
    d <- keep_classes(ip[ip$ipssm_bernard_matrix %in% st[2:3], ], 10, ref_of(k)); r <- lunn_mcneil(d, "AGE", paste0("k=", k, " IPSS-M ", st[1])); LM[[length(LM) + 1]] <- cbind(k = k, r$test)
    # (c) S8-type tests
    lr <- survdiff(Surv(LFS_YEARS, LFS_STATUS) ~ class, d); a0 <- coxph(Surv(LFS_YEARS, LFS_STATUS) ~ AGE, d); a1 <- coxph(Surv(LFS_YEARS, LFS_STATUS) ~ class + AGE, d)
    c0 <- coxph(Surv(cr_time, cr_status == 1) ~ AGE, d); c1 <- coxph(Surv(cr_time, cr_status == 1) ~ class + AGE, d); gg <- gray1(d$cr_time, d$cr_status, d$class)
    e0 <- coxph(Surv(cr_time, cr_status == 2) ~ AGE, d); e1 <- coxph(Surv(cr_time, cr_status == 2) ~ class + AGE, d); kk <- nlevels(d$class) - 1
    S8[[length(S8) + 1]] <- data.frame(k = k, stratum = st[1], n = nrow(d), classes = nlevels(d$class), LFS_events = sum(d$LFS_STATUS), AML = sum(d$cr_status == 1),
      LFS_logrank_p = pchisq(lr$chisq, kk, lower.tail = FALSE), LFS_ageadj_p = lrt_p(a1$loglik[2], a0$loglik[2], kk)[["p"]], CIF_gray_p = gg[["p"]],
      csAML_ageadj_p = lrt_p(c1$loglik[2], c0$loglik[2], kk)[["p"]], csDeath_ageadj_p = lrt_p(e1$loglik[2], e0$loglik[2], kk)[["p"]]) }
  w <- keep_classes(b, 40, ref_of(k)); LM[[length(LM) + 1]] <- cbind(k = k, lunn_mcneil(w, "AGE", paste0("k=", k, " whole IWG-PM, age x cause"))$test)
  ws <- add_splines(w[!is.na(w$IPSSM_score), ]); ws$class <- droplevels(ws$class); LM[[length(LM) + 1]] <- cbind(k = k, lunn_mcneil(ws, c("AGE", IPSSM_S), paste0("k=", k, " whole IWG-PM with IPSS-M, age + IPSS-M RCS x cause"))$test)
  # item 2 headline at k (2,201, classes >= 10): FG and CS class LRT over IPSS-M RCS + age RCS + sex
  d2 <- add_splines(keep_classes(use(master[master$in_ipssm_2201, ], k), 10, ref_of(k))); d2$SEXm <- as.integer(d2$SEX == "M"); R <- c(IPSSM_S, AGE_S, "SEXm")
  h0 <- fg(d2, R); h1 <- fg(d2, c(R, "class")); q0 <- coxph(as.formula(paste("Surv(cr_time, cr_status == 1) ~", paste(R, collapse = "+"))), d2); q1 <- update(q0, . ~ . + class)
  S8[[length(S8) + 1]] <- data.frame(k = k, stratum = "item 2: 2,201 continuous IPSS-M (FG / csAML class LRT in the two P columns)", n = nrow(d2), classes = nlevels(d2$class), LFS_events = NA, AML = sum(d2$cr_status == 1),
      LFS_logrank_p = NA, LFS_ageadj_p = NA, CIF_gray_p = lrt_p(h1$loglik, h0$loglik, nlevels(d2$class) - 1)[["p"]], csAML_ageadj_p = lrt_p(q1$loglik[2], q0$loglik[2], nlevels(d2$class) - 1)[["p"]], csDeath_ageadj_p = NA)
}
write_tbl(bind_rows(T2), "D7_item07_Table2_tests_k9_k10.csv"); write_tbl(bind_rows(HR), "D7_item07_Table2_HR_k9_k10.csv"); write_tbl(bind_rows(RM), "D7_item07_Table2_CIF5_k9_k10.csv")
write_tbl(bind_rows(LM), "D7_item07_LunnMcNeil_k9_k10.csv"); write_tbl(bind_rows(S8), "D7_item07_S8_within_IPSSM_k9_k10.csv")
# all-cohort OS at k10 (Table 2A): median, RMST 2/5 y
os <- bind_rows(lapply(c(9, 10), function(k) { mm <- use(master, k); km <- km_summary(mm, "class", times = c(2, 5), tau = 5); cbind(k = k, km) }))
write_tbl(os, "D7_item07_OS_by_class_k9_k10.csv")
# (d) S11 rows
mA <- av_prep(master)
S11 <- list()
for (k in c(9, 10)) { mm <- use(mA, k)
  sets <- list(AML_3217 = list(d = mm[!is.na(mm$eln2022_s6), ], score = "eln2022_s6"), AML_Tazi = list(d = mm[!is.na(mm$eln2022_s6) & mm$cohort == "Tazi", ], score = "eln2022_s6"),
               MDS_2201 = list(d = mm[mm$in_ipssm_2201, ], score = "IPSSM_score"))
  for (sn in names(sets)) for (rf in list(c("score + age", "AGE"), c("score + age + counts", CLIN))) {
    r <- run_av(sets[[sn]]$d, sets[[sn]]$score, rf[-1], B = 500, need = c(CLIN, "SEXm"))
    S11[[length(S11) + 1]] <- cbind(k = k, subset = sn, reference = sub("score", sets[[sn]]$score, rf[1]), r); message(k, " ", sn, " ", rf[1], " dc_corr=", round(r$delta_c_corrected, 4)) } }
S11 <- bind_rows(S11); write_tbl(S11, "D7_item07_S11_k9_k10.csv")
for (i in seq_len(nrow(S11))) freeze(sprintf("D7_S11_k%d_%s_%s", S11$k[i], S11$subset[i], gsub("[^A-Za-z]", "", S11$reference[i])), S11$delta_c_corrected[i], n = S11$n[i], events = S11$events[i], subset = paste(S11$subset[i], S11$reference[i]), script = S,
  note = sprintf("LRT %.1f (%d df) P=%s; dAIC %.1f; c %.4f->%.4f; corrected dc %.4f", S11$LRT_chisq[i], S11$LRT_df[i], fmt_p(S11$LRT_p[i]), S11$dAIC[i], S11$c_ref[i], S11$c_ext[i], S11$delta_c_corrected[i]))
print(bind_rows(T2)); print(bind_rows(LM)[, c("k", "label", "n", "interaction_chisq", "interaction_df", "interaction_p")]); print(bind_rows(S8)); print(S11[, c("k", "subset", "reference", "n", "LRT_chisq", "LRT_df", "LRT_p", "c_ref", "c_ext", "delta_c", "delta_c_corrected")], digits = 4)
