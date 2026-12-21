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
# D13_item22_del5q.R — re-include the 216 MDS with isolated del(5q) (source WHO 2016 "MDS-del5q")
#   source: raw_values.csv (7,480 rows = 7,180 + 84 APL + 216 MDS-del5q); 114 IWG-PM (in IPSSM_df_clinical.tsv), 102 Kewan (CCF IDs)
#   (1) binary model inputs built with the published coding (item 26: HB > 9.44, PLT > 84, WBC > 5.9, blasts <=9 / 9-19 / >19, age > 72 IWG-PM MDS / > 60 Kewan)
#   (2) assignment under the PUBLISHED model (no refit); class distribution (TP53-mutated del(5q) in particular)
#   (3) v3 WHO 2022 / ICC 2022 labels (same rule functions); S6-style crosstab with the 216 added
#   (4) lower-risk (IPSS-M VL/L/ML) competing-risk analysis (item 2 model) with and without the IWG-PM del(5q) patients
source(file.path(MARCS_ROOT, "pipeline/class_analyses/C0v3_setup_labels.R")); source(file.path(MARCS_ROOT, "pipeline/class_analyses/D_helpers.R"))
suppressPackageStartupMessages({ library(clustNet); library(BiDAG) })
S <- "D13_item22_del5q.R"
rv <- read.csv(PATHS$raw_values, check.names = FALSE, stringsAsFactors = FALSE)
stopifnot(nrow(rv) == 7480, all(master$ID %in% rv$ID)); ex <- rv[!rv$ID %in% master$ID, ]
ver <- data.frame(check = c("raw_values rows", "not in the 7,180", "of which source WHO 2016 AML t(15;17)", "of which MDS-del5q", "MDS-del5q in IPSSM_df_clinical (IWG-PM)", "MDS-del5q with CCF ID (Kewan)"),
                  n = c(nrow(rv), nrow(ex), sum(ex$WHO_2016 == "AML t(15;17)"), sum(ex$WHO_2016 == "MDS-del5q"), sum(ex$WHO_2016 == "MDS-del5q" & ex$ID %in% clin_src$ID), sum(ex$WHO_2016 == "MDS-del5q" & grepl("^CCF", ex$ID))))
write_tbl(ver, "D13_item22_raw_values_extra_rows.csv")
d5 <- ex[ex$WHO_2016 == "MDS-del5q", ]
d5$cohort <- factor(ifelse(d5$ID %in% clin_src$ID, "Bernard", ifelse(grepl("^CCF", d5$ID), "Kewan", NA)), levels = levels(master$cohort)); stopifnot(!any(is.na(d5$cohort)))
cy <- c("+8" = "X.8", complex = "complex", "-17" = "X.17", "-5" = "X.5", "-7" = "X.7", "inv(16)" = "inv.16.", "inv(3)" = "inv.3.", "t(6;9)" = "t.6.9.", "t(8;21)" = "t.8.21.", "t(9;11)" = "t.9.11.", "t(9;22)" = "t.9.22.", "t(v;11)" = "t.v.11.")
for (k in names(cy)) d5[[cy[[k]]]] <- as.integer(d5[[k]])
for (g in GENES32) d5[[g]] <- as.integer(d5[[g]])
for (v in c("AGE", "BM_BLASTS", "HB", "PLT", "WBC")) d5[[v]] <- as.numeric(d5[[v]])
Xn <- data.frame(d5[, c(GENES32[GENES32 != "CEBPA"][1:0], colnames(fit9$data)[1:44])])
Xn <- Xn[, colnames(fit9$data)[1:44]]
Xn$BM_BLASTS <- as.integer(ifelse(d5$BM_BLASTS > 19, 2, ifelse(d5$BM_BLASTS > 9, 1, 0)))
Xn$HB <- as.integer(d5$HB > 9.445); Xn$PLT <- as.integer(d5$PLT > 84.5); Xn$WBC <- as.integer(d5$WBC > 5.91)
Xn$AGE <- as.integer(ifelse(d5$cohort == "Bernard", d5$AGE > 72.5, d5$AGE > 60.5)); Xn$SEX <- as.integer(d5$SEX == "M")
for (v in names(Xn)) Xn[[v]] <- as.integer(Xn[[v]]); rownames(Xn) <- d5$ID
stopifnot(identical(colnames(Xn), colnames(fit9$data)), !anyNA(Xn))
pp <- assign_published(as.matrix(Xn), return_probs = TRUE); a <- max.col(pp, ties.method = "first")
d5$class <- factor(CLUSTER_MAP9[a], levels = CLASS_LEVELS); d5$top1 <- apply(pp, 1, max)
# (2) class distribution
cls <- d5 %>% group_by(class) %>% summarise(n = n(), IWGPM = sum(cohort == "Bernard"), Kewan = sum(cohort == "Kewan"), TP53_mut = sum(TP53), complex = sum(complex), del5_feature = sum(X.5), median_top1 = median(top1), .groups = "drop")
write_tbl(cls, "D13_item22_del5q_class_distribution.csv")
tpd <- d5 %>% filter(TP53 == 1) %>% count(class, cohort, complex)
write_tbl(tpd, "D13_item22_del5q_TP53mut_by_class.csv")
# (3) WHO/ICC v3 labels
d5$pb_blast <- ifelse(d5$cohort == "Bernard", clin_src$PB_BLAST[match(d5$ID, clin_src$ID)], NA_real_)
d5$rs_pct <- ifelse(d5$cohort == "Bernard", clin_src$RINGED_SIDEROBLASTS[match(d5$ID, clin_src$ID)], NA_real_)
d5$tp53_multi_src <- ifelse(d5$cohort == "Bernard", mut_src$TP53multi[match(d5$ID, mut_src$ID)], NA_integer_)
d5$CEBPA_level <- d5$CEBPA; d5$history_mds <- NA; d5$WHO_2016_raw <- "MDS-del5q"; d5$src_aml <- FALSE; d5$src_mdsmpn <- FALSE
W5 <- who2022_classify(d5); I5 <- icc2022_classify(d5)
d5$WHO22s <- shortw(W5$label); d5$ICC22s <- shorti(I5$label)
write_tbl(d5 %>% count(class, WHO = WHO22s, ICC = ICC22s), "D13_item22_del5q_labels_by_class.csv")
S6 <- bind_rows(master %>% transmute(set = "7,180", class = class_short, WHO = as.character(WHO22s)), d5 %>% transmute(set = "216 del(5q)", class = factor(CLASS_SHORT[as.character(class)], levels = CLASS_SHORT), WHO = WHO22s))
s6 <- as.data.frame.matrix(table(S6$WHO, S6$class)); s6$Total <- rowSums(s6); s6 <- cbind(WHO2022_v3 = rownames(s6), s6); write_tbl(s6, "D13_item22_S6_WHO_x_class_with_216.csv")
s6i <- S6 %>% filter(set == "216 del(5q)") %>% count(WHO, class) %>% tidyr::pivot_wider(names_from = class, values_from = n, values_fill = 0); write_tbl(s6i, "D13_item22_S6_WHO_x_class_216_only.csv")
# (4) lower-risk competing-risk analysis with / without IWG-PM del(5q)
cb <- clin_src[match(d5$ID, clin_src$ID), ]
d5$IPSSM_score <- suppressWarnings(as.numeric(cb$IPSSM_SCORE)); d5$ipssm_cat <- factor(ifelse(cb$IPSSM == "" | is.na(cb$IPSSM), NA, paste0("IPSSM_", gsub(" ", "-", cb$IPSSM))), levels = IPSSM_LEVELS)
d5$PFS_STATUS <- cb$PFS_STATUS; d5$PFS_YEARS <- cb$PFS_YEARS; d5$LFS_STATUS <- cb$LFS_STATUS; d5$LFS_YEARS <- cb$LFS_YEARS
d5$cr_status <- ifelse(d5$cohort != "Bernard", NA, ifelse(d5$PFS_STATUS == 1, 1L, ifelse(d5$LFS_STATUS == 1, 2L, 0L))); d5$cr_time <- ifelse(d5$PFS_STATUS %in% 1, d5$PFS_YEARS, d5$LFS_YEARS)
d5$SEX <- factor(d5$SEX, levels = c("F", "M"))
lowc <- c("IPSSM_Very-Low", "IPSSM_Low", "IPSSM_Moderate-Low")
base <- master[master$in_ipssm_2201 & master$ipssm_cat %in% lowc, c("ID", "class", "IPSSM_score", "AGE", "SEX", "cr_time", "cr_status", "ipssm_cat")]
add5 <- d5[d5$cohort == "Bernard" & !is.na(d5$IPSSM_score) & d5$ipssm_cat %in% lowc & !is.na(d5$cr_time), c("ID", "class", "IPSSM_score", "AGE", "SEX", "cr_time", "cr_status", "ipssm_cat")]
lr <- function(dd, lab) { dd <- add_splines(keep_classes(dd, 10)); dd$SEXm <- as.integer(dd$SEX == "M"); R <- c(IPSSM_S, AGE_S, "SEXm")
  f0 <- fg(dd, R); f1 <- fg(dd, c(R, "class")); l <- lrt_p(f1$loglik, f0$loglik, nlevels(dd$class) - 1)
  c0 <- coxph(as.formula(paste("Surv(cr_time, cr_status == 1) ~", paste(R, collapse = "+"))), dd); c1 <- update(c0, . ~ . + class); lc <- lrt_p(c1$loglik[2], c0$loglik[2], nlevels(dd$class) - 1)
  g <- gray1(dd$cr_time, dd$cr_status, dd$class)
  list(t = data.frame(set = lab, n = nrow(dd), AML = sum(dd$cr_status == 1), classes = nlevels(dd$class), gray_p = g[["p"]], FG_LRT = l[["chisq"]], FG_p = l[["p"]], CS_LRT = lc[["chisq"]], CS_p = lc[["p"]]),
       h = bind_rows(cbind(set = lab, model = "csHR", cs_hr(c1)), cbind(set = lab, model = "sHR", fg_hr(f1)))) }
A <- lr(base, "IWG-PM VL/L/ML without del(5q) (2,201 set)"); Bq <- lr(rbind(base, add5), sprintf("IWG-PM VL/L/ML + %d isolated del(5q)", nrow(add5)))
write_tbl(bind_rows(A$t, Bq$t), "D13_item22_lowerrisk_with_without_del5q.csv"); write_tbl(bind_rows(A$h, Bq$h), "D13_item22_lowerrisk_HR_with_without_del5q.csv")
write_tbl(add5 %>% count(class, AML = cr_status == 1), "D13_item22_del5q_lowerrisk_class_AML.csv")
freeze("D13_item22_del5q_TP53mut", sum(d5$TP53), n = nrow(d5), subset = "216 isolated del(5q)", script = S, note = paste("classes of TP53-mutated:", paste(names(table(droplevels(d5$class[d5$TP53 == 1]))), table(droplevels(d5$class[d5$TP53 == 1])), collapse = ", ")))
print(ver); print(cls); print(tpd); print(d5 %>% count(WHO = WHO22s)); print(d5 %>% count(ICC = ICC22s)); print(bind_rows(A$t, Bq$t)); print(add5 %>% count(class, AML = cr_status == 1))
