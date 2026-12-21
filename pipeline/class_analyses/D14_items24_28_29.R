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
# D14_items24_28_29.R
#  item 24 (R): cytogenetic completeness per cohort (what the releases contain); IWG-PM normal-karyotype flag from the karyotype
#               string (IPSSM_df_clinical CYTOGENETICS) and IPSS-R cytogenetic category; oligomutated class split by it (5-y CIF of AML)
#  item 28 (R): RMST at 2 and 5 y by class (OS all cohorts; LFS IWG-PM), differences vs TP53-complex (95% CI)
#  item 29 (R): within-stratum Gray tests restricted to classes with >= 5 events of the cause, and permutation tests (10,000)
source(file.path(MARCS_ROOT, "pipeline/class_analyses/C0v3_setup_labels.R")); source(file.path(MARCS_ROOT, "pipeline/class_analyses/D_helpers.R"))
S <- "D14_items24_28_29.R"; m <- master; b <- m[isB, ]
# ---------------- item 24 ----------------
kar <- tolower(gsub("\\s", "", b$iwg_karyotype))
b$kar_status <- ifelse(is.na(kar) | kar == "", "no karyotype string", ifelse(grepl("^46,x[xy](\\[[0-9]+\\])?$", kar), "normal karyotype (46,XX/XY only)", "abnormal / other string"))
cc <- data.frame(cohort = c("Tazi", "IWG-PM", "Kewan"), n = as.integer(table(m$cohort)),
  karyotype_string_in_release = c(0, sum(b$kar_status != "no karyotype string"), 0),
  source_checked = c("Tazi_NCRIUK_AML.csv (10 columns), binarized/matrix/raw_values (12 harmonized lesions only), master table", "IPSSM_df_clinical.tsv CYTOGENETICS, CYTO_IPSSR", "matrix/raw_values (12 harmonized lesions only; translocations all 0)"),
  normal_karyotype_flag = c(NA, sum(b$kar_status == "normal karyotype (46,XX/XY only)"), NA))
cc$pct_with_string <- round(100 * cc$karyotype_string_in_release / cc$n, 1); write_tbl(cc, "D14_item24_karyotype_availability.csv")
write_tbl(b %>% count(kar_status, IPSSR_cyto = iwg_cyto_ipssr), "D14_item24_IWGPM_karyotype_status_x_IPSSR_cyto.csv")
# abnormal strings with none of the 12 harmonized lesions = lesions outside the panel
b$any12 <- rowSums(b[, CYTO12]) > 0
write_tbl(b %>% count(kar_status, any_of_12_harmonized_lesions = any12), "D14_item24_IWGPM_string_vs_harmonized.csv")
ol <- b[b$class == "oligomutated MDS/AML", ]
ol$grp <- ifelse(ol$kar_status == "normal karyotype (46,XX/XY only)", "normal karyotype", ifelse(ol$kar_status == "abnormal / other string", ifelse(ol$any12, "abnormal, harmonized lesion", "abnormal, lesion outside the 12"), "no string"))
oc <- bind_rows(lapply(split(ol, ol$grp), function(z) { a <- aj_at(z$cr_time, z$cr_status, 5); data.frame(group = z$grp[1], n = nrow(z), AML = sum(z$cr_status == 1), cif5_AML = a[["est"]], lo = a[["lo"]], hi = a[["hi"]]) }))
g <- gray1(ol$cr_time, ol$cr_status, ol$grp); oc$gray_p <- g[["p"]]; write_tbl(oc, "D14_item24_oligomutated_by_karyotype_CIF5.csv")
oc2 <- bind_rows(lapply(split(ol, ol$iwg_cyto_ipssr), function(z) { a <- aj_at(z$cr_time, z$cr_status, 5); data.frame(IPSSR_cyto = z$iwg_cyto_ipssr[1], n = nrow(z), AML = sum(z$cr_status == 1), cif5_AML = a[["est"]], lo = a[["lo"]], hi = a[["hi"]]) }))
write_tbl(oc2, "D14_item24_oligomutated_by_IPSSR_cyto_CIF5.csv")
bnd <- data.frame(entity = c("WHO AML-DD", "ICC AML-NOS", "ICC MDS/AML-NOS", "WHO AML-MR via MR cytogenetics", "ICC AML-MR-Cyto", "ICC MDS/AML-MR-Cyto"),
  n_v3 = c(sum(m$WHO22s == "AML-DD"), sum(m$ICC22s == "AML-NOS"), sum(m$ICC22s == "MDS/AML-NOS"), sum(grepl("W3a", m$WHO22_rule)), sum(m$ICC22s == "AML-MR-Cyto"), sum(m$ICC22s == "MDS/AML-MR-Cyto")),
  bound = c("upper", "upper", "upper", "lower", "lower", "lower"), reason = "del(11q), del(12p), -13/del(13q), i(17q), idic(X)(q13), del(20q) (ICC) not harmonized in any cohort")
write_tbl(bnd, "D14_item24_bounds.csv")
# ---------------- item 28 ----------------
rm_tab <- function(d, time, status, lab) { d$g <- droplevels(d$class); out <- list()
  for (tau in c(2, 5)) { sf <- survfit(as.formula(sprintf("Surv(%s, %s) ~ g", time, status)), d); tb <- summary(sf, rmean = tau)$table
    r <- data.frame(endpoint = lab, tau = tau, class = sub("^g=", "", rownames(tb)), n = tb[, "records"], events = tb[, "events"], RMST = tb[, "rmean"], se = tb[, "se(rmean)"])
    ref <- r[r$class == "TP53-complex", ]; r$diff_vs_TP53c <- r$RMST - ref$RMST; r$diff_se <- sqrt(r$se^2 + ref$se^2)
    r$diff_lo <- r$diff_vs_TP53c - 1.96 * r$diff_se; r$diff_hi <- r$diff_vs_TP53c + 1.96 * r$diff_se; r$diff_p <- 2 * pnorm(-abs(r$diff_vs_TP53c / r$diff_se)); r$diff_p[r$class == "TP53-complex"] <- NA
    out[[length(out) + 1]] <- r }
  bind_rows(out) }
RM <- bind_rows(rm_tab(m, "OS_YEARS", "OS_STATUS", "OS, all cohorts (7,180)"), rm_tab(b, "LFS_YEARS", "LFS_STATUS", "LFS, IWG-PM (2,281)"))
rownames(RM) <- NULL; write_tbl(RM, "D14_item28_RMST_by_class.csv")
f <- coxph(Surv(OS_YEARS, OS_STATUS) ~ class, m); z <- cox.zph(f); write_tbl(data.frame(term = rownames(z$table), z$table), "D14_item28_PH_test_9class_OS.csv")
# ---------------- item 29 ----------------
ip <- b[!is.na(b$ipssm_bernard_matrix), ]
strata <- list("Very-High + High" = c("IPSSM_Very-High", "IPSSM_High"), "Low + Very-Low" = c("IPSSM_Low", "IPSSM_Very-Low")); for (lv in IPSSM_LEVELS) strata[[sub("IPSSM_", "", lv)]] <- lv
set.seed(20261106); NP <- 10000
P29 <- bind_rows(lapply(names(strata), function(nm) { d <- ip[ip$ipssm_bernard_matrix %in% strata[[nm]], ]
  bind_rows(lapply(1:2, function(cause) {
    d10 <- keep_classes(d, 10); g10 <- gray1(d10$cr_time, d10$cr_status, d10$class, cause)
    ev <- tapply(d$cr_status == cause, d$class, sum); k5 <- names(ev)[!is.na(ev) & ev >= 5]; d5 <- d[d$class %in% k5, ]; d5$class <- droplevels(d5$class)
    g5 <- if (nlevels(d5$class) >= 2) gray1(d5$cr_time, d5$cr_status, d5$class, cause) else c(stat = NA, df = NA, p = NA)
    obs <- g10[["stat"]]; perm <- replicate(NP, gray1(d10$cr_time, d10$cr_status, sample(d10$class), cause)[["stat"]])
    data.frame(stratum = nm, cause = c("AML transformation", "death without AML")[cause], n_ge10 = nrow(d10), classes_ge10 = nlevels(d10$class), events_ge10 = sum(d10$cr_status == cause), gray_p_ge10 = g10[["p"]],
               classes_ge5events = nlevels(d5$class), n_ge5events = nrow(d5), events_ge5events = sum(d5$cr_status == cause), gray_p_ge5events = g5[["p"]], perm_p = (1 + sum(perm >= obs)) / (NP + 1), permutations = NP,
               classes_kept_ge5events = paste(CLASS_SHORT[k5], collapse = "; ")) })) }))
write_tbl(P29, "D14_item29_sparse_class_gray_tests.csv")
for (i in which(P29$stratum %in% c("Very-High + High", "Low + Very-Low", "Very-Low", "Low"))) freeze(sprintf("D14_item29_%s_%s", gsub("[^A-Za-z]", "", P29$stratum[i]), substr(P29$cause[i], 1, 3)), P29$perm_p[i], n = P29$n_ge10[i], events = P29$events_ge10[i], subset = paste(P29$stratum[i], P29$cause[i]), script = S,
  note = sprintf("Gray (classes >=10) P=%s; classes >=5 events P=%s (%d classes); permutation P=%s", fmt_p(P29$gray_p_ge10[i]), fmt_p(P29$gray_p_ge5events[i]), P29$classes_ge5events[i], fmt_p(P29$perm_p[i])))
print(cc); print(b %>% count(kar_status)); print(oc); print(oc2); print(bnd); print(RM[RM$tau == 5, c("endpoint", "class", "n", "RMST", "diff_vs_TP53c", "diff_lo", "diff_hi")], digits = 3); print(P29[, 1:12], digits = 3)
