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
# C3_mdsaml_interface.R — ICC MDS/AML (10-19%) interface with the rule-based ICC 2022 labels
#   (a) per-subtype (MR-Gen / MR-Cyto / TP53 / NOS) OS log-rank by class (classes n >= 10 displayed, Fig 3 rule)
#   (b) stratified Cox OS ~ class + age + cohort | strata(subtype); + treatment
#   (c) IWG-PM only: LFS per subtype + stratified Cox LFS; CIF of AML transformation (Gray) and Fine-Gray
#   (d) board (Haematologica R1 #5): within classes, OS of ICC tier MDS (<10%) vs MDS/AML (10-19%) vs AML (>=20%),
#       adjusted for age, stratified by cohort
source(file.path(MARCS_ROOT, "pipeline/class_analyses/C0v3_setup_labels.R"))
suppressPackageStartupMessages(library(cmprsk))
S <- "D1_rerun_v3:v3_C3_mdsaml_interface.R"
m <- master
SUBS <- c("MDS/AML-MR-Gen", "MDS/AML-MR-Cyto", "MDS/AML-TP53", "MDS/AML-NOS")
ma <- m[m$ICC22s %in% SUBS, ]; ma$sub <- factor(as.character(ma$ICC22s), levels = SUBS)
ma$class <- droplevels(ma$class)
old <- m[grepl("^MDS/AML", m$ICC_27), ]; old$sub <- factor(old$ICC_27)
cnt <- data.frame(subtype = SUBS, old_n = as.integer(table(factor(sub("MDS/AML ", "MDS/AML-", old$ICC_27), levels = SUBS))),
                  new_n = as.integer(table(ma$sub)), new_IWGPM = as.integer(table(ma$sub[ma$cohort == "Bernard"])),
                  new_Kewan = as.integer(table(ma$sub[ma$cohort == "Kewan"])), new_Tazi = as.integer(table(ma$sub[ma$cohort == "Tazi"])))
write_tbl(cnt, "v3_C3_mdsaml_subtype_counts.csv")
write_tbl(as.data.frame.matrix(table(ma$sub, ma$class)) %>% tibble::rownames_to_column("subtype"), "v3_C3_mdsaml_subtype_x_class.csv")
freeze("v3_C3_mdsaml_total", nrow(ma), n = nrow(ma), events = sum(ma$OS_STATUS), subset = "ICC MDS/AML (new)", script = S,
       note = paste(sprintf("%s %d (old %d)", cnt$subtype, cnt$new_n, cnt$old_n), collapse = "; "))

# (a) per-subtype log-rank
lr_os <- bind_rows(lapply(SUBS, function(s) { d <- ma[ma$sub == s, ]
  a <- logrank(d, "class", min_n = 0); a$scope <- "all classes"; b <- logrank(d, "class", min_n = 10); b$scope <- "classes n>=10 (displayed)"
  r <- rbind(a, b); r$subtype <- s; r }))
write_tbl(lr_os, "v3_C3_mdsaml_OS_logrank_by_subtype.csv")
for (s in SUBS) { r <- lr_os[lr_os$subtype == s & lr_os$scope == "classes n>=10 (displayed)", ]
  freeze(paste0("v3_C3_OS_logrank_", gsub("[^A-Za-z]", "", s)), r$p, n = r$n, events = r$events, subset = s, script = S, note = sprintf("k=%d displayed; total n=%d", r$k, sum(ma$sub == s))) }
km_os <- bind_rows(lapply(SUBS, function(s) cbind(subtype = s, km_summary(ma[ma$sub == s, ], "class"))))
write_tbl(km_os, "v3_C3_mdsaml_OS_KM_by_subtype_class.csv")

# (b) stratified Cox
lrt2 <- function(f0, f1) { ch <- 2 * (f1$loglik[2] - f0$loglik[2]); dfd <- length(coef(f1)) - length(coef(f0)); data.frame(chisq = ch, df = dfd, p = pchisq(ch, dfd, lower.tail = FALSE)) }
fit_pair <- function(d, base, lab, time = "OS_YEARS", status = "OS_STATUS") {
  vars <- unique(c(time, status, all.vars(as.formula(paste("~", base))), "class")); d <- d[complete.cases(d[, vars]), ]; d$class <- droplevels(d$class)
  f0 <- coxph(as.formula(sprintf("Surv(%s,%s) ~ %s", time, status, base)), d); f1 <- coxph(as.formula(sprintf("Surv(%s,%s) ~ class + %s", time, status, base)), d)
  cbind(model = lab, n = f1$n, events = f1$nevent, lrt2(f0, f1)) }
strat <- rbind(fit_pair(ma, "strata(sub)", "OS: class | strata(subtype)"),
               fit_pair(ma, "AGE + cohort + strata(sub)", "OS: class + age + cohort | strata(subtype)"),
               fit_pair(ma, "AGE + cohort + TG + strata(sub)", "OS: class + age + cohort + treatment | strata(subtype)"),
               fit_pair(ma[ma$sub %in% SUBS[1:2], ], "AGE + cohort + strata(sub)", "OS: MR-Gen + MR-Cyto only"),
               fit_pair(ma[ma$sub %in% SUBS[3:4], ], "AGE + cohort + strata(sub)", "OS: TP53 + NOS only"))
write_tbl(strat, "v3_C3_mdsaml_stratified_cox.csv")
freeze("v3_C3_OS_stratcox_p", strat$p[2], n = strat$n[2], events = strat$events[2], subset = "ICC MDS/AML (new), class + age + cohort | strata(subtype)", script = S,
       note = sprintf("chisq %.2f df %d; +TG P=%s (n=%d); MR-Gen+Cyto P=%s; TP53+NOS P=%s", strat$chisq[2], strat$df[2], fmt_p(strat$p[3]), strat$n[3], fmt_p(strat$p[4]), fmt_p(strat$p[5])))
# HRs vs TP53-complex
f1 <- coxph(Surv(OS_YEARS, OS_STATUS) ~ class + AGE + cohort + strata(sub), ma); s1 <- summary(f1)
hr <- data.frame(term = rownames(s1$conf.int), HR = s1$conf.int[, 1], lo = s1$conf.int[, 3], hi = s1$conf.int[, 4], p = s1$coefficients[, 5])
write_tbl(hr, "v3_C3_mdsaml_stratified_cox_HR.csv")

# (c) IWG-PM: LFS and CIF
mb <- ma[ma$cohort == "Bernard", ]; mb$class <- droplevels(mb$class)
lr_lfs <- bind_rows(lapply(SUBS, function(s) { d <- mb[mb$sub == s, ]
  a <- logrank(d, "class", "LFS_YEARS", "LFS_STATUS", min_n = 0); a$scope <- "all classes"; b <- logrank(d, "class", "LFS_YEARS", "LFS_STATUS", min_n = 10); b$scope <- "classes n>=10 (displayed)"
  r <- rbind(a, b); r$subtype <- s; r }))
write_tbl(lr_lfs, "v3_C3_mdsaml_LFS_logrank_by_subtype_IWGPM.csv")
km_lfs <- bind_rows(lapply(SUBS, function(s) cbind(subtype = s, km_summary(mb[mb$sub == s, ], "class", "LFS_YEARS", "LFS_STATUS"))))
write_tbl(km_lfs, "v3_C3_mdsaml_LFS_KM_by_subtype_class_IWGPM.csv")
lstrat <- rbind(fit_pair(mb, "AGE + strata(sub)", "LFS: class + age | strata(subtype), IWG-PM", "LFS_YEARS", "LFS_STATUS"),
                fit_pair(mb, "AGE + strata(sub)", "OS: class + age | strata(subtype), IWG-PM"))
# CIF: Gray's test by class within the IWG-PM MDS/AML patients (pooled over subtypes) and Fine-Gray class + age + subtype
keep <- names(which(table(mb$class) >= 10)); mbk <- mb[mb$class %in% keep, ]; mbk$class <- droplevels(mbk$class)
ci <- cuminc(mbk$cr_time, mbk$cr_status, group = mbk$class, cencode = 0)
gray <- data.frame(test = c("Gray AML transformation", "Gray death without AML"), stat = ci$Tests[, "stat"], df = ci$Tests[, "df"], p = ci$Tests[, "pv"], n = nrow(mbk), aml_events = sum(mbk$cr_status == 1))
X <- model.matrix(~ class + AGE + sub, mbk)[, -1]
fg <- crr(mbk$cr_time, mbk$cr_status, cov1 = X, failcode = 1, cencode = 0)
fg0 <- crr(mbk$cr_time, mbk$cr_status, cov1 = model.matrix(~ AGE + sub, mbk)[, -1], failcode = 1, cencode = 0)
fg_lrt <- 2 * (fg$loglik - fg0$loglik); fg_df <- nlevels(mbk$class) - 1
write_tbl(rbind(lstrat, data.frame(model = "Fine-Gray AML transformation: class + age + subtype (IWG-PM, classes n>=10)", n = nrow(mbk), events = sum(mbk$cr_status == 1),
                                   chisq = fg_lrt, df = fg_df, p = pchisq(fg_lrt, fg_df, lower.tail = FALSE))), "v3_C3_mdsaml_LFS_CIF_models_IWGPM.csv")
write_tbl(gray, "v3_C3_mdsaml_CIF_gray_IWGPM.csv")
freeze("v3_C3_LFS_stratcox_p", lstrat$p[1], n = lstrat$n[1], events = lstrat$events[1], subset = "IWG-PM ICC MDS/AML (new)", script = S, note = sprintf("chisq %.2f df %d", lstrat$chisq[1], lstrat$df[1]))
freeze("v3_C3_CIF_gray_p", gray$p[1], n = gray$n[1], events = gray$aml_events[1], subset = "IWG-PM ICC MDS/AML (new), classes n>=10", script = S, note = sprintf("Fine-Gray class LRT P=%s", fmt_p(pchisq(fg_lrt, fg_df, lower.tail = FALSE))))

# (d) tier within class: MDS (<10) vs MDS/AML (10-19) vs AML (>=20) by BM blasts (rule tiers), age-adjusted, cohort-stratified
m$tier3 <- factor(ifelse(m$BM_BLASTS >= 20, "AML (>=20%)", ifelse(m$BM_BLASTS >= 10, "MDS/AML (10-19%)", "MDS (<10%)")), levels = c("MDS (<10%)", "MDS/AML (10-19%)", "AML (>=20%)"))
tierw <- bind_rows(lapply(CLASS_LEVELS, function(cl) { d <- m[m$class == cl & !m$src_mdsmpn, ]; tb <- table(d$tier3)
  ok <- names(tb)[tb >= 20]; if (length(ok) < 2) return(NULL); d <- d[d$tier3 %in% ok, ]; d$tier3 <- droplevels(d$tier3)
  ref <- if ("MDS/AML (10-19%)" %in% ok) "MDS/AML (10-19%)" else ok[1]; d$tier3 <- relevel(d$tier3, ref = ref)
  f <- coxph(Surv(OS_YEARS, OS_STATUS) ~ tier3 + AGE + strata(cohort), d); s <- summary(f); i <- grep("^tier3", rownames(s$conf.int))
  f0 <- coxph(Surv(OS_YEARS, OS_STATUS) ~ AGE + strata(cohort), d)
  data.frame(class = cl, n = f$n, events = f$nevent, n_MDS = tb[["MDS (<10%)"]], n_MDSAML = tb[["MDS/AML (10-19%)"]], n_AML = tb[["AML (>=20%)"]], reference = ref,
             contrast = sub("^tier3", "", rownames(s$conf.int)[i]), HR = s$conf.int[i, 1], lo = s$conf.int[i, 3], hi = s$conf.int[i, 4], p = s$coefficients[i, 5],
             tier_LRT_p = pchisq(2 * (f$loglik[2] - f0$loglik[2]), length(i), lower.tail = FALSE)) }))
write_tbl(tierw, "v3_C3_tier_within_class_cox.csv")
med <- m[!m$src_mdsmpn, ] %>% group_by(class, tier3) %>% summarise(n = n(), deaths = sum(OS_STATUS), median_OS = { s <- survfit(Surv(OS_YEARS, OS_STATUS) ~ 1, data = cur_data()); unname(summary(s)$table["median"]) }, .groups = "drop")
write_tbl(med, "v3_C3_tier_within_class_median.csv")
print(cnt); print(lr_os[lr_os$scope != "all classes", c("subtype", "n", "events", "k", "p")]); print(strat); print(lr_lfs[lr_lfs$scope != "all classes", c("subtype", "n", "events", "k", "p")]); print(lstrat); print(gray); print(tierw)
