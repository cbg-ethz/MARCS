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
# D8_item10_blast_tier.R — blast tier x cohort counts and within-cohort estimates
#   tiers by marrow blasts (master BM_BLASTS, raw %): <10, 10-19, >=20. Counts: all members of every class.
#   Models: Cox OS within class: tier (ref 10-19%) + age, separately in Tazi and in Kewan (tiers with >= 5 patients; >= 5 at 10-19%),
#   and the 6 Nov pooled model (age + strata(cohort)) for reference.
#   S1: exclude Tazi source-AML with BM <20% (WHO not assessable, n = 122 overall); S2: exclude Kewan >=20% not assessable;
#   S3: + treatment where recorded (Tazi: intensive vs non-intensive; Kewan has no treatment data).
#   PH: cox.zph per tier term; if global P < 0.05, piecewise HRs 0-12 and >12 months.
source(file.path(MARCS_ROOT, "pipeline/class_analyses/C0v3_setup_labels.R")); source(file.path(MARCS_ROOT, "pipeline/class_analyses/D_helpers.R"))
S <- "D8_item10_blast_tier.R"; m <- master
m$tier <- factor(ifelse(m$BM_BLASTS >= 20, ">=20%", ifelse(m$BM_BLASTS >= 10, "10-19%", "<10%")), levels = c("10-19%", "<10%", ">=20%"))
m$srcAML_lowBM_Tazi <- m$cohort == "Tazi" & grepl("source AML", m$WHO22_reason_na)   # = WHO not assessable (source AML, BM <20%, no defining lesion)
m$kewan_ge20_NA <- m$cohort == "Kewan" & m$BM_BLASTS >= 20 & !m$WHO22_assessable
cnt <- m %>% count(class = class_short, cohort, tier) %>% tidyr::pivot_wider(names_from = tier, values_from = n, values_fill = 0) %>% select(class, cohort, `<10%`, `10-19%`, `>=20%`)
extra <- m %>% group_by(class = class_short, cohort) %>% summarise(tazi_srcAML_lowBM_in_10_19 = sum(srcAML_lowBM_Tazi & tier == "10-19%"), kewan_ge20_not_assessable = sum(kewan_ge20_NA), .groups = "drop")
cnt <- left_join(cnt, extra, by = c("class", "cohort")); write_tbl(cnt, "D8_item10_tier_by_cohort_counts.csv")
fit_tier <- function(d, lab, covs = "AGE", strat = FALSE) {
  tb <- table(d$tier); ok <- names(tb)[tb >= 5]
  if (!"10-19%" %in% ok || length(ok) < 2) return(NULL)
  d <- d[d$tier %in% ok, ]; d$tier <- droplevels(d$tier); rhs <- paste(c("tier", covs, if (strat) "strata(cohort)"), collapse = " + ")
  d <- d[complete.cases(d[, c("OS_YEARS", "OS_STATUS", covs)]), ]; if (nlevels(droplevels(d$tier)) < 2) return(NULL)
  f <- coxph(as.formula(paste("Surv(OS_YEARS, OS_STATUS) ~", rhs)), d); s <- summary(f); i <- grep("^tier", rownames(s$conf.int))
  f0 <- coxph(as.formula(paste("Surv(OS_YEARS, OS_STATUS) ~", paste(c(covs, if (strat) "strata(cohort)"), collapse = " + "))), d)
  z <- tryCatch(cox.zph(f), error = function(e) NULL); zt <- if (!is.null(z)) z$table else NULL
  ph_tier <- if (!is.null(zt) && "tier" %in% rownames(zt)) zt["tier", "p"] else NA
  out <- data.frame(model = lab, n = f$n, events = f$nevent, n_lt10 = sum(d$tier == "<10%"), n_10_19 = sum(d$tier == "10-19%"), n_ge20 = sum(d$tier == ">=20%"),
    contrast = sub("^tier", "", rownames(s$conf.int)[i]), HR = s$conf.int[i, 1], lo = s$conf.int[i, 3], hi = s$conf.int[i, 4], p = s$coefficients[i, 5],
    tier_LRT_p = pchisq(2 * (f$loglik[2] - f0$loglik[2]), length(i), lower.tail = FALSE), PH_tier_p = ph_tier, PH_global_p = if (!is.null(zt)) zt["GLOBAL", "p"] else NA, interval = "all", row.names = NULL)
  if (!is.na(ph_tier) && ph_tier < 0.05) {   # piecewise 0-12 / >12 months
    sp <- survSplit(Surv(OS_YEARS, OS_STATUS) ~ ., data = d, cut = 1, episode = "per", zero = -1e-6); sp$per <- factor(sp$per, 1:2, c("0-12 mo", ">12 mo"))
    fp <- coxph(as.formula(paste("Surv(tstart, OS_YEARS, OS_STATUS) ~ tier:per +", paste(c(covs, if (strat) "strata(cohort)"), collapse = " + "))), sp); sp_ <- summary(fp); j <- grep("^tier", rownames(sp_$conf.int))
    j <- j[!grepl("tier10-19%", rownames(sp_$conf.int)[j])]
    out <- rbind(out, data.frame(model = lab, n = f$n, events = f$nevent, n_lt10 = NA, n_10_19 = NA, n_ge20 = NA, contrast = rownames(sp_$conf.int)[j], HR = sp_$conf.int[j, 1], lo = sp_$conf.int[j, 3], hi = sp_$conf.int[j, 4],
                                 p = sp_$coefficients[j, 5], tier_LRT_p = NA, PH_tier_p = NA, PH_global_p = NA, interval = "piecewise", row.names = NULL)) }
  out }
tagc <- function(cl, x) if (is.null(x)) NULL else cbind(class = cl, x, stringsAsFactors = FALSE)
R <- list()
for (cl in CLASS_LEVELS) { dc <- m[m$class == cl & !m$src_mdsmpn, ]
  R[[length(R) + 1]] <- tagc(CLASS_SHORT[[cl]], fit_tier(dc, "pooled: age + strata(cohort) (6 Nov model)", strat = TRUE))
  for (co in c("Tazi", "Kewan")) { dd <- dc[dc$cohort == co, ]
    R[[length(R) + 1]] <- tagc(CLASS_SHORT[[cl]], fit_tier(dd, paste(co, ": age")))
    if (co == "Tazi") { R[[length(R) + 1]] <- tagc(CLASS_SHORT[[cl]], fit_tier(dd[!dd$srcAML_lowBM_Tazi, ], "Tazi S1: excl. source-AML BM <20%"))
      R[[length(R) + 1]] <- tagc(CLASS_SHORT[[cl]], fit_tier(dd, "Tazi S3: age + treatment (intensive vs non-intensive)", covs = c("AGE", "TG"))) }
    if (co == "Kewan") R[[length(R) + 1]] <- tagc(CLASS_SHORT[[cl]], fit_tier(dd[!dd$kewan_ge20_NA, ], "Kewan S2: excl. >=20% not assessable")) }
  R[[length(R) + 1]] <- tagc(CLASS_SHORT[[cl]], fit_tier(dc[!dc$srcAML_lowBM_Tazi & !dc$kewan_ge20_NA, ], "pooled S1+S2: age + strata(cohort)", strat = TRUE)) }
R <- bind_rows(R[!sapply(R, is.null)]); write_tbl(R, "D8_item10_tier_within_class_by_cohort_cox.csv")
for (cl in c("TP53-complex", "Oligomutated")) for (mo in unique(R$model)) { r <- R[R$class == cl & R$model == mo & R$contrast == ">=20%" & R$interval == "all", ]
  if (nrow(r)) freeze(sprintf("D8_item10_%s_%s", gsub("[^A-Za-z0-9]", "", cl), gsub("[^A-Za-z0-9]", "", mo)), r$HR, n = r$n, events = r$events, subset = paste(cl, mo), script = S,
    note = sprintf(">=20 vs 10-19: HR %.2f (%.2f-%.2f) P=%s; n 10-19 = %d, >=20 = %d; PH tier P=%s", r$HR, r$lo, r$hi, fmt_p(r$p), r$n_10_19, r$n_ge20, fmt_p(r$PH_tier_p))) }
cat("Tazi source-AML BM<20% (WHO not assessable) excluded in S1:", sum(m$srcAML_lowBM_Tazi), "\n"); print(as.data.frame(cnt)); print(R[R$class %in% c("TP53-complex", "Oligomutated", "RUNX1/BCOR"), c("class", "model", "n", "n_10_19", "n_ge20", "contrast", "HR", "lo", "hi", "p", "PH_tier_p", "interval")], digits = 3)
