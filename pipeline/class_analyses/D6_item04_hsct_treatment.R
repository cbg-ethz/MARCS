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
# D6_item04_hsct_treatment.R — HSCT and treatment in the competing-risk analyses (IWG-PM, n = 2,281)
#   (i) number transplanted per class; how HSCT is handled in the source (IPSSM_df_clinical transplant / time_to_transplant_days)
#   (ii) Table-2 CIF / Gray / Fine-Gray (class + age, classes >= 40, ref oligomutated) with HSCT as a competing event and with censoring at HSCT
#   (iii) Fine-Gray and cause-specific Cox for AML: class + age + treatment group (complete cases)
#   (iv) the same within pooled IPSS-M strata (VH+H, L+VL; classes >= 10)
source(file.path(MARCS_ROOT, "pipeline/class_analyses/C0v3_setup_labels.R")); source(file.path(MARCS_ROOT, "pipeline/class_analyses/D_helpers.R"))
S <- "D6_item04_hsct_treatment.R"
b <- master[isB, ]; tx <- b$iwg_transplant %in% 1
# (i)
ord <- function(x) factor(x, levels = CLASS_LEVELS)
hs <- b %>% group_by(class) %>% summarise(n = n(), transplanted = sum(iwg_transplant %in% 1), pct = 100 * transplanted / n, with_date = sum(iwg_transplant %in% 1 & !is.na(hsct_years)),
  hsct_before_AML_or_death = sum(iwg_transplant %in% 1 & !is.na(hsct_years) & hsct_years < cr_time), hsct_after_AML = sum(iwg_transplant %in% 1 & cr_status == 1 & !is.na(hsct_years) & hsct_years >= cr_time),
  median_years_to_HSCT = median(hsct_years, na.rm = TRUE), .groups = "drop")
hs <- rbind(hs, data.frame(class = "Total", n = nrow(b), transplanted = sum(tx), pct = 100 * mean(tx), with_date = sum(tx & !is.na(b$hsct_years)), hsct_before_AML_or_death = sum(tx & !is.na(b$hsct_years) & b$hsct_years < b$cr_time),
  hsct_after_AML = sum(tx & b$cr_status == 1 & !is.na(b$hsct_years) & b$hsct_years >= b$cr_time), median_years_to_HSCT = median(b$hsct_years, na.rm = TRUE)))
write_tbl(hs, "D6_item04_HSCT_by_class.csv")
handling <- data.frame(check = c("transplanted (transplant == 1)", "transplanted with time_to_transplant_days", "transplanted, LFS censored exactly at the HSCT date (+-2 days)",
                                 "transplanted, no LFS event: OS follow-up = LFS follow-up", "transplanted, AML after HSCT", "transplanted, AML before or at HSCT", "transplanted, death without AML (any time)",
                                 "treatment group of transplanted patients: Intensive / NA"),
  n = c(sum(tx), sum(tx & !is.na(b$hsct_years)), sum(tx & b$LFS_STATUS == 0 & !is.na(b$hsct_years) & abs(b$hsct_years - b$LFS_YEARS) < 2 / 365.25),
        sum(tx & b$LFS_STATUS == 0 & abs(b$OS_YEARS - b$LFS_YEARS) < 1e-9), sum(tx & b$cr_status == 1 & b$hsct_years < b$cr_time, na.rm = TRUE), sum(tx & b$cr_status == 1 & b$hsct_years >= b$cr_time, na.rm = TRUE),
        sum(tx & b$cr_status == 2), NA),
  note = c("", "6 transplanted without date", "-> source follow-up NOT censored at HSCT", "", "", "", "", paste(names(table(b$TG[tx], useNA = "always")), table(b$TG[tx], useNA = "always"), collapse = "; ")))
write_tbl(handling, "D6_item04_HSCT_handling_in_source.csv")
# (ii) Table 2 under three HSCT handlings
t2 <- function(d, lab) { d <- keep_classes(d, 40)
  cif <- bind_rows(lapply(levels(d$class), function(cl) { z <- d[d$class == cl, ]; a <- aj_at(z$cr_time, z$cr_status, 5)
    data.frame(class = cl, n = nrow(z), AML = sum(z$cr_status == 1), cif5_AML = a[["est"]], lo = a[["lo"]], hi = a[["hi"]]) }))
  g <- gray1(d$cr_time, d$cr_status, d$class); f0 <- fg(d, "AGE"); f1 <- fg(d, c("class", "AGE")); l <- lrt_p(f1$loglik, f0$loglik, nlevels(d$class) - 1)
  list(cif = cbind(handling = lab, cif), test = data.frame(handling = lab, n = nrow(d), AML = sum(d$cr_status == 1), competing = sum(d$cr_status >= 2), gray_stat = g[["stat"]], gray_p = g[["p"]], FG_class_LRT = l[["chisq"]], FG_df = l[["df"]], FG_p = l[["p"]]),
       hr = cbind(handling = lab, fg_hr(f1))) }
A <- t2(b, "source (HSCT ignored)"); Bc <- t2(hsct_recode(b, "compete"), "HSCT as competing event"); Cc <- t2(hsct_recode(b, "censor"), "censored at HSCT")
write_tbl(bind_rows(A$cif, Bc$cif, Cc$cif), "D6_item04_Table2_CIF5_by_HSCT_handling.csv"); write_tbl(bind_rows(A$test, Bc$test, Cc$test), "D6_item04_Table2_tests_by_HSCT_handling.csv")
write_tbl(bind_rows(A$hr, Bc$hr, Cc$hr), "D6_item04_Table2_FG_sHR_by_HSCT_handling.csv")
# (iii)/(iv) treatment-adjusted
trt <- function(d, lab, min_n) { d <- keep_classes(d[!is.na(d$TG), ], min_n); d$TG <- droplevels(d$TG)
  f0 <- fg(d, c("AGE", "TG")); f1 <- fg(d, c("class", "AGE", "TG")); lf <- lrt_p(f1$loglik, f0$loglik, nlevels(d$class) - 1)
  g0 <- coxph(Surv(cr_time, cr_status == 1) ~ AGE + TG, d); g1 <- coxph(Surv(cr_time, cr_status == 1) ~ class + AGE + TG, d); lc <- lrt_p(g1$loglik[2], g0$loglik[2], nlevels(d$class) - 1)
  h0 <- coxph(Surv(cr_time, cr_status == 1) ~ AGE, d); h1 <- coxph(Surv(cr_time, cr_status == 1) ~ class + AGE, d); lu <- lrt_p(h1$loglik[2], h0$loglik[2], nlevels(d$class) - 1)
  list(test = data.frame(set = lab, n = nrow(d), AML = sum(d$cr_status == 1), TG = paste(names(table(d$TG)), table(d$TG), collapse = "/"), FG_class_LRT = lf[["chisq"]], FG_p = lf[["p"]], CS_class_LRT = lc[["chisq"]], CS_p = lc[["p"]],
                         CS_without_TG_same_patients_p = lu[["p"]], df = lc[["df"]]),
       hr = bind_rows(cbind(set = lab, model = "Fine-Gray sHR (+age +TG)", fg_hr(f1)), cbind(set = lab, model = "cause-specific csHR (+age +TG)", cs_hr(g1)))) }
ip <- b[!is.na(b$ipssm_bernard_matrix), ]
R1 <- trt(b, "IWG-PM, classes >=40", 40)
R2 <- trt(ip[ip$ipssm_bernard_matrix %in% c("IPSSM_Very-High", "IPSSM_High"), ], "IPSS-M VH+H, classes >=10", 10)
R3 <- trt(ip[ip$ipssm_bernard_matrix %in% c("IPSSM_Low", "IPSSM_Very-Low"), ], "IPSS-M L+VL, classes >=10", 10)
# HSCT-competing versions within strata (cause-specific AML, age-adjusted)
hsx <- function(d, lab, min_n) { d <- keep_classes(hsct_recode(d, "compete"), min_n)
  g0 <- coxph(Surv(cr_time, cr_status == 1) ~ AGE, d); g1 <- coxph(Surv(cr_time, cr_status == 1) ~ class + AGE, d); l <- lrt_p(g1$loglik[2], g0$loglik[2], nlevels(d$class) - 1)
  f0 <- fg(d, "AGE"); f1 <- fg(d, c("class", "AGE")); lf <- lrt_p(f1$loglik, f0$loglik, nlevels(d$class) - 1); gg <- gray1(d$cr_time, d$cr_status, d$class)
  data.frame(set = lab, n = nrow(d), AML = sum(d$cr_status == 1), HSCT_first = sum(d$hsct_first), gray_p = gg[["p"]], FG_p = lf[["p"]], CS_p = l[["p"]]) }
HX <- bind_rows(hsx(ip[ip$ipssm_bernard_matrix %in% c("IPSSM_Very-High", "IPSSM_High"), ], "IPSS-M VH+H, HSCT competing", 10), hsx(ip[ip$ipssm_bernard_matrix %in% c("IPSSM_Low", "IPSSM_Very-Low"), ], "IPSS-M L+VL, HSCT competing", 10))
write_tbl(bind_rows(R1$test, R2$test, R3$test), "D6_item04_treatment_adjusted_tests.csv"); write_tbl(bind_rows(R1$hr, R2$hr, R3$hr), "D6_item04_treatment_adjusted_HR.csv"); write_tbl(HX, "D6_item04_within_strata_HSCT_competing.csv")
# treatment-missing composition (the 116)
na_tg <- b[is.na(b$TG), ]; write_tbl(na_tg %>% count(hma = iwg_hma, lenalidomide = iwg_lenalidomid, chemotherapy = iwg_chemotherapy, transplant = iwg_transplant), "D6_item04_treatment_missing_composition.csv")
freeze("D6_item04_transplanted", sum(tx), n = nrow(b), subset = "IWG-PM", script = S, note = sprintf("%d with date; %d HSCT before AML/death; source LFS not censored at HSCT", sum(tx & !is.na(b$hsct_years)), sum(tx & !is.na(b$hsct_years) & b$hsct_years < b$cr_time)))
print(hs); print(handling); print(bind_rows(A$test, Bc$test, Cc$test)); print(bind_rows(A$cif, Bc$cif, Cc$cif)); print(bind_rows(R1$test, R2$test, R3$test)); print(HX); print(na_tg %>% count(iwg_hma, iwg_lenalidomid, iwg_chemotherapy, iwg_transplant))
