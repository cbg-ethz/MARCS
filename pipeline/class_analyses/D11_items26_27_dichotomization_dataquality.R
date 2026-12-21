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
# D11_items26_27_dichotomization_dataquality.R
#  item 26: exact class-learning cut-points, read from the data that built the binary matrix (raw_values.csv vs marcs_9k.rds$data;
#           no binarisation code exists in the publication scripts — grep for median/cut/binar in scripts/ is empty)
#  data quality (lead request): HB units (values > 25 = g/L?), PLT, WBC, BM blasts plausibility; effect of an HB unit fix on the inputs
#  item 27: re-assignment under the PUBLISHED model (assign_published = clustNet scoring against the published DAGs; no refit)
#           with inputs recoded at clinical cut-points; n (%) changing class, ARI, Table-2 Fine-Gray re-estimated
source(file.path(MARCS_ROOT, "pipeline/class_analyses/C0v3_setup_labels.R")); source(file.path(MARCS_ROOT, "pipeline/class_analyses/D_helpers.R"))
suppressPackageStartupMessages({ library(clustNet); library(BiDAG) })
S <- "D11_items26_27_dichotomization_dataquality.R"
rv <- read.csv(PATHS$raw_values, check.names = FALSE, stringsAsFactors = FALSE); X <- fit9$data
r <- rv[match(rownames(X), rv$ID), ]; stopifnot(identical(r$ID, rownames(X)), identical(r$ID, master$ID))
num <- function(v) as.numeric(r[[v]]); coh <- as.character(master$cohort); grp16 <- r$WHO_2016
sub4 <- ifelse(coh == "Tazi", ifelse(master$in_Tazi_NCRIUK_AML, "Tazi-NCRI", "Tazi-AMLSG/other"), coh)
# ---------------- item 26 ----------------
cp <- bind_rows(lapply(c("HB", "PLT", "WBC"), function(v) { x <- num(v); b <- X[[v]]
  data.frame(variable = v, coded_0 = sprintf("%.4g to %.4g", min(x[b == 0]), max(x[b == 0])), coded_1 = sprintf("%.4g to %.4g", min(x[b == 1]), max(x[b == 1])),
             n0 = sum(b == 0), n1 = sum(b == 1), overlap = sum(b == 0 & x >= min(x[b == 1])) + sum(b == 1 & x <= max(x[b == 0])),
             cut_interval = sprintf("1 if value > %.4g (and >= %.4g)", max(x[b == 0]), min(x[b == 1])), median_7180 = median(x), median_raw_values_7480 = median(as.numeric(rv[[v]]))) }))
x <- num("BM_BLASTS"); b <- X$BM_BLASTS
cp <- rbind(cp, data.frame(variable = "BM_BLASTS (3 levels)", coded_0 = sprintf("%.4g to %.4g", min(x[b == 0]), max(x[b == 0])), coded_1 = sprintf("%.4g to %.4g", min(x[b == 1]), max(x[b == 1])),
  n0 = sum(b == 0), n1 = sum(b == 1), overlap = 0, cut_interval = sprintf("0: <= %.4g; 1: %.4g-%.4g; 2: >= %.4g (n2 = %d)", max(x[b == 0]), min(x[b == 1]), max(x[b == 1]), min(x[b == 2]), sum(b == 2)), median_7180 = NA, median_raw_values_7480 = NA))
write_tbl(cp, "D11_item26_cutpoints_HB_PLT_WBC_blasts.csv")
age <- num("AGE"); ab <- X$AGE
agec <- data.frame(sub = sub4, grp = grp16, x = age, b = ab) %>% group_by(cohort = sub, WHO2016_group = grp) %>%
  summarise(n = n(), max_age_coded0 = if (any(b == 0)) max(x[b == 0]) else NA, min_age_coded1 = if (any(b == 1)) min(x[b == 1]) else NA, median_age = median(x), n_coded1 = sum(b == 1),
            overlap = if (any(b == 1) && any(b == 0)) sum(b == 0 & x >= min(x[b == 1])) else 0, .groups = "drop")
write_tbl(agec, "D11_item26_age_cut_by_cohort_and_WHO2016_group.csv")
agesum <- agec %>% mutate(fam = ifelse(cohort == "Bernard", ifelse(WHO2016_group == "CMML", "IWG-PM CMML", ifelse(WHO2016_group %in% c("aCML", "other"), "IWG-PM aCML/other", "IWG-PM MDS and MDS/MPN")), cohort)) %>%
  group_by(family = fam) %>% summarise(n = sum(n), max_age_coded0 = max(max_age_coded0, na.rm = TRUE), min_age_coded1 = suppressWarnings(min(min_age_coded1, na.rm = TRUE)), n_coded1 = sum(n_coded1), .groups = "drop")
write_tbl(agesum, "D11_item26_age_cut_summary.csv")
# ---------------- data quality ----------------
hb <- num("HB"); plt <- num("PLT"); wbc <- num("WBC"); bl <- num("BM_BLASTS")
dq <- data.frame(check = c("HB > 25 (implausible as g/dL; g/L likely)", "HB > 25 and < 94.5 (would flip HB input 1 -> 0 if divided by 10)", "HB < 3 g/dL (implausible as g/dL)", "HB 3-4 g/dL",
                           "PLT > 1000 x10^9/L", "WBC > 200 x10^9/L", "WBC > 100 x10^9/L", "BM blasts 9 < x < 10 coded as 10-19% tier", "BM blasts 19 < x < 20 coded as >=20% tier", "BM blasts > 100 or < 0", "aCML (IWG-PM) all coded age 0 despite median 74.5"),
  n = c(sum(hb > 25), sum(hb > 25 & hb < 94.5), sum(hb < 3), sum(hb >= 3 & hb < 4), sum(plt > 1000), sum(wbc > 200), sum(wbc > 100), sum(bl > 9 & bl < 10), sum(bl > 19 & bl < 20), sum(bl > 100 | bl < 0), sum(grp16 == "aCML" & ab == 0)),
  by_subcohort = c(paste(names(table(sub4[hb > 25])), table(sub4[hb > 25]), collapse = "; "), paste(names(table(sub4[hb > 25 & hb < 94.5])), table(sub4[hb > 25 & hb < 94.5]), collapse = "; "),
                   paste(names(table(sub4[hb < 3])), table(sub4[hb < 3]), collapse = "; "), paste(names(table(sub4[hb >= 3 & hb < 4])), table(sub4[hb >= 3 & hb < 4]), collapse = "; "),
                   paste(names(table(sub4[plt > 1000])), table(sub4[plt > 1000]), collapse = "; "), paste(names(table(sub4[wbc > 200])), table(sub4[wbc > 200]), collapse = "; "),
                   paste(names(table(sub4[wbc > 100])), table(sub4[wbc > 100]), collapse = "; "), paste(names(table(sub4[bl > 9 & bl < 10])), table(sub4[bl > 9 & bl < 10]), collapse = "; "),
                   paste(names(table(sub4[bl > 19 & bl < 20])), table(sub4[bl > 19 & bl < 20]), collapse = "; "), "", "IWG-PM"),
  coded_in_binary_matrix = c(paste("HB input =", paste(unique(X$HB[hb > 25]), collapse = "/")), "1 (high)", paste("HB input =", paste(unique(X$HB[hb < 3]), collapse = "/")), "", "", "", "", "BM_BLASTS input 1", "BM_BLASTS input 2", "", "AGE input 0"))
write_tbl(dq, "D11_dataquality_raw_inputs.csv")
dist <- bind_rows(lapply(c("HB", "PLT", "WBC", "BM_BLASTS", "AGE"), function(v) { x <- num(v); bind_rows(lapply(split(x, sub4), function(z) data.frame(variable = v, min = min(z), p01 = quantile(z, .01), p50 = median(z), p99 = quantile(z, .99), max = max(z), n = length(z))), .id = "subcohort") }))
write_tbl(dist, "D11_dataquality_distribution_by_subcohort.csv")
# ---------------- item 27 + HB unit-fix scenario: re-assignment under the published model ----------------
hbfix <- ifelse(hb > 25, hb / 10, hb)
pub <- as.integer(fit9$clustermembership)
scen <- list(
  "HB unit fix only (HB > 25 / 10; published cut 9.45)" = within(X, { HB <- as.integer(hbfix > 9.445) }),
  "blast tiers exact <10 / 10-19 / >=20 (no rounding)" = within(X, { BM_BLASTS <- as.integer(ifelse(bl >= 20, 2, ifelse(bl >= 10, 1, 0))) }),
  "clinical Hb: >= 10 g/dL (unit-fixed)" = within(X, { HB <- as.integer(hbfix >= 10) }),
  "clinical PLT: >= 100 x10^9/L" = within(X, { PLT <- as.integer(plt >= 100) }),
  "clinical WBC: >= 4.0 x10^9/L" = within(X, { WBC <- as.integer(wbc >= 4) }),
  "WBC: >= 13 x10^9/L (MDS/MPN threshold)" = within(X, { WBC <- as.integer(wbc >= 13) }),
  "age at single global median" = within(X, { AGE <- as.integer(age > median(age)) }),
  "ALL clinical: Hb >= 10 (unit-fixed), PLT >= 100, WBC >= 4.0, age > global median" = within(X, { HB <- as.integer(hbfix >= 10); PLT <- as.integer(plt >= 100); WBC <- as.integer(wbc >= 4); AGE <- as.integer(age > median(age)) }))
b0 <- master[isB, ]
res <- list(); fgs <- list(); flips <- list()
for (nm in names(scen)) { Xn <- scen[[nm]]; for (v in names(Xn)) Xn[[v]] <- as.integer(Xn[[v]]); Xn <- Xn[, colnames(X)]
  ch_in <- sapply(c("HB", "PLT", "WBC", "AGE", "BM_BLASTS"), function(v) sum(Xn[[v]] != X[[v]]))
  a <- assign_published(Xn); cls <- factor(CLUSTER_MAP9[a], levels = CLASS_LEVELS)
  tr <- as.data.frame(table(from = master$class_short, to = factor(CLASS_SHORT[as.character(cls)], levels = CLASS_SHORT))); tr <- tr[tr$Freq > 0 & as.character(tr$from) != as.character(tr$to), ]
  if (nrow(tr)) flips[[nm]] <- cbind(scenario = nm, tr)
  bb <- b0; bb$class <- cls[isB]; bk <- keep_classes(bb, 40); f0 <- fg(bk, "AGE"); f1 <- fg(bk, c("class", "AGE")); l <- lrt_p(f1$loglik, f0$loglik, nlevels(bk$class) - 1)
  res[[nm]] <- data.frame(scenario = nm, inputs_changed = paste(names(ch_in)[ch_in > 0], ch_in[ch_in > 0], collapse = "; "), patients_input_changed = sum(rowSums(Xn != X) > 0),
                          n_changed_class = sum(a != pub), pct_changed = 100 * mean(a != pub), ARI = aricode::ARI(a, pub), changed_IWGPM = sum(a[isB] != pub[isB]),
                          FG_n = nrow(bk), FG_classes = nlevels(bk$class), FG_LRT = l[["chisq"]], FG_p = l[["p"]])
  fgs[[nm]] <- cbind(scenario = nm, fg_hr(f1)) }
bb <- keep_classes(b0, 40); f1 <- fg(bb, c("class", "AGE")); fgs[["published"]] <- cbind(scenario = "published labels", fg_hr(f1))
R <- bind_rows(res); write_tbl(R, "D11_item27_reassignment_published_model.csv"); write_tbl(bind_rows(fgs), "D11_item27_Table2_FG_sHR_by_scenario.csv"); write_tbl(bind_rows(flips), "D11_item27_class_transitions.csv")
for (i in seq_len(nrow(R))) freeze(sprintf("D11_item27_%d", i), R$n_changed_class[i], n = 7180, subset = R$scenario[i], script = S, note = sprintf("%.2f%% changed; ARI %.3f; FG class LRT %.1f P=%s", R$pct_changed[i], R$ARI[i], R$FG_LRT[i], fmt_p(R$FG_p[i])))
print(cp); print(agesum); print(dq); print(R, digits = 3); print(tidyr::pivot_wider(bind_rows(fgs)[, c("scenario", "term", "HR")], names_from = term, values_from = HR), width = 250)
