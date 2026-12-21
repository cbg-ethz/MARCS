#!/usr/bin/env Rscript
# 06_kewan_compare.R — MARCS (9 classes) versus Kewan et al. 2023 (14 molecular clusters; 5 OS risk groups) and versus the
# IWG-PM molecular taxonomy (Bernard et al. 2025) reconstructed from the available Kewan features, on the same patients.
# Primary population: WHO 2022 MDS (frozen v3 labels) in the Kewan cohort, n=1,104 — covariates age, sex, continuous IPSS-M.
# Secondary: all 1,357 Kewan patients, covariates age and sex.
ROOT <- Sys.getenv("TAXCOMP_ROOT", "."); setwd(ROOT)
B <- as.integer(Sys.getenv("TAXCOMP_B", "500"))
source("code/R/compare_engine.R")
suppressPackageStartupMessages(library(splines))
dir.create("results/kewan", recursive = TRUE, showWarnings = FALSE)
x <- read.csv("data/kewan_marcs_assignments.csv", stringsAsFactors = FALSE, na.strings = c("", "NA"))
x$SEXm <- as.integer(x$SEX == "M")
TAX <- c(MARCS = "MARCS", "Kewan MC (14)" = "MC", "Kewan risk groups (5)" = "Group", "IWG-PM (adapted)" = "IWGPM")

# ---------- agreement ----------
pairs_ag <- combn(names(TAX), 2, simplify = FALSE)
agree <- do.call(rbind, lapply(list(list("all Kewan", x), list("WHO 2022 MDS", x[x$WHO_v3_MDS, ])), function(p) do.call(rbind, lapply(pairs_ag, function(pr)
  data.frame(population = p[[1]], n = nrow(p[[2]]), A = pr[1], B = pr[2], groups_A = length(unique(p[[2]][[TAX[pr[1]]]])), groups_B = length(unique(p[[2]][[TAX[pr[2]]]])),
             ARI = ari(p[[2]][[TAX[pr[1]]]], p[[2]][[TAX[pr[2]]]]), NMI = nmi(p[[2]][[TAX[pr[1]]]], p[[2]][[TAX[pr[2]]]]))))))
write.csv(agree, "results/kewan/K0_agreement.csv", row.names = FALSE)
for (nm in c("MC", "Group", "IWGPM")) {
  tab <- as.data.frame.matrix(table(x[[nm]], x$MARCS)); tab <- cbind(class = rownames(tab), tab, total = rowSums(tab))
  write.csv(tab, sprintf("results/kewan/K1_crosstab_%s_by_MARCS.csv", nm), row.names = FALSE)
}
pur_m <- do.call(rbind, lapply(split(x, x$MARCS), function(z) { tt <- sort(table(z$MC), decreasing = TRUE)
  data.frame(MARCS_class = z$MARCS[1], n = nrow(z), n_MC_ge5pct = sum(tt / nrow(z) >= 0.05),
             composition = paste(sprintf("%s %d", names(tt), as.integer(tt))[tt / nrow(z) >= 0.05], collapse = "; ")) }))
write.csv(pur_m, "results/kewan/K2_MARCS_class_MC_composition.csv", row.names = FALSE)

run_pop <- function(d, label, with_ipssm) {
  maps <- NULL
  for (nm in names(TAX)) { p <- pool_rare(d[[TAX[nm]]], d$OS_YEARS, d$OS_STATUS); f <- factor(p$x); f <- relevel(f, names(which.max(table(f))))
    d[[paste0("F_", TAX[nm])]] <- f; maps <- rbind(maps, cbind(taxonomy = nm, p$map)) }
  AS <- c("ns(AGE, df = 3)", "SEXm"); IP <- c("ns(IPSSM_score, df = 3)", AS)
  models <- list("age+sex" = AS); pairs <- list(); lr <- list()
  for (nm in names(TAX)) { models[[paste0(nm, "+age+sex")]] <- c(paste0("F_", TAX[nm]), AS); models[[paste0(nm, " alone")]] <- paste0("F_", TAX[nm])
    lr[[length(lr) + 1]] <- lrt_nested(d, AS, c(paste0("F_", TAX[nm]), AS), label = paste(nm, "added to age+sex")) }
  if (with_ipssm) { models[["IPSS-M+age+sex"]] <- IP
    for (nm in names(TAX)) { models[[paste0(nm, "+IPSS-M+age+sex")]] <- c(paste0("F_", TAX[nm]), IP)
      lr[[length(lr) + 1]] <- lrt_nested(d, IP, c(paste0("F_", TAX[nm]), IP), label = paste(nm, "added to IPSS-M+age+sex")) } }
  for (other in names(TAX)[-1]) {
    pairs <- c(pairs, list(c("MARCS+age+sex", paste0(other, "+age+sex")), c("MARCS alone", paste0(other, " alone"))))
    lr[[length(lr) + 1]] <- lrt_nested(d, c(paste0("F_", TAX[other]), AS), c(paste0("F_", TAX[other]), "F_MARCS", AS), label = paste("MARCS added to", other, "+age+sex"))
    lr[[length(lr) + 1]] <- lrt_nested(d, c("F_MARCS", AS), c("F_MARCS", paste0("F_", TAX[other]), AS), label = paste(other, "added to MARCS+age+sex"))
    if (with_ipssm) { pairs <- c(pairs, list(c("MARCS+IPSS-M+age+sex", paste0(other, "+IPSS-M+age+sex"))))
      lr[[length(lr) + 1]] <- lrt_nested(d, c(paste0("F_", TAX[other]), IP), c(paste0("F_", TAX[other]), "F_MARCS", IP), label = paste("MARCS added to", other, "+IPSS-M+age+sex"))
      lr[[length(lr) + 1]] <- lrt_nested(d, c("F_MARCS", IP), c("F_MARCS", paste0("F_", TAX[other]), IP), label = paste(other, "added to MARCS+IPSS-M+age+sex")) } }
  pairs <- c(pairs, list(c("Kewan MC (14)+age+sex", "IWG-PM (adapted)+age+sex"), c("Kewan risk groups (5)+age+sex", "Kewan MC (14)+age+sex"),
                         c("MARCS+age+sex", "age+sex")))
  if (with_ipssm) pairs <- c(pairs, list(c("Kewan MC (14)+IPSS-M+age+sex", "IWG-PM (adapted)+IPSS-M+age+sex"), c("MARCS+IPSS-M+age+sex", "IPSS-M+age+sex"),
                                         c("Kewan MC (14)+IPSS-M+age+sex", "IPSS-M+age+sex"), c("Kewan risk groups (5)+IPSS-M+age+sex", "IPSS-M+age+sex"),
                                         c("IWG-PM (adapted)+IPSS-M+age+sex", "IPSS-M+age+sex")))
  out <- lapply(c(5, 2), function(tau) compare_models(d, models, tau = tau, B = B, pairs = pairs)); names(out) <- c("tau5", "tau2")
  message(label, " done; B_ok=", out$tau5$metrics$B_ok[1])
  ng <- data.frame(population = label, taxonomy = names(TAX), groups_observed = sapply(TAX, function(v) length(unique(d[[v]]))),
                   model_groups = sapply(TAX, function(v) nlevels(d[[paste0("F_", v)]])))
  list(metrics = cbind(population = label, rbind(out$tau5$metrics, out$tau2$metrics)),
       diffs = rbind(cbind(population = label, tau = 5, out$tau5$diffs), cbind(population = label, tau = 2, out$tau2$diffs)),
       lrt = cbind(population = label, do.call(rbind, lr)), maps = cbind(population = label, maps), ngroups = ng)
}
pm <- x[x$WHO_v3_MDS, ]
R1 <- run_pop(pm, sprintf("Kewan, WHO 2022 MDS (n=%d)", nrow(pm)), TRUE)
R2 <- run_pop(x, sprintf("Kewan, all patients (n=%d)", nrow(x)), FALSE)
# sensitivity: patients uniquely assigned by the IWG-PM hierarchy without gene-level proxies (structural-omission rules)
ps <- pm[!is.na(pm$IWGPM_strict), ]; ps$IWGPM <- ps$IWGPM_strict
R3 <- run_pop(ps, sprintf("Kewan, WHO 2022 MDS uniquely assignable to IWG-PM without proxies (n=%d)", nrow(ps)), TRUE)
L <- list(R1, R2, R3)
write.csv(do.call(rbind, lapply(L, `[[`, "metrics")), "results/kewan/K3_model_performance.csv", row.names = FALSE)
write.csv(do.call(rbind, lapply(L, `[[`, "diffs")), "results/kewan/K4_paired_differences.csv", row.names = FALSE)
write.csv(do.call(rbind, lapply(L, `[[`, "lrt")), "results/kewan/K5_likelihood_ratio_tests.csv", row.names = FALSE)
write.csv(do.call(rbind, lapply(L, `[[`, "maps")), "results/kewan/K6_pooling_maps.csv", row.names = FALSE)
write.csv(do.call(rbind, lapply(L, `[[`, "ngroups")), "results/kewan/K6b_model_group_counts.csv", row.names = FALSE)
# median OS per group, MDS population
med <- do.call(rbind, lapply(names(TAX), function(nm) do.call(rbind, lapply(split(pm, pm[[TAX[nm]]]), function(z) { k <- survfit(Surv(OS_YEARS, OS_STATUS) ~ 1, z)
  data.frame(taxonomy = nm, group = z[[TAX[nm]]][1], n = nrow(z), deaths = sum(z$OS_STATUS), median_OS_years = unname(summary(k)$table["median"]),
             OS_5y = if (max(z$OS_YEARS) >= 5) summary(k, times = 5, extend = TRUE)$surv else NA, median_IPSSM = median(z$IPSSM_score)) }))))
write.csv(med, "results/kewan/K7_median_OS_by_group_MDS.csv", row.names = FALSE)
saveRDS(L, "results/kewan/kewan_results.rds")
writeLines(capture.output(sessionInfo()), "results/kewan/sessionInfo.txt")
cat("done\n")
