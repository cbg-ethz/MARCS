# tazi_runpop.R — model set for the MARCS vs Tazi comparison in one population (used by 03 and 03b).
# Requires compare_engine.R and splines; B taken from the caller's environment.
run_pop <- function(d, label, with_eln = TRUE) {
  pm <- pool_rare(d$MARCS, d$OS_YEARS, d$OS_STATUS); pt <- pool_rare(d$tazi16, d$OS_YEARS, d$OS_STATUS)
  d$MARCSf <- factor(pm$x); d$TAZIf <- factor(pt$x)
  d$MARCSf <- relevel(d$MARCSf, names(which.max(table(d$MARCSf)))); d$TAZIf <- relevel(d$TAZIf, names(which.max(table(d$TAZIf))))
  maps <- rbind(cbind(taxonomy = "MARCS", pm$map), cbind(taxonomy = "Tazi 2022", pt$map))
  AS <- c("ns(AGE, df = 3)", "SEXm")
  models <- list("age+sex" = AS, "MARCS+age+sex" = c("MARCSf", AS), "Tazi+age+sex" = c("TAZIf", AS), "MARCS+Tazi+age+sex" = c("MARCSf", "TAZIf", AS),
                 "MARCS alone" = "MARCSf", "Tazi alone" = "TAZIf")
  pairs <- list(c("MARCS+age+sex", "Tazi+age+sex"), c("MARCS alone", "Tazi alone"), c("MARCS+age+sex", "age+sex"), c("Tazi+age+sex", "age+sex"),
                c("MARCS+Tazi+age+sex", "Tazi+age+sex"))
  lr <- list(lrt_nested(d, AS, c("MARCSf", AS), label = "MARCS added to age+sex"), lrt_nested(d, AS, c("TAZIf", AS), label = "Tazi added to age+sex"),
             lrt_nested(d, c("TAZIf", AS), c("TAZIf", "MARCSf", AS), label = "MARCS added to Tazi+age+sex"),
             lrt_nested(d, c("MARCSf", AS), c("MARCSf", "TAZIf", AS), label = "Tazi added to MARCS+age+sex"))
  if (with_eln) {
    E <- c("ELN2022", AS)
    models <- c(models, list("ELN2022+age+sex" = E, "MARCS+ELN2022+age+sex" = c("MARCSf", E), "Tazi+ELN2022+age+sex" = c("TAZIf", E),
                             "MARCS+Tazi+ELN2022+age+sex" = c("MARCSf", "TAZIf", E)))
    pairs <- c(pairs, list(c("MARCS+ELN2022+age+sex", "Tazi+ELN2022+age+sex"), c("MARCS+ELN2022+age+sex", "ELN2022+age+sex"),
                           c("Tazi+ELN2022+age+sex", "ELN2022+age+sex"), c("MARCS+Tazi+ELN2022+age+sex", "Tazi+ELN2022+age+sex"),
                           c("MARCS+Tazi+ELN2022+age+sex", "MARCS+ELN2022+age+sex")))
    lr <- c(lr, list(lrt_nested(d, E, c("MARCSf", E), label = "MARCS added to ELN2022+age+sex"), lrt_nested(d, E, c("TAZIf", E), label = "Tazi added to ELN2022+age+sex"),
                     lrt_nested(d, c("TAZIf", E), c("TAZIf", "MARCSf", E), label = "MARCS added to Tazi+ELN2022+age+sex"),
                     lrt_nested(d, c("MARCSf", E), c("MARCSf", "TAZIf", E), label = "Tazi added to MARCS+ELN2022+age+sex")))
  }
  out <- list()
  for (tau in c(5, 2)) {
    r <- compare_models(d, models, tau = tau, B = B, pairs = pairs)
    out[[paste0("tau", tau)]] <- r
    message(label, " tau=", tau, " done; B_ok=", r$metrics$B_ok[1])
  }
  met <- rbind(cbind(population = label, out$tau5$metrics), cbind(population = label, out$tau2$metrics[, c("model", "n", "deaths", "n_params", "loglik", "C_apparent", "C_optimism", "C_corrected", "Brier_apparent", "Brier_optimism", "Brier_corrected", "IPA_apparent", "IPA_optimism", "IPA_corrected", "B_ok", "tau", "AIC")]))
  dif <- rbind(cbind(population = label, tau = 5, out$tau5$diffs), cbind(population = label, tau = 2, out$tau2$diffs))
  list(metrics = met, diffs = dif, lrt = cbind(population = label, do.call(rbind, lr)), maps = cbind(population = label, maps),
       n_groups = data.frame(population = label, MARCS_model_groups = nlevels(d$MARCSf), Tazi_model_groups = nlevels(d$TAZIf),
                             MARCS_classes_observed = length(unique(d$MARCS)), Tazi_classes_observed = length(unique(d$tazi16))))
}

