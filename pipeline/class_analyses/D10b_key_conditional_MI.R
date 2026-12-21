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
# D10b_key_conditional_MI.R — posterior MI (50 draws, same seed/draw procedure as D10) for the key-conditional models of D15:
#   IWG-PM continuous-IPSS-M set, VL/L/ML and VL/L: cause-specific AML class LRT (IPSS-M RCS + age RCS + sex) and Lunn-McNeil class x cause; D2 pooling
source(file.path(MARCS_ROOT, "pipeline/class_analyses/C0v3_setup_labels.R")); source(file.path(MARCS_ROOT, "pipeline/class_analyses/D_helpers.R"))
D <- 50; set.seed(20261106); pr <- fit9$probs; cp <- t(apply(pr, 1, cumsum)); cp[, ncol(cp)] <- 1
draws <- sapply(seq_len(D), function(i) { u <- runif(nrow(pr)); max.col((cp >= u) * 1, ties.method = "first") }); dc <- apply(draws, 2, function(k) CLUSTER_MAP9[k])
pops <- list("VL/L/ML" = c("IPSSM_Very-Low", "IPSSM_Low", "IPSSM_Moderate-Low"), "VL/L" = c("IPSSM_Very-Low", "IPSSM_Low"))
out <- list()
for (pn in names(pops)) { base <- add_splines(master[master$in_ipssm_2201 & master$ipssm_cat %in% pops[[pn]], ]); base$SEXm <- as.integer(base$SEX == "M")
  keep <- names(which(table(base$class) >= 10)); R <- c(IPSSM_S, AGE_S, "SEXm")
  fitone <- function(d) { d <- d[d$class %in% keep, ]; d$class <- relevel(droplevels(factor(d$class, levels = CLASS_LEVELS)), ref = REF_CLASS)
    c0 <- coxph(as.formula(paste("Surv(cr_time, cr_status == 1) ~", paste(R, collapse = "+"))), d); c1 <- update(c0, . ~ . + class)
    lm <- lunn_mcneil(d, R)$test; c(cs = 2 * (c1$loglik[2] - c0$loglik[2]), k = nlevels(d$class) - 1, lm = lm$interaction_chisq, n = nrow(d)) }
  h <- fitone(base); mi <- sapply(seq_len(D), function(i) { d <- base; d$class <- dc[match(d$ID, master$ID), i]; fitone(d) })
  p1 <- d2_pool(pmax(mi["cs", ], 0), h[["k"]]); p2 <- d2_pool(pmax(mi["lm", ], 0), h[["k"]])
  out[[pn]] <- data.frame(population = pn, hard_n = h[["n"]], df = h[["k"]], csAML_hard_chisq = h[["cs"]], csAML_hard_p = pchisq(h[["cs"]], h[["k"]], lower.tail = FALSE), csAML_MI_p = p1[["p"]],
                          LM_interaction_hard_chisq = h[["lm"]], LM_interaction_hard_p = pchisq(h[["lm"]], h[["k"]], lower.tail = FALSE), LM_interaction_MI_p = p2[["p"]], MI_n_range = paste(range(mi["n", ]), collapse = "-")) }
O <- bind_rows(out); write_tbl(O, "D10b_key_conditional_MI.csv"); print(O)
for (i in seq_len(nrow(O))) freeze(paste0("D10b_MI_", gsub("[^A-Za-z]", "", O$population[i])), O$csAML_MI_p[i], n = O$hard_n[i], subset = O$population[i], script = "D10b_key_conditional_MI.R",
  note = sprintf("csAML class: hard P=%s, MI P=%s; Lunn-McNeil interaction: hard P=%s, MI P=%s", fmt_p(O$csAML_hard_p[i]), fmt_p(O$csAML_MI_p[i]), fmt_p(O$LM_interaction_hard_p[i]), fmt_p(O$LM_interaction_MI_p[i])))
