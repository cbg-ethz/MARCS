#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(survival)
  library(survminer)
  library(ggplot2)
  library(ggpubr)
  library(dplyr)
})

parse_args <- function(args) {
  out <- list()
  i <- 1
  while (i <= length(args)) {
    key <- args[i]
    if (startsWith(key, "--")) {
      if (i == length(args) || startsWith(args[i + 1], "--")) {
        out[[sub("^--", "", key)]] <- TRUE
        i <- i + 1
      } else {
        out[[sub("^--", "", key)]] <- args[i + 1]
        i <- i + 2
      }
    } else {
      i <- i + 1
    }
  }
  out
}

args <- parse_args(commandArgs(trailingOnly = TRUE))
script_args <- commandArgs(trailingOnly = FALSE)
file_arg <- grep("^--file=", script_args, value = TRUE)
script_path <- if (length(file_arg) > 0) sub("^--file=", "", file_arg[1]) else NA_character_
script_dir <- if (!is.na(script_path)) dirname(normalizePath(script_path)) else getwd()

get_opt <- function(name, default = NULL) if (!is.null(args[[name]])) args[[name]] else default

repo_root <- dirname(script_dir)

cluster_rds <- get_opt("cluster_rds", file.path(repo_root, "data", "marcs_9k.rds"))
feature_matrix <- get_opt("feature_matrix", file.path(repo_root, "data", "validation", "mda_binary-mutationCovariate-matrix.txt"))
aml_data_rds <- get_opt("aml_data", file.path(repo_root, "data", "validation", "aml_data.rds"))
os_data_rds <- get_opt("os_data", file.path(repo_root, "data", "validation", "os_data.rds"))
risk_scores_rds <- get_opt("risk_scores", file.path(repo_root, "data", "validation", "risk_scores.rds"))
pfs_data <- get_opt("pfs_data", NA_character_)
outdir <- get_opt("outdir", file.path(repo_root, "outputs", "validation"))
xmax <- as.numeric(get_opt("xmax", "5"))

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(outdir, "tables"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(outdir, "figures"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(outdir, "logs"), recursive = TRUE, showWarnings = FALSE)

required_files <- c(cluster_rds, feature_matrix, aml_data_rds, os_data_rds, risk_scores_rds, file.path(script_dir, "get_classification.R"))
missing <- required_files[!file.exists(required_files)]
if (length(missing) > 0) {
  stop("Missing required files:\n", paste(missing, collapse = "\n"))
}

source(file.path(script_dir, "get_classification.R"))

get_classification_fallback <- function(cluster_results, data_classify) {
  myData <- cluster_results$data
  k_clust <- length(cluster_results$DAGs)

  if (is.vector(data_classify)) {
    data_classify <- t(as.data.frame(data_classify))
  } else {
    data_classify <- as.data.frame(data_classify)
  }

  clustercenters <- cluster_results$DAGs
  newallrelativeprobabs <- cluster_results$probs

  matrix_one <- myData
  matrix_two <- data_classify

  shared_vars <- intersect(colnames(matrix_one), colnames(matrix_two))
  missing_vars_one <- setdiff(colnames(matrix_one), colnames(matrix_two))
  if (length(missing_vars_one) > 0) {
    cat("Missing variables in cluster data:", missing_vars_one, "\n")
  }
  missing_vars_two <- setdiff(colnames(matrix_two), colnames(matrix_one))
  if (length(missing_vars_two) > 0) {
    cat("Missing variables in classification data:", missing_vars_two, "\n")
  }

  if (length(shared_vars) > 0) {
    idx1 <- match(shared_vars, colnames(matrix_one))
    idx2 <- match(shared_vars, colnames(matrix_two))
    myData <- matrix_one[, idx1, drop = FALSE]
    data_classify <- matrix_two[, idx2, drop = FALSE]
    for (ii in seq_len(k_clust)) {
      clustercenters[[ii]] <- clustercenters[[ii]][idx1, idx1, drop = FALSE]
    }
  } else {
    stop("No shared variables between cluster model and validation data.")
  }

  data_classify <- unname(data_classify)
  n_bg <- 2
  nn <- ncol(myData)
  ss2 <- NROW(data_classify)
  n <- nn - n_bg
  scoresagainstclusters <- matrix(ncol = k_clust, nrow = ss2)
  bdepar <- list(chi = 0.5, edgepf = 8)
  score_type <- if (!all(myData < 2)) "bdecat" else "bde"

  allrelativeprobabs <- newallrelativeprobabs
  coltots <- colSums(allrelativeprobabs) + bdepar$chi
  tauvec <- coltots / sum(coltots)

  parRes <- parallel::mclapply(seq_len(k_clust), function(k) {
    scorepar <- if (n_bg > 0) {
      BiDAG::scoreparameters(
        score_type, as.data.frame(myData),
        weightvector = allrelativeprobabs[, k],
        bdepar = bdepar, bgnodes = (n + 1):(n + n_bg)
      )
    } else {
      BiDAG::scoreparameters(
        score_type, as.data.frame(myData),
        weightvector = allrelativeprobabs[, k],
        bdepar = bdepar
      )
    }

    if (score_type == "bdecat") {
      BiDAG::scoreagainstDAG(
        scorepar, clustercenters[[k]],
        bdecatCvec = apply(myData, 2, function(x) length(unique(x))),
        datatoscore = data_classify
      )
    } else {
      BiDAG::scoreagainstDAG(scorepar, clustercenters[[k]], datatoscore = data_classify)
    }
  })

  for (kk in seq_len(k_clust)) scoresagainstclusters[, kk] <- parRes[[kk]]

  allrelativeprobs <- function(scores) {
    s <- scores - apply(scores, 1, max, na.rm = TRUE)
    ex <- exp(s)
    ex / rowSums(ex)
  }
  relativeprobswithtau <- function(probs, tau) {
    p <- sweep(probs, 2, tau, FUN = "*")
    p / rowSums(p)
  }
  reassignsamples <- function(probs) {
    max.col(probs, ties.method = "first")
  }

  probs_no_tau <- allrelativeprobs(scoresagainstclusters)
  probs_tau <- relativeprobswithtau(probs_no_tau, tauvec)
  membership <- reassignsamples(probs_tau)

  list(
    clustermembership = membership,
    allrelativeprobabs = probs_tau,
    shared_vars = shared_vars,
    classified_data = myData
  )
}

clean_feature_names <- function(df) {
  nm <- names(df)
  ren <- c(
    "CG_8" = "X.8",
    "CG_5" = "X.5",
    "CG_7" = "X.7",
    "CG_inv16" = "inv.16.",
    "CG_8_21" = "t.8.21.",
    "BM_Blast" = "BM_BLASTS",
    "PB_HGB" = "HB",
    "PB_PLT" = "PLT",
    "PB_WBC" = "WBC",
    "age" = "AGE",
    "sex" = "SEX"
  )
  hit <- intersect(names(ren), nm)
  names(df)[match(hit, names(df))] <- unname(ren[hit])
  df
}

to_num <- function(x) suppressWarnings(as.numeric(as.character(x)))
to_event01 <- function(x) {
  y <- to_num(x)
  ifelse(is.na(y), NA_real_, ifelse(y > 0, 1, 0))
}

norm_risk_label_main <- function(x) {
  x2 <- as.character(x)
  x2 <- trimws(x2)
  x2 <- gsub("\\s+", " ", x2)
  dplyr::case_when(
    grepl("^adverse", x2, ignore.case = TRUE) ~ "ELN2022_adverse",
    grepl("^intermediate", x2, ignore.case = TRUE) ~ "ELN2022_intermediate",
    grepl("^favorable", x2, ignore.case = TRUE) ~ "ELN2022_favorable",
    grepl("^very high", x2, ignore.case = TRUE) ~ "IPSSM_Very-High",
    grepl("^high", x2, ignore.case = TRUE) ~ "IPSSM_High",
    grepl("^moderate high", x2, ignore.case = TRUE) ~ "IPSSM_Moderate-High",
    grepl("^moderate low", x2, ignore.case = TRUE) ~ "IPSSM_Moderate-Low",
    grepl("^very low", x2, ignore.case = TRUE) ~ "IPSSM_Very-Low",
    grepl("^low", x2, ignore.case = TRUE) ~ "IPSSM_Low",
    TRUE ~ NA_character_
  )
}

safe_endpoint_df <- function(df, time_col, event_col, group_col) {
  keep <- !is.na(df[[time_col]]) &
    !is.na(df[[event_col]]) &
    !is.na(df[[group_col]]) &
    is.finite(df[[time_col]]) &
    df[[time_col]] >= 0
  out <- df[keep, , drop = FALSE]
  out <- out[out[[event_col]] %in% c(0, 1), , drop = FALSE]
  out[[group_col]] <- droplevels(as.factor(out[[group_col]]))
  out
}

load_surv_from_object <- function(obj, ids, endpoint_name = "OS") {
  if (is.list(obj) && !is.data.frame(obj) && all(c("time", "event") %in% names(obj))) {
    if (length(obj$time) != length(ids)) {
      stop(endpoint_name, ": survival vector length does not match IDs length.")
    }
    return(data.frame(ID = ids, time = to_num(obj$time), event = to_event01(obj$event), stringsAsFactors = FALSE))
  }
  if (is.data.frame(obj)) {
    id_col <- if ("UPI" %in% names(obj)) "UPI" else if ("ID" %in% names(obj)) "ID" else NULL
    time_candidates <- c("time", "TIME", paste0(endpoint_name, "_TIME"), paste0(endpoint_name, "_YEARS"), "OS", "OS_YEARS", "PFS", "PFS_YEARS", "LFS_YEARS", "AMLt_YEARS")
    event_candidates <- c("event", "EVENT", paste0(endpoint_name, "_EVENT"), paste0(endpoint_name, "_STATUS"), "OS_STATUS", "PFS_STATUS", "LFS_STATUS", "AMLt_STATUS")
    time_col <- intersect(time_candidates, names(obj))[1]
    event_col <- intersect(event_candidates, names(obj))[1]
    if (is.na(time_col) || is.na(event_col)) {
      stop(endpoint_name, ": unable to identify time/event columns in provided data frame.")
    }
    if (!is.null(id_col)) {
      return(data.frame(ID = obj[[id_col]], time = to_num(obj[[time_col]]), event = to_event01(obj[[event_col]]), stringsAsFactors = FALSE))
    }
    if (nrow(obj) != length(ids)) {
      stop(endpoint_name, ": no ID column and row count differs from IDs length.")
    }
    return(data.frame(ID = ids, time = to_num(obj[[time_col]]), event = to_event01(obj[[event_col]]), stringsAsFactors = FALSE))
  }
  stop(endpoint_name, ": unsupported survival object format.")
}

fit_model <- function(df, time_col, event_col, rhs, endpoint, cohort, model_name) {
  f <- as.formula(sprintf("Surv(%s, %s) ~ %s", time_col, event_col, rhs))
  keep <- complete.cases(model.frame(f, data = df))
  tmp <- df[keep, , drop = FALSE]
  if (nrow(tmp) < 20) {
    return(data.frame(
      endpoint = endpoint, cohort = cohort, model = model_name,
      n = nrow(tmp), events = sum(tmp[[event_col]] == 1, na.rm = TRUE),
      lr_chisq = NA_real_, lr_df = NA_real_, lr_p = NA_real_,
      cindex = NA_real_, aic = NA_real_, stringsAsFactors = FALSE
    ))
  }
  fit <- coxph(f, data = tmp, ties = "efron")
  sm <- summary(fit)
  cidx <- tryCatch(as.numeric(concordance(fit)$concordance), error = function(e) NA_real_)
  data.frame(
    endpoint = endpoint, cohort = cohort, model = model_name,
    n = nrow(tmp), events = sum(tmp[[event_col]] == 1, na.rm = TRUE),
    lr_chisq = as.numeric(sm$logtest[1]), lr_df = as.numeric(sm$logtest[2]), lr_p = as.numeric(sm$logtest[3]),
    cindex = cidx, aic = AIC(fit), stringsAsFactors = FALSE
  )
}

fit_lrt_delta <- function(df, time_col, event_col, base_rhs, ext_rhs, endpoint, cohort, label) {
  f_ext <- as.formula(sprintf("Surv(%s, %s) ~ %s", time_col, event_col, ext_rhs))
  keep <- complete.cases(model.frame(f_ext, data = df))
  tmp <- df[keep, , drop = FALSE]
  if (nrow(tmp) < 20) {
    return(data.frame(
      endpoint = endpoint, cohort = cohort, comparison = label,
      n = nrow(tmp), chisq = NA_real_, df = NA_real_, p = NA_real_,
      delta_aic = NA_real_, delta_cindex = NA_real_, stringsAsFactors = FALSE
    ))
  }
  f0 <- as.formula(sprintf("Surv(%s, %s) ~ %s", time_col, event_col, base_rhs))
  f1 <- as.formula(sprintf("Surv(%s, %s) ~ %s", time_col, event_col, ext_rhs))
  fit0 <- coxph(f0, data = tmp, ties = "efron")
  fit1 <- coxph(f1, data = tmp, ties = "efron")
  ll0 <- fit0$loglik[2]
  ll1 <- fit1$loglik[2]
  df0 <- length(coef(fit0))
  df1 <- length(coef(fit1))
  chisq <- 2 * (ll1 - ll0)
  df_diff <- df1 - df0
  pval <- ifelse(df_diff > 0, pchisq(chisq, df = df_diff, lower.tail = FALSE), NA_real_)
  c0 <- tryCatch(as.numeric(concordance(fit0)$concordance), error = function(e) NA_real_)
  c1 <- tryCatch(as.numeric(concordance(fit1)$concordance), error = function(e) NA_real_)
  data.frame(
    endpoint = endpoint, cohort = cohort, comparison = label,
    n = nrow(tmp),
    n_fit0 = fit0$n,
    n_fit1 = fit1$n,
    chisq = chisq,
    df = df_diff,
    p = pval,
    delta_aic = AIC(fit0) - AIC(fit1),
    delta_cindex = c1 - c0,
    stringsAsFactors = FALSE
  )
}

cox_model_stats <- function(df, time_col, event_col, rhs, dataset, endpoint, cohort, model_label) {
  f <- as.formula(sprintf("Surv(%s, %s) ~ %s", time_col, event_col, rhs))
  vars <- all.vars(f)
  vars <- vars[vars %in% colnames(df)]
  tmp <- df[complete.cases(df[, vars, drop = FALSE]), , drop = FALSE]
  tmp <- tmp[is.finite(tmp[[time_col]]) & tmp[[time_col]] >= 0 & tmp[[event_col]] %in% c(0, 1), , drop = FALSE]
  if (nrow(tmp) < 50 || sum(tmp[[event_col]] == 1, na.rm = TRUE) < 10) {
    return(data.frame(
      dataset = dataset, endpoint = endpoint, cohort = cohort, model = model_label,
      n = nrow(tmp), events = sum(tmp[[event_col]] == 1, na.rm = TRUE),
      logLik = NA_real_, df = NA_integer_, AIC = NA_real_, cindex = NA_real_,
      LR_chisq = NA_real_, LR_df = NA_integer_, LR_p = NA_real_,
      stringsAsFactors = FALSE
    ))
  }
  fit <- coxph(f, data = tmp, ties = "efron")
  sm <- summary(fit)
  data.frame(
    dataset = dataset,
    endpoint = endpoint,
    cohort = cohort,
    model = model_label,
    n = nrow(tmp),
    events = sum(tmp[[event_col]] == 1, na.rm = TRUE),
    logLik = as.numeric(logLik(fit)),
    df = attr(logLik(fit), "df"),
    AIC = AIC(fit),
    cindex = tryCatch(as.numeric(concordance(fit)$concordance), error = function(e) NA_real_),
    LR_chisq = as.numeric(sm$logtest[1]),
    LR_df = as.numeric(sm$logtest[2]),
    LR_p = as.numeric(sm$logtest[3]),
    stringsAsFactors = FALSE
  )
}

cox_added_value_stats <- function(df, time_col, event_col, base_rhs, ext_rhs,
                                  dataset, endpoint, cohort, comparison,
                                  base_label, ext_label) {
  f_ext <- as.formula(sprintf("Surv(%s, %s) ~ %s", time_col, event_col, ext_rhs))
  vars <- all.vars(f_ext)
  vars <- vars[vars %in% colnames(df)]
  tmp <- df[complete.cases(df[, vars, drop = FALSE]), , drop = FALSE]
  tmp <- tmp[is.finite(tmp[[time_col]]) & tmp[[time_col]] >= 0 & tmp[[event_col]] %in% c(0, 1), , drop = FALSE]
  if (nrow(tmp) < 50 || sum(tmp[[event_col]] == 1, na.rm = TRUE) < 10) {
    return(data.frame(
      dataset = dataset, endpoint = endpoint, cohort = cohort, comparison = comparison,
      base_model = base_label, extended_model = ext_label,
      n = nrow(tmp), events = sum(tmp[[event_col]] == 1, na.rm = TRUE),
      logLik_base = NA_real_, logLik_extended = NA_real_, delta_logLik = NA_real_,
      LR_chisq = NA_real_, LR_df = NA_integer_, LR_p = NA_real_,
      AIC_base = NA_real_, AIC_extended = NA_real_, delta_AIC = NA_real_,
      cindex_base = NA_real_, cindex_extended = NA_real_, delta_cindex = NA_real_,
      stringsAsFactors = FALSE
    ))
  }
  f0 <- as.formula(sprintf("Surv(%s, %s) ~ %s", time_col, event_col, base_rhs))
  f1 <- as.formula(sprintf("Surv(%s, %s) ~ %s", time_col, event_col, ext_rhs))
  fit0 <- coxph(f0, data = tmp, ties = "efron")
  fit1 <- coxph(f1, data = tmp, ties = "efron")
  ll0 <- as.numeric(logLik(fit0))
  ll1 <- as.numeric(logLik(fit1))
  df0 <- attr(logLik(fit0), "df")
  df1 <- attr(logLik(fit1), "df")
  lr <- 2 * (ll1 - ll0)
  df_diff <- df1 - df0
  c0 <- tryCatch(as.numeric(concordance(fit0)$concordance), error = function(e) NA_real_)
  c1 <- tryCatch(as.numeric(concordance(fit1)$concordance), error = function(e) NA_real_)
  data.frame(
    dataset = dataset,
    endpoint = endpoint,
    cohort = cohort,
    comparison = comparison,
    base_model = base_label,
    extended_model = ext_label,
    n = nrow(tmp),
    events = sum(tmp[[event_col]] == 1, na.rm = TRUE),
    logLik_base = ll0,
    logLik_extended = ll1,
    delta_logLik = ll1 - ll0,
    LR_chisq = lr,
    LR_df = df_diff,
    LR_p = ifelse(df_diff > 0, pchisq(lr, df = df_diff, lower.tail = FALSE), NA_real_),
    AIC_base = AIC(fit0),
    AIC_extended = AIC(fit1),
    delta_AIC = AIC(fit0) - AIC(fit1),
    cindex_base = c0,
    cindex_extended = c1,
    delta_cindex = c1 - c0,
    stringsAsFactors = FALSE
  )
}

plot_km <- function(df, time_col, event_col, group_col, title, palette, xmax = 10) {
  tmp <- safe_endpoint_df(df, time_col, event_col, group_col)
  if (nrow(tmp) < 20 || length(unique(tmp[[group_col]])) < 2 || sum(tmp[[event_col]] == 1) < 5) return(NULL)
  grp_n <- table(tmp[[group_col]])
  keep_groups <- names(grp_n)[grp_n >= 25]
  tmp <- tmp[tmp[[group_col]] %in% keep_groups, , drop = FALSE]
  if (nrow(tmp) < 20 || length(unique(tmp[[group_col]])) < 2 || sum(tmp[[event_col]] == 1) < 5) return(NULL)
  tmp$group <- droplevels(as.factor(tmp[[group_col]]))
  tmp$.time <- tmp[[time_col]]
  tmp$.event <- tmp[[event_col]]
  lev <- levels(tmp$group)
  pal <- palette[lev]
  if (any(is.na(pal))) pal[is.na(pal)] <- hcl.colors(sum(is.na(pal)), "Dark 3")
  fit <- survfit(Surv(.time, .event) ~ group, data = tmp)
  p <- ggsurvplot(
    fit, data = tmp, palette = unname(pal),
    risk.table = TRUE, pval = TRUE, conf.int = FALSE,
    xlim = c(0, xmax), break.time.by = 1,
    xlab = "Time (years)", ylab = "Survival probability",
    legend.title = "", legend.labs = lev, ggtheme = theme_light(base_size = 11),
    risk.table.y.text.col = TRUE, risk.table.y.text = FALSE, risk.table.fontsize = 4,
    title = paste0(title, " (n=", nrow(tmp), ")")
  )
  p$plot <- p$plot +
    theme(
      legend.position = "top",
      plot.title = element_text(size = 14, face = "bold"),
      axis.title = element_text(size = 12),
      axis.text = element_text(size = 10),
      legend.text = element_text(size = 9),
      legend.key.size = grid::unit(0.4, "cm")
    ) +
    guides(
      colour = guide_legend(nrow = 3, byrow = TRUE),
           linetype = guide_legend(nrow = 3, byrow = TRUE)
    )
  p$table <- p$table +
    theme(
      axis.title = element_text(size = 11),
      axis.text.x = element_text(size = 9)
    )
  existing_axis_y <- try(p$table$theme$axis.text.y, silent = TRUE)
  if (!inherits(existing_axis_y, "try-error") &&
      inherits(existing_axis_y, "element_markdown") &&
      requireNamespace("ggtext", quietly = TRUE)) {
    p$table <- p$table + theme(axis.text.y = ggtext::element_markdown(size = 9, lineheight = 0.9))
  } else {
    p$table <- p$table + theme(axis.text.y = element_text(size = 9, lineheight = 0.9))
  }
  p
}

km_panel_block <- function(km_obj) {
  if (is.null(km_obj)) return(NULL)
  ggarrange(km_obj$plot, km_obj$table, ncol = 1, heights = c(2, 1))
}

cat("Loading model and validation data...\n")
cluster_results <- readRDS(cluster_rds)
validata <- read.table(feature_matrix, header = TRUE, check.names = FALSE, sep = "")
validata <- clean_feature_names(validata)
aml_data <- readRDS(aml_data_rds)
risk_scores <- readRDS(risk_scores_rds)
os_obj <- readRDS(os_data_rds)

if (!"UPI" %in% names(aml_data)) stop("aml_data.rds must contain column UPI.")
if (nrow(validata) != nrow(aml_data)) {
  stop("Feature matrix row count (", nrow(validata), ") and aml_data rows (", nrow(aml_data), ") differ.")
}

validata$UPI <- aml_data$UPI
rownames(validata) <- validata$UPI

cat("Classifying validation samples on 9-cluster model...\n")
reclass <- tryCatch(
  get_classification(cluster_results, validata),
  error = function(e) {
    if (grepl("graphClust", conditionMessage(e), fixed = TRUE)) {
      cat("graphClust not available: using internal fallback classification.\n")
      return(get_classification_fallback(cluster_results, validata))
    }
    stop(e)
  }
)

# Main-analysis mapping:
cluster_map <- c(
  "rearrangement-defined AML",
  "low-blast myelodysplastic/CMML-like",
  "spliceosome–chromatin myelodysplasia-related",
  "U2AF1/ASXL1 dysplastic",
  "NPM1-mutant AML",
  "SF3B1-dominant low-blast MDS",
  "TP53-complex",
  "oligomutated MDS/AML",
  "RUNX1/BCOR high-blast"
)
cluster_levels <- c(
  "TP53-complex",
  "RUNX1/BCOR high-blast",
  "spliceosome–chromatin myelodysplasia-related",
  "U2AF1/ASXL1 dysplastic",
  "NPM1-mutant AML",
  "oligomutated MDS/AML",
  "rearrangement-defined AML",
  "low-blast myelodysplastic/CMML-like",
  "SF3B1-dominant low-blast MDS"
)

assign_df <- data.frame(
  UPI = aml_data$UPI,
  Dx = aml_data$Dx,
  cluster_num = as.integer(reclass$clustermembership),
  stringsAsFactors = FALSE
)
assign_df$Cluster <- factor(cluster_map[assign_df$cluster_num], levels = cluster_levels)

os_df <- load_surv_from_object(os_obj, ids = aml_data$UPI, endpoint_name = "OS")
names(os_df) <- c("UPI", "OS_time", "OS_event")

clinical <- assign_df %>%
  left_join(aml_data %>% select("UPI", "Dx", "age", "Gender"), by = c("UPI", "Dx")) %>%
  left_join(risk_scores %>% select("UPI", "risk_scores"), by = "UPI") %>%
  left_join(os_df, by = "UPI")

clinical$age <- to_num(clinical$age)
clinical$Gender <- as.factor(clinical$Gender)
clinical$Dx <- as.factor(clinical$Dx)
clinical$risk_scores <- as.factor(clinical$risk_scores)
clinical$risk_scores_main <- norm_risk_label_main(clinical$risk_scores)
clinical$OS_time_years <- clinical$OS_time / 12

clinical_aml_mds <- clinical %>% filter(.data$Dx %in% c("AML", "MDS"))

write.csv(assign_df, file.path(outdir, "tables", "validation_cluster_assignments.csv"), row.names = FALSE)

cluster_palette <- c(
  "TP53-complex" = "#2f0000",
  "RUNX1/BCOR high-blast" = "#9B2226",
  "spliceosome–chromatin myelodysplasia-related" = "#BB3E03",
  "U2AF1/ASXL1 dysplastic" = "#CA6702",
  "NPM1-mutant AML" = "#B08B57",
  "oligomutated MDS/AML" = "#EE9B00",
  "rearrangement-defined AML" = "#E9D8A6",
  "low-blast myelodysplastic/CMML-like" = "#0A9396",
  "SF3B1-dominant low-blast MDS" = "#005F73"
)
# Risk palette derived from main analysis (ELN2022 + IPSS-M colors)
risk_palette_main <- c(
  "ELN2022_adverse" = "#202020",
  "ELN2022_intermediate" = "#774411",
  "ELN2022_favorable" = "#DDAA77",
  "IPSSM_Very-High" = "#440154",
  "IPSSM_High" = "#453581",
  "IPSSM_Moderate-High" = "#34618D",
  "IPSSM_Moderate-Low" = "#24878E",
  "IPSSM_Low" = "#88CCAA",
  "IPSSM_Very-Low" = "#77CC77"
)

cat("Running OS analyses...\n")
os_models <- bind_rows(
  fit_model(clinical_aml_mds, "OS_time", "OS_event", "Cluster", "OS", "AML+MDS_only", "cluster_only"),
  fit_model(clinical_aml_mds, "OS_time", "OS_event", "risk_scores_main", "OS", "AML+MDS_only", "risk_only"),
  fit_model(clinical_aml_mds, "OS_time", "OS_event", "age + Gender + Dx", "OS", "AML+MDS_only", "clinical_base"),
  fit_model(clinical_aml_mds, "OS_time", "OS_event", "age + Gender + Dx + Cluster", "OS", "AML+MDS_only", "clinical_plus_cluster"),
  fit_model(clinical_aml_mds, "OS_time", "OS_event", "age + Gender + Dx + risk_scores_main", "OS", "AML+MDS_only", "clinical_plus_risk"),
  fit_model(clinical_aml_mds, "OS_time", "OS_event", "age + Gender + Dx + risk_scores_main + Cluster", "OS", "AML+MDS_only", "clinical_plus_risk_plus_cluster"),
  fit_model(filter(clinical_aml_mds, Dx == "AML"), "OS_time", "OS_event", "Cluster", "OS", "AML", "cluster_only"),
  fit_model(filter(clinical_aml_mds, Dx == "MDS"), "OS_time", "OS_event", "Cluster", "OS", "MDS", "cluster_only")
)

os_lrt <- bind_rows(
  fit_lrt_delta(clinical_aml_mds, "OS_time", "OS_event", "age + Gender + Dx + risk_scores_main", "age + Gender + Dx + risk_scores_main + Cluster", "OS", "AML+MDS_only", "add_cluster_over_clinical_plus_risk"),
  fit_lrt_delta(clinical_aml_mds, "OS_time", "OS_event", "age + Gender + Dx + Cluster", "age + Gender + Dx + Cluster + risk_scores_main", "OS", "AML+MDS_only", "add_risk_over_clinical_plus_cluster")
)

validation_risk_df <- clinical_aml_mds %>%
  mutate(
    RiskScoreCombined = risk_scores_main,
    Cluster = factor(as.character(Cluster), levels = cluster_levels)
  ) %>%
  filter(!is.na(RiskScoreCombined), !is.na(Cluster))

validation_model_stats <- data.frame()
validation_added_value <- data.frame()
if (nrow(validation_risk_df) > 50) {
  risk_order <- c(
    "ELN2022_adverse", "ELN2022_intermediate", "ELN2022_favorable",
    "ELN2024_adverse", "ELN2024_intermediate", "ELN2024_favorable",
    "IPSSM_Very-High", "IPSSM_High", "IPSSM_Moderate-High",
    "IPSSM_Moderate-Low", "IPSSM_Low", "IPSSM_Very-Low"
  )
  risk_order <- c(risk_order[risk_order %in% unique(validation_risk_df$RiskScoreCombined)],
                  setdiff(unique(validation_risk_df$RiskScoreCombined), risk_order))
  validation_risk_df$RiskScoreCombined <- factor(validation_risk_df$RiskScoreCombined, levels = risk_order)
  validation_model_stats <- bind_rows(
    cox_model_stats(validation_risk_df, "OS_time", "OS_event", "RiskScoreCombined",
                    "validation", "OS", "ELN2022/IPSS-M evaluable", "ELN2022/IPSS-M"),
    cox_model_stats(validation_risk_df, "OS_time", "OS_event", "Cluster",
                    "validation", "OS", "ELN2022/IPSS-M evaluable", "MARCS"),
    cox_model_stats(validation_risk_df, "OS_time", "OS_event", "RiskScoreCombined + Cluster",
                    "validation", "OS", "ELN2022/IPSS-M evaluable", "ELN2022/IPSS-M + MARCS")
  )
  validation_added_value <- bind_rows(
    cox_added_value_stats(
      validation_risk_df, "OS_time", "OS_event", "RiskScoreCombined", "RiskScoreCombined + Cluster",
      "validation", "OS", "ELN2022/IPSS-M evaluable",
      "add_MARCS_over_ELN2022_IPSSM",
      "ELN2022/IPSS-M", "ELN2022/IPSS-M + MARCS"
    ),
    cox_added_value_stats(
      validation_risk_df, "OS_time", "OS_event", "Cluster", "Cluster + RiskScoreCombined",
      "validation", "OS", "ELN2022/IPSS-M evaluable",
      "add_ELN2022_IPSSM_over_MARCS",
      "MARCS", "MARCS + ELN2022/IPSS-M"
    )
  )
}

km_os_all_cluster <- plot_km(clinical_aml_mds, "OS_time_years", "OS_event", "Cluster", "OS by MARCS classes", cluster_palette, xmax)
km_os_all_risk <- plot_km(clinical_aml_mds, "OS_time_years", "OS_event", "risk_scores_main", "OS by ELN2022/IPSS-M risk score", risk_palette_main, xmax)
km_os_aml <- plot_km(filter(clinical_aml_mds, Dx == "AML"), "OS_time_years", "OS_event", "Cluster", "OS in AML by MARCS classes", cluster_palette, xmax)
km_os_mds <- plot_km(filter(clinical_aml_mds, Dx == "MDS"), "OS_time_years", "OS_event", "Cluster", "OS in MDS by MARCS classes", cluster_palette, xmax)

if (!is.null(km_os_all_cluster)) ggsave(file.path(outdir, "figures", "KM_OS_All_9clusters.png"), ggarrange(km_os_all_cluster$plot, km_os_all_cluster$table, ncol = 1, heights = c(2, 1)), width = 10, height = 9, dpi = 220)
if (!is.null(km_os_all_risk)) ggsave(file.path(outdir, "figures", "KM_OS_All_riskScores.png"), ggarrange(km_os_all_risk$plot, km_os_all_risk$table, ncol = 1, heights = c(2, 1)), width = 10, height = 9, dpi = 220)
if (!is.null(km_os_aml)) ggsave(file.path(outdir, "figures", "KM_OS_AML_9clusters.png"), ggarrange(km_os_aml$plot, km_os_aml$table, ncol = 1, heights = c(2, 1)), width = 10, height = 9, dpi = 220)
if (!is.null(km_os_mds)) ggsave(file.path(outdir, "figures", "KM_OS_MDS_9clusters.png"), ggarrange(km_os_mds$plot, km_os_mds$table, ncol = 1, heights = c(2, 1)), width = 10, height = 9, dpi = 220)

if (!is.null(km_os_all_cluster) && !is.null(km_os_all_risk) && !is.null(km_os_aml) && !is.null(km_os_mds)) {
  os_a <- km_panel_block(km_os_all_cluster)
  os_b <- km_panel_block(km_os_all_risk)
  os_c <- km_panel_block(km_os_aml)
  os_d <- km_panel_block(km_os_mds)
  os_panel <- ggarrange(
    os_a, os_b, os_c, os_d,
    nrow = 2, ncol = 2,
    labels = c("a", "b", "c", "d")
  )
  ggsave(file.path(outdir, "figures", "Validation_OS_panel.pdf"), os_panel, width = 16, height = 14)
  ggsave(file.path(outdir, "figures", "Validation_OS_panel.png"), os_panel, width = 16, height = 14, dpi = 320, bg = "white")
}

pfs_models <- data.frame()
pfs_lrt <- data.frame()
pfs_note <- "No PFS file provided. PFS analysis skipped."

if (!is.na(pfs_data) && nzchar(pfs_data) && file.exists(pfs_data)) {
  cat("Running PFS analyses...\n")
  pfs_obj <- if (grepl("\\.rds$", pfs_data, ignore.case = TRUE)) {
    readRDS(pfs_data)
  } else if (grepl("\\.csv$", pfs_data, ignore.case = TRUE)) {
    read.csv(pfs_data, check.names = FALSE, stringsAsFactors = FALSE)
  } else {
    read.delim(pfs_data, check.names = FALSE, stringsAsFactors = FALSE)
  }
  pfs_df <- load_surv_from_object(pfs_obj, ids = aml_data$UPI, endpoint_name = "PFS")
  names(pfs_df) <- c("UPI", "PFS_time", "PFS_event")
  clinical_pfs <- clinical_aml_mds %>% left_join(pfs_df, by = "UPI")
  pfs_scale <- ifelse(stats::median(clinical_pfs$PFS_time, na.rm = TRUE) > 20, 12, 1)
  clinical_pfs$PFS_time_years <- clinical_pfs$PFS_time / pfs_scale

  pfs_models <- bind_rows(
    fit_model(clinical_pfs, "PFS_time", "PFS_event", "Cluster", "PFS", "AML+MDS_only", "cluster_only"),
    fit_model(clinical_pfs, "PFS_time", "PFS_event", "risk_scores_main", "PFS", "AML+MDS_only", "risk_only"),
    fit_model(clinical_pfs, "PFS_time", "PFS_event", "age + Gender + Dx", "PFS", "AML+MDS_only", "clinical_base"),
    fit_model(clinical_pfs, "PFS_time", "PFS_event", "age + Gender + Dx + Cluster", "PFS", "AML+MDS_only", "clinical_plus_cluster"),
    fit_model(clinical_pfs, "PFS_time", "PFS_event", "age + Gender + Dx + risk_scores_main", "PFS", "AML+MDS_only", "clinical_plus_risk"),
    fit_model(clinical_pfs, "PFS_time", "PFS_event", "age + Gender + Dx + risk_scores_main + Cluster", "PFS", "AML+MDS_only", "clinical_plus_risk_plus_cluster"),
    fit_model(filter(clinical_pfs, Dx == "AML"), "PFS_time", "PFS_event", "Cluster", "PFS", "AML", "cluster_only"),
    fit_model(filter(clinical_pfs, Dx == "MDS"), "PFS_time", "PFS_event", "Cluster", "PFS", "MDS", "cluster_only")
  )

  pfs_lrt <- bind_rows(
    fit_lrt_delta(clinical_pfs, "PFS_time", "PFS_event", "age + Gender + Dx + risk_scores_main", "age + Gender + Dx + risk_scores_main + Cluster", "PFS", "AML+MDS_only", "add_cluster_over_clinical_plus_risk"),
    fit_lrt_delta(clinical_pfs, "PFS_time", "PFS_event", "age + Gender + Dx + Cluster", "age + Gender + Dx + Cluster + risk_scores_main", "PFS", "AML+MDS_only", "add_risk_over_clinical_plus_cluster")
  )

  km_pfs_all_cluster <- plot_km(clinical_pfs, "PFS_time_years", "PFS_event", "Cluster", "PFS by MARCS 9 classes", cluster_palette, xmax)
  km_pfs_all_risk <- plot_km(clinical_pfs, "PFS_time_years", "PFS_event", "risk_scores_main", "PFS by risk_scores", risk_palette_main, xmax)
  km_pfs_aml <- plot_km(filter(clinical_pfs, Dx == "AML"), "PFS_time_years", "PFS_event", "Cluster", "PFS in AML (MARCS 9 classes)", cluster_palette, xmax)
  km_pfs_mds <- plot_km(filter(clinical_pfs, Dx == "MDS"), "PFS_time_years", "PFS_event", "Cluster", "PFS in MDS (MARCS 9 classes)", cluster_palette, xmax)

  if (!is.null(km_pfs_all_cluster)) ggsave(file.path(outdir, "figures", "KM_PFS_All_9clusters.png"), ggarrange(km_pfs_all_cluster$plot, km_pfs_all_cluster$table, ncol = 1, heights = c(2, 1)), width = 10, height = 9, dpi = 220)
  if (!is.null(km_pfs_all_risk)) ggsave(file.path(outdir, "figures", "KM_PFS_All_riskScores.png"), ggarrange(km_pfs_all_risk$plot, km_pfs_all_risk$table, ncol = 1, heights = c(2, 1)), width = 10, height = 9, dpi = 220)
  if (!is.null(km_pfs_aml)) ggsave(file.path(outdir, "figures", "KM_PFS_AML_9clusters.png"), ggarrange(km_pfs_aml$plot, km_pfs_aml$table, ncol = 1, heights = c(2, 1)), width = 10, height = 9, dpi = 220)
  if (!is.null(km_pfs_mds)) ggsave(file.path(outdir, "figures", "KM_PFS_MDS_9clusters.png"), ggarrange(km_pfs_mds$plot, km_pfs_mds$table, ncol = 1, heights = c(2, 1)), width = 10, height = 9, dpi = 220)

  if (!is.null(km_pfs_all_cluster) && !is.null(km_pfs_all_risk) && !is.null(km_pfs_aml) && !is.null(km_pfs_mds)) {
    pfs_a <- km_panel_block(km_pfs_all_cluster)
    pfs_b <- km_panel_block(km_pfs_all_risk)
    pfs_c <- km_panel_block(km_pfs_aml)
    pfs_d <- km_panel_block(km_pfs_mds)
    pfs_panel <- ggarrange(
      pfs_a, pfs_b, pfs_c, pfs_d,
      nrow = 2, ncol = 2,
      labels = c("a", "b", "c", "d")
    )
    ggsave(file.path(outdir, "figures", "Validation_PFS_panel.pdf"), pfs_panel, width = 16, height = 14)
  }
  pfs_note <- paste0("PFS file loaded: ", normalizePath(pfs_data))
}

all_models <- bind_rows(os_models, pfs_models)
all_lrt <- bind_rows(os_lrt, pfs_lrt)

write.csv(all_models, file.path(outdir, "tables", "validation_model_stats.csv"), row.names = FALSE)
write.csv(all_lrt, file.path(outdir, "tables", "validation_added_value_lrt.csv"), row.names = FALSE)
if (nrow(validation_model_stats) > 0) {
  write.csv(validation_model_stats, file.path(outdir, "tables", "validation_risk_marcs_model_stats_OS.csv"), row.names = FALSE)
}
if (nrow(validation_added_value) > 0) {
  write.csv(validation_added_value, file.path(outdir, "tables", "validation_added_value_risk_marcs_OS.csv"), row.names = FALSE)
}

report <- c(
  "MARCS 9-cluster external validation",
  paste0("Generated: ", Sys.time()),
  "",
  "Inputs:",
  paste0("cluster_rds: ", normalizePath(cluster_rds)),
  paste0("feature_matrix: ", normalizePath(feature_matrix)),
  paste0("aml_data: ", normalizePath(aml_data_rds)),
  paste0("os_data: ", normalizePath(os_data_rds)),
  paste0("risk_scores: ", normalizePath(risk_scores_rds)),
  paste0("pfs: ", ifelse(is.na(pfs_data) || !nzchar(pfs_data), "not provided", normalizePath(pfs_data, mustWork = FALSE))),
  "",
  paste0("N validation samples: ", nrow(assign_df)),
  paste0("N AML/MDS subset (as in legacy validation.R): ", nrow(clinical_aml_mds)),
  paste0("Shared vars used for classification: ", length(reclass$shared_vars)),
  "Validation risk-score input contains ELN2022 and IPSS-M categories; ELN2024 was not available in this external validation file.",
  paste0("PFS status: ", pfs_note),
  "",
  "Cluster counts:"
)
report <- c(report, capture.output(print(table(assign_df$Cluster))))
report <- c(report, "", "Model stats:")
report <- c(report, capture.output(print(all_models, row.names = FALSE)))
report <- c(report, "", "Added-value LRT:")
report <- c(report, capture.output(print(all_lrt, row.names = FALSE)))
if (nrow(validation_model_stats) > 0) {
  report <- c(report, "", "Risk-score/MARCS model stats:")
  report <- c(report, capture.output(print(validation_model_stats, row.names = FALSE)))
}
if (nrow(validation_added_value) > 0) {
  report <- c(report, "", "Risk-score/MARCS added value:")
  report <- c(report, capture.output(print(validation_added_value, row.names = FALSE)))
}

writeLines(report, file.path(outdir, "logs", "validation_report.txt"))

cat("Done. Output written to:\n", normalizePath(outdir), "\n", sep = "")
