#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(optparse)
  library(dplyr)
  library(readr)
  library(stringr)
  library(tidyr)
  library(ggplot2)
  library(survival)
})

# Shared figure style
FIG_BASE_SIZE <- 11
FIG_TITLE_SIZE <- 12
FIG_AXIS_TITLE_SIZE <- 10
FIG_AXIS_TEXT_SIZE <- 9
FIG_LEGEND_TITLE_SIZE <- 9
FIG_LEGEND_TEXT_SIZE <- 7
FIG_RISKTABLE_TEXT_SIZE <- 7
FIG_PANEL_LABEL_SIZE <- 16

theme_marcs <- function(base_size = FIG_BASE_SIZE) {
  theme_light(base_size = base_size) +
    theme(
      plot.title = element_text(size = FIG_TITLE_SIZE, face = "bold"),
      axis.title = element_text(size = FIG_AXIS_TITLE_SIZE),
      axis.text = element_text(size = FIG_AXIS_TEXT_SIZE),
      legend.title = element_text(size = FIG_LEGEND_TITLE_SIZE),
      legend.text = element_text(size = FIG_LEGEND_TEXT_SIZE),
      plot.margin = margin(5, 5, 5, 5)
    )
}

theme_marcs_minimal <- function(base_size = FIG_BASE_SIZE) {
  theme_minimal(base_size = base_size) +
    theme(
      plot.title = element_text(size = FIG_TITLE_SIZE, face = "bold"),
      axis.title = element_text(size = FIG_AXIS_TITLE_SIZE),
      axis.text = element_text(size = FIG_AXIS_TEXT_SIZE),
      legend.title = element_text(size = FIG_LEGEND_TITLE_SIZE),
      legend.text = element_text(size = FIG_LEGEND_TEXT_SIZE),
      plot.margin = margin(5, 5, 5, 5)
    )
}

# ---------------------------
# Helpers
# ---------------------------
as01 <- function(x) {
  if (is.factor(x)) x <- as.character(x)
  if (is.logical(x)) return(as.integer(x))
  if (is.character(x)) {
    x <- stringr::str_trim(x)
    x[x %in% c("", "NA", "N/A", "na", "n/a", "NULL", "null")] <- NA_character_
    x <- dplyr::case_when(
      x %in% c("TRUE","T","true","t","Yes","YES","yes","Y","y") ~ "1",
      x %in% c("FALSE","F","false","f","No","NO","no","N","n") ~ "0",
      TRUE ~ x
    )
  }
  suppressWarnings(as.integer(x))
}
as01_0 <- function(x) {
  y <- as01(x)
  y[is.na(y)] <- 0L
  y
}
trim_chr <- function(x) {
  x <- as.character(x)
  x <- stringr::str_trim(x)
  x[x %in% c("", "NA", "N/A", "na", "n/a", "NULL", "null")] <- NA_character_
  x
}
col_or0 <- function(df, colname) {
  if (colname %in% colnames(df)) return(df[[colname]])
  col2 <- make.names(colname)
  if (col2 %in% colnames(df)) return(df[[col2]])
  clean <- function(x) gsub("[^A-Za-z0-9]+", "", x)
  cand <- colnames(df)[clean(colnames(df)) == clean(colname)]
  if (length(cand) > 0) return(df[[cand[1]]])
  rep(0L, nrow(df))
}
col_orNA_real <- function(df, colname) {
  if (!colname %in% colnames(df)) return(rep(NA_real_, nrow(df)))
  as.numeric(df[[colname]])
}
col_orNA_chr <- function(df, colname) {
  if (!colname %in% colnames(df)) return(rep(NA_character_, nrow(df)))
  as.character(df[[colname]])
}
col_first <- function(df, cols) {
  for (cname in cols) {
    if (cname %in% colnames(df)) return(df[[cname]])
  }
  rep(NA, nrow(df))
}
get01 <- function(df, colname) {
  as01(col_or0(df, colname))
}

normalize_membership <- function(x, k = 9) {
  if (is.factor(x)) x <- as.character(x)
  # numeric labels?
  xn <- suppressWarnings(as.integer(x))
  if (all(!is.na(xn))) return(xn)
  # letters A..I
  if (all(x %in% LETTERS[1:k])) return(match(x, LETTERS[1:k]))
  # cluster labels -> numeric index via cluster_map9
  if (exists("cluster_map9")) {
    if (all(x %in% cluster_map9)) return(match(x, cluster_map9))
    if (exists("cluster_levels9") && all(x %in% cluster_levels9)) return(match(x, cluster_map9))
  }
  # Use the observed order when labels cannot be mapped directly.
  as.integer(factor(x))
}

norm_eln_label <- function(x, prefix) {
  x2 <- tolower(as.character(x))
  x2 <- stringr::str_replace_all(x2, "_", " ")
  x2 <- stringr::str_replace_all(x2, "-", " ")
  x2 <- stringr::str_replace_all(x2, "\\s+", " ")
  x2 <- stringr::str_trim(x2)
  dplyr::case_when(
    stringr::str_detect(x2, "adverse") ~ paste0(prefix, "_adverse"),
    stringr::str_detect(x2, "favou?rable") ~ paste0(prefix, "_favorable"),
    stringr::str_detect(x2, "intermediate") ~ paste0(prefix, "_intermediate"),
    TRUE ~ as.character(x)
  )
}

norm_ipssm_label <- function(x) {
  x2 <- tolower(as.character(x))
  x2 <- stringr::str_replace_all(x2, "_", " ")
  x2 <- stringr::str_replace_all(x2, "-", " ")
  x2 <- stringr::str_replace_all(x2, "\\s+", " ")
  x2 <- stringr::str_trim(x2)
  dplyr::case_when(
    is.na(x2) | x2 %in% c("", "na", "n/a", "null") ~ NA_character_,
    stringr::str_detect(x2, "very low") ~ "IPSSM_Very-Low",
    stringr::str_detect(x2, "moderate low") ~ "IPSSM_Moderate-Low",
    stringr::str_detect(x2, "moderate high") ~ "IPSSM_Moderate-High",
    stringr::str_detect(x2, "very high") ~ "IPSSM_Very-High",
    stringr::str_detect(x2, "high") ~ "IPSSM_High",
    stringr::str_detect(x2, "low") ~ "IPSSM_Low",
    TRUE ~ as.character(x)
  )
}

coalesce_cols <- function(df, cols, default = NA) {
  present <- cols[cols %in% colnames(df)]
  if (length(present) == 0) return(rep(default, nrow(df)))
  vals <- lapply(present, function(cn) df[[cn]])
  out <- vals[[1]]
  if (is.factor(out)) out <- as.character(out)
  if (length(vals) > 1) {
    for (v in vals[-1]) {
      if (is.factor(v)) v <- as.character(v)
      if (!identical(typeof(out), typeof(v))) {
        out <- as.character(out)
        v <- as.character(v)
      }
      miss <- is.na(out)
      if (is.character(out)) miss <- miss | out == ""
      out[miss] <- v[miss]
    }
  }
  out
}

get_feature_cols <- function(dat, cluster_results = NULL) {
  if (!is.null(cluster_results) && !is.null(cluster_results$data)) {
    return(colnames(cluster_results$data))
  }
  exclude <- c("ID","OS","OS_STATUS","PFS_YEARS","PFS_STATUS","LFS_YEARS","LFS_STATUS",
               "IPSSM","IPSSM_SCORE","IPSSM_risk","IPSSM_score","IPSSM_risk_clin","IPSSM_score_clin",
               "ELN2022_IPSSM","ELN2022_proxy","ELN2024LI_proxy","ELN2022_plot","ELN2024_plot",
               "WHO_2016","WHO_2022","WHO_2022_input","WHO_2022_final","ICC","ICC_input","ICC_final",
               "Cluster","ClusterNum","ClusterPlot","ClusterPlotFig1","ClassFamily","cohort",
               "BM_BLASTS_PCT","BM_BLASTS_SOURCE",
               "OS_time","OS_event","time","status","overall_survival","followup","surv","death",
               "PFS_time","PFS_event")
  setdiff(colnames(dat), exclude)
}

classify_feature_type <- function(feat) {
  genes <- c("ASXL1","BCOR","CBL","CUX1","DNMT3A","ETV6","EZH2","GATA2","GNAS","IDH1","JAK2","KIT","KRAS","MPL","NF1","NPM1",
             "PHF6","PTPN11","RAD21","RUNX1","SF3B1","SRSF2","STAG2","TET2","TP53","U2AF1","WT1","ZRSR2","IDH2","NRAS","CEBPA","FLT3")
  if (feat %in% genes) return("gene")
  if (stringr::str_detect(feat, "^\\+") || stringr::str_detect(feat, "^\\-") ||
      stringr::str_detect(feat, "^inv") || stringr::str_detect(feat, "^t\\(") ||
      stringr::str_detect(feat, "complex")) return("cyto")
  if (feat %in% c("HB","PLT","WBC","BM_BLASTS","BM_BLASTS_PCT","AGE","SEX")) return("clinical")
  "other"
}

build_feature_inventory <- function(feat_cols) {
  data.frame(
    feature = feat_cols,
    type = vapply(feat_cols, classify_feature_type, character(1)),
    used_for = "clustering",
    stringsAsFactors = FALSE
  )
}

infer_cohort <- function(df, cohort_col = "", from_id = TRUE) {
  if (nzchar(cohort_col) && cohort_col %in% colnames(df)) {
    return(list(name = cohort_col, values = as.character(df[[cohort_col]])))
  }
  cand <- intersect(c("cohort","study","source","series","dataset","panel"), tolower(colnames(df)))
  if (length(cand) > 0) {
    cname <- colnames(df)[match(cand[1], tolower(colnames(df)))]
    return(list(name = cname, values = as.character(df[[cname]])))
  }
  if (from_id && "ID" %in% colnames(df)) {
    prefix <- sub("([_\\-\\.]|\\s).*", "", as.character(df$ID))
    return(list(name = "cohort_inferred", values = prefix))
  }
  NULL
}

assign_treatment_external <- function(df, workdir = ".") {
  if (!"ID" %in% colnames(df)) return(df)
  out <- df
  if (!"Treatment3" %in% colnames(out)) out$Treatment3 <- NA_integer_

  tazi_file <- file.path(workdir, "Tazi_NCRIUK_AML.csv")
  bernard_file <- file.path(workdir, "Bernard_IWG-PM_MDS.csv")
  ncri_int_file <- file.path(workdir, "list_intensively_treated.rds")
  ncri_excl_file <- file.path(workdir, "list_patients_to_exclude.rds")

  eligible <- rep(TRUE, nrow(out))
  eligible <- eligible & !grepl("CCF", out$ID)
  if (file.exists(ncri_excl_file)) {
    ncri_excl <- try(readRDS(ncri_excl_file), silent = TRUE)
    if (!inherits(ncri_excl, "try-error")) eligible <- eligible & !(out$ID %in% ncri_excl)
  }

  current <- suppressWarnings(as.integer(out$Treatment3))
  current[eligible & grepl("^PD", out$ID)] <- 2L

  if (file.exists(ncri_int_file)) {
    ncri_int <- try(readRDS(ncri_int_file), silent = TRUE)
    if (!inherits(ncri_int, "try-error")) {
      current[eligible & out$ID %in% ncri_int] <- 2L
    }
  }

  if (file.exists(tazi_file)) {
    tazi <- try(read.csv(tazi_file, stringsAsFactors = FALSE), silent = TRUE)
    if (!inherits(tazi, "try-error") && "ID" %in% colnames(tazi)) {
      idx <- eligible & out$ID %in% tazi$ID & is.na(current)
      current[idx] <- 1L
    }
  }

  if (file.exists(bernard_file)) {
    bernard <- try(read.csv(bernard_file, stringsAsFactors = FALSE), silent = TRUE)
    if (!inherits(bernard, "try-error") && "ID" %in% colnames(bernard)) {
      bernard <- bernard[!duplicated(bernard$ID), , drop = FALSE]
      b_idx <- match(out$ID, bernard$ID)
      bdat <- bernard[b_idx, , drop = FALSE]
      intensive <- eligible &
        ((!is.na(bdat$chemotherapy) & bdat$chemotherapy == 1) |
           (!is.na(bdat$transplant) & bdat$transplant == 1))
      nonint <- eligible &
        (!is.na(bdat$hma) & bdat$hma == 1) &
        (is.na(bdat$lenalidomid) | bdat$lenalidomid == 0) &
        (is.na(bdat$chemotherapy) | bdat$chemotherapy == 0) &
        (is.na(bdat$transplant) | bdat$transplant == 0)
      untreated <- eligible &
        (!is.na(bdat$hma) & bdat$hma == 0) &
        (is.na(bdat$lenalidomid) | bdat$lenalidomid == 0) &
        (is.na(bdat$chemotherapy) | bdat$chemotherapy == 0) &
        (is.na(bdat$transplant) | bdat$transplant == 0)
      current[intensive] <- 2L
      current[nonint] <- 1L
      current[untreated] <- 0L
    }
  }

  out$Treatment3 <- current
  out$TreatmentGroup <- factor(out$Treatment3, levels = c(2, 1, 0),
                               labels = c("Intensive", "Non-Intensive", "Untreated"))
  out
}

apply_eln_treatment_rules <- function(df) {
  out <- df
  eln_eligible <- if ("ELN_risk_eligible" %in% colnames(out)) {
    !is.na(out$ELN_risk_eligible) & out$ELN_risk_eligible
  } else {
    !is.na(out$is_AML_flag) & out$is_AML_flag
  }
  if (!"ELN2022_plot" %in% colnames(out) && "ELN2022_proxy" %in% colnames(out)) {
    out$ELN2022_plot <- norm_eln_label(out$ELN2022_proxy, "ELN2022")
  } else if ("ELN2022_plot" %in% colnames(out)) {
    out$ELN2022_plot <- norm_eln_label(out$ELN2022_plot, "ELN2022")
  }
  if (!"ELN2024_plot" %in% colnames(out) && "ELN2024LI_proxy" %in% colnames(out)) {
    out$ELN2024_plot <- norm_eln_label(out$ELN2024LI_proxy, "ELN2024")
  } else if ("ELN2024_plot" %in% colnames(out)) {
    out$ELN2024_plot <- norm_eln_label(out$ELN2024_plot, "ELN2024")
  }
  if (!"TreatmentGroup" %in% colnames(out)) {
    out$TreatmentGroup <- factor(NA_character_, levels = c("Intensive", "Non-Intensive", "Untreated"))
  }
  out$Use_ELN2024 <- !is.na(out$TreatmentGroup) &
    out$TreatmentGroup == "Non-Intensive" &
    eln_eligible &
    !is.na(out$ELN2024LI_proxy)
  out$Use_ELN2022 <- eln_eligible & !out$Use_ELN2024 & !is.na(out$ELN2022_proxy)
  out$AML_guideline_proxy <- ifelse(out$Use_ELN2024, out$ELN2024LI_proxy,
                                    ifelse(out$Use_ELN2022, out$ELN2022_proxy, NA_character_))
  out$AML_guideline_plot <- ifelse(out$Use_ELN2024, out$ELN2024_plot,
                                   ifelse(out$Use_ELN2022, out$ELN2022_plot, NA_character_))
  if ("ELN2022_IPSSM" %in% colnames(out)) {
    out$RiskStrat_plot <- out$ELN2022_IPSSM
    aml_idx <- eln_eligible
    out$RiskStrat_plot[aml_idx & out$Use_ELN2024] <- out$ELN2024_plot[aml_idx & out$Use_ELN2024]
    out$RiskStrat_plot[aml_idx & out$Use_ELN2022] <- out$ELN2022_plot[aml_idx & out$Use_ELN2022]
  }
  out$RiskModelSource <- dplyr::case_when(
    !is.na(out$RiskStrat_plot) & out$RiskStrat_plot != "IPSSM_NA" & grepl("^IPSSM_", out$RiskStrat_plot) ~ "IPSSM",
    !is.na(out$Use_ELN2024) & out$Use_ELN2024 ~ "ELN2024",
    !is.na(out$Use_ELN2022) & out$Use_ELN2022 ~ "ELN2022",
    TRUE ~ NA_character_
  )
  out
}

save_plot_all <- function(plot, path_base, width_in, height_in) {
  # Handle base R recordedplot objects
  if (inherits(plot, "recordedplot")) {
    save_base_plot_all(path_base, width_in, height_in, function() {
      replayPlot(plot)
    })
    return(invisible(NULL))
  }
  ggsave(filename = paste0(path_base, ".tiff"), plot = plot, device = "tiff",
         dpi = 600, width = width_in, height = height_in, units = "in",
         compression = "lzw", bg = "white")
  ggsave(filename = paste0(path_base, ".png"), plot = plot, device = "png",
         dpi = 600, width = width_in, height = height_in, units = "in", bg = "white")
  ggsave(filename = paste0(path_base, ".pdf"), plot = plot, device = "pdf",
         width = width_in, height = height_in, units = "in")
  ggsave(filename = paste0(path_base, ".ps"), plot = plot, device = "ps",
         width = width_in, height = height_in, units = "in")
}

save_base_plot_all <- function(path_base, width_in, height_in, plot_fun) {
  tiff(paste0(path_base, ".tiff"), width = width_in, height = height_in, units = "in", res = 600, compression = "none")
  plot_fun()
  dev.off()
  png(paste0(path_base, ".png"), width = width_in, height = height_in, units = "in", res = 600, type = "cairo-png")
  plot_fun()
  dev.off()
  pdf(paste0(path_base, ".pdf"), width = width_in, height = height_in)
  plot_fun()
  dev.off()
  postscript(paste0(path_base, ".ps"), width = width_in, height = height_in, onefile = FALSE, horizontal = FALSE, paper = "special")
  plot_fun()
  dev.off()
}

map_palette_to_strata <- function(pal, strata_vals) {
  strata_vals <- unique(as.character(strata_vals))
  stripped <- sub("^[^=]+=", "", strata_vals)
  out <- pal[stripped]
  names(out) <- strata_vals
  if (any(is.na(out))) {
    miss <- which(is.na(out))
    out[miss] <- scales::hue_pal()(length(miss))
  }
  out
}

wrap_cluster_label <- function(x, width = 26) {
  stringr::str_wrap(as.character(x), width = width)
}

pretty_risk_label <- function(x) {
  out <- as.character(x)
  out <- stringr::str_replace(out, "^ELN2022_", "")
  out <- stringr::str_replace(out, "^ELN2024_", "")
  out <- stringr::str_replace(out, "^IPSSM_", "")
  out <- stringr::str_replace_all(out, "-", " ")
  out <- stringr::str_to_sentence(out)
  out <- stringr::str_replace_all(out, "Na$", "Not available")
  out
}

make_fourway_sankey_counts <- function(df, cluster_col = "ClusterPlot") {
  cluster_values <- as.character(df[[cluster_col]])
  dplyr::bind_rows(
    data.frame(model = "IPSSM", risk_group = as.character(df$IPSSM_risk_plot), marcs = cluster_values, stringsAsFactors = FALSE),
    data.frame(model = "ELN2024", risk_group = as.character(df$ELN2024_plot), marcs = cluster_values, stringsAsFactors = FALSE),
    data.frame(model = "ELN2022", risk_group = as.character(df$ELN2022_plot), marcs = cluster_values, stringsAsFactors = FALSE)
  ) %>%
    filter(!is.na(risk_group), !is.na(marcs), risk_group != "", marcs != "") %>%
    count(model, risk_group, marcs, name = "n")
}

bezier_points <- function(p0, p1, p2, p3, n = 40) {
  t <- seq(0, 1, length.out = n)
  x <- (1 - t)^3 * p0[1] + 3 * (1 - t)^2 * t * p1[1] + 3 * (1 - t) * t^2 * p2[1] + t^3 * p3[1]
  y <- (1 - t)^3 * p0[2] + 3 * (1 - t)^2 * t * p1[2] + 3 * (1 - t) * t^2 * p2[2] + t^3 * p3[2]
  data.frame(x = x, y = y)
}

draw_fourway_sankey <- function(counts, cluster_palette, cluster_levels, risk_palette,
                                total_patients = NULL, target_stack = c("overlap", "sum"),
                                source_scale = c("within_model", "absolute"),
                                caption = NULL, newpage = TRUE,
                                source_node_factor = 1.25,
                                source_label_factor = 1.00,
                                marcs_label_factor = 1.00,
                                eln2024_gap_min = 0,
                                target_x = c(0.78, 0.96),
                                target_y = c(0.11, 0.89)) {
  target_stack <- match.arg(target_stack)
  source_scale <- match.arg(source_scale)
  if (nrow(counts) == 0) {
    if (isTRUE(newpage)) grid::grid.newpage()
    grid::grid.text("No Sankey data available", gp = grid::gpar(fontsize = 14))
    return(invisible(NULL))
  }

  order_present <- function(values, desired) {
    values <- unique(as.character(values))
    c(desired[desired %in% values], setdiff(values, desired))
  }
  risk_orders <- list(
    IPSSM = c("IPSSM_Very-High", "IPSSM_High", "IPSSM_Moderate-High",
              "IPSSM_Moderate-Low", "IPSSM_Low", "IPSSM_Very-Low", "IPSSM_Not available"),
    ELN2024 = c("ELN2024_adverse", "ELN2024_intermediate", "ELN2024_favorable"),
    ELN2022 = c("ELN2022_adverse", "ELN2022_intermediate", "ELN2022_favorable")
  )
  risk_rank <- function(model, risk) {
    desired <- risk_orders[[as.character(model)]]
    hit <- match(as.character(risk), desired)
    ifelse(is.na(hit), length(desired) + match(as.character(risk), sort(unique(as.character(risk)))), hit)
  }
  expand_interval <- function(lo, hi, factor, anchor = c("center", "lower", "upper")) {
    anchor <- match.arg(anchor)
    span <- (hi - lo) * factor
    if (anchor == "lower") return(c(lo, lo + span))
    if (anchor == "upper") return(c(hi - span, hi))
    mid <- (lo + hi) / 2
    c(mid - span / 2, mid + span / 2)
  }

  source_totals <- counts %>%
    group_by(model, risk_group) %>%
    summarise(node_n = sum(n), .groups = "drop")
  model_totals <- source_totals %>%
    group_by(model) %>%
    summarise(model_n = sum(node_n), .groups = "drop")
  max_model_n <- max(model_totals$model_n, na.rm = TRUE)
  source_extent_scale <- function(model) {
    if (source_scale == "within_model") return(1)
    out <- model_totals$model_n[match(model, model_totals$model)]
    if (length(out) == 0 || is.na(out) || is.na(max_model_n) || max_model_n <= 0) return(1)
    out / max_model_n
  }

  make_vertical_nodes <- function(model, x0, x1, y0, y1, side) {
    d <- source_totals %>% filter(.data$model == .env$model)
    d$risk_group <- factor(d$risk_group, levels = order_present(d$risk_group, risk_orders[[model]]))
    d <- d %>% arrange(risk_group)
    gap <- 0.008
    y_mid <- (y0 + y1) / 2
    y_span <- (y1 - y0) * source_extent_scale(model)
    y0 <- y_mid - y_span / 2
    y1 <- y_mid + y_span / 2
    gap <- gap * source_extent_scale(model)
    available <- (y1 - y0) - gap * max(nrow(d) - 1, 0)
    h <- d$node_n / sum(d$node_n) * available
    top_cursor <- y1
    y1s <- numeric(nrow(d))
    y0s <- numeric(nrow(d))
    for (i in seq_len(nrow(d))) {
      y1s[i] <- top_cursor
      y0s[i] <- top_cursor - h[i]
      top_cursor <- y0s[i] - gap
    }
    d$x0 <- x0; d$x1 <- x1; d$y0 <- y0s; d$y1 <- y1s; d$side <- side
    d
  }

  make_horizontal_nodes <- function(model, x0, x1, y0, y1, side) {
    d <- source_totals %>% filter(.data$model == .env$model)
    d$risk_group <- factor(d$risk_group, levels = order_present(d$risk_group, risk_orders[[model]]))
    d <- d %>% arrange(risk_group)
    gap_base <- 0.008 * source_extent_scale(model)
    x_mid <- (x0 + x1) / 2
    x_span <- (x1 - x0) * source_extent_scale(model)
    gap <- gap_base
    if (model == "ELN2024" && eln2024_gap_min > 0) {
      gap <- max(gap_base, eln2024_gap_min)
      x_span <- x_span + (gap - gap_base) * max(nrow(d) - 1, 0)
    }
    x0 <- x_mid - x_span / 2
    x1 <- x_mid + x_span / 2
    available <- (x1 - x0) - gap * max(nrow(d) - 1, 0)
    w <- d$node_n / sum(d$node_n) * available
    left_cursor <- x0
    x0s <- numeric(nrow(d))
    x1s <- numeric(nrow(d))
    for (i in seq_len(nrow(d))) {
      x0s[i] <- left_cursor
      x1s[i] <- left_cursor + w[i]
      left_cursor <- x1s[i] + gap
    }
    d$x0 <- x0s; d$x1 <- x1s; d$y0 <- y0; d$y1 <- y1; d$side <- side
    d
  }

  ipssm_x <- expand_interval(0.04, 0.18, source_node_factor, "center")
  eln2024_y <- expand_interval(0.83, 0.94, source_node_factor, "upper")
  eln2022_y <- expand_interval(0.035, 0.145, source_node_factor, "lower")
  src_nodes <- bind_rows(
    make_vertical_nodes("IPSSM", ipssm_x[1], ipssm_x[2], 0.18, 0.78, "right"),
    make_horizontal_nodes("ELN2024", 0.32, 0.68, eln2024_y[1], eln2024_y[2], "bottom"),
    make_horizontal_nodes("ELN2022", 0.32, 0.68, eln2022_y[1], eln2022_y[2], "top")
  )

  if (target_stack == "overlap") {
    # MARCS nodes represent patients, not score assignments. Each patient has three
    # score-to-MARCS arcs, so the three model-specific target stacks intentionally overlap.
    target_totals <- counts %>%
      group_by(model, marcs) %>%
      summarise(model_n = sum(n), .groups = "drop") %>%
      group_by(marcs) %>%
      summarise(target_n = max(model_n), .groups = "drop")
  } else {
    target_totals <- counts %>%
      group_by(marcs) %>%
      summarise(target_n = sum(n), .groups = "drop")
  }
  target_levels <- order_present(target_totals$marcs, cluster_levels)
  target_totals$marcs <- factor(target_totals$marcs, levels = target_levels)
  target_totals <- target_totals %>% arrange(marcs)
  gap <- 0.006
  y0 <- target_y[1]
  y1 <- target_y[2]
  available <- (y1 - y0) - gap * max(nrow(target_totals) - 1, 0)
  h <- target_totals$target_n / sum(target_totals$target_n) * available
  top_cursor <- y1
  target_totals$x0 <- target_x[1]
  target_totals$x1 <- target_x[2]
  target_totals$y1 <- NA_real_
  target_totals$y0 <- NA_real_
  for (i in seq_len(nrow(target_totals))) {
    target_totals$y1[i] <- top_cursor
    target_totals$y0[i] <- top_cursor - h[i]
    top_cursor <- target_totals$y0[i] - gap
  }

  links <- counts %>%
    left_join(src_nodes, by = c("model", "risk_group")) %>%
    mutate(
      marcs = factor(marcs, levels = target_levels),
      marcs_rank = match(marcs, target_levels)
    ) %>%
    arrange(model, risk_group, marcs_rank) %>%
    group_by(model, risk_group) %>%
    mutate(src_before = cumsum(lag(n, default = 0)), src_total = sum(n)) %>%
    ungroup() %>%
    mutate(
      sx0 = ifelse(side == "right", x1, x0 + (src_before / src_total) * (x1 - x0)),
      sx1 = ifelse(side == "right", x1, x0 + ((src_before + n) / src_total) * (x1 - x0)),
      sy0 = dplyr::case_when(
        side == "right" ~ y0 + (src_before / src_total) * (y1 - y0),
        side == "bottom" ~ y0,
        TRUE ~ y1
      ),
      sy1 = dplyr::case_when(
        side == "right" ~ y0 + ((src_before + n) / src_total) * (y1 - y0),
        side == "bottom" ~ y0,
        TRUE ~ y1
      ),
      model_target_order = match(model, c("ELN2024", "IPSSM", "ELN2022")),
      risk_target_order = mapply(risk_rank, model, risk_group)
    ) %>%
    arrange(marcs, model_target_order, risk_target_order) %>%
    group_by(across(all_of(if (target_stack == "overlap") c("model", "marcs") else "marcs"))) %>%
    mutate(tgt_before = cumsum(lag(n, default = 0)), tgt_total = sum(n)) %>%
    ungroup() %>%
    left_join(target_totals %>% select(marcs, tx0 = x0, tx1 = x1, ty0_node = y0, ty1_node = y1), by = "marcs") %>%
    mutate(
      tx = tx0,
      ty0 = ty0_node + (tgt_before / tgt_total) * (ty1_node - ty0_node),
      ty1 = ty0_node + ((tgt_before + n) / tgt_total) * (ty1_node - ty0_node)
    )

  draw_ribbon <- function(row) {
    fill_col <- cluster_palette[as.character(row$marcs)]
    if (is.na(fill_col)) fill_col <- "#999999"
    fill_col <- grDevices::adjustcolor(fill_col, alpha.f = 0.40)
    if (row$side == "right") {
      c1 <- bezier_points(
        c(row$sx0, row$sy0),
        c((row$sx0 + row$tx) / 2, row$sy0),
        c((row$sx0 + row$tx) / 2, row$ty0),
        c(row$tx, row$ty0)
      )
      c2 <- bezier_points(
        c(row$tx, row$ty1),
        c((row$sx0 + row$tx) / 2, row$ty1),
        c((row$sx0 + row$tx) / 2, row$sy1),
        c(row$sx0, row$sy1)
      )
    } else if (row$side == "bottom") {
      c1 <- bezier_points(
        c(row$sx0, row$sy0),
        c(row$sx0, row$sy0 - 0.10),
        c(row$tx - 0.18, row$ty0),
        c(row$tx, row$ty0)
      )
      c2 <- bezier_points(
        c(row$tx, row$ty1),
        c(row$tx - 0.18, row$ty1),
        c(row$sx1, row$sy1 - 0.10),
        c(row$sx1, row$sy1)
      )
    } else {
      c1 <- bezier_points(
        c(row$sx0, row$sy0),
        c(row$sx0, row$sy0 + 0.10),
        c(row$tx - 0.18, row$ty0),
        c(row$tx, row$ty0)
      )
      c2 <- bezier_points(
        c(row$tx, row$ty1),
        c(row$tx - 0.18, row$ty1),
        c(row$sx1, row$sy1 + 0.10),
        c(row$sx1, row$sy1)
      )
    }
    poly <- rbind(c1, c2)
    grid::grid.polygon(
      x = grid::unit(poly$x, "npc"), y = grid::unit(poly$y, "npc"),
      gp = grid::gpar(fill = fill_col, col = NA)
    )
  }

  if (isTRUE(newpage)) grid::grid.newpage()
  grid::grid.rect(gp = grid::gpar(fill = "white", col = NA))
  for (i in order(links$n, decreasing = TRUE)) draw_ribbon(as.list(links[i, ]))

  for (i in seq_len(nrow(src_nodes))) {
    row <- src_nodes[i, ]
    fill_col <- risk_palette[as.character(row$risk_group)]
    if (is.na(fill_col)) fill_col <- "#F0F0F0"
    grid::grid.rect(
      x = grid::unit((row$x0 + row$x1) / 2, "npc"),
      y = grid::unit((row$y0 + row$y1) / 2, "npc"),
      width = grid::unit(row$x1 - row$x0, "npc"),
      height = grid::unit(row$y1 - row$y0, "npc"),
      gp = grid::gpar(fill = grDevices::adjustcolor(fill_col, alpha.f = 0.28), col = "#777777", lwd = 0.5)
    )
    rot <- ifelse(row$side == "right", 0, 90)
    grid::grid.text(
      pretty_risk_label(row$risk_group),
      x = grid::unit((row$x0 + row$x1) / 2, "npc"),
      y = grid::unit((row$y0 + row$y1) / 2, "npc"),
      rot = rot,
      gp = grid::gpar(
        fontsize = ifelse(row$side == "right", 6.5, 6) * source_label_factor,
        col = "#111111", lineheight = 0.85
      )
    )
  }

  for (i in seq_len(nrow(target_totals))) {
    row <- target_totals[i, ]
    fill_col <- cluster_palette[as.character(row$marcs)]
    if (is.na(fill_col)) fill_col <- "#CCCCCC"
    grid::grid.rect(
      x = grid::unit((row$x0 + row$x1) / 2, "npc"),
      y = grid::unit((row$y0 + row$y1) / 2, "npc"),
      width = grid::unit(row$x1 - row$x0, "npc"),
      height = grid::unit(row$y1 - row$y0, "npc"),
      gp = grid::gpar(fill = grDevices::adjustcolor(fill_col, alpha.f = 0.34), col = "#555555", lwd = 0.55)
    )
    grid::grid.text(
      stringr::str_wrap(as.character(row$marcs), width = 30),
      x = grid::unit(row$x0 + 0.008, "npc"),
      y = grid::unit((row$y0 + row$y1) / 2, "npc"),
      just = "left",
      gp = grid::gpar(fontsize = 6.1 * marcs_label_factor, col = "#111111", lineheight = 0.82)
    )
  }

  title_gp <- grid::gpar(fontsize = 11, fontface = "bold", col = "#222222")
  grid::grid.text("ELN2024", x = grid::unit(0.50, "npc"), y = grid::unit(0.965, "npc"), gp = title_gp)
  grid::grid.text("IPSSM", x = grid::unit(0.11, "npc"), y = grid::unit(0.125, "npc"), gp = title_gp)
  grid::grid.text("ELN2022", x = grid::unit(0.50, "npc"), y = grid::unit(0.007, "npc"), gp = title_gp)
  grid::grid.text("MARCS class", x = grid::unit(0.87, "npc"), y = grid::unit(0.045, "npc"), gp = title_gp)
  if (is.null(caption) && !is.null(total_patients)) {
    caption <- sprintf("n = %s patients; each score links directly to MARCS", format(total_patients, big.mark = ","))
  }
  if (!is.null(caption)) {
    grid::grid.text(
      caption,
      x = grid::unit(0.50, "npc"), y = grid::unit(0.985, "npc"),
      gp = grid::gpar(fontsize = 7.5, col = "#555555")
    )
  }
  invisible(NULL)
}

density_plot_marcs_named <- function(cluster_results, var_selection = NULL, colourys = NULL,
                                     labels_map = NULL, legend_width = 30) {
  if (is.null(var_selection)) var_selection <- seq_len(ncol(cluster_results$data))
  test_data <- cluster_results$data[, var_selection, drop = FALSE]
  k_clust <- length(cluster_results$DAGs)
  memb_num <- normalize_membership(cluster_results$clustermembership, k = k_clust)
  if (is.null(labels_map)) labels_map <- LETTERS[seq_len(k_clust)]
  labels_map <- as.character(labels_map)
  if (is.null(colourys)) colourys <- scales::hue_pal()(k_clust)

  scoresagainstclusters <- matrix(NA_real_, nrow(test_data), k_clust)
  for (kk in seq_len(k_clust)) {
    allrelativeprobabs <- rep(0, nrow(test_data))
    allrelativeprobabs[memb_num == kk] <- 1
    scorepar <- BiDAG::scoreparameters("bdecat", as.data.frame(test_data), weightvector = allrelativeprobabs)
    scoresagainstclusters[, kk] <- BiDAG::scoreagainstDAG(
      scorepar,
      cluster_results$DAGs[[kk]][var_selection, var_selection],
      test_data,
      bdecatCvec = apply(test_data, 2, function(x) length(unique(x)))
    )
  }

  matsize <- nrow(test_data)
  divergy <- matrix(0, matsize, matsize)
  for (ii in seq_len(matsize - 1)) {
    P <- exp(scoresagainstclusters[ii, ] - max(scoresagainstclusters[ii, ]))
    P <- P / sum(P)
    for (jj in (ii + 1):matsize) {
      Q <- exp(scoresagainstclusters[jj, ] - max(scoresagainstclusters[jj, ]))
      Q <- Q / sum(Q)
      M <- (P + Q) / 2
      JS <- (P %*% log(P / M) + Q %*% log(Q / M)) / 2
      divergy[ii, jj] <- JS
      divergy[jj, ii] <- JS
    }
  }
  reducey <- stats::cmdscale(divergy, k = 2)

  clustermembership <- factor(memb_num, levels = seq_len(k_clust), labels = labels_map)
  oldpar <- graphics::par(no.readonly = TRUE)
  oldlayout <- graphics::layout(matrix(c(1, 2), nrow = 1), widths = c(4.2, 2.7))
  on.exit({
    graphics::layout(1)
    graphics::par(oldpar)
  }, add = TRUE)

  graphics::par(mar = c(0.4, 0.4, 1.1, 0.4), bty = "n")
  xpad <- diff(range(reducey[, 1])) * 0.04
  ypad <- diff(range(reducey[, 2])) * 0.04
  graphics::plot(
    1, type = "n", axes = FALSE, xlab = "", ylab = "",
    xlim = range(reducey[, 1]) + c(-xpad, xpad),
    ylim = range(reducey[, 2]) + c(-ypad, ypad),
    bty = "n"
  )

  for (kk in seq_len(k_clust)) {
    idx <- which(memb_num == kk)
    if (length(idx) >= 5) {
      z <- try(ks::kde(reducey[idx, , drop = FALSE]), silent = TRUE)
      if (!inherits(z, "try-error")) {
        plot(
          z, display = "filled.contour2", add = TRUE, cont = c(50),
          col = c("transparent", grDevices::adjustcolor(colourys[kk], alpha.f = 0.24)),
          drawpoints = FALSE, drawlabels = FALSE, lwd = 1.5, bty = "n"
        )
      }
    }
  }
  for (kk in seq_len(k_clust)) {
    idx <- which(memb_num == kk)
    graphics::points(reducey[idx, 1], reducey[idx, 2],
                     col = grDevices::adjustcolor(colourys[kk], alpha.f = 0.95),
                     pch = 19, cex = 0.36)
  }

  graphics::par(mar = c(0.5, 0, 1.1, 0.5), bty = "n")
  graphics::plot.new()
  graphics::text(0, 0.98, "MARCS class", adj = c(0, 1),
                 font = 2, cex = 1.08, col = "#222222")
  y_pos <- seq(0.89, 0.08, length.out = k_clust)
  for (kk in seq_len(k_clust)) {
    graphics::points(0.02, y_pos[kk], pch = 19, cex = 1.2, col = colourys[kk])
    graphics::text(
      0.08, y_pos[kk],
      stringr::str_wrap(labels_map[kk], width = legend_width),
      adj = c(0, 0.5),
      cex = 0.82,
      col = "#111111"
    )
  }
  invisible(reducey)
}

diagnosis_family_compact <- function(x) {
  xl <- tolower(as.character(x))
  dplyr::case_when(
    stringr::str_detect(xl, "^mds/aml") ~ "MDS/AML",
    stringr::str_detect(xl, "^aml") | stringr::str_detect(xl, "^acml") ~ "AML",
    stringr::str_detect(xl, "^mds") | stringr::str_detect(xl, "^lr-mds") | stringr::str_detect(xl, "^hr-mds") ~ "MDS",
    stringr::str_detect(xl, "^cmml") ~ "CMML",
    TRUE ~ "Other"
  )
}

diagnosis_severity_compact <- function(x) {
  xl <- tolower(as.character(x))
  dplyr::case_when(
    stringr::str_detect(xl, "tp53|mrc|mr-|runx1|eb2|ib2|adverse|complex|inv") ~ 3L,
    stringr::str_detect(xl, "nos|eb1|ib1|mld|cmml|mds/aml|high") ~ 2L,
    TRUE ~ 1L
  )
}

make_diagnosis_palette_compact <- function(levels_vec) {
  levels_vec <- as.character(levels_vec)
  family_specs <- list(
    "AML" = c("#F7B6A6", "#E05A3B", "#5C0012"),
    "MDS" = c("#BEE2E3", "#3195A3", "#004A5A"),
    "MDS/AML" = c("#D6B7E8", "#8257B3", "#39145E"),
    "CMML" = c("#CBE7B4", "#67A95D", "#265C2B"),
    "Other" = c("#E6C47A", "#B87A25", "#693B00")
  )
  fam <- diagnosis_family_compact(levels_vec)
  sev <- diagnosis_severity_compact(levels_vec)
  out <- setNames(rep("#B87A25", length(levels_vec)), levels_vec)
  for (f in unique(fam)) {
    idx <- which(fam == f)
    specs <- family_specs[[f]]
    if (is.null(specs)) specs <- family_specs[["Other"]]
    ord <- idx[order(sev[idx], levels_vec[idx], decreasing = FALSE)]
    ramp <- grDevices::colorRampPalette(specs)(max(length(ord), 3))
    out[ord] <- ramp[seq_along(ord)]
  }
  out
}

diagnosis_category_levels_compact <- function(df, xvar, cluster_levels) {
  plot_df <- df %>%
    transmute(
      ClusterPlot = factor(ClusterPlot, levels = cluster_levels),
      category = trim_chr(.data[[xvar]])
    ) %>%
    filter(!is.na(ClusterPlot), !is.na(category))
  names(sort(table(plot_df$category), decreasing = TRUE))
}

make_compact_diagnosis_bar <- function(df, xvar, title, cluster_levels, show_y = FALSE) {
  short_cluster <- c("TP53", "RUNX1/BCOR", "splic/chrom", "U2AF1/ASXL1", "NPM1",
                     "oligomut.", "rearrang.", "low-blast", "SF3B1")
  names(short_cluster) <- cluster_levels
  plot_df <- df %>%
    transmute(
      ClusterPlot = factor(ClusterPlot, levels = cluster_levels),
      category = trim_chr(.data[[xvar]])
    ) %>%
    filter(!is.na(ClusterPlot), !is.na(category))
  category_levels <- names(sort(table(plot_df$category), decreasing = TRUE))
  counts <- plot_df %>%
    mutate(category = factor(category, levels = category_levels)) %>%
    count(ClusterPlot, category, name = "n")
  pal <- make_diagnosis_palette_compact(category_levels)
  ggplot(counts, aes(x = ClusterPlot, y = n, fill = category)) +
    geom_col(width = 0.72, color = NA) +
    scale_x_discrete(limits = cluster_levels, labels = short_cluster) +
    scale_y_continuous(
      limits = c(0, 1250), breaks = c(0, 500, 1000),
      expand = expansion(mult = c(0, 0.03))
    ) +
    scale_fill_manual(
      values = pal, breaks = category_levels, drop = FALSE,
      labels = function(x) stringr::str_wrap(x, width = 12)
    ) +
    labs(x = NULL, y = if (show_y) "Patients" else NULL, title = title, fill = NULL) +
    theme_marcs_minimal(base_size = 8) +
    theme(
      axis.text.x = element_text(size = 5.7, angle = 62, hjust = 1, vjust = 1, lineheight = 0.78),
      axis.text.y = element_text(size = if (show_y) 6.2 else 0,
                                 color = if (show_y) "#222222" else "transparent"),
      axis.ticks.y = element_line(color = if (show_y) "#777777" else "transparent"),
      axis.title.y = element_text(size = 7.0),
      plot.title = element_text(size = 8.4, face = "bold", hjust = 0.5),
      legend.position = "none",
      panel.grid.major.x = element_blank(),
      panel.grid.minor = element_blank(),
      plot.margin = margin(2, 2, 0, 2)
    )
}

draw_compact_diagnosis_legend <- function(levels_vec, ncol = 2, fontsize = 6.3,
                                          wrap_width = 22) {
  levels_vec <- as.character(levels_vec)
  levels_vec <- levels_vec[!is.na(levels_vec) & nzchar(levels_vec)]
  if (length(levels_vec) == 0) return(invisible(NULL))
  pal <- make_diagnosis_palette_compact(levels_vec)
  nrow <- ceiling(length(levels_vec) / ncol)
  top <- 0.95
  bottom <- 0.05
  row_step <- if (nrow > 1) (top - bottom) / (nrow - 1) else 0
  for (i in seq_along(levels_vec)) {
    col_idx <- floor((i - 1) / nrow) + 1
    row_idx <- ((i - 1) %% nrow) + 1
    col_left <- (col_idx - 1) / ncol
    y <- top - (row_idx - 1) * row_step
    label <- stringr::str_wrap(levels_vec[[i]], width = wrap_width)
    grid::grid.rect(
      x = grid::unit(col_left + 0.035, "npc"),
      y = grid::unit(y, "npc"),
      width = grid::unit(0.078, "in"),
      height = grid::unit(0.078, "in"),
      just = c("left", "center"),
      gp = grid::gpar(fill = unname(pal[[levels_vec[[i]]]]), col = NA)
    )
    grid::grid.text(
      label,
      x = grid::unit(col_left + 0.088, "npc"),
      y = grid::unit(y, "npc"),
      just = c("left", "center"),
      gp = grid::gpar(fontsize = fontsize, col = "#202020", lineheight = 0.86)
    )
  }
  invisible(NULL)
}

draw_selected_sankey_hist_letter <- function(sankey_counts, full_data, cluster_palette,
                                             cluster_levels, risk_palette, caption,
                                             layout = c("balanced", "sankey_2thirds")) {
  layout <- match.arg(layout)
  layout_dims <- if (layout == "sankey_2thirds") {
    list(
      sankey_y = 0.6725, sankey_h = 0.625,
      bar_y = 0.235, bar_h = 0.205,
      legend_y = 0.060, legend_h = 0.120,
      legend_font = 5.4,
      panel_label_y = 0.350,
      source_label_factor = 1.18,
      marcs_label_factor = 1.18,
      eln2024_gap_min = 0.020,
      target_y = c(0.19, 0.89)
    )
  } else {
    list(
      sankey_y = 0.755, sankey_h = 0.450,
      bar_y = 0.350, bar_h = 0.315,
      legend_y = 0.098, legend_h = 0.170,
      legend_font = 6.3,
      panel_label_y = 0.505,
      source_label_factor = 1.00,
      marcs_label_factor = 1.00,
      eln2024_gap_min = 0,
      target_y = c(0.11, 0.89)
    )
  }
  bars <- list(
    make_compact_diagnosis_bar(full_data, "WHO_2016", "WHO 2016", cluster_levels, show_y = TRUE),
    make_compact_diagnosis_bar(full_data, "WHO_2022", "WHO 2022", cluster_levels, show_y = FALSE),
    make_compact_diagnosis_bar(full_data, "ICC", "ICC", cluster_levels, show_y = FALSE)
  )
  legend_levels <- list(
    diagnosis_category_levels_compact(full_data, "WHO_2016", cluster_levels),
    diagnosis_category_levels_compact(full_data, "WHO_2022", cluster_levels),
    diagnosis_category_levels_compact(full_data, "ICC", cluster_levels)
  )
  grid::grid.newpage()
  grid::grid.rect(gp = grid::gpar(fill = "white", col = NA))
  grid::pushViewport(grid::viewport(x = 0.5, y = layout_dims$sankey_y, width = 0.98, height = layout_dims$sankey_h))
  draw_fourway_sankey(
    sankey_counts,
    cluster_palette = cluster_palette,
    cluster_levels = cluster_levels,
    risk_palette = risk_palette,
    target_stack = "sum",
    source_scale = "absolute",
    caption = caption,
    source_label_factor = layout_dims$source_label_factor,
    marcs_label_factor = layout_dims$marcs_label_factor,
    eln2024_gap_min = layout_dims$eln2024_gap_min,
    target_y = layout_dims$target_y,
    newpage = FALSE
  )
  grid::upViewport()
  grid::grid.text("a", x = grid::unit(0.018, "npc"), y = grid::unit(0.975, "npc"),
                  just = c("left", "top"), gp = grid::gpar(fontface = "bold", fontsize = 14))
  xs <- c(0.18, 0.50, 0.82)
  labs <- c("b", "c", "d")
  for (i in seq_along(bars)) {
    grid::pushViewport(grid::viewport(x = xs[i], y = layout_dims$bar_y, width = 0.30, height = layout_dims$bar_h))
    grid::grid.draw(ggplot2::ggplotGrob(bars[[i]]))
    grid::upViewport()
    grid::pushViewport(grid::viewport(x = xs[i], y = layout_dims$legend_y, width = 0.30, height = layout_dims$legend_h))
    draw_compact_diagnosis_legend(legend_levels[[i]], ncol = 2, fontsize = layout_dims$legend_font, wrap_width = 22)
    grid::upViewport()
    grid::grid.text(labs[i], x = grid::unit(xs[i] - 0.155, "npc"), y = grid::unit(layout_dims$panel_label_y, "npc"),
                    just = c("left", "top"), gp = grid::gpar(fontface = "bold", fontsize = 10))
  }
  invisible(NULL)
}

get_palette <- function(levels_vec, pal, label_width = 28) {
  lv <- as.character(levels_vec)
  out <- pal[lv]
  if (any(is.na(out))) {
    out[is.na(out)] <- scales::hue_pal()(sum(is.na(out)))
  }
  list(cols = unname(out), labs = wrap_cluster_label(lv, width = label_width))
}

km_y_label <- function(endpoint) {
  if (endpoint %in% c("PFS", "LFS")) {
    return("Progression-free survival probability")
  }
  "Survival probability"
}

km_risk_table_df <- function(fit, group_levels, breaks = seq(0, 5, by = 1)) {
  s <- summary(fit, times = breaks, extend = TRUE)
  strata <- if (is.null(s$strata)) rep(group_levels[1], length(s$time)) else sub("^[^=]+=", "", as.character(s$strata))
  data.frame(
    time = as.numeric(s$time),
    n.risk = as.integer(s$n.risk),
    group = strata,
    stringsAsFactors = FALSE
  ) %>%
    filter(group %in% group_levels) %>%
    complete(time = breaks, group = group_levels, fill = list(n.risk = NA_integer_)) %>%
    mutate(
      group = factor(group, levels = group_levels),
      group_y = factor(as.character(group), levels = rev(group_levels))
    )
}

make_km_risk_table <- function(fit, group_levels, palette, breaks = seq(0, 5, by = 1),
                               x_max = max(breaks), label_map = NULL,
                               title = "Number at risk", text_size = 2.6,
                               y_text_size = 5.8, x_text_size = 7.8,
                               title_size = 9.5, axis_title_size = 8.8,
                               x_nudge = 0.08) {
  risk_df <- km_risk_table_df(fit, group_levels, breaks)
  if (is.null(label_map)) label_map <- setNames(group_levels, group_levels)
  pal <- palette[group_levels]
  if (any(is.na(pal))) pal[is.na(pal)] <- scales::hue_pal()(sum(is.na(pal)))
  risk_df <- risk_df %>%
    mutate(plot_time = pmin(pmax(time, x_nudge), x_max - x_nudge))
  ggplot(risk_df, aes(x = time, y = group_y)) +
    geom_text(aes(x = plot_time, label = n.risk, color = group), size = text_size, na.rm = TRUE) +
    scale_color_manual(values = pal, limits = group_levels, guide = "none") +
    scale_x_continuous(breaks = breaks, limits = c(0, x_max), expand = expansion(mult = c(0.01, 0.02))) +
    scale_y_discrete(labels = function(x) label_map[x]) +
    labs(title = title, x = "Time (years)", y = NULL) +
    theme_marcs(base_size = 8.5) +
    theme(
      plot.title = element_text(size = title_size, face = "bold", hjust = 0),
      axis.title.x = element_text(size = axis_title_size),
      axis.text.x = element_text(size = x_text_size),
      axis.text.y = element_text(size = y_text_size, color = "black", lineheight = 0.82),
      axis.ticks.y = element_blank(),
      legend.position = "none",
      panel.grid.major.y = element_blank(),
      panel.grid.minor = element_blank(),
      plot.margin = margin(0, 5, 4, 5)
    )
}

km_panel_with_risk <- function(plot, risk_table, heights = c(4, 3)) {
  patchwork::wrap_plots(plotlist = list(plot, risk_table), ncol = 1, heights = heights)
}

style_survminer_panel <- function(g, plot_pal, table_pal = plot_pal, legend_title = NULL,
                                  legend_ncol = 3, show_legend = TRUE,
                                  table_y_title = NULL, table_font = FIG_RISKTABLE_TEXT_SIZE) {
  normalize_pal_names <- function(pal) {
    if (is.null(names(pal))) return(pal)
    nm <- sub("^[^=]+=", "", names(pal))
    names(pal) <- nm
    pal[!duplicated(names(pal))]
  }
  expand_pal_names <- function(pal) {
    if (is.null(names(pal))) return(pal)
    pal_n <- normalize_pal_names(pal)
    out <- pal_n
    out[paste0("group=", names(pal_n))] <- unname(pal_n)
    out[paste0("strata=", names(pal_n))] <- unname(pal_n)
    out
  }
  if (!is.null(g$table$data$llabels)) {
    g$table$data$llabels <- sub("^[^=]+=", "", as.character(g$table$data$llabels))
  }
  if (!is.null(g$table$data$strata)) {
    g$table$data$strata <- sub("^[^=]+=", "", as.character(g$table$data$strata))
  }
  if (!is.null(g$plot$data$strata)) {
    g$plot$data$strata <- sub("^[^=]+=", "", as.character(g$plot$data$strata))
  }
  plot_pal_use <- expand_pal_names(plot_pal)
  table_pal_use <- expand_pal_names(table_pal)
  g$plot <- g$plot +
    scale_color_manual(values = plot_pal_use, drop = FALSE, na.value = "grey50",
                       labels = function(x) wrap_cluster_label(x, width = 28)) +
    scale_fill_manual(values = plot_pal_use, drop = FALSE, na.value = "grey50",
                      labels = function(x) wrap_cluster_label(x, width = 28)) +
    theme(
      legend.position = if (show_legend) "top" else "none",
      legend.title = element_text(size = FIG_LEGEND_TITLE_SIZE),
      legend.text = element_text(size = FIG_LEGEND_TEXT_SIZE),
      plot.title = element_text(size = FIG_TITLE_SIZE, face = "bold"),
      axis.title = element_text(size = FIG_AXIS_TITLE_SIZE),
      axis.text = element_text(size = FIG_AXIS_TEXT_SIZE),
      plot.margin = margin(4, 4, 2, 4)
    ) +
    guides(color = guide_legend(title = legend_title, ncol = legend_ncol, byrow = TRUE),
           fill = "none")
  g$table <- g$table +
    scale_color_manual(values = table_pal_use, drop = FALSE, na.value = "grey50") +
    scale_fill_manual(values = table_pal_use, drop = FALSE, na.value = "grey50") +
    theme(
      legend.position = "none",
      axis.title = element_text(size = FIG_LEGEND_TITLE_SIZE),
      axis.text.x = element_text(size = table_font),
      plot.margin = margin(0, 4, 4, 4)
    )
  # Newer ggplot2 + survminer combinations may store axis.text.y as ggtext::element_markdown.
  # Applying element_text on top can fail with class mismatch, so match the existing class.
  existing_axis_y <- try(g$table$theme$axis.text.y, silent = TRUE)
  if (!inherits(existing_axis_y, "try-error") &&
      inherits(existing_axis_y, "element_markdown") &&
      requireNamespace("ggtext", quietly = TRUE)) {
    g$table <- g$table + theme(axis.text.y = ggtext::element_markdown(size = table_font, lineheight = 0.9))
  } else {
    g$table <- g$table + theme(axis.text.y = element_text(size = table_font, lineheight = 0.9))
  }
  if (!is.null(table_y_title)) {
    g$table <- g$table + labs(y = table_y_title)
  }
  g
}

parse_num_list <- function(x) {
  if (is.null(x) || is.na(x) || x == "") return(numeric(0))
  parts <- unlist(strsplit(as.character(x), ","))
  nums <- suppressWarnings(as.numeric(trimws(parts)))
  nums[is.finite(nums) & nums > 0]
}

norm_cyto_ipssr <- function(x) {
  # Map common encodings to what ipssm::IPSSMread expects:
  # Very Good, Good, Intermediate, Poor, Very Poor
  x <- as.character(x)
  x <- str_trim(x)
  x <- str_replace_all(x, "_", " ")
  x <- str_replace_all(x, "-", " ")
  x <- str_replace_all(x, "\\s+", " ")
  x <- str_replace_all(x, "^Int$", "Intermediate")
  x <- str_replace_all(x, "^Very Poor$", "Very Poor")
  x <- str_replace_all(x, "^Very Good$", "Very Good")
  x <- str_replace_all(x, "^Very\\s+Poor$", "Very Poor")
  x <- str_replace_all(x, "^Very\\s+Good$", "Very Good")
  # leave Good/Poor/Intermediate as-is
  x[!x %in% c("Very Good","Good","Intermediate","Poor","Very Poor")] <- NA_character_
  x
}

derive_cyto_ipssr_from_matrix <- function(df) {
  cyto_cols <- c("-5", "-7", "-17", "complex", "+8", "inv(16)", "inv(3)",
                 "t(15;17)", "t(6;9)", "t(8;21)", "t(9;11)", "t(9;22)", "t(v;11)")
  cyto_present <- cyto_cols[vapply(cyto_cols, function(cn) {
    any(c(cn, paste0(cn, ".x"), paste0(cn, ".y")) %in% colnames(df))
  }, logical(1))]
  if (length(cyto_present) == 0) return(rep(NA_character_, nrow(df)))

  getcy <- function(cn) {
    v <- as01(coalesce_cols(df, c(cn, paste0(cn, ".x"), paste0(cn, ".y")), default = 0))
    v[is.na(v)] <- 0L
    v
  }

  cyto_mat <- as.data.frame(lapply(cyto_present, getcy))
  n_abn <- rowSums(cyto_mat, na.rm = TRUE)
  del5 <- getcy("-5") == 1L
  del7 <- getcy("-7") == 1L
  del17 <- getcy("-17") == 1L
  complex <- getcy("complex") == 1L
  plus8 <- getcy("+8") == 1L
  inv3 <- getcy("inv(3)") == 1L
  other_rearrangement <- (getcy("inv(16)") == 1L) |
    (getcy("t(15;17)") == 1L) |
    (getcy("t(6;9)") == 1L) |
    (getcy("t(8;21)") == 1L) |
    (getcy("t(9;11)") == 1L) |
    (getcy("t(9;22)") == 1L) |
    (getcy("t(v;11)") == 1L)

  out <- rep("Good", nrow(df))
  out[(plus8 | del17 | other_rearrangement | (n_abn > 0 & !del5))] <- "Intermediate"
  out[(del7 | inv3)] <- "Poor"
  out[complex] <- "Very Poor"
  out
}

assert_no_row_increase <- function(before_n, after_n, label) {
  if (after_n != before_n) {
    stop(sprintf("Row count changed after %s: before=%d after=%d. This must not happen.", label, before_n, after_n))
  }
}

as_blast_percent <- function(x) {
  x <- trim_chr(x)
  x <- stringr::str_replace_all(x, ",", ".")
  suppressWarnings(as.numeric(x))
}

attach_external_bm_blasts <- function(df, workdir = ".", outdir = NULL) {
  if (!"ID" %in% colnames(df)) return(df)

  sources <- list()
  tazi_file <- file.path(workdir, "Tazi_NCRIUK_AML.csv")
  bernard_file <- file.path(workdir, "Bernard_IWG-PM_MDS.csv")

  if (file.exists(tazi_file)) {
    tazi <- try(read.csv(tazi_file, stringsAsFactors = FALSE, check.names = FALSE), silent = TRUE)
    if (!inherits(tazi, "try-error") && all(c("ID", "bm_blasts") %in% colnames(tazi))) {
      sources[["Tazi_NCRIUK_AML.csv"]] <- data.frame(
        ID = as.character(tazi$ID),
        BM_BLASTS_PCT = as_blast_percent(tazi$bm_blasts),
        BM_BLASTS_SOURCE = "Tazi_NCRIUK_AML.csv",
        stringsAsFactors = FALSE
      )
    }
  }

  if (file.exists(bernard_file)) {
    bernard <- try(read.csv(bernard_file, stringsAsFactors = FALSE, check.names = FALSE), silent = TRUE)
    if (!inherits(bernard, "try-error") && all(c("ID", "BM_BLAST") %in% colnames(bernard))) {
      sources[["Bernard_IWG-PM_MDS.csv"]] <- data.frame(
        ID = as.character(bernard$ID),
        BM_BLASTS_PCT = as_blast_percent(bernard$BM_BLAST),
        BM_BLASTS_SOURCE = "Bernard_IWG-PM_MDS.csv",
        stringsAsFactors = FALSE
      )
    }
  }

  if (length(sources) == 0) {
    warning("No external BM blast source files found; BM_BLASTS_PCT was not created.")
    return(df)
  }

  blast_src <- dplyr::bind_rows(sources) %>%
    filter(!is.na(ID), ID != "") %>%
    distinct(ID, .keep_all = TRUE)

  n0 <- nrow(df)
  out <- df %>%
    mutate(ID = as.character(ID)) %>%
    left_join(blast_src, by = "ID")
  assert_no_row_increase(n0, nrow(out), "external BM blast join")

  if (!is.null(outdir)) {
    src_cov <- blast_src %>%
      mutate(in_main = ID %in% out$ID) %>%
      group_by(BM_BLASTS_SOURCE) %>%
      summarise(
        source_ids = n(),
        matched_main_ids = sum(in_main, na.rm = TRUE),
        matched_main_ids_with_bm_blasts = sum(in_main & is.finite(BM_BLASTS_PCT), na.rm = TRUE),
        .groups = "drop"
      )
    src_cov <- bind_rows(
      src_cov,
      data.frame(
        BM_BLASTS_SOURCE = "TOTAL_EXTERNAL",
        source_ids = nrow(blast_src),
        matched_main_ids = sum(blast_src$ID %in% out$ID),
        matched_main_ids_with_bm_blasts = sum((blast_src$ID %in% out$ID) & is.finite(blast_src$BM_BLASTS_PCT)),
        stringsAsFactors = FALSE
      ),
      data.frame(
        BM_BLASTS_SOURCE = "MAIN_DATA",
        source_ids = nrow(out),
        matched_main_ids = nrow(out),
        matched_main_ids_with_bm_blasts = sum(is.finite(out$BM_BLASTS_PCT)),
        stringsAsFactors = FALSE
      )
    )
    write_csv(src_cov, file.path(outdir, "tables", "BM_blasts_source_coverage.csv"))

    id_cols <- intersect(c("ID", "ClusterNum", "Cluster", "ClusterPlot", "BM_BLASTS", "BM_BLASTS_PCT", "BM_BLASTS_SOURCE"), colnames(out))
    write_csv(out[, id_cols, drop = FALSE], file.path(outdir, "tables", "BM_blasts_by_ID.csv"))
  }

  message(sprintf("External BM blasts matched for %d/%d main IDs.", sum(is.finite(out$BM_BLASTS_PCT)), nrow(out)))
  out
}

km_stats_rows <- list()

record_km_stats <- function(fit, figure, endpoint, group_variable, subset_label = NA_character_) {
  tbl <- tryCatch(summary(fit)$table, error = function(e) NULL)
  if (is.null(tbl) || length(tbl) == 0) {
    tbl <- tryCatch(fit$table, error = function(e) NULL)
  }
  if (is.null(tbl) || length(tbl) == 0) return(invisible(NULL))

  if (is.null(dim(tbl))) {
    tbl_df <- as.data.frame(t(tbl), stringsAsFactors = FALSE)
    rownames(tbl_df) <- if (!is.null(names(fit$strata)) && length(names(fit$strata)) == 1) names(fit$strata) else "All"
  } else {
    tbl_df <- as.data.frame(tbl, stringsAsFactors = FALSE)
  }

  if (nrow(tbl_df) == 0) return(invisible(NULL))

  pick_col <- function(patterns) {
    nm <- names(tbl_df)
    hit <- Reduce(`|`, lapply(patterns, function(p) grepl(p, tolower(nm))))
    if (!any(hit)) return(rep(NA_real_, nrow(tbl_df)))
    suppressWarnings(as.numeric(tbl_df[[which(hit)[1]]]))
  }

  strata <- rownames(tbl_df)
  if (is.null(strata) || length(strata) != nrow(tbl_df) || any(is.na(strata)) || all(strata == "")) {
    strata <- names(fit$strata)
  }
  if (is.null(strata) || length(strata) != nrow(tbl_df)) {
    strata <- rep("All", nrow(tbl_df))
  }

  out <- data.frame(
    figure = figure,
    endpoint = endpoint,
    subset = subset_label,
    group_variable = group_variable,
    strata = strata,
    group = sub("^[^=]+=", "", strata),
    n = pick_col(c("^records$", "^n$", "n.max", "n.start")),
    events = pick_col(c("^events$")),
    median_time_years = pick_col(c("^median$")),
    median_ci_lower_years = pick_col(c("lcl")),
    median_ci_upper_years = pick_col(c("ucl")),
    stringsAsFactors = FALSE
  )
  km_stats_rows[[length(km_stats_rows) + 1]] <<- out
  invisible(NULL)
}

make_bic_k_selection_figure <- function(bic_file, outdir, min_k = 5, max_k = 13,
                                        chi_vec = c(0.001, 0.5, 1, 2, 3),
                                        bic_range = 100, n_results = 35) {
  if (!file.exists(bic_file)) {
    warning("BIC source file not found: ", bic_file)
    return(invisible(NULL))
  }
  stats <- readRDS(bic_file)
  if (is.null(stats$output) || length(stats$output) == 0) {
    warning("BIC source file does not contain stats$output: ", bic_file)
    return(invisible(NULL))
  }

  k_values <- min_k:max_k
  bic_mat <- matrix(NA_real_, nrow = length(k_values), ncol = length(chi_vec),
                    dimnames = list(k_values, chi_vec))
  n_use <- min(length(stats$output), n_results, length(k_values) * length(chi_vec))
  for (idx in seq_len(n_use)) {
    row_index <- ((idx - 1) %% length(k_values)) + 1
    col_index <- ((idx - 1) %/% length(k_values)) + 1
    bic_mat[row_index, col_index] <- stats$output[[idx]]$testBIC
  }

  min_bic <- apply(bic_mat, 2, function(x) {
    if (all(is.na(x))) return(NA_real_)
    min(x, na.rm = TRUE)
  })
  delta_mat <- sweep(bic_mat, 2, min_bic, FUN = "-")
  delta_mat <- pmin(delta_mat, bic_range)

  bic_df <- as.data.frame(as.table(delta_mat), stringsAsFactors = FALSE) %>%
    rename(k = Var1, chi = Var2, delta_BIC = Freq) %>%
    mutate(
      k = as.integer(k),
      chi = factor(chi, levels = as.character(chi_vec)),
      raw_BIC = as.vector(bic_mat)
    )

  write_csv(
    bic_df %>% select(k, chi, raw_BIC, delta_BIC),
    file.path(outdir, "tables", "SuppS1_BIC_k_selection.csv")
  )

  p <- ggplot(bic_df, aes(x = chi, y = k, fill = delta_BIC)) +
    geom_tile(color = "white", linewidth = 0.45) +
    geom_tile(data = bic_df %>% filter(k == 9), fill = NA, color = "#D55E00", linewidth = 1.2) +
    scale_y_continuous(breaks = k_values, expand = c(0, 0)) +
    scale_x_discrete(drop = FALSE, expand = c(0, 0)) +
    scale_fill_gradient2(
      high = "#FAFAFF", low = "#117777", mid = "#88BBBB", space = "Lab",
      na.value = "grey75", midpoint = bic_range / 2, limits = c(0, bic_range),
      name = "BIC\nchange"
    ) +
    labs(
      title = "BIC-based selection of MARCS class number",
      x = expression(chi),
      y = "k"
    ) +
    theme_minimal(base_size = 13) +
    theme(
      panel.grid = element_blank(),
      plot.title = element_text(size = 18, face = "bold"),
      axis.title = element_text(size = 16),
      axis.text = element_text(size = 13),
      legend.title = element_text(size = 12),
      legend.text = element_text(size = 11),
      legend.key.height = grid::unit(1.4, "line"),
      plot.margin = margin(10, 10, 10, 10)
    )

  save_plot_all(p, file.path(outdir, "figures_supplementary", "SuppS1_BIC_k_selection"), 8.5, 5.2)
  invisible(p)
}

# Command line options
option_list <- list(
  make_option(c("--data"), type="character", default="data/source/undivided_binary_only_matrix_8k_filtered_DiagCorrected.csv",
              help="Main input matrix CSV (binary genes/cyto +8k)"),
  make_option(c("--clusters"), type="character", default="data/source/marcs_9k.rds",
              help="marcs_9k.rds (cluster memberships / objects)"),
  make_option(c("--ipssm_clin"), type="character", default="data/source/IPSSM_df_clinical.tsv",
              help="IPSSM clinical TSV (HB/PLT/BLAST/CYTO etc)"),
  make_option(c("--ipssm_mut"), type="character", default="data/source/IPSSM_df_mut.tsv",
              help="IPSSM mutations TSV (wide binary gene flags incl TP53mono/TP53multi)"),
  make_option(c("--fig2_data"), type="character", default="data/source/binarized_corrected_data.csv",
              help="Source CSV for Figure 2 Sankey + diagnosis/risk panels"),
  make_option(c("--bic_file"), type="character", default="data/bic_aic/totIC_filtered.rds",
              help="Filtered clustNet information-criterion RDS used for Supplementary Figure S1"),
  make_option(c("--outdir"), type="character", default="outputs/rebuild",
              help="Output directory"),
  make_option(c("--nboot"), type="integer", default=500,
              help="Bootstrap iterations for c-index"),
  make_option(c("--timeROC_points"), type="character", default="1,2,3,5",
              help="Comma-separated time points in years for timeROC (default: 1,2,3,5)"),
  make_option(c("--timeROC_iid"), type="logical", default=FALSE,
              help="Compute iid standard errors in timeROC (slower)"),
  make_option(c("--sample_networks"), type="logical", default=FALSE,
              help="Run BiDAG sampling to simplify cluster networks (slow)"),
  make_option(c("--sample_iterations"), type="integer", default=100000,
              help="BiDAG sampling iterations per chain (default: 100000)"),
  make_option(c("--sample_threshold"), type="double", default=0.90,
              help="Posterior threshold for edges in sampled DAG (default: 0.90)"),
  make_option(c("--sample_edgepf"), type="double", default=8,
              help="BiDAG bdepar edgepf (default: 8)"),
  make_option(c("--sample_chi"), type="double", default=0.5,
              help="BiDAG bdepar chi (default: 0.5)"),
  make_option(c("--density_plot"), type="logical", default=FALSE,
              help="Generate clustNet density plot (slow; default: FALSE)"),
  make_option(c("--zero_leakage_check"), type="logical", default=TRUE,
              help="Fail if outcome columns are present in feature set (default: TRUE)"),
  make_option(c("--cohort_col"), type="character", default="",
              help="Optional cohort/study column name (default: auto-detect)"),
  make_option(c("--cohort_from_id"), type="logical", default=TRUE,
              help="Derive cohort from ID prefix if no cohort column (default: TRUE)"),
  make_option(c("--missingness"), type="logical", default=TRUE,
              help="Compute missingness diagnostics (default: TRUE)"),
  make_option(c("--robustness"), type="logical", default=TRUE,
              help="Clinical-distribution robustness checks (default: TRUE)"),
  make_option(c("--loco"), type="logical", default=FALSE,
              help="Leave-one-cohort-out Cox checks (default: FALSE)"),
  make_option(c("--paper_tables"), type="logical", default=TRUE,
              help="Write paper-style summary tables (HR/CI, medians, pairwise p)"),
  make_option(c("--repro"), type="logical", default=TRUE,
              help="Write sessionInfo + input hashes + manifests (default: TRUE)"),
  make_option(c("--seed"), type="integer", default=1,
              help="Random seed for bootstrap")
)
opt <- parse_args(OptionParser(option_list=option_list))
set.seed(opt$seed)
input_dir <- dirname(opt$data)
timeROC_points <- parse_num_list(opt$timeROC_points)
if (length(timeROC_points) == 0) timeROC_points <- c(1, 2, 3, 5)

dir.create(opt$outdir, showWarnings=FALSE, recursive=TRUE)
dir.create(file.path(opt$outdir, "tables"), showWarnings=FALSE, recursive=TRUE)
dir.create(file.path(opt$outdir, "figures_main"), showWarnings=FALSE, recursive=TRUE)
dir.create(file.path(opt$outdir, "figures_supplementary"), showWarnings=FALSE, recursive=TRUE)
dir.create(file.path(opt$outdir, "logs"), showWarnings=FALSE, recursive=TRUE)

make_bic_k_selection_figure(opt$bic_file, opt$outdir)

if (isTRUE(opt$repro)) {
  sink(file.path(opt$outdir, "logs", "sessionInfo.txt"))
  print(sessionInfo())
  sink()
  if (requireNamespace("digest", quietly = TRUE)) {
    input_files <- c(opt$data, opt$clusters, opt$ipssm_clin, opt$ipssm_mut, opt$fig2_data, opt$bic_file)
    hashes <- data.frame(
      file = input_files,
      md5 = vapply(input_files, function(f) {
        if (file.exists(f)) digest::digest(file = f, algo = "md5") else NA_character_
      }, character(1)),
      stringsAsFactors = FALSE
    )
    write.csv(hashes, file.path(opt$outdir, "logs", "input_md5.csv"), row.names = FALSE)
  }
}

message("Reading data: ", opt$data)
dat <- suppressMessages(read_csv(opt$data, show_col_types = FALSE))
stopifnot("ID" %in% colnames(dat))
dat <- dat %>% distinct(ID, .keep_all = TRUE)
n_main <- nrow(dat)

message("Reading clusters: ", opt$clusters)
clobj <- readRDS(opt$clusters)

# Best-effort extraction of membership vector/data.frame from marcs_9k.rds
extract_membership <- function(x) {
  if (is.data.frame(x) && all(c("ID","Cluster") %in% colnames(x))) return(x %>% select(ID, Cluster))
  if (is.list(x)) {
    # common patterns
    if (!is.null(x$clustermembership)) {
      cm <- x$clustermembership
      if (is.atomic(cm) && !is.null(names(cm))) {
        return(tibble(ID = names(cm), Cluster = as.integer(cm)))
      }
      if (is.data.frame(cm) && all(c("ID","Cluster") %in% colnames(cm))) {
        return(cm %>% select(ID, Cluster))
      }
    }
    if (!is.null(x$membership) && is.data.frame(x$membership) && all(c("ID","Cluster") %in% colnames(x$membership)))
      return(x$membership %>% select(ID, Cluster))
    if (!is.null(x$clusters) && is.data.frame(x$clusters) && all(c("ID","Cluster") %in% colnames(x$clusters)))
      return(x$clusters %>% select(ID, Cluster))
    if (!is.null(x$cluster_assignments) && is.data.frame(x$cluster_assignments) && all(c("ID","Cluster") %in% colnames(x$cluster_assignments)))
      return(x$cluster_assignments %>% select(ID, Cluster))
  }
  stop("Could not find cluster membership table with columns ID and Cluster inside marcs_9k.rds")
}
memb <- extract_membership(clobj) %>% distinct(ID, .keep_all = TRUE)

dat <- dat %>% left_join(memb, by="ID")
assert_no_row_increase(n_main, nrow(dat), "cluster join")

# Normalize cluster fields for downstream plots
cluster_results <- clobj
if ("Cluster" %in% colnames(dat)) {
  dat <- dat %>% rename(ClusterNum = Cluster)
}
if (!"ClusterNum" %in% colnames(dat)) {
  warning("No ClusterNum column found after join; downstream cluster plots may be skipped.")
  dat$ClusterNum <- NA_integer_
}
k <- length(unique(na.omit(dat$ClusterNum)))
# Global class label mapping (numeric cluster -> display label)
cluster_map9 <- c(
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
cluster_levels9 <- c(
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
cluster_levels9_full <- c(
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
cluster_short_to_full9 <- setNames(cluster_levels9_full, cluster_levels9)
cluster_family_map9 <- c(
  "TP53-complex" = "TP53-complex family",
  "RUNX1/BCOR high-blast" = "Aggressive MR classes",
  "spliceosome–chromatin myelodysplasia-related" = "Aggressive MR classes",
  "U2AF1/ASXL1 dysplastic" = "Aggressive MR classes",
  "NPM1-mutant AML" = "AML-defined / continuum classes",
  "oligomutated MDS/AML" = "AML-defined / continuum classes",
  "rearrangement-defined AML" = "AML-defined / continuum classes",
  "low-blast myelodysplastic/CMML-like" = "Low-blast dysplastic classes",
  "SF3B1-dominant low-blast MDS" = "Low-blast dysplastic classes"
)
class_family_levels9 <- c(
  "TP53-complex family",
  "Aggressive MR classes",
  "AML-defined / continuum classes",
  "Low-blast dysplastic classes"
)
cluster_palette9 <- c(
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

if (k > 0) {
  if (k == 9) {
    dat <- dat %>% mutate(Cluster = factor(cluster_map9[ClusterNum], levels = cluster_levels9))
  } else {
    lab <- LETTERS[1:k]
    dat <- dat %>% mutate(Cluster = factor(lab[ClusterNum], levels = lab))
  }
}

dat <- attach_external_bm_blasts(dat, input_dir, opt$outdir)

# ---------------------------
# Zero-leakage check + feature inventory
# ---------------------------
if (isTRUE(opt$zero_leakage_check)) {
  forbidden <- c("os_time","os_event","os","os_status","time","status","overall_survival",
                 "pfs_time","pfs_event","pfs_years","pfs_status","followup","surv","death",
                 "lfs_years","lfs_status")
  feat_cols <- get_feature_cols(dat, cluster_results)
  bad <- intersect(tolower(feat_cols), tolower(forbidden))
  if (length(bad) > 0) {
    stop("LEAKAGE: outcome columns inside features: ", paste(bad, collapse = ", "))
  }
  # Also audit cluster object data matrix if present
  if (!is.null(cluster_results$data)) {
    bad2 <- intersect(tolower(colnames(cluster_results$data)), tolower(forbidden))
    if (length(bad2) > 0) {
      stop("LEAKAGE: outcome columns inside cluster_results$data: ", paste(bad2, collapse = ", "))
    }
  }
  inv <- build_feature_inventory(feat_cols)
  # Add scoring and outcome columns if present
  scoring_cols <- intersect(c("IPSSM_risk","IPSSM_score","ELN2022_proxy","ELN2024LI_proxy"), colnames(dat))
  if (length(scoring_cols) > 0) {
    inv <- bind_rows(inv, data.frame(
      feature = scoring_cols,
      type = "score",
      used_for = "scoring",
      stringsAsFactors = FALSE
    ))
  }
  outcome_cols <- intersect(c("OS","OS_STATUS","PFS_YEARS","PFS_STATUS","LFS_YEARS","LFS_STATUS"), colnames(dat))
  if (length(outcome_cols) > 0) {
    inv <- bind_rows(inv, data.frame(
      feature = outcome_cols,
      type = "outcome",
      used_for = "outcome_only",
      stringsAsFactors = FALSE
    ))
  }
  write.csv(inv, file.path(opt$outdir, "tables", "feature_inventory.csv"), row.names = FALSE)
}

# ---------------------------
# IPSS-M recalculation (package ipssm)
# ---------------------------
recalc_ipssm <- function(dat_main, clin_path, mut_path, outdir) {

  if (!requireNamespace("ipssm", quietly = TRUE)) {
    message("ipssm package not installed: skipping IPSS-M recalculation.")
    return(dat_main)
  }

  message("Reading IPSS-M clinical file: ", clin_path)
  clin <- suppressMessages(read_tsv(clin_path, show_col_types = FALSE)) %>%
    distinct(ID, .keep_all = TRUE)

  message("Reading IPSS-M mutation file: ", mut_path)
  mut <- suppressMessages(read_tsv(mut_path, show_col_types = FALSE)) %>%
    distinct(ID, .keep_all = TRUE)

  gene.var <- c(
    "MLL_PTD","FLT3","ASXL1","CBL","DNMT3A","ETV6","EZH2","IDH2","KRAS","NPM1","NRAS",
    "RUNX1","SF3B1","SRSF2","U2AF1","BCOR","BCORL1","CEBPA","ETNK1","GATA2","GNB1",
    "IDH1","NF1","PHF6","PPM1D","PRPF8","PTPN11","SETBP1","STAG2","WT1"
  )

  # Keep only IDs that exist in main data (no row increase allowed)
  base_cols <- unique(c(
    "ID", "HB", "PLT", "BM_BLAST", "BM_BLASTS",
    "-5", "-7", "-17", "complex", "+8", "inv(16)", "inv(3)",
    "t(15;17)", "t(6;9)", "t(8;21)", "t(9;11)", "t(9;22)", "t(v;11)",
    "TP53", gene.var
  ))
  base <- dat_main %>% select(any_of(base_cols)) %>% distinct(ID, .keep_all = TRUE)
  n0 <- nrow(base)

  x <- base %>%
    left_join(clin, by="ID") %>%
    left_join(mut,  by="ID")
  assert_no_row_increase(n0, nrow(x), "IPSS-M clin+mut join")

  cyto_observed <- norm_cyto_ipssr(coalesce_cols(x, c("CYTO_IPSSR", "CYTO_IPSSR.y", "CYTO_IPSSR.x")))
  cyto_derived <- derive_cyto_ipssr_from_matrix(x)
  cyto_final <- dplyr::coalesce(cyto_observed, cyto_derived)
  cyto_source <- dplyr::case_when(
    !is.na(cyto_observed) ~ "observed",
    is.na(cyto_observed) & !is.na(cyto_derived) ~ "matrix_derived",
    TRUE ~ NA_character_
  )

  # Build ipssm input with required variables
  ipssm_in <- x %>%
    transmute(
      ID = ID,
      HB = as.numeric(coalesce_cols(., c("HB.y", "HB", "HB.x"))),
      PLT = as.numeric(coalesce_cols(., c("PLT.y", "PLT", "PLT.x"))),
      BM_BLAST = as.numeric(coalesce_cols(., c("BM_BLAST", "BM_BLAST.y", "BM_BLAST.x", "BM_BLASTS"))),

      # CYTO binaries required by ipssm::IPSSMread
      del5q = as.integer(col_or0(., "-5")),
      del7_7q = as.integer(col_or0(., "-7")),
      del17_17p = as.integer(col_or0(., "-17")),

      # complex: prefer binary from main matrix; fall back to clinical if present
      complex = {
        v <- suppressWarnings(as.integer(coalesce_cols(., c("complex.x", "complex", "complex.y"), default = NA)))
        v[!v %in% c(0L, 1L)] <- NA_integer_
        v
      },

      CYTO_IPSSR = cyto_final,
      CYTO_IPSSR_source = cyto_source,

      # TP53 vars required by ipssm::IPSSMread
      # TP53mut must be "0", "1", or "2 or more"
      TP53_any = suppressWarnings(as.integer(coalesce_cols(., c("TP53.y", "TP53", "TP53.x")))),
      TP53multi_any = suppressWarnings(as.integer(coalesce_cols(., c("TP53multi.y", "TP53multi", "TP53multi.x")))),
      TP53mut = case_when(
        !is.na(TP53multi_any) & TP53multi_any == 1L ~ "2 or more",
        (!is.na(TP53_any) & as.integer(TP53_any) == 1L) ~ "1",
        (!is.na(TP53_any) & as.integer(TP53_any) == 0L) ~ "0",
        TRUE ~ NA_character_
      ),
      # TP53maxvaf missing in your inputs -> keep NA (ipssm will compute best/mean/worst scenarios)
      TP53maxvaf = NA_real_,
      # TP53loh derived from chr17 status or del17 flag
      TP53loh = case_when(
        as.integer(col_or0(., "-17")) == 1L ~ 1L,
        !is.na(chr17) & chr17 %in% c("del", "cnloh", "iso17q") ~ 1L,
        !is.na(chr17) & chr17 == "normal" ~ 0L,
        TRUE ~ NA_integer_
      )
    )

  # Pull gene columns from mutation inputs first, then fall back to the main matrix.
  for (g in gene.var) {
    v <- coalesce_cols(x, c(paste0(g, ".y"), g, paste0(g, ".x")))
    if (length(v) == nrow(x)) {
      # coerce to 0/1/NA
      v <- suppressWarnings(as.integer(v))
      v[!v %in% c(0L, 1L)] <- NA_integer_
      ipssm_in[[g]] <- v
    } else {
      ipssm_in[[g]] <- NA_integer_
    }
  }

  # Restrict to rows with minimal required clinical/cyto fields present
  ipssm_ready <- ipssm_in %>%
    filter(!is.na(HB) & !is.na(PLT) & !is.na(BM_BLAST) & !is.na(CYTO_IPSSR))

  message(sprintf("IPSS-M: %d/%d rows have sufficient clinical+cyto to run ipssm.",
                  nrow(ipssm_ready), nrow(ipssm_in)))

  if (nrow(ipssm_ready) < 10) {
    message("Too few rows to run ipssm after filtering; skipping recalculation.")
    return(dat_main)
  }

  tmp <- tempfile(fileext = ".tsv")
  write_tsv(ipssm_ready, tmp)

  message("Recalculating IPSS-M using ipssm package (best/mean/worst scenarios).")
  dd <- ipssm::IPSSMread(tmp)
  dd.proc <- ipssm::IPSSMprocess(patientInput = dd)
  dd.res <- ipssm::IPSSMmain(patientProcess = dd.proc)

  # Keep outputs and join back by ID
  keep_cols <- c("ID",
                 "CYTO_IPSSR","CYTO_IPSSR_source",
                 "IPSSMscore_best","IPSSMscore_mean","IPSSMscore_worst",
                 "IPSSMcat_best","IPSSMcat_mean","IPSSMcat_worst")
  dd.out <- dd.res %>%
    as_tibble() %>%
    select(any_of(keep_cols))

  write_csv(dd.out, file.path(outdir, "tables", "IPSSM_recalculated_best_mean_worst.csv"))

  dat_main2 <- dat_main %>% left_join(dd.out, by="ID")
  assert_no_row_increase(nrow(dat_main), nrow(dat_main2), "IPSS-M join back to main")
  dat_main2
}

dat <- recalc_ipssm(dat, opt$ipssm_clin, opt$ipssm_mut, opt$outdir)
message("IPSS-M finished. Continuing with labels and plots...")

# ---------------------------
# Derived labels / proxies (for plots)
# ---------------------------
if ("WHO_2022" %in% colnames(dat)) dat$WHO_2022_input <- trim_chr(dat$WHO_2022)
if ("ICC" %in% colnames(dat)) dat$ICC_input <- trim_chr(dat$ICC)
if (!"WHO_2022_final" %in% colnames(dat) && "WHO_2022_input" %in% colnames(dat)) dat$WHO_2022_final <- dat$WHO_2022_input
if (!"ICC_final" %in% colnames(dat) && "ICC_input" %in% colnames(dat)) dat$ICC_final <- dat$ICC_input

# Optional high-confidence overrides if key genetics columns exist
for (cc in c("t(15;17)","t(8;21)","inv(16)","inv(3)","t(6;9)","t(v;11)","t(9;11)","t(9;22)","NPM1","TP53")) {
  if (cc %in% colnames(dat)) dat[[cc]] <- as01(dat[[cc]])
}
if ("WHO_2022_final" %in% colnames(dat)) {
  dat <- dat %>%
    mutate(
      WHO_2022_final = case_when(
        get01(., "t(15;17)") == 1L ~ "AML t(15;17)",
        get01(., "t(8;21)")  == 1L ~ "AML t(8;21)",
        get01(., "inv(16)")  == 1L ~ "AML inv(16)",
        get01(., "inv(3)")   == 1L ~ "AML inv(3)",
        get01(., "t(6;9)")   == 1L ~ "AML t(6;9)",
        get01(., "t(v;11)")  == 1L ~ "AML t(v;11)",
        get01(., "t(9;11)")  == 1L ~ "AML t(9;11)",
        get01(., "t(9;22)")  == 1L ~ "AML t(9;22)",
        TRUE ~ WHO_2022_final
      )
    )
}
if ("ICC_final" %in% colnames(dat)) {
  dat <- dat %>%
    mutate(
      ICC_final = case_when(
        get01(., "t(15;17)") == 1L ~ "AML with PML::RARA",
        get01(., "t(8;21)")  == 1L ~ "AML with RUNX1::RUNX1T1",
        get01(., "inv(16)")  == 1L ~ "AML with CBFB::MYH11",
        get01(., "inv(3)")   == 1L ~ "AML with MECOM rearrangement",
        (get01(., "NPM1") == 1L) & get01(., "TP53") != 1L ~ "AML with mutated NPM1",
        (get01(., "TP53") == 1L) ~ "AML with mutated TP53",
        TRUE ~ ICC_final
      )
    )
}

# AML flag (WHO_2022 or blasts if available)
if ("BM_BLASTS" %in% colnames(dat)) dat$BM_BLASTS <- as.integer(dat$BM_BLASTS)
dat$is_AML_flag <- ifelse(!is.na(dat$WHO_2022_input) & str_detect(dat$WHO_2022_input, "^AML"), TRUE,
                          ifelse(!is.na(dat$BM_BLASTS) & dat$BM_BLASTS == 2, TRUE, FALSE))
if ("WHO_2016" %in% colnames(dat)) dat$WHO_2016_input <- trim_chr(dat$WHO_2016)
dat$ELN_risk_eligible <- grepl("^PD", dat$ID) |
  (!is.na(dat$WHO_2016_input) & str_detect(dat$WHO_2016_input, "^AML"))

# ELN2022 proxy (only if AML)
mrg <- intersect(c("ASXL1","BCOR","EZH2","RUNX1","SF3B1","SRSF2","STAG2","U2AF1","ZRSR2"), colnames(dat))
has_mrg <- function(df) {
  if (length(mrg) == 0) return(rep(FALSE, nrow(df)))
  mat <- sapply(mrg, function(g) get01(df, g))
  rowSums(as.data.frame(mat), na.rm = TRUE) > 0
}
eln2022_proxy <- function(df) {
  fav_cbf_apl <- (get01(df, "t(8;21)") == 1L) | (get01(df, "inv(16)") == 1L) | (get01(df, "t(15;17)") == 1L)
  adv_struct  <- (get01(df, "inv(3)") == 1L) | (get01(df, "t(6;9)") == 1L) | (get01(df, "t(v;11)") == 1L) | (get01(df, "t(9;22)") == 1L)
  adv_cyto    <- (get01(df, "complex") == 1L) | (get01(df, "-5") == 1L) | (get01(df, "-7") == 1L) | (get01(df, "-17") == 1L)
  adv_tp53    <- (get01(df, "TP53") == 1L)
  adv_mrg     <- has_mrg(df)
  fav_npm1    <- (get01(df, "NPM1") == 1L) & (get01(df, "FLT3") != 1L)
  inter_t911  <- (get01(df, "t(9;11)") == 1L)

  # ELN2022 Table 6 hierarchy: adverse cytogenetics before NPM1 (footnote c); t(9;11) before concurrent adverse-risk
  # gene mutations (footnote f); myelodysplasia-related gene mutations not adverse with NPM1 without FLT3-ITD (footnote i)
  out <- rep(NA_character_, nrow(df))
  out[fav_cbf_apl] <- "Favorable"
  out[is.na(out) & (adv_struct | adv_cyto)] <- "Adverse"
  out[is.na(out) & inter_t911] <- "Intermediate"
  out[is.na(out) & adv_tp53] <- "Adverse"
  out[is.na(out) & fav_npm1] <- "Favorable"
  out[is.na(out) & adv_mrg] <- "Adverse"
  out[is.na(out)] <- "Intermediate"
  out
}
dat$ELN2022_proxy <- eln2022_proxy(dat)

# ELN2024 Less-Intensive proxy (only if AML)
eln2024li_proxy <- function(df) {
  tp53 <- (get01(df, "TP53") == 1L)
  sig  <- (get01(df, "FLT3") == 1L) | (get01(df, "NRAS") == 1L) | (get01(df, "KRAS") == 1L)
  npm1 <- (get01(df, "NPM1") == 1L)
  idh2 <- (get01(df, "IDH2") == 1L)
  idh1 <- (get01(df, "IDH1") == 1L)

  out <- rep(NA_character_, nrow(df))
  out[tp53] <- "Adverse"
  out[is.na(out) & npm1 & !sig & !tp53] <- "Favorable"
  out[is.na(out) & idh2 & !sig & !tp53] <- "Favorable"
  out[is.na(out) & idh1 & !tp53] <- "Favorable"
  out[is.na(out) & !tp53 & sig] <- "Intermediate"
  out[is.na(out) & !tp53 & !sig] <- "Favorable"
  out
}
dat$ELN2024LI_proxy <- eln2024li_proxy(dat)

# Treatment-aware risk assignment:
# non-intensive AML-like patients use ELN2024LI; all other AML-like patients use ELN2022.
dat <- assign_treatment_external(dat, input_dir)
dat <- apply_eln_treatment_rules(dat)

# Prefer mean IPSS-M category/score if present
if (!"IPSSM_risk" %in% colnames(dat)) dat$IPSSM_risk <- NA_character_
if (!"IPSSM_score" %in% colnames(dat)) dat$IPSSM_score <- NA_real_
if ("IPSSMcat_mean" %in% colnames(dat)) dat$IPSSM_risk <- ifelse(is.na(dat$IPSSM_risk), norm_ipssm_label(dat$IPSSMcat_mean), dat$IPSSM_risk)
if ("IPSSMscore_mean" %in% colnames(dat)) dat$IPSSM_score <- ifelse(is.na(dat$IPSSM_score), dat$IPSSMscore_mean, dat$IPSSM_score)
if ("IPSSM" %in% colnames(dat)) dat$IPSSM_risk <- ifelse(is.na(dat$IPSSM_risk), norm_ipssm_label(dat$IPSSM), dat$IPSSM_risk)
if ("IPSSM_SCORE" %in% colnames(dat)) dat$IPSSM_score <- ifelse(is.na(dat$IPSSM_score), as.numeric(dat$IPSSM_SCORE), dat$IPSSM_score)
if ("IPSSMcat" %in% colnames(dat)) dat$IPSSM_risk <- ifelse(is.na(dat$IPSSM_risk), norm_ipssm_label(dat$IPSSMcat), dat$IPSSM_risk)
if ("IPSSMscore" %in% colnames(dat)) dat$IPSSM_score <- ifelse(is.na(dat$IPSSM_score), as.numeric(dat$IPSSMscore), dat$IPSSM_score)
if ("IPSSM_CATEGORY_CCF" %in% colnames(dat)) dat$IPSSM_risk <- ifelse(is.na(dat$IPSSM_risk), norm_ipssm_label(dat$IPSSM_CATEGORY_CCF), dat$IPSSM_risk)
if ("IPSSM_SCORE_CCF" %in% colnames(dat)) dat$IPSSM_score <- ifelse(is.na(dat$IPSSM_score), as.numeric(dat$IPSSM_SCORE_CCF), dat$IPSSM_score)
if ("ELN2022_IPSSM" %in% colnames(dat)) {
  ipssm_from_combined <- ifelse(grepl("^IPSSM", as.character(dat$ELN2022_IPSSM)), dat$ELN2022_IPSSM, NA_character_)
  dat$IPSSM_risk <- ifelse(is.na(dat$IPSSM_risk), norm_ipssm_label(ipssm_from_combined), dat$IPSSM_risk)
}
dat$IPSSM_risk <- norm_ipssm_label(dat$IPSSM_risk)

# ---------------------------
# Main Figures (1–5) + Survival Tables
# ---------------------------
if (all(c("OS", "OS_STATUS") %in% colnames(dat)) && k > 0) {
  # Plot-friendly cluster labels.
  cluster_labels9 <- cluster_levels9
  cluster_labels9_fig1 <- cluster_levels9
  if (k == 9) {
    dat$ClusterPlot <- factor(cluster_map9[dat$ClusterNum], levels = cluster_levels9)
    dat$ClusterPlotFig1 <- factor(cluster_map9[dat$ClusterNum], levels = cluster_levels9)
  } else {
    dat$ClusterPlot <- factor(dat$Cluster)
    dat$ClusterPlotFig1 <- factor(dat$Cluster)
  }

  # Merge PFS outcome columns when available.
  full_data <- dat
  if (file.exists(opt$ipssm_clin)) {
    clin <- suppressMessages(read_tsv(opt$ipssm_clin, show_col_types = FALSE))
    if (all(c("PFS_YEARS","PFS_STATUS") %in% colnames(clin))) {
      full_data <- full_data %>% left_join(clin %>% select(ID, PFS_YEARS, PFS_STATUS), by = "ID")
    }
  }
  full_data$PFS_YEARS <- suppressWarnings(as.numeric(col_first(full_data, c("PFS_YEARS", "PFS_TIME", "PFS_time", "LFS_YEARS"))))
  full_data$PFS_STATUS <- as01(col_first(full_data, c("PFS_STATUS", "PFS_EVENT", "PFS_event", "LFS_STATUS")))
  full_data_all_survival <- full_data
  full_data <- assign_treatment_external(full_data, input_dir)
  full_data <- apply_eln_treatment_rules(full_data)
  full_data$ELN2022_plot <- norm_eln_label(full_data$ELN2022_proxy, "ELN2022")
  full_data$ELN2024_plot <- norm_eln_label(full_data$ELN2024LI_proxy, "ELN2024")
  full_data$IPSSM_risk_plot <- norm_ipssm_label(full_data$IPSSM_risk)

  risk_scores_all <- full_data %>%
    transmute(
      ID = ID,
      MARCS_class = as.character(ClusterPlot),
      ELN2022_risk = ELN2022_plot,
      ELN2024_risk = ELN2024_plot,
      IPSSM_risk = IPSSM_risk_plot,
      IPSSM_score = suppressWarnings(as.numeric(IPSSM_score))
    )
  write_csv(risk_scores_all, file.path(opt$outdir, "tables", "RiskScores_ELN2022_ELN2024_IPSSM_all_7180.csv"))

  # ------------------------- Cohort / era / panel effect -------------------------
  cohort_info <- infer_cohort(full_data, opt$cohort_col, opt$cohort_from_id)
  if (!is.null(cohort_info)) {
    full_data$cohort <- cohort_info$values
    if (!is.null(full_data$ClusterPlot)) {
      tab <- prop.table(table(full_data$ClusterPlot, full_data$cohort), margin = 2)
      write.csv(as.data.frame(tab), file.path(opt$outdir, "tables", "cluster_by_cohort_prop.csv"), row.names = FALSE)
      if (nrow(tab) > 1 && ncol(tab) > 1) {
        chisq_res <- try(chisq.test(table(full_data$ClusterPlot, full_data$cohort)), silent = TRUE)
        if (!inherits(chisq_res, "try-error")) {
          write.csv(data.frame(statistic = chisq_res$statistic, p = chisq_res$p.value),
                    file.path(opt$outdir, "tables", "cluster_by_cohort_chisq.csv"), row.names = FALSE)
        }
      }
    }
    if (isTRUE(opt$loco) && "OS" %in% colnames(full_data) && "OS_STATUS" %in% colnames(full_data)) {
      coh <- unique(full_data$cohort)
      res <- lapply(coh, function(cc) {
        d <- full_data[full_data$cohort != cc, , drop = FALSE]
        d <- d[!is.na(d$OS) & !is.na(d$OS_STATUS) & !is.na(d$ClusterPlot), , drop = FALSE]
        if (nrow(d) < 50) return(NULL)
        fit <- try(survival::coxph(survival::Surv(OS, OS_STATUS) ~ factor(ClusterPlot), data = d), silent = TRUE)
        if (inherits(fit, "try-error")) return(NULL)
        a <- try(anova(fit), silent = TRUE)
        if (inherits(a, "try-error")) return(NULL)
        data.frame(heldout = cc, LR = a[2, "LR Chisq"], p = a[2, "Pr(>Chi)"])
      })
      res <- do.call(rbind, res)
      if (!is.null(res)) {
        write.csv(res, file.path(opt$outdir, "tables", "LOCO_cluster_OS.csv"), row.names = FALSE)
      }
    }
  }

  # ------------------------- Missingness / selection bias -------------------------
  if (isTRUE(opt$missingness)) {
    miss_feat <- sort(colMeans(is.na(full_data)), decreasing = TRUE)
    write.csv(data.frame(feature = names(miss_feat), miss = miss_feat),
              file.path(opt$outdir, "tables", "missing_by_feature.csv"), row.names = FALSE)
    full_data$miss_frac <- rowMeans(is.na(full_data))
    write.csv(full_data[, c("ID","miss_frac")], file.path(opt$outdir, "tables", "missing_by_patient.csv"), row.names = FALSE)

    essential_cols <- intersect(c("OS","OS_STATUS","ClusterPlot"), colnames(full_data))
    if (length(essential_cols) > 0) {
      full_data$complete_case <- complete.cases(full_data[, essential_cols, drop = FALSE])
      if (requireNamespace("tableone", quietly = TRUE)) {
        vars <- intersect(c("AGE","HB","PLT","WBC","BM_BLASTS_PCT","BM_BLASTS"), colnames(full_data))
        if (length(vars) > 0) {
          tab1 <- tableone::CreateTableOne(vars = vars, strata = "complete_case", data = full_data, test = FALSE)
          capture.output(print(tab1, smd = TRUE),
                         file = file.path(opt$outdir, "tables", "baseline_included_vs_excluded.txt"))
        }
      }
    }
    # Sensitivity placeholder: unknown encoding (not applied if no imputation strategy)
    write_csv(data.frame(note = "Unknown-encoding sensitivity not applied (no imputation strategy specified)."),
              file.path(opt$outdir, "tables", "missingness_sensitivity_note.csv"))
  }

  # ------------------------- Robustness: clinical distributions by cluster -------------------------
  if (isTRUE(opt$robustness)) {
    clin_vars <- intersect(c("AGE","HB","PLT","WBC","BM_BLASTS_PCT","BM_BLASTS"), colnames(full_data))
    if (length(clin_vars) > 0 && "ClusterPlot" %in% colnames(full_data)) {
      kw <- lapply(clin_vars, function(v) {
        d <- full_data[!is.na(full_data[[v]]) & !is.na(full_data$ClusterPlot), , drop = FALSE]
        if (nrow(d) < 50) return(NULL)
        p <- try(kruskal.test(d[[v]] ~ d$ClusterPlot)$p.value, silent = TRUE)
        if (inherits(p, "try-error")) p <- NA_real_
        data.frame(variable = v, p_kruskal = p)
      })
      kw <- do.call(rbind, kw)
      if (!is.null(kw)) {
        write.csv(kw, file.path(opt$outdir, "tables", "clinical_by_cluster_kruskal.csv"), row.names = FALSE)
      }
      # Optional ARI if assignment function exists
      if (exists("assign_clusters_marcs")) {
        try({
          datB <- full_data
          if ("HB" %in% colnames(datB)) datB$HB_bin <- as.integer(datB$HB < 10)
          if ("PLT" %in% colnames(datB)) datB$PLT_bin <- as.integer(datB$PLT < 100)
          if ("WBC" %in% colnames(datB)) datB$WBC_bin <- as.integer(datB$WBC < 10)
          if ("BM_BLASTS_PCT" %in% colnames(datB)) {
            datB$BLAST_bin <- cut(datB$BM_BLASTS_PCT, c(-Inf,5,10,20,Inf), right = FALSE)
          } else if ("BM_BLASTS" %in% colnames(datB)) {
            datB$BLAST_bin <- cut(datB$BM_BLASTS, c(-Inf,5,10,20,Inf), right = FALSE)
          }
          clB <- assign_clusters_marcs(datB, cluster_results)
          if (requireNamespace("mclust", quietly = TRUE)) {
            ari <- mclust::adjustedRandIndex(dat$ClusterNum, clB)
            write.csv(data.frame(ARI = ari), file.path(opt$outdir, "tables", "cluster_stability_ARI.csv"), row.names = FALSE)
          }
        }, silent = TRUE)
      } else {
        write.csv(data.frame(note = "ARI not computed: assign_clusters_marcs() not available."),
                  file.path(opt$outdir, "tables", "cluster_stability_ARI.csv"), row.names = FALSE)
      }
    }
  }

  # ------------------------- Figure 1: networks + genetics stacked -------------------------
  message("Figure 1: networks + genetics barplot (may take a while).")
  do_fig1 <- requireNamespace("clustNet", quietly = TRUE) &&
    requireNamespace("entropy", quietly = TRUE) &&
    requireNamespace("ggpubr", quietly = TRUE) &&
    requireNamespace("reshape2", quietly = TRUE)

  if (do_fig1) {
    suppressPackageStartupMessages({
      library(clustNet)
      library(entropy)
    })

    # Standardize common cyto labels if present
    rename_if_present <- function(df, old, new) {
      if (old %in% colnames(df)) {
        colnames(df)[colnames(df) == old] <- new
      } else {
        old2 <- make.names(old)
        if (old2 %in% colnames(df)) colnames(df)[colnames(df) == old2] <- new
      }
      df
    }

    for (nm in c("+8", "-Y", "del(5q)/-5", "del(7q)/-7", "del(17p)/-17",
                "inv(16)", "inv(3)", "t(6;9)", "t(8;21)", "t(9;11)", "t(9;22)", "t(v;11)",
                "t(15;17)", "complex", "-5", "-7", "-17")) {
      dat <- rename_if_present(dat, nm, nm)
      if (!is.null(cluster_results$data)) cluster_results$data <- rename_if_present(cluster_results$data, nm, nm)
      if (!is.null(cluster_results$DAGs)) {
        for (i in seq_along(cluster_results$DAGs)) {
          dag <- cluster_results$DAGs[[i]]
          if (!is.null(rownames(dag))) {
            rn <- rownames(dag)
            rn[rn == make.names(nm)] <- nm
            rownames(dag) <- rn
          }
          if (!is.null(colnames(dag))) {
            cn <- colnames(dag)
            cn[cn == make.names(nm)] <- nm
            colnames(dag) <- cn
          }
          cluster_results$DAGs[[i]] <- dag
        }
      }
    }

    # Build mut_cov_data
    index_remove <- which(colnames(dat) %in% c("ID","OS","OS_STATUS","WHO_2016","WHO_2022","WHO_2022_input","WHO_2022_final",
                                              "ICC","ICC_input","ICC_final","ELN2022_IPSSM","ClusterNum","Cluster",
                                              "ELN2022_proxy","ELN2024LI_proxy","IPSSM_risk","IPSSM_score","IPSSM_risk_clin","IPSSM_score_clin",
                                              "ClusterPlot","ClusterPlotFig1"))
    mut_cov_data <- dat[, -index_remove, drop=FALSE]

    # Node colors (genes, cyto, labs, demo)
    genes <- intersect(c("ASXL1","BCOR","CBL","CUX1","DNMT3A","ETV6","EZH2","GATA2","GNAS","IDH1","JAK2","KIT","KRAS","MPL","NF1","NPM1",
                         "PHF6","PTPN11","RAD21","RUNX1","SF3B1","SRSF2","STAG2","TET2","TP53","U2AF1","WT1","ZRSR2","IDH2","NRAS","CEBPA","FLT3"),
                       colnames(mut_cov_data))
    cyto <- colnames(mut_cov_data)[str_detect(colnames(mut_cov_data), "^\\+") |
                                     str_detect(colnames(mut_cov_data), "^\\-") |
                                     str_detect(colnames(mut_cov_data), "^inv") |
                                     str_detect(colnames(mut_cov_data), "^t\\(") |
                                     str_detect(colnames(mut_cov_data), "complex")]
    labs <- intersect(c("HB","PLT","WBC","BM_BLASTS"), colnames(mut_cov_data))
    demo <- intersect(c("AGE","SEX"), colnames(mut_cov_data))

    node_colours <- setNames(rep("#92a8d1", ncol(mut_cov_data)), colnames(mut_cov_data))
    node_colours[intersect(cyto, names(node_colours))] <- "#064273"
    node_colours[intersect(labs, names(node_colours))] <- "#ff727c"
    node_colours[intersect(demo, names(node_colours))] <- "grey25"

    boost_network_feature_text <- function(p, delta = 0.35) {
      for (ii in seq_along(p$layers)) {
        if (inherits(p$layers[[ii]]$geom, "GeomText")) {
          current <- p$layers[[ii]]$aes_params$size
          if (is.null(current) || !is.finite(current)) current <- 2.3
          p$layers[[ii]]$aes_params$size <- current + delta
        }
      }
      p
    }

    plot_clusters2 <- function(cluster_results, node_colours = "#fdae61", scale_entropy = TRUE, directed = FALSE) {
      data <- as.data.frame(cluster_results$data)
      if (is.null(data) || ncol(data) == 0) data <- mut_cov_data
      k_clust <- length(cluster_results$DAGs)
      total_entropies <- sapply(data, function(x) entropy::entropy(table(x)))
      diff_entropies <- matrix(NA, nrow = k_clust, ncol = ncol(data))
      for (nn in 1:k_clust) {
        cluster_data <- data[cluster_results$clustermembership == nn, , drop=FALSE]
        cluster_entropies <- sapply(cluster_data, function(x) entropy::entropy(table(x)))
        diff_entropies[nn, ] <- cluster_entropies - total_entropies
      }
      node_size <- NULL
      if (scale_entropy) {
        node_size_percentage <- 1 - (diff_entropies + abs(min(diff_entropies, na.rm=TRUE))) /
          (max(diff_entropies, na.rm=TRUE) + abs(min(diff_entropies, na.rm=TRUE)))
        node_size <- 1.5 + node_size_percentage * 6
      }
      p_list <- list()
      for (ii in 1:k_clust) {
        my_DAG <- cluster_results$DAGs[[ii]]
        nc <- node_colours
        if (!is.null(rownames(my_DAG))) {
          nc <- nc[rownames(my_DAG)]
        }
        if (length(nc) != nrow(my_DAG)) {
          nc <- rep("#92a8d1", nrow(my_DAG))
        } else {
          nc[is.na(nc)] <- "#92a8d1"
        }
        p_list[[ii]] <- clustNet::nice_DAG_plot(my_DAG, print_direct = FALSE,
                                                node_size = node_size[ii,], node_colours = nc,
                                                directed = directed) %>%
          boost_network_feature_text(delta = 0.35)
      }
      if (k_clust == 9) {
        order_idx <- match(cluster_levels9, cluster_map9)
        p_list <- p_list[order_idx]
        lab <- cluster_levels9
      } else {
        lab <- LETTERS[1:k_clust]
      }
      lab <- wrap_cluster_label(lab, width = 18)
      p_list <- Map(function(p, title) {
        p +
          labs(title = title) +
          theme(
            plot.title = element_text(size = 10.5, face = "bold", hjust = 0.5, lineheight = 0.9),
            plot.margin = margin(16, 4, 4, 4)
          )
      }, p_list, lab)
      ggpubr::ggarrange(plotlist = p_list, ncol=3, nrow=3)
    }

    # Sampling-based simplified networks (BiDAG)
    plot_clusters2_sampling <- function(cluster_results, node_colours = "#fdae61", scale_entropy = FALSE, directed = FALSE) {
      if (!requireNamespace("ggpubr", quietly = TRUE)) {
        stop("Package \"ggpubr\" must be installed to use this function.", call. = FALSE)
      }
      data <- as.data.frame(cluster_results$data)
      node_size <- NULL
      if (!is.null(data)) {
        k_clust <- length(cluster_results$DAGs)
        total_entropies <- sapply(data, function(x) entropy::entropy(table(x)))
        cluster_dim <- c()
        diff_entropies <- matrix(NA, nrow = k_clust, ncol = ncol(data))
        binary_frequency <- matrix(NA, nrow = k_clust, ncol = ncol(data))
        for (nn in 1:k_clust) {
          cluster_data <- data[cluster_results$clustermembership == nn, ]
          cluster_dim[nn] <- dim(cluster_data)[1]
          cluster_entropies <- sapply(cluster_data, function(x) entropy::entropy(table(x)))
          diff_entropies[nn, ] <- cluster_entropies - total_entropies
          binary_frequency[nn, ] <- sapply(cluster_data, function(x) sum(x))
        }
        binary_frequency <- sweep(binary_frequency, 1, cluster_dim, FUN = "/")
        max_col_values <- apply(binary_frequency, 2, max)
        node_size_percentage_frequ <- sweep(binary_frequency, 2, max_col_values, FUN = "/")
        node_size <- 1.5 + node_size_percentage_frequ * 4
        if (scale_entropy) {
          node_size_percentage <- 1 - (diff_entropies + abs(min(diff_entropies, na.rm=TRUE))) /
            (max(diff_entropies, na.rm=TRUE) + abs(min(diff_entropies, na.rm=TRUE)))
          node_size <- 1.5 + node_size_percentage * 6
        }
      }
      p_list <- list()
      k_clust <- length(cluster_results$DAGs)
      for (ii in 1:k_clust) {
        my_DAG <- cluster_results$DAGs[[ii]]
        nc <- node_colours
        if (!is.null(rownames(my_DAG))) {
          nc <- nc[rownames(my_DAG)]
        }
        if (length(nc) != nrow(my_DAG)) {
          nc <- rep("#92a8d1", nrow(my_DAG))
        } else {
          nc[is.na(nc)] <- "#92a8d1"
        }
        p_list[[ii]] <- clustNet::nice_DAG_plot(my_DAG, print_direct = FALSE,
                                                node_size = node_size[ii, ], node_colours = nc,
                                                directed = directed) %>%
          boost_network_feature_text(delta = 0.35)
      }
      if (k_clust == 9) {
        order_idx <- match(cluster_levels9, cluster_map9)
        p_list <- p_list[order_idx]
        lab <- cluster_levels9
      } else {
        lab <- LETTERS[1:k_clust]
      }
      lab <- wrap_cluster_label(lab, width = 18)
      p_list <- Map(function(p, title) {
        p +
          labs(title = title) +
          theme(
            plot.title = element_text(size = 10.5, face = "bold", hjust = 0.5, lineheight = 0.9),
            plot.margin = margin(16, 4, 4, 4)
          )
      }, p_list, lab)
      ggpubr::ggarrange(plotlist = p_list, ncol = 3, nrow = 3)
    }

    run_sampling_and_plot <- function(
        cluster_output,
        score_type   = "bdecat",
        n_bg         = 2,
        bdepar       = list(chi = 0.5, edgepf = 8),
        iterations   = 1e5,
        threshold    = 0.90,
        node_colours = "#fdae61",
        scale_entropy = FALSE,
        directed     = TRUE
    ) {
      if (!requireNamespace("BiDAG", quietly = TRUE)) {
        stop("Package \"BiDAG\" must be installed to run sampling.", call. = FALSE)
      }
      if (!requireNamespace("ggpubr", quietly = TRUE)) {
        stop("Package \"ggpubr\" must be installed to use plot_clusters2_sampling().", call. = FALSE)
      }
      if (is.null(cluster_output$data)) {
        stop("cluster_output$data is missing; BiDAG sampling needs the original data matrix.", call. = FALSE)
      }
      n_total <- ncol(cluster_output$data)
      n <- n_total - n_bg
      k_clust <- length(cluster_output$DAGs)
      sampled_DAGs <- vector("list", length = k_clust)

      message("Starting MCMC sampling for ", k_clust, " clusters...")
      for (k in seq_len(k_clust)) {
        message("  → Cluster ", k, " of ", k_clust, " …")
        clusterDAG <- cluster_output$DAGs[[k]]
        # Use membership probabilities when available; otherwise use hard assignments.
        weightvector <- NULL
        if (!is.null(cluster_output$probs)) {
          weightvector <- cluster_output$probs[, k]
        } else if (!is.null(cluster_output$clustermembership)) {
          memb <- cluster_output$clustermembership
          if (!is.null(rownames(cluster_output$data)) && !is.null(names(memb))) {
            memb <- memb[rownames(cluster_output$data)]
          }
          weightvector <- as.numeric(memb == k)
          weightvector[is.na(weightvector)] <- 0
        }
        if (is.null(weightvector) || length(weightvector) != nrow(cluster_output$data)) {
          stop("Unable to construct weightvector for cluster sampling (missing probs or mismatched membership length).", call. = FALSE)
        }
        scorepar <- BiDAG::scoreparameters(
          score_type,
          as.data.frame(cluster_output$data),
          edgepmat       = NULL,
          weightvector   = weightvector,
          bdepar         = bdepar,
          bgnodes        = (n + 1):(n + n_bg)
        )
        ord_start <- BiDAG:::orderdag(clusterDAG)
        space_matrix <- clusterDAG | t(as.matrix(clusterDAG))
        iterativefit <- BiDAG::learnBN(
          scorepar,
          algorithm  = "orderIter",
          startpoint = ord_start, hardlimit = 20,
          iterpar    = list(addspace = space_matrix)
        )
        sample1 <- BiDAG::sampleBN(
          scorepar,
          algorithm  = "partition",
          iterations = iterations,
          scoretable = iterativefit,
          startpoint = clusterDAG
        )
        sample2 <- BiDAG::sampleBN(
          scorepar,
          algorithm  = "partition",
          iterations = iterations,
          scoretable = iterativefit,
          startpoint = clusterDAG
        )
        edge_posterior <- lapply(list(sample1, sample2), BiDAG::edgep, pdag = TRUE)
        avg_posterior <- Reduce("+", edge_posterior) / length(edge_posterior)
        high_posterior_adj <- 1 * (avg_posterior > threshold)
        if (!is.null(rownames(clusterDAG))) {
          rownames(high_posterior_adj) <- rownames(clusterDAG)
          colnames(high_posterior_adj) <- colnames(clusterDAG)
        }
        sampled_DAGs[[k]] <- high_posterior_adj
      }
      message("Sampling complete. Now plotting all clusters …")
      cluster_output$DAGs <- sampled_DAGs
      plot_clusters2_sampling(
        cluster_results = cluster_output,
        node_colours    = node_colours,
        scale_entropy   = scale_entropy,
        directed        = directed
      )
    }

    netplot2 <- plot_clusters2(cluster_results, directed = FALSE, node_colours = node_colours)
    sampled_plot_for_fig1 <- NULL
    if (isTRUE(opt$sample_networks)) {
      n_bg_use <- if (!is.null(cluster_results$n_bg)) as.integer(cluster_results$n_bg) else 2
      bdepar_use <- list(chi = opt$sample_chi, edgepf = opt$sample_edgepf)
      sampled_plot_for_fig1 <- try(run_sampling_and_plot(
        cluster_output = cluster_results,
        node_colours = node_colours,
        iterations = opt$sample_iterations,
        threshold = opt$sample_threshold,
        bdepar = bdepar_use,
        n_bg = n_bg_use,
        directed = FALSE
      ), silent = TRUE)
      if (!inherits(sampled_plot_for_fig1, "try-error")) {
        netplot2 <- sampled_plot_for_fig1
      } else {
        warning("Sampling networks failed: ", as.character(sampled_plot_for_fig1))
        sampled_plot_for_fig1 <- NULL
      }
    }

    # Density plot (2D reduction) using clustNet::density_plot (optional, slow)
    if (isTRUE(opt$density_plot)) {
      if ("density_plot" %in% getNamespaceExports("clustNet")) {
        message("Density plot: computing (slow)...")
        k_clust_plot <- length(cluster_results$DAGs)
        dens_base <- file.path(opt$outdir, "figures_main", "Fig1_density_plot")
        density_width <- if (k_clust_plot == 9) 12 else 10
        density_height <- 8
        tmp_png <- tempfile(fileext = ".png")
        png(tmp_png, width = density_width, height = density_height, units = "in", res = 300, type = "cairo-png")
        grDevices::dev.control(displaylist = "enable")
        if (k_clust_plot == 9) {
          density_cols <- unname(cluster_palette9[cluster_map9])
          density_plot_marcs_named(cluster_results, colourys = density_cols,
                                   labels_map = cluster_map9, legend_width = 29)
        } else {
          density_cols <- scales::hue_pal()(k_clust_plot)
          clustNet::density_plot(cluster_results, colourys = density_cols)
        }
        rp <- recordPlot()
        dev.off()
        unlink(tmp_png)

        if (!is.null(rp)) {
          png(paste0(dens_base, ".png"), width = density_width, height = density_height, units = "in", res = 600, type = "cairo-png")
          replayPlot(rp); dev.off()
          tiff(paste0(dens_base, ".tiff"), width = density_width, height = density_height, units = "in", res = 600, compression = "none")
          replayPlot(rp); dev.off()
          pdf(paste0(dens_base, ".pdf"), width = density_width, height = density_height)
          replayPlot(rp); dev.off()
          postscript(paste0(dens_base, ".ps"), width = density_width, height = density_height, onefile = FALSE, horizontal = FALSE, paper = "special")
          replayPlot(rp); dev.off()
        }
      } else {
        warning("clustNet::density_plot not available; skipping density plot.")
      }
    }

    # Genetics stacked barplot
    tmplist <- data.frame(ClusterNum = cluster_results$clustermembership)
    tmplist$ID <- rownames(tmplist)
    if (is.null(tmplist$ID) || all(is.na(tmplist$ID))) tmplist$ID <- names(cluster_results$clustermembership)
    mutation_select <- dat %>% left_join(tmplist, by="ID")
    cluster_col <- NULL
    for (cc in c("ClusterNum", "ClusterNum.y", "ClusterNum.x", "Cluster")) {
      if (cc %in% colnames(mutation_select)) { cluster_col <- cc; break }
    }
    if (is.null(cluster_col)) {
      warning("No cluster column found in mutation_select; skipping Fig1 stacked barplot.")
    }
    mut_cols <- unique(c(genes, cyto))
    mut_cols <- mut_cols[mut_cols %in% colnames(mutation_select)]
    if (!is.null(cluster_col)) {
      subdata <- mutation_select[, c(cluster_col, mut_cols), drop=FALSE]
      mutation_sum <- aggregate(subdata[, mut_cols, drop=FALSE], by=list(ClusterNum=subdata[[cluster_col]]), FUN=sum, na.rm=TRUE)
      melted <- reshape2::melt(mutation_sum, id.vars="ClusterNum")
      if (k == 9) {
        melted$Cluster <- factor(cluster_map9[melted$ClusterNum], levels=cluster_levels9)
      } else {
        melted$Cluster <- factor(melted$ClusterNum)
      }
      feature_order <- melted %>%
        group_by(variable) %>%
        summarise(total = sum(value, na.rm = TRUE), .groups = "drop") %>%
        arrange(desc(total), variable) %>%
        pull(variable)
      melted$variable <- factor(melted$variable, levels = feature_order)

      my_colors <- cluster_palette9

      barplot_sum0 <- ggplot(melted, aes(x = variable, y = value, fill = Cluster)) +
        geom_bar(stat = "identity") +
        scale_fill_manual(values = my_colors) +
        xlab("Genes") + ylab("Sum of mutations") +
        theme_minimal() +
        theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
              axis.text.y = element_text(size = 12),
              axis.title.x = element_text(size = 0),
              axis.title.y = element_text(size = 12),
              legend.text = element_text(size = 8), legend.title = element_text(size = 9),
              legend.key.size = grid::unit(0.35, "cm")) +
        ggtitle(label = "Genetics")

      fig1_combined <- ggpubr::ggarrange(netplot2, barplot_sum0,
                                         ncol = 1, nrow = 2, labels = letters[1:2], heights = c(1, 0.32))
      save_base_plot_all(file.path(opt$outdir, "figures_main", "Fig1_networks_genetics"), 12, 16, function() {
        if (inherits(fig1_combined, "recordedplot")) {
          replayPlot(fig1_combined)
        } else {
          print(fig1_combined)
        }
      })

      if (isTRUE(opt$sample_networks) && !is.null(sampled_plot_for_fig1)) {
          fig1_sampled <- fig1_combined
          save_base_plot_all(file.path(opt$outdir, "figures_main", "Fig1_networks_genetics_sampled"), 12, 16, function() {
            if (inherits(fig1_sampled, "recordedplot")) {
              replayPlot(fig1_sampled)
            } else {
              print(fig1_sampled)
            }
          })
      }
    }
  } else {
    warning("Skipping Figure 1: missing clustNet/entropy/ggpubr/reshape2")
  }

  # ------------------------- Figure 2: risk Sankey + diagnosis barplots -------------------------
  message("Figure 2: risk Sankey + WHO/ICC diagnosis barplots from binarized_corrected.")
  if (file.exists(opt$fig2_data) &&
      requireNamespace("ggpubr", quietly = TRUE) &&
      requireNamespace("networkD3", quietly = TRUE) &&
      requireNamespace("webshot", quietly = TRUE) &&
      requireNamespace("png", quietly = TRUE)) {
    fig2_raw <- suppressMessages(read_csv(opt$fig2_data, show_col_types = FALSE)) %>%
      distinct(ID, .keep_all = TRUE)
    fig2_data <- fig2_raw %>% left_join(memb, by = "ID")
    assert_no_row_increase(nrow(fig2_raw), nrow(fig2_data), "Figure 2 cluster join")
    if ("Cluster" %in% colnames(fig2_data) && !"ClusterNum" %in% colnames(fig2_data)) {
      fig2_data <- fig2_data %>% rename(ClusterNum = Cluster)
    }
    fig2_eln2024_file <- file.path(dirname(opt$fig2_data), "patients_3scores.csv")
    if (file.exists(fig2_eln2024_file)) {
      fig2_eln2024 <- suppressMessages(read_csv(fig2_eln2024_file, show_col_types = FALSE)) %>%
        distinct(ID, .keep_all = TRUE) %>%
        transmute(ID, ELN2024_fig2 = norm_eln_label(ELN2024, "ELN2024"))
      fig2_data <- fig2_data %>% left_join(fig2_eln2024, by = "ID")
      assert_no_row_increase(nrow(fig2_raw), nrow(fig2_data), "Figure 2 ELN2024 join")
      message("Figure 2: ELN2024 patients added to Sankey: ",
              sum(!is.na(fig2_data$ELN2024_fig2)), "/", nrow(fig2_eln2024))
    } else {
      fig2_data$ELN2024_fig2 <- NA_character_
    }

    needed_fig2 <- c("ELN2022_IPSSM", "WHO_2016", "WHO_2022", "ICC", "ClusterNum")
    if (all(needed_fig2 %in% colnames(fig2_data))) {
      fig2_data <- fig2_data %>%
        mutate(
          ClusterPlot = factor(cluster_map9[ClusterNum], levels = cluster_levels9),
          RiskStrat_plot = if_else(!is.na(ELN2024_fig2), ELN2024_fig2, trim_chr(ELN2022_IPSSM)),
          WHO_2016 = trim_chr(WHO_2016),
          WHO_2022 = trim_chr(WHO_2022),
          ICC = trim_chr(ICC)
        )

      risk_levels_fig2 <- c(
        "ELN2022_adverse", "ELN2022_intermediate", "ELN2022_favorable",
        "ELN2024_adverse", "ELN2024_intermediate", "ELN2024_favorable",
        "IPSSM_Very-High", "IPSSM_High", "IPSSM_Moderate-High",
        "IPSSM_Moderate-Low", "IPSSM_Low", "IPSSM_Very-Low"
      )
      risk_palette_fig2 <- c(
        "ELN2022_adverse" = "#202020",
        "ELN2022_intermediate" = "#774411",
        "ELN2022_favorable" = "#DDAA77",
        "ELN2024_adverse" = "#702020",
        "ELN2024_intermediate" = "#C95F02",
        "ELN2024_favorable" = "#009E73",
        "IPSSM_Very-High" = "#440154",
        "IPSSM_High" = "#453581",
        "IPSSM_Moderate-High" = "#34618D",
        "IPSSM_Moderate-Low" = "#24878E",
        "IPSSM_Low" = "#88CCAA",
        "IPSSM_Very-Low" = "#77CC77"
      )
      diagnosis_family <- function(x) {
        xl <- tolower(as.character(x))
        dplyr::case_when(
          str_detect(xl, "^mds/aml") ~ "MDS/AML",
          str_detect(xl, "^aml") | str_detect(xl, "^acml") ~ "AML",
          str_detect(xl, "^mds") | str_detect(xl, "^lr-mds") | str_detect(xl, "^hr-mds") ~ "MDS",
          str_detect(xl, "^cmml") ~ "CMML",
          TRUE ~ "Other"
        )
      }
      diagnosis_severity <- function(x) {
        xl <- tolower(as.character(x))
        dplyr::case_when(
          str_detect(xl, "tp53|mrc|mr-|runx1|eb2|ib2|adverse|t\\(9;22\\)|inv\\(3\\)|t\\(v;11\\)|t\\(6;9\\)|complex") ~ 3L,
          str_detect(xl, "nos|eb1|ib1|mld|cmml|mds/aml|high") ~ 2L,
          TRUE ~ 1L
        )
      }
      make_diagnosis_palette <- function(levels_vec) {
        levels_vec <- as.character(levels_vec)
        family_specs <- list(
          "AML" = c("#F7B6A6", "#E05A3B", "#5C0012"),
          "MDS" = c("#BEE2E3", "#3195A3", "#004A5A"),
          "MDS/AML" = c("#D6B7E8", "#8257B3", "#39145E"),
          "CMML" = c("#CBE7B4", "#67A95D", "#265C2B"),
          "Other" = c("#E6C47A", "#B87A25", "#693B00")
        )
        fam <- diagnosis_family(levels_vec)
        sev <- diagnosis_severity(levels_vec)
        out <- setNames(rep("#B87A25", length(levels_vec)), levels_vec)
        for (f in unique(fam)) {
          idx <- which(fam == f)
          specs <- family_specs[[f]]
          if (is.null(specs)) specs <- family_specs[["Other"]]
          ord <- idx[order(sev[idx], levels_vec[idx], decreasing = FALSE)]
          ramp <- grDevices::colorRampPalette(specs)(max(length(ord), 3))
          out[ord] <- ramp[seq_along(ord)]
        }
        out
      }

      make_fig2_bar <- function(df, xvar, title, legend_title) {
        plot_df <- df %>%
          transmute(
            ClusterPlot = ClusterPlot,
            category = trim_chr(.data[[xvar]])
          ) %>%
          filter(!is.na(ClusterPlot), !is.na(category))
        category_levels <- names(sort(table(plot_df$category), decreasing = TRUE))
        plot_df$category <- factor(plot_df$category, levels = category_levels)
        counts <- plot_df %>% count(ClusterPlot, category, name = "n")
        pal <- make_diagnosis_palette(category_levels)
        ggplot(counts, aes(x = ClusterPlot, y = n, fill = category)) +
          geom_col(width = 0.76, color = NA) +
          scale_x_discrete(limits = cluster_levels9, labels = function(x) wrap_cluster_label(x, width = 14)) +
          scale_fill_manual(values = pal, breaks = category_levels, drop = FALSE) +
          labs(x = "MARCS classes", y = "Number of patients", title = title, fill = legend_title) +
          theme_marcs_minimal(base_size = 14) +
          theme(
            axis.text.x = element_text(size = 9.0, angle = 45, hjust = 1, vjust = 1, lineheight = 0.84),
            axis.text.y = element_text(size = 12.5),
            axis.title = element_text(size = 13.5),
            plot.title = element_text(size = 16, face = "bold"),
            legend.position = "right",
            legend.text = element_text(size = 10.3),
            legend.title = element_text(size = 12),
            legend.key.size = grid::unit(0.38, "cm"),
            legend.spacing.y = grid::unit(0.035, "cm"),
            plot.margin = margin(6, 6, 12, 6)
          ) +
          guides(fill = guide_legend(ncol = 2, byrow = TRUE))
      }

      sankey_counts <- fig2_data %>%
        filter(!is.na(RiskStrat_plot), RiskStrat_plot != "IPSSM_NA", !is.na(ClusterPlot)) %>%
        mutate(
          RiskStrat_plot = factor(RiskStrat_plot, levels = risk_levels_fig2),
          ClusterPlot = factor(ClusterPlot, levels = cluster_levels9)
        ) %>%
        count(RiskStrat_plot, ClusterPlot, name = "n") %>%
        filter(n > 0, !is.na(RiskStrat_plot), !is.na(ClusterPlot))

      if (nrow(sankey_counts) > 0) {
        write_csv(sankey_counts, file.path(opt$outdir, "tables", "Fig2_risk_to_marcs_counts.csv"))
        diag_counts <- bind_rows(
          fig2_data %>% count(classification = "WHO_2016", category = WHO_2016, ClusterPlot, name = "n"),
          fig2_data %>% count(classification = "WHO_2022", category = WHO_2022, ClusterPlot, name = "n"),
          fig2_data %>% count(classification = "ICC", category = ICC, ClusterPlot, name = "n")
        ) %>% filter(!is.na(category), !is.na(ClusterPlot))
        write_csv(diag_counts, file.path(opt$outdir, "tables", "Fig2_diagnosis_by_marcs_counts.csv"))

        present_risk <- risk_levels_fig2[risk_levels_fig2 %in% as.character(sankey_counts$RiskStrat_plot)]
        present_cluster <- cluster_levels9[cluster_levels9 %in% as.character(sankey_counts$ClusterPlot)]
        risk_color_keys <- setNames(names(risk_palette_fig2), names(risk_palette_fig2))
        cluster_color_keys <- setNames(paste0("MARCS_", seq_along(cluster_levels9)), cluster_levels9)
        links <- sankey_counts %>%
          transmute(
            source = as.character(RiskStrat_plot),
            target = as.character(ClusterPlot),
            link_group = unname(cluster_color_keys[as.character(ClusterPlot)]),
            Freq = n
          )
        nodes <- data.frame(
          name = c(present_risk, present_cluster),
          node_group = c(
            unname(risk_color_keys[present_risk]),
            unname(cluster_color_keys[present_cluster])
          ),
          stringsAsFactors = FALSE
        )
        links$Source <- match(links$source, nodes$name) - 1
        links$Target <- match(links$target, nodes$name) - 1
        links <- links[!is.na(links$Source) & !is.na(links$Target) & links$Freq > 0, ]
        colour_domain <- nodes$node_group
        colour_range <- c(
          unname(risk_palette_fig2[present_risk]),
          unname(cluster_palette9[present_cluster])
        )
        colour_range[is.na(colour_range)] <- "#C7C7C7"
        js_quote <- function(x) paste0('"', gsub('"', '\\"', x, fixed = TRUE), '"')
        colourScale <- paste0(
          'd3.scaleOrdinal().domain([',
          paste(js_quote(colour_domain), collapse = ","),
          ']).range([',
          paste(js_quote(colour_range), collapse = ","),
          '])'
        )
        sankey_widget <- networkD3::sankeyNetwork(
          Links = links, Nodes = nodes,
          Source = "Source", Target = "Target", Value = "Freq", NodeID = "name",
          NodeGroup = "node_group", LinkGroup = "link_group",
          fontSize = 28, nodeWidth = 30, nodePadding = 13, fontFamily = "Arial",
          iterations = 0, sinksRight = TRUE,
          margin = list(top = 20, right = 220, bottom = 45, left = 105),
          width = 1500, height = 2600,
          colourScale = colourScale
        )
        sankey_html <- file.path(opt$outdir, "figures_main", "Fig2_sankey_Risk_to_MARCS_networkD3.html")
        sankey_png <- file.path(opt$outdir, "figures_main", "Fig2_sankey_Risk_to_MARCS_networkD3.png")
        networkD3::saveNetwork(sankey_widget, sankey_html, selfcontained = FALSE)
        sankey_panel <- NULL
        phantom_ok <- tryCatch(webshot::is_phantomjs_installed(), error = function(e) FALSE)
        if (isTRUE(phantom_ok)) {
          try(webshot::webshot(sankey_html, sankey_png, vwidth = 1500, vheight = 2600), silent = TRUE)
          if (file.exists(sankey_png)) {
            sankey_img <- png::readPNG(sankey_png)
            sankey_grob <- grid::rasterGrob(sankey_img, interpolate = TRUE)
            sankey_panel <- ggplot() +
              theme_void() +
              annotation_custom(sankey_grob, xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf) +
              labs(x = "Risk category                                      MARCS class") +
              theme(
                axis.title.x = element_text(size = 17, face = "bold", color = "black"),
                plot.margin = margin(1, 1, 1, 1)
              )
          } else {
            warning("Figure 2 networkD3 Sankey PNG was not created; skipping combined panel.")
          }
        } else {
          warning("Skipping Figure 2 combined panel: PhantomJS is not available for networkD3 export.")
        }

        if (!is.null(sankey_panel)) {
          b2016 <- make_fig2_bar(fig2_data, "WHO_2016", "WHO 2016 diagnoses across MARCS classes", "WHO 2016")
          b2022 <- make_fig2_bar(fig2_data, "WHO_2022", "WHO 2022 diagnoses across MARCS classes", "WHO 2022")
          bicc <- make_fig2_bar(fig2_data, "ICC", "ICC diagnoses across MARCS classes", "ICC")
          right_col_fig2 <- ggpubr::ggarrange(
            b2016, b2022, bicc,
            ncol = 1, nrow = 3, labels = c("b", "c", "d"),
            font.label = list(size = 24, face = "bold")
          )
          fig2_combined <- ggpubr::ggarrange(
            sankey_panel, right_col_fig2,
            ncol = 2, widths = c(1.42, 1),
            labels = c("a", ""), font.label = list(size = 28, face = "bold")
          )
          save_plot_all(fig2_combined, file.path(opt$outdir, "figures_main", "Fig2_sankey_risk_diagnoses"), 18, 20)
        }
      } else {
        warning("Figure 2 Sankey data empty; skipping Fig2_sankey_risk_diagnoses.")
      }
    } else {
      warning("Skipping Figure 2: fig2_data lacks required columns: ", paste(setdiff(needed_fig2, colnames(fig2_data)), collapse = ", "))
    }
  } else {
    warning("Skipping Figure 2: missing fig2_data file or required packages ggpubr/networkD3/webshot/png.")
  }

  # ------------------------- Figure 3: OS/PFS 2x2 grid, 9 classes only -------------------------
  message("Figure 3: OS/PFS KM grids using the 9 MARCS classes.")
  if (requireNamespace("patchwork", quietly = TRUE)) {
    km_data <- if (exists("full_data_all_survival")) full_data_all_survival else full_data
    km_data <- km_data %>%
      mutate(
        ClusterPlot = factor(if (k == 9) cluster_map9[ClusterNum] else as.character(Cluster),
                             levels = if (k == 9) cluster_levels9 else levels(dat$Cluster))
      )

    fig3_breaks <- seq(0, 5, by = 1)
    fig3_format_p <- function(p) {
      if (!is.finite(p)) return(NA_character_)
      if (p < 0.0001) return("p < 0.0001")
      if (p < 0.01) return(paste0("p = ", signif(p, 2)))
      paste0("p = ", formatC(p, format = "f", digits = 2))
    }

    fig3_logrank_p <- function(df) {
      df <- df %>%
        filter(is.finite(time), !is.na(status), !is.na(ClusterPlot)) %>%
        mutate(ClusterPlot = droplevels(factor(ClusterPlot, levels = cluster_levels9)))
      if (nrow(df) == 0 || nlevels(df$ClusterPlot) < 2 || sum(df$status == 1, na.rm = TRUE) == 0) {
        return(NA_real_)
      }
      sdiff <- try(survival::survdiff(survival::Surv(time, status) ~ ClusterPlot, data = df), silent = TRUE)
      if (inherits(sdiff, "try-error")) return(NA_real_)
      stats::pchisq(sdiff$chisq, df = length(sdiff$n) - 1, lower.tail = FALSE)
    }

    fig3_km_df <- function(fit, group_levels) {
      s <- summary(fit, censored = TRUE)
      if (length(s$time) == 0) {
        return(data.frame(time = numeric(0), surv = numeric(0), n.censor = numeric(0), group = character(0)))
      }
      strata <- if (is.null(s$strata)) rep(group_levels[1], length(s$time)) else sub("^[^=]+=", "", as.character(s$strata))
      out <- data.frame(
        time = as.numeric(s$time),
        surv = as.numeric(s$surv),
        n.censor = if (is.null(s$n.censor)) rep(0, length(s$time)) else as.numeric(s$n.censor),
        group = strata,
        stringsAsFactors = FALSE
      )
      starts <- data.frame(time = 0, surv = 1, n.censor = 0, group = group_levels, stringsAsFactors = FALSE)
      bind_rows(starts, out) %>%
        filter(group %in% group_levels) %>%
        mutate(group = factor(group, levels = group_levels)) %>%
        arrange(group, time)
    }

    fig3_risk_df <- function(fit, group_levels) {
      s <- summary(fit, times = fig3_breaks, extend = TRUE)
      strata <- if (is.null(s$strata)) rep(group_levels[1], length(s$time)) else sub("^[^=]+=", "", as.character(s$strata))
      data.frame(
        time = as.numeric(s$time),
        n.risk = as.integer(s$n.risk),
        group = strata,
        stringsAsFactors = FALSE
      ) %>%
        filter(group %in% group_levels) %>%
        complete(time = fig3_breaks, group = group_levels, fill = list(n.risk = NA_integer_)) %>%
        mutate(
          group = factor(group, levels = group_levels),
          group_y = factor(as.character(group), levels = rev(group_levels))
        )
    }

    fig3_make_panel <- function(data, time_col, status_col, title, endpoint_label,
                                min_cluster_n = 0, x_max = 5) {
      if (!all(c(time_col, status_col, "ClusterPlot") %in% colnames(data))) return(NULL)
      tmp <- data %>%
        transmute(
          time = as.numeric(.data[[time_col]]),
          status = as.numeric(.data[[status_col]]),
          ClusterPlot = factor(as.character(ClusterPlot), levels = cluster_levels9)
        ) %>%
        filter(is.finite(time), !is.na(status), !is.na(ClusterPlot))
      if (min_cluster_n > 0 && nrow(tmp) > 0) {
        keep <- tmp %>%
          count(ClusterPlot, name = "n") %>%
          filter(n >= min_cluster_n) %>%
          pull(ClusterPlot) %>%
          as.character()
        keep <- cluster_levels9[cluster_levels9 %in% keep]
        tmp <- tmp %>% filter(as.character(ClusterPlot) %in% keep)
      }
      group_levels <- cluster_levels9[cluster_levels9 %in% as.character(unique(tmp$ClusterPlot))]
      if (nrow(tmp) == 0 || length(group_levels) < 2) return(NULL)
      tmp <- tmp %>% mutate(ClusterPlot = factor(as.character(ClusterPlot), levels = group_levels))

      fit <- survival::survfit(survival::Surv(time, status) ~ ClusterPlot, data = tmp)
      record_km_stats(fit, "Fig3_KM_OS_PFS", endpoint_label, "ClusterPlot", title)
      p_label <- fig3_format_p(fig3_logrank_p(tmp))
      pal <- cluster_palette9[group_levels]
      if (any(is.na(pal))) {
        pal[is.na(pal)] <- scales::hue_pal()(sum(is.na(pal)))
      }

      km_df <- fig3_km_df(fit, group_levels)
      censor_df <- km_df %>% filter(n.censor > 0, time <= x_max)
      table_labels <- setNames(group_levels, group_levels)

      plot_title <- stringr::str_wrap(paste0(title, " (n=", nrow(tmp), ")"), width = 34)
      p <- ggplot(km_df, aes(x = time, y = surv, color = group)) +
        geom_step(linewidth = 0.82, alpha = 0.96) +
        geom_point(data = censor_df, shape = 3, size = 0.88, stroke = 0.34, alpha = 0.72) +
        scale_color_manual(values = pal, limits = group_levels, guide = "none") +
        scale_x_continuous(breaks = fig3_breaks, expand = expansion(mult = c(0.01, 0.02))) +
        coord_cartesian(xlim = c(0, x_max), ylim = c(0, 1.02)) +
        labs(title = plot_title,
             x = "Time (years)", y = km_y_label(endpoint_label)) +
        theme_marcs(base_size = 12.6) +
        theme(
          plot.title = element_text(size = 13.8, face = "bold", lineheight = 0.95),
          axis.title = element_text(size = 12.0),
          axis.text = element_text(size = 10.4),
          legend.position = "none",
          panel.grid.minor = element_blank(),
          plot.margin = margin(5, 7, 3, 7)
        )
      if (!is.na(p_label)) {
        p <- p + annotate("text", x = 0.20, y = 0.18, label = p_label, hjust = 0, size = 4.15)
      }

      rt <- make_km_risk_table(
        fit, group_levels, pal, breaks = fig3_breaks, x_max = x_max, label_map = table_labels,
        text_size = 3.55, y_text_size = 8.0, x_text_size = 8.9,
        title_size = 11.2, axis_title_size = 10.4, x_nudge = 0.17
      )
      list(plot = p, table = rt)
    }

    plot_OS <- fig3_make_panel(km_data, "OS", "OS_STATUS", "Overall Survival by MARCS class", "OS")
    pfs_data <- km_data %>% filter(!is.na(PFS_YEARS), !is.na(PFS_STATUS))
    plot_PFS <- fig3_make_panel(pfs_data, "PFS_YEARS", "PFS_STATUS", "Progression-Free Survival by MARCS class", "PFS", min_cluster_n = 40)

    panel_tag_theme <- theme(
      plot.tag = element_text(size = 16.0, face = "bold"),
      plot.tag.position = c(0, 1)
    )
    if (!is.null(plot_OS) && !is.null(plot_PFS)) {
      os_col <- km_panel_with_risk(plot_OS$plot + labs(tag = "A") + panel_tag_theme, plot_OS$table, heights = c(4, 3))
      pfs_col <- km_panel_with_risk(plot_PFS$plot + labs(tag = "B") + panel_tag_theme, plot_PFS$table, heights = c(4, 3))
      combined_2x2 <- (os_col | pfs_col) + patchwork::plot_layout(widths = c(1, 1))
      save_plot_all(combined_2x2, file.path(opt$outdir, "figures_main", "Fig3_KM_OS_PFS"), 12.5, 8.2)
      side_tag_theme <- theme(
        plot.title = element_text(size = 14.0, face = "bold"),
        axis.title = element_text(size = 12.0),
        axis.text = element_text(size = 10.4),
        plot.tag = element_text(size = 16.0, face = "bold"),
        plot.tag.position = c(0, 1)
      )
      os_side <- plot_OS$plot + labs(title = "OS by MARCS class", tag = "a") + side_tag_theme
      pfs_side <- plot_PFS$plot + labs(title = "PFS by MARCS class", tag = "b") + side_tag_theme
      combined_side <- (os_side | pfs_side) + patchwork::plot_layout(widths = c(1, 1))
      save_plot_all(combined_side, file.path(opt$outdir, "figures_main", "Fig3_KM_OS_PFS_sidebyside"), 11.5, 5.0)
    } else if (!is.null(plot_OS)) {
      warning("PFS data not available; saving OS-only Figure 3 panel.")
      combined_os <- patchwork::wrap_plots(
        plotlist = list(plot_OS$plot + labs(tag = "a") + panel_tag_theme, plot_OS$table),
        ncol = 1,
        heights = c(3.45, 2.45)
      )
      save_plot_all(combined_os, file.path(opt$outdir, "figures_main", "Fig3_OS_by_9_classes"), 10.5, 6.5)
    } else {
      warning("Figure 3 OS/PFS panels empty; skipping Fig3_KM_OS_PFS.")
    }
  } else {
    warning("Skipping Figure 3: missing patchwork")
  }

  # ------------------------- Figure 4: risk-group KM panels -------------------------
  message("Figure 4: KM panels within ELN2022/IPSS-M risk groups.")
  if (requireNamespace("patchwork", quietly = TRUE) &&
      all(c("OS", "OS_STATUS", "ClusterPlot") %in% colnames(full_data))) {
    fig4_km_data <- full_data %>%
      mutate(ClusterPlot = factor(as.character(ClusterPlot), levels = cluster_levels9))
    fig4_legend_levels <- c("Risk group", cluster_levels9)
    fig4_legend_palette <- c("Risk group" = "#E41A1C", cluster_palette9[cluster_levels9])
    fig4_legend_labels <- c(
      "Risk group" = "Risk group",
      setNames(wrap_cluster_label(cluster_levels9, width = 25), cluster_levels9)
    )

    fig4_format_p <- function(p) {
      if (!is.finite(p)) return(NA_character_)
      if (p < 0.0001) return("p < 0.0001")
      if (p < 0.01) return(paste0("p = ", signif(p, 2)))
      paste0("p = ", formatC(p, format = "f", digits = 2))
    }

    fig4_logrank_p <- function(df) {
      df <- df %>%
        filter(is.finite(time), !is.na(status), !is.na(ClusterPlot)) %>%
        mutate(ClusterPlot = droplevels(factor(ClusterPlot, levels = cluster_levels9)))
      if (nrow(df) == 0 || nlevels(df$ClusterPlot) < 2 || sum(df$status == 1, na.rm = TRUE) == 0) {
        return(NA_real_)
      }
      sdiff <- try(survival::survdiff(survival::Surv(time, status) ~ ClusterPlot, data = df), silent = TRUE)
      if (inherits(sdiff, "try-error")) return(NA_real_)
      stats::pchisq(sdiff$chisq, df = length(sdiff$n) - 1, lower.tail = FALSE)
    }

    fig4_km_df <- function(fit, group_levels) {
      s <- summary(fit, censored = TRUE)
      if (length(s$time) == 0) {
        return(data.frame(time = numeric(0), surv = numeric(0), n.censor = numeric(0), group = character(0)))
      }
      strata <- if (is.null(s$strata)) rep(group_levels[1], length(s$time)) else sub("^[^=]+=", "", as.character(s$strata))
      out <- data.frame(
        time = as.numeric(s$time),
        surv = as.numeric(s$surv),
        n.censor = if (is.null(s$n.censor)) rep(0, length(s$time)) else as.numeric(s$n.censor),
        group = strata,
        stringsAsFactors = FALSE
      )
      starts <- data.frame(time = 0, surv = 1, n.censor = 0, group = group_levels, stringsAsFactors = FALSE)
      bind_rows(starts, out) %>%
        filter(group %in% group_levels) %>%
        mutate(group = factor(group, levels = group_levels)) %>%
        arrange(group, time)
    }

    fig4_make_panel <- function(subdata, title, endpoint_label, time_col, status_col,
                                min_cluster_n = 10, x_max = 5) {
      if (!all(c(time_col, status_col, "ClusterPlot") %in% colnames(subdata))) return(NULL)
      tmp_all <- subdata %>%
        transmute(
          time = as.numeric(.data[[time_col]]),
          status = as.numeric(.data[[status_col]]),
          ClusterPlot = factor(as.character(ClusterPlot), levels = cluster_levels9)
        ) %>%
        filter(is.finite(time), !is.na(status), !is.na(ClusterPlot))
      if (nrow(tmp_all) < 20) return(NULL)

      keep_clusters <- tmp_all %>%
        count(ClusterPlot, name = "n") %>%
        filter(n >= min_cluster_n) %>%
        pull(ClusterPlot) %>%
        as.character()
      keep_clusters <- cluster_levels9[cluster_levels9 %in% keep_clusters]
      if (length(keep_clusters) == 0) return(NULL)

      tmp_cluster <- tmp_all %>% filter(as.character(ClusterPlot) %in% keep_clusters)
      group_levels <- c("Risk group", keep_clusters)
      plot_tmp <- bind_rows(
        tmp_all %>% mutate(plot_group = "Risk group"),
        tmp_cluster %>% mutate(plot_group = as.character(ClusterPlot))
      ) %>%
        mutate(plot_group = factor(plot_group, levels = group_levels))

      fit_plot <- survival::survfit(survival::Surv(time, status) ~ plot_group, data = plot_tmp)
      record_km_stats(fit_plot, "Fig4_KM_risk_groups", endpoint_label,
                      "Risk group + ClusterPlot", title)

      km_df <- fig4_km_df(fit_plot, group_levels)
      censor_df <- km_df %>% filter(n.censor > 0, time <= x_max)
      pval <- fig4_logrank_p(tmp_cluster)
      p_label <- fig4_format_p(pval)
      y_lab <- km_y_label(endpoint_label)

      p <- ggplot(km_df, aes(x = time, y = surv, color = group)) +
        geom_step(data = km_df %>% filter(group != "Risk group"), linewidth = 0.76, alpha = 0.95) +
        geom_step(data = km_df %>% filter(group == "Risk group"), linewidth = 1.02) +
        geom_point(data = censor_df, shape = 3, size = 0.82, stroke = 0.32, alpha = 0.75) +
        scale_color_manual(values = fig4_legend_palette, limits = fig4_legend_levels,
                           breaks = fig4_legend_levels, labels = fig4_legend_labels, drop = FALSE) +
        scale_x_continuous(breaks = seq(0, x_max, by = 1), expand = expansion(mult = c(0.01, 0.02))) +
        coord_cartesian(xlim = c(0, x_max), ylim = c(0, 1.02)) +
        labs(title = stringr::str_wrap(paste0(title, " (n=", nrow(tmp_all), ")"), width = 24),
             x = "Time in years", y = y_lab, color = "Strata") +
        theme_marcs(base_size = 13.5) +
        theme(
          plot.title = element_text(size = 17.5, face = "bold"),
          axis.title = element_text(size = 14.8),
          axis.text = element_text(size = 13.2),
          legend.position = "none",
          legend.title = element_text(size = 9),
          legend.text = element_text(size = 8),
          legend.key.width = grid::unit(0.65, "cm"),
          legend.key.height = grid::unit(0.26, "cm"),
          panel.grid.minor = element_blank(),
          plot.margin = margin(7, 7, 7, 7)
        ) +
        guides(color = "none")
      if (!is.na(p_label)) {
        p <- p + annotate("text", x = 0.08, y = 0.07, label = p_label, hjust = 0, size = 4.35)
      }
      fig4_label_map <- c(
        "Risk group" = "Risk group",
        setNames(wrap_cluster_label(keep_clusters, width = 48), keep_clusters)
      )[group_levels]
      fig4_risk_table <- make_km_risk_table(
        fit_plot, group_levels, fig4_legend_palette, breaks = seq(0, x_max, by = 1),
        x_max = x_max, label_map = fig4_label_map,
        text_size = 4.35, y_text_size = 6.9, x_text_size = 10.0,
        title_size = 12.0, axis_title_size = 10.6, x_nudge = 0.30
      )
      attr(p, "fig4_logrank") <- data.frame(
        panel = title,
        endpoint = endpoint_label,
        n = nrow(tmp_all),
        clusters_shown = paste(keep_clusters, collapse = "; "),
        p_logrank_clusters = pval,
        stringsAsFactors = FALSE
      )
      attr(p, "fig4_risk_table") <- fig4_risk_table
      p
    }

    fig4_panels <- list(
      fig4_make_panel(
        fig4_km_data %>% filter(!is.na(Use_ELN2022), Use_ELN2022, ELN2022_plot == "ELN2022_adverse"),
        "OS - ELN2022 adverse", "OS", "OS", "OS_STATUS"
      ),
      fig4_make_panel(
        fig4_km_data %>% filter(!is.na(Use_ELN2022), Use_ELN2022, ELN2022_plot == "ELN2022_intermediate"),
        "OS - ELN2022 intermediate", "OS", "OS", "OS_STATUS"
      ),
      fig4_make_panel(
        fig4_km_data %>% filter(!is.na(Use_ELN2022), Use_ELN2022, ELN2022_plot == "ELN2022_favorable"),
        "OS - ELN2022 favorable", "OS", "OS", "OS_STATUS"
      ),
      fig4_make_panel(
        fig4_km_data %>% filter(RiskStrat_plot %in% c("IPSSM_Very-High", "IPSSM_High")),
        "OS - IPSS-M Very-High/High", "OS", "OS", "OS_STATUS"
      )
    )
    if (all(c("PFS_YEARS", "PFS_STATUS") %in% colnames(fig4_km_data))) {
      fig4_panels <- c(fig4_panels, list(
        fig4_make_panel(
          fig4_km_data %>% filter(RiskStrat_plot %in% c("IPSSM_Very-High", "IPSSM_High")),
          "PFS - IPSS-M Very-High/High", "PFS", "PFS_YEARS", "PFS_STATUS"
        ),
        fig4_make_panel(
          fig4_km_data %>% filter(RiskStrat_plot %in% c("IPSSM_Low", "IPSSM_Very-Low")),
          "PFS - IPSS-M Low/Very-Low", "PFS", "PFS_YEARS", "PFS_STATUS"
        )
      ))
    }
    fig4_panels <- Filter(Negate(is.null), fig4_panels)
    if (length(fig4_panels) > 0) {
      fig4_panels <- Map(function(p, lab) {
        lg <- attr(p, "fig4_logrank")
        rt <- attr(p, "fig4_risk_table")
        q <- p + labs(tag = lab) +
          theme(
            plot.tag = element_text(size = 20, face = "bold"),
            plot.tag.position = c(0, 1)
          )
        attr(q, "fig4_logrank") <- lg
        attr(q, "fig4_risk_table") <- rt
        q
      }, fig4_panels, letters[seq_along(fig4_panels)])
      fig4_logrank_tbl <- bind_rows(lapply(fig4_panels, function(p) attr(p, "fig4_logrank")))
      write_csv(fig4_logrank_tbl, file.path(opt$outdir, "tables", "Fig4_KM_risk_groups_logrank.csv"))
      fig4_legend_df <- data.frame(
        group = fig4_legend_levels,
        label = unname(fig4_legend_labels[fig4_legend_levels]),
        y = rev(seq_along(fig4_legend_levels)),
        stringsAsFactors = FALSE
      )
      fig4_legend <- ggplot(fig4_legend_df, aes(y = y, color = group)) +
        geom_segment(aes(x = 0, xend = 0.38, yend = y), linewidth = 1.35) +
        geom_text(aes(x = 0.52, label = label), hjust = 0, size = 4.7, lineheight = 0.88, color = "black") +
        scale_color_manual(values = fig4_legend_palette, limits = fig4_legend_levels, guide = "none") +
        annotate("text", x = 0, y = max(fig4_legend_df$y) + 0.8, label = "Strata",
                 hjust = 0, fontface = "bold", size = 5.05) +
        coord_cartesian(xlim = c(0, 4.2), ylim = c(0.2, max(fig4_legend_df$y) + 1.2), clip = "off") +
        theme_void() +
        theme(plot.margin = margin(55, 5, 5, 5))
      fig4_panel_grid <- patchwork::wrap_plots(fig4_panels, ncol = 3)
      fig4_grid <- (fig4_panel_grid | fig4_legend) + patchwork::plot_layout(widths = c(4.85, 1.25))
      save_plot_all(fig4_grid, file.path(opt$outdir, "figures_main", "Fig4_KM_risk_groups"), 20, 11)
      fig4_panels_risk <- lapply(fig4_panels, function(p) {
        km_panel_with_risk(
          p + theme(
            plot.title = element_text(size = 14.2, face = "bold", hjust = 0.5, lineheight = 0.9),
            axis.title = element_text(size = 12.7),
            axis.text = element_text(size = 11.0),
            plot.tag = element_text(size = 17, face = "bold")
          ),
          attr(p, "fig4_risk_table"),
          heights = c(2, 1)
        )
      })
      fig4_grid_risk <- patchwork::wrap_plots(fig4_panels_risk, ncol = 3)
      save_plot_all(fig4_grid_risk, file.path(opt$outdir, "figures_main", "Fig4_KM_risk_groups_risk_table"), 15, 12)
    } else {
      warning("Figure 4 risk-group KM panels empty; skipping Fig4_KM_risk_groups.")
    }
  } else {
    warning("Skipping Figure 4 risk-group KM panels: missing patchwork or survival columns.")
  }

  # ------------------------- Figure 5: MDS/AML ICC class KM panels -------------------------
  message("Figure 5: MDS/AML ICC class OS KM panels.")
  if (requireNamespace("patchwork", quietly = TRUE) &&
      all(c("ICC", "OS", "OS_STATUS", "ClusterPlot") %in% colnames(full_data))) {
    fig5_levels <- c("MDS/AML MR-Cyto", "MDS/AML MR-Gen", "MDS/AML TP53")
    fig5_data <- full_data %>%
      mutate(
        ICC = trim_chr(ICC),
        ClusterPlot = factor(as.character(ClusterPlot), levels = cluster_levels9)
      ) %>%
      filter(ICC %in% fig5_levels)

    fig5_legend_levels <- c("MDS/AML class", cluster_levels9)
    fig5_legend_palette <- c("MDS/AML class" = "#1F55FF", cluster_palette9[cluster_levels9])
    fig5_legend_labels <- c(
      "MDS/AML class" = "MDS/AML class",
      setNames(wrap_cluster_label(cluster_levels9, width = 22), cluster_levels9)
    )

    fig5_format_p <- function(p) {
      if (!is.finite(p)) return(NA_character_)
      if (p < 0.0001) return("p < 0.0001")
      if (p < 0.01) return(paste0("p = ", signif(p, 2)))
      paste0("p = ", formatC(p, format = "f", digits = 2))
    }

    fig5_logrank_p <- function(df) {
      df <- df %>%
        filter(is.finite(time), !is.na(status), !is.na(ClusterPlot)) %>%
        mutate(ClusterPlot = droplevels(factor(ClusterPlot, levels = cluster_levels9)))
      if (nrow(df) == 0 || nlevels(df$ClusterPlot) < 2 || sum(df$status == 1, na.rm = TRUE) == 0) {
        return(NA_real_)
      }
      sdiff <- try(survival::survdiff(survival::Surv(time, status) ~ ClusterPlot, data = df), silent = TRUE)
      if (inherits(sdiff, "try-error")) return(NA_real_)
      stats::pchisq(sdiff$chisq, df = length(sdiff$n) - 1, lower.tail = FALSE)
    }

    fig5_km_df <- function(fit, group_levels) {
      s <- summary(fit, censored = TRUE)
      if (length(s$time) == 0) {
        return(data.frame(time = numeric(0), surv = numeric(0), n.censor = numeric(0), group = character(0)))
      }
      strata <- if (is.null(s$strata)) rep(group_levels[1], length(s$time)) else sub("^[^=]+=", "", as.character(s$strata))
      out <- data.frame(
        time = as.numeric(s$time),
        surv = as.numeric(s$surv),
        n.censor = if (is.null(s$n.censor)) rep(0, length(s$time)) else as.numeric(s$n.censor),
        group = strata,
        stringsAsFactors = FALSE
      )
      starts <- data.frame(time = 0, surv = 1, n.censor = 0, group = group_levels, stringsAsFactors = FALSE)
      bind_rows(starts, out) %>%
        filter(group %in% group_levels) %>%
        mutate(group = factor(group, levels = group_levels)) %>%
        arrange(group, time)
    }

    fig5_make_panel <- function(icc_level, min_cluster_n = 10, x_max = 5) {
      subdata <- fig5_data %>% filter(ICC == icc_level)
      tmp_all <- subdata %>%
        transmute(
          time = as.numeric(OS),
          status = as.numeric(OS_STATUS),
          ClusterPlot = factor(as.character(ClusterPlot), levels = cluster_levels9)
        ) %>%
        filter(is.finite(time), !is.na(status), !is.na(ClusterPlot))
      if (nrow(tmp_all) < 20) return(NULL)

      keep_clusters <- tmp_all %>%
        count(ClusterPlot, name = "n") %>%
        filter(n >= min_cluster_n) %>%
        pull(ClusterPlot) %>%
        as.character()
      keep_clusters <- cluster_levels9[cluster_levels9 %in% keep_clusters]
      if (length(keep_clusters) == 0) return(NULL)

      tmp_cluster <- tmp_all %>% filter(as.character(ClusterPlot) %in% keep_clusters)
      group_levels <- c("MDS/AML class", keep_clusters)
      plot_tmp <- bind_rows(
        tmp_all %>% mutate(plot_group = "MDS/AML class"),
        tmp_cluster %>% mutate(plot_group = as.character(ClusterPlot))
      ) %>%
        mutate(plot_group = factor(plot_group, levels = group_levels))

      fit_plot <- survival::survfit(survival::Surv(time, status) ~ plot_group, data = plot_tmp)
      record_km_stats(fit_plot, "Fig5_MDSAML_KM", "OS", "MDS/AML class + ClusterPlot", icc_level)

      km_df <- fig5_km_df(fit_plot, group_levels)
      censor_df <- km_df %>% filter(n.censor > 0, time <= x_max)
      p_label <- fig5_format_p(fig5_logrank_p(tmp_cluster))

      p <- ggplot(km_df, aes(x = time, y = surv, color = group)) +
        geom_step(data = km_df %>% filter(group != "MDS/AML class"), linewidth = 0.72, alpha = 0.95) +
        geom_step(data = km_df %>% filter(group == "MDS/AML class"), linewidth = 1.0) +
        geom_point(data = censor_df, shape = 3, size = 0.8, stroke = 0.3, alpha = 0.75) +
        scale_color_manual(values = fig5_legend_palette, limits = fig5_legend_levels,
                           breaks = fig5_legend_levels, labels = fig5_legend_labels, drop = FALSE) +
        scale_x_continuous(breaks = seq(0, x_max, by = 1), expand = expansion(mult = c(0.01, 0.02))) +
        coord_cartesian(xlim = c(0, x_max), ylim = c(0, 1.02)) +
        labs(title = paste0("OS - MDS/AML\n", sub("^MDS/AML ", "", icc_level), " (n=", nrow(tmp_all), ")"),
             x = "Time in years", y = "Survival probability") +
        theme_marcs(base_size = 12.2) +
        theme(
          plot.title = element_text(size = 14.2, face = "bold", hjust = 0.5, lineheight = 0.92),
          axis.title = element_text(size = 12.0),
          axis.text = element_text(size = 10.5),
          legend.position = "none",
          panel.grid.minor = element_blank(),
          plot.margin = margin(6, 6, 6, 6)
        ) +
        guides(color = "none")
      if (!is.na(p_label)) {
        p <- p + annotate("text", x = 0.08, y = 0.07, label = p_label, hjust = 0, size = 3.6)
      }
      fig5_label_map <- c(
        "MDS/AML class" = "MDS/AML class",
        setNames(wrap_cluster_label(keep_clusters, width = 48), keep_clusters)
      )[group_levels]
      attr(p, "fig5_risk_table") <- make_km_risk_table(
        fit_plot, group_levels, fig5_legend_palette, breaks = seq(0, x_max, by = 1),
        x_max = x_max, label_map = fig5_label_map,
        text_size = 4.1, y_text_size = 6.9, x_text_size = 9.8,
        title_size = 11.6, axis_title_size = 10.3, x_nudge = 0.30
      )
      p
    }

    fig5_panels <- lapply(fig5_levels, fig5_make_panel)
    fig5_panels <- Filter(Negate(is.null), fig5_panels)
    if (length(fig5_panels) > 0) {
      fig5_panels <- Map(function(p, lab) {
        rt <- attr(p, "fig5_risk_table")
        q <- p + labs(tag = lab) +
          theme(plot.tag = element_text(size = 16.2, face = "bold"),
                plot.tag.position = c(0, 1.03))
        attr(q, "fig5_risk_table") <- rt
        q
      }, fig5_panels, letters[seq_along(fig5_panels)])

      fig5_legend_df <- data.frame(
        group = fig5_legend_levels,
        label = unname(fig5_legend_labels[fig5_legend_levels]),
        y = rev(seq_along(fig5_legend_levels)),
        stringsAsFactors = FALSE
      )
      fig5_legend <- ggplot(fig5_legend_df, aes(y = y, color = group)) +
        geom_segment(aes(x = 0, xend = 0.35, yend = y), linewidth = 1.05) +
        geom_text(aes(x = 0.48, label = label), hjust = 0, size = 3.05, lineheight = 0.9, color = "black") +
        scale_color_manual(values = fig5_legend_palette, limits = fig5_legend_levels, guide = "none") +
        annotate("text", x = 0, y = max(fig5_legend_df$y) + 0.8, label = "Strata",
                 hjust = 0, fontface = "bold", size = 3.45) +
        coord_cartesian(xlim = c(0, 3.2), ylim = c(0.2, max(fig5_legend_df$y) + 1.2), clip = "off") +
        theme_void() +
        theme(plot.margin = margin(45, 5, 5, 5))

      fig5_grid <- (patchwork::wrap_plots(fig5_panels, ncol = length(fig5_panels)) | fig5_legend) +
        patchwork::plot_layout(widths = c(4.8, 1.1))
      save_plot_all(fig5_grid, file.path(opt$outdir, "figures_main", "Fig5_MDSAML_KM"), 20, 5.5)
      fig5_panels_risk <- lapply(fig5_panels, function(p) {
        km_panel_with_risk(
          p + theme(
            plot.title = element_text(size = 12.8, face = "bold", hjust = 0.5, lineheight = 0.92),
            axis.title = element_text(size = 11.0),
            axis.text = element_text(size = 9.8),
            plot.tag = element_text(size = 14.2, face = "bold")
          ),
          attr(p, "fig5_risk_table"),
          heights = c(2, 1)
        )
      })
      fig5_grid_risk <- patchwork::wrap_plots(fig5_panels_risk, ncol = length(fig5_panels_risk))
      save_plot_all(fig5_grid_risk, file.path(opt$outdir, "figures_main", "Fig5_MDSAML_KM_risk_table"), 15, 6.6)
    } else {
      warning("Figure 5 MDS/AML panels empty; skipping Fig5_MDSAML_KM.")
    }
  } else {
    warning("Skipping Figure 5 MDS/AML KM panels: missing patchwork or required columns.")
  }

  # ------------------------- Figure 6: treatment-stratified OS/PFS KM panels -------------------------
  message("Figure 6: treatment-stratified OS/PFS KM panels without patients-at-risk tables.")
  if (requireNamespace("patchwork", quietly = TRUE) &&
      all(c("ID", "ClusterPlot", "OS", "OS_STATUS") %in% colnames(full_data))) {
    fig6_treat <- assign_treatment_external(full_data, input_dir)
    fig6_treat$OS_TIME <- col_first(fig6_treat, c("OS", "OS_time", "OS_YEARS", "time"))
    fig6_treat$OS_EVENT <- col_first(fig6_treat, c("OS_STATUS", "OS_event", "status", "OS_EVENT"))
    fig6_treat$PFS_TIME <- col_first(fig6_treat, c("PFS_YEARS", "PFS_TIME", "PFS_time"))
    fig6_treat$PFS_EVENT <- col_first(fig6_treat, c("PFS_STATUS", "PFS_EVENT", "PFS_event"))
    fig6_treat <- fig6_treat %>%
      filter(!grepl("CCF", ID), !is.na(TreatmentGroup)) %>%
      mutate(ClusterPlot = factor(as.character(ClusterPlot), levels = cluster_levels9))

    fig6_format_p <- function(p) {
      if (!is.finite(p)) return(NA_character_)
      if (p < 0.0001) return("p < 0.0001")
      if (p < 0.01) return(paste0("p = ", signif(p, 2)))
      paste0("p = ", formatC(p, format = "f", digits = 2))
    }

    fig6_logrank_p <- function(df) {
      df <- df %>%
        filter(is.finite(time), !is.na(status), !is.na(group)) %>%
        mutate(group = droplevels(group))
      if (nrow(df) == 0 || nlevels(df$group) < 2 || sum(df$status == 1, na.rm = TRUE) == 0) {
        return(NA_real_)
      }
      sdiff <- try(survival::survdiff(survival::Surv(time, status) ~ group, data = df), silent = TRUE)
      if (inherits(sdiff, "try-error")) return(NA_real_)
      stats::pchisq(sdiff$chisq, df = length(sdiff$n) - 1, lower.tail = FALSE)
    }

    fig6_km_df <- function(fit, group_levels) {
      s <- summary(fit, censored = TRUE)
      if (length(s$time) == 0) {
        return(data.frame(time = numeric(0), surv = numeric(0), n.censor = numeric(0), group = character(0)))
      }
      strata <- if (is.null(s$strata)) rep(group_levels[1], length(s$time)) else sub("^[^=]+=", "", as.character(s$strata))
      out <- data.frame(
        time = as.numeric(s$time),
        surv = as.numeric(s$surv),
        n.censor = if (is.null(s$n.censor)) rep(0, length(s$time)) else as.numeric(s$n.censor),
        group = strata,
        stringsAsFactors = FALSE
      )
      starts <- data.frame(time = 0, surv = 1, n.censor = 0, group = group_levels, stringsAsFactors = FALSE)
      bind_rows(starts, out) %>%
        filter(group %in% group_levels) %>%
        mutate(group = factor(group, levels = group_levels)) %>%
        arrange(group, time)
    }

    fig6_make_panel <- function(tg, time_col, status_col, endpoint_label,
                                min_cluster_n = 20, x_max = 5) {
      if (!all(c(time_col, status_col, "TreatmentGroup", "ClusterPlot") %in% colnames(fig6_treat))) return(NULL)
      d <- fig6_treat %>%
        filter(TreatmentGroup == tg, !is.na(.data[[time_col]]), !is.na(.data[[status_col]]), !is.na(ClusterPlot)) %>%
        transmute(
          time = as.numeric(.data[[time_col]]),
          status = as.numeric(.data[[status_col]]),
          group = factor(as.character(ClusterPlot), levels = cluster_levels9)
        ) %>%
        filter(is.finite(time), !is.na(status), !is.na(group))
      if (nrow(d) < 50) return(NULL)
      keep_clusters <- d %>%
        count(group, name = "n") %>%
        filter(n >= min_cluster_n) %>%
        pull(group) %>%
        as.character()
      keep_clusters <- cluster_levels9[cluster_levels9 %in% keep_clusters]
      d <- d %>% filter(as.character(group) %in% keep_clusters)
      if (nrow(d) < 50 || length(keep_clusters) < 2) return(NULL)
      d <- d %>% mutate(group = droplevels(factor(as.character(group), levels = keep_clusters)))

      fit <- survival::survfit(survival::Surv(time, status) ~ group, data = d)
      record_km_stats(fit, "Fig6_Treatment_OS_PFS_byCluster", endpoint_label, "ClusterPlot", tg)
      km_df <- fig6_km_df(fit, keep_clusters)
      censor_df <- km_df %>% filter(n.censor > 0, time <= x_max)
      pal <- cluster_palette9[keep_clusters]
      if (any(is.na(pal))) pal[is.na(pal)] <- scales::hue_pal()(sum(is.na(pal)))
      p_label <- fig6_format_p(fig6_logrank_p(d))
      title_prefix <- if (identical(endpoint_label, "OS")) "OS" else "PFS"

      p <- ggplot(km_df, aes(x = time, y = surv, color = group)) +
        geom_step(linewidth = 0.86, alpha = 0.96) +
        geom_point(data = censor_df, shape = 3, size = 0.78, stroke = 0.3, alpha = 0.7) +
        scale_color_manual(values = pal, limits = keep_clusters, guide = "none") +
        scale_x_continuous(breaks = seq(0, x_max, by = 1), expand = expansion(mult = c(0.01, 0.02))) +
        coord_cartesian(xlim = c(0, x_max), ylim = c(0, 1.02)) +
        labs(title = paste0(title_prefix, " - ", tg, " (n=", nrow(d), ")"),
             x = "Time in years", y = km_y_label(endpoint_label)) +
        theme_marcs(base_size = 12.5) +
        theme(
          plot.title = element_text(size = 15.2, face = "bold", hjust = 0.5),
          axis.title = element_text(size = 12.7),
          axis.text = element_text(size = 11.2),
          legend.position = "none",
          panel.grid.minor = element_blank(),
          plot.margin = margin(7, 7, 7, 7)
        )
      if (!is.na(p_label)) {
        p <- p + annotate("text", x = 0.22, y = 0.17, label = p_label, hjust = 0, size = 4.25)
      }
      fig6_label_map <- setNames(wrap_cluster_label(keep_clusters, width = 48), keep_clusters)
      attr(p, "fig6_risk_table") <- make_km_risk_table(
        fit, keep_clusters, pal, breaks = seq(0, x_max, by = 1), x_max = x_max,
        label_map = fig6_label_map,
        text_size = 4.1, y_text_size = 6.9, x_text_size = 9.8,
        title_size = 11.6, axis_title_size = 10.3, x_nudge = 0.30
      )
      attr(p, "fig6_logrank") <- data.frame(
        panel = paste0(title_prefix, " - ", tg),
        endpoint = endpoint_label,
        treatment = tg,
        n = nrow(d),
        clusters_shown = paste(keep_clusters, collapse = "; "),
        p_logrank_clusters = fig6_logrank_p(d),
        stringsAsFactors = FALSE
      )
      attr(p, "fig6_clusters") <- keep_clusters
      p
    }

    fig6_panels <- list(
      fig6_make_panel("Intensive", "OS_TIME", "OS_EVENT", "OS"),
      fig6_make_panel("Non-Intensive", "OS_TIME", "OS_EVENT", "OS"),
      fig6_make_panel("Untreated", "OS_TIME", "OS_EVENT", "OS"),
      fig6_make_panel("Intensive", "PFS_TIME", "PFS_EVENT", "PFS"),
      fig6_make_panel("Non-Intensive", "PFS_TIME", "PFS_EVENT", "PFS"),
      fig6_make_panel("Untreated", "PFS_TIME", "PFS_EVENT", "PFS")
    )
    fig6_panels <- Filter(Negate(is.null), fig6_panels)
    if (length(fig6_panels) > 0) {
      fig6_panels <- Map(function(p, lab) {
        lg <- attr(p, "fig6_logrank")
        cl <- attr(p, "fig6_clusters")
        rt <- attr(p, "fig6_risk_table")
        q <- p + labs(tag = lab) +
          theme(plot.tag = element_text(size = 18, face = "bold"),
                plot.tag.position = c(0, 1))
        attr(q, "fig6_logrank") <- lg
        attr(q, "fig6_clusters") <- cl
        attr(q, "fig6_risk_table") <- rt
        q
      }, fig6_panels, letters[seq_along(fig6_panels)])
      fig6_logrank_tbl <- bind_rows(lapply(fig6_panels, function(p) attr(p, "fig6_logrank")))
      write_csv(fig6_logrank_tbl, file.path(opt$outdir, "tables", "Fig6_Treatment_OS_PFS_byCluster_logrank.csv"))

      legend_levels <- unique(unlist(lapply(fig6_panels, function(p) attr(p, "fig6_clusters"))))
      legend_levels <- cluster_levels9[cluster_levels9 %in% legend_levels]
      fig6_legend_df <- data.frame(
        group = legend_levels,
        label = wrap_cluster_label(legend_levels, width = 24),
        y = rev(seq_along(legend_levels)),
        stringsAsFactors = FALSE
      )
      fig6_legend <- ggplot(fig6_legend_df, aes(y = y, color = group)) +
        geom_segment(aes(x = 0, xend = 0.38, yend = y), linewidth = 1.25) +
        geom_text(aes(x = 0.52, label = label), hjust = 0, size = 3.8, lineheight = 0.9, color = "black") +
        scale_color_manual(values = cluster_palette9[legend_levels], limits = legend_levels, guide = "none") +
        annotate("text", x = 0, y = max(fig6_legend_df$y) + 0.8, label = "Class",
                 hjust = 0, fontface = "bold", size = 4.25) +
        coord_cartesian(xlim = c(0, 3.8), ylim = c(0.2, max(fig6_legend_df$y) + 1.2), clip = "off") +
        theme_void() +
        theme(plot.margin = margin(50, 5, 5, 5))

      fig6_panel_grid <- patchwork::wrap_plots(fig6_panels, ncol = 3)
      fig6_grid <- (fig6_panel_grid | fig6_legend) + patchwork::plot_layout(widths = c(4.85, 1.2))
      save_plot_all(fig6_grid, file.path(opt$outdir, "figures_main", "Fig6_Treatment_OS_PFS_byCluster"), 20, 10.5)
      fig6_panels_risk <- lapply(fig6_panels, function(p) {
        km_panel_with_risk(
          p + theme(
            plot.title = element_text(size = 14.0, face = "bold", hjust = 0.5),
            axis.title = element_text(size = 11.8),
            axis.text = element_text(size = 10.3),
            plot.tag = element_text(size = 16.0, face = "bold")
          ),
          attr(p, "fig6_risk_table"),
          heights = c(2, 1)
        )
      })
      fig6_grid_risk <- patchwork::wrap_plots(fig6_panels_risk, ncol = 3)
      save_plot_all(fig6_grid_risk, file.path(opt$outdir, "figures_main", "Fig6_Treatment_OS_PFS_byCluster_risk_table"), 15, 12)
    } else {
      warning("Figure 6 treatment panels empty; skipping Fig6_Treatment_OS_PFS_byCluster.")
    }
  } else {
    warning("Skipping Figure 6 treatment panels: missing patchwork or required columns.")
  }

  # ------------------------- Supplementary: KM with numeric cluster labels -------------------------
  if (all(c("ClusterNum","OS","OS_STATUS") %in% colnames(full_data)) &&
      requireNamespace("survminer", quietly = TRUE) && requireNamespace("ggpubr", quietly = TRUE)) {
    num_df <- full_data %>% filter(!is.na(ClusterNum))
    num_df$ClusterNumPlot <- factor(num_df$ClusterNum, levels = sort(unique(num_df$ClusterNum)))
    pal_num <- scales::hue_pal()(length(levels(num_df$ClusterNumPlot)))

    fit_os_num <- survival::survfit(survival::Surv(OS, OS_STATUS) ~ ClusterNumPlot, data = num_df)
    record_km_stats(fit_os_num, "Supp_KM_OS_PFS_cluster_numbers", "OS", "ClusterNumPlot", "Cluster numbers")
    g_os_num <- survminer::ggsurvplot(
      fit_os_num, data = num_df, palette = pal_num, pval = TRUE, conf.int = FALSE,
      risk.table = TRUE, risk.table.y.text = TRUE, xlim = c(0, 8), break.time.by = 1,
      ggtheme = theme_marcs(), title = "Overall Survival (cluster number)",
      legend.title = "Class"
    )

    pfs_num <- num_df %>% filter(!is.na(PFS_YEARS) & !is.na(PFS_STATUS))
    g_pfs_num <- NULL
    if (nrow(pfs_num) > 0) {
      pfs_num$ClusterNumPlot <- factor(pfs_num$ClusterNum, levels = levels(num_df$ClusterNumPlot))
      fit_pfs_num <- survival::survfit(survival::Surv(PFS_YEARS, PFS_STATUS) ~ ClusterNumPlot, data = pfs_num)
      record_km_stats(fit_pfs_num, "Supp_KM_OS_PFS_cluster_numbers", "PFS", "ClusterNumPlot", "Cluster numbers")
      g_pfs_num <- survminer::ggsurvplot(
        fit_pfs_num, data = pfs_num, palette = pal_num, pval = TRUE, conf.int = FALSE,
        risk.table = TRUE, risk.table.y.text = TRUE, xlim = c(0, 8), break.time.by = 1,
        ggtheme = theme_marcs(), title = "Progression-Free Survival (cluster number)",
        ylab = km_y_label("PFS"),
        legend.title = "Class"
      )
    }

    if (!is.null(g_pfs_num)) {
      combined_num <- ggpubr::ggarrange(
        g_os_num$plot, g_pfs_num$plot,
        g_os_num$table, g_pfs_num$table,
        ncol = 2, nrow = 2, heights = c(3, 1), labels = c("A", "B", "", ""),
        font.label = list(size = FIG_PANEL_LABEL_SIZE, face = "bold")
      )
      save_plot_all(combined_num, file.path(opt$outdir, "figures_supplementary", "Supp_KM_OS_PFS_cluster_numbers"), 12, 8)
    } else {
      combined_num <- ggpubr::ggarrange(
        g_os_num$plot, g_os_num$table,
        ncol = 1, nrow = 2, heights = c(3, 1), labels = c("A", ""),
        font.label = list(size = FIG_PANEL_LABEL_SIZE, face = "bold")
      )
      save_plot_all(combined_num, file.path(opt$outdir, "figures_supplementary", "Supp_KM_OS_cluster_numbers"), 8, 8)
    }
  }

  message("Competing-risk transformation outputs are omitted; PFS is reported in KM figures.")

  # ------------------------- Borderline MDS/AML (10–19% blasts or ICC MDS/AML) -------------------------
  if (all(c("OS","OS_STATUS","ClusterPlot") %in% colnames(full_data))) {
    border <- NULL
    if ("BM_BLASTS_PCT" %in% colnames(full_data)) {
      border <- full_data %>% filter(!is.na(BM_BLASTS_PCT), BM_BLASTS_PCT >= 10, BM_BLASTS_PCT < 20)
    } else if ("BM_BLASTS" %in% colnames(full_data)) {
      border <- full_data %>% filter(!is.na(BM_BLASTS), BM_BLASTS >= 10, BM_BLASTS < 20)
    } else if ("ICC" %in% colnames(full_data)) {
      border <- full_data %>% filter(grepl("MDS/AML", ICC))
    }
    if (!is.null(border) && nrow(border) > 30) {
      # KM OS in borderline
      if (requireNamespace("survminer", quietly = TRUE) && requireNamespace("ggpubr", quietly = TRUE)) {
        border <- border %>% filter(!is.na(ClusterPlot))
        keep_border <- names(table(border$ClusterPlot)[table(border$ClusterPlot) >= 20])
        border <- border %>% filter(ClusterPlot %in% keep_border)
        border$ClusterPlot <- droplevels(border$ClusterPlot)
        if (nrow(border) <= 30 || length(unique(border$ClusterPlot)) < 2) {
          warning("Supp_Borderline_OS_KM skipped after removing groups with fewer than 20 patients.")
        } else {
          border_pal <- cluster_palette9[levels(border$ClusterPlot)]
          border_pal[is.na(border_pal)] <- "grey70"
          fit_b <- survival::survfit(survival::Surv(OS, OS_STATUS) ~ ClusterPlot, data = border)
          record_km_stats(fit_b, "Supp_Borderline_OS_KM", "OS", "ClusterPlot", "10-19% BM blasts or ICC MDS/AML")
          p_b <- survminer::ggsurvplot(
            fit_b, data = border, palette = unname(border_pal),
            pval = TRUE, conf.int = FALSE, risk.table = TRUE, risk.table.y.text = TRUE,
            xlim = c(0, 8), break.time.by = 1, ggtheme = theme_marcs(),
            title = "Borderline MDS/AML (10–19% blasts): OS",
            legend.title = "Class",
            legend.labs = levels(border$ClusterPlot),
            risk.table.col = "strata",
            risk.table.y.text.col = TRUE,
            risk.table.fontsize = 2.7
          )
          p_b <- style_survminer_panel(
            p_b,
            plot_pal = border_pal,
            table_pal = border_pal,
            legend_title = "Class",
            legend_ncol = max(1, ceiling(length(levels(border$ClusterPlot)) / 2)),
            show_legend = FALSE,
            table_y_title = "Patients at risk",
            table_font = FIG_RISKTABLE_TEXT_SIZE
          )
          comb <- ggpubr::ggarrange(
            p_b$plot, p_b$table,
            ncol = 1, nrow = 2, heights = c(3,1),
            font.label = list(size = FIG_PANEL_LABEL_SIZE, face = "bold")
          )
          save_plot_all(comb,
                        file.path(opt$outdir, "figures_supplementary", "Supp_Borderline_OS_KM"), 8, 8)
        }
      }
      # Cox adjusted
      vars <- c("ClusterPlot")
      if ("BM_BLASTS_PCT" %in% colnames(border)) vars <- c(vars, "BM_BLASTS_PCT")
      else if ("BM_BLASTS" %in% colnames(border)) vars <- c(vars, "BM_BLASTS")
      if ("AGE" %in% colnames(border)) vars <- c(vars, "AGE")
      fml <- as.formula(paste("survival::Surv(OS, OS_STATUS) ~", paste(vars, collapse = " + ")))
      fit_bx <- try(survival::coxph(fml, data = border), silent = TRUE)
      if (!inherits(fit_bx, "try-error")) {
        s <- summary(fit_bx)
        hr_tbl <- data.frame(
          term = rownames(s$coef),
          HR = exp(s$coef[, "coef"]),
          CI_low = exp(s$coef[, "coef"] - 1.96 * s$coef[, "se(coef)"]),
          CI_high = exp(s$coef[, "coef"] + 1.96 * s$coef[, "se(coef)"]),
          p = s$coef[, "Pr(>|z|)"],
          stringsAsFactors = FALSE
        )
        write_csv(hr_tbl, file.path(opt$outdir, "tables", "Borderline_MDSAML_OS_HR.csv"))
      }
    }
  }

  # ------------------------- Figure 3: former class-family barplots -------------------------
  message("Figure 3 class-family barplots skipped: use 9-class figures only.")
  if (FALSE && requireNamespace("ggpubr", quietly = TRUE) && requireNamespace("reshape2", quietly = TRUE)) {
    if (all(c("ELN2022_IPSSM","WHO_2016","WHO_2022","ICC") %in% colnames(full_data))) {
      full_data$meta_group <- cluster_family_map9[as.character(full_data$ClusterPlot)]
      full_data$meta_group <- factor(full_data$meta_group, levels = class_family_levels9)

      make_bar <- function(df, xvar, palette, title) {
        mat_levels <- names(table(df[[xvar]]))
        meta_levels <- levels(df$meta_group)
        mat <- matrix(0, length(meta_levels), length(mat_levels))
        rownames(mat) <- meta_levels
        colnames(mat) <- mat_levels
        for (i in seq_along(meta_levels)) {
          for (j in seq_along(mat_levels)) {
            mat[i, j] <- sum(df$meta_group == meta_levels[i] & df[[xvar]] == mat_levels[j], na.rm=TRUE)
          }
        }
        ggpubr::ggbarplot(reshape2::melt(mat), "Var1", "value",
                          fill = "Var2", color = NA, palette = palette,
                          label = TRUE, lab.col = NA) +
          xlab("Class families") + ylab("Number of patients") +
          ggtitle(title) +
          theme(axis.text.x = element_text(size=14.5, angle = 45, vjust = 0.2, hjust=0.2),
                legend.position="right", legend.text = element_text(size=12), legend.title=element_text(size=14))
      }

      # Helper: assign similar hues to similar diagnostic groups across WHO/ICC
      diag_palette <- function(levels_vec) {
        lv <- as.character(levels_vec)
        grp <- dplyr::case_when(
          grepl("^AML", lv) ~ "AML",
          grepl("^MDS/AML", lv) ~ "MDSAML",
          grepl("MDS/MPN", lv) ~ "MDSMPN",
          grepl("CMML", lv) ~ "CMML",
          grepl("aCML", lv, ignore.case = TRUE) ~ "aCML",
          grepl("MDS", lv) ~ "MDS",
          TRUE ~ "other"
        )
        base <- list(
          AML    = c("#7f1d1d","#b91c1c","#dc2626","#ef4444","#f87171"),
          MDS    = c("#0f766e","#14b8a6","#5eead4","#99f6e4","#ccfbf1"),
          MDSAML = c("#5b21b6","#7c3aed","#a855f7","#c4b5fd"),
          MDSMPN = c("#065f46","#10b981","#6ee7b7","#a7f3d0"),
          CMML   = c("#92400e","#d97706","#f59e0b"),
          aCML   = c("#4b5563","#9ca3af"),
          other  = c("#111827","#6b7280","#9ca3af")
        )
        pal <- setNames(rep(NA_character_, length(lv)), lv)
        for (g in unique(grp)) {
          idx <- which(grp == g)
          if (length(idx) == 0) next
          base_cols <- base[[g]]
          if (is.null(base_cols)) base_cols <- base$other
          pal[lv[idx]] <- grDevices::colorRampPalette(base_cols)(length(idx))
        }
        pal
      }

      riskcolor <- c("#202020","#774411","#DDAA77","#702020","#c95F02","#009E73",
                     "#440154", "#453581","#34618D","#24878E","#88CCAA","#77CC77")
      # Use harmonized palettes for diagnostics (similar hues for similar diagnoses)
      col2016 <- diag_palette(names(table(full_data$WHO_2016)))
      col2022 <- diag_palette(names(table(full_data$WHO_2022)))
      mycolor2 <- diag_palette(names(table(full_data$ICC)))

      risk_var_meta <- if ("RiskStrat_plot" %in% colnames(full_data)) "RiskStrat_plot" else "ELN2022_IPSSM"
      barplot_eln_meta <- make_bar(full_data, risk_var_meta, riskcolor, "External ELN/IPSS-M categories across MARCS class families")
      barplot_who2016_meta <- make_bar(full_data, "WHO_2016", col2016, "WHO 2016 diagnoses across MARCS class families")
      barplot_who2022_meta <- make_bar(full_data, "WHO_2022", col2022, "WHO 2022 diagnoses across MARCS class families")
      barplot_icc_meta <- make_bar(full_data, "ICC", mycolor2, "ICC diagnoses across MARCS class families")

      fig3 <- ggpubr::ggarrange(barplot_eln_meta, barplot_who2016_meta, barplot_who2022_meta, barplot_icc_meta,
                                ncol = 2, nrow = 2, labels = c("A","B","C","D"),
                                font.label = list(size = FIG_PANEL_LABEL_SIZE, face = "bold"))
      save_plot_all(fig3, file.path(opt$outdir, "figures_main", "Fig3_barplots_meta_2x2"), 12, 7.5)
    } else {
      warning("Skipping Figure 3: missing ELN2022_IPSSM/WHO_2016/WHO_2022/ICC")
    }
  }

  # ------------------------- Figure 4: class barplots (2x2) -------------------------
  message("Figure 4: class barplots + sankey/hist combined.")
  if (requireNamespace("ggpubr", quietly = TRUE) && requireNamespace("reshape2", quietly = TRUE)) {
    if (all(c("ELN2022_IPSSM","WHO_2016","WHO_2022","ICC") %in% colnames(full_data))) {
      make_bar_cl <- function(df, xvar, palette, title, legend_ncol = 1, legend_title = NULL,
                              x_text_size = 8, x_label_width = 18) {
        cl_levels <- levels(df$ClusterPlot)
        x_levels <- names(table(df[[xvar]]))
        mat <- matrix(0, length(cl_levels), length(x_levels))
        rownames(mat) <- cl_levels
        colnames(mat) <- x_levels
        for (i in seq_along(cl_levels)) {
          for (j in seq_along(x_levels)) {
            mat[i, j] <- sum(df$ClusterPlot == cl_levels[i] & df[[xvar]] == x_levels[j], na.rm=TRUE)
          }
        }
        pal_use <- palette
        if (!is.null(names(pal_use))) {
          extra <- setdiff(x_levels, names(pal_use))
          if (length(extra) > 0) {
            pal_use <- c(pal_use, setNames(scales::hue_pal()(length(extra)), extra))
          }
        }
        p <- ggpubr::ggbarplot(reshape2::melt(mat), "Var1", "value",
                          fill = "Var2", color = NA, palette = pal_use,
                          label = FALSE, lab.col = NA) +
          xlab("MARCS classes") + ylab("Number of patients") +
          ggtitle(title) +
          scale_x_discrete(limits = cl_levels, labels = function(x) wrap_cluster_label(x, width = x_label_width)) +
          theme_marcs_minimal() +
          theme(
            axis.text.x = element_text(size = x_text_size, angle = 45, vjust = 1, hjust = 1, lineheight = 0.9),
            axis.text.y = element_text(size = FIG_AXIS_TEXT_SIZE),
            axis.title = element_text(size = FIG_AXIS_TITLE_SIZE),
            plot.title = element_text(size = FIG_TITLE_SIZE, face = "bold"),
            legend.position = "right",
            legend.text = element_text(size = FIG_LEGEND_TEXT_SIZE),
            legend.title = element_text(size = FIG_LEGEND_TITLE_SIZE),
            legend.key.size = grid::unit(0.35, "cm"),
            plot.margin = margin(5, 5, if (x_text_size > 10) 22 else 12, 5)
          ) +
          guides(fill = guide_legend(title = legend_title, ncol = legend_ncol, byrow = TRUE))
        if (!is.null(names(pal_use))) {
          p <- p + scale_fill_manual(values = pal_use, breaks = x_levels, drop = FALSE)
        }
        p
      }

      riskcolor <- c("#202020","#774411","#DDAA77","#702020","#c95F02","#009E73",
                     "#440154", "#453581","#34618D","#24878E","#88CCAA","#77CC77")
      eln_ipssm_levels <- c("ELN2022_adverse","ELN2022_intermediate","ELN2022_favorable",
                            "ELN2024_adverse","ELN2024_intermediate","ELN2024_favorable",
                            "IPSSM_Very-High","IPSSM_High","IPSSM_Moderate-High",
                            "IPSSM_Moderate-Low","IPSSM_Low","IPSSM_Very-Low")
      riskcolor_named <- setNames(riskcolor, eln_ipssm_levels)
      eln2022_pal <- c("ELN2022_adverse"="#202020","ELN2022_intermediate"="#774411","ELN2022_favorable"="#DDAA77")
      # Distinct triad for ELN2024 (avoid overlap with ELN2022)
      eln2024_pal <- c("ELN2024_adverse"="#702020","ELN2024_intermediate"="#c95F02","ELN2024_favorable"="#009E73")
      ipssm_pal <- c("IPSSM_Very-High"="#440154","IPSSM_High"="#453581","IPSSM_Moderate-High"="#34618D",
                     "IPSSM_Moderate-Low"="#24878E","IPSSM_Low"="#88CCAA","IPSSM_Very-Low"="#77CC77")
      col2016 <- c("grey80","#ee4455ff","#CC99BB","#ee7688ff","#CC4477",
                   "#771122","#771155","#aa0066",
                   "#a03020", "#BB4455ff", "#991122","#771188",
                   "grey35",
                   "#DDCC77","#777711",
                   "#88CCAA","#117777","#44AAAA","#77CCCC",
                   "#77AADD","#114477","#4477AA","#1177AA","darkblue",
                   "#AAAA4477","#E4795EFF","#EA9B3D","darkgrey")
      col2022 <- c("grey80","#ee4455ff","#CC99BB", "#771122","#771155","#aa0066","#ee7688ff","#CC4477","#BB4455ff","#a03020",  "#CC4477","grey35","#88CCAA","#1177AA","darkblue","#117777","#119944","#E4795EFF","#EA9B3D","#77AADD","#117744")
      mycolor2 <- c("grey80","#ee4477ff","#CC99BB", "#771122","#7500c0","#9900aa","#aa0066","#ee7688ff","#aa0066","#CC4477","#BB4455ff","#dd89aa", "#bb3020","#100000","grey35", "#88CCAA","darkblue","#117777","#119944","#aa0077","#770050","#500077","#006608","#550001","#E4795EFF","#EA9B3D","red","blue", "yellow", "green", "pink","darkred","grey")

      risk_var_cluster <- if ("RiskStrat_plot" %in% colnames(full_data)) "RiskStrat_plot" else "ELN2022_IPSSM"
      barplot_eln_cluster <- make_bar_cl(full_data, risk_var_cluster, riskcolor_named, "External ELN/IPSS-M categories across MARCS classes",
                                         legend_ncol = 1, legend_title = "ELN2022 / ELN2024 / IPSS-M")
      barplot_who2016_cluster <- make_bar_cl(full_data, "WHO_2016", col2016, "WHO 2016 diagnoses across MARCS classes",
                                             legend_ncol = 2, legend_title = "WHO 2016")
      barplot_who2022_cluster <- make_bar_cl(full_data, "WHO_2022", col2022, "WHO 2022 diagnoses across MARCS classes",
                                             legend_ncol = 2, legend_title = "WHO 2022")
      barplot_icc_cluster <- make_bar_cl(full_data, "ICC", mycolor2, "ICC diagnoses across MARCS classes",
                                         legend_ncol = 2, legend_title = "ICC")

      fig4 <- ggpubr::ggarrange(barplot_eln_cluster, barplot_who2016_cluster, barplot_who2022_cluster, barplot_icc_cluster,
                                ncol = 2, nrow = 2, labels = c("A","B","C","D"),
                                font.label = list(size = FIG_PANEL_LABEL_SIZE, face = "bold"))
      save_plot_all(fig4, file.path(opt$outdir, "figures_main", "Fig4_barplots_clusters_2x2"), 20, 14)

      # Versione Fig4 con ELN2022, ELN2024, IPSS-M
      norm_ipssm_plot <- function(x) {
        x2 <- tolower(as.character(x))
        x2 <- str_replace_all(x2, "_", " ")
        x2 <- str_replace_all(x2, "-", " ")
        x2 <- str_replace_all(x2, "\\s+", " ")
        x2 <- str_trim(x2)
        dplyr::case_when(
          str_detect(x2, "very low") ~ "IPSSM_Very-Low",
          str_detect(x2, "moderate low") ~ "IPSSM_Moderate-Low",
          str_detect(x2, "moderate high") ~ "IPSSM_Moderate-High",
          str_detect(x2, "very high") ~ "IPSSM_Very-High",
          str_detect(x2, "high") ~ "IPSSM_High",
          str_detect(x2, "low") ~ "IPSSM_Low",
          TRUE ~ as.character(x)
        )
      }
      if ("IPSSM_risk" %in% colnames(full_data)) {
        full_data$IPSSM_risk_plot <- norm_ipssm_plot(full_data$IPSSM_risk)
      }
      if (all(c("ELN2022_plot","ELN2024_plot") %in% colnames(full_data)) && "IPSSM_risk_plot" %in% colnames(full_data)) {
        bar_eln2022 <- make_bar_cl(full_data %>% filter(!is.na(ELN2022_plot)), "ELN2022_plot", eln2022_pal,
                                   "ELN2022 categories across MARCS classes", legend_ncol = 1, legend_title = "ELN2022",
                                   x_text_size = 14.5, x_label_width = 13)
        bar_eln2024 <- make_bar_cl(full_data %>% filter(!is.na(ELN2024_plot)), "ELN2024_plot", eln2024_pal,
                                   "ELN2024 categories across MARCS classes", legend_ncol = 1, legend_title = "ELN2024",
                                   x_text_size = 14.5, x_label_width = 13)
        bar_ipssm <- make_bar_cl(full_data %>% filter(!is.na(IPSSM_risk_plot)), "IPSSM_risk_plot", ipssm_pal,
                                 "IPSS-M categories across MARCS classes", legend_ncol = 1, legend_title = "IPSS-M",
                                 x_text_size = 14.5, x_label_width = 13)
        fig4_risks <- ggpubr::ggarrange(bar_eln2022, bar_eln2024, bar_ipssm,
                                        ncol = 1, nrow = 3, labels = c("A","B","C"),
                                        font.label = list(size = FIG_PANEL_LABEL_SIZE, face = "bold"))
        save_plot_all(fig4_risks, file.path(opt$outdir, "figures_main", "Fig4_ELN2022_ELN2024_IPSSM_by_cluster"), 15, 15)
        save_plot_all(fig4_risks, file.path(opt$outdir, "figures_supplementary", "SuppS8_ELN2022_ELN2024_IPSSM_by_cluster"), 15, 15)

        # Four-way Sankey: each risk model links directly to MARCS classes.
        full_data_sankey4 <- full_data
        full_data_sankey4$ELN2022_plot[is.na(full_data_sankey4$ELN2022_plot)] <- "ELN2022_Not available"
        full_data_sankey4$ELN2024_plot[is.na(full_data_sankey4$ELN2024_plot)] <- "ELN2024_Not available"
        full_data_sankey4$IPSSM_risk_plot[is.na(full_data_sankey4$IPSSM_risk_plot)] <- "IPSSM_Not available"
        sankey_counts_4way <- make_fourway_sankey_counts(full_data_sankey4, "ClusterPlot")
        write_csv(sankey_counts_4way, file.path(opt$outdir, "tables", "Fig4_sankey_ELN2022_ELN2024_IPSSM_to_MARCS_counts.csv"))
        sankey_totals_4way <- sankey_counts_4way %>%
          group_by(model) %>%
          summarise(n_links = sum(n), n_groups = n_distinct(risk_group), .groups = "drop")
        write_csv(sankey_totals_4way, file.path(opt$outdir, "tables", "Fig4_sankey_ELN2022_ELN2024_IPSSM_to_MARCS_model_totals.csv"))
        risk_pal_4way <- c(
          eln2022_pal,
          "ELN2022_Not available" = "#D9D9D9",
          eln2024_pal,
          "ELN2024_Not available" = "#D9D9D9",
          ipssm_pal,
          "IPSSM_Not available" = "#D9D9D9"
        )
        save_base_plot_all(
          file.path(opt$outdir, "figures_main", "Fig4_sankey_ELN2022_ELN2024_IPSSM_to_clusters"),
          12, 9,
          function() {
            draw_fourway_sankey(
              sankey_counts_4way,
              cluster_palette = cluster_palette9,
              cluster_levels = cluster_levels9,
              risk_palette = risk_pal_4way,
              total_patients = nrow(full_data_sankey4)
            )
          }
        )

        selected_eln2024_file <- file.path(dirname(opt$fig2_data), "patients_3scores.csv")
        if ("ELN2022_IPSSM" %in% colnames(full_data) && file.exists(selected_eln2024_file)) {
          selected_eln2024 <- suppressMessages(read_csv(selected_eln2024_file, show_col_types = FALSE)) %>%
            distinct(ID, .keep_all = TRUE) %>%
            transmute(ID, ELN2024_selected = norm_eln_label(ELN2024, "ELN2024"))
          selected_sankey_data <- full_data %>%
            mutate(ELN2022_IPSSM_selected = trim_chr(ELN2022_IPSSM)) %>%
            left_join(selected_eln2024, by = "ID") %>%
            mutate(
              selected_risk = if_else(!is.na(ELN2024_selected), ELN2024_selected, ELN2022_IPSSM_selected),
              selected_model = case_when(
                str_detect(selected_risk, "^ELN2022_") ~ "ELN2022",
                str_detect(selected_risk, "^ELN2024_") ~ "ELN2024",
                str_detect(selected_risk, "^IPSSM_") ~ "IPSSM",
                TRUE ~ NA_character_
              )
            )
          sankey_counts_selected <- selected_sankey_data %>%
            filter(
              !is.na(selected_model), !is.na(selected_risk),
              selected_risk != "IPSSM_NA",
              !is.na(ClusterPlot)
            ) %>%
            count(model = selected_model, risk_group = selected_risk, marcs = ClusterPlot, name = "n")
          write_csv(sankey_counts_selected, file.path(opt$outdir, "tables", "Fig4_sankey_ELN2022_ELN2024_IPSSM_to_MARCS_selected_counts.csv"))
          sankey_totals_selected <- sankey_counts_selected %>%
            group_by(model) %>%
            summarise(n_links = sum(n), n_groups = n_distinct(risk_group), .groups = "drop")
          write_csv(sankey_totals_selected, file.path(opt$outdir, "tables", "Fig4_sankey_ELN2022_ELN2024_IPSSM_to_MARCS_selected_model_totals.csv"))
          selected_caption <- paste0(
            "selected cohorts: ",
            paste0(sankey_totals_selected$model, " n = ", format(sankey_totals_selected$n_links, big.mark = ",", trim = TRUE), collapse = "; "),
            "; IPSS-M excludes IPSSM_NA"
          )
          selected_caption_short <- paste0(
            "selected cohorts: ",
            paste0(sankey_totals_selected$model, " n = ", format(sankey_totals_selected$n_links, big.mark = ",", trim = TRUE), collapse = "; ")
          )
          selected_caption_counts_only <- paste0(
            paste0(sankey_totals_selected$model, " n = ", format(sankey_totals_selected$n_links, big.mark = ",", trim = TRUE), collapse = "; ")
          )
          save_base_plot_all(
            file.path(opt$outdir, "figures_main", "Fig4_sankey_ELN2022_ELN2024_IPSSM_to_clusters_selected_patients"),
            12, 9,
            function() {
              draw_fourway_sankey(
                sankey_counts_selected,
                cluster_palette = cluster_palette9,
                cluster_levels = cluster_levels9,
                risk_palette = risk_pal_4way,
                target_stack = "sum",
                source_scale = "absolute",
                caption = selected_caption
              )
            }
          )
          save_base_plot_all(
            file.path(opt$outdir, "figures_main", "Fig4_sankey_selected_patients_diagnosis_histograms_letter"),
            8.5, 11,
            function() {
              draw_selected_sankey_hist_letter(
                sankey_counts_selected,
                full_data = full_data,
                cluster_palette = cluster_palette9,
                cluster_levels = cluster_levels9,
                risk_palette = risk_pal_4way,
                caption = selected_caption_short
              )
            }
          )
          save_base_plot_all(
            file.path(opt$outdir, "figures_main", "Fig4_sankey_selected_patients_diagnosis_histograms_letter_sankey2thirds"),
            8.5, 11,
            function() {
              draw_selected_sankey_hist_letter(
                sankey_counts_selected,
                full_data = full_data,
                cluster_palette = cluster_palette9,
                cluster_levels = cluster_levels9,
                risk_palette = risk_pal_4way,
                caption = selected_caption_short,
                layout = "sankey_2thirds"
              )
            }
          )
          save_base_plot_all(
            file.path(opt$outdir, "figures_main", "Fig4_sankey_selected_patients_diagnosis_histograms_letter_sankey2thirds_counts_only"),
            8.5, 11,
            function() {
              draw_selected_sankey_hist_letter(
                sankey_counts_selected,
                full_data = full_data,
                cluster_palette = cluster_palette9,
                cluster_levels = cluster_levels9,
                risk_palette = risk_pal_4way,
                caption = selected_caption_counts_only,
                layout = "sankey_2thirds"
              )
            }
          )
        } else {
          warning("Selected-patient Sankey skipped: missing ELN2022_IPSSM or patients_3scores.csv.")
        }
      }

      # Combined Sankey + histograms (main figure) using networkD3 + webshot (no ggalluvial)
      if (requireNamespace("networkD3", quietly = TRUE)) {
        sankey_df <- full_data %>%
          select(RiskStrat_plot, ClusterPlotFig1) %>%
          filter(!is.na(RiskStrat_plot), RiskStrat_plot != "IPSSM_NA", !is.na(ClusterPlotFig1))
        if (nrow(sankey_df) > 0) {
          links <- as.data.frame(table(sankey_df))
          nodes <- data.frame(name = unique(c(as.character(links$RiskStrat_plot), as.character(links$ClusterPlotFig1))))
          nodes$id <- 0:(nrow(nodes) - 1)
          links$Source <- match(links$RiskStrat_plot, nodes$name) - 1
          links$Target <- match(links$ClusterPlotFig1, nodes$name) - 1
          links <- links[links$Freq > 0, ]
          node_names <- nodes$name
          risk_pal <- c(riskcolor_named, eln2022_pal, eln2024_pal, ipssm_pal)
          node_cols <- sapply(node_names, function(nm) {
            if (nm %in% names(cluster_palette9)) return(cluster_palette9[[nm]])
            if (nm %in% names(risk_pal)) return(risk_pal[[nm]])
            "#C7C7C7"
          })
          colourScale <- paste0(
            'd3.scaleOrdinal().domain([',
            paste(sprintf('"%s"', node_names), collapse = ","),
            ']).range([',
            paste(sprintf('"%s"', node_cols), collapse = ","),
            '])'
          )
          sankeyPlot <- networkD3::sankeyNetwork(
            Links = links, Nodes = nodes,
            Source = "Source", Target = "Target", Value = "Freq", NodeID = "name",
            NodeGroup = "name",
            fontSize = 16, nodeWidth = 25, fontFamily = "sans-serif",
            iterations = 0, sinksRight = TRUE,
            colourScale = colourScale
          )
          sankey_html <- file.path(opt$outdir, "figures_main", "Fig4_sankey_Risk_to_clusters.html")
          networkD3::saveNetwork(sankeyPlot, sankey_html, selfcontained = FALSE)
          phantom_ok <- FALSE
          if (requireNamespace("webshot", quietly = TRUE)) {
            phantom_ok <- tryCatch(webshot::is_phantomjs_installed(), error = function(e) FALSE)
          }
          if (isTRUE(phantom_ok)) {
            sankey_png <- file.path(opt$outdir, "figures_main", "Fig4_sankey_Risk_to_clusters.png")
            try(webshot::webshot(sankey_html, sankey_png, vwidth = 900, vheight = 1500), silent = TRUE)
            if (file.exists(sankey_png)) {
              sankey_img <- png::readPNG(sankey_png)
              sankey_grob <- grid::rasterGrob(sankey_img, interpolate = TRUE)
              sankey_panel <- ggplot() +
                theme_void() +
                annotation_custom(sankey_grob, xmin = -Inf, xmax = Inf, ymin = -Inf, ymax = Inf) +
                theme(plot.margin = margin(5, 5, 5, 5))

              bar_theme <- theme(
                axis.text.x = element_text(angle = 45, hjust = 1, size = FIG_AXIS_TEXT_SIZE),
                axis.text.y = element_text(size = FIG_AXIS_TEXT_SIZE),
                axis.title = element_text(size = FIG_AXIS_TITLE_SIZE),
                plot.title = element_text(size = FIG_TITLE_SIZE, face = "bold"),
                legend.text = element_text(size = FIG_LEGEND_TEXT_SIZE),
                legend.title = element_text(size = FIG_LEGEND_TITLE_SIZE),
                legend.key.size = grid::unit(0.35, "cm"),
                legend.spacing.y = grid::unit(0.1, "cm"),
                plot.margin = margin(5, 5, 5, 5)
              )

              b2016 <- barplot_who2016_cluster + bar_theme
              b2022 <- barplot_who2022_cluster + bar_theme
              bicc  <- barplot_icc_cluster + bar_theme

              right_col <- ggpubr::ggarrange(
                b2016, b2022, bicc,
                ncol = 1, nrow = 3, labels = c("b","c","d"),
                font.label = list(size = FIG_PANEL_LABEL_SIZE, face = "bold")
              )
              combined_sankey_hist <- ggpubr::ggarrange(
                sankey_panel, right_col,
                ncol = 2, widths = c(1.45, 1),
                labels = c("a",""), font.label = list(size = FIG_PANEL_LABEL_SIZE, face = "bold")
              )
              save_plot_all(combined_sankey_hist, file.path(opt$outdir, "figures_main", "Fig4_sankey_hist_combined"), 14, 12)
            } else {
              warning("Sankey PNG not created; combined figure skipped.")
            }
          } else {
            warning("webshot/phantomjs not available; combined sankey+hist figure skipped.")
          }
        } else {
          warning("Sankey data empty; skipping combined sankey+hist figure.")
        }
      } else {
        warning("Package 'networkD3' not installed; skipping combined sankey+hist figure.")
      }
    } else {
      warning("Skipping Figure 4: missing ELN2022_IPSSM/WHO_2016/WHO_2022/ICC")
    }
  }

  # ------------------------- Sankey: ELN/IPSSM -> Cluster -------------------------
  if (requireNamespace("networkD3", quietly = TRUE)) {
    if (all(c("RiskStrat_plot","ClusterPlotFig1") %in% colnames(full_data))) {
      sankey_df <- full_data %>%
        select(RiskStrat_plot, ClusterPlotFig1) %>%
        filter(!is.na(RiskStrat_plot), !is.na(ClusterPlotFig1))
      if (nrow(sankey_df) > 0) {
        links <- as.data.frame(table(sankey_df))
        nodes <- data.frame(name = unique(c(as.character(links$RiskStrat_plot), as.character(links$ClusterPlotFig1))))
        nodes$id <- 0:(nrow(nodes) - 1)
        links$Source <- match(links$RiskStrat_plot, nodes$name) - 1
        links$Target <- match(links$ClusterPlotFig1, nodes$name) - 1
        links <- links[links$Freq > 0, ]
        node_names <- nodes$name
        risk_pal <- c(riskcolor_named, eln2022_pal, eln2024_pal, ipssm_pal)
        node_cols <- sapply(node_names, function(nm) {
          if (nm %in% names(cluster_palette9)) return(cluster_palette9[[nm]])
          if (nm %in% names(risk_pal)) return(risk_pal[[nm]])
          "#C7C7C7"
        })
        colourScale <- paste0(
          'd3.scaleOrdinal().domain([',
          paste(sprintf('"%s"', node_names), collapse = ","),
          ']).range([',
          paste(sprintf('"%s"', node_cols), collapse = ","),
          '])'
        )
        sankeyPlot <- networkD3::sankeyNetwork(
          Links = links, Nodes = nodes,
          Source = "Source", Target = "Target", Value = "Freq", NodeID = "name",
          NodeGroup = "name",
          fontSize = 16, nodeWidth = 25, fontFamily = "sans-serif",
          iterations = 0, sinksRight = TRUE,
          colourScale = colourScale
        )
        sankey_html <- file.path(opt$outdir, "figures_main", "Fig4_sankey_Risk_to_clusters.html")
        networkD3::saveNetwork(sankeyPlot, sankey_html, selfcontained = FALSE)
        phantom_ok <- FALSE
        if (requireNamespace("webshot", quietly = TRUE)) {
          phantom_ok <- tryCatch(webshot::is_phantomjs_installed(), error = function(e) FALSE)
        }
        if (isTRUE(phantom_ok)) {
          png_out <- file.path(opt$outdir, "figures_main", "Fig4_sankey_Risk_to_clusters.png")
          try(webshot::webshot(sankey_html, png_out, vwidth = 900, vheight = 1500), silent = TRUE)
        } else {
          warning("webshot/phantomjs not available; sankey saved as HTML only.")
        }
      }
    }
  } else {
    warning("Skipping sankey: package 'networkD3' not installed.")
  }

  # ------------------------- Supplementary: disease & treatment survival -------------------------
  if (requireNamespace("survminer", quietly = TRUE) && requireNamespace("patchwork", quietly = TRUE)) {
    custom_palette9 <- cluster_palette9
    custom_meta <- c(
      "TP53-complex family" = "#2f0000",
      "Aggressive MR classes" = "#9B2226",
      "AML-defined / continuum classes" = "#EE9B00",
      "Low-blast dysplastic classes" = "#0A9396"
    )
    # Consistent palette + fixed cluster order
    simple_palette9 <- cluster_palette9
    cluster_order9 <- cluster_levels9

    apply_simple_palette <- function(groups) {
      present <- cluster_order9[cluster_order9 %in% unique(as.character(groups))]
      if (length(present) == 0) present <- unique(as.character(groups))
      groups <- factor(groups, levels = present)
      pal_use <- simple_palette9[levels(groups)]
      if (any(is.na(pal_use))) {
        pal_use[is.na(pal_use)] <- scales::hue_pal()(sum(is.na(pal_use)))
      }
      list(groups = groups, pal = unname(pal_use))
    }

    # AML vs MDS (by WHO_2016) - OS/PFS
    if ("WHO_2016" %in% colnames(full_data)) {
      sub_aml <- full_data %>% filter(grepl("AML", WHO_2016))
      sub_mds <- full_data %>% filter(grepl("MDS", WHO_2016))

      plot_km <- function(df, time_col, status_col, group_col, title, pal) {
        df <- df %>% filter(!is.na(.data[[time_col]]), !is.na(.data[[status_col]]))
        if (nrow(df) < 50) return(NULL)
        keep <- names(table(df[[group_col]])[table(df[[group_col]]) >= 0.02 * nrow(df)])
        df <- df %>% filter(.data[[group_col]] %in% keep)
        if (nrow(df) < 50) return(NULL)
        tmp <- data.frame(
          time = df[[time_col]],
          status = df[[status_col]],
          group = df[[group_col]]
        )
        tmp <- tmp[is.finite(tmp$time) & !is.na(tmp$status) & !is.na(tmp$group), , drop = FALSE]
        if (nrow(tmp) == 0) return(NULL)
        ap <- apply_simple_palette(tmp$group)
        tmp$group <- ap$groups
        fit <- survival::survfit(survival::Surv(time, status) ~ group, data = tmp)
        endpoint <- ifelse(time_col %in% c("OS","OS_TIME","OS_time","OS_YEARS","time"), "OS", "PFS")
        record_km_stats(fit, "Supp_OS_PFS_MDS_AML_clusters", endpoint, group_col, title)
        g <- survminer::ggsurvplot(
          fit,
          data = tmp, palette = ap$pal, pval = TRUE, conf.int = FALSE,
          risk.table = TRUE, risk.table.y.text = TRUE, xlim = c(0, 5), break.time.by = 1,
          ggtheme = theme_marcs(), title = title, ylab = km_y_label(endpoint)
        )
        g$plot <- g$plot + theme(legend.position = "none")
        g$table <- g$table + theme(legend.position = "none")
        g$plot + g$table + patchwork::plot_layout(ncol = 1, heights = c(3,1))
      }

      aml_os <- plot_km(sub_aml, "OS", "OS_STATUS", "ClusterPlot", "Overall Survival - AML", custom_palette9)
      mds_os <- plot_km(sub_mds, "OS", "OS_STATUS", "ClusterPlot", "Overall Survival - MDS", custom_palette9)
      if (!is.null(aml_os) && !is.null(mds_os)) {
        combined <- aml_os | mds_os
        save_plot_all(combined, file.path(opt$outdir, "figures_supplementary", "Supp_OS_PFS_MDS_AML_clusters"), 14, 7)
      }
    }

    # Treatment OS/PFS by MARCS class
    if ("Treatment" %in% colnames(full_data) || "Treatment.x" %in% colnames(full_data)) {
      if ("Treatment.x" %in% colnames(full_data)) {
        full_data <- full_data %>% rename(Treatment = Treatment.x)
      }
      treat_palette <- c("HMA" = "#4575b4", "Intensive" = "#d73027")

      plot_treat <- function(df, time_col, status_col, title_prefix) {
        d0 <- df %>% filter(Treatment == 0)
        d1 <- df %>% filter(Treatment == 1)
        mk_plot <- function(d, title) {
          keep <- names(table(d$ClusterPlot)[table(d$ClusterPlot) >= 20])
          d <- d %>% filter(ClusterPlot %in% keep)
          tmp <- data.frame(
            time = d[[time_col]],
            status = d[[status_col]],
            group = d$ClusterPlot
          )
          tmp <- tmp[is.finite(tmp$time) & !is.na(tmp$status) & !is.na(tmp$group), , drop = FALSE]
          if (nrow(tmp) < 10) return(NULL)
          ap <- apply_simple_palette(tmp$group)
          tmp$group <- ap$groups
          fit <- survival::survfit(survival::Surv(time, status) ~ group, data = tmp)
          endpoint <- ifelse(time_col %in% c("OS","OS_TIME","OS_time","OS_YEARS","time"), "OS", "PFS")
          record_km_stats(fit, "Supp_Treatment_OS_PFS_clusters", endpoint, "ClusterPlot", title)
          g <- survminer::ggsurvplot(
            fit,
            data = tmp, palette = ap$pal, pval = TRUE, conf.int = FALSE,
            risk.table = TRUE, risk.table.y.text = TRUE, xlim = c(0, 5), break.time.by = 1,
            ggtheme = theme_marcs(), title = title, ylab = km_y_label(endpoint)
          )
          g$plot + g$table + patchwork::plot_layout(ncol = 1, heights = c(3,1))
        }
        p0 <- mk_plot(d0, paste0(title_prefix, " - HMA"))
        p1 <- mk_plot(d1, paste0(title_prefix, " - Intensive"))
        if (!is.null(p0) && !is.null(p1)) (p0 | p1) else NULL
      }

      os_by_treat <- plot_treat(full_data, "OS", "OS_STATUS", "Overall Survival")
      pfs_by_treat <- plot_treat(full_data %>% filter(!is.na(PFS_YEARS)), "PFS_YEARS", "PFS_STATUS", "Progression-Free Survival")
      if (!is.null(os_by_treat) && !is.null(pfs_by_treat)) {
        combined <- os_by_treat / pfs_by_treat
        save_plot_all(combined, file.path(opt$outdir, "figures_supplementary", "Supp_Treatment_OS_PFS_clusters"), 16, 16)
      }
    }
  }

  # ------------------------- Supplementary: treatment assignment from external cohorts -------------------------
  if (requireNamespace("survminer", quietly = TRUE) && requireNamespace("ggpubr", quietly = TRUE)) {
    if (all(c("ID","ClusterPlot","OS","OS_STATUS") %in% colnames(full_data))) {
      treat_df <- assign_treatment_external(full_data, input_dir)
      treat_df$OS_TIME <- col_first(treat_df, c("OS","OS_time","OS_YEARS","time"))
      treat_df$OS_EVENT <- col_first(treat_df, c("OS_STATUS","OS_event","status","OS_EVENT"))
      treat_df$PFS_TIME <- col_first(treat_df, c("PFS_YEARS","PFS_TIME","PFS_time"))
      treat_df$PFS_EVENT <- col_first(treat_df, c("PFS_STATUS","PFS_EVENT","PFS_event"))
      treat_df <- treat_df %>% filter(!grepl("CCF", ID), !is.na(TreatmentGroup))

      treat_pal <- c("Intensive"="#d73027", "Non-Intensive"="#4575b4", "Untreated"="#9E9E9E")

      # ---- KM: OS/PFS by class within each treatment group (6 plots, 2x3) ----
      km_by_treat <- function(df, time_col, status_col, tg) {
        d <- df %>% filter(TreatmentGroup == tg, !is.na(.data[[time_col]]), !is.na(.data[[status_col]]))
        d <- d %>% filter(!is.na(ClusterPlot))
        if (nrow(d) < 50) return(NULL)
        keep <- names(table(d$ClusterPlot)[table(d$ClusterPlot) >= 20])
        d <- d %>% filter(ClusterPlot %in% keep)
        if (nrow(d) < 50) return(NULL)
        d$ClusterPlot <- droplevels(d$ClusterPlot)
        pal <- cluster_palette9[levels(d$ClusterPlot)]
        pal[is.na(pal)] <- "grey70"
        tmp <- data.frame(
          time = d[[time_col]],
          status = d[[status_col]],
          group = d$ClusterPlot
        )
        tmp <- tmp[is.finite(tmp$time) & !is.na(tmp$status) & !is.na(tmp$group), , drop = FALSE]
        if (nrow(tmp) < 20) return(NULL)
        fit <- survival::survfit(survival::Surv(time, status) ~ group, data = tmp)
        strata_names <- names(fit$strata)
        if (is.null(strata_names) || length(strata_names) == 0) {
          strata_names <- paste0("group=", as.character(unique(tmp$group)))
          strata_names <- strata_names[!is.na(strata_names)]
          if (length(strata_names) == 0) strata_names <- "group=All"
        }
        n_strata <- length(strata_names)
        legend_labs <- sub("^group=", "", strata_names)
        if (length(legend_labs) != n_strata || n_strata <= 1) legend_labs <- NULL
        plot_pal <- map_palette_to_strata(pal, strata_names)
        if (length(plot_pal) == 0) plot_pal <- setNames(unname(pal[1]), strata_names[1])
        plot_pal[is.na(plot_pal)] <- unname(pal[1])
        endpoint <- ifelse(time_col %in% c("OS","OS_TIME","OS_time","OS_YEARS","time"), "OS", "PFS")
        record_km_stats(fit, "Supp_Treatment_OS_PFS_byCluster_2x3", endpoint, "ClusterPlot", tg)
        g <- survminer::ggsurvplot(
          fit, data = tmp, palette = unname(plot_pal), pval = TRUE, conf.int = FALSE,
          risk.table = TRUE, risk.table.y.text = TRUE, xlim = c(0, 5), break.time.by = 1,
          ggtheme = theme_marcs(),
          title = paste0(endpoint, " - ", tg, " (n=", nrow(tmp), ")"),
          ylab = km_y_label(endpoint),
          legend.title = "Class",
          legend.labs = legend_labs,
          risk.table.col = "strata",
          risk.table.y.text.col = TRUE,
          risk.table.fontsize = 2.7
        )
        table_pal <- if (!is.null(g$table$data$strata)) map_palette_to_strata(pal, g$table$data$strata) else plot_pal
        g <- style_survminer_panel(
          g, plot_pal = plot_pal, table_pal = table_pal, legend_title = "Class",
          legend_ncol = max(1, ceiling(length(strata_names) / 2)),
          show_legend = FALSE, table_y_title = "Patients at risk", table_font = FIG_RISKTABLE_TEXT_SIZE
        )
        g$plot + g$table + patchwork::plot_layout(ncol = 1, heights = c(3, 1.2))
      }

      os_int <- km_by_treat(treat_df, "OS_TIME", "OS_EVENT", "Intensive")
      os_non <- km_by_treat(treat_df, "OS_TIME", "OS_EVENT", "Non-Intensive")
      os_none <- km_by_treat(treat_df, "OS_TIME", "OS_EVENT", "Untreated")

      pfs_int <- NULL
      pfs_non <- NULL
      pfs_none <- NULL
      if (any(!is.na(treat_df$PFS_TIME)) && any(!is.na(treat_df$PFS_EVENT))) {
        pfs_int <- km_by_treat(treat_df, "PFS_TIME", "PFS_EVENT", "Intensive")
        pfs_non <- km_by_treat(treat_df, "PFS_TIME", "PFS_EVENT", "Non-Intensive")
        pfs_none <- km_by_treat(treat_df, "PFS_TIME", "PFS_EVENT", "Untreated")
      }

      if (!is.null(os_int) || !is.null(os_non) || !is.null(os_none)) {
        top_row <- patchwork::wrap_plots(list(os_int, os_non, os_none), ncol = 3)
        bottom_row <- patchwork::wrap_plots(list(pfs_int, pfs_non, pfs_none), ncol = 3)
        combo <- top_row / bottom_row
        save_plot_all(combo, file.path(opt$outdir, "figures_supplementary", "Supp_Treatment_OS_PFS_byCluster_2x3"), 16, 11)
      }

      # HR tables for OS/PFS within each treatment group
      hr_rows <- list()
      for (tg in levels(treat_df$TreatmentGroup)) {
        d <- treat_df %>% filter(TreatmentGroup == tg, !is.na(OS_TIME), !is.na(OS_EVENT), !is.na(ClusterPlot))
        if (nrow(d) > 50 && length(unique(d$ClusterPlot)) > 1) {
          fit <- try(survival::coxph(survival::Surv(OS_TIME, OS_EVENT) ~ ClusterPlot, data = d), silent = TRUE)
          if (!inherits(fit, "try-error")) {
            s <- summary(fit)
            tbl <- data.frame(
              treatment = tg,
              outcome = "OS",
              term = rownames(s$coef),
              HR = exp(s$coef[, "coef"]),
              CI_low = exp(s$coef[, "coef"] - 1.96 * s$coef[, "se(coef)"]),
              CI_high = exp(s$coef[, "coef"] + 1.96 * s$coef[, "se(coef)"]),
              p = s$coef[, "Pr(>|z|)"],
              n = nrow(d),
              stringsAsFactors = FALSE
            )
            hr_rows[[paste0("OS_", tg)]] <- tbl
          }
        }
        if (any(!is.na(treat_df$PFS_TIME)) && any(!is.na(treat_df$PFS_EVENT))) {
          d <- treat_df %>% filter(TreatmentGroup == tg, !is.na(PFS_TIME), !is.na(PFS_EVENT), !is.na(ClusterPlot))
          if (nrow(d) > 50 && length(unique(d$ClusterPlot)) > 1) {
            fit <- try(survival::coxph(survival::Surv(PFS_TIME, PFS_EVENT) ~ ClusterPlot, data = d), silent = TRUE)
            if (!inherits(fit, "try-error")) {
              s <- summary(fit)
              tbl <- data.frame(
                treatment = tg,
                outcome = "PFS",
                term = rownames(s$coef),
                HR = exp(s$coef[, "coef"]),
                CI_low = exp(s$coef[, "coef"] - 1.96 * s$coef[, "se(coef)"]),
                CI_high = exp(s$coef[, "coef"] + 1.96 * s$coef[, "se(coef)"]),
                p = s$coef[, "Pr(>|z|)"],
                n = nrow(d),
                stringsAsFactors = FALSE
              )
              hr_rows[[paste0("PFS_", tg)]] <- tbl
            }
          }
        }
      }
      if (length(hr_rows) > 0) {
        hr_tbl <- dplyr::bind_rows(hr_rows)
        write_csv(hr_tbl, file.path(opt$outdir, "tables", "HR_Treatment_byCluster_OS_PFS.csv"))
      }

      # ---- KM: treatment groups within each cluster (9 KM) ----
      km_treat_within_cluster <- function(df, time_col, status_col) {
        plots <- list()
        for (cl in levels(df$ClusterPlot)) {
          d <- df %>% filter(ClusterPlot == cl, !is.na(.data[[time_col]]), !is.na(.data[[status_col]]), !is.na(TreatmentGroup))
          # keep groups with enough patients
          keep <- names(table(d$TreatmentGroup)[table(d$TreatmentGroup) >= 20])
          d <- d %>% filter(TreatmentGroup %in% keep)
          if (nrow(d) < 40 || length(unique(d$TreatmentGroup)) < 2) next
          d$TreatmentGroup <- droplevels(d$TreatmentGroup)
          pal <- treat_pal[levels(d$TreatmentGroup)]
          tmp <- data.frame(
            time = d[[time_col]],
            status = d[[status_col]],
            group = d$TreatmentGroup
          )
          tmp <- tmp[is.finite(tmp$time) & !is.na(tmp$status) & !is.na(tmp$group), , drop = FALSE]
          if (nrow(tmp) < 20) next
          fit <- survival::survfit(survival::Surv(time, status) ~ group, data = tmp)
          strata_names <- names(fit$strata)
          if (is.null(strata_names) || length(strata_names) == 0) {
            strata_names <- paste0("group=", as.character(unique(tmp$group)))
            strata_names <- strata_names[!is.na(strata_names)]
            if (length(strata_names) == 0) strata_names <- "group=All"
          }
          n_strata <- length(strata_names)
          legend_labs <- sub("^group=", "", strata_names)
          if (length(legend_labs) != n_strata || n_strata <= 1) legend_labs <- NULL
          plot_pal <- map_palette_to_strata(treat_pal, strata_names)
          if (length(plot_pal) == 0) plot_pal <- setNames(unname(treat_pal[1]), strata_names[1])
          plot_pal[is.na(plot_pal)] <- unname(treat_pal[1])
          endpoint <- ifelse(time_col %in% c("OS","OS_TIME","OS_time","OS_YEARS","time"), "OS", "PFS")
          figure_name <- ifelse(endpoint == "OS", "Supp_Treatment_OS_withinCluster_3x3", "Supp_Treatment_PFS_withinCluster_3x3")
          record_km_stats(fit, figure_name, endpoint, "TreatmentGroup", cl)
          g <- survminer::ggsurvplot(
            fit, data = tmp, palette = unname(plot_pal), pval = TRUE, conf.int = FALSE,
            risk.table = TRUE, risk.table.y.text = TRUE, xlim = c(0, 5), break.time.by = 1,
            ggtheme = theme_marcs(),
            title = paste0(endpoint, " - ", cl, " (n=", nrow(tmp), ")"),
            ylab = km_y_label(endpoint),
            legend.title = "Treatment",
            legend.labs = legend_labs,
            risk.table.col = "strata",
            risk.table.y.text.col = TRUE,
            risk.table.fontsize = 2.7
          )
          table_pal <- if (!is.null(g$table$data$strata)) map_palette_to_strata(treat_pal, g$table$data$strata) else plot_pal
          g <- style_survminer_panel(
            g, plot_pal = plot_pal, table_pal = table_pal, legend_title = "Treatment",
            legend_ncol = max(1, ceiling(length(strata_names) / 2)),
            show_legend = TRUE, table_y_title = "Patients at risk", table_font = FIG_RISKTABLE_TEXT_SIZE
          )
          plots[[cl]] <- g$plot + g$table + patchwork::plot_layout(ncol = 1, heights = c(3, 1.2))
        }
        if (length(plots) > 0) {
          grid <- patchwork::wrap_plots(plots, ncol = 3) + patchwork::plot_annotation(tag_levels = "a")
          return(grid)
        }
        NULL
      }

      os_by_cluster <- km_treat_within_cluster(treat_df, "OS_TIME", "OS_EVENT")
      if (!is.null(os_by_cluster)) {
        save_plot_all(os_by_cluster, file.path(opt$outdir, "figures_supplementary", "Supp_Treatment_OS_withinCluster_3x3"), 16, 16)
      }
      if (any(!is.na(treat_df$PFS_TIME)) && any(!is.na(treat_df$PFS_EVENT))) {
        pfs_by_cluster <- km_treat_within_cluster(treat_df, "PFS_TIME", "PFS_EVENT")
        if (!is.null(pfs_by_cluster)) {
          save_plot_all(pfs_by_cluster, file.path(opt$outdir, "figures_supplementary", "Supp_Treatment_PFS_withinCluster_3x3"), 16, 16)
        }
      }

      fmt_med_iqr <- function(x) {
        x <- suppressWarnings(as.numeric(x))
        x <- x[is.finite(x)]
        if (length(x) == 0) return("NA")
        q <- stats::quantile(x, c(0.25, 0.5, 0.75), na.rm = TRUE)
        sprintf("%.1f (%.1f-%.1f)", q[[2]], q[[1]], q[[3]])
      }
      fmt_n_pct <- function(n, den) {
        if (!is.finite(den) || den <= 0) return("0 (0%)")
        sprintf("%d (%.1f%%)", n, 100 * n / den)
      }
      male_flag <- function(x) {
        x2 <- tolower(trimws(as.character(x)))
        x2 %in% c("m", "male", "1", "1.0", "true")
      }
      describe_subset <- function(df) {
        n <- nrow(df)
        sexv <- col_first(df, c("SEX", "sex", "Gender", "gender"))
        agev <- col_first(df, c("AGE", "age"))
        hbv <- col_first(df, c("HB", "HGB", "PB_HGB"))
        pltv <- col_first(df, c("PLT", "PB_PLT"))
        wbcv <- col_first(df, c("WBC", "PB_WBC"))
        bmv <- col_first(df, c("BM_BLASTS_PCT", "BM_BLASTS", "BM_BLAST", "BM_Blast"))
        c(
          "N" = as.character(n),
          "Age, median (IQR)" = fmt_med_iqr(agev),
          "Male sex, n (%)" = fmt_n_pct(sum(male_flag(sexv), na.rm = TRUE), n),
          "Hb, median (IQR)" = fmt_med_iqr(hbv),
          "PLT, median (IQR)" = fmt_med_iqr(pltv),
          "WBC, median (IQR)" = fmt_med_iqr(wbcv),
          "BM blasts, median (IQR)" = fmt_med_iqr(bmv),
          "Intensive, n (%)" = fmt_n_pct(sum(df$TreatmentGroup == "Intensive", na.rm = TRUE), n),
          "Non-intensive, n (%)" = fmt_n_pct(sum(df$TreatmentGroup == "Non-Intensive", na.rm = TRUE), n),
          "Untreated, n (%)" = fmt_n_pct(sum(df$TreatmentGroup == "Untreated", na.rm = TRUE), n)
        )
      }
      mds_mask <- !is.na(full_data$is_AML_flag) & !full_data$is_AML_flag &
        (
          ("WHO_2016" %in% colnames(full_data) & grepl("MDS", as.character(full_data$WHO_2016))) |
          ("WHO_2022" %in% colnames(full_data) & grepl("MDS", as.character(full_data$WHO_2022))) |
          ("ICC" %in% colnames(full_data) & grepl("MDS", as.character(full_data$ICC)))
        )
      ipssm_mask <- if ("RiskStrat_plot" %in% colnames(full_data)) {
        !is.na(full_data$RiskStrat_plot) & grepl("^IPSSM_", full_data$RiskStrat_plot)
      } else if ("IPSSM_risk" %in% colnames(full_data)) {
        !is.na(full_data$IPSSM_risk)
      } else rep(FALSE, nrow(full_data))
      clin_tbl <- as.data.frame(list(
        AML = describe_subset(full_data %>% filter(!is.na(is_AML_flag), is_AML_flag)),
        MDS = describe_subset(full_data[mds_mask, , drop = FALSE]),
        ELN2022 = describe_subset(full_data %>% filter(!is.na(Use_ELN2022), Use_ELN2022)),
        ELN2024 = describe_subset(full_data %>% filter(!is.na(Use_ELN2024), Use_ELN2024)),
        IPSSM = describe_subset(full_data[ipssm_mask, , drop = FALSE])
      ), stringsAsFactors = FALSE)
      clin_tbl <- tibble::rownames_to_column(clin_tbl, var = "Variable")
      write_csv(clin_tbl, file.path(opt$outdir, "tables", "clinical_summary_AML_MDS_ELN2022_ELN2024_IPSSM.csv"))
    }
  }

  # ------------------------- Supplementary: ELN/IPSSM category KM vs clusters -------------------------
  if (requireNamespace("survminer", quietly = TRUE) && requireNamespace("ggpubr", quietly = TRUE)) {
    build_eln_grid <- function(df, group_col, title_prefix, out_base, time_col, status_col,
                               width_in = 16, height_in = 16, panel_ncol = 3) {
      lvls <- unique(df[[group_col]])
      lvls <- lvls[!is.na(lvls) & lvls != "IPSSM_NA"]
      # enforce ordering: ELN adverse -> intermediate -> favorable; IPSSM very-high -> very-low
      if (group_col == "ELN2022_IPSSM") {
        order_vec <- c("ELN2022_adverse","ELN2022_intermediate","ELN2022_favorable",
                       "IPSSM_Very-High","IPSSM_High","IPSSM_Moderate-High",
                       "IPSSM_Moderate-Low","IPSSM_Low","IPSSM_Very-Low")
        lvls <- order_vec[order_vec %in% lvls]
      } else if (group_col == "RiskStrat_plot") {
        order_vec <- c("ELN2022_adverse","ELN2022_intermediate","ELN2022_favorable",
                       "ELN2024_adverse","ELN2024_intermediate","ELN2024_favorable",
                       "IPSSM_Very-High","IPSSM_High","IPSSM_Moderate-High",
                       "IPSSM_Moderate-Low","IPSSM_Low","IPSSM_Very-Low")
        lvls <- order_vec[order_vec %in% lvls]
      } else if (group_col %in% c("IPSSM_risk_plot","IPSSM_risk","IPSSM")) {
        order_vec <- c("IPSSM_Very-High","IPSSM_High","IPSSM_Moderate-High",
                       "IPSSM_Moderate-Low","IPSSM_Low","IPSSM_Very-Low")
        lvls <- order_vec[order_vec %in% lvls]
      } else if (group_col == "ELN2024LI_proxy") {
        order_vec <- c("ELN2024_adverse","ELN2024_intermediate","ELN2024_favorable")
        lvls <- order_vec[order_vec %in% lvls]
      } else {
        lvls <- sort(lvls)
      }

      plots <- list()
      for (lvl in lvls) {
        subdata <- df %>% filter(.data[[group_col]] == lvl)
        is_eln2024_lvl <- grepl("^ELN2024_", as.character(lvl))
        min_cluster_n <- if (is_eln2024_lvl) 1 else 10
        min_total_n <- if (is_eln2024_lvl) 2 else 50
        keep <- names(table(subdata$ClusterPlot)[table(subdata$ClusterPlot) >= min_cluster_n])
        subdata <- subdata %>% filter(ClusterPlot %in% keep)
        if (nrow(subdata) < min_total_n) next
        tmp <- data.frame(
          time = subdata[[time_col]],
          status = subdata[[status_col]],
          group = subdata$ClusterPlot
        )
        tmp <- tmp[is.finite(tmp$time) & !is.na(tmp$status) & !is.na(tmp$group), , drop = FALSE]
        if (nrow(tmp) == 0) next
        ap <- apply_simple_palette(tmp$group)
        tmp$group <- ap$groups
        fit <- survival::survfit(survival::Surv(time, status) ~ group, data = tmp)
        strata_names <- names(fit$strata)
        if (is.null(strata_names) || length(strata_names) == 0) {
          strata_names <- paste0("group=", as.character(unique(tmp$group)))
          strata_names <- strata_names[!is.na(strata_names)]
          if (length(strata_names) == 0) strata_names <- "group=All"
        }
        n_strata <- length(strata_names)
        legend_labs <- sub("^[^=]+=", "", strata_names)
        if (length(legend_labs) != n_strata || n_strata <= 1) legend_labs <- NULL
        plot_pal <- map_palette_to_strata(cluster_palette9, strata_names)
        if (length(plot_pal) == 0) plot_pal <- setNames(unname(cluster_palette9[1]), strata_names[1])
        plot_pal[is.na(plot_pal)] <- unname(cluster_palette9[1])
        endpoint <- ifelse(time_col %in% c("OS","OS_TIME","OS_time","OS_YEARS","time"), "OS", "PFS")
        record_km_stats(fit, out_base, endpoint, "ClusterPlot", paste0(group_col, "=", lvl))
        g <- survminer::ggsurvplot(
          fit, data = tmp, palette = unname(plot_pal),
          pval = TRUE, conf.int = FALSE, risk.table = TRUE, risk.table.y.text = TRUE,
          xlim = c(0, 5), xlab = "Time in years", break.time.by = 1,
          ggtheme = theme_marcs(), title = paste0(title_prefix, " - ", lvl, " (n=", nrow(subdata), ")"),
          ylab = km_y_label(endpoint),
          legend.title = "Class",
          legend.labs = legend_labs,
          risk.table.col = "strata",
          risk.table.y.text.col = TRUE,
          risk.table.fontsize = 2.7
        )
        table_pal <- if (!is.null(g$table$data$strata)) map_palette_to_strata(cluster_palette9, g$table$data$strata) else plot_pal
        g <- style_survminer_panel(
          g, plot_pal = plot_pal, table_pal = table_pal, legend_title = "Class",
          legend_ncol = max(1, ceiling(length(strata_names) / 2)),
          show_legend = FALSE, table_y_title = "Patients at risk", table_font = FIG_RISKTABLE_TEXT_SIZE
        )
        plots[[lvl]] <- g$plot + g$table + patchwork::plot_layout(ncol = 1, heights = c(3, 1.1))
      }
      if (length(plots) > 0) {
        grid <- patchwork::wrap_plots(plots, ncol = panel_ncol) + patchwork::plot_annotation(tag_levels = "a")
        save_plot_all(grid, file.path(opt$outdir, "figures_supplementary", out_base), width_in, height_in)
      }
    }

    if ("RiskStrat_plot" %in% colnames(full_data)) {
      build_eln_grid(full_data, "RiskStrat_plot", "OS", "Supp_ELN2022_ELN2024_IPSSM_OS_by_cluster", "OS", "OS_STATUS")
      if (all(c("PFS_YEARS","PFS_STATUS") %in% colnames(full_data))) {
        build_eln_grid(
          full_data %>% filter(grepl("^IPSSM_", RiskStrat_plot)),
          "RiskStrat_plot", "PFS", "Supp_ELN2022_ELN2024_IPSSM_PFS_by_cluster",
          "PFS_YEARS", "PFS_STATUS", width_in = 12, height_in = 8.5
        )
      }
    }
    if ("ELN2024LI_proxy" %in% colnames(full_data)) {
      build_eln_grid(full_data %>% filter(!is.na(Use_ELN2024), Use_ELN2024, !is.na(ELN2024LI_proxy)), "ELN2024LI_proxy", "OS", "Supp_ELN2024LI_OS_by_cluster", "OS", "OS_STATUS")
      if (all(c("PFS_YEARS","PFS_STATUS") %in% colnames(full_data))) {
        build_eln_grid(full_data %>% filter(!is.na(Use_ELN2024), Use_ELN2024, !is.na(ELN2024LI_proxy)), "ELN2024LI_proxy", "PFS", "Supp_ELN2024LI_PFS_by_cluster", "PFS_YEARS", "PFS_STATUS")
      }
    }
  }

  # ------------------------- Supplementary: MDS/AML ICC categories -------------------------
  if (requireNamespace("survminer", quietly = TRUE) && requireNamespace("ggpubr", quietly = TRUE)) {
    if ("ICC" %in% colnames(full_data)) {
      mdsaml <- full_data %>% filter(grepl("MDS/AML", ICC))
      if (nrow(mdsaml) > 0) {
        make_mdsaml_grid <- function(time_col, status_col, title_prefix, out_base) {
          plots <- list()
          for (lvl in unique(mdsaml$ICC)) {
            subdata <- mdsaml %>% filter(ICC == lvl)
            keep <- names(table(subdata$ClusterPlot)[table(subdata$ClusterPlot) >= 10])
            subdata <- subdata %>% filter(ClusterPlot %in% keep)
            if (nrow(subdata) < 50) next
            tmp <- data.frame(
              time = subdata[[time_col]],
              status = subdata[[status_col]],
              group = subdata$ClusterPlot
            )
            tmp <- tmp[is.finite(tmp$time) & !is.na(tmp$status) & !is.na(tmp$group), , drop = FALSE]
            if (nrow(tmp) == 0) next
            ap <- apply_simple_palette(tmp$group)
            tmp$group <- ap$groups
            fit <- survival::survfit(survival::Surv(time, status) ~ group, data = tmp)
            endpoint <- ifelse(time_col %in% c("OS","OS_TIME","OS_time","OS_YEARS","time"), "OS", "PFS")
            record_km_stats(fit, out_base, endpoint, "ClusterPlot", paste0("ICC=", lvl))
            strata_names <- names(fit$strata)
            if (is.null(strata_names) || length(strata_names) == 0) {
              strata_names <- paste0("group=", as.character(unique(tmp$group)))
              strata_names <- strata_names[!is.na(strata_names)]
              if (length(strata_names) == 0) strata_names <- "group=All"
            }
            n_strata <- length(strata_names)
            legend_labs <- sub("^[^=]+=", "", strata_names)
            if (length(legend_labs) != n_strata || n_strata <= 1) legend_labs <- NULL
            plot_pal <- map_palette_to_strata(cluster_palette9, strata_names)
            if (length(plot_pal) == 0) plot_pal <- setNames(unname(cluster_palette9[1]), strata_names[1])
            plot_pal[is.na(plot_pal)] <- unname(cluster_palette9[1])
            g <- survminer::ggsurvplot(
              fit, data = tmp, palette = ap$pal,
              pval = TRUE, conf.int = FALSE, risk.table = TRUE, risk.table.y.text = TRUE,
              xlim = c(0, 5), xlab = "Time in years", break.time.by = 1,
              ggtheme = theme_marcs(), title = paste0(title_prefix, " - ", lvl, " (n=", nrow(subdata), ")"),
              ylab = km_y_label(endpoint),
              legend.title = "Class",
              legend.labs = legend_labs,
              risk.table.col = "strata",
              risk.table.y.text.col = TRUE,
              risk.table.fontsize = 2.7
            )
            table_pal <- if (!is.null(g$table$data$strata)) map_palette_to_strata(cluster_palette9, g$table$data$strata) else plot_pal
            g <- style_survminer_panel(
              g, plot_pal = plot_pal, table_pal = table_pal, legend_title = "Class",
              legend_ncol = max(1, ceiling(length(strata_names) / 2)),
              show_legend = FALSE, table_y_title = "Patients at risk", table_font = FIG_RISKTABLE_TEXT_SIZE
            )
            plots[[lvl]] <- g$plot + g$table + patchwork::plot_layout(ncol = 1, heights = c(3, 1.1))
          }
          if (length(plots) > 0) {
            grid <- patchwork::wrap_plots(plots, ncol = 2)
            save_plot_all(grid, file.path(opt$outdir, "figures_supplementary", out_base), 12, 12)
          }
        }
        make_mdsaml_grid("OS", "OS_STATUS", "OS", "Supp_MDSAML_OS_by_cluster")
        if (all(c("PFS_YEARS","PFS_STATUS") %in% colnames(full_data))) {
          make_mdsaml_grid("PFS_YEARS", "PFS_STATUS", "PFS", "Supp_MDSAML_PFS_by_cluster")
        }
      }
    }
  }

  # ------------------------- Supplementary extra figures (mutations/blasts, gene barplots, alluvial, MDS/AML IPSSM) -------------------------
  if (requireNamespace("ggpubr", quietly = TRUE) &&
      requireNamespace("ggplot2", quietly = TRUE) &&
      requireNamespace("reshape2", quietly = TRUE) &&
      requireNamespace("patchwork", quietly = TRUE)) {
    norm_ipssm_plot2 <- function(x) {
      x2 <- tolower(as.character(x))
      x2 <- stringr::str_replace_all(x2, "_", " ")
      x2 <- stringr::str_replace_all(x2, "-", " ")
      x2 <- stringr::str_replace_all(x2, "\\s+", " ")
      x2 <- stringr::str_trim(x2)
      dplyr::case_when(
        stringr::str_detect(x2, "very low") ~ "IPSSM_Very-Low",
        stringr::str_detect(x2, "moderate low") ~ "IPSSM_Moderate-Low",
        stringr::str_detect(x2, "moderate high") ~ "IPSSM_Moderate-High",
        stringr::str_detect(x2, "very high") ~ "IPSSM_Very-High",
        stringr::str_detect(x2, "high") ~ "IPSSM_High",
        stringr::str_detect(x2, "low") ~ "IPSSM_Low",
        TRUE ~ as.character(x)
      )
    }
    # S4: BM blasts + total mutations per cluster (boxplots)
    blast_col <- if ("BM_BLASTS_PCT" %in% colnames(full_data)) "BM_BLASTS_PCT" else "BM_BLASTS"
    if (all(c("ClusterPlot", blast_col) %in% colnames(full_data))) {
      gene_list <- c("ASXL1","BCOR","CBL","CUX1","DNMT3A","ETV6","EZH2","GATA2","GNAS","IDH1","JAK2","KIT","KRAS","MPL","NF1","NPM1",
                     "PHF6","PTPN11","RAD21","RUNX1","SF3B1","SRSF2","STAG2","TET2","TP53","U2AF1","WT1","ZRSR2","IDH2","NRAS","CEBPA","FLT3")
      cyto_cols <- grep("^(\\+|\\-|inv\\(|t\\(|complex)", colnames(full_data), value = TRUE)
      mut_cols <- intersect(colnames(full_data), unique(c(gene_list, cyto_cols)))
      mut_cols <- setdiff(mut_cols, c("BM_BLASTS","BM_BLASTS_PCT","AGE","SEX","WBC","HB","PLT"))
      if (length(mut_cols) > 0) {
        mut_mat <- as.data.frame(lapply(full_data[, mut_cols, drop = FALSE], function(x) as.numeric(as.character(x))))
        total_mut <- rowSums(mut_mat, na.rm = TRUE)
        df_mut <- full_data %>%
          mutate(total_mutations = total_mut) %>%
          filter(!is.na(.data[[blast_col]]))

        pal_cluster <- cluster_palette9[levels(df_mut$ClusterPlot)]
        pal_cluster[is.na(pal_cluster)] <- "grey70"

        blast <- ggplot(df_mut, aes(x = ClusterPlot, y = .data[[blast_col]], fill = ClusterPlot)) +
          geom_boxplot(outlier.shape = NA) +
          geom_hline(yintercept = 20, linetype = "dashed", color = "red3") +
          scale_fill_manual(values = pal_cluster, drop = FALSE) +
          scale_x_discrete(labels = function(x) wrap_cluster_label(x, width = 30)) +
          coord_flip() +
          labs(title = "BM blasts by MARCS class", x = "Class", y = "BM blasts (%)") +
          theme_marcs_minimal() +
          theme(legend.position = "none",
                axis.text.y = element_text(size = 8, lineheight = 0.9),
                plot.margin = margin(5, 5, 5, 5))

        tmb <- ggplot(df_mut, aes(x = ClusterPlot, y = total_mutations, fill = ClusterPlot)) +
          geom_boxplot(outlier.shape = NA) +
          scale_fill_manual(values = pal_cluster, drop = FALSE) +
          scale_x_discrete(labels = function(x) wrap_cluster_label(x, width = 30)) +
          coord_flip() +
          labs(title = "Number of mutations by MARCS class", x = "Class", y = "Number of mutations") +
          theme_marcs_minimal() +
          theme(legend.position = "none",
                axis.text.y = element_text(size = 8, lineheight = 0.9),
                plot.margin = margin(5, 5, 5, 5))

        comb <- ggpubr::ggarrange(
          blast, tmb,
          labels = c("a","b"), ncol = 2, nrow = 1,
          font.label = list(size = FIG_PANEL_LABEL_SIZE, face = "bold")
        )
        save_plot_all(comb, file.path(opt$outdir, "figures_supplementary", "SuppS4_Blasts_Mutations"), 16, 7.5)
      }
    }

    # S6: Gene barplots by IPSSM/ELN subsets
    if (all(c("ClusterPlot","ELN2022_IPSSM") %in% colnames(full_data))) {
      gene_list <- c("ASXL1","BCOR","CBL","CUX1","DNMT3A","ETV6","EZH2","GATA2","GNAS","IDH1","JAK2","KIT","KRAS","MPL","NF1","NPM1",
                     "PHF6","PTPN11","RAD21","RUNX1","SF3B1","SRSF2","STAG2","TET2","TP53","U2AF1","WT1","ZRSR2","IDH2","NRAS","CEBPA","FLT3")
      cyto_cols <- grep("^(\\+|\\-|inv\\(|t\\(|complex)", colnames(full_data), value = TRUE)
      mut_cols <- intersect(colnames(full_data), unique(c(gene_list, cyto_cols)))
      mut_cols <- setdiff(mut_cols, c("BM_BLASTS","BM_BLASTS_PCT","AGE","SEX","WBC","HB","PLT"))

      make_gene_barplot <- function(df, title, min_n = 50) {
        if (nrow(df) < min_n || length(mut_cols) < 3) return(NULL)
        agg <- df %>%
          group_by(ClusterPlot) %>%
          summarise(across(all_of(mut_cols), ~ sum(as.numeric(.x), na.rm = TRUE)), .groups = "drop")
        long <- reshape2::melt(agg, id.vars = "ClusterPlot", variable.name = "Gene", value.name = "Value")
        pal_cluster <- cluster_palette9[levels(df$ClusterPlot)]
        pal_cluster[is.na(pal_cluster)] <- "grey70"
        ggplot(long, aes(x = Gene, y = Value, fill = ClusterPlot)) +
          geom_bar(stat = "identity") +
          scale_fill_manual(values = pal_cluster, drop = FALSE) +
          labs(title = title, x = "Genes", y = "Sum of mutations") +
          theme_marcs_minimal(base_size = FIG_BASE_SIZE) +
          theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
                plot.title = element_text(size = FIG_TITLE_SIZE, face = "bold"),
                legend.text = element_text(size = FIG_LEGEND_TEXT_SIZE),
                legend.title = element_text(size = FIG_LEGEND_TITLE_SIZE))
      }

      p_list <- list()
      p_list[["ELN2022_favorable"]] <- make_gene_barplot(full_data %>% filter(!is.na(Use_ELN2022), Use_ELN2022, ELN2022_IPSSM == "ELN2022_favorable"), "Genetics for ELN2022_favorable")
      p_list[["ELN2022_intermediate"]] <- make_gene_barplot(full_data %>% filter(!is.na(Use_ELN2022), Use_ELN2022, ELN2022_IPSSM == "ELN2022_intermediate"), "Genetics for ELN2022_intermediate")
      p_list[["ELN2022_adverse"]] <- make_gene_barplot(full_data %>% filter(!is.na(Use_ELN2022), Use_ELN2022, ELN2022_IPSSM == "ELN2022_adverse"), "Genetics for ELN2022_adverse")
      p_list[["IPSSM_VL_L"]] <- make_gene_barplot(full_data %>% filter(ELN2022_IPSSM %in% c("IPSSM_Very-Low","IPSSM_Low")), "Genetics for IPSSM Low/Very-Low")
      p_list[["IPSSM_ML_MH"]] <- make_gene_barplot(full_data %>% filter(ELN2022_IPSSM %in% c("IPSSM_Moderate-Low","IPSSM_Moderate-High")), "Genetics for IPSSM Moderate-Low/High")
      p_list[["IPSSM_VH_H"]] <- make_gene_barplot(full_data %>% filter(ELN2022_IPSSM %in% c("IPSSM_Very-High","IPSSM_High")), "Genetics for IPSSM High/Very-High")

      p_list <- p_list[!vapply(p_list, is.null, logical(1))]
      if (length(p_list) > 0) {
        grid <- ggpubr::ggarrange(plotlist = p_list, ncol = 1, nrow = length(p_list), labels = letters[1:length(p_list)])
        save_plot_all(grid, file.path(opt$outdir, "figures_supplementary", "SuppS6_GeneBarplots_IPSSM_ELN"), 10, 3 * length(p_list))
      }

      if (all(c("ELN2024_plot", "is_AML_flag") %in% colnames(full_data))) {
        eln2024_df <- full_data %>% filter(!is.na(is_AML_flag), is_AML_flag, !is.na(ELN2024_plot))
        if ("Use_ELN2024" %in% colnames(eln2024_df)) {
          eln2024_df <- eln2024_df %>% filter(!is.na(Use_ELN2024), Use_ELN2024)
        }
        if ("TreatmentGroup" %in% colnames(eln2024_df)) {
          eln2024_df <- eln2024_df %>% filter(TreatmentGroup == "Non-Intensive")
        } else if ("Treatment" %in% colnames(eln2024_df)) {
          eln2024_df <- eln2024_df %>% filter(Treatment == 1)
        }
        p_list_2024 <- list()
        lvl2024 <- c("ELN2024_favorable","ELN2024_intermediate","ELN2024_adverse")
        lvl2024 <- lvl2024[lvl2024 %in% unique(eln2024_df$ELN2024_plot)]
        for (lv in lvl2024) {
          p_list_2024[[lv]] <- make_gene_barplot(
            eln2024_df %>% filter(ELN2024_plot == lv),
            paste0("Genetics for ", lv),
            min_n = 1
          )
        }
        p_list_2024 <- p_list_2024[!vapply(p_list_2024, is.null, logical(1))]
        if (length(p_list_2024) > 0) {
          grid_2024 <- ggpubr::ggarrange(
            plotlist = p_list_2024,
            ncol = 1, nrow = length(p_list_2024),
            labels = letters[1:length(p_list_2024)]
          )
          save_plot_all(
            grid_2024,
            file.path(opt$outdir, "figures_supplementary", "SuppS6b_GeneBarplots_ELN2024"),
            10, 3 * length(p_list_2024)
          )
          save_plot_all(
            grid_2024,
            file.path(opt$outdir, "figures_supplementary", "SuppS6b_GeneBarplots_ELN2024_treatmentRestricted"),
            10, 3 * length(p_list_2024)
          )
        }
      }
    }

    # S9/S10: MDS/AML subset by IPSSM risk (OS + PFS)
    if ("ICC" %in% colnames(full_data)) {
      mdsaml <- full_data %>% filter(grepl("MDS/AML", ICC))
      if (nrow(mdsaml) > 0) {
        if (!"IPSSM_risk_plot" %in% colnames(mdsaml) && "IPSSM_risk" %in% colnames(mdsaml)) {
          mdsaml$IPSSM_risk_plot <- norm_ipssm_plot2(mdsaml$IPSSM_risk)
        }
        if ("IPSSM_risk_plot" %in% colnames(mdsaml)) {
          build_eln_grid(
            mdsaml, "IPSSM_risk_plot", "OS", "SuppS9_MDSAML_IPSSM_OS_by_cluster",
            "OS", "OS_STATUS", width_in = 12, height_in = 8.5
          )
          if (all(c("PFS_YEARS","PFS_STATUS") %in% colnames(mdsaml))) {
            build_eln_grid(
              mdsaml, "IPSSM_risk_plot", "PFS", "SuppS10_MDSAML_IPSSM_PFS_by_cluster",
              "PFS_YEARS", "PFS_STATUS", width_in = 12, height_in = 8.5
            )
          }
        }
      }
    }

    # S15: OS by blast quartiles and by disease type within each cluster
    blast_surv_col <- if ("BM_BLASTS_PCT" %in% colnames(full_data)) "BM_BLASTS_PCT" else "BM_BLASTS"
    if (all(c(blast_surv_col,"OS","OS_STATUS","ClusterPlot","WHO_2016") %in% colnames(full_data))) {
      quart_plots <- list()
      type_plots <- list()
      quartile_pal <- c("Q1" = "#F8766D", "Q2" = "#7CAE00", "Q3" = "#00BFC4", "Q4" = "#C77CFF")
      disease_type_levels <- c("AML", "MDS")
      disease_type_pal <- c("AML" = "#E68613", "MDS" = "#2E8B57")
      for (cl in levels(full_data$ClusterPlot)) {
        sub <- full_data %>% filter(ClusterPlot == cl, !is.na(.data[[blast_surv_col]]))
        if (nrow(sub) >= 30) {
          sub <- sub %>%
            mutate(blast_quartile = dplyr::ntile(.data[[blast_surv_col]], 4)) %>%
            mutate(blast_quartile = factor(paste0("Q", blast_quartile), levels = c("Q1","Q2","Q3","Q4")))
          fit_q <- survival::survfit(survival::Surv(OS, OS_STATUS) ~ blast_quartile, data = sub)
          record_km_stats(fit_q, "SuppS16_OS_by_blast_quartiles", "OS", "blast_quartile", cl)
          gq <- survminer::ggsurvplot(
            fit_q, data = sub, pval = TRUE, conf.int = FALSE, risk.table = TRUE,
            xlim = c(0, 10), break.time.by = 1, ggtheme = theme_marcs(),
            title = paste0("OS in ", cl, " by BM blast quartile"),
            palette = quartile_pal,
            legend.labs = levels(sub$blast_quartile),
            risk.table.col = "strata",
            risk.table.y.text = TRUE,
            risk.table.y.text.col = TRUE,
            risk.table.fontsize = 2.8
          )
          if (!is.null(gq$table$data$llabels)) {
            gq$table$data$llabels <- sub("^[^=]+=", "", as.character(gq$table$data$llabels))
          }
          if (!is.null(gq$table$data$strata)) {
            gq$table$data$strata <- sub("^[^=]+=", "", as.character(gq$table$data$strata))
          }
          q_axis_y <- element_text(size = 7, lineheight = 0.9)
          existing_q_axis <- try(gq$table$theme$axis.text.y, silent = TRUE)
          if (!inherits(existing_q_axis, "try-error") &&
              inherits(existing_q_axis, "element_markdown") &&
              requireNamespace("ggtext", quietly = TRUE)) {
            q_axis_y <- ggtext::element_markdown(size = 7, lineheight = 0.9)
          }
          gq$plot <- gq$plot +
            theme(legend.position = "none")
          gq$table <- gq$table +
            labs(y = "Patients at risk") +
            theme(
              legend.position = "none",
              axis.text.x = element_text(size = 7),
              axis.text.y = q_axis_y
            )
          quart_plots[[cl]] <- gq$plot + gq$table + patchwork::plot_layout(ncol = 1, heights = c(3, 1.1))
        }

        sub2 <- full_data %>% filter(ClusterPlot == cl, !is.na(trim_chr(WHO_2016)))
        if (nrow(sub2) >= 30) {
          sub2 <- sub2 %>%
            mutate(
              type = dplyr::case_when(
                stringr::str_detect(trim_chr(WHO_2016), "^AML") ~ "AML",
                TRUE ~ "MDS"
              ),
              type = factor(type, levels = disease_type_levels)
            )
          present_type_levels <- disease_type_levels[disease_type_levels %in% as.character(stats::na.omit(unique(sub2$type)))]
          fit_t <- survival::survfit(survival::Surv(OS, OS_STATUS) ~ type, data = sub2)
          record_km_stats(fit_t, "SuppS15_OS_by_disease_type", "OS", "type", cl)
          gt <- survminer::ggsurvplot(
            fit_t, data = sub2, pval = TRUE, conf.int = FALSE, risk.table = TRUE,
            xlim = c(0, 10), break.time.by = 1, ggtheme = theme_marcs(),
            title = stringr::str_wrap(paste0("OS in ", cl, " per disease type"), width = 45),
            palette = disease_type_pal[present_type_levels],
            legend.labs = present_type_levels,
            legend.title = "Disease type",
            risk.table.col = "strata",
            risk.table.y.text = TRUE,
            risk.table.y.text.col = TRUE
          )
          gt <- style_survminer_panel(
            gt,
            plot_pal = disease_type_pal[present_type_levels],
            table_pal = disease_type_pal,
            legend_title = "Disease type",
            legend_ncol = 1,
            show_legend = TRUE,
            table_y_title = "Patients at risk",
            table_font = FIG_RISKTABLE_TEXT_SIZE
          )
          type_plots[[cl]] <- gt$plot + gt$table + patchwork::plot_layout(ncol = 1, heights = c(3,1))
        }
      }
      if (length(type_plots) > 0) {
        grid_t <- patchwork::wrap_plots(type_plots, ncol = 3) + patchwork::plot_annotation(tag_levels = "a")
        save_plot_all(grid_t, file.path(opt$outdir, "figures_supplementary", "SuppS15_OS_by_disease_type"), 16, 20)
      }
      if (length(quart_plots) > 0) {
        grid_q <- patchwork::wrap_plots(quart_plots, ncol = 3) + patchwork::plot_annotation(tag_levels = "a")
        save_plot_all(grid_q, file.path(opt$outdir, "figures_supplementary", "SuppS16_OS_by_blast_quartiles"), 16, 20)
      }
    }

    # Alluvial: treatment-aware ELN/IPSSM -> WHO2016 -> WHO2022 -> ICC
    if (requireNamespace("ggalluvial", quietly = TRUE) &&
        all(c("RiskStrat_plot","WHO_2016","WHO_2022","ICC") %in% colnames(full_data))) {
      allu <- ggplot(
        full_data %>% filter(!is.na(RiskStrat_plot), RiskStrat_plot != "IPSSM_NA"),
        aes(axis1 = RiskStrat_plot, axis2 = WHO_2016, axis3 = WHO_2022, axis4 = ICC)
      ) +
        ggalluvial::geom_alluvium(aes(fill = RiskStrat_plot), alpha = 0.8) +
        ggalluvial::geom_stratum(width = 0.5, color = "grey30") +
        ggalluvial::stat_stratum(aes(label = after_stat(stratum)), geom = "text", size = 3) +
        scale_x_discrete(limits = c("RiskStrat_plot","WHO_2016","WHO_2022","ICC"),
                         expand = c(0.1, 0.15, 0.1, 0.05)) +
        theme_void() +
        theme(legend.position = "none",
              axis.text.x = element_text(size = 12, vjust = 2),
              plot.margin = margin(-5, -5, -5, -5))
      save_plot_all(allu, file.path(opt$outdir, "figures_supplementary", "Supp_Alluvial_ELN_WHO_ICC"), 10, 12)
    }
  }

  # ------------------------- c-index comparisons (table) -------------------------
  cindex_from_lp <- function(time, status, lp) {
    cc <- survival::concordance(survival::Surv(time, status) ~ lp, reverse = TRUE)
    as.numeric(cc$concordance)
  }
  boot_cindex <- function(df, model_formula, nboot=500) {
    df <- df %>% filter(!is.na(OS), !is.na(OS_STATUS))
    mf <- model.frame(model_formula, data = df, na.action = na.pass)
    keep <- complete.cases(mf)
    df <- df[keep, , drop = FALSE]
    if (nrow(df) < 50) return(data.frame(cindex=NA_real_, lo=NA_real_, hi=NA_real_, n=nrow(df)))
    fit <- survival::coxph(model_formula, data=df, x=TRUE)
    lp <- predict(fit, type="lp")
    c0 <- cindex_from_lp(df$OS, df$OS_STATUS, lp)
    set.seed(opt$seed)
    bs <- replicate(nboot, {
      idx <- sample.int(nrow(df), replace=TRUE)
      d <- df[idx, , drop=FALSE]
      f <- try(survival::coxph(model_formula, data=d), silent=TRUE)
      if (inherits(f, "try-error")) return(NA_real_)
      lp_b <- predict(f, type="lp")
      cindex_from_lp(d$OS, d$OS_STATUS, lp_b)
    })
    bs <- bs[is.finite(bs)]
    if (length(bs) < 50) return(data.frame(cindex=c0, lo=NA_real_, hi=NA_real_, n=nrow(df)))
    data.frame(
      cindex = c0,
      lo = unname(quantile(bs, 0.025, na.rm=TRUE)),
      hi = unname(quantile(bs, 0.975, na.rm=TRUE)),
      n = nrow(df)
    )
  }

  message("Computing c-index comparisons (bootstrap n=", opt$nboot, ")")
  mds_like <- dat %>% filter(!is_AML_flag)
  aml <- dat %>% filter(is_AML_flag)
  aml_eln2022 <- aml %>% filter(!is.na(Use_ELN2022), Use_ELN2022)
  aml_eln2024 <- aml %>% filter(!is.na(Use_ELN2024), Use_ELN2024)
  aml_guideline <- aml %>% filter(!is.na(AML_guideline_proxy))

  mds_tbl <- data.frame()
  mds_tbl <- bind_rows(
    data.frame(model="Cluster", boot_cindex(mds_like, survival::Surv(OS, OS_STATUS) ~ ClusterPlot, opt$nboot))
  )
  if (sum(!is.na(mds_like$IPSSM_risk)) > 50) {
    mds_tbl <- bind_rows(mds_tbl,
      data.frame(model="IPSS-M", boot_cindex(mds_like, survival::Surv(OS, OS_STATUS) ~ IPSSM_risk, opt$nboot)),
      data.frame(model="Cluster + IPSS-M", boot_cindex(mds_like, survival::Surv(OS, OS_STATUS) ~ ClusterPlot + IPSSM_risk, opt$nboot))
    )
  }

  aml_tbl <- data.frame()
  aml_tbl <- bind_rows(
    data.frame(model="Cluster", boot_cindex(aml_guideline, survival::Surv(OS, OS_STATUS) ~ ClusterPlot, opt$nboot)),
    data.frame(model="ELN-guideline", boot_cindex(aml_guideline, survival::Surv(OS, OS_STATUS) ~ AML_guideline_proxy, opt$nboot)),
    data.frame(model="Cluster + ELN-guideline", boot_cindex(aml_guideline, survival::Surv(OS, OS_STATUS) ~ ClusterPlot + AML_guideline_proxy, opt$nboot))
  )

  aml_tbl_li <- data.frame()
  if (nrow(aml_eln2024) > 0) {
    aml_tbl_li <- bind_rows(
      data.frame(model="ELN2024LI", boot_cindex(aml_eln2024, survival::Surv(OS, OS_STATUS) ~ ELN2024LI_proxy, opt$nboot)),
      data.frame(model="Cluster + ELN2024LI", boot_cindex(aml_eln2024, survival::Surv(OS, OS_STATUS) ~ ClusterPlot + ELN2024LI_proxy, opt$nboot))
    )
  }
  aml_tbl22 <- data.frame()
  if (nrow(aml_eln2022) > 0) {
    aml_tbl22 <- bind_rows(
      data.frame(model="ELN2022", boot_cindex(aml_eln2022, survival::Surv(OS, OS_STATUS) ~ ELN2022_proxy, opt$nboot)),
      data.frame(model="Cluster + ELN2022", boot_cindex(aml_eln2022, survival::Surv(OS, OS_STATUS) ~ ClusterPlot + ELN2022_proxy, opt$nboot))
    )
  }

  cindex_summary <- bind_rows(
    mds_tbl %>% mutate(cohort = "MDS-like"),
    aml_tbl %>% mutate(cohort = "AML (treatment-aware guideline)"),
    aml_tbl22 %>% mutate(cohort = "AML (ELN2022 subset)"),
    aml_tbl_li %>% mutate(cohort = "AML (ELN2024LI)")
  ) %>% select(cohort, model, cindex, lo, hi, n)

  write_csv(cindex_summary, file.path(opt$outdir, "tables", "cindex_summary.csv"))

  # ------------------------- Added value vs risk scores -------------------------
  addval_rows <- list()
  if (nrow(mds_like) > 50 && "IPSSM_risk" %in% colnames(mds_like)) {
    d <- mds_like %>% filter(!is.na(OS), !is.na(OS_STATUS), !is.na(IPSSM_risk), !is.na(ClusterPlot))
    if (nrow(d) > 50) {
      fit0 <- try(survival::coxph(survival::Surv(OS, OS_STATUS) ~ IPSSM_risk, data = d), silent = TRUE)
      fit1 <- try(survival::coxph(survival::Surv(OS, OS_STATUS) ~ IPSSM_risk + ClusterPlot, data = d), silent = TRUE)
      if (!inherits(fit0, "try-error") && !inherits(fit1, "try-error")) {
        lrt <- try(anova(fit0, fit1, test = "LRT"), silent = TRUE)
        delta_aic <- AIC(fit0) - AIC(fit1)
        if (length(delta_aic) == 0) delta_aic <- NA_real_
        LRv <- NA_real_; Pv <- NA_real_
        if (!inherits(lrt, "try-error")) {
          ldf <- as.data.frame(lrt)
          if (nrow(ldf) >= 2) {
            if ("LR Chisq" %in% colnames(ldf)) LRv <- ldf[2, "LR Chisq"]
            if (is.na(LRv) && "Chisq" %in% colnames(ldf)) LRv <- ldf[2, "Chisq"]
            p_col <- grep("^Pr", colnames(ldf), value = TRUE)
            if (length(p_col) > 0) Pv <- as.numeric(ldf[2, p_col[1]])
          }
        }
        addval_rows[[length(addval_rows)+1]] <- data.frame(
          cohort = "MDS-like",
          base = "IPSS-M",
          extended = "IPSS-M + Cluster",
          LR = LRv,
          p = Pv,
          delta_AIC = delta_aic
        )
      }
    }
  }
  if (nrow(aml_guideline) > 50 && "AML_guideline_proxy" %in% colnames(aml_guideline)) {
    d <- aml_guideline %>% filter(!is.na(OS), !is.na(OS_STATUS), !is.na(AML_guideline_proxy), !is.na(ClusterPlot))
    if (nrow(d) > 50) {
      fit0 <- try(survival::coxph(survival::Surv(OS, OS_STATUS) ~ AML_guideline_proxy, data = d), silent = TRUE)
      fit1 <- try(survival::coxph(survival::Surv(OS, OS_STATUS) ~ AML_guideline_proxy + ClusterPlot, data = d), silent = TRUE)
      if (!inherits(fit0, "try-error") && !inherits(fit1, "try-error")) {
        lrt <- try(anova(fit0, fit1, test = "LRT"), silent = TRUE)
        delta_aic <- AIC(fit0) - AIC(fit1)
        if (length(delta_aic) == 0) delta_aic <- NA_real_
        LRv <- NA_real_; Pv <- NA_real_
        if (!inherits(lrt, "try-error")) {
          ldf <- as.data.frame(lrt)
          if (nrow(ldf) >= 2) {
            if ("LR Chisq" %in% colnames(ldf)) LRv <- ldf[2, "LR Chisq"]
            if (is.na(LRv) && "Chisq" %in% colnames(ldf)) LRv <- ldf[2, "Chisq"]
            p_col <- grep("^Pr", colnames(ldf), value = TRUE)
            if (length(p_col) > 0) Pv <- as.numeric(ldf[2, p_col[1]])
          }
        }
        addval_rows[[length(addval_rows)+1]] <- data.frame(
          cohort = "AML (treatment-aware guideline)",
          base = "ELN-guideline",
          extended = "ELN-guideline + Cluster",
          LR = LRv,
          p = Pv,
          delta_AIC = delta_aic
        )
      }
    }
  }
  if (nrow(aml_eln2022) > 50 && "ELN2022_proxy" %in% colnames(aml_eln2022)) {
    d <- aml_eln2022 %>% filter(!is.na(OS), !is.na(OS_STATUS), !is.na(ELN2022_proxy), !is.na(ClusterPlot))
    if (nrow(d) > 50) {
      fit0 <- try(survival::coxph(survival::Surv(OS, OS_STATUS) ~ ELN2022_proxy, data = d), silent = TRUE)
      fit1 <- try(survival::coxph(survival::Surv(OS, OS_STATUS) ~ ELN2022_proxy + ClusterPlot, data = d), silent = TRUE)
      if (!inherits(fit0, "try-error") && !inherits(fit1, "try-error")) {
        lrt <- try(anova(fit0, fit1, test = "LRT"), silent = TRUE)
        delta_aic <- AIC(fit0) - AIC(fit1)
        if (length(delta_aic) == 0) delta_aic <- NA_real_
        LRv <- NA_real_; Pv <- NA_real_
        if (!inherits(lrt, "try-error")) {
          ldf <- as.data.frame(lrt)
          if (nrow(ldf) >= 2) {
            if ("LR Chisq" %in% colnames(ldf)) LRv <- ldf[2, "LR Chisq"]
            if (is.na(LRv) && "Chisq" %in% colnames(ldf)) LRv <- ldf[2, "Chisq"]
            p_col <- grep("^Pr", colnames(ldf), value = TRUE)
            if (length(p_col) > 0) Pv <- as.numeric(ldf[2, p_col[1]])
          }
        }
        addval_rows[[length(addval_rows)+1]] <- data.frame(
          cohort = "AML",
          base = "ELN2022",
          extended = "ELN2022 + Cluster",
          LR = LRv,
          p = Pv,
          delta_AIC = delta_aic
        )
      }
    }
  }
  if (nrow(aml_eln2024) > 50 && "ELN2024LI_proxy" %in% colnames(aml_eln2024)) {
    d <- aml_eln2024 %>% filter(!is.na(OS), !is.na(OS_STATUS), !is.na(ELN2024LI_proxy), !is.na(ClusterPlot))
    if (nrow(d) > 50) {
      fit0 <- try(survival::coxph(survival::Surv(OS, OS_STATUS) ~ ELN2024LI_proxy, data = d), silent = TRUE)
      fit1 <- try(survival::coxph(survival::Surv(OS, OS_STATUS) ~ ELN2024LI_proxy + ClusterPlot, data = d), silent = TRUE)
      if (!inherits(fit0, "try-error") && !inherits(fit1, "try-error")) {
        lrt <- try(anova(fit0, fit1, test = "LRT"), silent = TRUE)
        delta_aic <- AIC(fit0) - AIC(fit1)
        if (length(delta_aic) == 0) delta_aic <- NA_real_
        LRv <- NA_real_; Pv <- NA_real_
        if (!inherits(lrt, "try-error")) {
          ldf <- as.data.frame(lrt)
          if (nrow(ldf) >= 2) {
            if ("LR Chisq" %in% colnames(ldf)) LRv <- ldf[2, "LR Chisq"]
            if (is.na(LRv) && "Chisq" %in% colnames(ldf)) LRv <- ldf[2, "Chisq"]
            p_col <- grep("^Pr", colnames(ldf), value = TRUE)
            if (length(p_col) > 0) Pv <- as.numeric(ldf[2, p_col[1]])
          }
        }
        addval_rows[[length(addval_rows)+1]] <- data.frame(
          cohort = "AML (ELN2024LI)",
          base = "ELN2024LI",
          extended = "ELN2024LI + Cluster",
          LR = LRv,
          p = Pv,
          delta_AIC = delta_aic
        )
      }
    }
  }
  if (length(addval_rows) > 0) {
    addval_tbl <- bind_rows(addval_rows)
    write_csv(addval_tbl, file.path(opt$outdir, "tables", "added_value_LRT_AIC.csv"))
  }

  cox_model_stats <- function(df, time_col, event_col, rhs, dataset, endpoint, cohort, model_label) {
    f <- as.formula(sprintf("survival::Surv(%s, %s) ~ %s", time_col, event_col, rhs))
    vars <- all.vars(f)
    vars <- vars[vars %in% colnames(df)]
    tmp <- df[complete.cases(df[, vars, drop = FALSE]), , drop = FALSE]
    tmp <- tmp[is.finite(tmp[[time_col]]) & tmp[[time_col]] >= 0 & tmp[[event_col]] %in% c(0, 1), , drop = FALSE]
    if (nrow(tmp) < 50 || sum(tmp[[event_col]] == 1, na.rm = TRUE) < 10) {
      return(data.frame(
        dataset = dataset, endpoint = endpoint, cohort = cohort, model = model_label,
        n = nrow(tmp), events = sum(tmp[[event_col]] == 1, na.rm = TRUE),
        logLik = NA_real_, df = NA_integer_, AIC = NA_real_, cindex = NA_real_,
        LR_chisq = NA_real_, LR_df = NA_integer_, LR_p = NA_real_
      ))
    }
    fit <- survival::coxph(f, data = tmp, ties = "efron")
    sm <- summary(fit)
    data.frame(
      dataset = dataset,
      endpoint = endpoint,
      cohort = cohort,
      model = model_label,
      n = nrow(tmp),
      events = sum(tmp[[event_col]] == 1, na.rm = TRUE),
      logLik = as.numeric(stats::logLik(fit)),
      df = attr(stats::logLik(fit), "df"),
      AIC = stats::AIC(fit),
      cindex = tryCatch(as.numeric(survival::concordance(fit)$concordance), error = function(e) NA_real_),
      LR_chisq = as.numeric(sm$logtest[1]),
      LR_df = as.numeric(sm$logtest[2]),
      LR_p = as.numeric(sm$logtest[3])
    )
  }

  cox_added_value_stats <- function(df, time_col, event_col, base_rhs, ext_rhs,
                                    dataset, endpoint, cohort, comparison,
                                    base_label, ext_label) {
    f_ext <- as.formula(sprintf("survival::Surv(%s, %s) ~ %s", time_col, event_col, ext_rhs))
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
        cindex_base = NA_real_, cindex_extended = NA_real_, delta_cindex = NA_real_
      ))
    }
    f0 <- as.formula(sprintf("survival::Surv(%s, %s) ~ %s", time_col, event_col, base_rhs))
    f1 <- as.formula(sprintf("survival::Surv(%s, %s) ~ %s", time_col, event_col, ext_rhs))
    fit0 <- survival::coxph(f0, data = tmp, ties = "efron")
    fit1 <- survival::coxph(f1, data = tmp, ties = "efron")
    ll0 <- as.numeric(stats::logLik(fit0))
    ll1 <- as.numeric(stats::logLik(fit1))
    df0 <- attr(stats::logLik(fit0), "df")
    df1 <- attr(stats::logLik(fit1), "df")
    lr <- 2 * (ll1 - ll0)
    df_diff <- df1 - df0
    c0 <- tryCatch(as.numeric(survival::concordance(fit0)$concordance), error = function(e) NA_real_)
    c1 <- tryCatch(as.numeric(survival::concordance(fit1)$concordance), error = function(e) NA_real_)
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
      LR_p = ifelse(df_diff > 0, stats::pchisq(lr, df = df_diff, lower.tail = FALSE), NA_real_),
      AIC_base = stats::AIC(fit0),
      AIC_extended = stats::AIC(fit1),
      delta_AIC = stats::AIC(fit0) - stats::AIC(fit1),
      cindex_base = c0,
      cindex_extended = c1,
      delta_cindex = c1 - c0
    )
  }

  if (all(c("RiskStrat_plot", "ClusterPlot", "OS", "OS_STATUS") %in% colnames(full_data))) {
    train_risk_df <- full_data %>%
      mutate(
        OS = as.numeric(OS),
        OS_STATUS = as.integer(OS_STATUS),
        RiskScoreCombined = trim_chr(RiskStrat_plot)
      ) %>%
      filter(!is.na(RiskScoreCombined), RiskScoreCombined != "IPSSM_NA", !is.na(ClusterPlot))

    if (nrow(train_risk_df) > 50) {
      risk_order <- c(
        "ELN2022_adverse", "ELN2022_intermediate", "ELN2022_favorable",
        "ELN2024_adverse", "ELN2024_intermediate", "ELN2024_favorable",
        "IPSSM_Very-High", "IPSSM_High", "IPSSM_Moderate-High",
        "IPSSM_Moderate-Low", "IPSSM_Low", "IPSSM_Very-Low"
      )
      risk_order <- c(risk_order[risk_order %in% unique(train_risk_df$RiskScoreCombined)],
                      setdiff(unique(train_risk_df$RiskScoreCombined), risk_order))
      train_risk_df$RiskScoreCombined <- factor(train_risk_df$RiskScoreCombined, levels = risk_order)
      train_risk_df$ClusterPlot <- factor(as.character(train_risk_df$ClusterPlot), levels = cluster_levels9)

      train_model_stats <- bind_rows(
        cox_model_stats(train_risk_df, "OS", "OS_STATUS", "RiskScoreCombined",
                        "training", "OS", "ELN2022/ELN2024/IPSS-M evaluable", "ELN2022/ELN2024/IPSS-M"),
        cox_model_stats(train_risk_df, "OS", "OS_STATUS", "ClusterPlot",
                        "training", "OS", "ELN2022/ELN2024/IPSS-M evaluable", "MARCS"),
        cox_model_stats(train_risk_df, "OS", "OS_STATUS", "RiskScoreCombined + ClusterPlot",
                        "training", "OS", "ELN2022/ELN2024/IPSS-M evaluable", "ELN2022/ELN2024/IPSS-M + MARCS")
      )
      train_added_value <- bind_rows(
        cox_added_value_stats(
          train_risk_df, "OS", "OS_STATUS", "RiskScoreCombined", "RiskScoreCombined + ClusterPlot",
          "training", "OS", "ELN2022/ELN2024/IPSS-M evaluable",
          "add_MARCS_over_ELN2022_ELN2024_IPSSM",
          "ELN2022/ELN2024/IPSS-M", "ELN2022/ELN2024/IPSS-M + MARCS"
        ),
        cox_added_value_stats(
          train_risk_df, "OS", "OS_STATUS", "ClusterPlot", "ClusterPlot + RiskScoreCombined",
          "training", "OS", "ELN2022/ELN2024/IPSS-M evaluable",
          "add_ELN2022_ELN2024_IPSSM_over_MARCS",
          "MARCS", "MARCS + ELN2022/ELN2024/IPSS-M"
        )
      )
      write_csv(train_model_stats, file.path(opt$outdir, "tables", "training_risk_marcs_model_stats_OS.csv"))
      write_csv(train_added_value, file.path(opt$outdir, "tables", "training_added_value_risk_marcs_OS.csv"))
    }
  }

  # ------------------------- time-dependent AUC (timeROC) -------------------------
  if (requireNamespace("timeROC", quietly = TRUE)) {
    message("Computing time-dependent AUC (timeROC)")
    dat_tr <- dat %>%
      mutate(OS = as.numeric(OS), OS_STATUS = as.integer(OS_STATUS)) %>%
      filter(is.finite(OS), OS >= 0, OS_STATUS %in% c(0L, 1L), !is.na(ClusterPlot))

    timeROC_model <- function(df, formula, label) {
      mf <- model.frame(formula, data = df, na.action = na.omit)
      if (nrow(mf) < 50) return(NULL)
      idx <- rownames(mf)
      df2 <- df
      if (!is.null(idx)) {
        if (all(idx %in% rownames(df2))) {
          df2 <- df2[idx, , drop = FALSE]
        } else {
          idx_num <- suppressWarnings(as.integer(idx))
          idx_num <- idx_num[is.finite(idx_num)]
          if (length(idx_num) > 0) df2 <- df2[idx_num, , drop = FALSE]
        }
      }
      if (nrow(df2) < 50) return(NULL)
      fit <- try(survival::coxph(formula, data = df2), silent = TRUE)
      if (inherits(fit, "try-error")) return(NULL)
      lp <- predict(fit, type = "lp")
      tr <- timeROC::timeROC(
        T = df2$OS,
        delta = df2$OS_STATUS,
        marker = lp,
        cause = 1,
        times = timeROC_points,
        iid = isTRUE(opt$timeROC_iid)
      )
      se <- NA_real_
      if (isTRUE(opt$timeROC_iid) && !is.null(tr$inference) && !is.null(tr$inference$vect_sd_1)) {
        se <- tr$inference$vect_sd_1
      }
      data.frame(model = label, time_years = timeROC_points, AUC = tr$AUC, SE = se, n = nrow(df2))
    }

    auc_list <- list()
    aml_tr <- dat_tr %>% filter(!is.na(is_AML_flag), is_AML_flag)
    aml_tr22 <- aml_tr %>% filter(!is.na(Use_ELN2022), Use_ELN2022)
    aml_tr24 <- aml_tr %>% filter(!is.na(Use_ELN2024), Use_ELN2024)
    aml_tr_guideline <- aml_tr %>% filter(!is.na(AML_guideline_proxy))
    auc_list[["Cluster"]] <- timeROC_model(dat_tr, survival::Surv(OS, OS_STATUS) ~ ClusterPlot, "Cluster")
    if ("AML_guideline_proxy" %in% colnames(aml_tr_guideline)) {
      auc_list[["ELN_guideline"]] <- timeROC_model(aml_tr_guideline, survival::Surv(OS, OS_STATUS) ~ AML_guideline_proxy, "ELN-guideline")
    }
    if ("ELN2022_proxy" %in% colnames(aml_tr22)) {
      auc_list[["ELN2022"]] <- timeROC_model(aml_tr22, survival::Surv(OS, OS_STATUS) ~ ELN2022_proxy, "ELN2022")
    }
    if ("ELN2024LI_proxy" %in% colnames(aml_tr24)) {
      auc_list[["ELN2024"]] <- timeROC_model(aml_tr24, survival::Surv(OS, OS_STATUS) ~ ELN2024LI_proxy, "ELN2024")
    }
    if ("IPSSM_risk" %in% colnames(dat_tr)) {
      auc_list[["IPSSM"]] <- timeROC_model(dat_tr, survival::Surv(OS, OS_STATUS) ~ IPSSM_risk, "IPSSM")
    }

    auc_df <- bind_rows(auc_list)
    if (nrow(auc_df) > 0) {
      write_csv(auc_df, file.path(opt$outdir, "tables", "timeROC_models.csv"))
      cluster_auc <- auc_df %>% filter(model == "Cluster")
      p_auc <- ggplot(cluster_auc, aes(x = time_years, y = AUC)) +
        geom_line() + geom_point(size=2) +
        labs(x="Years", y="Time-dependent AUC", title="Overall survival: Cluster model") +
        theme_marcs_minimal()
      save_plot_all(p_auc, file.path(opt$outdir, "figures_main", "Fig5_timeAUC"), 6.5, 4.0)
    }
  } else {
    warning("Package 'timeROC' not installed; skipping time-dependent AUC.")
  }

  # ------------------------- Paper-style summary tables -------------------------
  if (isTRUE(opt$paper_tables) && all(c("OS","OS_STATUS","ClusterPlot") %in% colnames(full_data))) {
    d <- full_data %>% filter(!is.na(OS), !is.na(OS_STATUS), !is.na(ClusterPlot))
    if (nrow(d) > 50) {
      fit <- try(survival::coxph(survival::Surv(OS, OS_STATUS) ~ ClusterPlot, data = d), silent = TRUE)
      if (!inherits(fit, "try-error")) {
        s <- summary(fit)
        hr_tbl <- data.frame(
          term = rownames(s$coef),
          HR = exp(s$coef[, "coef"]),
          CI_low = exp(s$coef[, "coef"] - 1.96 * s$coef[, "se(coef)"]),
          CI_high = exp(s$coef[, "coef"] + 1.96 * s$coef[, "se(coef)"]),
          p = s$coef[, "Pr(>|z|)"],
          stringsAsFactors = FALSE
        )
        write_csv(hr_tbl, file.path(opt$outdir, "tables", "HR_cluster_OS.csv"))
      }

      sf <- survival::survfit(survival::Surv(OS, OS_STATUS) ~ ClusterPlot, data = d)
      record_km_stats(sf, "paper_tables_cluster_OS", "OS", "ClusterPlot", "All classes")
      med <- NULL
      tbl <- tryCatch(summary(sf)$table, error = function(e) sf$table)
      if (!is.null(tbl) && length(tbl) > 0) {
        if (is.matrix(tbl) || is.data.frame(tbl)) {
          if ("median" %in% colnames(tbl)) {
            med <- data.frame(strata = rownames(tbl), median = tbl[, "median"], stringsAsFactors = FALSE)
          }
        } else if (is.numeric(tbl) && "median" %in% names(tbl)) {
          med <- data.frame(strata = names(sf$strata), median = tbl["median"], stringsAsFactors = FALSE)
        }
      }
      if (!is.null(med)) {
        write_csv(med, file.path(opt$outdir, "tables", "median_OS_by_cluster.csv"))
      } else {
        warning("Median OS not available (no events or survfit table missing). Skipping median_OS_by_cluster.csv")
      }

      if (requireNamespace("survminer", quietly = TRUE)) {
        pw <- survminer::pairwise_survdiff(survival::Surv(OS, OS_STATUS) ~ ClusterPlot, data = d)
        if (!is.null(pw$p.value)) {
          write_csv(as.data.frame(pw$p.value), file.path(opt$outdir, "tables", "pairwise_logrank_cluster_OS.csv"))
        }
      }
    }
  }

  if (length(km_stats_rows) > 0) {
    km_stats_tbl <- dplyr::bind_rows(km_stats_rows) %>%
      distinct() %>%
      arrange(figure, endpoint, subset, group)
    write_csv(km_stats_tbl, file.path(opt$outdir, "tables", "KM_median_survival_by_group.csv"))
  }

  # ------------------------- Output manifest -------------------------
  if (isTRUE(opt$repro)) {
    files <- list.files(opt$outdir, recursive = TRUE, full.names = TRUE)
    files <- files[!dir.exists(files)]
    manifest <- data.frame(
      file = files,
      type = dplyr::case_when(
        grepl("figures_main", files) ~ "main_figure",
        grepl("figures_supplementary", files) ~ "supp_figure",
        grepl("tables", files) ~ "table",
        grepl("logs", files) ~ "log",
        TRUE ~ "other"
      ),
      ext = tools::file_ext(files),
      stringsAsFactors = FALSE
    )
    write_csv(manifest, file.path(opt$outdir, "logs", "output_manifest.csv"))
  }
} else {
  warning("Missing OS/OS_STATUS or no clusters; skipping main figures and survival tables.")
}
# ---------------------------
# Save updated dataset (no extra rows)
# ---------------------------
stopifnot(nrow(dat) == n_main)
write_csv(dat, file.path(opt$outdir, "diagCorrected_undivided_with_clusters_and_scores.csv"))

message("Done. Output written to: ", opt$outdir)
