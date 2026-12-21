#!/usr/bin/env Rscript

script_args <- commandArgs(FALSE)
script_file <- sub("^--file=", "", script_args[grepl("^--file=", script_args)])
repo_root <- if (length(script_file) == 1) {
  normalizePath(file.path(dirname(script_file), ".."), mustWork = TRUE)
} else {
  normalizePath(getwd(), mustWork = TRUE)
}

data_dir <- file.path(repo_root, "data")
table_dir <- file.path(repo_root, "results", "tables")
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)

cluster_object <- readRDS(file.path(data_dir, "marcs_9k.rds"))
feature_inventory <- read.csv(
  file.path(table_dir, "feature_inventory.csv"),
  stringsAsFactors = FALSE,
  check.names = FALSE
)
raw_values <- read.csv(
  file.path(data_dir, "raw_values.csv"),
  stringsAsFactors = FALSE,
  check.names = FALSE
)
binarized <- read.csv(
  file.path(data_dir, "binarized_corrected_data.csv"),
  stringsAsFactors = FALSE,
  check.names = FALSE
)

ids <- rownames(cluster_object$data)
if (is.null(ids) || any(!nzchar(ids))) {
  stop("The MARCS cluster object must contain patient IDs as row names.")
}

raw_values <- raw_values[match(ids, raw_values$ID), , drop = FALSE]
binarized <- binarized[match(ids, binarized$ID), , drop = FALSE]

if (any(is.na(raw_values$ID)) || any(is.na(binarized$ID))) {
  stop("Not all MARCS patient IDs were found in the input data files.")
}

cluster_labels <- c(
  "1" = "rearrangement-defined AML",
  "2" = "low-blast myelodysplastic/CMML-like",
  "3" = "spliceosome–chromatin myelodysplasia-related",
  "4" = "U2AF1/ASXL1 dysplastic",
  "5" = "NPM1-mutant AML",
  "6" = "SF3B1-dominant low-blast MDS",
  "7" = "TP53-complex",
  "8" = "oligomutated MDS/AML",
  "9" = "RUNX1/BCOR high-blast"
)

class_order <- c(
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

class_map <- data.frame(
  ID = ids,
  cluster_num = as.integer(cluster_object$clustermembership),
  marcs_class = unname(cluster_labels[as.character(cluster_object$clustermembership)]),
  stringsAsFactors = FALSE
)
class_map$class_order <- match(class_map$marcs_class, class_order)
class_n <- table(factor(class_map$marcs_class, levels = class_order))

fmt_number <- function(x, digits = 1) {
  ifelse(is.na(x), NA_character_, formatC(x, format = "f", digits = digits))
}

fmt_pct <- function(x) {
  ifelse(is.na(x), NA_real_, round(100 * x, 1))
}

continuous_features <- data.frame(
  feature = c("AGE", "BM_BLASTS", "HB", "PLT", "WBC"),
  feature_label = c(
    "Age",
    "Bone marrow blasts",
    "Hemoglobin",
    "Platelets",
    "White blood cells"
  ),
  unit = c("years", "%", "g/dL", "x10^9/L", "x10^9/L"),
  stringsAsFactors = FALSE
)

continuous_rows <- do.call(
  rbind,
  lapply(seq_len(nrow(continuous_features)), function(i) {
    feature <- continuous_features$feature[i]
    label <- continuous_features$feature_label[i]
    unit <- continuous_features$unit[i]
    values <- suppressWarnings(as.numeric(raw_values[[feature]]))

    do.call(
      rbind,
      lapply(seq_along(class_order), function(j) {
        class_name <- class_order[j]
        idx <- class_map$marcs_class == class_name
        x <- values[idx]
        x <- x[!is.na(x)]

        if (length(x) == 0) {
          median_value <- q1 <- q3 <- NA_real_
        } else {
          median_value <- as.numeric(median(x))
          q1 <- as.numeric(quantile(x, 0.25, names = FALSE, type = 7))
          q3 <- as.numeric(quantile(x, 0.75, names = FALSE, type = 7))
        }

        data.frame(
          class_order = j,
          cluster_num = unique(class_map$cluster_num[idx]),
          marcs_class = class_name,
          class_n = as.integer(class_n[class_name]),
          section = "clinical_continuous",
          feature = feature,
          feature_label = label,
          unit = unit,
          n_available = length(x),
          median = round(median_value, 3),
          iqr_low = round(q1, 3),
          iqr_high = round(q3, 3),
          median_iqr = if (length(x) == 0) {
            NA_character_
          } else {
            paste0(
              fmt_number(median_value), " (",
              fmt_number(q1), "-",
              fmt_number(q3), "); n=", length(x)
            )
          },
          n_positive = NA_integer_,
          pct_within_class = NA_real_,
          feature_total_positive_n = NA_integer_,
          pct_of_feature_positive = NA_real_,
          used_in_clustering = feature %in% feature_inventory$feature,
          stringsAsFactors = FALSE
        )
      })
    )
  })
)

sex_values <- raw_values$SEX
male <- toupper(as.character(sex_values)) %in% c("M", "MALE", "1")
sex_rows <- do.call(
  rbind,
  lapply(seq_along(class_order), function(j) {
    class_name <- class_order[j]
    idx <- class_map$marcs_class == class_name
    n_available <- sum(!is.na(sex_values[idx]) & nzchar(as.character(sex_values[idx])))
    n_positive <- sum(male[idx], na.rm = TRUE)
    feature_total <- sum(male, na.rm = TRUE)

    data.frame(
      class_order = j,
      cluster_num = unique(class_map$cluster_num[idx]),
      marcs_class = class_name,
      class_n = as.integer(class_n[class_name]),
      section = "clinical_binary",
      feature = "SEX",
      feature_label = "Male sex",
      unit = NA_character_,
      n_available = n_available,
      median = NA_real_,
      iqr_low = NA_real_,
      iqr_high = NA_real_,
      median_iqr = NA_character_,
      n_positive = n_positive,
      pct_within_class = round(100 * n_positive / as.integer(class_n[class_name]), 1),
      feature_total_positive_n = feature_total,
      pct_of_feature_positive = round(100 * n_positive / feature_total, 1),
      used_in_clustering = "SEX" %in% feature_inventory$feature,
      stringsAsFactors = FALSE
    )
  })
)

gene_features <- feature_inventory$feature[feature_inventory$type == "gene"]
cytogenetic_features <- c(
  "+8", "complex", "-17", "-5", "-7",
  "inv(16)", "inv(3)", "t(15;17)", "t(6;9)", "t(8;21)",
  "t(9;11)", "t(9;22)", "t(v;11)"
)
cytogenetic_features <- cytogenetic_features[
  vapply(cytogenetic_features, function(feature) {
    values <- suppressWarnings(as.numeric(binarized[[feature]]))
    sum(!is.na(values) & values > 0) > 0
  }, logical(1))
]

feature_name_for_inventory <- c(
  "+8" = "X.8",
  "-17" = "X.17",
  "-5" = "X.5",
  "-7" = "X.7",
  "inv(16)" = "inv.16.",
  "inv(3)" = "inv.3.",
  "t(15;17)" = "t.15.17.",
  "t(6;9)" = "t.6.9.",
  "t(8;21)" = "t.8.21.",
  "t(9;11)" = "t.9.11.",
  "t(9;22)" = "t.9.22.",
  "t(v;11)" = "t.v.11."
)

summarise_binary_feature <- function(feature, section) {
  values <- suppressWarnings(as.numeric(binarized[[feature]]))
  positive <- !is.na(values) & values > 0
  feature_total <- sum(positive)
  inventory_name <- if (feature %in% names(feature_name_for_inventory)) {
    feature_name_for_inventory[[feature]]
  } else {
    feature
  }

  do.call(
    rbind,
    lapply(seq_along(class_order), function(j) {
      class_name <- class_order[j]
      idx <- class_map$marcs_class == class_name
      n_positive <- sum(positive[idx])

      data.frame(
        class_order = j,
        cluster_num = unique(class_map$cluster_num[idx]),
        marcs_class = class_name,
        class_n = as.integer(class_n[class_name]),
        section = section,
        feature = feature,
        feature_label = feature,
        unit = NA_character_,
        n_available = sum(!is.na(values[idx])),
        median = NA_real_,
        iqr_low = NA_real_,
        iqr_high = NA_real_,
        median_iqr = NA_character_,
        n_positive = n_positive,
        pct_within_class = round(100 * n_positive / as.integer(class_n[class_name]), 1),
        feature_total_positive_n = feature_total,
        pct_of_feature_positive = if (feature_total == 0) {
          NA_real_
        } else {
          round(100 * n_positive / feature_total, 1)
        },
        used_in_clustering = inventory_name %in% feature_inventory$feature,
        stringsAsFactors = FALSE
      )
    })
  )
}

gene_rows <- do.call(
  rbind,
  lapply(gene_features, summarise_binary_feature, section = "gene_mutation")
)

cytogenetic_rows <- do.call(
  rbind,
  lapply(cytogenetic_features, summarise_binary_feature, section = "cytogenetic_alteration")
)

summary_long <- rbind(continuous_rows, sex_rows, gene_rows, cytogenetic_rows)
summary_long <- summary_long[order(summary_long$class_order, summary_long$section, summary_long$feature), ]
rownames(summary_long) <- NULL

summary_long$n_positive_summary <- ifelse(
  is.na(summary_long$n_positive),
  NA_character_,
  paste0(
    summary_long$n_positive,
    "/",
    summary_long$feature_total_positive_n,
    " (",
    fmt_number(summary_long$pct_of_feature_positive),
    "% of feature-positive cases; ",
    fmt_number(summary_long$pct_within_class),
    "% of class)"
  )
)

long_path <- file.path(table_dir, "MARCS_class_summary_clinical_genes_long.csv")
write.csv(summary_long, long_path, row.names = FALSE, na = "")

feature_summary_text <- function(df, section_name, class_name) {
  rows <- df[df$section == section_name &
               df$marcs_class == class_name &
               !is.na(df$n_positive) &
               df$n_positive > 0, , drop = FALSE]
  if (nrow(rows) == 0) {
    return("")
  }
  rows <- rows[order(-rows$pct_of_feature_positive, -rows$n_positive, rows$feature), ]
  paste(
    paste0(
      rows$feature_label,
      ": ",
      rows$n_positive,
      "/",
      rows$feature_total_positive_n,
      " (",
      fmt_number(rows$pct_of_feature_positive),
      "% of feature-positive; ",
      fmt_number(rows$pct_within_class),
      "% of class)"
    ),
    collapse = "; "
  )
}

continuous_lookup <- summary_long[summary_long$section == "clinical_continuous", ]
wide_rows <- do.call(
  rbind,
  lapply(seq_along(class_order), function(j) {
    class_name <- class_order[j]
    class_cont <- continuous_lookup[continuous_lookup$marcs_class == class_name, ]
    continuous_values <- setNames(class_cont$median_iqr, class_cont$feature)
    sex_row <- summary_long[summary_long$section == "clinical_binary" &
                              summary_long$marcs_class == class_name, ]

    data.frame(
      class_order = j,
      cluster_num = unique(class_map$cluster_num[class_map$marcs_class == class_name]),
      marcs_class = class_name,
      class_n = as.integer(class_n[class_name]),
      age_years_median_iqr = unname(continuous_values["AGE"]),
      bm_blasts_pct_median_iqr = unname(continuous_values["BM_BLASTS"]),
      hemoglobin_g_dl_median_iqr = unname(continuous_values["HB"]),
      platelets_x10e9_l_median_iqr = unname(continuous_values["PLT"]),
      wbc_x10e9_l_median_iqr = unname(continuous_values["WBC"]),
      male_n_pct = paste0(
        sex_row$n_positive,
        "/",
        sex_row$n_available,
        " (",
        fmt_number(sex_row$pct_within_class),
        "%)"
      ),
      gene_mutations_n_share_of_gene_positive = feature_summary_text(
        summary_long, "gene_mutation", class_name
      ),
      cytogenetic_alterations_n_share_of_alteration_positive = feature_summary_text(
        summary_long, "cytogenetic_alteration", class_name
      ),
      stringsAsFactors = FALSE
    )
  })
)

wide_path <- file.path(table_dir, "MARCS_class_summary_clinical_genes_wide.csv")
write.csv(wide_rows, wide_path, row.names = FALSE, na = "")

message("Wrote: ", long_path)
message("Wrote: ", wide_path)
