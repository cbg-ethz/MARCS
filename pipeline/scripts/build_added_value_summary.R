#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(optparse)
  library(dplyr)
  library(readr)
  library(tidyr)
  library(ggplot2)
})

option_list <- list(
  make_option(c("--training_added"), type = "character", default = "data/curated/training_added_value_risk_marcs_OS.csv"),
  make_option(c("--validation_added"), type = "character", default = "data/validation_assignments/validation_added_value_risk_marcs_OS.csv"),
  make_option(c("--training_models"), type = "character", default = "data/curated/training_risk_marcs_model_stats_OS.csv"),
  make_option(c("--validation_models"), type = "character", default = "data/validation_assignments/validation_risk_marcs_model_stats_OS.csv"),
  make_option(c("--out_table_dir"), type = "character", default = "data/curated"),
  make_option(c("--out_figure_dir"), type = "character", default = "figures/supplementary")
)
opt <- parse_args(OptionParser(option_list = option_list))

dir.create(opt$out_table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(opt$out_figure_dir, recursive = TRUE, showWarnings = FALSE)

read_optional <- function(path) {
  if (!file.exists(path)) return(data.frame())
  suppressMessages(read_csv(path, show_col_types = FALSE))
}

added <- bind_rows(
  read_optional(opt$training_added),
  read_optional(opt$validation_added)
)
models <- bind_rows(
  read_optional(opt$training_models),
  read_optional(opt$validation_models)
)

if (nrow(added) == 0) {
  stop("No added-value tables found.")
}

write_csv(added, file.path(opt$out_table_dir, "added_value_training_validation_risk_marcs_OS.csv"))
if (nrow(models) > 0) {
  write_csv(models, file.path(opt$out_table_dir, "model_stats_training_validation_risk_marcs_OS.csv"))
}

plot_df <- added %>%
  filter(grepl("^add_MARCS", comparison)) %>%
  mutate(
    dataset = factor(dataset, levels = c("training", "validation"), labels = c("Training", "Validation")),
    risk_context = dplyr::case_when(
      dataset == "Training" ~ "ELN2022/ELN2024/IPSS-M",
      dataset == "Validation" ~ "ELN2022/IPSS-M",
      TRUE ~ as.character(dataset)
    ),
    p_label = ifelse(is.na(LR_p), "p = NA",
                     ifelse(LR_p < 1e-4, "p < 0.0001", paste0("p = ", signif(LR_p, 2))))
  ) %>%
  select(dataset, risk_context, p_label, delta_logLik, delta_AIC, delta_cindex) %>%
  pivot_longer(
    cols = c(delta_logLik, delta_AIC, delta_cindex),
    names_to = "metric",
    values_to = "value"
  ) %>%
  mutate(
    metric = recode(
      metric,
      delta_logLik = "Delta log-likelihood",
      delta_AIC = "Delta AIC improvement",
      delta_cindex = "Delta C-index"
    ),
    metric = factor(metric, levels = c("Delta log-likelihood", "Delta AIC improvement", "Delta C-index"))
  )

if (nrow(plot_df) > 0) {
  label_df <- plot_df %>%
    filter(metric == "Delta log-likelihood") %>%
    mutate(y = value)

  p <- ggplot(plot_df, aes(x = dataset, y = value, fill = dataset)) +
    geom_col(width = 0.58, color = "grey25", linewidth = 0.2) +
    geom_text(aes(label = ifelse(metric == "Delta C-index", sprintf("%.3f", value), sprintf("%.1f", value))),
              vjust = -0.35, size = 3.4) +
    geom_text(
      data = label_df,
      aes(y = y, label = p_label),
      vjust = 1.4,
      size = 3.2,
      color = "white",
      inherit.aes = TRUE
    ) +
    facet_wrap(~metric, scales = "free_y", nrow = 1) +
    scale_fill_manual(values = c("Training" = "#365C8D", "Validation" = "#2A9D8F")) +
    labs(
      x = NULL,
      y = NULL,
      title = "Added prognostic value of MARCS beyond established risk scores",
      subtitle = "Cox models compare risk score alone with risk score plus MARCS class for overall survival"
    ) +
    theme_minimal(base_size = 12) +
    theme(
      plot.title = element_text(face = "bold", size = 14),
      plot.subtitle = element_text(size = 10.5),
      strip.text = element_text(face = "bold", size = 11),
      axis.text.x = element_text(size = 10.5),
      axis.text.y = element_text(size = 9.5),
      legend.position = "none",
      panel.grid.major.x = element_blank(),
      panel.grid.minor = element_blank(),
      plot.margin = margin(8, 10, 8, 10)
    )

  ggsave(file.path(opt$out_figure_dir, "SuppS18_MARCS_added_value_training_validation.png"),
         p, width = 10, height = 4.5, dpi = 450, bg = "white")
  ggsave(file.path(opt$out_figure_dir, "SuppS18_MARCS_added_value_training_validation.pdf"),
         p, width = 10, height = 4.5, bg = "white")
}

