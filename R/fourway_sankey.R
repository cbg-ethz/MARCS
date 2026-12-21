# Derived from the project four-way Sankey implementation; geometry retained.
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
  grid::grid.text("ELN2024 less-intensive", x = grid::unit(0.50, "npc"), y = grid::unit(0.965, "npc"), gp = title_gp)
  grid::grid.text("IPSS-M", x = grid::unit(0.11, "npc"), y = grid::unit(0.125, "npc"), gp = title_gp)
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

