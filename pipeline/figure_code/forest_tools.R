# forest_tools.R — table-style forest plots (Figures 5, 6, S4, S17). Sourced after 00_style.R.
# A forest "block" is a row of patchwork cells sharing the same y coordinates: text columns (left), the forest, text (right).
# rows: data.frame with y (numeric position, top = largest), and the columns referred to in `cols`.
# Patchwork aligns the panel areas of the cells in one row, so text rows and the forest rows line up exactly.
txt_col <- function(rows, var, header = NULL, hjust = 0, x = if (hjust == 0) 0 else if (hjust == 1) 1 else 0.5, ylim, md = FALSE,
                    fontface_var = NULL, tag = NULL, key = NULL, size = PT_TICK, header_x = x, header_parse = FALSE) {
  d <- rows[!is.na(rows[[var]]) & rows[[var]] != "", , drop = FALSE]
  g <- ggplot(d, aes(x = x, y = y))
  if (!is.null(key)) { kd <- rows[!is.na(rows[[key]]), , drop = FALSE]
    g <- g + geom_tile(data = kd, aes(x = 0.025, y = y, fill = .data[[key]]), width = 0.05, height = 0.75, colour = ifelse(kd[[key]] %in% PASTEL, CASE_COL, NA), linewidth = 0.25, inherit.aes = FALSE) +
      scale_fill_manual(values = PAL, guide = "none") }
  ff <- if (is.null(fontface_var)) "plain" else d[[fontface_var]]
  if (md) g <- g + ggtext::geom_richtext(aes(label = .data[[var]]), hjust = hjust, size = GT(size), family = FONT, fill = NA, label.colour = NA,
                                         label.padding = unit(0, "pt"), lineheight = 1.0, fontface = ff)
  else g <- g + geom_text(aes(label = .data[[var]]), hjust = hjust, size = GT(size), family = FONT, fontface = ff)
  if (!is.null(header)) g <- g + annotate("text", x = header_x, y = ylim[2] - 0.15, label = header, hjust = hjust, vjust = 1, size = GT(PT_TICK), family = FONT, fontface = "bold", lineheight = 0.95, parse = header_parse)
  g <- g + scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) + scale_y_continuous(limits = ylim, expand = c(0, 0)) +
    coord_cartesian(clip = "off") + theme_void(base_family = FONT) + theme(plot.margin = margin(0, 1, 0, 1))
  if (!is.null(tag)) g <- g + labs(tag = tag) + theme(plot.tag = element_text(size = PT_LETTER, face = "bold", family = FONT, hjust = 0, vjust = 1),
                                                      plot.tag.position = c(0, 1), plot.tag.location = "panel")
  g
}
# x positions outside the limits are drawn as arrows at the limit
clip_ci <- function(d, lim) { d$lo_c <- pmax(d$lo, lim[1]); d$hi_c <- pmin(d$hi, lim[2]); d$arr_lo <- d$lo < lim[1]; d$arr_hi <- d$hi > lim[2]; d }
