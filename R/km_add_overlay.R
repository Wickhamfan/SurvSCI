#' Add an overlay table to a KM plot (internal)
#'
#' Internal helper called by \code{ggKMSCI_plot()} to place an overlay table onto
#' a KM curve using \code{ggplot2::annotation_custom()}.
#'
#' The overlay table is created from \code{overlay$tbl} via
#' \code{gridExtra::tableGrob()}, with column header background filled according to
#' \code{pal[lvls]}. Optional centered rows (e.g., RMST p-value lines, HR text, log-rank text)
#' are appended below the table when present in \code{overlay}.
#'
#' The function returns the same \code{p} object, adding a new element \code{p\\$plot1}
#' which is \code{p\\$plot} plus the overlay grob.
#'
#' @param p A \code{survminer::ggsurvplot}-like object (list-like) containing at least
#'   \code{p\\$plot}. The returned object adds \code{p\\$plot1}.
#' @param df A data.frame containing \code{.time}. Used to derive x-axis placement range.
#' @param overlay A list returned by \code{km_make_overlay()}. Must contain \code{tbl}.
#'   May also contain \code{rmst_p_rows_centered}, \code{cox_sig_text}, and \code{logrank_text}.
#' @param pal Named character vector mapping group levels to colors.
#' @param lvls Character vector of group levels (controls column order and header coloring).
#' @param rowhead_title Character scalar; text placed in the table corner cell.
#' @param anno_pos One of \code{"topright"}, \code{"topleft"}, \code{"bottomright"},
#'   \code{"bottomleft"}, or \code{"custom"}.
#' @param anno_x Numeric length-2 vector in \code{c(0, 1)}; relative x-range when \code{anno_pos="custom"}.
#' @param anno_y Numeric length-2 vector in \code{c(0, 1)}; relative y-range when \code{anno_pos="custom"}.
#' @param anno_font_scale Numeric; font scaling factor for overlay text.
#' @param anno_first_col_width_mode \code{"auto"} or \code{"fixed"}.
#' @param anno_first_col_width_cm Numeric; first column width in centimeters when mode is \code{"fixed"}.
#' @param anno_col_gap_mm Numeric; column padding in millimeters.
#'
#' @return The modified \code{p} object with \code{p\\$plot1}.
#'
#' @keywords internal
km_add_overlay <- function(p, df, overlay,
                           pal, lvls,
                           rowhead_title,
                           anno_pos, anno_x, anno_y,
                           anno_font_scale,
                           anno_first_col_width_mode, anno_first_col_width_cm,
                           anno_col_gap_mm) {

  tbl <- overlay$tbl

  tg <- gridExtra::tableGrob(
    tbl, rows = rownames(tbl),
    theme = gridExtra::ttheme_minimal(
      core = list(
        fg_params = list(cex = 1.2 * anno_font_scale, hjust = 0.5, x = 0.5),
        padding = grid::unit(c(1.5, anno_col_gap_mm), "mm")
      ),
      colhead = list(
        fg_params = list(col = "white", fontface = 3, cex = 1.5 * anno_font_scale, hjust = 0.5, x = 0.5),
        padding = grid::unit(c(1, anno_col_gap_mm), "mm")
      ),
      rowhead = list(
        fg_params = list(fontface = "plain", cex = 0.9 * anno_font_scale, hjust = 0.5, x = 0.5),
        padding = grid::unit(c(1, anno_col_gap_mm), "mm")
      )
    )
  )

  if (length(tg$heights) >= 2) {
    body_h <- max(tg$heights[-1])
    tg$heights[-1] <- rep(body_h, length(tg$heights) - 1)
  } else {
    body_h <- grid::unit(1, "lines")
  }

  if (anno_first_col_width_mode == "fixed") {
    tg$widths[1] <- grid::unit(anno_first_col_width_cm, "cm")
  } else {
    rowhead_all_labels <- c(rownames(tbl), "HR (95% CI)", "Log-rank Test", rowhead_title)
    w <- max(grid::grobWidth(grid::textGrob(
      rowhead_all_labels,
      gp = grid::gpar(cex = 0.9 * anno_font_scale)
    )))
    tg$widths[1] <- w + grid::unit(20, "mm")
  }

  corner_idx <- which(grepl("corner", tg$layout$name))
  if (length(corner_idx) > 0) {
    tg$grobs[[corner_idx[1]]] <- grid::textGrob(
      rowhead_title,
      x = 0.5, y = 0.5, just = "center",
      gp = grid::gpar(fontface = "bold", cex = 1.1 * anno_font_scale)
    )
  }

  cols <- unname(pal[lvls])
  hdr_bg_idx <- which(tg$layout$name == "colhead-bg")
  if (length(hdr_bg_idx) > 0 && length(cols) > 0) {
    m <- min(length(hdr_bg_idx), length(cols))
    for (j in seq_len(m)) {
      tg$grobs[[hdr_bg_idx[j]]]$gp <- grid::gpar(fill = cols[j], col = cols[j])
    }
  }

  # ---- centered rows helper (RMST p / HR / logrank) ----
  add_centered <- function(tg, label, value) {
    tg <- gtable::gtable_add_rows(tg, heights = body_h)
    label_grob <- grid::textGrob(
      label, x = 0.5, just = "center",
      gp = grid::gpar(fontface = "plain", cex = 0.9 * anno_font_scale)
    )
    value_grob <- grid::textGrob(
      value, x = 0.5, just = "center",
      gp = grid::gpar(cex = 1.2 * anno_font_scale)
    )
    tg <- gtable::gtable_add_grob(tg, grobs = label_grob, t = nrow(tg), l = 1, r = 1)
    tg <- gtable::gtable_add_grob(tg, grobs = value_grob, t = nrow(tg), l = 2, r = ncol(tg))
    tg
  }

  if (length(overlay$rmst_p_rows_centered) > 0) {
    for (k in seq_along(overlay$rmst_p_rows_centered)) {
      tg <- add_centered(tg,
                         overlay$rmst_p_rows_centered[[k]]$label,
                         overlay$rmst_p_rows_centered[[k]]$text)
    }
  }
  if (!is.null(overlay$cox_sig_text)) {
    tg <- add_centered(tg, "HR (95% CI)", overlay$cox_sig_text)
  }
  if (!is.null(overlay$logrank_text)) {
    tg <- add_centered(tg, "Log-rank Test", overlay$logrank_text)
  }

  if (length(tg$heights) >= 2) {
    body_h2 <- max(tg$heights[-1])
    tg$heights[-1] <- rep(body_h2, length(tg$heights) - 1)
  }

  x_min <- 0
  x_max <- max(df$.time, na.rm = TRUE)
  y_min <- 0
  y_max <- 1

  pos_map <- list(
    topright    = list(x = c(0.55, 0.98), y = c(0.62, 0.98)),
    topleft     = list(x = c(0.02, 0.45), y = c(0.62, 0.98)),
    bottomright = list(x = c(0.55, 0.98), y = c(0.05, 0.35)),
    bottomleft  = list(x = c(0.02, 0.45), y = c(0.05, 0.35)),
    custom      = list(x = anno_x,         y = anno_y)
  )
  px <- pos_map[[anno_pos]]$x
  py <- pos_map[[anno_pos]]$y

  xmin <- x_min + (x_max - x_min) * px[1]
  xmax <- x_min + (x_max - x_min) * px[2]
  ymin <- y_min + (y_max - y_min) * py[1]
  ymax <- y_min + (y_max - y_min) * py[2]

  p$plot <- p$plot + ggplot2::annotation_custom(tg, xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax)
  p
}
