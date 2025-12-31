#' Fit KM model and build ggsurvplot object (internal)
#'
#' Internal helper used by \code{ggKMSCI_plot()}.
#' This function fits a Kaplan–Meier model using \code{survival::survfit()} and
#' builds a \code{survminer::ggsurvplot()} object with consistent palette/legend control,
#' optional risk table, optional survival-time reference lines (median/quantile),
#' and optional milestone vertical lines.
#'
#' The function expects the input data \code{df} to already contain:
#' \itemize{
#'   \item \code{.time}: survival time
#'   \item \code{.status}: event indicator (0/1)
#'   \item \code{target_var}: grouping factor
#' }
#' Typically, these are prepared by \code{km_check_data()}.
#'
#' @param df A data.frame containing at least \code{.time}, \code{.status}, and \code{target_var}.
#' @param lvls Character vector of group levels (used for legend order and palette mapping).
#' @param n_groups Integer number of groups.
#' @param legend_title Legend title passed to \code{survminer::ggsurvplot()}.
#' @param plot_xlab,plot_ylab Axis labels.
#' @param break_time_by Numeric; x-axis break interval forwarded to \code{ggsurvplot(break.time.by=)}.
#' @param show_risktable Logical; whether to show risk table.
#' @param show_legend Logical; whether to show legend.
#'
#' @param surv_time_line One of \code{"none"}, \code{"median"}, \code{"quantile"}.
#' @param surv_time_prob Numeric between 0 and 1 (inclusive); used when \code{surv_time_line="quantile"}.
#' @param surv_time_line_linetype Linetype for the reference segments.
#' @param surv_time_line_size Numeric; linewidth for the reference segments.
#' @param surv_time_label Logical; whether to label the reference time.
#' @param surv_time_label_size Numeric; label text size.
#' @param surv_time_label_nudge_y Numeric; y-axis nudge for label placement.
#' @param surv_time_point_size Numeric; point size at the reference intersection.
#'
#' @param milestone_times Optional numeric vector of milestone times (same unit as \code{.time}).
#' @param milestone_linetype Linetype for milestone lines.
#' @param milestone_size Numeric; linewidth for milestone lines.
#' @param milestone_label Logical; whether to label milestones.
#' @param milestone_label_y Numeric; y coordinate for milestone labels.
#' @param milestone_label_size Numeric; label text size.
#'
#' @param survfit_args List; extra arguments forwarded to \code{survival::survfit()} via \code{do.call()}.
#' @param ggsurvplot_args List; extra arguments forwarded to \code{survminer::ggsurvplot()} via \code{do.call()}.
#' @param ... Additional arguments forwarded to \code{survival::survfit()}.
#'
#' @return A list with components:
#' \describe{
#'   \item{p}{A \code{survminer::ggsurvplot} object (list-like) whose main plot is in \code{p$plot}.}
#'   \item{fit}{A \code{survival::survfit} object.}
#'   \item{pal}{A named character vector mapping \code{lvls} to colors.}
#' }
#'
#' @seealso \code{\link{ggKMSCI_plot}}, \code{\link{km_check_data}}
#' @keywords internal

km_plot_survival <- function(df, lvls, n_groups, legend_title,
                             plot_xlab, plot_ylab,
                             break_time_by,
                             show_risktable, show_legend,
                             surv_time_line, surv_time_prob,
                             surv_time_line_linetype, surv_time_line_size,
                             surv_time_label, surv_time_label_size,
                             surv_time_label_nudge_y, surv_time_point_size,
                             milestone_times, milestone_linetype, milestone_size,
                             milestone_label, milestone_label_y, milestone_label_size,
                             survfit_args, ggsurvplot_args,
                             ...) {

  nature_colors <- c(
    "#DC0000", "#4DBBD5", "#00A087", "#F39B7F", "#8491B4",
    "#91D1C2", "#DC0000", "#FFD700", "#7E6148"
  )
  pal <- stats::setNames(nature_colors[seq_along(lvls)], lvls)

  form <- if (n_groups >= 2) survival::Surv(.time, .status) ~ target_var else survival::Surv(.time, .status) ~ 1

  fit <- do.call(
    survival::survfit,
    c(list(formula = form, data = df), survfit_args, list(...))
  )

  p <- do.call(
    survminer::ggsurvplot,
    c(list(
      fit = fit,
      data = df,
      pval = FALSE,
      pval.method = FALSE,
      risk.table = isTRUE(show_risktable),
      conf.int = TRUE,
      xlab = plot_xlab,
      ylab = plot_ylab,
      palette = unname(pal[lvls]),
      legend.title = legend_title,
      legend.labs = lvls,
      ggtheme = ggplot2::theme_bw(base_size = 12),
      tables.theme = ggplot2::theme(axis.text.y = ggplot2::element_text(size = 15)),
      risk.table.fontsize = 6,
      break.time.by = break_time_by,
      risk.table.title = "Number of patients at risk"
    ), ggsurvplot_args)
  )

  p$plot <- p$plot +
    ggplot2::theme_classic() +
    ggplot2::theme(
      axis.text = ggplot2::element_text(size = 20),
      axis.title = ggplot2::element_text(size = 20),
      plot.margin = ggplot2::margin(6, 6, 6, 6)
    )

  if (!isTRUE(show_legend)) {
    p$plot <- p$plot + ggplot2::theme(legend.position = "none")
  } else {
    p$plot <- p$plot + ggplot2::theme(
      legend.position = "top",
      legend.title = ggplot2::element_text(size = 20),
      legend.text = ggplot2::element_text(size = 18),
      legend.box = "vertical",
      legend.box.spacing = grid::unit(8, "pt"),
      legend.margin = ggplot2::margin(4, 4, 4, 4),
      legend.key.width = grid::unit(14, "pt"),
      legend.key.height = grid::unit(10, "pt")
    )
  }

  # ---- survival time reference lines ----
  if (surv_time_line != "none") {
    prob_use <- if (surv_time_line == "median") 0.5 else surv_time_prob
    prob_use <- max(min(prob_use, 1), 0)

    line_df <- .km_get_time_at_survprob(fit, prob = prob_use)
    if (!is.null(line_df) && nrow(line_df) > 0) {
      if (n_groups == 1) line_df$strata <- lvls[1]

      p$plot <- p$plot +
        ggplot2::geom_segment(
          data = line_df,
          ggplot2::aes(x = 0, xend = time, y = prob, yend = prob, color = strata),
          inherit.aes = FALSE,
          linetype = surv_time_line_linetype,
          size = surv_time_line_size,
          show.legend = FALSE
        ) +
        ggplot2::geom_segment(
          data = line_df,
          ggplot2::aes(x = time, xend = time, y = 0, yend = prob, color = strata),
          inherit.aes = FALSE,
          linetype = surv_time_line_linetype,
          size = surv_time_line_size,
          show.legend = FALSE
        ) +
        ggplot2::geom_point(
          data = line_df,
          ggplot2::aes(x = time, y = prob),
          inherit.aes = FALSE,
          size = surv_time_point_size,
          show.legend = FALSE
        )

      if (isTRUE(surv_time_label)) {
        lab_prefix <- if (abs(prob_use - 0.5) < 1e-8) "Median" else paste0("S=", prob_use)
        line_df$label <- paste0(lab_prefix, ": ", sprintf("%.1f", line_df$time))
        line_df$y_lab <- pmin(line_df$prob + surv_time_label_nudge_y, 0.98)

        p$plot <- p$plot +
          ggplot2::geom_text(
            data = line_df,
            ggplot2::aes(x = time, y = y_lab, label = label),
            inherit.aes = FALSE,
            size = surv_time_label_size,
            show.legend = FALSE
          )
      }
    }
  }

  # ---- milestone vertical lines ----
  if (!is.null(milestone_times) && length(milestone_times) > 0) {
    ms_df <- data.frame(t = milestone_times)
    p$plot <- p$plot +
      ggplot2::geom_vline(
        data = ms_df,
        ggplot2::aes(xintercept = t),
        inherit.aes = FALSE,
        linetype = milestone_linetype,
        size = milestone_size
      )

    if (isTRUE(milestone_label)) {
      ms_df$lab <- paste0(ms_df$t)
      p$plot <- p$plot +
        ggplot2::geom_text(
          data = ms_df,
          ggplot2::aes(x = t, y = milestone_label_y, label = lab),
          inherit.aes = FALSE,
          size = milestone_label_size,
          vjust = 0
        )
    }
  }

  list(p = p, fit = fit, pal = pal)
}
