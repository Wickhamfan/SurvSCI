#' Kaplan–Meier survival plot with SCI-style overlay
#'
#' A high-level wrapper to draw Kaplan–Meier curves (via \pkg{survival} + \pkg{survminer})
#' and optionally add an SCI-style overlay panel containing follow-up summary, RMST,
#' Cox model HR, and log-rank test results.
#'
#' The function also supports converting a continuous variable into a two-level grouping
#' factor by specifying a \code{cutpoint}. This is useful when \code{var} is numeric and
#' you want a KM comparison between low/high groups.
#'
#' @param data A data.frame containing time-to-event and grouping variables.
#' @param var Grouping variable name (character scalar). Can be categorical (factor/character)
#'   or continuous (numeric). If numeric, consider using \code{cutpoint}.
#' @param show_RMST Logical; whether to compute and show RMST-related results in overlay.
#' @param save_RMST_doc Logical; whether to save RMST result tables/documents if supported
#'   by your internal implementation (\code{km_make_overlay}).
#' @param time_col Name of time-to-event column in \code{data}.
#' @param event_col Name of event indicator column in \code{data} (0/1 or FALSE/TRUE).
#' @param plot_xlab X-axis label.
#' @param plot_ylab Y-axis label.
#' @param save_path Optional path used by internal saving logic (e.g., RMST documents).
#' @param break_time_by Breaks on X-axis (e.g., months). Passed to your plotting helper.
#'
#' @param mode Plot mode controlling default components:
#' \itemize{
#'   \item \code{"auto"}: \code{"full"} if \code{n_groups > 1}, otherwise \code{"minimal"}
#'   \item \code{"full"}: show legend + overlay + risk table
#'   \item \code{"minimal"}: hide legend + hide overlay + show risk table
#'   \item \code{"custom"}: same defaults as full, then overridden by \code{show_*} args
#' }
#' @param show_legend Override whether to show legend (NULL uses mode default).
#' @param show_overlay Override whether to show overlay (NULL uses mode default).
#' @param show_risktable Override whether to show risk table (NULL uses mode default).
#' @param overlay_items Character vector controlling overlay content; supports
#'   \code{"followup"}, \code{"rmst"}, \code{"hr"}, \code{"logrank"} depending on your helpers.
#' @param rowhead_title Header title for the overlay first column. Defaults to legend title.
#'
#' @param anno_pos Overlay position: \code{"topright"}, \code{"topleft"}, \code{"bottomright"},
#'   \code{"bottomleft"}, or \code{"custom"} (uses \code{anno_x}, \code{anno_y}).
#' @param anno_x Numeric length-2 range controlling x placement in NPC-like coordinates
#'   (interpretation depends on \code{km_add_overlay}).
#' @param anno_y Numeric length-2 range controlling y placement in NPC-like coordinates.
#' @param anno_font_scale Numeric; font scaling factor for overlay text.
#' @param anno_first_col_width_mode \code{"auto"} or \code{"fixed"}.
#' @param anno_first_col_width_cm Numeric; first column width in cm when fixed mode is used.
#' @param anno_col_gap_mm Numeric; gap between overlay columns in mm.
#' @param wrap_in_patchwork Logical; whether to wrap output via \pkg{patchwork} to keep layout stable.
#'
#' @param surv_time_line Add survival-time reference line: \code{"none"}, \code{"median"}, or \code{"quantile"}.
#' @param surv_time_prob Probability for quantile line (e.g., 0.5 for median).
#' @param surv_time_line_linetype Linetype for survival-time line.
#' @param surv_time_line_size Line width for survival-time line.
#' @param surv_time_label Logical; label the survival-time reference point.
#' @param surv_time_label_size Numeric; size for the label text.
#' @param surv_time_label_nudge_y Numeric; y-nudge for label.
#' @param surv_time_point_size Numeric; point size for the reference point.
#'
#' @param milestone_times Optional numeric vector of milestone times (same unit as \code{time_col}).
#' @param milestone_linetype Linetype for milestone lines.
#' @param milestone_size Line width for milestone lines.
#' @param milestone_label Logical; label milestone lines.
#' @param milestone_label_y Numeric; baseline y for milestone labels.
#' @param milestone_label_size Numeric; size for milestone label text.
#'
#' @param survfit_args List of args passed to \code{survival::survfit()} by your helper.
#' @param coxph_args List of args passed to \code{survival::coxph()} by your helper.
#' @param survdiff_args List of args passed to \code{survival::survdiff()} by your helper.
#' @param ggsurvplot_args List of args passed to \code{survminer::ggsurvplot()} by your helper.
#' @param rmst2_args List of args passed to \code{survRM2::rmst2()} for 2-group RMST.
#'
#' @param rmst_tau Numeric or NULL. NULL means your helper decides; numeric can be a scalar or vector of taus.
#' @param rmst_alpha Alpha for \code{compRM::RMST_test()} (3+ groups).
#' @param rmst_digits Digits for \code{compRM::RMST_test()} output formatting (3+ groups).
#' @param compRM_args Extra args forwarded to \code{compRM::RMST_test()}.
#'
#' @param cutpoint Optional numeric cutpoint. When \code{var} is numeric and \code{cutpoint} is provided,
#'   data will be grouped into \code{<= cutpoint} and \code{> cutpoint}.
#'
#' @param ... Extra args forwarded to \code{survival::survfit()} by your helper.
#'
#' @return A ggplot/ggsurvplot-like object or a \pkg{patchwork} object depending on your helpers and \code{wrap_in_patchwork}.
#'
#' @examples
#' # Example (toy)
#' if (requireNamespace("survival", quietly = TRUE)) {
#'   set.seed(1)
#'   df <- data.frame(
#'     DFS_time  = rexp(120, rate = 0.08) * 12,
#'     DFS_event = rbinom(120, 1, 0.6),
#'     arm       = sample(c("A", "B"), 120, TRUE),
#'     biomarker = rnorm(120)
#'   )
#'
#'   # Categorical grouping
#'   # p1 <- ggKMSCI_plot(df, var = "arm", time_col="DFS_time", event_col="DFS_event")
#'
#'   # Continuous -> cutpoint grouping
#'   # p2 <- ggKMSCI_plot(df, var = "biomarker", cutpoint = 0, time_col="DFS_time", event_col="DFS_event")
#' }
#'
#' @export
#'
#' @importFrom ggplot2 theme element_blank element_rect
#' @importFrom patchwork wrap_plots
ggKMSCI_plot <- function(
    data, var,
    show_RMST = FALSE, save_RMST_doc = TRUE,
    time_col = "DFS_time",
    event_col = "DFS_event",
    plot_xlab = "Time From Treatment Initiation",
    plot_ylab = "Survival Probability",
    save_path = NULL,
    break_time_by = 12,

    mode = c("auto", "full", "minimal", "custom"),
    show_legend = NULL,
    show_overlay = NULL,
    show_risktable = NULL,
    overlay_items = c("followup", "rmst", "hr", "logrank"),
    rowhead_title = NULL,

    anno_pos = c("topright", "topleft", "bottomright", "bottomleft", "custom"),
    anno_x = c(0.55, 0.98),
    anno_y = c(0.62, 0.98),
    anno_font_scale = 1,
    anno_first_col_width_mode = c("auto", "fixed"),
    anno_first_col_width_cm = 4,
    anno_col_gap_mm = 4,
    wrap_in_patchwork = TRUE,

    surv_time_line = c("none", "median", "quantile"),
    surv_time_prob = 0.5,
    surv_time_line_linetype = "dashed",
    surv_time_line_size = 0.6,
    surv_time_label = TRUE,
    surv_time_label_size = 5,
    surv_time_label_nudge_y = 0.03,
    surv_time_point_size = 2.2,

    milestone_times = NULL,
    milestone_linetype = "dotted",
    milestone_size = 0.6,
    milestone_label = TRUE,
    milestone_label_y = 0.02,
    milestone_label_size = 4,

    # pass-through argument lists
    survfit_args = list(),
    coxph_args = list(),
    survdiff_args = list(),
    ggsurvplot_args = list(),
    rmst2_args = list(),

    # RMST control (2 groups uses survRM2::rmst2; 3+ groups uses compRM::RMST_test)
    rmst_tau = NULL,
    rmst_alpha = 0.05,
    rmst_digits = 3,
    compRM_args = list(),

    # continuous threshold
    cutpoint = NULL,

    ...
) {

  mode <- match.arg(mode)
  anno_pos <- match.arg(anno_pos)
  anno_first_col_width_mode <- match.arg(anno_first_col_width_mode)
  surv_time_line <- match.arg(surv_time_line)

  # ---- data check / grouping ----
  checked <- km_check_data(
    data = data, var = var,
    time_col = time_col, event_col = event_col,
    cutpoint = cutpoint
  )
  if (is.null(checked)) return(NULL)

  df <- checked$df
  lvls <- checked$lvls
  n_groups <- checked$n_groups
  legend_title <- checked$legend_title

  # ---- mode logic ----
  if (mode == "auto") {
    mode_eff <- if (n_groups <= 1) "minimal" else "full"
  } else {
    mode_eff <- mode
  }

  if (mode_eff == "minimal") {
    show_legend_eff    <- FALSE
    show_overlay_eff   <- FALSE
    show_risktable_eff <- TRUE
  } else if (mode_eff == "full") {
    show_legend_eff    <- TRUE
    show_overlay_eff   <- TRUE
    show_risktable_eff <- TRUE
  } else {
    # custom
    show_legend_eff    <- TRUE
    show_overlay_eff   <- TRUE
    show_risktable_eff <- TRUE
  }

  if (!is.null(show_legend))    show_legend_eff    <- isTRUE(show_legend)
  if (!is.null(show_overlay))   show_overlay_eff   <- isTRUE(show_overlay)
  if (!is.null(show_risktable)) show_risktable_eff <- isTRUE(show_risktable)

  # ---- plot survival ----
  plt <- km_plot_survival(
    df = df, lvls = lvls, n_groups = n_groups, legend_title = legend_title,
    plot_xlab = plot_xlab, plot_ylab = plot_ylab,
    break_time_by = break_time_by,
    show_risktable = show_risktable_eff,
    show_legend = show_legend_eff,
    surv_time_line = surv_time_line,
    surv_time_prob = surv_time_prob,
    surv_time_line_linetype = surv_time_line_linetype,
    surv_time_line_size = surv_time_line_size,
    surv_time_label = surv_time_label,
    surv_time_label_size = surv_time_label_size,
    surv_time_label_nudge_y = surv_time_label_nudge_y,
    surv_time_point_size = surv_time_point_size,
    milestone_times = milestone_times,
    milestone_linetype = milestone_linetype,
    milestone_size = milestone_size,
    milestone_label = milestone_label,
    milestone_label_y = milestone_label_y,
    milestone_label_size = milestone_label_size,
    survfit_args = survfit_args,
    ggsurvplot_args = ggsurvplot_args,
    ...
  )

  p   <- plt$p
  fit <- plt$fit
  pal <- plt$pal

  # ---- if no overlay ----
  if (!isTRUE(show_overlay_eff)) {
    if (show_risktable_eff && !is.null(p$table)) {
      p$table <- p$table + ggplot2::theme(
        axis.title = ggplot2::element_blank(),
        axis.text.x = ggplot2::element_blank(),
        axis.line = ggplot2::element_blank(),
        axis.ticks = ggplot2::element_blank(),
        panel.grid = ggplot2::element_blank(),
        panel.border = ggplot2::element_rect(color = NA)
      )
      return(.km_finalize(patchwork::wrap_plots(p$plot, p$table, ncol = 1, heights = c(5, 1)), wrap_in_patchwork))
    }
    return(.km_finalize(p$plot, wrap_in_patchwork))
  }

  # ---- overlay generation ----
  if (is.null(rowhead_title)) rowhead_title <- legend_title

  overlay <- km_make_overlay(
    df = df, fit = fit, lvls = lvls, n_groups = n_groups, var = var,
    show_RMST = show_RMST, save_RMST_doc = save_RMST_doc, save_path = save_path,
    overlay_items = overlay_items,
    rmst_tau = rmst_tau, rmst_alpha = rmst_alpha, rmst_digits = rmst_digits, compRM_args = compRM_args,
    rmst2_args = rmst2_args,
    coxph_args = coxph_args, survdiff_args = survdiff_args
  )

  # ---- add overlay to plot ----
  p <- km_add_overlay(
    p = p, df = df, overlay = overlay,
    pal = pal, lvls = lvls,
    rowhead_title = rowhead_title,
    anno_pos = anno_pos, anno_x = anno_x, anno_y = anno_y,
    anno_font_scale = anno_font_scale,
    anno_first_col_width_mode = anno_first_col_width_mode,
    anno_first_col_width_cm = anno_first_col_width_cm,
    anno_col_gap_mm = anno_col_gap_mm
  )

  # ---- return final (with/without risk table) ----
  # NOTE: keep a single convention: use p$plot (ggsurvplot standard field)
  if (show_risktable_eff && !is.null(p$table)) {
    p$table <- p$table + ggplot2::theme(
      axis.title = ggplot2::element_blank(),
      axis.text.x = ggplot2::element_blank(),
      axis.line = ggplot2::element_blank(),
      axis.ticks = ggplot2::element_blank(),
      panel.grid = ggplot2::element_blank(),
      panel.border = ggplot2::element_rect(color = NA)
    )
    return(.km_finalize(patchwork::wrap_plots(p$plot, p$table, ncol = 1, heights = c(5, 1)), wrap_in_patchwork))
  }

  .km_finalize(p$plot, wrap_in_patchwork)
}
