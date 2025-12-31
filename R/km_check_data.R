#' Validate survival data and create grouping variable for KM plotting
#'
#' Internal helper used by \code{ggKMSCI_plot()} to validate time-to-event inputs and
#' to create a standardized grouping variable \code{target_var} stored in the returned data.
#'
#' The function copies \code{time_col} and \code{event_col} into \code{.time} and \code{.status},
#' then constructs \code{target_var}:
#' \itemize{
#'   \item If \code{data[[var]]} is numeric: creates a two-level factor \code{Low}/\code{High}
#'   using \code{cutpoint}. If \code{cutpoint} is \code{NULL}, uses the median of \code{var}
#'   (computed with \code{na.rm = TRUE}).
#'   \item Otherwise: coerces \code{data[[var]]} to factor and uses its (possibly dropped) levels.
#' }
#'
#' Rows with missing \code{time}, \code{event}, or \code{target_var} may be removed depending on
#' the internal implementation (recommended for stable downstream modeling).
#'
#' @param data A data.frame containing survival time, event indicator, and grouping variables.
#' @param var Character scalar. Column name used for grouping.
#' @param time_col Character scalar. Column name of survival time.
#' @param event_col Character scalar. Column name of event indicator (0/1, logical, or commonly 1/2).
#' @param cutpoint Optional numeric scalar. When \code{var} is numeric, values \code{<= cutpoint}
#'   are labeled \code{"Low"} and values \code{> cutpoint} are labeled \code{"High"}.
#'   If \code{NULL}, the median of \code{var} is used.
#'
#' @return A list with components:
#' \describe{
#'   \item{df}{A data.frame containing added columns \code{.time}, \code{.status}, and \code{target_var}.}
#'   \item{lvls}{Character vector of levels of \code{target_var}.}
#'   \item{n_groups}{Integer number of groups (length of \code{lvls}).}
#'   \item{legend_title}{Legend title string (usually \code{var}; may include cutpoint info if implemented).}
#' }
#' If \code{var} is all \code{NA} or filtering removes all rows, returns \code{NULL}.
#'
#' @examples
#' df <- data.frame(
#'   DFS_time  = c(5, 10, 12),
#'   DFS_event = c(1, 0, 1),
#'   arm       = c("A", "B", "A"),
#'   biomarker = c(-0.2, 0.1, 1.5)
#' )
#'
#' # Categorical grouping
#' km_check_data(df, var = "arm", time_col = "DFS_time", event_col = "DFS_event")
#'
#' # Continuous grouping (median cutpoint)
#' km_check_data(df, var = "biomarker", time_col = "DFS_time", event_col = "DFS_event")
#'
#' # Continuous grouping (explicit cutpoint)
#' km_check_data(df, var = "biomarker", time_col = "DFS_time", event_col = "DFS_event", cutpoint = 0)
#'
#' @keywords internal
km_check_data <- function(data, var, time_col, event_col, cutpoint = NULL) {
  df <- data

  if (!time_col %in% names(df)) stop("time_col not found in data: ", time_col)
  if (!event_col %in% names(df)) stop("event_col not found in data: ", event_col)
  if (!var %in% names(df)) stop("var not found in data: ", var)

  df$.time   <- df[[time_col]]
  df$.status <- df[[event_col]]

  if (all(is.na(df[[var]]))) return(NULL)

  var_data <- df[[var]]
  if (is.numeric(var_data)) {
    cp <- cutpoint
    if (is.null(cp)) cp <- stats::median(var_data, na.rm = TRUE)
    if (!is.finite(cp)) stop("cutpoint is not finite (or median is NA).")

    df$target_var <- ifelse(var_data > cp, "High", "Low")
    df$target_var <- factor(df$target_var, levels = c("Low", "High"))
  } else {
    df$target_var <- as.factor(df[[var]])
    df$target_var <- factor(df$target_var, levels = levels(df$target_var))
  }

  lvls <- levels(df$target_var)
  list(df = df, lvls = lvls, n_groups = length(lvls), legend_title = var)
}
