#' Save overlay table to disk (DOCX preferred; CSV fallback) (internal)
#'
#' Internal helper used by the KM overlay workflow to persist the overlay table.
#' The function attempts to save a DOCX document when both \pkg{officer} and \pkg{flextable}
#' are available. If not, it falls back to writing a CSV file.
#'
#' The saved output includes an \code{Item} column derived from \code{rownames(tbl)} plus
#' all columns of \code{tbl}.
#'
#' Saving to DOCX relies on an internal function \code{fun_save_docx()} being available in
#' the package codebase.
#'
#' @param tbl A data.frame (typically character) representing the overlay table.
#'   Row names are treated as the \code{Item} column in the saved output.
#' @param filename_prefix Character scalar; prefix used to construct the output filename.
#'   The function appends \code{"_overlay.docx"} or \code{"_overlay.csv"}.
#' @param save_path Optional character scalar; directory to save files. If \code{NULL},
#'   defaults to current working directory (\code{"."}). The directory is created if needed.
#'
#' @return Invisibly returns \code{TRUE} after writing the file.
#'
#' @examples
#' tbl <- data.frame(A = c("1", "2"), B = c("3", "4"), stringsAsFactors = FALSE)
#' rownames(tbl) <- c("Follow-up", "Median")
#' km_save_overlay(tbl, filename_prefix = "example", save_path = tempdir())
#'
#' @keywords internal

km_save_overlay <- function(tbl, filename_prefix, save_path = NULL) {
  if (is.null(save_path)) save_path <- "."
  if (!dir.exists(save_path)) dir.create(save_path, recursive = TRUE, showWarnings = FALSE)

  docx_ok <- requireNamespace("officer", quietly = TRUE) && requireNamespace("flextable", quietly = TRUE)
  out <- cbind(Item = rownames(tbl), tbl)
  rownames(out) <- NULL

  if (docx_ok) {
    fun_save_docx(out, paste0(filename_prefix, "_overlay.docx"), path = save_path)
  } else {
    utils::write.csv(out, file = file.path(save_path, paste0(filename_prefix, "_overlay.csv")), row.names = FALSE)
  }
  invisible(TRUE)
}
