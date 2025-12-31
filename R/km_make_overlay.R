#' Construct overlay table for KM plot (internal)
#'
#' Internal helper used by \code{ggKMSCI_plot()} to generate an SCI-style overlay panel.
#' The overlay can include follow-up summaries, RMST results, Cox model hazard ratio (HR),
#' and log-rank test p-value depending on \code{overlay_items}.
#'
#' The function expects that \code{df} already contains standardized columns:
#' \itemize{
#'   \item \code{.time}: survival time
#'   \item \code{.status}: event indicator (0/1)
#'   \item \code{target_var}: grouping factor with levels matching \code{lvls}
#' }
#'
#' RMST behavior:
#' \itemize{
#'   \item If \code{n_groups == 2}, RMST is computed via \code{survRM2::rmst2()}.
#'   \item If \code{n_groups >= 3}, RMST is computed via \code{compRM::RMST_test()}.
#'   \item \code{rmst_tau} can be \code{NULL} (auto) or a numeric vector of candidate tau values.
#' }
#'
#' Saving behavior:
#' If \code{save_RMST_doc} is \code{TRUE}, RMST outputs are saved using
#' \code{fun_save_docx()} (an internal dependency expected to exist in the package codebase).
#'
#' @param df A data.frame containing \code{.time}, \code{.status}, and \code{target_var}.
#' @param fit A \code{survival::survfit} object corresponding to \code{df}.
#' @param lvls Character vector of group level names (column order for the overlay table).
#' @param n_groups Integer number of groups.
#' @param var Character scalar; original grouping variable name, used in output file naming.
#'
#' @param show_RMST Logical; whether to append RMST rows to the overlay table (when applicable).
#' @param save_RMST_doc Logical; whether to save RMST outputs to docx (when applicable).
#' @param save_path Optional path for saving RMST documents.
#'
#' @param overlay_items Character vector controlling overlay components. Supported values include
#'   \code{"followup"}, \code{"rmst"}, \code{"hr"}, \code{"logrank"}.
#'
#' @param rmst_tau Numeric vector or \code{NULL}. If \code{NULL}, tau is chosen automatically
#'   (two-group: minimum of group maxima; multi-group: forwarded as \code{tau=NULL} unless overridden).
#' @param rmst_alpha Numeric; alpha passed to \code{compRM::RMST_test()} (multi-group).
#' @param rmst_digits Integer; digits passed to \code{compRM::RMST_test()} (multi-group).
#' @param compRM_args List; extra arguments forwarded to \code{compRM::RMST_test()}.
#' @param rmst2_args List; extra arguments forwarded to \code{survRM2::rmst2()} (two-group).
#'
#' @param coxph_args List; extra arguments forwarded to \code{survival::coxph()} (two-group HR).
#' @param survdiff_args List; extra arguments forwarded to \code{survival::survdiff()} (log-rank).
#'
#' @return A list with components:
#' \describe{
#'   \item{tbl}{A character data.frame; rows are overlay metrics and columns correspond to \code{lvls}.}
#'   \item{rmst_p_rows_centered}{A list of label/text pairs for centered RMST p-value lines (if any).}
#'   \item{cox_sig_text}{Character; formatted HR (95% CI) string for two-group comparison, or \code{NULL}.}
#'   \item{logrank_text}{Character; formatted log-rank p-value (or \code{"-"} when not applicable).}
#' }
#'
#' @seealso \code{\link{ggKMSCI_plot}}, \code{\link{km_plot_survival}}, \code{\link{km_check_data}}
#' @keywords internal


km_make_overlay <- function(df, fit, lvls, n_groups, var,
                            show_RMST, save_RMST_doc, save_path,
                            overlay_items,
                            rmst_tau, rmst_alpha, rmst_digits, compRM_args,
                            rmst2_args,
                            coxph_args, survdiff_args) {

  # ---- base overlay table ----
  tbl <- as.data.frame(matrix("", nrow = 0, ncol = n_groups), stringsAsFactors = FALSE)
  colnames(tbl) <- lvls

  if ("followup" %in% overlay_items) {
    if (n_groups >= 2) {
      median_fu <- tapply(df$.time, df$target_var, stats::median, na.rm = TRUE)
      range_fu  <- tapply(df$.time, df$target_var, function(x) range(x, na.rm = TRUE))
      fmt <- function(m, r) sprintf("%.1f (%.1f–%.1f)", m, r[1], r[2])
      vals <- mapply(fmt, median_fu, range_fu, SIMPLIFY = TRUE)
      row <- as.data.frame(t(vals), check.names = FALSE, stringsAsFactors = FALSE)
      colnames(row) <- lvls
    } else {
      m <- stats::median(df$.time, na.rm = TRUE)
      r <- range(df$.time, na.rm = TRUE)
      row <- as.data.frame(t(sprintf("%.1f (%.1f–%.1f)", m, r[1], r[2])),
                           check.names = FALSE, stringsAsFactors = FALSE)
      colnames(row) <- lvls
    }
    rownames(row) <- "Median(range) follow-up"
    tbl <- rbind(tbl, .km_as_char_df(row))

    medsurv_df <- .km_get_time_at_survprob(fit, prob = 0.5)
    medsurv_times <- stats::setNames(rep(NA_real_, n_groups), lvls)
    if (!is.null(medsurv_df) && nrow(medsurv_df) > 0) {
      if (n_groups == 1 && any(medsurv_df$strata == "All")) medsurv_df$strata <- lvls[1]
      for (i in seq_len(nrow(medsurv_df))) {
        s <- medsurv_df$strata[i]
        if (!is.na(s) && s %in% lvls) medsurv_times[s] <- medsurv_df$time[i]
      }
    }
    medsurv_vals <- ifelse(is.na(medsurv_times), "NR", sprintf("%.1f", medsurv_times))
    med_row <- as.data.frame(t(medsurv_vals), check.names = FALSE, stringsAsFactors = FALSE)
    colnames(med_row) <- lvls
    rownames(med_row) <- "Median survival time"
    tbl <- rbind(tbl, .km_as_char_df(med_row))
  }

  rmst_p_rows_centered <- list()

  # ---- RMST ----
  if ("rmst" %in% overlay_items && n_groups >= 2 && (show_RMST || save_RMST_doc)) {

    rmst_dat <- df[, c(".time", ".status", "target_var")]
    rmst_dat <- rmst_dat[complete.cases(rmst_dat), , drop = FALSE]
    rmst_dat <- rmst_dat[rmst_dat$.time > 0, , drop = FALSE]

    status <- as.integer(rmst_dat$.status)
    ok01 <- status %in% c(0L, 1L)
    rmst_dat <- rmst_dat[ok01, , drop = FALSE]
    status <- status[ok01]

    tau_list <- rmst_tau
    if (is.null(tau_list)) {
      tau_list <- list(NULL)
    } else {
      tau_list <- as.numeric(tau_list)
      tau_list <- tau_list[is.finite(tau_list)]
      if (length(tau_list) == 0) tau_list <- list(NULL) else tau_list <- as.list(tau_list)
    }

    if (n_groups == 2) {
      arm <- as.integer(as.numeric(rmst_dat$target_var) - 1)

      if (length(unique(arm)) != 2) {
        warning("RMST skipped: after removing missing/invalid rows, arm is not 2 groups.")
      } else {
        max_by_group <- tapply(rmst_dat$.time, arm, max, na.rm = TRUE)
        tau_auto <- round(min(max_by_group), 3)

        .rmst2_one <- function(tau) {
          if (is.null(tau)) {
            tau_use <- tau_auto
          } else {
            tau_req <- as.numeric(tau)
            tau_use <- round(min(tau_req, tau_auto), 3)
          }

          RM <- do.call(
            survRM2::rmst2,
            c(list(time = rmst_dat$.time, status = status, arm = arm, tau = tau_use), rmst2_args)
          )

          rmst1 <- round(RM[[3]][[1]][1, ], 3)
          rmst0 <- round(RM[[4]][[1]][1, ], 3)

          rmst_p <- round(RM[[5]][1, ]["p"], 3)
          ptxt   <- .km_fmt_p(as.numeric(rmst_p), digits = 3)

          out <- as.data.frame(matrix(NA_character_, nrow = 1, ncol = 0), stringsAsFactors = FALSE)
          out[[lvls[1]]] <- sprintf("%.2f (%.2f, %.2f)", rmst0["Est."], rmst0["lower .95"], rmst0["upper .95"])
          out[[lvls[2]]] <- sprintf("%.2f (%.2f, %.2f)", rmst1["Est."], rmst1["lower .95"], rmst1["upper .95"])

          rn <- paste0("RMST at tau=", tau_use, " (95%CI)")
          plab <- paste0("RMST p-value (tau=", tau_use, ")")
          rownames(out) <- rn

          list(show = out[, lvls, drop = FALSE], p_label = plab, p_text = ptxt, full = out)
        }

        rmst_res <- lapply(tau_list, .rmst2_one)

        if (isTRUE(save_RMST_doc)) {
          doc_tbl <- do.call(rbind, lapply(rmst_res, function(x) x$full))
          doc_tbl <- cbind(RMST = rownames(doc_tbl), doc_tbl)
          rownames(doc_tbl) <- NULL
          fun_save_docx(doc_tbl, paste0(var, "_RMST.docx"), path = save_path)
        }

        if (isTRUE(show_RMST)) {
          show_tbl <- do.call(rbind, lapply(rmst_res, function(x) x$show))
          tbl <- rbind(.km_as_char_df(tbl), .km_as_char_df(show_tbl))
          rmst_p_rows_centered <- lapply(rmst_res, function(x) list(label = x$p_label, text = x$p_text))
        }
      }

    } else {
      grp <- droplevels(as.factor(rmst_dat$target_var))
      if (nlevels(grp) < 2) {
        warning("RMST_test skipped: group has <2 levels after filtering.")
      } else {

        .compRM_one <- function(tau) {
          res <- do.call(
            compRM::RMST_test,
            c(list(
              time   = rmst_dat$.time,
              status = status,
              group  = grp,
              alpha  = rmst_alpha,
              digits = rmst_digits,
              tau    = tau
            ), compRM_args)
          )

          ## ---------- keep your extraction content EXACTLY ----------
          rmst_mult = res$RMST %>% as.data.frame()
          rmst_mult$rmst_CI = paste0(sprintf("%.2f",rmst_mult$RMST),"(",
                                     sprintf("%.2f",rmst_mult$`95% L`),
                                     sprintf("%.2f",rmst_mult$`95% U`),")"
          )
          print(rmst_mult)
          rmst_p <- .km_extract_compRM_p(res)
          ptxt <- .km_fmt_p(rmst_p, digits = 3)

          tau_used <- .km_extract_compRM_tau(res)
          if (!is.finite(tau_used)) tau_used <- NA_real_

          lab <- paste0("RMST global p-value (tau=", round(tau_used, 3), ")")
          ## ---------- end keep ----------

          grp_names_raw <- rownames(rmst_mult)
          grp_names <- sub("^group\\s*=\\s*", "", grp_names_raw)

          rmst_row <- as.data.frame(
            matrix("-", nrow = 1, ncol = n_groups),
            stringsAsFactors = FALSE
          )
          colnames(rmst_row) <- lvls

          for (i in seq_along(grp_names)) {
            g <- grp_names[i]
            if (!is.na(g) && g %in% lvls) {
              rmst_row[1, g] <- as.character(rmst_mult$rmst_CI[i])
            }
          }

          rn <- paste0("RMST at tau=", round(tau_used, 3), " (95%CI)")
          rownames(rmst_row) <- rn

          if (isTRUE(save_RMST_doc)) {
            lines <- capture.output(print(res))
            doc_tbl <- data.frame(Output = lines, stringsAsFactors = FALSE)
            suffix <- if (is.null(tau)) "tauNULL" else paste0("tau", tau)
            fun_save_docx(doc_tbl, paste0(var, "_RMST_compRM_", suffix, ".docx"), path = save_path)
          }

          list(show = rmst_row, label = lab, text = ptxt)
        }

        comp_res <- lapply(tau_list, .compRM_one)

        if (isTRUE(show_RMST)) {
          show_tbl <- do.call(rbind, lapply(comp_res, function(x) x$show))
          tbl <- rbind(.km_as_char_df(tbl), .km_as_char_df(show_tbl))
          rmst_p_rows_centered <- lapply(comp_res, function(x) list(label = x$label, text = x$text))
        }
      }
    }
  }

  # ---- HR (coxph) ----
  cox_sig_text <- NULL
  if ("hr" %in% overlay_items && n_groups == 2) {
    cox_model <- do.call(
      survival::coxph,
      c(list(formula = survival::Surv(.time, .status) ~ target_var, data = df), coxph_args)
    )
    cox_sig <- round(summary(cox_model)$conf.int, 2)
    cox_sig_text <- sprintf("%.2f (%.2f–%.2f)",
                            cox_sig[, "exp(coef)"],
                            cox_sig[, "lower .95"],
                            cox_sig[, "upper .95"])
  }

  # ---- logrank ----
  logrank_text <- NULL
  if ("logrank" %in% overlay_items) {
    if (n_groups >= 2) {
      sd <- do.call(
        survival::survdiff,
        c(list(formula = survival::Surv(.time, .status) ~ target_var, data = df), survdiff_args)
      )
      p.value <- 1 - stats::pchisq(sd$chisq, length(sd$n) - 1)
      logrank_text <- .km_fmt_p(p.value)
    } else {
      logrank_text <- "-"
    }
  }

  list(
    tbl = .km_as_char_df(tbl),
    rmst_p_rows_centered = rmst_p_rows_centered,
    cox_sig_text = cox_sig_text,
    logrank_text = logrank_text
  )
}

