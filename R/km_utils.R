#' KM plotting utilities (internal)
#'
#' Internal helper utilities for KM plotting and overlay generation.
#' Not exported.
#'
#' @name km_utils
#' @keywords internal
NULL

.km_finalize <- function(x, wrap_in_patchwork = TRUE) {
  if (isTRUE(wrap_in_patchwork)) patchwork::wrap_elements(full = x) else x
}

.km_fmt_p <- function(p, digits = 3, eps = 0.001) {
  if (length(p) == 0 || is.na(p)) return(NA_character_)
  if (!is.numeric(p)) p <- suppressWarnings(as.numeric(p))
  if (is.na(p)) return(NA_character_)
  if (p < eps) return(paste0("<", formatC(eps, format = "f", digits = digits)))
  formatC(round(p, digits), format = "f", digits = digits)
}

.km_as_char_df <- function(x) {
  x <- as.data.frame(x, stringsAsFactors = FALSE, check.names = FALSE)
  for (j in seq_len(ncol(x))) x[[j]] <- as.character(x[[j]])
  x
}

.km_get_time_at_survprob <- function(fit_obj, prob = 0.5) {
  if (is.null(fit_obj$time) || is.null(fit_obj$surv)) return(NULL)

  if (!is.null(fit_obj$strata)) {
    strata_names <- names(fit_obj$strata)
    strata_rep <- rep(strata_names, fit_obj$strata)
  } else {
    strata_rep <- rep("All", length(fit_obj$time))
  }

  d <- data.frame(
    strata_raw = strata_rep,
    time = fit_obj$time,
    surv = fit_obj$surv,
    stringsAsFactors = FALSE
  )
  d$strata <- ifelse(d$strata_raw == "All", "All", sub(".*=", "", d$strata_raw))

  out_list <- lapply(split(d, d$strata), function(x) {
    idx <- which(x$surv <= prob)[1]
    t <- if (is.na(idx)) NA_real_ else x$time[idx]
    data.frame(strata = unique(x$strata), time = t, prob = prob, stringsAsFactors = FALSE)
  })

  out <- do.call(rbind, out_list)
  out <- out[!is.na(out$time) & is.finite(out$time), , drop = FALSE]
  if (nrow(out) == 0) return(NULL)
  out
}

# Prefer linear transformation P_value if present in compRM output
.km_extract_compRM_p <- function(res) {
  tests <- NULL
  if (is.list(res) && !is.null(res[["RMST-based tests"]])) tests <- res[["RMST-based tests"]]
  if (is.null(tests) && is.list(res) && !is.null(res[["RMST-based test"]])) tests <- res[["RMST-based test"]]
  if (!is.null(tests) && (is.data.frame(tests) || is.matrix(tests))) {
    tests <- as.data.frame(tests, stringsAsFactors = FALSE)
    cn <- colnames(tests)
    pcol <- NULL
    for (cand in c("P_value","P.value","p.value","p_value","pvalue","Pvalue")) {
      if (cand %in% cn) { pcol <- cand; break }
    }
    if (!is.null(pcol)) {
      if ("Transformation" %in% cn) {
        idx <- which(tests$Transformation == "linear")[1]
        if (!is.na(idx)) {
          v <- suppressWarnings(as.numeric(tests[idx, pcol]))
          if (is.finite(v)) return(v)
        }
      }
      v <- suppressWarnings(as.numeric(tests[1, pcol]))
      if (is.finite(v)) return(v)
    }
  }
  NA_real_
}

.km_extract_compRM_tau <- function(res) {
  rmst_tab <- NULL
  if (is.list(res) && !is.null(res[["RMST"]])) rmst_tab <- res[["RMST"]]
  if (!is.null(rmst_tab) && (is.data.frame(rmst_tab) || is.matrix(rmst_tab))) {
    rmst_tab <- as.data.frame(rmst_tab, stringsAsFactors = FALSE)
    if ("tau" %in% colnames(rmst_tab)) {
      v <- suppressWarnings(as.numeric(rmst_tab[1, "tau"]))
      if (is.finite(v)) return(v)
    }
  }
  NA_real_
}
