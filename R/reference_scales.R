#' Weights of the aggregate rows in the population they describe together
#'
#' One weight per aggregate row: the patients or person-time it represents,
#' as the automatic covariate center counts them (`.agd_center_weights()`),
#' read from the data rather than from the Stan data so that it is available
#' before the Stan data exist.
#'
#' * binomial and ordered: the row's patients `n`.
#' * normal: `outcome_n`, or 1 for a row of unknown size.
#' * poisson and negbinomial: the row's exposure `E`; a binary row paired
#'   with counts, its person-time `n` times its follow-up time.
#' * survival: the arm's reconstructed pseudo-individuals.
#'
#' A weight that is missing, not finite or not positive makes every weight 1,
#' as the center does.
#' @param data An `mlumr_data` object with aggregate rows.
#' @param family The family of the fit; `NULL` takes the data's.
#' @return Numeric vector, one weight per row of `data$agd$data`.
#' @noRd
.agd_reference_weights <- function(data, family = NULL) {
  agd <- data$agd$data
  n_rows <- nrow(agd)
  family <- family %||% data$family %||% "binomial"
  col <- function(name) {
    v <- agd[[name]]
    if (is.null(v)) rep(NA_real_, n_rows) else as.numeric(v)
  }
  w <- if (identical(family, "survival")) {
    pseudo <- data$agd$pseudo_ipd
    as.numeric(tabulate(match(pseudo[[".arm"]], agd[[".arm"]]),
                        nbins = n_rows))
  } else if (.is_count_family(family)) {
    if (!is.null(agd[[".E"]])) col(".E") else col(".n") * col(".follow_up")
  } else if (identical(family, "normal")) {
    n <- col(".n")
    ifelse(is.finite(n) & n > 0, n, 1)
  } else {
    col(".n")
  }
  if (length(w) != n_rows || !all(is.finite(w)) || any(w <= 0)) {
    return(rep(1, n_rows))
  }
  w
}

#' Covariate SDs of the population the aggregate rows describe together
#'
#' Data without patients have no patient-level covariates to take an SD
#' from. Their reference is the population the aggregate rows describe
#' together: the mixture of the rows' covariate distributions, as the
#' integration points realize them, each row weighted by
#' `.agd_reference_weights()`. With `w_k` the weight of row `k` and `x_km`
#' its `M` integration points, the SD of covariate `j` is
#'
#' `sqrt(sum_k w_k / M * sum_m (x_kmj - xbar_j)^2 / sum_k w_k)`,
#' `xbar_j = sum_k w_k / M * sum_m x_kmj / sum_k w_k`,
#'
#' which is `sqrt(sum_k w_k (s_kj^2 + (m_kj - xbar_j)^2) / sum_k w_k)` for
#' rows of point means `m_kj` and point variances `s_kj^2`: the spread
#' within the rows and between them. A binary covariate needs no declared SD,
#' since its points carry it.
#' @inheritParams .agd_reference_weights
#' @return Numeric vector, one SD per covariate (named), or `NULL` when the
#'   data have no integration points.
#' @noRd
.agd_pooled_covariate_sds <- function(data, family = NULL) {
  x_int <- data$integration_points
  if (is.null(x_int) || length(dim(x_int)) != 3L) return(NULL)
  d <- dim(x_int)
  w <- .agd_reference_weights(data, family)
  # Each point of row k carries w_k / M of the total weight.
  pw <- rep(w / d[[2L]], times = d[[2L]])
  sds <- vapply(seq_len(d[[3L]]), function(j) {
    x <- as.numeric(x_int[, , j])
    xbar <- sum(pw * x) / sum(pw)
    sqrt(sum(pw * (x - xbar)^2) / sum(pw))
  }, numeric(1))
  stats::setNames(sds, data$covariates)
}

#' The covariate SDs that scale priors and identification tolerances
#'
#' The patients' SDs when the data have patients, as before. Data without
#' patients take the SDs of the population the aggregate rows describe
#' together (`.agd_pooled_covariate_sds()`).
#' @inheritParams .agd_reference_weights
#' @return Numeric vector, one SD per covariate; `NA` where it is undefined.
#' @noRd
.reference_covariate_sds <- function(data, family = NULL) {
  if (!is.null(data$ipd)) {
    return(apply(as.matrix(data$ipd$data[, data$covariates, drop = FALSE]),
                 2L, stats::sd))
  }
  .agd_pooled_covariate_sds(data, family) %||%
    stats::setNames(rep(NA_real_, data$n_covariates), data$covariates)
}

#' Outcome SD of the patients behind normal aggregate rows
#'
#' A normal aggregate row reports its mean `y_k`, the standard error `se_k`
#' of that mean and its size `n_k`, so its patients' SD is
#' `s_k = se_k * sqrt(n_k)`. The SD of all their patients pooled is then the
#' SD of the stacked sample, computed from the summaries:
#'
#' `sqrt((sum_k (n_k - 1) s_k^2 + sum_k n_k (y_k - ybar)^2) / (N - 1))`,
#' `ybar = sum_k n_k y_k / N`, `N = sum_k n_k`,
#'
#' which equals `sd()` of the patients themselves. It is the outcome unit of
#' the default priors of a normal fit without patients, as the patients'
#' outcome SD is with them. Rows of strata are patients of their study, so
#' every row counts.
#' @param data An `mlumr_data` object of the normal family without patients.
#' @return A positive number; or, when a row has no size of at least 2 or the
#'   SD is not positive and finite, `NA` with the reason as its attribute
#'   `reason`, which `.require_outcome_unit()` gives where a prior needs the
#'   unit.
#' @noRd
.agd_outcome_sd <- function(data) {
  agd <- data$agd$data
  n <- as.numeric(agd[[".n"]] %||% rep(NA_real_, nrow(agd)))
  y <- as.numeric(agd[[".y"]])
  se <- as.numeric(agd[[".se"]])
  unknown <- which(!is.finite(n) | n < 2)
  intro <- paste0(
    "The default priors of a normal fit, and autoscaled coefficient priors, ",
    "are in units of the outcome SD, which data without patients take from ",
    "the aggregate rows: a row's patient SD is its standard error times the ",
    "square root of its size. "
  )
  remedy <- paste0(
    "Give `prior_intercept`, `prior_sigma` and `prior_beta` (and ",
    "`prior_trt` with hierarchical intercepts) explicitly, without ",
    "`autoscale`."
  )
  if (length(unknown)) {
    return(structure(NA_real_, reason = paste0(
      intro, .agd_rows_phrase(agd, unknown), " no size of at least 2 ",
      "(`outcome_n` in set_agd()), so the SD cannot be formed. Give ",
      "`outcome_n` for every row, or: ", remedy
    )))
  }
  s2 <- se^2 * n
  big_n <- sum(n)
  ybar <- sum(n * y) / big_n
  v <- (sum((n - 1) * s2) + sum(n * (y - ybar)^2)) / (big_n - 1)
  if (!is.finite(v) || v <= 0) {
    return(structure(NA_real_, reason = paste0(
      intro, "Here it is not positive and finite. ", remedy
    )))
  }
  sqrt(v)
}

#' Stop when a prior needs an outcome unit the data cannot give
#' @param sd_y The outcome SD, `NA` with a `reason` attribute when it could
#'   not be formed (`.agd_outcome_sd()`).
#' @noRd
.require_outcome_unit <- function(sd_y) {
  if (length(sd_y) == 1L && is.finite(sd_y)) return(invisible(TRUE))
  stop(attr(sd_y, "reason") %||% "The outcome SD could not be formed.",
       call. = FALSE)
}

#' Name aggregate rows in a message
#' @param agd `data$agd$data`.
#' @param rows Row numbers.
#' @return "Aggregate row 2 (study S2) has" or "Aggregate rows 2 and 3 (...)
#'   have".
#' @noRd
.agd_rows_phrase <- function(agd, rows) {
  text <- .agd_row_text(agd, rows)
  studies <- unique(as.character(agd[[".study"]][rows]))
  sprintf("%s (study %s) %s",
          if (length(rows) == 1L) paste("Aggregate row", text) else
            paste("Aggregate rows", .and_list(text)),
          .and_list(studies), if (length(rows) == 1L) "has" else "have")
}

#' Was this fit made without patients?
#'
#' Read from the Stan data the fit was sampled with, which hold no patient
#' rows exactly when the data held no patient-level source.
#' @param object An `mlumr_fit`.
#' @noRd
.fit_without_patients <- function(object) {
  identical(object$stan_data$n_ipd, 0L)
}
