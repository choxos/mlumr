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

#' Equal-probability bins of the quadrature of a declared law
#'
#' The marginal mean and variance of an aggregate row's declared law are
#' taken at the midpoints `(i - 0.5) / G`, `i = 1, ..., G`, of its quantile
#' function, a fixed resolution that does not depend on `n_int`, the
#' construction of the points or their correlation. A heavy tail is
#' understated as the integration points understate it (the outer `1 / G`
#' of each margin sits at its midpoint); a binary or categorical law is
#' exact to `1 / (2 G)` in each mass.
#' @noRd
.reference_quadrature_bins <- 4096L

#' Marginal means and variances of each aggregate row's declared law
#'
#' A row whose points are drawn takes the [distr()] its study declared
#' (`integration_specs`), evaluated on the row's summaries at the midpoints
#' of `.reference_quadrature_bins` equal-probability bins. An indicator of a
#' group declared with [categorical()] is Bernoulli with the declared mass
#' of its level, taken exactly. A row of a
#' one-way subgroup table carries its arm's summaries, so it takes the
#' arm's law; mixed over the table's rows by their patients that is the
#' arm. A row given as strata takes its strata, weighted by their counts.
#' Data without a stored specification fall back to each row's points.
#' @param data An `mlumr_data` object with integration points.
#' @return A list of two matrices, `mean` and `var`, rows by covariates.
#' @noRd
.agd_row_moments <- function(data) {
  agd <- data$agd$data
  covs <- data$covariates
  n_rows <- nrow(agd)
  m <- v <- matrix(NA_real_, n_rows, length(covs),
                   dimnames = list(NULL, covs))
  moments <- function(x, w) {
    w <- rep_len(w, length(x))
    mu <- sum(w * x) / sum(w)
    c(mu, sum(w * (x - mu)^2) / sum(w))
  }
  u <- (seq_len(.reference_quadrature_bins) - 0.5) /
    .reference_quadrature_bins
  strata <- data$agd$strata
  for (st in data$integration_specs$studies) {
    groups <- .spec_groups(st)
    # A row given as strata is never drawn, and its study may declare no
    # distribution for it.
    for (k in setdiff(st$rows, strata$.row)) {
      row_data <- as.list(agd[k, , drop = FALSE])
      for (j in seq_along(covs)) {
        owner <- Filter(function(g) covs[[j]] %in% g$indicators, groups)
        if (length(owner)) {
          # An indicator of a declared group: Bernoulli with the mass of its
          # level, exactly.
          g <- owner[[1L]]
          mass <- .group_level_masses(st$ds[[g$name]], row_data)[[
            .level_code(g, match(covs[[j]], g$indicators)) + 1L
          ]]
          mv <- c(mass, mass * (1 - mass))
        } else {
          mv <- moments(eval_distr(st$ds[[covs[[j]]]], u, row_data), 1)
        }
        m[k, j] <- mv[[1L]]
        v[k, j] <- mv[[2L]]
      }
    }
  }
  for (k in unique(strata$.row)) {
    sk <- strata[strata$.row == k, , drop = FALSE]
    for (j in seq_along(covs)) {
      mv <- moments(sk[[covs[[j]]]], sk$.count)
      m[k, j] <- mv[[1L]]
      v[k, j] <- mv[[2L]]
    }
  }
  x_int <- data$integration_points
  for (k in which(!stats::complete.cases(m))) {
    for (j in seq_along(covs)) {
      mv <- moments(x_int[k, , j], 1)
      m[k, j] <- mv[[1L]]
      v[k, j] <- mv[[2L]]
    }
  }
  list(mean = m, var = v)
}

#' The level masses of a declared categorical group on one aggregate row
#'
#' The group's stored [distr()] holds the listed probabilities as its
#' argument `prob`; evaluated on the row as any argument is, they give the
#' masses of the codes `0, ..., K - 1` (`.categorical_masses()`).
#' @param d The group's stored [distr()] (`.categorical_distr()`).
#' @param row_data The aggregate row, as a list.
#' @return The masses, in code order.
#' @noRd
.group_level_masses <- function(d, row_data) {
  d$qfun <- function(p, prob, reference = "first", ...) {
    .categorical_masses(prob, reference)
  }
  eval_distr(d, 0, row_data)
}

#' Covariate SDs of the population the aggregate rows describe together
#'
#' Data without patients have no patient-level covariates to take an SD
#' from. Their reference is the population the aggregate rows describe
#' together: the mixture of the rows' declared laws, each row weighted by
#' `.agd_reference_weights()`. With `w_k` the weight of row `k` and `m_kj`,
#' `s_kj^2` the mean and variance of covariate `j` under its law
#' (`.agd_row_moments()`), the SD is
#'
#' `sqrt(sum_k w_k (s_kj^2 + (m_kj - xbar_j)^2) / sum_k w_k)`,
#' `xbar_j = sum_k w_k m_kj / sum_k w_k`:
#'
#' the spread within the rows and between them. It does not depend on the
#' number, the construction or the correlation of the integration points,
#' so the same data give the same prior in every refit.
#' @inheritParams .agd_reference_weights
#' @return Numeric vector, one SD per covariate (named), or `NULL` when the
#'   data have no integration points.
#' @noRd
.agd_pooled_covariate_sds <- function(data, family = NULL) {
  x_int <- data$integration_points
  if (is.null(x_int) || length(dim(x_int)) != 3L) return(NULL)
  w <- .agd_reference_weights(data, family)
  mo <- .agd_row_moments(data)
  xbar <- colSums(mo$mean * w) / sum(w)
  dev <- sweep(mo$mean, 2L, xbar)^2
  stats::setNames(sqrt(colSums((mo$var + dev) * w) / sum(w)),
                  data$covariates)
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

#' The patients' rows, none of them for data of reconstructed arms alone
#'
#' Code that reads patients and reconstructed arms together takes a data
#' frame with the same columns and no rows when the data have no patients.
#' @param data An `mlumr_data` object.
#' @return `data$ipd$data`; for survival data without patients the columns
#'   of the pseudo-individuals and the covariates, with no rows.
#' @noRd
.patient_rows <- function(data) {
  if (!is.null(data$ipd)) return(data$ipd$data)
  out <- data$agd$pseudo_ipd[0L, , drop = FALSE]
  out[data$covariates] <- rep(list(numeric(0)), length(data$covariates))
  out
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
