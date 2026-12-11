# What an aggregate row can tell about a slope beyond its mean: the spread
# of a covariate within the row, which rows that match their variance read,
# and the follow-up times of binary rows paired with counts. Read by the
# identification checks and by the checks of the two-parameter binomial.

#' Which covariates vary within each aggregate row
#'
#' A covariate varies within a row when the row's integration points differ
#' in it. Before [add_integration()] the declared distribution decides: it
#' cannot vary when its SD is 0, or when the covariate is binary
#' (`cov_types` in [set_agd()]) with a mean of 0 or 1; otherwise it can.
#' @param x_int Integration points `[n_agd_rows, n_int, n_cov]`, or `NULL`
#'   for the declared distributions.
#' @return A logical matrix, one row per aggregate row and one column per
#'   covariate.
#' @noRd
.agd_row_spread <- function(data, x_int = data$integration_points) {
  covs <- data$covariates
  if (length(dim(x_int)) == 3L) {
    out <- apply(x_int, c(1L, 3L), function(v) any(v != v[1L]))
    return(matrix(out, dim(x_int)[[1L]], dim(x_int)[[3L]],
                  dimnames = list(NULL, covs)))
  }
  agd <- data$agd$data
  if (is.null(agd)) {
    return(matrix(FALSE, 0L, length(covs), dimnames = list(NULL, covs)))
  }
  out <- vapply(covs, function(cv) {
    m <- as.numeric(agd[[paste0(cv, "_mean")]])
    s <- agd[[paste0(cv, "_sd")]]
    binary <- identical(data$agd$cov_info[[cv]][["type"]], "binary")
    fixed <- binary & m %in% c(0, 1)
    if (!is.null(s)) fixed <- fixed | as.numeric(s) %in% 0
    !fixed
  }, logical(nrow(agd)))
  matrix(out, nrow(agd), length(covs), dimnames = list(NULL, covs))
}

#' Do aggregate rows of one intercept differ in follow-up time over a
#' covariate that varies within them?
#'
#' A binary row paired with counts has event probability
#' `1 - mean(exp(-t * rate))` over its points. Rows of one intercept at
#' different follow-up times `t` constrain different functions of the
#' intercept and the slope of a covariate that varies over their points, and
#' the same function when it does not.
#' @param rows Aggregate row numbers.
#' @param mu Their intercepts.
#' @param j The covariate.
#' @param spread `.agd_row_spread()`.
#' @noRd
.agd_rows_differ_in_time <- function(data, rows, mu, j, spread) {
  t <- data$agd$data[[".follow_up"]]
  keep <- spread[rows, j]
  rows <- rows[keep]
  mu <- mu[keep]
  any(vapply(unique(mu), function(a) length(unique(t[rows[mu == a]])) > 1L,
             logical(1)))
}

#' Is a slope aliased before there are integration points?
#'
#' Called for a slope the declared row means do not identify. Rows that
#' match their variance (`.agd_rows_match_variance()`) may still inform it
#' through the spread of its covariate within a row, and binary rows paired
#' with counts through rows of one intercept at different follow-up times
#' (`.agd_rows_differ_in_time()`). Before [add_integration()] the declared
#' distributions say whether the covariate can vary within a row
#' (`.agd_row_spread()`), so the verdict is the one the points give when they
#' vary. A slope that no such row informs is aliased.
#' @return A function of a parameter number, `TRUE` when it is aliased.
#' @noRd
.declared_alias_test <- function(data, layout) {
  variance <- .agd_rows_match_variance(
    .agd_row_likelihood(data, layout$agd_likelihood)
  )
  spread <- .agd_row_spread(data, NULL)
  mu <- layout$mu_agd
  map <- layout$slope_map
  function(p) {
    groups <- which(apply(map == p, 1L, any))
    j <- which(apply(map == p, 2L, any))
    rows <- which(layout$slope_of_mu[mu] %in% groups)
    if (variance) return(!any(spread[rows, j]))
    !.agd_rows_differ_in_time(data, rows, mu[rows], j, spread)
  }
}

#' Aggregate rows whose counts meet a condition and whose event
#' probabilities can differ
#' @param keep A function of the converted counts `n` and `r`.
#' @noRd
.binomial2_rows_that_vary <- function(data, keep) {
  agd <- data$agd$data
  n <- .as_count_integer(agd[[".n"]])
  r <- .as_count_integer(agd[[".r"]])
  vary <- apply(.agd_row_spread(data), 1L, any)
  which(keep(n, r) & vary)
}

#' Name aggregate rows by number, treatment and study
#' @noRd
.binomial2_row_names <- function(data, rows) {
  agd <- data$agd$data
  paste(paste0("row ", rows, " (treatment ", agd[[".trt"]][rows],
               if (!is.null(agd[[".study"]])) {
                 paste0(", study ", agd[[".study"]][rows])
               }, ")"), collapse = ", ")
}
