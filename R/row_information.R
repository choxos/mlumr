# What an aggregate row can tell about a slope beyond its mean: the spread
# of a covariate within the row, which rows that match their variance read,
# the differing covariate distributions of rows of one intercept, and the
# follow-up times of binary rows paired with counts. Read by the
# identification checks and by the checks of the two-parameter binomial.

#' Which covariates vary within each aggregate row
#'
#' A covariate varies within a row when the row's integration points differ
#' in it. Before [add_integration()] a row given as strata reads its table,
#' and for the others the declared distribution decides: it cannot vary when
#' its SD is 0, or when the covariate is binary (`cov_types` in [set_agd()])
#' with a mean of 0 or 1; otherwise it can.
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
  out <- matrix(out, nrow(agd), length(covs), dimnames = list(NULL, covs))
  # A row of a binary table holds one level of its covariate. A row on the
  # levels of a categorical group fixes the indicators of the levels it
  # does not hold, and every indicator when it holds one level.
  for (k in .subgroup_rows(agd)) {
    iv <- .subgroup_interval(agd[[".subgroup"]][[k]])
    fixed <- .categorical_row_fixed(iv, agd, data)
    if (!is.null(fixed)) {
      out[k, intersect(fixed, covs)] <- FALSE
    } else if (iv$equality) {
      out[k, iv$cov] <- FALSE
    }
  }
  st <- data$agd$strata
  for (k in unique(st$.row)) {
    out[k, ] <- vapply(covs, function(cv) {
      v <- st[[cv]][st$.row == k]
      any(v != v[1L])
    }, logical(1))
  }
  out
}

#' One key per aggregate row from its declared distribution
#'
#' Rows with equal declared means and SDs get the same integration points
#' from [add_integration()], so before there are points the declared
#' summaries stand for the point set (`.agd_grid_keys()`); a row given as
#' strata adds its strata (`.strata_keys()`).
#' @noRd
.agd_declared_keys <- function(data) {
  agd <- data$agd$data
  if (is.null(agd)) return(character(0))
  cols <- intersect(paste0(rep(data$covariates, each = 2L), c("_mean", "_sd")),
                    names(agd))
  if (!length(cols)) return(rep("", nrow(agd)))
  vals <- vapply(cols, function(cl) sprintf("%.17g", as.numeric(agd[[cl]]) + 0),
                 character(nrow(agd)))
  # Rows of one table share their arm's summaries; their conditions differ.
  paste0(apply(matrix(vals, nrow(agd)), 1L, paste, collapse = "\r"),
         .strata_keys(data), agd[[".subgroup"]] %||% "")
}

#' One key per aggregate row from its declared law, as the likelihood reads it
#'
#' The declared counterpart of `.agd_row_keys()`: the declared summaries,
#' strata and subgroup condition of `.agd_declared_keys()`, and for binary
#' rows paired with counts the follow-up time of a row whose covariates can
#' vary, so that rows whose likelihoods differ before [add_integration()]
#' get different keys, as they do after it.
#' @noRd
.agd_declared_row_keys <- function(data, covs = data$covariates) {
  key <- .agd_declared_keys(data)
  t <- data$agd$data[[".follow_up"]]
  if (!.agd_rows_timed(data) || is.null(t)) return(key)
  vary <- apply(.agd_row_spread(data, NULL)[, covs, drop = FALSE], 1L, any)
  ifelse(vary, paste(key, sprintf("%.17g", as.numeric(t)), sep = "\r\r"),
         key)
}

#' Aggregate rows that may inform a slope beyond their means
#'
#' Called for the aggregate rows of a slope parameter's groups. A row that
#' matches its variance (`.agd_rows_match_variance()`) may inform the slope
#' when its covariate varies within the row, and through follow-up times as
#' below when it is a binary row paired with counts. Every other row reads
#' its mean
#' outcome over its points, which is not a function of the mean covariate
#' alone when the covariate varies over the points, so rows of one intercept
#' may inform the slope together in two ways:
#' * their covariate distributions differ (their point sets differ, or the
#'   intercept also has patients), as with a row that fixes the intercept
#'   and a row whose spread then reads the slope;
#' * binary rows paired with counts at different follow-up times over which
#'   the covariate varies (`1 - mean(exp(-t * rate))` is a different function
#'   of the intercept and the slope at each `t`).
#' A contrast between rows of one intercept belongs to every row that enters
#' it, whichever study holds the row. Before [add_integration()] the declared
#' distributions say whether the covariate can vary within a row
#' (`.agd_row_spread()`) and whether two rows have the same points
#' (`.agd_declared_keys()`), for rows read at one follow-up time as for
#' binary rows paired with counts: the slope is aliased before there are
#' points only when it is for every distribution the summaries allow.
#' @param x_int Integration points `[n_agd_rows, n_int, n_cov]`, or `NULL`
#'   for the declared distributions.
#' A reconstructed survival arm reads the whole law of the linear predictor
#' over its points, so it may inform the slope when the covariate varies
#' over them, whatever the other arms of its intercept (`curves`).
#' @return A function of a parameter number giving a list of aggregate row
#'   numbers: `variances`, `distributions`, `times`, `curves` and `shapes`
#'   (empty here; ordered rows fill it, `.ordered_slope_rule()`).
#' @noRd
.agd_rows_beyond_means <- function(data, layout,
                                   x_int = data$integration_points) {
  points <- length(dim(x_int)) == 3L
  likelihood <- .agd_row_likelihood(data, layout$agd_likelihood)
  # A reconstructed curve reads the whole law of the linear predictor over
  # its arm's points, so its arms take the place of rows matching their
  # variance, as curve shapes.
  curve <- identical(likelihood, "survival")
  variance <- .agd_rows_match_variance(likelihood) || curve
  # Binary rows paired with counts, whether or not they match their variance.
  timed <- .agd_rows_timed(data)
  # Before there are points the declared distributions stand for them, for
  # rows read at one time as for binary rows paired with counts.
  differ <- !variance
  spread <- .agd_row_spread(data, if (points) x_int)
  key <- if (points) {
    .agd_grid_keys(x_int, .grid_counts(data, x_int))
  } else {
    .agd_declared_keys(data)
  }
  t <- data$agd$data[[".follow_up"]]
  mu <- layout$mu_agd
  map <- layout$slope_map
  function(p) {
    groups <- which(apply(map == p, 1L, any))
    j <- which(apply(map == p, 2L, any))
    rows <- which(layout$slope_of_mu[mu] %in% groups)
    out <- list(variances = integer(0), distributions = integer(0),
                times = integer(0), curves = integer(0), shapes = integer(0))
    if (curve) {
      out$curves <- rows[spread[rows, j]]
    } else if (variance) {
      out$variances <- rows[spread[rows, j]]
    }
    for (a in unique(mu[rows])) {
      r <- rows[mu[rows] == a]
      vary <- r[spread[r, j]]
      if (!length(vary)) next
      if (differ && (a %in% layout$mu_ipd || length(unique(key[r])) > 1L)) {
        out$distributions <- c(out$distributions, r)
      }
      if (timed && length(unique(t[vary])) > 1L) {
        out$times <- c(out$times, vary)
      }
    }
    out
  }
}

#' Is a slope aliased before there are integration points?
#'
#' Called for a slope the declared row means do not identify. It is aliased
#' when no aggregate row may inform it beyond its mean
#' (`.agd_rows_beyond_means()` on the declared distributions), which is the
#' verdict the points give when they realize the declared spread.
#' @return A function of a parameter number, `TRUE` when it is aliased.
#' @noRd
.declared_alias_test <- function(data, layout) {
  beyond <- .agd_rows_beyond_means(data, layout, NULL)
  function(p) !length(unlist(beyond(p)))
}

#' Aggregate rows whose counts meet a condition and whose event
#' probabilities can differ
#' @param keep A function of the converted counts `n` and `r`.
#' @noRd
.binomial2_rows_that_vary <- function(data, keep) {
  agd <- data$agd$data
  if (is.null(agd)) return(integer(0))
  n <- .as_count_integer(agd[[".n"]])
  r <- .as_count_integer(agd[[".r"]])
  vary <- apply(.agd_row_spread(data), 1L, any)
  which(keep(n, r) & vary)
}

#' Name aggregate rows by number, treatment and study
#' @noRd
.binomial2_row_names <- function(data, rows) {
  agd <- data$agd$data
  paste(paste0("row ", .agd_row_text(agd, rows), " (treatment ",
               agd[[".trt"]][rows],
               if (!is.null(agd[[".study"]])) {
                 paste0(", study ", agd[[".study"]][rows])
               }, ")"), collapse = ", ")
}
