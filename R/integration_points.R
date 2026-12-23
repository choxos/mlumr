# The construction of the integration points ------------------------------------
#
# Two constructions. `"ranked"` (the default): one complete Sobol block of
# `n_int` points, the origin included, each coordinate moved to the center
# of its bin; the generator's dimensions are assigned to the covariates in
# a fixed order of their names; after the Gaussian copula every column takes
# the quantile of its margin at `(r - 1/2) / n_int`, `r` the rank of the
# point in its correlated latent column. `"legacy"`: the construction of
# release 0.2.2, the generator's points as they come (the origin left out),
# dimensions in the order of the data's covariates, no ranks.


#' The constructions `add_integration()` takes
#' @noRd
.integration_constructions <- c("ranked", "legacy")


#' Check the `construction` argument
#' @noRd
.check_construction <- function(construction) {
  .copula_choice(construction, .integration_constructions, "construction")
}


#' The construction a stored specification was built under
#'
#' A specification stored before the construction was recorded (by release
#' 0.2.2 or by a development version before the ranked construction) was
#' built by the legacy construction.
#' @param specs `data$integration_specs`, or `NULL`.
#' @noRd
.spec_construction <- function(specs) {
  specs$construction$method %||% "legacy"
}


#' The record of a construction kept in the stored specification
#'
#' `method` (`"ranked"` or `"legacy"`), `version` (an integer that a later
#' change of either construction increments), `order` (the covariates in
#' the order the generator's dimensions are assigned to them), `generator`
#' and `scramble` (`NULL`: no scramble).
#' @noRd
.construction_record <- function(construction, covs) {
  ranked <- identical(construction, "ranked")
  list(method = construction, version = 1L,
       order = if (ranked) .canonical_order(covs) else covs,
       generator = if (ranked) {
         "Sobol (randtoolbox), points 0 to n_int - 1, bin centers"
       } else {
         "Sobol (randtoolbox), points 1 to n_int"
       },
       scramble = NULL)
}


#' The covariates in the order the generator's dimensions are assigned to
#'
#' Sorted by name in the C locale (radix order), so that the points of a
#' data set do not depend on the order its covariates were listed in, nor on
#' the locale.
#' @noRd
.canonical_order <- function(covs) {
  covs[order(covs, method = "radix")]
}


#' The Sobol block of a construction
#'
#' `n_int` points by one column per covariate of `covs`, columns in the
#' order of `covs`. Under `"ranked"`: the points 0 to `n_int - 1` of the
#' sequence (the origin included); dimension `k` of the generator goes to
#' the `k`-th covariate of `.canonical_order(covs)`; each coordinate is
#' moved to the center of its bin of width `2^-m`, `2^m` the least power of
#' two at or above `n_int`. For a power of two that bin is `1 / n_int` and
#' each column holds every center `(i - 1/2) / n_int` once; for another
#' `n_int` the first `n_int` points of the block of `2^m` hold distinct
#' centers in each column, so no column has ties. Under `"legacy"`: the
#' points 1 to `n_int`, dimensions in the order of `covs`.
#' @noRd
.sobol_block <- function(n_int, covs, construction) {
  d <- length(covs)
  if (identical(construction, "legacy")) {
    return(matrix(randtoolbox::sobol(n = n_int, dim = d), n_int, d))
  }
  raw <- matrix(0, n_int, d)
  if (n_int > 1L) {
    raw[-1L, ] <- matrix(randtoolbox::sobol(n = n_int - 1L, dim = d),
                         n_int - 1L, d)
  }
  m <- 2^ceiling(log2(n_int))
  s <- (floor(raw * m) + 0.5) / m
  s[, match(covs, .canonical_order(covs)), drop = FALSE]
}


#' Midpoint ranks of the columns of a matrix
#'
#' Column by column, `(r - 1/2) / n` with `r` the rank of the entry, ties
#' broken by row (the point's index).
#' @noRd
.midpoint_ranks <- function(z) {
  n <- nrow(z)
  out <- apply(z, 2L, function(v) (rank(v, ties.method = "first") - 0.5) / n)
  matrix(out, n, ncol(z), dimnames = dimnames(z))
}


#' Generate correlated uniform quasi-Monte Carlo points
#'
#' Sobol points pushed through a Gaussian copula: normal scores, multiplied
#' by the Cholesky factor of `copula_cor`, mapped back to uniforms. Under
#' `"ranked"` the scores are formed in the order of `.canonical_order()`
#' (the matrix reordered before its factor is taken, the columns restored
#' afterward), and each column's uniforms are the midpoint ranks of its
#' latent scores, so every margin is read at `(r - 1/2) / n_int` and only the
#' pairing of the columns comes from the copula. Under `"legacy"` the three
#' steps are the inverse Rosenblatt transform of release 0.2.2.
#' @param covs The covariates, in the order of the columns of `copula_cor`.
#' @noRd
.generate_copula_uniforms <- function(n_int, n_cov, copula_cor, covs = NULL,
                                      construction = "legacy") {
  covs <- covs %||% paste0("v", seq_len(n_cov))
  s <- .sobol_block(n_int, covs, construction)
  if (identical(construction, "legacy")) {
    if (n_cov == 1L) return(s)
    return(stats::pnorm(stats::qnorm(s) %*% chol(copula_cor)))
  }
  if (n_cov == 1L) return(.midpoint_ranks(s))
  canon <- match(.canonical_order(covs), covs)
  z <- stats::qnorm(s[, canon, drop = FALSE]) %*%
    chol(copula_cor[canon, canon, drop = FALSE])
  .midpoint_ranks(z[, match(seq_len(n_cov), canon), drop = FALSE])
}


#' The conditional points of a construction in canonical order
#'
#' The conditional constructions (a row of a subgroup table, the cells of a
#' joint arm) index the Sobol columns and the copula by position. Under
#' `"ranked"` they work in `.canonical_order()`: this gives the permutation
#' to that order and back.
#' @return A list: `to` (positions of the canonical order in `covs`) and
#'   `back` (positions of `covs` in the canonical order), the identity under
#'   `"legacy"`.
#' @noRd
.construction_order <- function(covs, construction) {
  if (identical(construction, "legacy")) {
    id <- seq_along(covs)
    return(list(to = id, back = id))
  }
  to <- match(.canonical_order(covs), covs)
  list(to = to, back = match(seq_along(covs), to))
}


# Default resolution -------------------------------------------------------------

#' The default number of integration points of a family
#'
#' 256 for binomial, normal and count data; 64 for survival data, whose
#' likelihood costs most per point.
#' @param family A family name (`"binomial"`, `"normal"`, `"poisson"`,
#'   `"negbinomial"`, `"survival"`), or several, when the default is that of
#'   survival data if any is survival.
#' @noRd
.default_n_int <- function(family) {
  if (any(family %in% "survival")) 64L else 256L
}


#' The default number of integration points of a data set
#'
#' Read from both families the data hold, the patient-level side's and the
#' aggregate side's (they differ only in the pairs combine_data() allows,
#' none of which involves survival data). Imputations share their families.
#' @noRd
.data_default_n_int <- function(data) {
  if (inherits(data, "mlumr_mi_data")) data <- data$imputations[[1L]]
  .default_n_int(c(data$family, data$agd$family) %||% "binomial")
}


# Stored distributions ----------------------------------------------------------

#' A distribution specification with values in place of its environment
#'
#' `distr()` keeps its arguments unevaluated with the environment it was
#' called from. The stored specification keeps no environment: an argument
#' that reads no column of the aggregate data, by name or through a call such
#' as `get()`, is replaced by its value; an
#' argument that reads a column keeps its expression, and every other name
#' it reads that has a binding where `distr()` was called is kept by value,
#' in place of the environment (a binding that holds `NULL` included), unless
#' it is bound in the base package to the same object. A function is kept as
#' it is, with its own environment; a function of a package other than base
#' is kept too, and serialized as a reference to its namespace, so that it
#' resolves in a session where that package is not attached. A promise or
#' an active binding is read once, when the data are integrated, and its
#' value is kept. A name that is also a column of the aggregate data is not
#' captured: the row's column is read first, as before. The values are held
#' in `envir` as a list of
#' class `"mlumr_distr_values"`, which `eval_distr()` and `eval_distr_arg()`
#' read beside the aggregate row. A specification already stored is
#' returned unchanged.
#' @param d A `distr()` object.
#' @param columns The columns of the aggregate data.
#' @noRd
.store_distr <- function(d, columns) {
  if (!is.environment(d$envir)) return(d)
  env <- d$envir
  values <- list()
  for (a in seq_along(d$args)) {
    expr <- d$args[[a]]
    if (!is.language(expr)) next
    if (!any(all.vars(expr) %in% columns)) {
      value <- .eval_without_columns(expr, env, columns)
      if (!is.null(value)) {
        d$args[a] <- value
        next
      }
    }
    for (nm in setdiff(all.names(expr), c(columns, names(values)))) {
      # A name with no binding is left to fail on evaluation, as before; a
      # binding that holds NULL is a value like any other.
      if (!exists(nm, envir = env)) next
      v <- get(nm, envir = env)
      # Base R is there in every session; anything else is kept by value.
      if (exists(nm, envir = baseenv(), inherits = FALSE) &&
            identical(v, get(nm, envir = baseenv(), inherits = FALSE))) {
        next
      }
      values[nm] <- list(v)
    }
  }
  d$envir <- structure(values, class = "mlumr_distr_values")
  d
}


#' Evaluate an expression that names no column, or find that it reads one
#'
#' `get("x_mean")` reads the row's column where the names in the expression
#' do not show it. It is evaluated with every column bound to a signal, so
#' reading one ends the evaluation.
#' @return A list holding the value, or `NULL` where a column was read.
#' @noRd
.eval_without_columns <- function(expr, env, columns) {
  if (!is.call(expr)) return(list(eval(expr, envir = env)))
  mask <- new.env(parent = env)
  # A name of the expression that is a column here is that of a function.
  for (column in setdiff(columns, all.names(expr))) {
    makeActiveBinding(column, function() {
      stop(structure(class = c("mlumr_column_read", "condition"),
                     list(message = "a column was read", call = NULL)))
    }, mask)
  }
  tryCatch(list(eval(expr, envir = mask)),
           mlumr_column_read = function(cond) NULL)
}


#' `.store_distr()` over a named list of specifications
#' @noRd
.store_distrs <- function(ds, columns) {
  if (is.null(ds)) return(ds)
  out <- lapply(ds, .store_distr, columns = columns)
  names(out) <- names(ds)
  out
}


# Rebuilding at another resolution ----------------------------------------------

#' Rebuild a data set's integration points at another number of points
#'
#' Under the stored construction, mapping and latent matrices: the points
#' `add_integration()` would have drawn at `n_int`. For a later check of a
#' fit's resolution, which reweights its draws on a finer grid.
#' @param data An `mlumr_data` object with `integration_specs`.
#' @param n_int The number of points.
#' @return `data` with the points (and the cells of any joint arm) rebuilt,
#'   `n_int` and the stored specification's `n_int` set to `n_int`.
#' @noRd
.integration_at_n_int <- function(data, n_int) {
  .regenerate_integration(data, n_int = as.integer(n_int))$data
}
