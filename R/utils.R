# Null-coalescing operator (available in base R >= 4.4.0, but we support >= 4.1.0)
`%||%` <- function(x, y) if (is.null(x)) y else x

# Smallest strictly positive value the Stan models accept for an exposure or
# an aggregate standard error. Their data blocks declare `<lower=1e-12>`, so
# the R validators use the same number and reject it by column name.
.mlumr_min_positive <- 1e-12


#' Specify a marginal distribution
#'
#' Used to specify marginal distributions for covariates when adding integration
#' points. Wraps an inverse CDF (quantile) function with its parameters.
#'
#' @param qfun Inverse CDF function (e.g., `qnorm`, `qbern`)
#' @param ... Parameters of the distribution, can reference column names in AgD
#'
#' @details
#' Each `distr()` call describes one covariate's margin, and
#' [add_integration()] draws every covariate from its own margin, related to
#' the others only through the Gaussian copula's correlation. Margins
#' declared separately therefore carry no joint constraint: the indicator
#' columns of one categorical variable declared by separate `distr()` calls
#' can be 1 together at a point, which no patient can be, and the share of
#' points in the reference level need not match the declared proportions.
#' Declare such indicators as one group with [categorical()], which draws
#' one level per point. A column that is a function of another (`x^2`
#' beside `x`) is not kept equal to that function. See the details of
#' [add_integration()].
#'
#' The arguments are kept unevaluated, with the environment `distr()` was
#' called from. [add_integration()] stores each specification without that
#' environment: an argument that reads no column of the aggregate data is
#' stored as its value, and an argument that reads a column keeps its
#' expression with the values of the other names it reads. The points
#' rebuilt from the stored specification (as [integration_sensitivity()]
#' does) and [compare_populations()] read those values, so they do not
#' depend on objects outside the data. A function passed as a quantile
#' function or named in an argument is stored as it is, with whatever its
#' own environment holds.
#'
#' A quantile function of this package or of stats is recognized as the
#' function it is, whatever name it is written by. The margin of any other
#' function is classed by its values: binary on 0 and 1, discrete on other
#' separate values (whole or not), and otherwise continuous, which includes
#' a margin with both an atom and a continuous part.
#'
#' @return A list with class `"mlumr_distr"` containing the distribution specification
#' @export
#'
#' @examples
#' # Normal distribution
#' distr(qnorm, mean = 0, sd = 1)
#'
#' # Bernoulli distribution with probability 0.3
#' distr(qbern, prob = 0.3)
distr <- function(qfun, ...) {
  qfun_resolved <- match.fun(qfun)
  qfun_name <- .qfun_name(qfun_resolved, substitute(qfun))

  # Capture arguments as unevaluated expressions
  args <- as.list(match.call(expand.dots = FALSE))[["..."]]
  # Name positional arguments now: everything downstream reads them by name.
  args <- .name_distr_args(args, qfun_resolved, qfun_name)

  if (!"p" %in% names(formals(qfun_resolved))) {
    stop("`qfun` should be an inverse CDF function with a formal argument `p`",
         call. = FALSE)
  }

  d <- list(
    qfun = qfun_resolved,
    args = args,
    # Where the specification was written, so its arguments can see the
    # variables in scope there as well as the aggregate row.
    envir = parent.frame(),
    qfun_name = qfun_name
  )

  class(d) <- "mlumr_distr"
  d
}

# Quantile functions whose class is known, by name. A concentrated
# logit-normal evaluates to 1 on the probe grid of get_distribution_type(),
# so it has to be listed rather than probed; the level code of a categorical
# group (`.qcategorical()`) is an integer score on 0, ..., K - 1, and probing
# it could read a rare top level as binary.
.known_qfuns <- list(
  continuous = c("qbeta", "qcauchy", "qchisq", "qexp", "qf", "qgamma",
                 "qgent", "qlogt", "qlnorm", "qlogitnorm", "qnorm", "qt",
                 "qunif", "qweibull"),
  discrete = c("qcategorical", "qgeom", "qnbinom", "qpois"),
  binary = "qbern",
  size = "qbinom"
)

#' The name a quantile function is classified and printed by
#'
#' Several readers decide by the name, that `"qnorm"` is a Gaussian margin
#' for one. So a known name stands for the function of that name in this
#' package or in stats, however it was written in the call, and for no other:
#' a function that only shares it is marked. Any other function is named by
#' the first line of its expression.
#' @param f The function; `expr` the expression it was given as.
#' @return One string.
#' @noRd
.qfun_name <- function(f, expr) {
  for (name in unlist(.known_qfuns, use.names = FALSE)) {
    for (home in list(topenv(), asNamespace("stats"))) {
      if (identical(f, get0(name, envir = home, mode = "function",
                            inherits = FALSE))) {
        return(name)
      }
    }
  }
  if (is.call(expr) && is.name(expr[[1L]]) &&
        as.character(expr[[1L]]) %in% c("::", ":::")) {
    expr <- expr[[3L]]
  }
  label <- deparse(expr, nlines = 1L)[[1L]]
  if (label %in% unlist(.known_qfuns)) {
    label <- paste(label, "(user-defined)")
  }
  label
}

#' Evaluate a mlumr_distr object with data context
#'
#' @param d A `mlumr_distr` object
#' @param p Vector of probabilities
#' @param data A named list or data frame to evaluate expressions in
#' @return Numeric vector of quantiles
#' @noRd
eval_distr <- function(d, p, data = list()) {
  # By position: unnamed arguments are passed through in order.
  nms <- names(d$args)
  if (is.null(nms)) {
    nms <- rep("", length(d$args))
  }
  enc <- if (is.environment(d$envir)) d$envir else parent.frame(2)
  # A stored specification holds values in place of its environment.
  stored <- inherits(d$envir, "mlumr_distr_values")
  scope <- if (stored) .distr_values_scope(data, d$envir) else data
  if (stored) enc <- baseenv()
  vals <- lapply(seq_along(d$args), function(i) {
    label <- if (nzchar(nms[[i]])) nms[[i]] else paste0("[[", i, "]]")
    tryCatch(
      eval(d$args[[i]], envir = scope, enclos = enc),
      error = function(e) {
        stop(sprintf(
          "Error evaluating distribution argument '%s': %s\nAvailable data columns: %s",
          label, e$message, paste(names(data), collapse = ", ")
        ), call. = FALSE)
      }
    )
  })
  names(vals) <- nms
  do.call(d$qfun, c(list(p = p), vals))
}


#' Summarize a single draw vector into mean, sd and quantiles
#'
#' Internal helper. Centralizes the (mean, sd, quantile) triplet used by
#' [predict.mlumr_fit()], [marginal_effects()], [conditional_effects()] and
#' [conditional_predict()] so that any later change to the canonical posterior
#' summary only needs to happen in one place.
#'
#' @param x Numeric vector of posterior draws.
#' @param probs Quantile probabilities.
#' @param warn Whether to report dropped draws. Callers that summarize many
#'   vectors set this to `FALSE` and report once over the whole set instead.
#' @return Named numeric vector: `c(mean, sd, <named quantiles>)`.
#' @noRd
.summarize_draw_vector <- function(x, probs, warn = TRUE) {
  if (warn) {
    .warn_dropped_draws(x)
  }
  # Package names for the quantiles: R's `format()` names differ from the
  # names the lookups build for a non-round probability.
  c(mean = mean(x, na.rm = TRUE),
    sd   = stats::sd(x, na.rm = TRUE),
    stats::setNames(
      stats::quantile(x, probs = probs, na.rm = TRUE, names = FALSE),
      .quantile_names(probs)
    ))
}

#' Summarize a draws matrix column-wise into a tidy data frame
#'
#' Applies `.summarize_draw_vector()` across columns of `draws` and renames
#' the quantile columns to `qNN` form (e.g., `q2.5`, `q50`, `q97.5`).
#'
#' @param draws A numeric matrix or data frame of posterior draws (one column
#'   per quantity, one row per draw).
#' @param probs Quantile probabilities.
#' @param warn Whether to report dropped draws. Set `FALSE` where a missing
#'   draw is an expected outcome with a diagnostic of its own.
#' @return Data frame with columns `mean`, `sd` and one `qNN` column per
#'   element of `probs`.
#' @noRd
.summarize_draw_matrix <- function(draws, probs, warn = TRUE) {
  if (warn) {
    .warn_dropped_draws(draws)
  }
  summary_mat <- t(apply(draws, 2, .summarize_draw_vector, probs = probs,
                         warn = FALSE))
  summary_df <- as.data.frame(summary_mat)
  colnames(summary_df) <- c("mean", "sd", .quantile_names(probs))
  summary_df
}


#' Report posterior draws dropped from a summary
#'
#' `.summarize_draw_vector()` drops NA and NaN draws with `na.rm = TRUE`, so a
#' summary built on part of the chain would otherwise read like one built on
#' all of it. An infinite draw propagates into the mean and is not counted.
#'
#' @param draws Numeric vector, matrix or data frame of posterior draws.
#' @return `TRUE` if a warning was issued, `FALSE` otherwise, invisibly.
#' @noRd
.warn_dropped_draws <- function(draws) {
  m <- if (is.matrix(draws)) draws else as.matrix(draws)
  if (nrow(m) == 0L || ncol(m) == 0L) {
    return(invisible(FALSE))
  }
  dropped <- colSums(is.na(m))
  if (!any(dropped > 0L)) {
    return(invisible(FALSE))
  }
  n <- nrow(m)
  msg <- if (ncol(m) == 1L) {
    fmt <- paste0("%d of %d posterior draws are NA or NaN and were dropped ",
                  "from the summary, which therefore describes the remaining ",
                  "%d.")
    sprintf(fmt, dropped[[1]], n, n - dropped[[1]])
  } else {
    fmt <- paste0("%d of %d summarized quantities have NA or NaN draws, which ",
                  "were dropped from their summaries; the worst loses %d of ",
                  "%d draws. Those summaries describe the remaining draws ",
                  "only.")
    sprintf(fmt, sum(dropped > 0L), ncol(m), max(dropped), n)
  }
  warning(msg, call. = FALSE)
  invisible(TRUE)
}

#' Validate an mlumr_data object
#' @noRd
.validate_mlumr_data_object <- function(data) {
  if (inherits(data, c("mlumr_mi_data", "mlumr_mi_ipd"))) {
    what <- .caller_name()
    .refuse_imputed(data, what)
  }
  if (!inherits(data, "mlumr_data")) {
    stop("`data` must be created with combine_data().", call. = FALSE)
  }
  invisible(TRUE)
}


#' Validate a single TRUE or FALSE
#' @noRd
.validate_flag <- function(x, name) {
  if (!is.logical(x) || length(x) != 1L || is.na(x)) {
    stop(sprintf("`%s` must be TRUE or FALSE.", name), call. = FALSE)
  }
  x
}


# The `optimization` argument of mlumr() as one of its four values. A logical
# keeps the meaning it had in 0.2.1, where the argument was logical and the
# predictor reuse the only optimization.
.resolve_optimization <- function(x) {
  choices <- c("all", "reuse", "tieagg", "none")
  if (length(x) == 1L && !is.na(x)) {
    if (is.logical(x)) return(if (x) "reuse" else "none")
    if (is.character(x) && x %in% choices) return(x)
  }
  stop("`optimization` must be one of \"all\", \"reuse\", \"tieagg\" or ",
       "\"none\".", call. = FALSE)
}


#' Convert a confidence level to a two-sided normal critical value
#' @noRd
.z_from_conf_level <- function(conf_level) {
  if (!is.numeric(conf_level) || length(conf_level) != 1L ||
        !is.finite(conf_level) || conf_level <= 0 || conf_level >= 1) {
    stop("`conf_level` must be a single finite number between 0 and 1.",
         call. = FALSE)
  }
  stats::qnorm(1 - (1 - conf_level) / 2)
}


#' Interval for a standardized risk
#'
#' Formed on the logit of the risk `p`, whose delta-method standard error is
#' `se / (p (1 - p))`, so the limits stay inside (0, 1); with no variance the
#' interval is `p` itself. A risk of exactly 0 or 1 has no logit and gets the
#' Wald interval bounded to [0, 1], or none with no variance. A missing or
#' infinite `p`, `se` or `k` gives no interval.
#' @param p The risk.
#' @param se Its standard error on the risk scale.
#' @param k The reference quantile: normal for one fit, t for a pooled one.
#' @noRd
.risk_interval <- function(p, se, k) {
  none <- list(lower = NA_real_, upper = NA_real_)
  if (!all(is.finite(c(p, se, k)))) return(none)
  if (p > 0 && p < 1) {
    if (se == 0) return(list(lower = p, upper = p))
    half <- k * se / (p * (1 - p))
    eta <- stats::qlogis(p)
    return(list(lower = stats::plogis(eta - half),
                upper = stats::plogis(eta + half)))
  }
  if (se == 0) return(none)
  list(lower = max(0, p - k * se), upper = min(1, p + k * se))
}


#' Truncate tiny negative variance estimates caused by numerical noise
#' @noRd
.nonnegative_variance <- function(x, name = "variance", tol = 1e-10) {
  .validate_numeric_vector(x, name)
  if (any(!is.finite(x))) {
    stop(sprintf("`%s` must be finite.", name), call. = FALSE)
  }
  if (any(x < -tol)) {
    stop(sprintf("`%s` must be non-negative.", name), call. = FALSE)
  }
  pmax(x, 0)
}


#' Square root of a variance estimate with numerical guarding
#' @noRd
.sqrt_variance <- function(x, name = "variance", tol = 1e-10) {
  sqrt(.nonnegative_variance(x, name, tol))
}


# -----------------------------------------------------------------------------
# Bernoulli wrappers (qbern / pbern / dbern)
#
# One-line wrappers around stats::qbinom/pbinom/dbinom with size = 1, as in
# multinma (Phillippo et al., GPL-3, R/integration.R), so `qbern` works in
# `distr()` without multinma attached.
# -----------------------------------------------------------------------------

#' Bernoulli quantile function
#'
#' @param p Vector of probabilities
#' @param prob Success probability
#' @param lower.tail Logical; if TRUE, probabilities are P(X <= x)
#' @param log.p Logical; if TRUE, probabilities are given as log(p)
#'
#' @return Integer vector of 0s and 1s
#' @export
qbern <- function(p, prob, lower.tail = TRUE, log.p = FALSE) {
  qbinom(p, size = 1, prob = prob, lower.tail = lower.tail, log.p = log.p)
}

#' Bernoulli CDF
#'
#' @param q Vector of quantiles
#' @param prob Success probability
#' @param lower.tail Logical
#' @param log.p Logical
#'
#' @return Numeric vector
#' @export
pbern <- function(q, prob, lower.tail = TRUE, log.p = FALSE) {
  pbinom(q, size = 1, prob = prob, lower.tail = lower.tail, log.p = log.p)
}

#' Bernoulli PMF
#'
#' @param x Vector of values
#' @param prob Success probability
#' @param log Logical; if TRUE, return log-density
#'
#' @return Numeric vector
#' @export
dbern <- function(x, prob, log = FALSE) {
  dbinom(x, size = 1, prob = prob, log = log)
}

#' Get distribution type (continuous, discrete, or binary)
#' @param ... distr() objects
#' @param data Sample data for evaluation
#' @return Named character vector
#' @noRd
get_distribution_type <- function(..., data = list()) {
  ds <- list(...)
  dnames <- names(ds)

  out <- vector("character", length = length(ds))
  names(out) <- dnames

  for (i in seq_along(ds)) {
    di <- ds[[i]]
    if (di$qfun_name %in% .known_qfuns$continuous) {
      out[i] <- "continuous"
    } else if (di$qfun_name %in% .known_qfuns$discrete) {
      out[i] <- "discrete"
    } else if (di$qfun_name %in% .known_qfuns$binary) {
      out[i] <- "binary"
    } else if (di$qfun_name == "qbinom" && !is.null(di$args[["size"]])) {
      # Evaluated in the specification's own scope, like every other argument.
      # A function named qbinom with no `size` is probed below: a missing size
      # is not a size of 1.
      size_val <- eval_distr_arg(di$args[["size"]], data, di$envir)
      out[i] <- if (all(size_val == 1)) "binary" else "discrete"
    } else {
      out[i] <- .probed_type(di, data)
    }
  }

  out
}

#' Evaluate a single mlumr_distr argument expression
#' @param expr An unevaluated expression
#' @param data Data context
#' @param enclos The environment the specification was written in, from
#'   `distr()`, or the values a stored specification keeps in its place
#'   (`.store_distr()`); anything else falls back to the caller's frame, as
#'   before.
#' @return Evaluated value
#' @noRd
eval_distr_arg <- function(expr, data, enclos = NULL) {
  if (inherits(enclos, "mlumr_distr_values")) {
    return(eval(expr, envir = .distr_values_scope(data, enclos),
                enclos = baseenv()))
  }
  if (!is.environment(enclos)) enclos <- parent.frame(2)
  eval(expr, envir = data, enclos = enclos)
}

#' The scope of a stored specification's arguments: the aggregate row, and
#' the values kept in place of the environment for the names the row does
#' not hold (`.store_distr()`)
#' @noRd
.distr_values_scope <- function(data, values) {
  data <- as.list(data)
  values <- unclass(values)
  c(data, values[setdiff(names(values), names(data))])
}

#' The probabilities at which an unknown quantile function is probed
#' @noRd
.probe_points <- function() {
  sort(c(stats::pnorm(seq(-7, 7, length.out = 99L)), 1:99 / 100))
}

#' @noRd
.whole_numbers <- function(x) {
  all(abs(x - round(x)) < .Machine$double.eps^0.5)
}

#' The class of a margin whose quantile function is not a known one
#'
#' Read from its values, at each row of `data` alone, since a vector of
#' parameters would be recycled along the probabilities. The probabilities
#' reach 1e-12 of either end, so a rare level is seen. Whole numbers are
#' levels: `"binary"` for 0 and 1, else `"discrete"`. Other values are
#' levels when the quantile function is a step function that
#' [.distr_levels()] resolves, as for a covariate on 0 and 0.5. A margin with
#' an atom and a continuous part is `"continuous"`. A row in which the margin
#' has one value decides only when every row has one.
#' @noRd
.probed_type <- function(d, data) {
  rows <- if (is.data.frame(data) && nrow(data) > 1L) {
    split(data, seq_len(nrow(data)))
  } else {
    list(data)
  }
  read <- vapply(rows, function(row) {
    x <- eval_distr(d, .probe_points(), row)
    x <- x[is.finite(x)]
    if (!length(x)) return(c("continuous", "constant"))
    type <- if (.whole_numbers(x)) {
      if (all(round(x) %in% 0:1)) "binary" else "discrete"
    } else if (all(x == x[[1L]])) {
      "continuous"
    } else {
      steps <- tryCatch(length(.distr_levels(d, row)$support) > 1L,
                        error = function(e) FALSE)
      if (steps) "discrete" else "continuous"
    }
    c(type, if (all(x == x[[1L]])) "constant" else "varies")
  }, character(2))
  type <- read[1L, ]
  if (any(read[2L, ] == "varies")) type <- type[read[2L, ] == "varies"]
  if (any(type == "continuous")) {
    "continuous"
  } else if (any(type == "discrete")) {
    "discrete"
  } else {
    "binary"
  }
}

#' Convert Spearman correlations to Gaussian copula correlations
#'
#' The map of `cor_mapping = "legacy"`. Under `cor_mapping = "exact"` a pair
#' with a binary or discrete member is inverted at its source margins instead
#' (`.exact_copula()`), and only the continuous closed form below is shared.
#' Applies theoretical relationships between Spearman's rho and the
#' Gaussian copula parameter (Kurowicka & Cooke, 2006; Lebrun & Dutfoy, 2009):
#'   - Continuous-continuous: rho_copula = 2 * sin(pi * rho_S / 6) (exact)
#'   - Binary-binary: rho_copula = sin(pi * rho_S / 2) (heuristic; the exact
#'     relationship depends on marginal prevalences, not accounted for here)
#'   - Continuous-binary: rho_copula = sqrt(2) * sin(pi * rho_S / (2*sqrt(3)))
#'     (heuristic)
#'
#' @param X Correlation matrix (Spearman)
#' @param types Character vector of distribution types
#' @return Adjusted correlation matrix for Gaussian copula
#' @noRd
cor_adjust_spearman <- function(X, types) {
  if (length(types) != nrow(X)) {
    stop("`types` length must match correlation matrix dimensions", call. = FALSE)
  }
  bin <- types == "binary"
  cont <- !bin

  X[cont, cont] <- 2 * sin(pi * X[cont, cont] / 6)
  X[bin, bin] <- sin(pi * X[bin, bin] / 2)
  # The continuous-binary heuristic can map strong input correlations to a
  # magnitude > 1 (|rho_S| > sqrt(3)/2); clamp to keep a valid correlation
  # entry before the positive-definite projection.
  X[cont, bin] <- .clamp_cor(sqrt(2) * sin(pi * X[cont, bin] / (2 * sqrt(3))))
  X[bin, cont] <- .clamp_cor(sqrt(2) * sin(pi * X[bin, cont] / (2 * sqrt(3))))

  diag(X) <- 1
  X
}

#' Clamp correlation entries to a valid open interval
#' @noRd
.clamp_cor <- function(x) {
  pmin(pmax(x, -0.999), 0.999)
}

#' Convert Pearson correlations to Gaussian copula correlations
#'
#' The map of `cor_mapping = "legacy"`; under `cor_mapping = "exact"` a pair
#' with a binary or discrete member is inverted at its source margins
#' (`.exact_copula()`). For continuous-continuous pairs, Pearson rho equals the Gaussian copula
#' parameter only under normality of both margins. For non-normal continuous
#' covariates, this no-adjustment assumption introduces approximation error.
#' For binary and mixed pairs:
#'   - Binary-binary: rho_copula = sin(pi * rho_P / 2)
#'   - Continuous-binary: rho_copula = sqrt(pi/2) * rho_P
#'
#' @param X Correlation matrix (Pearson)
#' @param types Character vector of distribution types
#' @return Adjusted correlation matrix for Gaussian copula
#' @noRd
cor_adjust_pearson <- function(X, types) {
  if (length(types) != nrow(X)) {
    stop("`types` length must match correlation matrix dimensions", call. = FALSE)
  }
  bin <- types == "binary"
  cont <- !bin

  X[bin, bin] <- sin(pi * X[bin, bin] / 2)
  # Continuous-binary heuristic can exceed |1| for |rho_P| > 1/sqrt(pi/2);
  # clamp to a valid correlation entry before the positive-definite projection.
  X[cont, bin] <- .clamp_cor(sqrt(pi / 2) * X[cont, bin])
  X[bin, cont] <- .clamp_cor(sqrt(pi / 2) * X[bin, cont])

  diag(X) <- 1
  X
}


#' Give distribution arguments the names R would match them to
#'
#' `distr()` stores its arguments unevaluated and everything downstream reads
#' them by name, so positional and abbreviated arguments are matched to their
#' formals once here, the way R would match them at call time.
#'
#' @param args The captured `...`, possibly partly named or abbreviated.
#' @param qfun The resolved quantile function.
#' @param qfun_name Its name, for error messages.
#' @return `args` with every element named in full.
#' @noRd
.name_distr_args <- function(args, qfun, qfun_name = "qfun") {
  if (!length(args)) {
    return(args)
  }
  nms <- names(args)
  if (is.null(nms)) {
    nms <- rep("", length(args))
  }
  # `p` is supplied by the evaluator. R matches unnamed and abbreviated
  # arguments only against the formals before `...`.
  formal_names <- names(formals(qfun))
  dots <- match("...", formal_names)
  if (!is.na(dots)) {
    formal_names <- formal_names[seq_len(dots - 1L)]
  }
  formal_names <- setdiff(formal_names, "p")
  # R's order: exact names first, then unique partial matches against the
  # formals no exact name took.
  named_idx <- which(nzchar(nms))
  exact <- intersect(nms[named_idx], formal_names)
  remaining <- setdiff(formal_names, exact)
  claimed <- list()
  for (i in named_idx) {
    nm <- nms[i]
    if (nm %in% exact) {
      next
    }
    hits <- remaining[startsWith(remaining, nm)]
    # R refuses an ambiguous abbreviation before binding anything positional.
    if (length(hits) > 1L) {
      stop(sprintf(paste0("`distr()` received argument `%s`, which matches more ",
                          "than one parameter of `%s` (%s). Name it in full."),
                   nm, qfun_name, paste(hits, collapse = ", ")), call. = FALSE)
    }
    if (length(hits) == 1L) {
      # R also refuses two abbreviations of the same formal.
      if (hits %in% names(claimed)) {
        stop(sprintf(paste0("`distr()` received arguments `%s` and `%s`, which ",
                            "both abbreviate parameter `%s` of `%s`."),
                     claimed[[hits]], nm, hits, qfun_name), call. = FALSE)
      }
      claimed[[hits]] <- nm
      nms[i] <- hits
    }
  }
  remaining <- setdiff(remaining, names(claimed))
  unnamed <- which(!nzchar(nms))
  if (length(unnamed)) {
    available <- remaining
    n_match <- min(length(unnamed), length(available))
    if (n_match) {
      nms[unnamed[seq_len(n_match)]] <- available[seq_len(n_match)]
    }
    # Anything left over belongs in `...`, if the function has one.
    leftover <- length(unnamed) - n_match
    if (leftover > 0L && !("..." %in% names(formals(qfun)))) {
      fmt <- paste0("`distr()` received %d unnamed argument(s) for `%s`, which ",
                    "has no remaining parameter to match them to and no `...`. ",
                    "Name them explicitly or drop them.")
      stop(sprintf(fmt, leftover, qfun_name), call. = FALSE)
    }
  }
  names(args) <- nms
  args
}

#' Coerce a validated count to integer without truncating
#'
#' The count validators accept values within `sqrt(.Machine$double.eps)` of a
#' whole number, and `as.integer()` truncates, so round first.
#'
#' @param x A numeric vector that has passed a whole-number count check.
#' @return An integer vector.
#' @noRd
.as_count_integer <- function(x) {
  as.integer(round(x))
}
