# Exact maps between a covariate-scale correlation and the correlation of
# the Gaussian copula.
#
# `add_integration()` draws `x_j = Q_j(pnorm(z_j))` with `z ~ N(0, R)`. For a
# pair of margins, the Pearson or Spearman correlation of `(x_1, x_2)` is a
# strictly increasing function `f` of the latent entry `rho` of `R`. The
# functions below evaluate `f`, its attainable interval `[f(-1), f(1)]` and its
# inverse, one pair at a time, for every pair with a discrete margin and for
# the two continuous pairs that have a closed form.
#
# Every map is built on the covariance kernel
#   H(a, b; rho) = Phi2(a, b; rho) - Phi(a) Phi(b)
#                = Cov(1{Z1 > a}, 1{Z2 > b}),
# because a discrete standardized score is `u_1 + sum_i d_i 1{Z1 > a_i}`,
# with thresholds `a_i = qnorm(F(x_i))` and jumps `d_i = u_{i + 1} - u_i`.


#' Covariance kernel of two normal threshold indicators
#'
#' Computes `H(a, b; rho) = Phi2(a, b; rho) - Phi(a) Phi(b)` as the angular
#' integral
#' `(1 / (2 pi)) * integral over t in [0, asin(rho)] of
#' exp(-(a - b)^2 / (4 (1 - sin t)) - (a + b)^2 / (4 (1 + sin t))) dt`,
#' never as a difference of two probabilities. In the variable
#' `u = pi / 2 - t` the range is `[acos(rho), pi / 2]` and the factors are
#' `1 - sin t = 2 sin(u / 2)^2` and `1 + sin t = 2 cos(u / 2)^2`, which stay
#' accurate as `rho` approaches one. Negative `rho` uses
#' `H(a, b; -rho) = -H(a, -b; rho)`.
#'
#' Near `rho = 1` the integrand has features of width `acos(rho)` and
#' `|a - b|` close to the lower limit, which a single Gauss Kronrod pass can
#' miss while reporting a small error. The range is therefore split at
#' `acos(rho) * 2^k`, so that every piece has a width comparable with its
#' distance from the singular corner.
#'
#' For `|rho| <= 1/2` the range `[0, asin(rho)]` is instead mapped onto
#' `[0, 1]` by `t = asin(rho) s`: there `1 +- sin t` lies in `[1/2, 3/2]`, the
#' integrand is smooth and at most one, and the integral is well scaled for
#' every `rho` down to the smallest positive double (in the variable `u` the
#' range has width `asin(rho)` next to `pi / 2` and is lost to rounding). Its
#' error bound is `|asin(rho)| / (2 pi)` times the reported quadrature error
#' plus `8 eps`, the same allowance as above, relative to an integral of
#' scale one, plus the smallest normal double for subnormal rounding.
#'
#' @param a,b Thresholds; infinite values give zero.
#' @param rho Latent correlation in `[-1, 1]`.
#' @return Named numeric: `value`, and `error`, a bound on its absolute error
#'   (the reported quadrature error plus a rounding allowance).
#' @noRd
.bvn_cov_kernel <- function(a, b, rho) {
  if (!is.numeric(a) || !is.numeric(b) || !is.numeric(rho) ||
        length(a) != 1L || length(b) != 1L || length(rho) != 1L ||
        anyNA(c(a, b, rho)) || abs(rho) > 1) {
    stop("The covariance kernel needs scalar thresholds and a correlation in [-1, 1].",
         call. = FALSE)
  }
  eps <- .Machine$double.eps
  if (rho == 0 || is.infinite(a) || is.infinite(b)) {
    return(c(value = 0, error = 0))
  }
  if (abs(rho) == 1) {
    fa <- stats::pnorm(a)
    fa_up <- stats::pnorm(a, lower.tail = FALSE)
    fb <- stats::pnorm(b)
    fb_up <- stats::pnorm(b, lower.tail = FALSE)
    # min(Phi(a), Phi(b)) - Phi(a) Phi(b) and
    # max(0, Phi(a) + Phi(b) - 1) - Phi(a) Phi(b), written without cancellation.
    value <- if (rho > 0) min(fa * fb_up, fb * fa_up) else -min(fa * fb, fa_up * fb_up)
    return(c(value = value, error = 8 * eps * abs(value)))
  }
  quadrature <- function(f, from, to) {
    piece <- stats::integrate(f, from, to, rel.tol = 1e-13, abs.tol = 1e-16,
                              subdivisions = 1000L, stop.on.error = FALSE)
    if (!identical(piece$message, "OK") || !is.finite(piece$value)) {
      stop(sprintf("The covariance kernel did not converge at a = %g, b = %g, rho = %g: %s.",
                   a, b, rho, piece$message), call. = FALSE)
    }
    piece
  }
  if (abs(rho) <= 0.5) {
    theta <- asin(rho)
    piece <- quadrature(function(s) {
      sin_t <- sin(theta * s)
      exp(-(a - b)^2 / (4 * (1 - sin_t)) - (a + b)^2 / (4 * (1 + sin_t)))
    }, 0, 1)
    value <- theta / (2 * pi) * piece$value
    # The floor covers rounding in subnormal arithmetic when rho is tiny.
    error <- abs(theta) / (2 * pi) * (piece$abs.error + 8 * eps) + .Machine$double.xmin
  } else if (rho < 0) {
    out <- .bvn_cov_kernel(a, -b, -rho)
    return(c(value = -out[["value"]], error = out[["error"]]))
  } else {
    dm <- (a - b)^2 / 8
    dp <- (a + b)^2 / 8
    integrand <- function(u) exp(-dm / sin(u / 2)^2 - dp / cos(u / 2)^2)
    lo <- acos(rho)
    n_piece <- max(1L, as.integer(ceiling(log2((pi / 2) / lo))))
    knots <- c(lo * 2^(seq_len(n_piece) - 1L), pi / 2)
    value <- 0
    error <- 0
    for (k in seq_len(n_piece)) {
      piece <- quadrature(integrand, knots[k], knots[k + 1L])
      value <- value + piece$value
      error <- error + piece$abs.error
    }
    value <- value / (2 * pi)
    error <- error / (2 * pi) + 8 * eps
  }
  if (error > 1e-12) {
    stop(sprintf("The covariance kernel could not reach an error of 1e-12 at a = %g, b = %g, rho = %g.",
                 a, b, rho), call. = FALSE)
  }
  c(value = value, error = error)
}


#' Bivariate standard normal density
#'
#' `phi2(a, b; rho)`, the derivative of `H(a, b; rho)` in `rho`, with
#' `1 - rho^2` written as `(1 - rho) (1 + rho)` and the exponent split as in
#' the kernel.
#' @noRd
.bvn_density <- function(a, b, rho) {
  exp(-(a - b)^2 / (4 * (1 - rho)) - (a + b)^2 / (4 * (1 + rho))) /
    (2 * pi * sqrt((1 - rho) * (1 + rho)))
}


#' Margin of one covariate for the exact copula correlation maps
#'
#' A discrete margin (binary, ordered, or a count given as a finite support)
#' is its increasing support values and their masses. A continuous margin is
#' a flag, with `gaussian = TRUE` stating that it is normal, which the Pearson
#' scale needs.
#'
#' The standardized Pearson score of a discrete margin is its support value
#' standardized. The standardized Spearman score is the population midrank
#' `M(x) = F(x-) + P(X = x) / 2` standardized: its mean is `1 / 2` and its
#' variance `(1 - sum(p^3)) / 12`, the population counterpart of the average
#' ranks `stats::cor(method = "spearman")` uses for ties. Only the jumps
#' between adjacent levels enter the maps.
#'
#' @param support Increasing finite support values (discrete margins).
#' @param prob Their masses: positive, summing to one within 1e-12.
#' @param continuous `TRUE` for a continuous margin.
#' @param gaussian `TRUE` when a continuous margin is normal.
#' @return A list with `type`, and for a discrete margin `support`, `prob`,
#'   `lower` and `upper` (the masses at or below and above each threshold),
#'   `threshold`, `jump_pearson` and `jump_spearman`.
#' @noRd
.copula_margin <- function(support = NULL, prob = NULL, continuous = FALSE,
                           gaussian = FALSE) {
  if (!isTRUE(continuous) && !isFALSE(continuous)) {
    stop("`continuous` must be TRUE or FALSE.", call. = FALSE)
  }
  if (!isTRUE(gaussian) && !isFALSE(gaussian)) {
    stop("`gaussian` must be TRUE or FALSE.", call. = FALSE)
  }
  if (continuous) {
    if (!is.null(support) || !is.null(prob)) {
      stop("A continuous margin takes no support or masses.", call. = FALSE)
    }
    return(list(type = "continuous", gaussian = gaussian))
  }
  if (gaussian) {
    stop("A discrete margin cannot be Gaussian.", call. = FALSE)
  }
  if (!is.numeric(support) || !is.numeric(prob) ||
        length(support) != length(prob) || anyNA(support) || anyNA(prob) ||
        any(!is.finite(support)) || any(!is.finite(prob))) {
    stop("A discrete margin needs finite numeric `support` and `prob` of equal length.",
         call. = FALSE)
  }
  n_level <- length(support)
  if (n_level < 2L) {
    stop("A discrete margin with one level has no correlation with any other ",
         "covariate; give at least two support values.", call. = FALSE)
  }
  if (any(diff(support) <= 0)) {
    stop("The support of a discrete margin must be strictly increasing.", call. = FALSE)
  }
  if (any(prob <= 0)) {
    stop("The masses of a discrete margin must be positive.", call. = FALSE)
  }
  if (abs(sum(prob) - 1) > 1e-12) {
    stop("The masses of a discrete margin must sum to one within 1e-12.", call. = FALSE)
  }
  p <- prob / sum(prob)
  # Masses at or below and above each of the n_level - 1 thresholds, each
  # summed from its own end so that extreme masses keep their precision.
  lower <- cumsum(p)[-n_level]
  upper <- rev(cumsum(rev(p)))[-1L]
  threshold <- numeric(n_level - 1L)
  low_side <- lower <= 0.5
  threshold[low_side] <- stats::qnorm(lower[low_side])
  threshold[!low_side] <- stats::qnorm(upper[!low_side], lower.tail = FALSE)

  mu <- sum(p * support)
  sd_value <- sqrt(sum(p * (support - mu)^2))
  # 1 - sum(p^3) written as sum(p (1 - p) (1 + p)), with 1 - p_i taken as the
  # mass below plus the mass above level i.
  not_p <- c(0, lower) + c(upper, 0)
  sd_midrank <- sqrt(sum(p * not_p * (1 + p)) / 12)
  list(type = "discrete", support = support, prob = p,
       lower = lower, upper = upper, threshold = threshold,
       jump_pearson = diff(support) / sd_value,
       jump_spearman = (p[-n_level] + p[-1L]) / 2 / sd_midrank)
}


#' Resolve a pair of margins and a scale into one of the exact maps
#'
#' @param margin1,margin2 Margins from `.copula_margin()`.
#' @param scale `"pearson"` or `"spearman"`.
#' @return A list with `kind` and the thresholds, jumps or constant the map
#'   uses. A discrete margin is always placed first.
#' @noRd
.copula_pair <- function(margin1, margin2, scale) {
  is_margin <- function(m) is.list(m) && !is.null(m$type) && m$type %in% c("discrete", "continuous")
  if (!is_margin(margin1) || !is_margin(margin2)) {
    stop("Margins must be built with `.copula_margin()`.", call. = FALSE)
  }
  if (!is.character(scale) || length(scale) != 1L || !scale %in% c("pearson", "spearman")) {
    stop("`scale` must be \"pearson\" or \"spearman\".", call. = FALSE)
  }
  if (margin1$type == "continuous" && margin2$type == "discrete") {
    swap <- margin1
    margin1 <- margin2
    margin2 <- swap
  }
  if (scale == "pearson") {
    non_gaussian <- vapply(list(margin1, margin2),
                           function(m) m$type == "continuous" && !m$gaussian, logical(1))
    if (any(non_gaussian)) {
      stop("The Pearson scale is mapped exactly only when every continuous margin is ",
           "Gaussian; use the Spearman scale for other continuous margins.",
           call. = FALSE)
    }
  }
  jump <- function(m) if (scale == "pearson") m$jump_pearson else m$jump_spearman
  if (margin1$type == "discrete" && margin2$type == "discrete") {
    return(list(kind = "discrete_discrete",
                a = margin1$threshold, b = margin2$threshold,
                d = jump(margin1), e = jump(margin2),
                lower1 = margin1$lower, upper1 = margin1$upper,
                lower2 = margin2$lower, upper2 = margin2$upper))
  }
  if (margin1$type == "discrete") {
    if (scale == "spearman") {
      return(list(kind = "discrete_continuous_spearman",
                  a = margin1$threshold, d = jump(margin1),
                  lower1 = margin1$lower, upper1 = margin1$upper))
    }
    return(list(kind = "discrete_gaussian_pearson",
                slope = sum(margin1$jump_pearson * stats::dnorm(margin1$threshold)),
                n_term = length(margin1$threshold)))
  }
  if (scale == "spearman") list(kind = "continuous_spearman") else list(kind = "gaussian_pearson")
}


#' Forward map of a resolved pair
#'
#' @param pair From `.copula_pair()`.
#' @param rho Latent correlation in `[-1, 1]`.
#' @return A list with `value`, `error` (a bound on its absolute error) and
#'   `derivative` (`f'(rho)`, meaningful for `|rho| < 1`).
#' @noRd
.copula_pair_forward <- function(pair, rho) {
  eps <- .Machine$double.eps
  switch(pair$kind,
    discrete_discrete = {
      kernel <- vapply(pair$b, function(b) {
        vapply(pair$a, function(a) .bvn_cov_kernel(a, b, rho), numeric(2))
      }, numeric(2L * length(pair$a)))
      kernel <- matrix(kernel, nrow = 2L)
      weight <- as.vector(outer(pair$d, pair$e))
      terms <- weight * kernel[1L, ]
      dens <- .bvn_density(rep(pair$a, length(pair$b)), rep(pair$b, each = length(pair$a)), rho)
      list(value = sum(terms),
           error = sum(abs(weight) * kernel[2L, ]) + 2 * length(terms) * eps * sum(abs(terms)),
           derivative = sum(weight * dens))
    },
    discrete_continuous_spearman = {
      # Spearman of a continuous margin is the Pearson correlation of
      # pnorm(Z2), and Cov(1{Z1 > a}, pnorm(Z2)) = H(a, 0; rho / sqrt(2)).
      r <- rho / sqrt(2)
      kernel <- vapply(pair$a, function(a) .bvn_cov_kernel(a, 0, r), numeric(2))
      terms <- sqrt(12) * pair$d * kernel[1L, ]
      list(value = sum(terms),
           error = sqrt(12) * sum(abs(pair$d) * kernel[2L, ]) +
             2 * length(terms) * eps * sum(abs(terms)),
           derivative = sqrt(6) * sum(pair$d * .bvn_density(pair$a, 0, r)))
    },
    discrete_gaussian_pearson = list(
      value = rho * pair$slope,
      error = 4 * (pair$n_term + 2) * eps * abs(rho * pair$slope),
      derivative = pair$slope
    ),
    continuous_spearman = list(
      value = 6 / pi * asin(rho / 2),
      error = 4 * eps,
      derivative = 3 / (pi * sqrt(1 - rho^2 / 4))
    ),
    gaussian_pearson = list(value = rho, error = 0, derivative = 1)
  )
}


#' Attainable interval of a resolved pair
#'
#' `[f(-1), f(1)]`, the correlations of the countermonotone and comonotone
#' couplings, from the masses directly: `H(a_i, b_j; 1)` is
#' `min(F_i, G_j) (1 - max(F_i, G_j))` and `H(a_i, b_j; -1)` is
#' `-min(F_i G_j, (1 - F_i) (1 - G_j))`; for a discrete margin with a
#' continuous one on the Spearman scale `H(a_i, 0; +-1 / sqrt(2))` is
#' `+-F_i (1 - F_i) / 2`.
#'
#' @param pair From `.copula_pair()`.
#' @return A list with `lower`, `upper`, and `error`, the absolute rounding
#'   error bounds of the two.
#' @noRd
.copula_pair_bounds <- function(pair) {
  eps <- .Machine$double.eps
  switch(pair$kind,
    discrete_discrete = {
      weight <- outer(pair$d, pair$e)
      h_up <- pmin(outer(pair$lower1, pair$upper2), outer(pair$upper1, pair$lower2))
      h_low <- -pmin(outer(pair$lower1, pair$lower2), outer(pair$upper1, pair$upper2))
      n <- length(weight) + 4
      list(lower = sum(weight * h_low), upper = sum(weight * h_up),
           error = n * eps * c(sum(abs(weight * h_low)), sum(abs(weight * h_up))))
    },
    discrete_continuous_spearman = {
      terms <- sqrt(12) * pair$d * pair$lower1 * pair$upper1 / 2
      err <- (length(terms) + 4) * eps * sum(abs(terms))
      list(lower = -sum(terms), upper = sum(terms), error = c(err, err))
    },
    discrete_gaussian_pearson = {
      err <- 4 * (pair$n_term + 2) * eps * pair$slope
      list(lower = -pair$slope, upper = pair$slope, error = c(err, err))
    },
    list(lower = -1, upper = 1, error = c(0, 0))
  )
}


#' Covariate-scale correlation implied by a latent copula correlation
#'
#' For a pair of margins and a scale, the correlation of
#' `(Q_1(pnorm(Z1)), Q_2(pnorm(Z2)))` when `Cor(Z1, Z2) = rho`:
#' * two discrete margins: `sum_i sum_j d_i e_j H(a_i, b_j; rho)`;
#' * discrete with continuous, Spearman: `sqrt(12) sum_i d_i H(a_i, 0; rho / sqrt(2))`;
#' * discrete with Gaussian, Pearson: `rho sum_i d_i dnorm(a_i)`;
#' * two continuous, Spearman: `(6 / pi) asin(rho / 2)`; two Gaussian, Pearson: `rho`.
#'
#' @param rho Latent correlation in `[-1, 1]`.
#' @param margin1,margin2 Margins from `.copula_margin()`.
#' @param scale `"pearson"` or `"spearman"`.
#' @return A list with `value`, `error` and `derivative`.
#' @noRd
.copula_cor_forward <- function(rho, margin1, margin2, scale) {
  if (!is.numeric(rho) || length(rho) != 1L || is.na(rho) || abs(rho) > 1) {
    stop("`rho` must be one number in [-1, 1].", call. = FALSE)
  }
  .copula_pair_forward(.copula_pair(margin1, margin2, scale), rho)
}


#' Attainable covariate-scale correlation of a pair of margins
#'
#' @inheritParams .copula_cor_forward
#' @return A list with `lower`, `upper` and `error`.
#' @noRd
.copula_cor_bounds <- function(margin1, margin2, scale) {
  .copula_pair_bounds(.copula_pair(margin1, margin2, scale))
}


#' Latent copula correlation that reproduces a covariate-scale correlation
#'
#' Inverts the strictly increasing forward map. Statuses:
#' * `interior`: `rho` with a latent error bound `error` of at most 1e-10,
#'   where `error` is the forward error bound plus the residual, divided by
#'   `f'(rho)`;
#' * `ill_conditioned`: the target lies inside the interval but that bound
#'   exceeds 1e-10; `rho` is `NA` and `bracket` holds every latent value
#'   consistent with the target and the forward error; also, with `error`
#'   `Inf` and the bracket `[0, 1]` or `[-1, 0]`, when a kernel evaluation
#'   cannot certify its value;
#' * `lower` or `upper`: the target equals a bound within the bound's error
#'   plus `64 * .Machine$double.eps`; `rho` is -1 or 1;
#' * `infeasible`: the target lies outside the interval beyond that error;
#'   `rho` is `NA`.
#' A target of exactly zero returns zero. Nothing is clipped.
#'
#' @param target Covariate-scale correlation.
#' @inheritParams .copula_cor_forward
#' @return A list with `rho`, `status`, `error`, `bracket`, `interval` and
#'   `target`.
#' @noRd
.copula_cor_inverse <- function(target, margin1, margin2, scale) {
  if (!is.numeric(target) || length(target) != 1L || !is.finite(target)) {
    stop("`target` must be one finite number.", call. = FALSE)
  }
  pair <- .copula_pair(margin1, margin2, scale)
  bounds <- .copula_pair_bounds(pair)
  result <- function(rho, status, error = NA_real_, bracket = c(NA_real_, NA_real_)) {
    list(rho = rho, status = status, error = error, bracket = bracket,
         interval = c(bounds$lower, bounds$upper), target = target)
  }
  if (target == 0) {
    return(result(0, "interior", 0, c(0, 0)))
  }
  slack <- bounds$error + 64 * .Machine$double.eps
  if (target < bounds$lower - slack[1L] || target > bounds$upper + slack[2L]) {
    return(result(NA_real_, "infeasible"))
  }
  if (abs(target - bounds$upper) <= slack[2L]) {
    return(result(1, "upper", 0, c(1, 1)))
  }
  if (abs(target - bounds$lower) <= slack[1L]) {
    return(result(-1, "lower", 0, c(-1, -1)))
  }
  solve_at <- function(value, from, to, f_from, f_to) {
    stats::uniroot(function(r) .copula_pair_forward(pair, r)$value - value,
                   lower = from, upper = to, f.lower = f_from - value,
                   f.upper = f_to - value, tol = 1e-13, maxiter = 500L)$root
  }
  slope_at_zero <- .copula_pair_forward(pair, 0)$derivative
  tryCatch({
    rho <- switch(pair$kind,
      gaussian_pearson = target,
      discrete_gaussian_pearson = target / pair$slope,
      continuous_spearman = 2 * sin(pi * target / 6),
      {
        # A root within 1e-8 of zero is the linear term of the series of f,
        # whose remainder there is far below the error criterion; the search
        # below would only resolve it to its absolute tolerance.
        start <- target / slope_at_zero
        if (abs(start) <= 1e-8) start else solve_at(target, -1, 1, bounds$lower, bounds$upper)
      }
    )
    at_root <- .copula_pair_forward(pair, rho)
    error <- (at_root$error + abs(at_root$value - target)) / at_root$derivative
    if (is.finite(error) && error <= 1e-10) {
      return(result(rho, "interior", error, rho + c(-error, error)))
    }
    # Every latent value whose computed image lies within the forward error of
    # the target is consistent with it; the residual widens the shift so that
    # the computed root lies strictly inside each half.
    shift <- at_root$error + abs(at_root$value - target)
    low_value <- target - shift
    high_value <- target + shift
    bracket_low <- if (low_value <= bounds$lower + slack[1L]) {
      -1
    } else {
      solve_at(low_value, -1, rho, bounds$lower, at_root$value)
    }
    bracket_high <- if (high_value >= bounds$upper - slack[2L]) {
      1
    } else {
      solve_at(high_value, rho, 1, at_root$value, bounds$upper)
    }
    result(NA_real_, "ill_conditioned", error, c(bracket_low, bracket_high))
  }, error = function(condition) {
    # A kernel that cannot certify its value leaves the root unresolved, not
    # the target infeasible: the root has the sign of the target, nothing more
    # is known. Any other error is a defect and propagates.
    if (!startsWith(conditionMessage(condition), "The covariance kernel")) {
      stop(condition)
    }
    result(NA_real_, "ill_conditioned", Inf, if (target > 0) c(0, 1) else c(-1, 0))
  })
}
