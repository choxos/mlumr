# Ordered categorical outcomes: the cumulative link likelihood, its prior on
# the cut point gaps and its maximum likelihood fitter.
#
# Model. For a patient or an integration point with linear predictor eta,
#
#   P(Y > k | eta) = F(eta - c_k),  k = 1, ..., C - 1,
#   c_1 = 0 < c_2 < ... < c_(C-1),  c_(k+1) = c_k + gap_k,
#
# with F the inverse logit, pnorm, or 1 - exp(-exp(z)). A group of adjacent
# categories l, ..., u lies between the boundaries lo = l - 1 and hi = u; the
# boundary index 0 stands for minus infinity and C for plus infinity. With
# x = eta - c_lo and d = c_hi - c_lo (summed from the gaps, never formed as a
# difference of two cut points),
#
#   P(group) = F(x) - F(x - d).
#
# Every probability is computed per point on the log scale by a form that
# keeps its relative accuracy, and points are averaged on the log scale
# afterwards; averaged tails are never subtracted. Nothing here is wired into
# a fit yet.

# Links -------------------------------------------------------------------

.ordered_link_names <- c("logit", "probit", "cloglog")

.ordered_link <- function(link) {
  if (!is.character(link) || length(link) != 1L ||
        !link %in% .ordered_link_names) {
    stop("`link` must be one of \"logit\", \"probit\" or \"cloglog\" for ",
         "ordered outcomes.", call. = FALSE)
  }
  link
}

# log(1 - exp(-a)) for a > 0, accurate on both sides of log(2).
.ordered_log1mexp <- function(a) {
  out <- rep(NaN, length(a))
  small <- !is.na(a) & a <= log(2)
  out[small] <- log(-expm1(-a[small]))
  big <- !is.na(a) & a > log(2)
  out[big] <- log1p(-exp(-a[big]))
  out
}

# log(1 - exp(-exp(z))), the log exceedance probability of the cloglog link.
# Below -37 it equals z to double precision; exp(z) = Inf gives 0.
.ordered_cloglog_log_exceed <- function(z) {
  out <- z
  big <- !is.na(z) & z >= -37
  out[big] <- .ordered_log1mexp(exp(z[big]))
  out
}

# log F(z): the log probability above a boundary at distance z = eta - c.
.ordered_log_exceed <- function(z, link) {
  switch(link,
    logit = stats::plogis(z, log.p = TRUE),
    probit = stats::pnorm(z, log.p = TRUE),
    cloglog = .ordered_cloglog_log_exceed(z)
  )
}

# log(1 - F(z)): the log probability at or below the boundary.
.ordered_log_below <- function(z, link) {
  switch(link,
    logit = stats::plogis(-z, log.p = TRUE),
    probit = stats::pnorm(-z, log.p = TRUE),
    cloglog = -exp(z)
  )
}

# log f(z), f = F'.
.ordered_log_density <- function(z, link) {
  switch(link,
    logit = stats::plogis(z, log.p = TRUE) + stats::plogis(-z, log.p = TRUE),
    probit = stats::dnorm(z, log = TRUE),
    cloglog = z - exp(z)
  )
}

# f'(z) / f(z).
.ordered_score <- function(z, link) {
  switch(link,
    logit = stats::plogis(-z) - stats::plogis(z),
    probit = -z,
    cloglog = 1 - exp(z)
  )
}

# The probit pieces ---------------------------------------------------------

# Mills ratio (1 - Phi(t)) / phi(t) on the log scale, for t >= 5, by Laplace's
# continued fraction evaluated backwards to depth 40: relative error below
# 3e-16 there.
.ordered_log_mills <- function(t) {
  v <- t
  for (k in 40:1) v <- t + k / v
  -log(v)
}

# Hermite polynomials He_2, He_4, ..., He_10 and the narrow interval series
# 1 + sum_n He_n(m) h^n / (n + 1)!, h = d / 2, n even: the integral of the
# normal density over (m - h, m + h) is d * phi(m) times it. Used where
# d * (1 + |m|) < 0.2, where the first omitted term is below 2e-18.
.ordered_narrow_series <- function(m, d) {
  h <- d / 2
  he_prev <- rep(1, length(m))
  he <- m
  s <- rep(1, length(m))
  for (n in 1:9) {
    he_next <- m * he - n * he_prev
    he_prev <- he
    he <- he_next
    if ((n + 1) %% 2 == 0) s <- s + he * h^(n + 1) / factorial(n + 2)
  }
  s
}

# The series and its first and second derivatives in m and h, from
# d He_n / dm = n He_(n - 1).
.ordered_narrow_series_derivatives <- function(m, h) {
  he <- list(rep(1, length(m)), m)
  for (n in 1:9) he[[n + 2L]] <- m * he[[n + 1L]] - n * he[[n]]
  hep <- function(n) he[[n + 1L]]
  out <- list(s = 1, s_m = 0, s_h = 0, s_mm = 0, s_mh = 0, s_hh = 0)
  for (n in c(2, 4, 6, 8, 10)) {
    k <- factorial(n + 1)
    out$s <- out$s + hep(n) * h^n / k
    out$s_m <- out$s_m + n * hep(n - 1) * h^n / k
    out$s_mm <- out$s_mm + n * (n - 1) * hep(n - 2) * h^n / k
    out$s_h <- out$s_h + n * hep(n) * h^(n - 1) / k
    out$s_hh <- out$s_hh + n * (n - 1) * hep(n) * h^(n - 2) / k
    out$s_mh <- out$s_mh + n^2 * hep(n - 1) * h^(n - 1) / k
  }
  out
}

.ordered_narrow_threshold <- 0.2
.ordered_tail_threshold <- -5

# log(Phi(x) - Phi(x - d)), d > 0. The interval is reflected so its midpoint
# m is at most 0; a narrow interval uses the series above, an interval in the
# lower tail writes the ratio of the two CDFs through the Mills ratio, and the
# rest takes the difference of the two log CDFs.
.ordered_probit_interval <- function(x, d) {
  reflect <- x - d / 2 > 0
  xr <- ifelse(reflect, -(x - d), x)
  yr <- ifelse(reflect, -x, x - d)
  m <- (xr + yr) / 2
  out <- rep(NA_real_, length(x))
  narrow <- d * (1 + abs(m)) < .ordered_narrow_threshold
  if (any(narrow)) {
    out[narrow] <- log(d[narrow]) + stats::dnorm(m[narrow], log = TRUE) +
      log(.ordered_narrow_series(m[narrow], d[narrow]))
  }
  tail <- !narrow & xr < .ordered_tail_threshold
  if (any(tail)) {
    xt <- xr[tail]
    yt <- yr[tail]
    delta <- -d[tail] * m[tail] + .ordered_log_mills(-xt) -
      .ordered_log_mills(-yt)
    out[tail] <- stats::dnorm(xt, log = TRUE) + .ordered_log_mills(-xt) +
      .ordered_log1mexp(delta)
  }
  body <- !narrow & !tail
  if (any(body)) {
    lx <- stats::pnorm(xr[body], log.p = TRUE)
    delta <- lx - stats::pnorm(yr[body], log.p = TRUE)
    out[body] <- lx + .ordered_log1mexp(delta)
  }
  out
}

# Interval probabilities ----------------------------------------------------

#' Log probability of an interval between two finite boundaries
#'
#' `log(F(x) - F(x - d))` for `d > 0`, vectorized, where `x` is the linear
#' predictor less the lower cut point and `d` the distance to the upper one.
#' Logit: `log F(x) + log(1 - F(x - d)) + log(1 - exp(-d))`. Cloglog:
#' `-exp(x - d) + H(x + log(1 - exp(-d)))` with `H(z) = log(1 - exp(-exp(z)))`.
#' Probit: [.ordered_probit_interval()].
#' @noRd
.ordered_log_interval <- function(x, d, link) {
  n <- max(length(x), length(d))
  x <- rep_len(as.numeric(x), n)
  d <- rep_len(as.numeric(d), n)
  switch(link,
    logit = stats::plogis(x, log.p = TRUE) +
      stats::plogis(-(x - d), log.p = TRUE) + .ordered_log1mexp(d),
    probit = .ordered_probit_interval(x, d),
    cloglog = -exp(x - d) +
      .ordered_cloglog_log_exceed(x + .ordered_log1mexp(d))
  )
}

#' First and second derivatives of the interval log probability
#'
#' For `L = log(F(x) - F(y))`, `y = x - d`. Logit and cloglog differentiate
#' their own stable forms, whose terms do not cancel:
#' logit `L = log F(x) + log F(-y) + l(d)`, `l(d) = log(1 - e^-d)`, so
#' `dL/dx = F(-x) - F(y)` (written `-F(-x) F(-y) expm1(x + y)` near
#' `x + y = 0`), `dL/dd = F(y) + 1 / expm1(d)`,
#' `d2L/dx2 = -f(x) - f(y)`, `d2L/dxdd = f(y)` and
#' `d2L/dd2 = -f(y) - e^d / expm1(d)^2`; cloglog `L = -e^y + H(u)`,
#' `u = x + l(d)`, with `H'(u) = e^u / expm1(e^u)` and
#' `H''(u) = H'(u) (1 - e^u - H'(u))`. Probit uses
#' `dL/dx = r_x - r_y`, `dL/dd = r_y`,
#' `d2L/dx2 = (f'(x) - f'(y)) / P - (dL/dx)^2`,
#' `d2L/dxdd = f'(y) / P - dL/dx dL/dd`, `d2L/dd2 = -f'(y) / P - (dL/dd)^2`
#' with `r = f / P`, the differences written through `exp(-d m)` while it is
#' within a factor e of one, and the derivatives of the narrow interval
#' series where that series gives the value.
#' @return A list of vectors `logp`, `gx`, `gd`, `hxx`, `hxd`, `hdd`.
#' @noRd
.ordered_interval_derivatives <- function(x, d, link) {
  n <- max(length(x), length(d))
  x <- rep_len(as.numeric(x), n)
  d <- rep_len(as.numeric(d), n)
  y <- x - d
  logp <- .ordered_log_interval(x, d, link)
  if (link == "logit") {
    # F(-x) - F(y); near x + y = 0 written -F(-x) F(-y) expm1(x + y).
    s <- x + y
    gx <- stats::plogis(-x) - stats::plogis(y)
    near <- abs(s) <= 1
    gx[near] <- (-exp(stats::plogis(-x, log.p = TRUE) +
                        stats::plogis(-y, log.p = TRUE)) * expm1(s))[near]
    f_x <- exp(.ordered_log_density(x, link))
    f_y <- exp(.ordered_log_density(y, link))
    em <- expm1(d)
    return(list(logp = logp, gx = gx, gd = stats::plogis(y) + 1 / em,
                hxx = -f_x - f_y, hxd = f_y,
                hdd = -f_y - exp(d - 2 * log(em))))
  }
  if (link == "cloglog") {
    u <- x + .ordered_log1mexp(d)
    v <- exp(u)
    h1 <- ifelse(u < -37, 1 - v / 2, exp(u - v - .ordered_log1mexp(v)))
    h1[is.infinite(v)] <- 0
    # 1 - v - H'(u) = -v / 2 - v^2 / 12 + v^4 / 720 - v^6 / 30240 + ... for a
    # small v, where the direct form cancels.
    k <- 1 - v - h1
    small <- v < 0.1
    vs <- v[small]
    k[small] <- -vs / 2 - vs^2 / 12 + vs^4 / 720 - vs^6 / 30240
    h2 <- h1 * k
    h2[is.infinite(v)] <- 0
    ey <- exp(y)
    l1 <- 1 / expm1(d)
    l2 <- -exp(d - 2 * log(expm1(d)))
    return(list(logp = logp, gx = -ey + h1, gd = ey + h1 * l1,
                hxx = -ey + h2, hxd = ey + h2 * l1,
                hdd = -ey + h2 * l1^2 + h1 * l2))
  }
  ratios <- .ordered_interval_ratios(x, d, link, logp)
  r_x <- ratios$r_x
  r_y <- ratios$r_y
  psi_y <- .ordered_score(y, link)
  lr <- -d * (x - d / 2)
  close <- is.finite(lr) & abs(lr) <= 1
  gx <- r_x - r_y
  gx[close] <- (r_y * expm1(lr))[close]
  # (f'(x) - f'(y)) / P.
  dpp <- r_x * .ordered_score(x, link) - r_y * psi_y
  near <- r_y * (-x * expm1(lr) - d)
  dpp[close] <- near[close]
  hxx <- dpp - gx^2
  hxd <- r_y * psi_y - gx * r_y
  gd <- r_y
  hdd <- -r_y * psi_y - r_y^2
  # A narrow interval: every derivative from the series of
  # .ordered_probit_interval(), log P = log d + log phi(m) + log S(m, d / 2).
  m <- x - d / 2
  narrow <- d * (1 + abs(m)) < .ordered_narrow_threshold
  if (any(narrow)) {
    mm <- m[narrow]
    dd <- d[narrow]
    sd <- .ordered_narrow_series_derivatives(mm, dd / 2)
    a_m <- sd$s_m / sd$s
    a_hm <- (sd$s_h - sd$s_m) / (2 * sd$s)
    gx[narrow] <- -mm + a_m
    gd[narrow] <- 1 / dd + mm / 2 + a_hm
    hxx[narrow] <- -1 + sd$s_mm / sd$s - a_m^2
    hxd[narrow] <- 0.5 + (sd$s_mh - sd$s_mm) / (2 * sd$s) - a_m * a_hm
    hdd[narrow] <- -1 / dd^2 - 0.25 +
      (sd$s_mm - 2 * sd$s_mh + sd$s_hh) / (4 * sd$s) - a_hm^2
  }
  list(logp = logp, gx = gx, gd = gd, hxx = hxx, hxd = hxd, hdd = hdd)
}

# f(x) / P and f(y) / P for a probit interval; in the lower tail through the
# Mills ratio of the reflected interval, phi(x_r) / P = 1 / (R(-x_r)
# (1 - e^-delta)) and phi(y_r) / P = exp(d m_r) phi(x_r) / P, so that no two
# large logarithms are subtracted.
.ordered_interval_ratios <- function(x, d, link, logp) {
  y <- x - d
  r_x <- exp(.ordered_log_density(x, link) - logp)
  r_y <- exp(.ordered_log_density(y, link) - logp)
  reflect <- x - d / 2 > 0
  xr <- ifelse(reflect, -y, x)
  yr <- ifelse(reflect, -x, y)
  mr <- (xr + yr) / 2
  tail <- xr < .ordered_tail_threshold &
    d * (1 + abs(mr)) >= .ordered_narrow_threshold
  if (any(tail)) {
    delta <- -d[tail] * mr[tail] + .ordered_log_mills(-xr[tail]) -
      .ordered_log_mills(-yr[tail])
    a <- exp(-.ordered_log_mills(-xr[tail]) - .ordered_log1mexp(delta))
    b <- exp(d[tail] * mr[tail]) * a
    rf <- reflect[tail]
    r_x[tail] <- ifelse(rf, b, a)
    r_y[tail] <- ifelse(rf, a, b)
  }
  list(r_x = r_x, r_y = r_y)
}

# f(z) / F(z) and f(z) / (1 - F(z)), written without differences of large
# logarithms: logit F(-z) and F(z); cloglog exp(z - exp(z) - log F(z)) and
# exp(z); probit through the Mills ratio beyond 5 standard deviations.
.ordered_open_ratio <- function(z, link, upper, logp) {
  if (link == "logit") return(stats::plogis(if (upper) -z else z))
  if (link == "cloglog") {
    return(if (upper) exp(z - exp(z) - logp) else exp(z))
  }
  r <- exp(.ordered_log_density(z, link) - logp)
  far <- if (upper) z < .ordered_tail_threshold else -z < .ordered_tail_threshold
  if (any(far)) {
    r[far] <- exp(-.ordered_log_mills(abs(z[far])))
  }
  r
}

# Laplace's continued fraction without its first level: for t >= 5,
# t - 1 / R(t) = -1 / w(t), w(t) = t + 2 / (t + 3 / (t + ...)).
.ordered_mills_tail <- function(t) {
  v <- t
  for (k in 40:2) v <- t + k / v
  v
}

# Derivatives of log F(z) (upper end open) and log(1 - F(z)) (lower end open).
# The second derivatives r (psi -+ r) cancel in the far tails; they are
# written there without a difference: logit -f(z); cloglog -exp(z) below;
# probit -r / w(|z|) beyond 5 standard deviations.
.ordered_open_derivatives <- function(z, link, upper) {
  logp <- if (upper) .ordered_log_exceed(z, link) else .ordered_log_below(z, link)
  r <- .ordered_open_ratio(z, link, upper, logp)
  h <- if (upper) {
    r * (.ordered_score(z, link) - r)
  } else {
    -r * (.ordered_score(z, link) + r)
  }
  if (link == "logit") h <- -exp(.ordered_log_density(z, link))
  if (link == "cloglog") {
    if (upper) h[r == 0] <- 0 else h <- -r
  }
  if (link == "probit") {
    far <- if (upper) z < .ordered_tail_threshold else -z < .ordered_tail_threshold
    if (any(far)) h[far] <- -r[far] / .ordered_mills_tail(abs(z[far]))
  }
  list(logp = logp, g = if (upper) r else -r, h = h)
}

# Cut points from gaps: c_1 = 0, c_(k+1) = c_k + gap_k.
.ordered_cuts <- function(gap) c(0, cumsum(gap))

# Cumulative sums along the rows of a matrix, from the left or (reverse =
# TRUE) from the right, keeping its dimensions whatever they are: apply()
# would simplify a single column or a single row to a vector.
.ordered_row_cumsum <- function(m, reverse = FALSE) {
  m <- as.matrix(m)
  k <- ncol(m)
  if (k < 2L) return(m)
  cols <- if (reverse) rev(seq_len(k)) else seq_len(k)
  for (i in seq_along(cols)[-1L]) {
    m[, cols[i]] <- m[, cols[i]] + m[, cols[i - 1L]]
  }
  m
}

# The cut points of several sets, one row per set, from their gaps (one row
# per set, C - 2 columns, possibly none): c_1 = 0 in every row.
.ordered_cut_matrix <- function(gap) {
  gap <- as.matrix(gap)
  cbind(0, .ordered_row_cumsum(gap))
}

#' Log probability of groups of adjacent categories
#'
#' @param eta Linear predictors.
#' @param lo,hi Boundary indices of each group (0 for an open lower end, C for
#'   an open upper end), recycled against `eta`.
#' @param gap The `C - 2` positive gaps between successive cut points.
#' @return The log probabilities, one per element of `eta`.
#' @noRd
.ordered_group_log_prob <- function(eta, lo, hi, gap, link) {
  n_cat <- length(gap) + 2L
  n <- max(length(eta), length(lo), length(hi))
  eta <- rep_len(as.numeric(eta), n)
  lo <- rep_len(as.integer(lo), n)
  hi <- rep_len(as.integer(hi), n)
  if (any(lo < 0L | hi > n_cat | lo >= hi)) {
    stop("A group needs boundaries 0 <= lo < hi <= C.", call. = FALSE)
  }
  cut <- .ordered_cuts(gap)
  cum_gap <- c(0, cumsum(gap))
  out <- numeric(n)
  lower_open <- lo == 0L & hi < n_cat
  upper_open <- hi == n_cat & lo > 0L
  inside <- lo > 0L & hi < n_cat
  out[lower_open] <- .ordered_log_below(eta[lower_open] -
                                          cut[hi[lower_open]], link)
  out[upper_open] <- .ordered_log_exceed(eta[upper_open] -
                                           cut[lo[upper_open]], link)
  if (any(inside)) {
    # The distance is the sum of the gaps between the two boundaries.
    d <- vapply(which(inside), function(i) {
      sum(gap[lo[i]:(hi[i] - 1L)])
    }, numeric(1))
    out[inside] <- .ordered_log_interval(eta[inside] - cut[lo[inside]], d,
                                         link)
  }
  out
}

#' Log probability of each patient's category
#' @param y Category codes 1 to C.
#' @noRd
.ordered_patient_loglik <- function(y, eta, gap, link) {
  .ordered_group_log_prob(eta, as.integer(y) - 1L, as.integer(y), gap, link)
}

#' Reported groups of one aggregate row
#'
#' A row reports a partition of the C categories into contiguous groups: a
#' count in a column starts a group and `NA` merges that category into the
#' nearest lower reported one. A reported zero is a count and keeps its
#' boundary. So `c(10, 0, 20)` reports three groups and `c(10, NA, 20)` two.
#' @return A data frame with one row per group: `lo`, `hi`, `count`.
#' @noRd
.ordered_groups <- function(counts) {
  counts <- as.numeric(counts)
  n_cat <- length(counts)
  if (n_cat < 2L || is.na(counts[1L])) {
    stop("An ordered row needs at least two categories and a count in its ",
         "first one.", call. = FALSE)
  }
  starts <- which(!is.na(counts))
  r <- counts[starts]
  if (any(r < 0 | r != round(r))) {
    stop("Ordered counts must be whole numbers of at least 0.", call. = FALSE)
  }
  data.frame(lo = starts - 1L, hi = c(starts[-1L] - 1L, n_cat), count = r)
}

# log(sum(exp(a))) over the finite elements, -Inf if there are none.
.ordered_log_sum_exp <- function(a) {
  top <- suppressWarnings(max(a))
  if (!is.finite(top)) return(if (is.na(top)) NA_real_ else top)
  top + log(sum(exp(a - top)))
}

# Normalized log weights of the points, with zero weights at -Inf.
.ordered_log_weights <- function(n_points, weights) {
  if (is.null(weights)) return(rep(-log(n_points), n_points))
  if (length(weights) != n_points || any(!is.finite(weights)) ||
        any(weights < 0) || sum(weights) <= 0) {
    stop("Point weights must be finite, at least 0, one per point, and not ",
         "all 0.", call. = FALSE)
  }
  log(weights) - log(sum(weights))
}

#' Log likelihood of one aggregate row
#'
#' The multinomial law, coefficient included, of the row's reported groups
#' at the group probabilities averaged over the row's points:
#' `log n! - sum log r_j! + sum r_j log mean_i P(G_j | eta_i)`. Each mean is
#' a weighted log sum of per point log probabilities; points of weight 0 and
#' groups with no patients are not evaluated.
#' @param counts One row of C counts, `NA` where a category is merged into
#'   the reported category below it.
#' @param eta The row's integration point linear predictors.
#' @param weights Optional point weights (equal when `NULL`).
#' @noRd
.ordered_row_loglik <- function(counts, eta, gap, link, weights = NULL) {
  groups <- .ordered_groups(counts)
  if (nrow(groups) && length(gap) + 2L != length(counts)) {
    stop("A row needs one count column per category.", call. = FALSE)
  }
  lw <- .ordered_log_weights(length(eta), weights)
  keep <- is.finite(lw)
  n <- sum(groups$count)
  out <- lgamma(n + 1) - sum(lgamma(groups$count + 1))
  for (j in which(groups$count > 0)) {
    lp <- .ordered_group_log_prob(eta[keep], groups$lo[j], groups$hi[j], gap,
                                  link)
    out <- out + groups$count[j] * .ordered_log_sum_exp(lw[keep] + lp)
  }
  out
}

#' Log category masses averaged over points, and the tails rebuilt from them
#'
#' `log_mass[j] = log sum_i w_i P(Y = j | eta_i)`; the log exceedance at cut
#' k is the log sum of the masses above it and the log probability at or
#' below it the log sum of those at or below, so neither tail is formed by a
#' subtraction.
#' @return A list: `log_mass` (C), `log_exceed` and `log_below` (C - 1).
#' @noRd
.ordered_log_category_mass <- function(eta, gap, link, weights = NULL) {
  n_cat <- length(gap) + 2L
  lw <- .ordered_log_weights(length(eta), weights)
  keep <- is.finite(lw)
  log_mass <- vapply(seq_len(n_cat), function(j) {
    lp <- .ordered_group_log_prob(eta[keep], j - 1L, j, gap, link)
    .ordered_log_sum_exp(lw[keep] + lp)
  }, numeric(1))
  .ordered_tails_from_mass(log_mass)
}

.ordered_tails_from_mass <- function(log_mass) {
  n_cat <- length(log_mass)
  k <- seq_len(n_cat - 1L)
  list(
    log_mass = log_mass,
    log_exceed = vapply(k, function(i) {
      .ordered_log_sum_exp(log_mass[(i + 1L):n_cat])
    }, numeric(1)),
    log_below = vapply(k, function(i) {
      .ordered_log_sum_exp(log_mass[seq_len(i)])
    }, numeric(1))
  )
}

# The prior of the cut point gaps --------------------------------------------

#' The anchor of the conditional Dirichlet prior
#'
#' `q* = (C - 1) / C` and `eta* = g(q*)`, where `g` is the link: at a linear
#' predictor `eta*` the first category has probability `1 / C` whatever the
#' gaps.
#' @noRd
.ordered_anchor <- function(n_cat, link) {
  q <- (n_cat - 1) / n_cat
  eta <- switch(link,
    logit = stats::qlogis(q),
    probit = stats::qnorm(q),
    cloglog = log(-log1p(-q))
  )
  list(q = q, eta = eta)
}

#' Log density of the anchored conditional Dirichlet prior on the gaps
#'
#' At the anchor `eta*`, the categories above the first, divided by `q*`,
#' are Dirichlet(1, ..., 1). Their upper cumulative sums
#' `s_k = F(eta* - c_k) / q*`, `k = 2, ..., C - 1`, are then uniform order
#' statistics with density `(C - 2)!`, and the map from gaps to `s` is
#' triangular, so the density on the gaps is
#' `log (C - 2)! + sum_(k = 2)^(C - 1) {log f(eta* - c_k) - log q*}`.
#' @param gap A vector of `C - 2` gaps, or a matrix with one draw per row.
#' @noRd
.ordered_dirichlet_gap_logdens <- function(gap, link) {
  gap <- if (is.matrix(gap)) gap else matrix(gap, nrow = 1L)
  n_gap <- ncol(gap)
  n_cat <- n_gap + 2L
  anchor <- .ordered_anchor(n_cat, link)
  out <- rep(lgamma(n_cat - 1) - n_gap * log(anchor$q), nrow(gap))
  if (n_gap == 0L) return(out)
  cut <- .ordered_row_cumsum(gap)
  out + rowSums(matrix(.ordered_log_density(anchor$eta - cut, link),
                       nrow = nrow(gap)))
}

#' Draws of the gaps under the anchored conditional Dirichlet prior
#'
#' Categories 2 to C at the anchor are drawn as `q*` times a flat Dirichlet;
#' the cut points solve `F(eta* - c_k) = q* s_k`.
#' @return A matrix with `n` rows and `C - 2` columns.
#' @noRd
.ordered_dirichlet_gap_draws <- function(n, n_cat, link) {
  anchor <- .ordered_anchor(n_cat, link)
  e <- matrix(stats::rexp(n * (n_cat - 1L)), n)
  p <- e / rowSums(e)
  # s_k for k = 2, ..., C - 1: the share of the categories above k.
  s <- .ordered_row_cumsum(p, reverse = TRUE)[, -1L, drop = FALSE]
  q <- anchor$q * s
  inv <- switch(link,
    logit = stats::qlogis(q),
    probit = stats::qnorm(q),
    cloglog = log(-log1p(-q))
  )
  cut <- cbind(0, anchor$eta - matrix(inv, nrow = n, ncol = n_cat - 2L))
  cut[, -1L, drop = FALSE] - cut[, -ncol(cut), drop = FALSE]
}

#' Log density of independent half-normal priors on the gaps
#' @noRd
.ordered_halfnormal_gap_logdens <- function(gap, scale) {
  gap <- if (is.matrix(gap)) gap else matrix(gap, nrow = 1L)
  rowSums(matrix(log(2) + stats::dnorm(gap, 0, scale, log = TRUE),
                 nrow = nrow(gap)))
}

# Maximum likelihood ----------------------------------------------------------

#' One-hot count rows from patient categories
#' @noRd
.ordered_counts_from_outcome <- function(y, n_cat) {
  y <- as.integer(y)
  if (anyNA(y) || any(y < 1L | y > n_cat)) {
    stop("Ordered outcomes must be category codes from 1 to C.", call. = FALSE)
  }
  out <- matrix(0, length(y), n_cat)
  out[cbind(seq_along(y), y)] <- 1
  out
}

# Every reported group of every row with patients in it, in long form.
.ordered_long_groups <- function(counts) {
  rows <- lapply(seq_len(nrow(counts)), function(i) {
    g <- .ordered_groups(counts[i, ])
    g$row <- rep(i, nrow(g))
    g
  })
  long <- do.call(rbind, rows)
  long[long$count > 0, , drop = FALSE]
}

# Log likelihood, gradient and Hessian in (eta, c_lo, c_hi) of every group in
# `long`: the first derivatives in columns `ge`, `gl`, `gh` and the second in
# `hee`, `hel`, `heh`, `hll`, `hlh`, `hhh`. A boundary that is open has
# derivatives 0.
.ordered_group_derivatives <- function(eta, long, cut, gap_sum, link) {
  n <- nrow(long)
  n_cat <- ncol(cut) + 1L
  z <- matrix(0, n, 9L, dimnames = list(NULL, c("ge", "gl", "gh", "hee", "hel",
                                                "heh", "hll", "hlh", "hhh")))
  logp <- numeric(n)
  lower_open <- long$lo == 0L & long$hi < n_cat
  upper_open <- long$hi == n_cat & long$lo > 0L
  inside <- long$lo > 0L & long$hi < n_cat
  if (any(lower_open)) {
    i <- which(lower_open)
    o <- .ordered_open_derivatives(eta[i] - cut[cbind(long$set[i], long$hi[i])],
                                   link, upper = FALSE)
    logp[i] <- o$logp
    z[i, "ge"] <- o$g
    z[i, "gh"] <- -o$g
    z[i, "hee"] <- o$h
    z[i, "heh"] <- -o$h
    z[i, "hhh"] <- o$h
  }
  if (any(upper_open)) {
    i <- which(upper_open)
    o <- .ordered_open_derivatives(eta[i] - cut[cbind(long$set[i], long$lo[i])],
                                   link, upper = TRUE)
    logp[i] <- o$logp
    z[i, "ge"] <- o$g
    z[i, "gl"] <- -o$g
    z[i, "hee"] <- o$h
    z[i, "hel"] <- -o$h
    z[i, "hll"] <- o$h
  }
  if (any(inside)) {
    i <- which(inside)
    x <- eta[i] - cut[cbind(long$set[i], long$lo[i])]
    d <- gap_sum[cbind(long$set[i], long$lo[i], long$hi[i])]
    o <- .ordered_interval_derivatives(x, d, link)
    logp[i] <- o$logp
    # x = eta - c_lo and d = c_hi - c_lo.
    z[i, "ge"] <- o$gx
    z[i, "gl"] <- -o$gx - o$gd
    z[i, "gh"] <- o$gd
    z[i, "hee"] <- o$hxx
    z[i, "hel"] <- -o$hxx - o$hxd
    z[i, "heh"] <- o$hxd
    z[i, "hll"] <- o$hxx + 2 * o$hxd + o$hdd
    z[i, "hlh"] <- -o$hxd - o$hdd
    z[i, "hhh"] <- o$hdd
  }
  list(logp = logp, z = z)
}

# The likelihood of the fitter in its coordinates theta = (mu, beta, log gaps
# of each cut set), with its gradient and Hessian when asked.
.ordered_ml_objective <- function(theta, setup, derivatives = 0L) {
  n_cat <- setup$n_cat
  n_set <- setup$n_set
  n_gap <- n_cat - 2L
  p_z <- ncol(setup$Z)
  lam <- matrix(theta[-seq_len(p_z)], n_set, n_gap, byrow = TRUE)
  gap <- exp(lam)
  cut <- .ordered_cut_matrix(gap)
  gap_sum <- array(0, c(n_set, n_cat, n_cat))
  for (t in seq_len(n_set)) {
    for (l in seq_len(n_cat - 1L)) {
      for (h in seq_len(n_cat - 1L)) if (h > l) {
        gap_sum[t, l, h] <- sum(gap[t, l:(h - 1L)])
      }
    }
  }
  long <- setup$long
  eta_row <- drop(setup$Z %*% theta[seq_len(p_z)])
  eta <- eta_row[long$row]
  if (derivatives == 0L) {
    lp <- numeric(nrow(long))
    lower_open <- long$lo == 0L & long$hi < n_cat
    upper_open <- long$hi == n_cat & long$lo > 0L
    inside <- long$lo > 0L & long$hi < n_cat
    lp[lower_open] <- .ordered_log_below(
      eta[lower_open] - cut[cbind(long$set, long$hi)[lower_open, , drop = FALSE]],
      setup$link
    )
    lp[upper_open] <- .ordered_log_exceed(
      eta[upper_open] - cut[cbind(long$set, long$lo)[upper_open, , drop = FALSE]],
      setup$link
    )
    if (any(inside)) {
      i <- which(inside)
      lp[i] <- .ordered_log_interval(
        eta[i] - cut[cbind(long$set[i], long$lo[i])],
        gap_sum[cbind(long$set[i], long$lo[i], long$hi[i])], setup$link
      )
    }
    return(list(value = sum(long$count * lp) + setup$constant))
  }
  der <- .ordered_group_derivatives(eta, long, cut, gap_sum, setup$link)
  w <- long$count
  z <- der$z
  n_c <- n_set * (n_cat - 1L)
  # Positions of c_lo and c_hi among all cut points (0 when open).
  pos <- function(set, k) {
    ifelse(k >= 1L & k <= n_cat - 1L, (set - 1L) * (n_cat - 1L) + k, 0L)
  }
  p_lo <- pos(long$set, long$lo)
  p_hi <- pos(long$set, long$hi)
  g_eta <- rowsum(w * z[, "ge"], long$row, reorder = TRUE)
  g_eta_full <- numeric(nrow(setup$Z))
  g_eta_full[as.integer(rownames(g_eta))] <- g_eta
  g_c <- numeric(n_c)
  add <- function(v, idx, val) {
    ok <- idx > 0L
    v + tabulate_sum(idx[ok], val[ok], length(v))
  }
  tabulate_sum <- function(idx, val, n) {
    out <- numeric(n)
    if (length(idx)) {
      s <- rowsum(val, idx)
      out[as.integer(rownames(s))] <- s
    }
    out
  }
  g_c <- add(g_c, p_lo, w * z[, "gl"])
  g_c <- add(g_c, p_hi, w * z[, "gh"])
  # c_k of set t is the sum of exp(lambda_(t, j)) over j < k.
  jac <- matrix(0, n_c, n_set * n_gap)
  for (t in seq_len(n_set)) {
    for (k in seq_len(n_cat - 1L)) {
      for (j in seq_len(n_gap)) if (j <= k - 1L) {
        jac[(t - 1L) * (n_cat - 1L) + k, (t - 1L) * n_gap + j] <- gap[t, j]
      }
    }
  }
  grad <- c(drop(crossprod(setup$Z, g_eta_full)), drop(crossprod(jac, g_c)))
  out <- list(value = sum(w * der$logp) + setup$constant, gradient = grad)
  if (derivatives < 2L) return(out)
  h_eta <- numeric(nrow(setup$Z))
  s <- rowsum(w * z[, "hee"], long$row)
  h_eta[as.integer(rownames(s))] <- s
  h_zz <- crossprod(setup$Z, setup$Z * h_eta)
  m_ec <- matrix(0, nrow(setup$Z), n_c)
  for (side in c("lo", "hi")) {
    idx <- if (side == "lo") p_lo else p_hi
    val <- w * z[, if (side == "lo") "hel" else "heh"]
    ok <- idx > 0L
    if (any(ok)) {
      s <- rowsum(val[ok], paste(long$row[ok], idx[ok]))
      key <- do.call(rbind, strsplit(rownames(s), " "))
      m_ec[cbind(as.integer(key[, 1L]), as.integer(key[, 2L]))] <-
        m_ec[cbind(as.integer(key[, 1L]), as.integer(key[, 2L]))] + s
    }
  }
  h_cc <- matrix(0, n_c, n_c)
  pairs <- list(c("lo", "lo", "hll"), c("hi", "hi", "hhh"),
                c("lo", "hi", "hlh"))
  for (pr in pairs) {
    a <- if (pr[1L] == "lo") p_lo else p_hi
    b <- if (pr[2L] == "lo") p_lo else p_hi
    ok <- a > 0L & b > 0L
    if (!any(ok)) next
    val <- w[ok] * z[ok, pr[3L]]
    for (i in seq_along(val)) {
      h_cc[a[ok][i], b[ok][i]] <- h_cc[a[ok][i], b[ok][i]] + val[i]
      if (pr[1L] != pr[2L]) {
        h_cc[b[ok][i], a[ok][i]] <- h_cc[b[ok][i], a[ok][i]] + val[i]
      }
    }
  }
  h_ll <- crossprod(jac, h_cc %*% jac) + diag(drop(crossprod(jac, g_c)),
                                              n_set * n_gap)
  h_zl <- crossprod(setup$Z, m_ec %*% jac)
  out$hessian <- rbind(cbind(h_zz, h_zl), cbind(t(h_zl), h_ll))
  out
}

#' Which intercepts and cut points the reported boundaries determine
#'
#' The free parameters are the intercepts `mu_a` and the cut points
#' `c_k^(t)`, `k = 2, ..., C - 1`, of every set `t`; `c_1^(t) = 0` in every
#' set. A row of intercept `a` and set `t` that reports boundary `k` observes
#' `F(mu_a + x' beta - c_k^(t))`. With the covariates held fixed, `F` strictly
#' increasing and every reported boundary seen at a probability strictly
#' between 0 and 1, the Jacobian of these probabilities in the free
#' parameters is a positive diagonal matrix times the matrix with one row
#' `e(mu_a) - e(c_k^(t))` per distinct reported triple `(a, t, k)`, where
#' `e(c_1^(t)) = 0`.
#'
#' Read that matrix as the signed incidence matrix of a graph: one node per
#' free parameter, one node `0` standing for every pinned `c_1^(t)`, and an
#' edge `mu_a -- c_k^(t)` (to `0` when `k = 1`) per reported triple, with the
#' column of `0` deleted. A vector `v` is in its null space exactly when
#' `v_u = v_w` along every edge and `v` vanishes on the component of `0`,
#' that is, when `v` is constant on each component and zero on the
#' component of `0`. So the null space is spanned by the indicators of the
#' components that do not contain `0`, the rank is the number of free
#' parameters less the number of such components, and a parameter is
#' determined (its unit vector lies in the row space, orthogonal to the null
#' space) exactly when its component contains `0`. A parameter outside it
#' moves, with the rest of its component, by a common shift that leaves every
#' reported probability unchanged.
#'
#' Slopes add the columns `x_i` to that matrix. They cannot rescue a
#' component without `0`: its indicator, with every slope at 0, is still in
#' the null space, because each row of the component reads a difference of
#' two of its own parameters. They can lose rank, through covariates that
#' alias with intercepts or with a set's cut points, so the full matrix with
#' the slopes is checked for rank after the graph.
#' @param mask Logical matrix, one row per row with patients, `TRUE` where a
#'   column starts a reported group (column 1 always).
#' @param a_index,t_index Each row's intercept and set (integers).
#' @return A list: `determined` (logical, one per free parameter, intercepts
#'   first, then the free cut points of set 1, set 2, ...), `incidence` (the
#'   matrix above) and `component` (the component label of each parameter, 0
#'   for the component of the pinned cut points).
#' @noRd
.ordered_identification <- function(mask, a_index, t_index, n_int, n_set) {
  n_cat <- ncol(mask)
  n_free <- n_cat - 2L
  n_par <- n_int + n_set * n_free
  cut_node <- function(t, k) n_int + (t - 1L) * n_free + (k - 1L)
  edges <- unique(do.call(rbind, lapply(seq_len(nrow(mask)), function(i) {
    k <- which(mask[i, -1L])
    if (!length(k)) return(NULL)
    cbind(a = a_index[i], t = t_index[i], k = k)
  })))
  if (is.null(edges)) edges <- matrix(integer(), 0L, 3L)
  # Union-find over the parameters and node 0 (stored as n_par + 1).
  parent <- seq_len(n_par + 1L)
  find <- function(u) {
    while (parent[u] != u) u <- parent[u]
    u
  }
  incidence <- matrix(0, nrow(edges), n_par)
  for (r in seq_len(nrow(edges))) {
    a <- edges[r, 1L]
    other <- if (edges[r, 3L] == 1L) {
      n_par + 1L
    } else {
      cut_node(edges[r, 2L], edges[r, 3L])
    }
    incidence[r, a] <- 1
    if (other <= n_par) incidence[r, other] <- -1
    ra <- find(a)
    ro <- find(other)
    if (ra != ro) parent[ra] <- ro
  }
  root <- vapply(seq_len(n_par + 1L), find, integer(1))
  component <- match(root[seq_len(n_par)], unique(root[seq_len(n_par)]))
  component[root[seq_len(n_par)] == root[n_par + 1L]] <- 0L
  list(determined = component == 0L, incidence = incidence,
       component = component)
}

# Checks that refuse a fit whose maximum is not finite or not identified,
# read from the data alone. Each names what it found; see .fit_ordered_ml().
.ordered_ml_data_checks <- function(long, mask, Z, a_index, t_index, n_cat,
                                    n_set, set_names, a_names) {
  n_int <- length(a_names)
  n_free <- n_cat - 2L
  id <- .ordered_identification(mask, a_index, t_index, n_int, n_set)
  if (!all(id$determined)) {
    label <- function(j) {
      if (j <= n_int) return(paste0("intercept ", a_names[j]))
      t <- (j - n_int - 1L) %/% n_free + 1L
      k <- (j - n_int - 1L) %% n_free + 2L
      paste0("cut point ", k, if (n_set > 1L) paste0(" of set ", set_names[t]))
    }
    bad <- which(!id$determined)
    first <- bad[id$component[bad] == id$component[bad[1L]]]
    if (length(first) == 1L && first > n_int) {
      t <- (first - n_int - 1L) %/% n_free + 1L
      k <- (first - n_int - 1L) %% n_free + 2L
      in_set <- if (n_set > 1L) paste0(" in cut point set ", set_names[t])
      stop("No row with patients", in_set, " reports the boundary between ",
           "categories ", k, " and ", k + 1L, ", so ", label(first),
           " is not identified.", call. = FALSE)
    }
    if (length(first) == 1L) {
      stop("No row with patients of ", label(first), " reports a boundary ",
           "between categories, so ", label(first), " is not identified.",
           call. = FALSE)
    }
    stop(paste(vapply(first, label, ""), collapse = ", "), " are fixed only ",
         "relative to one another: no chain of reported boundaries through ",
         "shared intercepts and cut point sets reaches a boundary between ",
         "categories 1 and 2, whose cut point is 0, so they are not ",
         "identified.", call. = FALSE)
  }
  # The slopes: the full linear map, one row per row and reported boundary.
  rows <- lapply(seq_len(nrow(mask)), function(i) {
    k <- which(mask[i, -1L])
    if (!length(k)) return(NULL)
    m <- matrix(0, length(k), n_int + n_set * n_free)
    m[, a_index[i]] <- 1
    free <- k >= 2L
    if (any(free)) {
      m[cbind(which(free), n_int + (t_index[i] - 1L) * n_free + k[free] - 1L)] <- -1
    }
    cbind(m, Z[rep(i, length(k)), -seq_len(n_int), drop = FALSE])
  })
  full <- do.call(rbind, rows)
  rank <- qr(full)$rank
  if (rank < ncol(full)) {
    stop("The ordered maximum likelihood design is rank deficient (rank ",
         rank, " of ", ncol(full), " intercepts, cut points and slopes, read ",
         "at the reported boundaries of the rows with patients): a covariate ",
         "is a linear combination of the intercepts, the cut points or the ",
         "other covariates.", call. = FALSE)
  }
  for (t in seq_len(n_set)) {
    g <- long[long$set == t, , drop = FALSE]
    label <- if (n_set > 1L) paste0(" in cut point set ", set_names[t]) else ""
    for (k in seq_len(n_cat - 1L)[-1L]) {
      if (sum(g$count[g$lo >= k]) == 0) {
        stop("Categories ", k + 1L, " to ", n_cat, " are empty", label,
             ": cut point ", k, " diverges to infinity, so the maximum ",
             "likelihood estimate is not finite.", call. = FALSE)
      }
    }
    for (j in seq_len(n_cat - 2L)) {
      above_empty <- j >= 2L && sum(g$count[g$lo == j]) == 0
      below_empty <- sum(g$count[g$hi == j + 1L]) == 0
      if (above_empty || below_empty) {
        stop("The gap between cut points ", j, " and ", j + 1L, label,
             " collapses to 0: no patient", label, " is counted in a group ",
             if (below_empty) paste("that ends at category", j + 1L)
             else paste("that starts at category", j + 1L),
             ", so the maximum likelihood estimate is not finite.",
             call. = FALSE)
      }
    }
  }
  invisible(TRUE)
}

#' Maximum likelihood fit of a cumulative link model
#'
#' Fits `P(Y > k | x) = F(mu_a + x' beta - c_k^(t))` to patient categories
#' or to grouped counts with reported partitions, by `stats::optim()`
#' (BFGS) with the analytic gradient, then Newton steps on the analytic
#' Hessian until the steps vanish. Coordinates: one intercept per level of
#' `intercept`, the slopes, and the log gaps of each cut point set, with
#' `c_1 = 0` in every set. With one set the cut points are shared; with a set
#' per treatment each treatment has its own spacings, and `mu` is then the
#' link value of `P(Y > 1)` in its set.
#'
#' Existence. A fit is refused by name when an intercept or a free cut
#' point is not determined by the reported boundaries (see
#' `.ordered_identification()`: it must be linked, through rows that share
#' intercepts and sets, to a reported boundary between categories 1 and 2,
#' whose cut point is 0 in every set); when the intercepts, cut points and
#' slopes read at the reported boundaries are rank deficient; when the
#' categories above some boundary `k >= 2` are empty in a set (that cut
#' point diverges); when the groups that end at, or start at, the category
#' between two cut points are empty in a set (the gap collapses); and, after
#' the fit, when the Newton steps do not vanish, the information is not
#' positive definite (relative smallest eigenvalue below 1e-10), or a
#' coefficient exceeds 50 on the link scale with the covariates scaled to SD
#' 1. The data checks are exact certificates; the last three are numerical
#' and catch separation by the covariates or intercepts, which they cannot
#' certify exactly.
#' @param counts A matrix of C count columns, `NA` for a category merged into
#'   the reported one below it.
#' @param X A covariate matrix, one row per row of `counts` (may have no
#'   columns).
#' @param intercept A vector giving each row's intercept.
#' @param cut_set A vector giving each row's cut point set (`NULL`: shared).
#' @return A list: `coefficients` (mu, beta, log gaps), `cut` (one row per
#'   set), `vcov` (inverse observed information in those coordinates),
#'   `loglik`, `gradient`, `hessian`, `iterations`.
#' @noRd
.fit_ordered_ml <- function(counts, X = NULL, intercept = NULL,
                            cut_set = NULL, link = "logit",
                            control = list()) {
  link <- .ordered_link(link)
  counts <- as.matrix(counts)
  n_cat <- ncol(counts)
  n <- nrow(counts)
  if (n_cat < 2L || n < 1L) {
    stop("Ordered counts need at least two category columns and one row.",
         call. = FALSE)
  }
  X <- if (is.null(X)) matrix(0, n, 0L) else as.matrix(X)
  if (nrow(X) != n || any(!is.finite(X))) {
    stop("`X` must be finite with one row per row of `counts`.", call. = FALSE)
  }
  intercept <- factor(if (is.null(intercept)) rep(1L, n) else intercept)
  cut_set <- factor(if (is.null(cut_set)) rep(1L, n) else cut_set)
  if (length(intercept) != n || length(cut_set) != n ||
        anyNA(intercept) || anyNA(cut_set)) {
    stop("`intercept` and `cut_set` need one value per row.", call. = FALSE)
  }
  x_names <- colnames(X) %||%
    if (ncol(X)) paste0("x", seq_len(ncol(X))) else character()
  long <- .ordered_long_groups(counts)
  long$set <- as.integer(cut_set)[long$row]
  used <- sort(unique(long$row))
  a_names <- levels(droplevels(intercept[used]))
  a_index <- match(as.character(intercept), a_names)
  mu_dummy <- outer(a_index, seq_along(a_names), "==") * 1
  mu_dummy[is.na(mu_dummy)] <- 0
  # Covariates are centered and scaled for the optimizer and the checks; the
  # coefficients are mapped back.
  center <- colMeans(X[used, , drop = FALSE])
  scale <- vapply(seq_len(ncol(X)), function(j) stats::sd(X[used, j]),
                  numeric(1))
  scale[!is.finite(scale) | scale == 0] <- 1
  Xs <- sweep(sweep(X, 2L, center), 2L, scale, "/")
  Z <- cbind(mu_dummy, Xs)
  n_set <- nlevels(cut_set)
  mask <- !is.na(counts[used, , drop = FALSE])
  .ordered_ml_data_checks(long, mask, Z[used, , drop = FALSE],
                          a_index[used], as.integer(cut_set)[used], n_cat,
                          n_set, levels(cut_set), a_names)
  row_n <- rowSums(counts, na.rm = TRUE)
  constant <- sum(lgamma(row_n + 1)) -
    sum(lgamma(long$count + 1))
  setup <- list(n_cat = n_cat, n_set = n_set, Z = Z, long = long,
                link = link, constant = constant)
  n_gap <- n_cat - 2L
  # Start: each set's pooled exceedance proportions at its boundaries.
  g <- function(q) {
    switch(link, logit = stats::qlogis(q), probit = stats::qnorm(q),
           cloglog = log(-log1p(-q)))
  }
  lam0 <- numeric(0)
  mu0 <- 0
  for (t in seq_len(n_set)) {
    gt <- long[long$set == t, , drop = FALSE]
    q <- vapply(seq_len(n_cat - 1L), function(k) {
      at <- gt$lo >= k | gt$hi <= k
      (sum(gt$count[at & gt$lo >= k]) + 0.5) / (sum(gt$count[at]) + 1)
    }, numeric(1))
    cut0 <- g(q[1L]) - g(q)
    gaps0 <- pmax(diff(cut0), 0.1)
    lam0 <- c(lam0, log(gaps0))
    if (t == 1L) mu0 <- g(q[1L])
  }
  theta0 <- c(rep(mu0, ncol(mu_dummy)), rep(0, ncol(Xs)), lam0)
  ctrl <- utils::modifyList(list(reltol = 1e-12, maxit = 2000L,
                                 newton = 100L, step_tol = 1e-10), control)
  fn <- function(th) {
    v <- .ordered_ml_objective(th, setup)$value
    if (is.finite(v)) -v else .Machine$double.xmax
  }
  gr <- function(th) -.ordered_ml_objective(th, setup, 1L)$gradient
  opt <- stats::optim(theta0, fn, gr, method = "BFGS",
                      control = list(reltol = ctrl$reltol, maxit = ctrl$maxit))
  theta <- opt$par
  cur <- .ordered_ml_objective(theta, setup, 2L)
  converged <- FALSE
  iter <- 0L
  while (iter < ctrl$newton) {
    iter <- iter + 1L
    step <- tryCatch(solve(-cur$hessian, cur$gradient),
                     error = function(e) NULL)
    if (is.null(step) || any(!is.finite(step))) break
    if (max(abs(step)) < ctrl$step_tol) {
      converged <- TRUE
      break
    }
    accepted <- FALSE
    for (halving in 0:30) {
      cand <- theta + step / 2^halving
      new <- .ordered_ml_objective(cand, setup, 2L)
      if (is.finite(new$value) && new$value >= cur$value - 1e-12 *
            abs(cur$value)) {
        accepted <- TRUE
        break
      }
    }
    if (!accepted) break
    theta <- cand
    cur <- new
  }
  p_z <- ncol(Z)
  info <- -cur$hessian
  ev <- tryCatch(eigen(info, symmetric = TRUE, only.values = TRUE)$values,
                 error = function(e) NA_real_)
  pd <- all(is.finite(ev)) && min(ev) > 1e-10 * max(abs(ev), 1)
  big <- max(abs(theta[seq_len(p_z)]),
             if (n_gap) max(exp(theta[-seq_len(p_z)])) else 0)
  if (!converged || !pd || big > 50) {
    stop("The ordered maximum likelihood estimate is not finite or not ",
         "established: ", if (!converged) "the Newton steps did not vanish"
         else if (!pd) "the information is not positive definite"
         else "a coefficient exceeds 50 on the link scale",
         ". The categories are separated by the intercepts or covariates, ",
         "or a cut point diverges or a gap collapses. Use mlumr(), whose ",
         "prior makes the posterior proper.", call. = FALSE)
  }
  # Back to the covariates' own scale: beta = beta_s / scale and every
  # intercept absorbs -sum(beta * center).
  k_mu <- ncol(mu_dummy)
  k_x <- ncol(Xs)
  map <- diag(length(theta))
  if (k_x) {
    bx <- k_mu + seq_len(k_x)
    map[cbind(bx, bx)] <- 1 / scale
    map[seq_len(k_mu), bx] <- matrix(-center / scale, k_mu, k_x, byrow = TRUE)
  }
  est <- drop(map %*% theta)
  vcov <- map %*% solve(info) %*% t(map)
  gap_names <- if (n_gap) {
    as.vector(t(outer(levels(cut_set), seq_len(n_gap), function(s, j) {
      if (n_set > 1L) paste0("log_gap[", s, ",", j, "]")
      else paste0("log_gap[", j, "]")
    })))
  } else {
    character()
  }
  nm <- c(paste0("mu[", a_names, "]"), x_names, gap_names)
  names(est) <- nm
  dimnames(vcov) <- list(nm, nm)
  lam <- matrix(est[-seq_len(k_mu + k_x)], n_set, n_gap, byrow = TRUE)
  cut <- .ordered_cut_matrix(exp(lam))
  dimnames(cut) <- list(levels(cut_set), paste0("c", seq_len(n_cat - 1L)))
  inv_map <- solve(map)
  list(
    coefficients = est,
    cut = cut,
    vcov = vcov,
    loglik = cur$value,
    gradient = drop(t(inv_map) %*% cur$gradient),
    hessian = t(inv_map) %*% cur$hessian %*% inv_map,
    iterations = c(bfgs = unname(opt$counts[["function"]]), newton = iter),
    link = link
  )
}
