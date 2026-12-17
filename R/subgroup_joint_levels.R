# The joint law of a binary split against a split of several levels ------------
#
# A cohort of N patients reports one binary split (a patients in its
# designated level) and one split of L levels (b_1, ..., b_L patients, summing
# to N), with its events overall, in the designated level and in each of the
# L levels. The 2 L cells of the two splits are never reported. With cell
# probabilities `pi` and cell risks `u` (2 by L: row 1 the designated level of
# the binary split, row 2 the rest; column j the j-th level), the event
# margins have the law
#
#   P(r | h) = Z(pi * u, r) Z(pi * (1 - u), h - r) / Z(pi, h),
#
# `Z(w, (a, b)) = sum_x prod_ij w_ij^x_ij / x_ij!` over the 2 by L tables of
# counts `x` with row 1 total `a` and column totals `b`. A table is fixed by
# its first row `k = x[1, ]`, `0 <= k_j <= b_j`, `sum_j k_j = a`, so `Z` is a
# sum over the compositions of `a`, computed by the recursion over columns
#
#   D_0(0) = 0,  D_j(s) = logsumexp_k {D_{j-1}(s - k) + g_j(k)},
#   g_j(k) = k log w_1j + (b_j - k) log w_2j - log k! - log (b_j - k)!,
#
# with `log Z = D_L(a)`, or in product form
#
#   Z(w, h) = [prod_j (w_1j + w_2j)^b_j / b_j!] P(sum_j Y_j = a),
#   Y_j ~ Binomial(b_j, w_1j / (w_1j + w_2j)) independently,
#
# whose last factor is the grouped convolution that
# include/binomial_exact_functions.stan computes. At L = 2, with the columns
# the designated level of a second binary split and its rest, the cells in
# row major order are the cells 11, 10, 01, 00 of `.joint_log_law()`.
#
# This file holds the law (both forms of `Z`, the moments of the first row
# and the score in the log odds ratios), the reported cohort's mixture, the
# cell probabilities of a half line of the binary split's latent score
# against bands of the second split's latent score, the refusal of a nominal
# second split, and the refined table of two tables of one covariate. It is
# not yet wired into set_agd(), add_integration() or mlumr().

# Log scale convolution ---------------------------------------------------------

#' Row-wise log-sum-exp of a matrix
#'
#' A row of `-Inf` stays `-Inf` (no `NaN`).
#' @noRd
.levels_lse_rows <- function(M) {
  if (!nrow(M)) return(numeric(0))
  m <- apply(M, 1L, max)
  out <- rep(-Inf, nrow(M))
  live <- m > -Inf
  if (any(live)) {
    out[live] <- m[live] +
      log(rowSums(exp(M[live, , drop = FALSE] - m[live])))
  }
  out
}

#' Log-sum-exp convolution of two log sequences
#'
#' `out(s) = logsumexp_i {x(i) + y(s - i)}` for `s` in `out_lo:out_hi`,
#' where `x` holds the indices `x_lo, x_lo + 1, ...` and `y` the indices
#' `y_lo, ...`. Each state takes its own maximum, so a state far below the
#' others keeps its precision.
#' @noRd
.levels_conv <- function(x, x_lo, y, y_lo, out_lo, out_hi) {
  if (out_lo > out_hi) return(numeric(0))
  s <- out_lo:out_hi
  i <- x_lo - 1L + seq_along(x)
  M <- outer(s, i, function(s, i) {
    jy <- s - i - y_lo + 1L
    ok <- jy >= 1L & jy <= length(y)
    v <- rep(-Inf, length(s))
    v[ok] <- y[jy[ok]]
    v
  })
  M <- M + rep(x, each = length(s))
  .levels_lse_rows(M)
}

#' The log kernel of one column
#'
#' `g(k) = k lw1 + (b - k) lw2 - log k! - log (b - k)!` for `k` in `0:b`.
#' A count of zero in a cell of weight zero contributes one.
#' @noRd
.levels_kernel <- function(lw1, lw2, b) {
  k <- 0:b
  ifelse(k == 0, 0, k * lw1) + ifelse(b - k == 0, 0, (b - k) * lw2) -
    lfactorial(k) - lfactorial(b - k)
}

# The two forms of Z ------------------------------------------------------------

#' `log Z(w, (a, b))` of a 2 by L table by the recursion over columns
#'
#' The binary labels are swapped when `a > t - a` (`t = sum(b)`), so the
#' recursion runs over at most `t / 2` states. After column `j` only the
#' states reachable from both ends are kept, `max(0, a - (t - B_j)) <= s <=
#' min(a, B_j)`, `B_j = b_1 + ... + b_j`; each transition then takes
#' `max(0, s - u_{j-1}) <= k <= min(b_j, s - l_{j-1})` from the previous
#' live interval `[l_{j-1}, u_{j-1}]`. With `moment`, a backward pass gives
#' the marginal law of each column's count in row 1 under the normalized
#' summands, and its mean `E(x_1j)`.
#' @param logw The log weights, 2 by L (`-Inf` for a weight of zero).
#' @param b The column totals; `a` the row 1 total.
#' @return `log Z`; with `moment`, a list: `log_z` and `mean` (length L,
#'   `NaN` when `Z` is zero). `-Inf` when no table has the margins or every
#'   one has a zero weight.
#' @noRd
.levels_log_z <- function(logw, b, a, moment = FALSE) {
  L <- length(b)
  t <- sum(b)
  fail <- if (moment) list(log_z = -Inf, mean = rep(NaN, L)) else -Inf
  if (any(b < 0) || a < 0 || a > t) return(fail)
  swap <- a > t - a
  if (swap) {
    logw <- logw[2:1, , drop = FALSE]
    a <- t - a
  }
  B <- cumsum(b)
  lo <- pmax(0, a - (t - B))
  hi <- pmin(a, B)
  kern <- lapply(seq_len(L), function(j) {
    .levels_kernel(logw[1L, j], logw[2L, j], b[[j]])
  })
  fwd <- vector("list", L)
  prev <- 0
  p_lo <- 0
  for (j in seq_len(L)) {
    fwd[[j]] <- .levels_conv(prev, p_lo, kern[[j]], 0, lo[[j]], hi[[j]])
    prev <- fwd[[j]]
    p_lo <- lo[[j]]
  }
  log_z <- prev[[1L]]
  if (!moment) return(log_z)
  if (log_z == -Inf) return(fail)
  # Backward: bwd[[j]] over the row 1 count in columns j..L, which must lie
  # in [max(0, a - B_{j-1}), min(a, t - B_{j-1})].
  B0 <- c(0, B)
  b_lo <- pmax(0, a - B0[seq_len(L)])
  b_hi <- pmin(a, t - B0[seq_len(L)])
  bwd <- vector("list", L + 1L)
  bwd[[L + 1L]] <- 0
  nxt_lo <- 0
  for (j in rev(seq_len(L))) {
    bwd[[j]] <- .levels_conv(kern[[j]], 0, bwd[[j + 1L]], nxt_lo, b_lo[[j]],
                             b_hi[[j]])
    nxt_lo <- b_lo[[j]]
  }
  mean <- numeric(L)
  for (j in seq_len(L)) {
    f <- if (j == 1L) 0 else fwd[[j - 1L]]
    f_lo <- if (j == 1L) 0 else lo[[j - 1L]]
    g_lo <- if (j == L) 0 else b_lo[[j + 1L]]
    # rest(m): the other columns hold m = a - k of row 1.
    k <- 0:b[[j]]
    rest <- .levels_conv(f, f_lo, bwd[[j + 1L]], g_lo, a - b[[j]], a)
    lp <- kern[[j]] + rev(rest) - log_z
    mean[[j]] <- sum(k * exp(lp))
  }
  if (swap) mean <- b - mean
  list(log_z = log_z, mean = mean)
}

#' Log probability of a sum of independent binomials, grouped
#'
#' `log P(sum_j Y_j = r)`, `Y_j ~ Binomial(c_j, p_j)` independently, from
#' `lp = log p` and `lq = log(1 - p)`, step for step as
#' `integrated_binomial_exact_lpmf()` in include/binomial_exact_functions.stan:
#' the event and non-event logs are swapped when `r > n - r`, groups certain
#' to be events are taken out of the count, groups certain to be non-events
#' and groups of count zero are skipped, and the convolution keeps the states
#' reachable from both ends.
#' @noRd
.levels_log_poibin <- function(r, lp, lq, c) {
  n <- sum(c)
  if (r < 0 || r > n) return(-Inf)
  swap <- r > n - r
  t <- if (swap) n - r else r
  if (swap) {
    tmp <- lp
    lp <- lq
    lq <- tmp
  }
  live <- logical(length(c))
  for (i in seq_along(c)) {
    if (c[[i]] > 0) {
      if (lq[[i]] == -Inf) {
        t <- t - c[[i]]
      } else if (lp[[i]] > -Inf) {
        live[[i]] <- TRUE
      }
    }
  }
  total <- sum(c[live])
  if (t < 0 || t > total) return(-Inf)
  lp <- lp[live]
  lq <- lq[live]
  cc <- c[live]
  m_live <- length(cc)
  if (m_live == 0L) return(if (t == 0) 0 else -Inf)
  if (t == 0) return(sum(cc * lq))
  after <- rev(cumsum(rev(c(cc[-1L], 0))))
  acc <- rep(-Inf, t + 1L)
  s <- max(0, t - after[[1L]]):min(t, cc[[1L]])
  acc[s + 1L] <- lchoose(cc[[1L]], s) + s * lp[[1L]] + (cc[[1L]] - s) * lq[[1L]]
  cum <- cc[[1L]]
  for (m in seq_len(m_live)[-1L]) {
    fresh <- rep(-Inf, t + 1L)
    s_lo <- if (m == m_live) t else max(0, t - after[[m]])
    s_hi <- if (m == m_live) t else min(t, cum + cc[[m]])
    for (s in seq.int(s_lo, length.out = max(0, s_hi - s_lo + 1))) {
      i <- max(0, s - cum):min(cc[[m]], s)
      terms <- acc[s - i + 1L] + lchoose(cc[[m]], i) + i * lp[[m]] +
        (cc[[m]] - i) * lq[[m]]
      mx <- max(terms)
      fresh[[s + 1L]] <- if (mx == -Inf) -Inf else mx + log(sum(exp(terms - mx)))
    }
    acc <- fresh
    cum <- cum + cc[[m]]
  }
  acc[[t + 1L]]
}

#' `log Z(w, (a, b))` of a 2 by L table in product form
#'
#' `log Z = sum_j [b_j log(w_1j + w_2j) - log b_j!] + log P(sum_j Y_j = a)`,
#' `Y_j ~ Binomial(b_j, p_j)`, with `log p_j = log w_1j - log(w_1j + w_2j)`
#' and `log(1 - p_j) = log w_2j - log(w_1j + w_2j)` (one minus a probability
#' is never formed), by `.levels_log_poibin()`. A column of count zero
#' contributes one; a column of positive count whose two weights are zero
#' makes `Z` zero.
#' @inheritParams .levels_log_z
#' @noRd
.levels_log_z_product <- function(logw, b, a) {
  if (any(b < 0)) return(-Inf)
  L <- length(b)
  lp <- lq <- numeric(L)
  const <- 0
  for (j in seq_len(L)) {
    if (b[[j]] == 0) next
    m <- max(logw[, j])
    if (m == -Inf) return(-Inf)
    ls <- m + log(sum(exp(logw[, j] - m)))
    const <- const + b[[j]] * ls - lfactorial(b[[j]])
    lp[[j]] <- logw[1L, j] - ls
    lq[[j]] <- logw[2L, j] - ls
  }
  const + .levels_log_poibin(a, lp, lq, b)
}

# The law -----------------------------------------------------------------------

#' Check the margins of a 2 by L cohort
#'
#' `h = c(N, a, b_1, ..., b_L)`: whole numbers, `0 <= a <= N`, columns
#' summing to `N`.
#' @noRd
.levels_check_margins <- function(h, L, what) {
  if (length(h) != L + 2L || anyNA(h) || any(h < 0) ||
        any(h != round(h))) {
    stop(sprintf(paste0("Internal error: the %s margins need %d whole ",
                        "counts (total, binary level, %d levels)."),
                 what, L + 2L, L), call. = FALSE)
  }
  if (h[[2L]] > h[[1L]] || sum(h[-(1:2)]) != h[[1L]]) {
    stop(sprintf(paste0("Internal error: the %s margins do not add up: the ",
                        "levels hold %s of %s, the binary level %s."), what,
                 .fmt_cut(sum(h[-(1:2)])), .fmt_cut(h[[1L]]),
                 .fmt_cut(h[[2L]])), call. = FALSE)
  }
  invisible(TRUE)
}

#' The joint law of one cohort's event margins, 2 by L
#'
#' `log P(r | h) = log Z(pi u, r) + log Z(pi (1 - u), h - r) - log Z(pi, h)`
#' (`.levels_log_z()`), cells 2 by L. Multiplying row `i` or column `j` of
#' `pi` by a constant leaves it unchanged, so it depends on `pi` only through
#' the `L - 1` log odds ratios `lambda_j = log(pi_1j pi_2L / (pi_2j pi_1L))`
#' against the last column. With `score`, its derivative in each `lambda_j`
#' at fixed `u`, `E_{pi u, r}(x_1j) + E_{pi (1 - u), h - r}(x_1j) -
#' E_{pi, h}(x_1j)`, is returned as a diagnostic. At `L = 2` this is
#' `.joint_log_law()` with `h = (N, a, b, N - b)`.
#' @param u The cell risks, 2 by L.
#' @param log_pi The cells' log probabilities, 2 by L (`-Inf` for a cell of
#'   probability zero, a structural zero).
#' @param h The patient margins `c(N, a, b_1, ..., b_L)`; `r` the event
#'   margins `c(R, r_a, r_1, ..., r_L)`.
#' @param log_u,log_v The logs of the cell risks and of their complements;
#'   given from the link's log scale they keep the precision of a risk near
#'   zero or one.
#' @return `log P(r | h)`; with `score`, the attribute `score` (length
#'   `L - 1`, `NaN` where the law is zero).
#' @noRd
.levels_log_law <- function(u, log_pi, h, r, score = FALSE, log_u = log(u),
                            log_v = log1p(-u)) {
  if (!is.matrix(u) || nrow(u) != 2L || anyNA(u) || any(u < 0 | u > 1) ||
        !identical(dim(log_pi), dim(u))) {
    stop("Internal error: 2 by L cell risks in [0, 1] and log probabilities are needed.",
         call. = FALSE)
  }
  L <- ncol(u)
  .levels_check_margins(h, L, "patient")
  .levels_check_margins(r, L, "event")
  hb <- h[-(1:2)]
  rb <- r[-(1:2)]
  ev <- .levels_log_z(log_pi + log_u, rb, r[[2L]], moment = score)
  non <- .levels_log_z(log_pi + log_v, hb - rb, h[[2L]] - r[[2L]],
                       moment = score)
  den <- .levels_log_z(log_pi, hb, h[[2L]], moment = score)
  lz <- function(z) if (score) z$log_z else z
  if (lz(den) == -Inf) {
    stop("Internal error: the patient margins are impossible under the ",
         "cell probabilities.", call. = FALSE)
  }
  out <- lz(ev) + lz(non) - lz(den)
  if (score) {
    sc <- if (out == -Inf) rep(NaN, L - 1L) else
      (ev$mean + non$mean - den$mean)[-L]
    attr(out, "score") <- sc
  }
  out
}

#' The reported cohort's shares of the 2 by L cells
#'
#' `q = E_pi(X | h) / N`: the expected cell counts of a cohort with the
#' patient margins `h` under the cell probabilities, from the normalized
#' summands of `Z(pi, h)`: row 1 is `E(x_1j)`, row 2 `b_j - E(x_1j)`. It
#' reproduces every patient margin and does not read the outcomes. At
#' `L = 2` it is `.joint_reported_shares()` in row major order.
#' @return A 2 by L matrix summing to one.
#' @noRd
.levels_reported_shares <- function(log_pi, h) {
  L <- ncol(log_pi)
  .levels_check_margins(h, L, "patient")
  hb <- h[-(1:2)]
  z <- .levels_log_z(log_pi, hb, h[[2L]], moment = TRUE)
  if (z$log_z == -Inf) {
    stop("Internal error: the patient margins are impossible under the ",
         "cell probabilities.", call. = FALSE)
  }
  rbind(z$mean, hb - z$mean) / h[[1L]]
}

#' The transitions of the recursion, counted
#'
#' The number of live states and of transitions (summands of the
#' log-sum-exp) of `.levels_log_z()` for the margins `(a, b)`, after the
#' swap of the binary labels and with the reachability bounds. Every column
#' is counted, the first (one transition per live state) and the last (one
#' state) included.
#' @return `c(states = , transitions = )`.
#' @noRd
.levels_transitions <- function(b, a) {
  t <- sum(b)
  if (a > t - a) a <- t - a
  B <- cumsum(b)
  lo <- pmax(0, a - (t - B))
  hi <- pmin(a, B)
  p_lo <- 0
  p_hi <- 0
  states <- 0
  trans <- 0
  for (j in seq_along(b)) {
    if (lo[[j]] <= hi[[j]]) {
      s <- lo[[j]]:hi[[j]]
      n <- pmin(b[[j]], s - p_lo) - pmax(0, s - p_hi) + 1
      states <- states + length(s)
      trans <- trans + sum(pmax(n, 0))
    }
    p_lo <- lo[[j]]
    p_hi <- hi[[j]]
  }
  c(states = states, transitions = trans)
}

# Cell probabilities --------------------------------------------------------------

#' Log of a bivariate normal rectangle: a half line against a band
#'
#' `log P(W < h, lo < Z2 < hi)` for standard normal scores `W` and `Z2` of
#' correlation `r`, by two independent integrals of log-concave integrands
#' (`.log_concave_integral()`): over the first score, `phi(x) P(lo < Z2 <
#' hi | W = x)` in the distance `t = h - x` from the end (`.log_orthant()`
#' does the same for a half line), with breaks where either end of the
#' conditional interval crosses the steps of `Phi`; and over the band, `phi(y)
#' Phi((h - r y) / s)`, `s = sqrt((1 - r) (1 + r))`. A band that is a half
#' line is an orthant and goes to `.log_orthant()` both ways, as
#' `.joint_cell_pi()` does.
#' @return `c(a = , b = )`, the two evaluations; `-Inf` for an empty
#'   rectangle.
#' @noRd
.levels_log_rect <- function(h, band, r) {
  lo <- band[[1L]]
  hi <- band[[2L]]
  if (h == -Inf || lo >= hi) return(c(a = -Inf, b = -Inf))
  if (lo == -Inf || hi == Inf) {
    if (lo == -Inf && hi == Inf) {
      v <- stats::pnorm(h, log.p = TRUE)
      return(c(a = v, b = v))
    }
    side <- .joint_side(band)
    rr <- side[["sign"]] * r
    return(c(a = .log_orthant(h, side[["at"]], rr),
             b = .log_orthant(side[["at"]], h, rr)))
  }
  if (h == Inf) {
    v <- .log_norm_interval(lo, hi)
    return(c(a = v, b = v))
  }
  if (r == 0) {
    v <- stats::pnorm(h, log.p = TRUE) + .log_norm_interval(lo, hi)
    return(c(a = v, b = v))
  }
  if (abs(r) >= 1) {
    stop("Internal error: a rectangle at a latent correlation of one.",
         call. = FALSE)
  }
  s <- sqrt((1 - r) * (1 + r))
  steps <- c(-40, -10, -3, -1, 0, 1, 3, 5, 8, 10, 40)
  a0 <- (lo - r * h) / s
  b0 <- (hi - r * h) / s
  fa <- function(t) {
    stats::dnorm(h - t, log = TRUE) +
      .log_norm_interval(a0 + (r / s) * t, b0 + (r / s) * t)
  }
  at_a <- c((steps - a0) * s / r, (steps - b0) * s / r)
  a <- .log_concave_integral(fa, 0, max(40, h + 40), at_a)
  fb <- function(y) {
    stats::dnorm(y, log = TRUE) + stats::pnorm((h - r * y) / s, log.p = TRUE)
  }
  y_lo <- max(lo, -40)
  y_hi <- min(hi, 40)
  b <- if (y_lo >= y_hi) -Inf else
    .log_concave_integral(fb, y_lo, y_hi, (h - steps * s) / r)
  c(a = a, b = b)
}

#' The cell probabilities of a binary split against a split of L levels
#'
#' The bivariate normal probability of each cell's rectangle at the latent
#' correlation `rho`: a half line of the binary split's latent score (its
#' designated level and its rest) against a band of the second split's
#' latent score, the band between the latent cut points of a cut continuous
#' covariate or the latent interval of a level of an ordered one
#' (`.subgroup_latent_z()`). Each rectangle is one integral, never a
#' difference of two orthants, so a small cell keeps its relative accuracy;
#' the two evaluations of `.levels_log_rect()` agree on the log scale within
#' `1e-9` (relative to the logarithm when it is below -1) and within `1e-10`
#' in probability. Two further checks: the covariance kernel,
#' `Phi2(h, hi; r) - Phi2(h, lo; r)` with `Phi2(h, k; r) = Phi(h) Phi(k) +
#' H(h, k; r)` (`.bvn_cov_kernel()`), within `1e-10` in absolute terms; and
#' each column's two cells against the probability of its band, within
#' `1e-10`. A row or a level the distribution gives no probability has no
#' interval and its cells are empty (`-Inf`, a structural zero). No floor is
#' applied. At `L = 2`, with the two half lines of a second binary split, it
#' is `.joint_cell_pi()` in row major order.
#' @param z1 The binary split's latent intervals: a list with `level` and
#'   `rest`, each a half line or `NULL`.
#' @param z2 A list of the L levels' latent intervals (`NULL` for an empty
#'   level).
#' @return A list: `log_pi` and `pi` (2 by L), `abs_dev` and `log_dev` (the
#'   largest disagreements of the checks).
#' @noRd
.levels_cell_pi <- function(z1, z2, rho) {
  L <- length(z2)
  log_pi <- matrix(-Inf, 2L, L, dimnames = list(c("level", "rest"), NULL))
  abs_dev <- log_dev <- 0
  rows <- list(z1$level, z1$rest)
  for (i in 1:2) {
    if (is.null(rows[[i]])) next
    side <- .joint_side(rows[[i]])
    for (j in seq_len(L)) {
      band <- z2[[j]]
      if (is.null(band)) next
      # W = sign * Z1 < at; the band of Z2 is unchanged.
      ev <- .levels_log_rect(side[["at"]], band, side[["sign"]] * rho)
      a <- ev[["a"]]
      b <- ev[["b"]]
      if (is.finite(a) || is.finite(b)) {
        log_dev <- max(log_dev, abs(a - b) / max(1, abs(a)))
        abs_dev <- max(abs_dev, abs(exp(a) - exp(b)))
      }
      rr <- side[["sign"]] * rho
      h <- side[["at"]]
      phi2 <- function(k) {
        if (k == -Inf) return(0)
        if (k == Inf) return(stats::pnorm(h))
        stats::pnorm(h) * stats::pnorm(k) + .bvn_cov_kernel(h, k, rr)[["value"]]
      }
      abs_dev <- max(abs_dev, abs(exp(a) - (phi2(band[[2L]]) - phi2(band[[1L]]))))
      log_pi[i, j] <- a
    }
  }
  for (j in seq_len(L)) {
    if (is.null(z2[[j]])) next
    col <- exp(.levels_lse_rows(matrix(log_pi[, j], 1L)))
    band <- exp(.log_norm_interval(z2[[j]][[1L]], z2[[j]][[2L]]))
    abs_dev <- max(abs_dev, abs(col - band))
  }
  if (log_dev > 1e-9 || abs_dev > 1e-10) {
    stop(sprintf(paste0("Internal error: the cell probabilities disagree ",
                        "between evaluations (%.3g on the log scale, %.3g ",
                        "in absolute terms)."), log_dev, abs_dev),
         call. = FALSE)
  }
  list(log_pi = log_pi, pi = exp(log_pi), abs_dev = abs_dev,
       log_dev = log_dev)
}

#' The latent intervals of the levels of a split of several levels
#'
#' For each condition (`.subgroup_interval()`), the interval of the normal
#' score of the covariate's margin at which it holds
#' (`.subgroup_latent_z()`), `NULL` where it holds nowhere. The levels must
#' not overlap on the latent scale.
#' @param ivs The levels' intervals; `d` the covariate's distr(); `row` the
#'   arm's aggregate row.
#' @noRd
.levels_bands <- function(ivs, d, row) {
  z <- lapply(ivs, .subgroup_latent_z, d = d, row = row)
  live <- which(!vapply(z, is.null, logical(1)))
  if (length(live) > 1L) {
    lo <- vapply(z[live], `[[`, numeric(1), 1L)
    hi <- vapply(z[live], `[[`, numeric(1), 2L)
    o <- order(lo)
    if (any(hi[o][-length(o)] > lo[o][-1L])) {
      stop("Internal error: the levels of a split overlap on the latent scale.",
           call. = FALSE)
    }
  }
  z
}

#' Refuse a nominal split of several levels in the joint law
#'
#' The cell probabilities of the joint law are rectangle probabilities of
#' the latent scores of the two split covariates. A nominal covariate has no
#' order and no latent score: add_integration() draws its indicator columns
#' as separate binary margins, which do not form one categorical variable,
#' so its levels are not bands of one score and a single latent correlation
#' does not fix its association with the binary split. The law itself
#' depends on the cells only through the `L - 1` log odds ratios of the
#' binary split against the levels, which a declaration of one correlation
#' per pair of covariates does not supply.
#' @noRd
.levels_refuse_nominal <- function(cov, label) {
  stop(sprintf(paste0(
    "Arm %s splits by `%s` in levels that have no order. The joint law ",
    "(`subgroup_method = \"joint\"`) reads its cells as rectangles of the ",
    "latent scores of the two split covariates, and a nominal covariate has ",
    "no latent score: its association with the binary split is several log ",
    "odds ratios, which the declared latent correlations do not supply. Give ",
    "the levels of an ordered covariate or cuts of a continuous one, or give ",
    "`subgroup_method = \"primary\"`."
  ), label, cov), call. = FALSE)
}

# Two tables of one covariate: the refined table ----------------------------------

#' The canonical positions of cuts on the latent scale of a margin
#'
#' A function of a cut `(value, closed)`, the part `x < value` (`closed`
#' `FALSE`) or `x <= value` (`TRUE`) below it, that returns the upper end of
#' that part's latent interval (`.subgroup_latent_z()`): `-Inf` when it holds
#' nowhere, `Inf` when it holds everywhere. Cuts that hold the same patients
#' under the margin, such as `k <= 1` and `k < 2` for whole `k`, or `x < 50`
#' and `x <= 50` for a continuous `x`, have the same position.
#' @param cov The covariate; `d` its distr(); `row` the arm's aggregate row.
#' @noRd
.refine_latent_key <- function(cov, d, row) {
  function(value, closed) {
    if (value == -Inf) return(-Inf)
    if (value == Inf) return(Inf)
    iv <- list(cov = cov, lo = -Inf, hi = value, lo_closed = FALSE,
               hi_closed = closed, equality = FALSE)
    z <- .subgroup_latent_z(iv, d, row)
    if (is.null(z)) -Inf else z[[2L]]
  }
}

#' The refined table of two or more tables of one covariate
#'
#' Tables that cut one covariate at nested or crossing points are one table
#' of the bands between consecutive distinct cuts. A cut is the part below
#' it, `x < c` or `x <= c`, and each table gives the cumulative count of
#' patients (and of every other count) below each of its own cuts, summed
#' over its rows in order. The refined band between consecutive cuts holds
#' the difference of the cumulative counts, which needs every cut of the
#' refinement to carry a cumulative count of its own in some table; so a
#' table's cut that falls inside a row of every other table is a cut no
#' other table counts, and the cumulative counts at all cuts are read from
#' the tables that have them. Refused: a table whose rows do not partition
#' the line (`.subgroup_partition_gap()`); totals that differ between the
#' tables; two tables with different cumulative counts at one cut, or at
#' two cuts of one canonical position (`key`); and a band whose patients,
#' events or non-events would be negative. A band of zero patients is left
#' out of the refined rows (it adds nothing to the likelihood) and named in
#' the attribute `empty`. No latent association and no `Z` are involved.
#' @param tables A list of data frames, one per table, each with the
#'   condition of each row in `.subgroup` and the counts in `counts`.
#' @param counts The count columns: the patients first, then optionally the
#'   events, whose non-events (patients less events) are checked too.
#' @param key A function of a cut `(value, closed)` giving its canonical
#'   position (`.refine_latent_key()`); by default cuts are ordered by value,
#'   `x < c` before `x <= c`, and are equal only when both agree.
#' @param levels Whether the covariate may be ordered, so that a table of
#'   levels need not reach the ends of the line
#'   (`.subgroup_partition_gap()`); under `key` its ends are checked to
#'   hold no probability.
#' @param label The arm, for messages.
#' @return A data frame: `.subgroup` (each band's condition), the counts,
#'   with the attribute `empty`.
#' @noRd
.refine_same_covariate <- function(tables, counts = c(".n", ".r"),
                                   key = NULL, levels = !is.null(key),
                                   label = "") {
  if (length(tables) < 2L) {
    stop("Internal error: a refined table needs two tables or more.",
         call. = FALSE)
  }
  counts <- intersect(counts, names(tables[[1L]]))
  if (!length(counts) || counts[[1L]] != ".n") {
    stop("Internal error: a refined table needs the patients `.n`.",
         call. = FALSE)
  }
  cov <- NULL
  cuts <- list()
  for (ti in seq_along(tables)) {
    tb <- tables[[ti]]
    iv <- lapply(tb[[".subgroup"]], .subgroup_interval)
    bad <- vapply(iv, is.character, logical(1))
    if (any(bad)) {
      stop(sprintf("In arm %s, condition `%s` cannot be read: %s.", label,
                   tb[[".subgroup"]][[which(bad)[[1L]]]],
                   iv[[which(bad)[[1L]]]]), call. = FALSE)
    }
    cv <- unique(vapply(iv, `[[`, "", "cov"))
    if (length(cv) != 1L || (!is.null(cov) && cv != cov)) {
      stop(sprintf(paste0("In arm %s, the tables of a refined table cut ",
                          "one covariate."), label), call. = FALSE)
    }
    cov <- cv
    gap <- .subgroup_partition_gap(iv, tb[[".subgroup"]], levels = levels)
    o <- .subgroup_order(iv)
    iv <- iv[o]
    # Under a margin a table of levels may leave out the ends that hold no
    # level; the parts below its first row and above its last must then
    # have probability zero.
    if (is.null(gap) && !is.null(key)) {
      k1 <- iv[[1L]]
      kn <- iv[[length(iv)]]
      if (key(k1$lo, !k1$lo_closed) != -Inf) {
        gap <- sprintf("no row holds values below %s", .fmt_cut(k1$lo))
      } else if (is.finite(kn$hi) && key(kn$hi, kn$hi_closed) != Inf) {
        gap <- sprintf("no row holds values above %s", .fmt_cut(kn$hi))
      }
    }
    if (!is.null(gap)) {
      stop(sprintf("In arm %s, the rows of table %d do not partition `%s`: %s.",
                   label, ti, cov, gap), call. = FALSE)
    }
    v <- as.matrix(tb[o, counts, drop = FALSE])
    if (anyNA(v) || any(v < 0) || any(v != round(v))) {
      stop(sprintf("In arm %s, the counts of table %d are not whole counts.",
                   label, ti), call. = FALSE)
    }
    cum <- apply(v, 2L, cumsum)
    if (!is.matrix(cum)) cum <- matrix(cum, nrow = nrow(v))
    k <- length(iv)
    cuts[[ti]] <- data.frame(
      table = ti,
      value = vapply(iv, `[[`, numeric(1), "hi"),
      closed = vapply(iv, `[[`, logical(1), "hi_closed"),
      cum, check.names = FALSE
    )
    names(cuts[[ti]])[-(1:3)] <- counts
    cuts[[ti]]$last <- seq_len(k) == k
  }
  pts <- do.call(rbind, cuts)
  totals <- pts[pts$last, counts, drop = FALSE]
  for (f in counts) {
    if (length(unique(totals[[f]])) > 1L) {
      stop(sprintf(paste0("In arm %s, the tables of `%s` count different ",
                          "totals of `%s`: %s."), label, cov, f,
                   paste(.fmt_cut(totals[[f]]), collapse = ", ")),
           call. = FALSE)
    }
  }
  pts <- pts[!pts$last, , drop = FALSE]
  pts$pos <- if (is.null(key)) {
    match(paste(pts$value, pts$closed),
          unique(paste(pts$value, pts$closed)[order(pts$value, pts$closed)]))
  } else {
    mapply(key, pts$value, pts$closed)
  }
  pts <- pts[order(pts$pos, pts$value, pts$closed), , drop = FALSE]
  total <- unlist(totals[1L, ])
  # One cumulative count per canonical position, equal across the tables
  # and cuts that share it.
  pos <- unique(pts$pos)
  cum <- matrix(NA_real_, length(pos), length(counts),
                dimnames = list(NULL, counts))
  first <- integer(length(pos))
  for (p in seq_along(pos)) {
    at <- which(pts$pos == pos[[p]])
    first[[p]] <- at[[1L]]
    for (f in counts) {
      vals <- pts[[f]][at]
      if (length(unique(vals)) > 1L) {
        i <- at[[which(vals != vals[[1L]])[[1L]]]]
        stop(sprintf(paste0(
          "In arm %s, tables %d and %d of `%s` count different `%s` below ",
          "the same cut (%s below %s%s, %s below %s%s)."
        ), label, pts$table[[at[[1L]]]], pts$table[[i]], cov, f,
        .fmt_cut(vals[[1L]]), if (pts$closed[[at[[1L]]]]) "or at " else "",
        .fmt_cut(pts$value[[at[[1L]]]]), .fmt_cut(pts[[f]][[i]]),
        if (pts$closed[[i]]) "or at " else "", .fmt_cut(pts$value[[i]])),
        call. = FALSE)
      }
      cum[p, f] <- vals[[1L]]
    }
  }
  # A cut at an end of the latent scale holds no patients or all of them.
  ends <- c(which(pos == -Inf & cum[, 1L] != 0),
            which(pos == Inf & cum[, 1L] != total[[1L]]))
  if (length(ends)) {
    i <- first[[ends[[1L]]]]
    stop(sprintf(paste0(
      "In arm %s, table %d of `%s` counts %s patients below %s%s, and the ",
      "distribution of `%s` gives that part %s."
    ), label, pts$table[[i]], cov, .fmt_cut(cum[ends[[1L]], 1L]),
    if (pts$closed[[i]]) "or at " else "", .fmt_cut(pts$value[[i]]), cov,
    if (pos[[ends[[1L]]]] == -Inf) "probability zero" else "probability one"),
    call. = FALSE)
  }
  cum_all <- rbind(0, cum, total)
  inc <- diff(cum_all)
  if (length(counts) > 1L) {
    inc <- cbind(inc, inc[, 1L] - inc[, 2L])
    colnames(inc)[[ncol(inc)]] <- "non-events"
  }
  neg <- which(inc < 0, arr.ind = TRUE)
  if (nrow(neg)) {
    what <- colnames(inc)[[neg[1L, 2L]]]
    what <- switch(what, .n = "patients", .r = "events", what)
    stop(sprintf(paste0(
      "In arm %s, the tables of `%s` do not nest: their cumulative counts ",
      "leave %s %s in a band of the refined table."
    ), label, cov, .fmt_cut(inc[neg[1L, , drop = FALSE]]), what),
    call. = FALSE)
  }
  bounds <- pts[first, c("value", "closed"), drop = FALSE]
  lower <- c(list(NULL), lapply(seq_len(nrow(bounds)), function(i) bounds[i, ]))
  upper <- c(lapply(seq_len(nrow(bounds)), function(i) bounds[i, ]), list(NULL))
  text <- vapply(seq_along(lower), function(i) {
    parts <- character(0)
    if (!is.null(lower[[i]])) {
      parts <- c(parts, sprintf("%s %s %s", cov,
                                if (lower[[i]]$closed) ">" else ">=",
                                .fmt_cut(lower[[i]]$value)))
    }
    if (!is.null(upper[[i]])) {
      parts <- c(parts, sprintf("%s %s %s", cov,
                                if (upper[[i]]$closed) "<=" else "<",
                                .fmt_cut(upper[[i]]$value)))
    }
    paste(parts, collapse = " & ")
  }, "")
  out <- data.frame(.subgroup = text, inc[, counts, drop = FALSE],
                    check.names = FALSE, stringsAsFactors = FALSE)
  empty <- out[[".n"]] == 0
  res <- out[!empty, , drop = FALSE]
  rownames(res) <- NULL
  attr(res, "empty") <- out$.subgroup[empty]
  res
}
