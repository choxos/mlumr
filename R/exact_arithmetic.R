# Exact arithmetic on stored doubles, for verdicts that must not rest on a
# tolerance. Every finite double is a dyadic rational, so a sum of products
# of stored values is a rational number that error-free transformations can
# represent exactly as an expansion: a vector of doubles whose exact sum is
# the value. A verdict asks only whether such a sum is exactly zero.

#' The sum of two doubles as a value and its rounding error
#'
#' Knuth's TwoSum: `s + e == a + b` exactly, for finite `a`, `b` whose sum
#' does not overflow. Vectorized.
#' @noRd
.eft_two_sum <- function(a, b) {
  s <- a + b
  bb <- s - a
  e <- (a - (s - bb)) + (b - bb)
  list(s = s, e = e)
}

#' Veltkamp's split of a double into two halves of 26 bits
#' @noRd
.eft_split <- function(a) {
  c <- 134217729 * a
  hi <- c - (c - a)
  list(hi = hi, lo = a - hi)
}

#' The product of two doubles as a value and its rounding error
#'
#' Dekker's TwoProduct: `p + e == a * b` exactly when no step overflows and
#' the error term does not underflow, which `.eft_safe()` guarantees.
#' Vectorized.
#' @noRd
.eft_two_product <- function(a, b) {
  p <- a * b
  sa <- .eft_split(a)
  sb <- .eft_split(b)
  e <- ((sa$hi * sb$hi - p) + sa$hi * sb$lo + sa$lo * sb$hi) +
    sa$lo * sb$lo
  list(p = p, e = e)
}

#' Are these factors safe for the error-free transformations?
#'
#' Finite, and every nonzero factor and product between 2^-400 and 2^400 in
#' magnitude, far from overflow in the split and from underflow of the
#' error terms.
#' @noRd
.eft_safe <- function(a, b) {
  x <- c(a, b, a * b)
  x <- abs(x[x != 0])
  all(is.finite(c(a, b))) && all(x >= 2^-400 & x <= 2^400)
}

#' The exact products of two vectors, as an expansion
#' @return A vector of doubles whose exact sum is `sum(a * b)`, or `NULL`
#'   when the factors are outside the safe range.
#' @noRd
.eft_products <- function(a, b) {
  keep <- a != 0 & b != 0
  a <- a[keep]
  b <- b[keep]
  if (!length(a)) return(numeric(0))
  if (!.eft_safe(a, b)) return(NULL)
  tp <- .eft_two_product(a, b)
  c(tp$p, tp$e)
}

#' Is the exact sum of these doubles zero?
#'
#' Distillation: passes of TwoSum along the vector (Ogita, Rump and Oishi's
#' VecSum), dropping zeros, until a pass changes nothing. At that point
#' every element is at most half a unit in the last place of the next, so
#' the exact sum is zero exactly when no element is left. The sum is never
#' rounded on the way: each pass preserves it exactly.
#' @param x A vector of finite doubles whose partial sums do not overflow.
#' @param max_pass Passes allowed before giving up.
#' @return `TRUE`, `FALSE`, or `NA` when `x` is not finite or the passes do
#'   not settle.
#' @noRd
.exact_sum_is_zero <- function(x, max_pass = 2000L) {
  if (is.null(x) || !all(is.finite(x))) return(NA)
  x <- x[x != 0]
  for (pass in seq_len(max_pass)) {
    n <- length(x)
    if (n == 0L) return(TRUE)
    if (n == 1L) return(FALSE)
    x <- x[order(abs(x))]
    old <- x
    for (i in 2:n) {
      ts <- .eft_two_sum(x[[i - 1L]], x[[i]])
      x[[i]] <- ts$s
      x[[i - 1L]] <- ts$e
    }
    if (!all(is.finite(x))) return(NA)
    x <- x[x != 0]
    if (length(x) == length(old) && all(x == old)) {
      return(length(x) == 0L)
    }
  }
  NA
}

#' Rational weights for a null direction found in floating point
#'
#' Each ratio `v / v[p]` is replaced by the first continued fraction
#' convergent within `1e-9` relative of it whose denominator is at most
#' `max_den`; ratios below `1e-9` in magnitude are 0. The weights are the
#' ratios times the least common multiple of their denominators.
#' @param v A numeric vector; `v[p]` is not 0.
#' @param max_den The largest denominator, 2^20.
#' @return Integer-valued doubles of magnitude at most 2^40, with weight `p`
#'   positive, or `NULL` when a ratio has no such convergent or the weights
#'   would exceed 2^40.
#' @noRd
.rational_weights <- function(v, p, max_den = 2^20) {
  r <- v / v[[p]]
  r[abs(r) < 1e-9] <- 0
  num <- den <- numeric(length(r))
  for (i in seq_along(r)) {
    if (r[[i]] == 0) {
      num[[i]] <- 0
      den[[i]] <- 1
      next
    }
    cf <- .convergent(r[[i]], max_den)
    if (is.null(cf)) return(NULL)
    num[[i]] <- cf[[1L]]
    den[[i]] <- cf[[2L]]
  }
  lcm <- 1
  for (d in den) {
    lcm <- lcm / .gcd(lcm, d) * d
    if (lcm > 2^40) return(NULL)
  }
  w <- num * (lcm / den)
  if (any(abs(w) > 2^40) || any(w != round(w))) return(NULL)
  w
}

#' The first continued fraction convergent of `x` within 1e-9 relative
#' @return `c(numerator, denominator)`, or `NULL` past `max_den`.
#' @noRd
.convergent <- function(x, max_den) {
  h <- c(0, 1)
  k <- c(1, 0)
  y <- x
  for (i in seq_len(60L)) {
    a <- floor(y)
    hn <- a * h[[2L]] + h[[1L]]
    kn <- a * k[[2L]] + k[[1L]]
    if (kn > max_den) return(NULL)
    if (abs(hn / kn - x) <= 1e-9 * max(1, abs(x))) return(c(hn, kn))
    h <- c(h[[2L]], hn)
    k <- c(k[[2L]], kn)
    frac <- y - a
    if (frac == 0) return(NULL)
    y <- 1 / frac
  }
  NULL
}

#' Greatest common divisor of two positive integer-valued doubles
#' @noRd
.gcd <- function(a, b) {
  while (b != 0) {
    t <- b
    b <- a %% b
    a <- t
  }
  a
}

#' An expansion with its components settled and its zeros dropped
#'
#' The same distillation as `.exact_sum_is_zero()`, returning the settled
#' components, whose exact sum is unchanged; `NULL` when the passes do not
#' settle or a value is not finite.
#' @noRd
.exp_compress <- function(x, max_pass = 2000L) {
  if (is.null(x) || !all(is.finite(x))) return(NULL)
  x <- x[x != 0]
  for (pass in seq_len(max_pass)) {
    n <- length(x)
    if (n <= 1L) return(x)
    x <- x[order(abs(x))]
    old <- x
    for (i in 2:n) {
      ts <- .eft_two_sum(x[[i - 1L]], x[[i]])
      x[[i]] <- ts$s
      x[[i - 1L]] <- ts$e
    }
    if (!all(is.finite(x))) return(NULL)
    x <- x[x != 0]
    if (length(x) == length(old) && all(x == old)) return(x)
  }
  NULL
}

#' The exact product of two expansions, settled
#' @return An expansion, or `NULL` outside the safe range.
#' @noRd
.exp_mul <- function(a, b) {
  if (is.null(a) || is.null(b)) return(NULL)
  if (!length(a) || !length(b)) return(numeric(0))
  g <- expand.grid(i = seq_along(a), j = seq_along(b))
  tm <- .eft_products(a[g$i], b[g$j])
  if (is.null(tm)) return(NULL)
  .exp_compress(tm)
}

#' The exact sum of expansions, settled
#' @noRd
.exp_add <- function(...) {
  parts <- list(...)
  if (any(vapply(parts, is.null, logical(1)))) return(NULL)
  .exp_compress(unlist(parts))
}

#' The exact determinant of a small matrix of expansions
#'
#' Leibniz's formula over the permutations, every product exact.
#' @param m A list matrix (`m[[i, j]]` an expansion), square, at most 6 by
#'   6.
#' @return An expansion, or `NULL`.
#' @noRd
.exp_det <- function(m) {
  n <- nrow(m)
  if (n == 0L) return(1)
  if (n > 6L) return(NULL)
  perms <- .permutations(n)
  out <- list()
  for (r in seq_len(nrow(perms))) {
    prod <- 1
    for (i in seq_len(n)) {
      prod <- .exp_mul(prod, m[[i, perms[r, i]]])
      if (is.null(prod)) return(NULL)
      if (!length(prod)) break
    }
    if (length(prod)) {
      out[[length(out) + 1L]] <- if (.perm_sign(perms[r, ]) > 0) prod else
        -prod
    }
  }
  .exp_compress(unlist(out))
}

#' All permutations of `1:n`, one per row
#' @noRd
.permutations <- function(n) {
  if (n == 1L) return(matrix(1L, 1L, 1L))
  sub <- .permutations(n - 1L)
  do.call(rbind, lapply(seq_len(n), function(k) {
    cbind(k, matrix(setdiff(seq_len(n), k)[sub], nrow(sub)))
  }))
}

#' The sign of a permutation
#' @noRd
.perm_sign <- function(p) {
  s <- 1
  p <- as.integer(p)
  for (i in seq_along(p)) {
    while (p[[i]] != i) {
      j <- p[[i]]
      p[c(i, j)] <- p[c(j, i)]
      s <- -s
    }
  }
  s
}
