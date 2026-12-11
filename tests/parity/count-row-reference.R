# The likelihoods of a binary aggregate row whose patients are spread over
# weighted profiles, written in R from their definitions. Sourced by the
# layout gate scripts beside layout-reference.R, and by the repository tests
# of these functions. Base R only; not a test file.
#
# A row has n patients and r events. Its profiles are the integration points
# of the row, with event log probabilities `log_p`, non-event log
# probabilities `log_q` (never formed as 1 - p) and log weights `log_w` that
# sum to one on the probability scale. A stratified row has whole counts `c`
# per point, with `log_w = log(c / n)`; a point of count 0 (padding) has
# weight 0. Every function returns log P(R = r).

# log(sum(exp(x))) over the finite terms.
log_sum_exp_ref <- function(x) {
  m <- max(x)
  if (m == -Inf) return(-Inf)
  m + log(sum(exp(x - m)))
}
# log(sum(w * exp(x))): the weighted mean on the log scale.
log_wmean_exp <- function(x, log_w) {
  keep <- log_w > -Inf
  log_sum_exp_ref(x[keep] + log_w[keep])
}

# The plain binomial at the weighted mean probability.
binomial_row_weighted <- function(r, n, log_p, log_q, log_w) {
  lchoose(n, r) + (if (r > 0) r * log_wmean_exp(log_p, log_w) else 0) +
    (if (r < n) (n - r) * log_wmean_exp(log_q, log_w) else 0)
}

# The two-parameter binomial with weighted averages: size
# n* = n * (sum w p)^2 / sum w p^2 and probability p* = sum w p^2 / sum w p,
# with the cases of the unweighted function, read over the points of
# positive weight. `c` are the whole counts of a stratified row, so the
# endpoint case compares counts exactly.
binomial2_row_weighted <- function(r, n, log_p, log_q, c) {
  keep <- c > 0
  log_p <- log_p[keep]
  log_q <- log_q[keep]
  c <- c[keep]
  log_w <- log(c) - log(n)
  N <- length(log_p)
  ones <- log_q == -Inf
  if (all(log_p == -Inf | ones)) {
    return(if (r == sum(c[ones])) 0 else -Inf)
  }
  if (all(log_p == log_p[1L]) && all(log_q == log_q[1L])) {
    return(lchoose(n, r) + (if (r > 0) r * sum(exp(log_w) * log_p) else 0) +
             (if (r < n) (n - r) * sum(exp(log_w) * log_q) else 0))
  }
  m <- max(log_p)
  a <- log_wmean_exp(log_p - m, log_w)
  b <- log_wmean_exp(2 * (log_p - m), log_w)
  n_star <- n * exp(2 * a - b)
  if (n_star < r * (1 - 4 * N * .Machine$double.eps)) return(-Inf)
  if (r == n) return(n * sum(exp(log_w) * log_p))
  log_p_star <- b - a + m
  if (n_star < r) return(r * log_p_star)
  log1m_p_star <- if (log_p_star < -log(2)) {
    log1p(-exp(log_p_star))
  } else {
    log_wmean_exp(log_p + log_q - m, log_w) - a
  }
  lgamma(n_star + 1) - lgamma(r + 1) - lgamma(n_star - r + 1) +
    (if (r > 0) r * log_p_star else 0) + (n_star - r) * log1m_p_star
}

# Log-scale convolution of two log mass vectors on 0, 1, ...
log_convolve <- function(a, b) {
  out <- rep(-Inf, length(a) + length(b) - 1L)
  for (i in seq_along(b)) {
    if (b[i] == -Inf) next
    idx <- seq_along(a) + i - 1L
    hi <- pmax(out[idx], a + b[i])
    lo <- pmin(out[idx], a + b[i])
    out[idx] <- ifelse(hi == -Inf, -Inf, hi + log1p(exp(lo - hi)))
  }
  out
}
# Log masses of the binomial of size k on 0..k from log p and log(1 - p).
log_binomial_masses <- function(k, lp, lq) {
  i <- seq(0, k)
  lchoose(k, i) + ifelse(i == 0, 0, i * lp) + ifelse(i == k, 0, (k - i) * lq)
}

# The three-piece law T(n, mu, V) as a vector of log masses on 0..n:
# Binomial(k, p1) + Bernoulli(ph) + Binomial(n - k - 1, p0) with k = floor(mu),
# h = mu - k, u = mu / n, p_x = (1 - s) u + s x and
# s = sqrt((V0 - V) / (V0 - Vmin)), V0 = n u (1 - u), Vmin = h (1 - h). It has
# mean mu and variance V. `d0` is V0 - V and `abar` is n - mu, given without
# cancellation. Above n / 2 the law is built on the non-events and reversed.
# At or below the floor (V <= Vmin) it is k + Bernoulli(h); `deficit` is how
# far below. The law is mirrored once, on the mean given, as the program
# does: both means can round above n / 2.
three_piece_masses <- function(n, mu, V, d0, abar, mirrored = FALSE) {
  if (!mirrored && mu > n / 2) {
    out <- three_piece_masses(n, abar, V, d0, mu, mirrored = TRUE)
    out$log_mass <- rev(out$log_mass)
    return(out)
  }
  point <- function(at) replace(rep(-Inf, n + 1L), at + 1L, 0)
  if (mu <= 0) return(list(log_mass = point(0), deficit = 0))
  lu <- log(mu) - log(n)
  l1u <- log(abar) - log(n)
  k <- floor(mu)
  h <- mu - k
  hb <- (k + 1) - mu
  v_min <- h * hb
  if (n == 1) return(list(log_mass = c(l1u, lu), deficit = max(0, v_min - V)))
  if (d0 <= 0) return(list(log_mass = log_binomial_masses(n, lu, l1u),
                           deficit = 0))
  g <- V - v_min
  if (g <= 0) {
    out <- point(k)
    if (h > 0) {
      out <- rep(-Inf, n + 1L)
      out[k + 1L] <- log(hb)
      out[k + 2L] <- log(h)
    }
    return(list(log_mass = out, deficit = -g))
  }
  # V0 - Vmin split as (V0 - V) + (V - Vmin), so s and 1 - s come from one
  # split; 1 - s = (V - Vmin) / ((V0 - Vmin) (1 + s)).
  den <- d0 + g
  s <- sqrt(d0 / den)
  ls <- log(s)
  l1s <- log(g) - log(den) - log1p(s)
  lae <- function(a, b) log_sum_exp_ref(c(a, b))
  lp1 <- lae(l1s + lu, ls)
  lq1 <- l1s + l1u
  lph <- lae(l1s + lu, ls + log(h))
  lqh <- lae(l1s + l1u, ls + log(hb))
  lp0 <- l1s + lu
  lq0 <- lae(l1s + l1u, ls)
  out <- log_convolve(log_binomial_masses(k, lp1, lq1), c(lqh, lph))
  if (n - k - 1 > 0) {
    out <- log_convolve(out, log_binomial_masses(n - k - 1, lp0, lq0))
  }
  list(log_mass = out[seq_len(n + 1L)], deficit = 0)
}
# The row's moments from its profiles: mean, n - mean, variance, and V0 - V
# as n sum w (p - u)^2.
row_moments <- function(n, log_p, log_q, log_w) {
  w <- exp(log_w)
  p <- exp(log_p)
  q <- exp(log_q)
  u <- exp(log_wmean_exp(log_p, log_w))
  list(mu = n * u, abar = n * exp(log_wmean_exp(log_q, log_w)),
       V = n * sum(w * p * q), d0 = n * sum(w * (p - u)^2))
}
# The moment likelihood of a row: T at the row's moments, read at r. Equal
# risks give the weighted plain binomial, the same law.
moments_row <- function(r, n, log_p, log_q, log_w) {
  keep <- log_w > -Inf
  if (all(log_p[keep] == log_p[keep][1L]) &&
        all(log_q[keep] == log_q[keep][1L])) {
    return(binomial_row_weighted(r, n, log_p, log_q, log_w))
  }
  mo <- row_moments(n, log_p, log_q, log_w)
  three_piece_masses(n, mo$mu, mo$V, mo$d0, mo$abar)$log_mass[r + 1L]
}

# The exact likelihood of a stratified row: the Poisson binomial of whole
# counts `c`, a grouped log-scale convolution truncated at t = min(r, n - r)
# by swapping the two log probability vectors (1 - p is never formed),
# identical profiles merged, only states reachable from both ends kept,
# deterministic strata taken out, zero counts skipped. Returns the value with
# the number of log_sum_exp terms as attribute "work".
exact_row <- function(r, log_p, log_q, c) {
  done <- function(value, work = 0) structure(value, work = work)
  n <- sum(c)
  if (r < 0 || r > n) return(done(-Inf))
  keep <- c > 0
  log_p <- log_p[keep]
  log_q <- log_q[keep]
  c <- c[keep]
  if (r > n - r) {
    swap <- log_p
    log_p <- log_q
    log_q <- swap
    r <- n - r
  }
  key <- paste(format(log_p, digits = 17), format(log_q, digits = 17))
  first <- !duplicated(key)
  c <- as.numeric(tapply(c, factor(key, levels = unique(key)), sum))
  log_p <- log_p[first]
  log_q <- log_q[first]
  sure <- log_q == -Inf
  never <- log_p == -Inf
  r <- r - sum(c[sure])
  if (r < 0) return(done(-Inf))
  live <- !(sure | never)
  log_p <- log_p[live]
  log_q <- log_q[live]
  c <- c[live]
  if (!length(c)) return(done(if (r == 0) 0 else -Inf))
  if (r > sum(c)) return(done(-Inf))
  if (r == 0) return(done(sum(c * log_q)))
  term <- function(j, i) {
    lchoose(c[j], i) + ifelse(i == 0, 0, i * log_p[j]) +
      ifelse(i == c[j], 0, (c[j] - i) * log_q[j])
  }
  J <- length(c)
  if (J == 1L) return(done(term(1L, r), 1))
  after <- rev(cumsum(rev(c(c[-1L], 0))))
  acc <- rep(-Inf, r + 1)
  states <- seq(max(0, r - after[1L]), min(r, c[1L]))
  acc[states + 1] <- term(1L, states)
  work <- 0
  cum <- c[1L]
  for (j in seq(2L, J)) {
    new <- rep(-Inf, r + 1)
    targets <- if (j == J) r else seq(max(0, r - after[j]), min(r, cum + c[j]))
    for (s in targets) {
      i <- seq(max(0, s - cum), min(c[j], s))
      i <- i[acc[s - i + 1] > -Inf]
      if (!length(i)) next
      new[s + 1] <- log_sum_exp_ref(acc[s - i + 1] + term(j, i))
      work <- work + length(i)
    }
    acc <- new
    cum <- cum + c[j]
  }
  done(acc[r + 1], work)
}
