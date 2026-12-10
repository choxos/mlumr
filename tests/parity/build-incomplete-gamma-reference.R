#!/usr/bin/env Rscript
# High-precision reference values for the incomplete gamma log tails and the
# gamma and generalized gamma likelihoods of inst/stan/include/
# survival_functions.stan, written to
# tests/testthat/incomplete-gamma-reference.rds so that the tests need no
# Rmpfr.
#
# Usage:
#   Rscript tests/parity/build-incomplete-gamma-reference.R [OUTPUT.rds]
#
# Every value is computed at the exact double inputs the Stan functions
# receive, in 256-bit arithmetic:
#
# * log P(k, x) by its series sum_n x^n / ((k + 1) ... (k + n)) where
#   x <= max(k, 1) + 10 sqrt(k), with 128 more bits, and log Q(k, x) by
#   Legendre's continued fraction above that; the other tail is
#   log1p(-exp()) of the first. Where it is fast (x at most k, shapes up to 1e6), MPFR's own
#   incomplete gamma is computed as well and must agree to 1e-60.
# * Derivatives in log k (x or z fixed) and in log x or eta by central
#   differences at the step 2^-100; every seventh row is recomputed at 512
#   bits and the step 2^-101 and must agree to 1e-30. The derivatives of the
#   two log tails in log x are also formed exactly, as -x f_k(x) / Q and
#   x f_k(x) / P with f_k the unit-rate gamma density, and the differences
#   must agree with them.
#
# The grid follows the shapes 1e-12, 0.1, 1, 7, 20, 100, 400, 499, 500, 501,
# 500.5, 2500.5 and every decade from 1e3 to 1e8; at each, x = k + s sqrt(k)
# for s in 0, +-1, +-4, +-8, +-40, the ratios x / k from 0.01 to 10 on both
# sides of the switches at 0.8 and 1.2, the switch x = k + max(1, sqrt(k)) of
# shapes up to 500 on both sides, and log x = -800, where x underflows.

suppressMessages(library(Rmpfr))
args <- commandArgs(trailingOnly = TRUE)
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
if (length(script) != 1L) stop("Run this script with Rscript.")
parity_dir <- normalizePath(dirname(script), mustWork = TRUE)
out_file <- if (length(args)) args[[1L]] else
  file.path(parity_dir, "..", "testthat", "incomplete-gamma-reference.rds")

bits <- 256
step_bits <- 100

# ---- log tails in multiple precision ------------------------------------------

log_p_series <- function(k, x, prec) {
  chunk <- 4096L
  total <- mpfr(1, prec)
  last <- mpfr(1, prec)
  n0 <- 0
  repeat {
    r <- x / (k + mpfr(n0 + seq_len(chunk), prec))
    t <- last * cumprod(r)
    total <- total + sum(t)
    last <- t[chunk]
    n0 <- n0 + chunk
    if (r[chunk] < 1 && last < total * mpfr(2, prec)^(-prec - 16)) break
  }
  k * log(x) - x - lgamma(k + 1) + log(total)
}

log_q_fraction <- function(k, x, prec) {
  tiny <- mpfr(2, prec)^(-4 * prec)
  stop_at <- mpfr(2, prec)^(-prec + 4)
  b <- x + 1 - k
  c <- 1 / tiny
  d <- 1 / b
  h <- d
  i <- 0
  repeat {
    i <- i + 1
    an <- -i * (i - k)
    b <- b + 2
    d <- an * d + b
    if (abs(d) < tiny) d <- tiny
    c <- b + an / c
    if (abs(c) < tiny) c <- tiny
    d <- 1 / d
    del <- d * c
    h <- h * del
    if (abs(del - 1) < stop_at) break
    if (i > 1e6) stop("The continued fraction did not converge.")
  }
  -x + k * log(x) - lgamma(k) + log(h)
}

# Both log tails, c(log P, log Q), at mpfr k and x: the series up to ten
# standard deviations above the shape, where it converges faster than the
# fraction, carrying 128 more bits so that Q = 1 - P keeps the precision asked
# for; the fraction beyond.
log_tails <- function(k, x, prec) {
  if (x <= max(k, mpfr(1, prec)) + 10 * sqrt(k)) {
    wide <- prec + 128L
    lp <- log_p_series(mpfr(k, wide), mpfr(x, wide), wide)
    lq <- log1p(-exp(lp))
    lp <- roundMpfr(lp, prec)
    lq <- roundMpfr(lq, prec)
  } else {
    lq <- log_q_fraction(k, x, prec)
    lp <- log1p(-exp(lq))
  }
  c(lp, lq)
}

# ---- likelihoods in multiple precision ---------------------------------------

# The incomplete gamma argument and the log density of `dist` 8 (gamma, shape
# k) or 9 (generalized gamma, second shape k) at time t.
gamma_argument <- function(dist, t, eta, sigma, k) {
  if (dist == 8) return(t * exp(-eta))
  z <- (log(t) - eta) / sigma
  k * exp(z / sqrt(k))
}
log_density <- function(dist, t, eta, sigma, k) {
  x <- gamma_argument(dist, t, eta, sigma, k)
  if (dist == 8) return((k - 1) * log(x) - x - lgamma(k) - eta)
  -log(sigma) - log(t) - 0.5 * log(k) + k * log(x) - x - lgamma(k)
}
log_diff <- function(a, b) a + log1p(-exp(b - a))

# The row log likelihood of surv_ll_status() (kind "status") or the log
# hazard (kind "hazard"), as a function of the shape k and eta.
row_value <- function(row, k, eta, prec) {
  m <- function(v) mpfr(v, prec)
  sigma <- m(row$sigma)
  tails <- function(t) log_tails(k, gamma_argument(row$dist, m(t), eta, sigma, k), prec)
  surv_entry <- if (row$t_entry > 0) tails(row$t_entry)[[2L]] else m(0)
  if (row$kind == "hazard") {
    return(log_density(row$dist, m(row$t), eta, sigma, k) - tails(row$t)[[2L]])
  }
  at <- tails(row$t)
  # The probability of (lower, t], as the difference of whichever tail is
  # the smaller at both ends: far in the upper tail both lower tails round
  # to one even at this precision.
  interval <- function(lower) {
    low <- tails(lower)
    if (at[[1L]] < log(m(0.5))) {
      log_diff(at[[1L]], low[[1L]])
    } else {
      log_diff(low[[2L]], at[[2L]])
    }
  }
  switch(as.character(row$status),
         "0" = at[[2L]] - surv_entry,
         "1" = log_density(row$dist, m(row$t), eta, sigma, k) - surv_entry,
         "2" = if (row$t_entry > 0) interval(row$t_entry) - surv_entry else at[[1L]],
         "3" = interval(row$t_lower) - surv_entry)
}

# ---- grid of the log tails -----------------------------------------------------

shapes <- c(1e-12, 0.1, 1, 7, 20, 100, 400, 499, 500, 501, 500.5, 2500.5,
            10^(3:8))
tail_grid <- do.call(rbind, lapply(shapes, function(k) {
  s <- c(0, -1, 1, -4, 4, -8, 8, -40, 40)
  x <- c(k + s * sqrt(k),
         k * c(0.01, 0.1, 0.5, 0.79, 0.81, 0.9, 1.1, 1.19, 1.21, 2, 10))
  if (k <= 500) x <- c(x, (k + max(1, sqrt(k))) * (1 + c(-1e-9, 1e-9)))
  x <- unique(x[x > 0])
  data.frame(k = k, log_x = c(log(x), -800))
}))

tail_row <- function(k, log_x, prec, step) {
  m <- function(v) mpfr(v, prec)
  kk <- m(k)
  lx <- m(log_x)
  h <- m(2)^(-step)
  at <- function(kv, lxv) log_tails(kv, exp(lxv), prec)
  mid <- at(kk, lx)
  dk <- (at(kk * exp(h), lx) - at(kk * exp(-h), lx)) / (2 * h)
  dx <- (at(kk, lx + h) - at(kk, lx - h)) / (2 * h)
  # x f_k(x) on the log scale.
  log_xf <- kk * lx - exp(lx) - lgamma(kk)
  list(mid = mid, dk = dk, dx = dx,
       dx_exact = c(exp(log_xf - mid[[1L]]), -exp(log_xf - mid[[2L]])))
}

rel <- function(a, b) {
  max(as.numeric(abs(a - b) / pmax(abs(b), mpfr(1e-300, getPrec(b)[1L]))))
}

cat(sprintf("%d log tail rows\n", nrow(tail_grid)))
tails <- vector("list", nrow(tail_grid))
for (i in seq_len(nrow(tail_grid))) {
  k <- tail_grid$k[i]
  log_x <- tail_grid$log_x[i]
  r <- tail_row(k, log_x, bits, step_bits)
  if (rel(r$dx, r$dx_exact) > 1e-30) stop("Row ", i, ": x derivative disagrees.")
  if (i %% 7L == 1L) {
    r2 <- tail_row(k, log_x, 2L * bits, step_bits + 1L)
    if (rel(r2$mid, r$mid) > 1e-60 || rel(r2$dk, r$dk) > 1e-30) {
      stop("Row ", i, ": the shape derivative moved with precision or step.")
    }
  }
  if (exp(log_x) <= k && k <= 1e6 && log_x > -700) {
    a <- mpfr(k, bits)
    q <- igamma(a, exp(mpfr(log_x, bits))) / gamma(a)
    lq <- as.numeric(r$mid[[2L]])
    if (abs(as.numeric(log(q) - r$mid[[2L]])) > 1e-60 * max(1, abs(lq))) {
      stop("Row ", i, ": the series disagrees with MPFR's incomplete gamma.")
    }
  }
  tails[[i]] <- data.frame(
    k = k, log_x = log_x,
    log_p = as.numeric(r$mid[[1L]]), log_q = as.numeric(r$mid[[2L]]),
    dlog_p_dlog_k = as.numeric(r$dk[[1L]]), dlog_q_dlog_k = as.numeric(r$dk[[2L]]),
    dlog_p_dlog_x = as.numeric(r$dx_exact[[1L]]),
    dlog_q_dlog_x = as.numeric(r$dx_exact[[2L]])
  )
  if (i %% 25L == 0L) cat(sprintf("  %d rows, shape %g\n", i, k))
}
tails <- do.call(rbind, tails)

# ---- grid of the likelihoods ---------------------------------------------------

# Generalized gamma rows at fixed z = (log t - eta) / sigma, gamma rows at
# fixed x = t exp(-eta), each at eta = 0.3 and sigma = 0.7: right censored,
# event, left censored and interval censored without entry, the four with
# entry, and the log hazard.
row_grid <- function(dist, k, w) {
  eta <- 0.3
  sigma <- 0.7
  time_of <- function(v) {
    if (dist == 9) exp(eta + sigma * v) else exp(eta) * v * k
  }
  lower <- function(v) if (dist == 9) v - 0.5 else v * 0.9
  entry <- function(v) if (dist == 9) v - 1 else v * 0.8
  base <- expand.grid(status = 0:3, entered = c(FALSE, TRUE))
  rows <- data.frame(dist = dist, k = k, w = w, kind = "status",
                     status = base$status, eta = eta, sigma = sigma,
                     t = time_of(w), t_lower = 0, t_entry = 0)
  rows$t_lower[rows$status == 3] <- time_of(lower(w))
  rows$t_entry[base$entered] <- time_of(entry(w))
  rows$t_lower[rows$status == 2 & base$entered] <- rows$t_entry[rows$status == 2 & base$entered]
  rbind(rows, data.frame(dist = dist, k = k, w = w, kind = "hazard", status = 1L,
                         eta = eta, sigma = sigma, t = time_of(w), t_lower = 0,
                         t_entry = 0))
}
lik_grid <- rbind(
  do.call(rbind, lapply(c(400, 501, 2000, 1e4, 1e5, 1e6, 1e8), function(k) {
    z <- c(-8, -2, -0.3, 0.3, 2, 8)
    if (k == 1e6) z <- c(z, -40, 40)
    # Fewer rows at 1e8, where each evaluation takes seconds.
    if (k == 1e8) z <- c(-40, -2, 0.3, 40)
    do.call(rbind, lapply(z, function(v) row_grid(9, k, v)))
  })),
  do.call(rbind, lapply(c(501, 1e4, 1e6), function(k) {
    do.call(rbind, lapply(c(0.7, 1, 1.3), function(v) row_grid(8, k, v)))
  }))
)

lik_row <- function(row, prec, step) {
  m <- function(v) mpfr(v, prec)
  h <- m(2)^(-step)
  k <- m(row$k)
  eta <- m(row$eta)
  f <- function(kv, ev) row_value(row, kv, ev, prec)
  list(mid = f(k, eta),
       dk = (f(k * exp(h), eta) - f(k * exp(-h), eta)) / (2 * h),
       de = (f(k, eta + h) - f(k, eta - h)) / (2 * h))
}

cat(sprintf("%d likelihood rows\n", nrow(lik_grid)))
liks <- vector("list", nrow(lik_grid))
for (i in seq_len(nrow(lik_grid))) {
  row <- lik_grid[i, ]
  r <- lik_row(row, bits, step_bits)
  if (i %% 7L == 1L) {
    r2 <- lik_row(row, 2L * bits, step_bits + 1L)
    if (rel(r2$dk, r$dk) > 1e-30 || rel(r2$de, r$de) > 1e-30) {
      stop("Likelihood row ", i, ": a derivative moved with precision or step.")
    }
  }
  liks[[i]] <- cbind(row, value = as.numeric(r$mid),
                     dvalue_dlog_k = as.numeric(r$dk),
                     dvalue_deta = as.numeric(r$de))
  if (i %% 50L == 0L) cat(sprintf("  %d rows\n", i))
}
liks <- do.call(rbind, liks)
rownames(liks) <- NULL

stopifnot(all(is.finite(as.matrix(tails))), all(is.finite(liks$value)),
          all(is.finite(liks$dvalue_dlog_k)), all(is.finite(liks$dvalue_deta)))
saveRDS(list(tails = tails, likelihoods = liks,
             meta = list(bits = bits, step = 2^-step_bits,
                         rmpfr = as.character(utils::packageVersion("Rmpfr")),
                         created = format(Sys.Date()))),
        out_file, version = 2)
cat(sprintf("Wrote %d log tail rows and %d likelihood rows to %s\n",
            nrow(tails), nrow(liks), normalizePath(out_file)))
