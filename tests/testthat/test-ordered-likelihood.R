# The cumulative link likelihood of R/ordered.R, against closed forms and
# against sums of category probabilities. The multiple precision comparison
# lives in tests/repo/test-ordered-reference.R.

links <- c("logit", "probit", "cloglog")
cdf <- function(z, link) {
  switch(link, logit = stats::plogis(z), probit = stats::pnorm(z),
         cloglog = -expm1(-exp(z)))
}
log_surv <- function(z, link) {
  switch(link, logit = stats::plogis(-z, log.p = TRUE),
         probit = stats::pnorm(-z, log.p = TRUE), cloglog = -exp(z))
}
log_sum <- function(a) {
  m <- max(a)
  if (!is.finite(m)) return(m)
  m + log(sum(exp(a - m)))
}

test_that("a reported zero and an unreported category are different data", {
  a <- .ordered_groups(c(10, 0, 20))
  b <- .ordered_groups(c(10, NA, 20))
  expect_equal(a$lo, c(0L, 1L, 2L))
  expect_equal(a$hi, c(1L, 2L, 3L))
  # NA merges category 2 into the reported category below it.
  expect_equal(b$lo, c(0L, 2L))
  expect_equal(b$hi, c(2L, 3L))
  for (link in links) {
    la <- .ordered_row_loglik(c(10, 0, 20), c(-0.4, 0.3, 1.1), 0.8, link)
    lb <- .ordered_row_loglik(c(10, NA, 20), c(-0.4, 0.3, 1.1), 0.8, link)
    expect_true(is.finite(la) && is.finite(lb))
    # Both rows share the coefficient 30! / (10! 20!); the second reads
    # categories 1 and 2 as one group, so it is the more probable.
    mass <- exp(.ordered_log_category_mass(c(-0.4, 0.3, 1.1), 0.8, link)$log_mass)
    coef <- lgamma(31) - lgamma(11) - lgamma(21)
    expect_equal(la, coef + 10 * log(mass[1]) + 20 * log(mass[3]),
                 tolerance = 1e-12)
    expect_equal(lb, coef + 10 * log(mass[1] + mass[2]) + 20 * log(mass[3]),
                 tolerance = 1e-12)
    expect_gt(lb, la)
  }
})

test_that("a row must report its first category and whole counts", {
  expect_error(.ordered_groups(c(NA, 3, 4)), "first one")
  expect_error(.ordered_groups(c(2, -1, 4)), "whole numbers")
  expect_error(.ordered_groups(c(2, 1.5, 4)), "whole numbers")
})

test_that("a group's probability is the sum of its categories for every contiguous partition", {
  set.seed(2026)
  worst <- 0
  for (link in links) {
    for (n_cat in 2:5) {
      gap <- stats::rexp(n_cat - 2L, 0.7)
      eta <- c(stats::rnorm(6, 0, 3), -12, 12)
      cat_lp <- sapply(seq_len(n_cat), function(j) {
        .ordered_group_log_prob(eta, j - 1L, j, gap, link)
      })
      cat_lp <- matrix(cat_lp, nrow = length(eta))
      # Every contiguous partition is a choice of which of the C - 1
      # boundaries are reported.
      for (code in 0:(2^(n_cat - 1L) - 1L)) {
        rep_b <- which(bitwAnd(code, 2^(seq_len(n_cat - 1L) - 1L)) > 0)
        edges <- c(0L, rep_b, n_cat)
        for (g in seq_len(length(edges) - 1L)) {
          lo <- edges[g]
          hi <- edges[g + 1L]
          got <- .ordered_group_log_prob(eta, lo, hi, gap, link)
          want <- apply(cat_lp[, (lo + 1L):hi, drop = FALSE], 1L, log_sum)
          worst <- max(worst, abs(got - want) / pmax(1, abs(want)))
        }
      }
    }
  }
  expect_lt(worst, 1e-13)
})

test_that("a row's likelihood is invariant to how its partition is written", {
  set.seed(2026)
  for (link in links) {
    eta <- stats::rnorm(9, 0.3, 1.5)
    w <- stats::runif(9)
    gap <- c(0.4, 1.3, 0.2)
    full <- c(6, 3, 0, 9, 2)
    mass <- exp(.ordered_log_category_mass(eta, gap, link, w)$log_mass)
    for (counts in list(full, c(6, NA, NA, 9, 2), c(6, 3, NA, NA, NA),
                        c(20, NA, NA, NA, NA), c(6, 3, 0, NA, 11))) {
      starts <- which(!is.na(counts))
      ends <- c(starts[-1L] - 1L, 5L)
      p <- mapply(function(a, b) sum(mass[a:b]), starts, ends)
      r <- counts[starts]
      want <- lgamma(sum(r) + 1) - sum(lgamma(r + 1)) +
        sum(ifelse(r > 0, r * log(p), 0))
      expect_equal(.ordered_row_loglik(counts, eta, gap, link, w), want,
                   tolerance = 1e-12)
    }
  }
})

test_that("two categories give the binary model, patient and row", {
  set.seed(2026)
  eta <- stats::rnorm(40, 0, 4)
  for (link in links) {
    p <- cdf(eta, link)
    expect_equal(.ordered_patient_loglik(rep(2L, 40), eta, numeric(0), link),
                 log(p), tolerance = 1e-12)
    expect_equal(.ordered_patient_loglik(rep(1L, 40), eta, numeric(0), link),
                 log_surv(eta, link), tolerance = 1e-12)
    pts <- eta[1:8]
    pbar <- mean(cdf(pts, link))
    expect_equal(.ordered_row_loglik(c(13, 7), pts, numeric(0), link),
                 stats::dbinom(7, 20, pbar, log = TRUE), tolerance = 1e-12)
  }
})

test_that("averaging keeps a middle category the averaged tails lose", {
  # Points -50 and 50 with cuts 0 and 1: both averaged log tails are log 0.5
  # to the last bit, so their difference is 0, while the middle category's
  # mean probability is 2.266669e-22.
  eta <- c(-50, 50)
  lm <- .ordered_log_category_mass(eta, 1, "logit")
  expect_equal(lm$log_mass[2], log(2.266669e-22), tolerance = 1e-7)
  expect_equal(lm$log_mass[2], -49.84, tolerance = 1e-4)
  tails <- log(colMeans(stats::plogis(outer(eta, c(0, 1), "-"))))
  expect_identical(exp(tails[1]) - exp(tails[2]), 0)
  expect_equal(.ordered_row_loglik(c(0, 1, 0), eta, 1, "logit"),
               lm$log_mass[2], tolerance = 1e-12)
})

test_that("masses normalize and the tails rebuilt from them are the cumulative probabilities", {
  set.seed(2026)
  for (link in links) {
    eta <- stats::rnorm(12, 0, 2)
    gap <- c(0.5, 0.01, 2)
    w <- stats::runif(12)
    lm <- .ordered_log_category_mass(eta, gap, link, w)
    expect_equal(log_sum(lm$log_mass), 0, tolerance = 1e-13)
    for (k in 1:4) {
      above <- log(sum(w * exp(.ordered_group_log_prob(eta, k, 5L, gap,
                                                       link))) / sum(w))
      below <- log(sum(w * exp(.ordered_group_log_prob(eta, 0L, k, gap,
                                                       link))) / sum(w))
      expect_equal(lm$log_exceed[k], above, tolerance = 1e-12)
      expect_equal(lm$log_below[k], below, tolerance = 1e-12)
    }
  }
})

test_that("points of weight 0 and groups with no patients are not evaluated", {
  for (link in links) {
    # A point of weight 0 whose predictor would poison the mean.
    with0 <- .ordered_row_loglik(c(3, 4, 5), c(0.2, NaN, 1), 0.7, link,
                                 weights = c(1, 0, 2))
    without <- .ordered_row_loglik(c(3, 4, 5), c(0.2, 1), 0.7, link,
                                   weights = c(1, 2))
    expect_equal(with0, without, tolerance = 1e-14)
    # An empty group whose probability is 0 to double precision.
    expect_true(is.finite(.ordered_row_loglik(c(5, 0, 0), c(-800, -900), 0.7,
                                              link)))
  }
})

test_that("interval derivatives match finite differences of the log probability", {
  set.seed(2026)
  for (link in links) {
    x <- stats::runif(30, -6, 6)
    d <- stats::runif(30, 0.05, 3)
    der <- .ordered_interval_derivatives(x, d, link)
    h <- 1e-5
    lp <- function(a, b) .ordered_log_interval(a, b, link)
    gx <- (lp(x + h, d) - lp(x - h, d)) / (2 * h)
    gd <- (lp(x, d + h) - lp(x, d - h)) / (2 * h)
    expect_equal(der$gx, gx, tolerance = 1e-7)
    expect_equal(der$gd, gd, tolerance = 1e-7)
    hxx <- (lp(x + h, d) - 2 * der$logp + lp(x - h, d)) / h^2
    expect_equal(der$hxx, hxx, tolerance = 1e-3)
    fd <- function(f) (f(h) - f(-h)) / (2 * h)
    hxd <- fd(function(e) .ordered_interval_derivatives(x, d + e, link)$gx)
    hdd <- fd(function(e) .ordered_interval_derivatives(x, d + e, link)$gd)
    expect_equal(der$hxd, hxd, tolerance = 1e-6)
    expect_equal(der$hdd, hdd, tolerance = 1e-6)
  }
})

test_that("the probit interval has the right derivative on both sides of the narrow series", {
  # At d = 1e-6 the derivative in x is -m: 3.9 sqrt(2) and 2.1 sqrt(2) at the
  # two points where a difference of Stan's log CDFs gets the sign wrong.
  for (x in c(-3.9, -2.1) * sqrt(2) + 5e-7) {
    der <- .ordered_interval_derivatives(x, 1e-6, "probit")
    expect_equal(der$gx, -(x - 5e-7), tolerance = 1e-9)
  }
  # Across the switch d (1 + |m|) = 0.2, value and gradient are continuous.
  m <- -1.3
  d <- 0.2 / (1 + abs(m)) * (1 + c(-1e-9, 1e-9))
  der <- .ordered_interval_derivatives(m + d / 2, d, "probit")
  expect_equal(der$logp[1], der$logp[2], tolerance = 1e-8)
  expect_equal(der$gx[1], der$gx[2], tolerance = 1e-8)
  expect_equal(der$gd[1], der$gd[2], tolerance = 1e-8)
})

test_that("cloglog stays finite beyond the overflow of exp()", {
  der <- .ordered_open_derivatives(710, "cloglog", upper = TRUE)
  expect_identical(der$logp, 0)
  expect_identical(der$g, 0)
  mid <- .ordered_interval_derivatives(-750, 1, "cloglog")
  expect_equal(mid$logp, -750 + log(-expm1(-1)), tolerance = 1e-15)
  expect_true(all(is.finite(unlist(mid))))
  expect_identical(.ordered_log_below(710, "cloglog"), -Inf)
})

test_that("two categories give the binary masses, tails and whole-range group", {
  set.seed(2026)
  eta <- stats::rnorm(7, 0, 3)
  w <- stats::runif(7)
  for (link in links) {
    lm <- .ordered_log_category_mass(eta, numeric(0), link, w)
    p <- sum(w * cdf(eta, link)) / sum(w)
    expect_equal(exp(lm$log_mass), c(1 - p, p), tolerance = 1e-12)
    expect_equal(lm$log_exceed, log(p), tolerance = 1e-12)
    expect_equal(lm$log_below, log1p(-p), tolerance = 1e-12)
    expect_identical(.ordered_group_log_prob(eta, 0L, 2L, numeric(0), link),
                     rep(0, 7))
  }
})
