# The R reference of the two-parameter binomial row, which the layout parity
# gate compares the Stan programs against, works in logs from the log event
# and non-event probabilities it is given, and takes the endpoints of
# `integrated_binomial2_lpmf()` exactly.

.root <- normalizePath(testthat::test_path("..", ".."), mustWork = TRUE)
.ref <- new.env()
sys.source(file.path(.root, "tests", "parity", "layout-reference.R"),
           envir = .ref)
.row <- function(r, n, eta, link = 1L) {
  .ref$binomial2_row(r, n, .ref$log_event(eta, link),
                     .ref$log_nonevent(eta, link))
}

test_that("the reference keeps the tails a single probability can represent", {
  # One point is the binomial: n log(1 - p) at a logit predictor of 40, and
  # r log p + (n - r) log(1 - p) at -400.
  expect_equal(.row(0L, 10L, 40), 10 * stats::plogis(-40, log.p = TRUE),
               tolerance = 1e-12)
  expect_equal(.row(1L, 10L, -400),
               lchoose(10, 1) + stats::plogis(-400, log.p = TRUE) +
                 9 * stats::plogis(400, log.p = TRUE),
               tolerance = 1e-12)
  expect_equal(.row(1L, 10L, -400), -397.6974, tolerance = 1e-6)
  # Equal points are one probability too, and take r = n.
  expect_equal(.row(10L, 10L, rep(0.3, 4L)),
               10 * stats::plogis(0.3, log.p = TRUE), tolerance = 1e-12)
})

test_that("the reference takes the endpoints exactly", {
  # Every probability zero: no events is certain.
  expect_identical(.ref$binomial2_row(0L, 2L, c(-Inf, -Inf), c(0, 0)), 0)
  expect_identical(.ref$binomial2_row(1L, 2L, c(-Inf, -Inf), c(0, 0)), -Inf)
  # Every probability 0 or 1, j of them 1 among N points: the count is
  # n j / N for certain.
  expect_identical(.ref$binomial2_row(1L, 2L, c(-Inf, 0), c(0, -Inf)), 0)
  expect_identical(.ref$binomial2_row(1L, 3L, c(-Inf, 0), c(0, -Inf)), -Inf)
  expect_identical(.ref$binomial2_row(2L, 2L, c(0, 0), c(-Inf, -Inf)), 0)
  # Every event with probabilities that differ: n* < n, whatever n* rounds
  # to.
  expect_identical(.row(10L, 10L, c(-1.5, 0.2, 1.1)), -Inf)
  # An endpoint beside an interior point: the published term.
  p <- c(0, stats::plogis(0.4))
  s <- 10 * mean(p)^2 / mean(p^2)
  q <- mean(p^2) / mean(p)
  expect_equal(.ref$binomial2_row(3L, 10L, log(p), log1p(-p)),
               lgamma(s + 1) - lgamma(4) - lgamma(s - 2) + 3 * log(q) +
                 (s - 3) * log1p(-q),
               tolerance = 1e-12)
  # With spread and no endpoint: the published term.
  lp <- log(c(0.2, 0.8))
  lq <- log(c(0.8, 0.2))
  n_star <- 2 * mean(exp(lp))^2 / mean(exp(2 * lp))
  p_star <- mean(exp(2 * lp)) / mean(exp(lp))
  expect_equal(.ref$binomial2_row(1L, 2L, lp, lq),
               lgamma(n_star + 1) - lgamma(2) - lgamma(n_star) +
                 log(p_star) + (n_star - 1) * log1p(-p_star),
               tolerance = 1e-12)
})

test_that("the reference takes an exact n* = r and keeps its digits", {
  # n* = r exactly, computed a few units in the last place below r: the
  # value r log(p*), not a rejection. The values were computed from the
  # probability moments.
  row <- function(r, n, x) .ref$binomial2_row(r, n, log(x), log1p(-x))
  expect_equal(row(4L, 5L, c(1, 3) / 128), -15.74295813, tolerance = 1e-9)
  expect_equal(row(4L, 5L, c(1, 3) / 64), -12.97036941, tolerance = 1e-9)
  expect_equal(row(5L, 10L, c(0, 0.5)), 5 * log(0.5), tolerance = 1e-12)
  # The same rows at their logit predictors, as the programs receive them.
  expect_equal(.row(4L, 5L, stats::qlogis(c(1, 3) / 128)), -15.74295813,
               tolerance = 1e-9)
  expect_equal(.row(4L, 5L, stats::qlogis(c(1, 3) / 64)), -12.97036941,
               tolerance = 1e-9)
  expect_equal(.row(5L, 10L, c(-Inf, 0)), 5 * log(0.5), tolerance = 1e-12)
  expect_equal(row(4L, 5L, c(0.25, 0.75)), 4 * log(0.625), tolerance = 1e-12)
  expect_identical(row(9L, 10L, c(0.25, 0.75)), -Inf)
  expect_equal(row(0L, 10L, c(0.2, 0.6)), 8 * log(0.5), tolerance = 1e-12)
  # At rare equal risks the general expression meets the equal-risk value:
  # n = 1e9 at logit predictors (-34, -34 + h), whose value at h = 0 is
  # n log(1 - plogis(-34)) and whose derivative in each is half of it.
  tied <- 1e9 * stats::plogis(34, log.p = TRUE)
  expect_equal(.row(0L, 1e9, c(-34, -34)), tied, tolerance = 1e-12)
  for (h in c(-1e-8, 1e-8)) {
    expect_equal(.row(0L, 1e9, c(-34, -34 + h)), tied, tolerance = 1e-7,
                 label = h)
  }
  slope <- (.row(0L, 1e9, c(-34, -34 + 1e-6)) - tied) / 1e-6
  expect_equal(slope, tied / 2, tolerance = 1e-4)
})

test_that("the reference takes the complementary log-log low tail", {
  # log(1 - exp(-exp(-800))) is -800 to double precision.
  expect_equal(.row(1L, 2L, -800, 3L), log(2) - 800, tolerance = 1e-12)
})

test_that("the reference compares the endpoints in doubles", {
  # 65537 * 65536 exceeds the range of an integer.
  expect_identical(.ref$binomial2_row(1L, 65537L, rep(0, 65536L),
                                      rep(-Inf, 65536L)), -Inf)
  expect_identical(.ref$binomial2_row(65537L, 65537L, rep(0, 65536L),
                                      rep(-Inf, 65536L)), 0)
})

test_that("the reference allows only the rounding of n*", {
  # n* short of r by 0.03125 events, a relative 3.2e-11: refused. A relative
  # 1e-10 gave a log weight of +2.46.
  expect_identical(.row(968750001L, 1000000001L, c(-100, rep(100, 31))),
                   -Inf)
  # r = n with probabilities that differ only at rounding level: the value
  # of equal points.
  eta <- c(40, 41)
  expect_equal(.row(10L, 10L, eta) /
                 (10 * mean(stats::plogis(eta, log.p = TRUE))), 1,
               tolerance = 1e-12)
})

test_that("the reference reads a row inside the allowance at n* = r", {
  # The 32 points of the refused row above repeated 2,048 times: the same
  # distribution, with an allowance 2,048 times wider that now holds the
  # 0.03125-event shortfall. The general expression gave +2.458544; at
  # n* = r the log weight is at most 0.
  eta <- rep(c(-100, rep(100, 31)), 2048L)
  got <- .row(968750001L, 1000000001L, eta)
  expect_true(is.finite(got))
  expect_lte(got, 0)
  # A shortfall of one event at N = 2^20: n* - r + 1 = 0 was a pole of
  # lgamma(). Finite on both sides of a perturbation of a quarter of the
  # points from 0 to 4e-5.
  N <- 2^20
  eta <- c(rep(-800, N / 4), rep(0, 3 * N / 4))
  expect_true(is.finite(.row(1500000001L, 2000000000L, eta)))
  eta[(N / 4 + 1):(N / 2)] <- 4e-5
  expect_true(is.finite(.row(1500000001L, 2000000000L, eta)))
})

test_that("the reference takes the complementary log-log high tail", {
  # log(1 - exp(-40)) as the programs' log1m_exp(-40) gives it, not 0; as a
  # ratio, since expect_equal() compares numbers below its tolerance
  # absolutely.
  expect_equal(.ref$log_event(log(40), 3L) / -4.248354255291589e-18, 1,
               tolerance = 1e-12)
  expect_identical(.ref$log_event(Inf, 3L), 0)
  expect_equal(.ref$log_event(c(-800, 0.1), 3L),
               c(-800, log(-expm1(-exp(0.1)))), tolerance = 1e-15)
})
