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
