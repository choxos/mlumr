# The root of a baseline calibration: the anchor's location `L` with
# mean_m g^{-1}(L + z_m) = b, one per draw.

.target_of <- function(b, link, type = "response") {
  .baseline_target(b, type, "binomial", link)
}

.inverse_of <- function(link) {
  switch(link, logit = stats::plogis, probit = stats::pnorm,
         cloglog = function(x) -expm1(-exp(x)))
}

test_that("the root is found where the anchor's mean is flat in the shift", {
  # Predictors 0 and 100 with b = 1/2: the root is L = -50, but at L = -30
  # the mean is 1/2 to within 5e-14, a log-odds residual of 1.9e-13.
  z <- matrix(c(0, 100), 1L)
  target <- .target_of(0.5, "logit")
  root <- .calibration_root(z, target, "logit")
  expect_true(is.na(root$reason))
  expect_equal(root$L, -50, tolerance = 1e-10)
  # A second treatment at predictor 35 has risk 3.06e-7 at the root, and
  # would have 0.9933 at the wrong one.
  expect_equal(stats::plogis(root$L + 35), 3.059022e-07, tolerance = 1e-6)
  expect_equal(stats::plogis(-30 + 35), 0.9933071, tolerance = 1e-6)
  # At the wrong location the split residual is positive and its sign known.
  wrong <- .calibration_residual(-30, z, target, "logit")
  expect_gt(wrong$r, 4e-14)
  expect_gt(wrong$r, 1e6 * wrong$e)
})

test_that("a small residual away from the root is not accepted", {
  # Predictors 0, 100 and 100 with b = 2/3 as stored: the mean is flat
  # near b from L = -90 to -10. The solver starts at g(b) - mean(z) =
  # -65.97, where the residual is -1.1e-15, yet the root is -62.57, where the
  # stored b's offset of 3.7e-17 below 2/3 balances the tails.
  b <- 2 / 3
  z <- matrix(c(0, 100, 100), 1L)
  target <- .target_of(b, "logit")
  start <- target$g - mean(z)
  weight_term <- (2 - 3 * b) / 3
  # 2 - 3b is not the stored difference: the product is rounded.
  expect_identical(.count_less_product(2, 3, b) / 3, 2^-54 * 2 / 3)
  tails <- function(L) {
    (stats::plogis(L) - 2 * stats::plogis(-(L + 100))) / 3
  }
  residual <- function(L) 2^-54 * 2 / 3 + tails(L)
  expect_lt(abs(residual(start)), 2e-15)
  oracle <- stats::uniroot(residual, c(-90, -10), tol = 1e-14)$root
  root <- .calibration_root(z, target, "logit")
  expect_equal(root$L, oracle, tolerance = 1e-12)
  expect_gt(abs(root$L - start), 3)
  expect_identical(weight_term, 0)
})

test_that("the root matches a per-draw uniroot() on every binary link", {
  withr::local_seed(2026)
  n <- 60L
  z <- matrix(stats::rnorm(n * 25L, 0, 2), n) + stats::rnorm(n, 0, 3)
  b <- stats::runif(n, 0.01, 0.99)
  for (link in c("logit", "probit", "cloglog")) {
    inv <- .inverse_of(link)
    root <- .calibration_root(z, .target_of(b, link), link)
    expect_true(all(is.na(root$reason)), label = link)
    oracle <- vapply(seq_len(n), function(s) {
      stats::uniroot(function(L) mean(inv(L + z[s, ])) - b[s], c(-60, 60),
                     tol = 1e-13)$root
    }, numeric(1))
    expect_lt(max(abs(root$L - oracle)), 1e-10)
  }
})

test_that("the root reaches both tails of the response", {
  z <- matrix(c(-3, 0, 4), 1L)
  for (link in c("logit", "probit", "cloglog")) {
    for (b in c(1e-300, 1e-12, 0.5, 1 - 1e-12)) {
      root <- .calibration_root(z, .target_of(b, link), link)
      expect_true(is.na(root$reason), label = paste(link, b))
      lp <- .binary_log_probs(root$L + z[1L, ], link)
      w <- rep(1 / 3, 3)
      log_p <- .log_wmean_exp_rows(matrix(lp$event, 1L), w)
      log_q <- .log_wmean_exp_rows(matrix(lp$nonevent, 1L), w)
      expect_equal(log_p, log(b), tolerance = 1e-8, label = paste(link, b))
      expect_equal(log_q, log1p(-b), tolerance = 1e-8, label = paste(link, b))
    }
  }
  # A baseline on the link scale is never rounded to a probability first:
  # log odds 40 is a risk that rounds to one.
  target <- .target_of(40, "logit", "link")
  expect_true(is.na(target$reason))
  root <- .calibration_root(z, target, "logit")
  lq <- .binary_log_probs(root$L + z[1L, ], "logit")$nonevent
  expect_equal(.log_wmean_exp_rows(matrix(lq, 1L), rep(1 / 3, 3)),
               -40 - log1p(exp(-40)), tolerance = 1e-8)
})

test_that("a constant predictor and the closed forms need no iteration", {
  z <- matrix(c(1.5, 1.5, 1.5), 1L)
  target <- .target_of(0.2, "logit")
  expect_identical(.calibration_root(z, target, "logit")$L,
                   target$g - 1.5)
  # Identity and log links: L = b - mean(z) and log b - log mean exp(z).
  z <- rbind(c(-1, 1), c(0, 2))
  expect_identical(
    .calibration_root(z, .baseline_target(c(3, 3), "response", "normal",
                                          "identity"), "identity")$L,
    c(3, 2)
  )
  expect_equal(
    .calibration_root(z, .baseline_target(c(2, 2), "response", "poisson",
                                          "log"), "log")$L,
    log(2) - log(c(mean(exp(c(-1, 1))), mean(exp(c(0, 2))))),
    tolerance = 1e-15
  )
})

test_that("a problem flat to double precision is not resolved", {
  # Predictors 0 and 2000: both tails underflow, so no location can be
  # told from its neighbors.
  root <- .calibration_root(matrix(c(0, 2000), 1L), .target_of(0.5, "logit"),
                            "logit")
  expect_true(is.na(root$L))
  expect_identical(root$reason, "unresolved")
})

test_that("baselines outside the range or at an endpoint are told apart", {
  r <- .baseline_target(c(-0.1, 0, 0.3, 1, 1.2, NA), "response", "binomial",
                        "logit")$reason
  expect_identical(r, c("outside", "endpoint", NA, "endpoint", "outside",
                        "outside"))
  r <- .baseline_target(c(-1, 0, 2, Inf), "response", "poisson", "log")$reason
  expect_identical(r, c("outside", "endpoint", NA, "endpoint"))
  # On the link scale an infinite value, or one whose tail underflows, is
  # an endpoint.
  r <- .baseline_target(c(2, Inf, 800, NA), "link", "binomial",
                        "logit")$reason
  expect_identical(r, c(NA, "endpoint", "endpoint", "outside"))
})

test_that("a count less a product is exact up to one rounding", {
  # 0.7 is stored as 0.7 - 2^-53 * 0.4, so 7 - 10 * 0.7 is 2^-51, while the
  # rounded product is 7.
  expect_identical(10 * 0.7, 7)
  expect_identical(.count_less_product(7, 10, 0.7), 2^-51)
  expect_identical(.count_less_product(1, 2, 0.5), 0)
})
