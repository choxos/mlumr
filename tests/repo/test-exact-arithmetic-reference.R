# The exact arithmetic of the identification verdicts against a multiple
# precision reference (tests/parity/exact-arithmetic-reference.R), on
# adversarial random sums of products of stored doubles and determinants.
skip_if_not_installed("Rmpfr")
source(testthat::test_path("..", "parity", "exact-arithmetic-reference.R"),
       local = TRUE)

test_that("the exact zero test agrees with multiple precision", {
  set.seed(2026)
  for (i in seq_len(300L)) {
    n <- sample(2:8, 1L)
    a <- stats::rnorm(n) * 10^sample(-30:30, n, TRUE)
    b <- round(stats::rnorm(n) * 2^sample(0:20, n, TRUE))
    if (i %% 3L == 0L) {
      # An exact cancellation: the last terms undo the others, written as
      # the two parts of each product.
      tp <- .eft_two_product(a[-n], b[-n])
      a <- c(a[-n], -tp$p, -tp$e)
      b <- c(b[-n], rep(1, 2L * (n - 1L)))
    }
    terms <- .eft_products(a, b)
    if (is.null(terms)) next
    expect_identical(.exact_sum_is_zero(terms),
                     ref_sum_of_products_is_zero(a, b),
                     label = paste("case", i))
  }
})

test_that("exact determinants agree with multiple precision", {
  set.seed(2026)
  for (i in seq_len(100L)) {
    n <- sample(2:4, 1L)
    m <- matrix(stats::rnorm(n * n), n)
    if (i %% 2L == 0L) m[, n] <- m[, 1L] * 3 - m[, 2L] * 0.5
    d <- .exp_det(matrix(as.list(m), n))
    ref <- ref_det(m)
    expect_identical(length(d) == 0L, ref_is_zero(ref),
                     label = paste("case", i))
    if (length(d)) expect_true(ref_equal(d, ref), label = paste("value", i))
  }
})
