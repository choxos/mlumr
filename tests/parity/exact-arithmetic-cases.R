# Generates the reference cases stored in
# tests/testthat/test-exact-arithmetic.R: sums of products of doubles and
# 3 by 3 determinants, with whether each is exactly zero, decided by the
# multiple precision reference of exact-arithmetic-reference.R (Rmpfr,
# 2,048 bits). Seed 2026. Run from the package root:
#   Rscript tests/parity/exact-arithmetic-cases.R
# and paste the printed constants into the test.
source("tests/parity/exact-arithmetic-reference.R")
set.seed(2026)
hex <- function(x) paste(sprintf("%a", x), collapse = ", ")
cat("sums <- list(\n")
for (i in seq_len(24L)) {
  n <- sample(2:5, 1L)
  a <- stats::rnorm(n) * 10^sample(-20:20, n, TRUE)
  b <- round(stats::rnorm(n) * 2^sample(0:20, n, TRUE))
  if (i %% 2L == 0L) {
    # An exact cancellation: the last factor pair undoes the rest, written
    # with the error-free parts of the products as further terms.
    p <- a[-n] * b[-n]
    a <- c(a[-n], -p)
    b <- c(b[-n], rep(1, n - 1L))
    zero <- ref_sum_of_products_is_zero(a, b)
  } else {
    zero <- ref_sum_of_products_is_zero(a, b)
  }
  cat(sprintf("  list(a = c(%s), b = c(%s), zero = %s)%s\n", hex(a), hex(b),
              zero, if (i < 24L) "," else ""))
}
cat(")\n")
cat("dets <- list(\n")
for (i in seq_len(12L)) {
  m <- matrix(round(stats::rnorm(9) * 64) / 64, 3L)
  if (i %% 2L == 0L) m[, 3L] <- m[, 1L] * 3 - m[, 2L] * 0.5
  if (i %% 4L == 1L) m <- matrix(stats::rnorm(9), 3L)
  cat(sprintf("  list(m = c(%s), zero = %s)%s\n", hex(m),
              ref_is_zero(ref_det(m)), if (i < 12L) "," else ""))
}
cat(")\n")
