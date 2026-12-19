#!/usr/bin/env Rscript
# High-precision reference values for the interval weight and its curvature,
# `.surv_interval_curvature()` in R/survival_ml.R: g = w / (exp(w) - 1) and
# curve = g (1 - g - w), the first and second derivatives of
# log(1 - exp(-w)) in log w. Computed in 256-bit arithmetic (Rmpfr) at the
# exact double inputs, and printed as hexadecimal doubles (`%a`) for the
# constants of tests/testthat/test-survival-shape-regression.R, so that the
# package's tests need no Rmpfr. Hexadecimal, because R reads them exactly,
# while its reading of a decimal constant near 1e-299 can be off by more
# than 1e-9 relative. tests/repo/test-interval-curvature-reference.R
# reruns this file, where Rmpfr is installed, and checks the constants.
#
# Usage:
#   Rscript tests/parity/build-interval-curvature-reference.R

interval_curvature_w <- c(1e-12, 1e-8, 9.9e-5, 1.01e-4, 0.1, 1, 10, 100, 700,
                          709, 710)

interval_curvature_reference <- function(w = interval_curvature_w,
                                         bits = 256) {
  W <- Rmpfr::mpfr(w, bits)
  G <- W / (exp(W) - 1)
  list(w = w, g = as.numeric(G), curve = as.numeric(G * (1 - G - W)))
}

if (sys.nframe() == 0L) {
  ref <- interval_curvature_reference()
  show <- function(x) paste(sprintf("%a", x), collapse = ", ")
  cat("ref_g <- c(", show(ref$g), ")\n", sep = "")
  cat("ref_curve <- c(", show(ref$curve), ")\n", sep = "")
  cat("# decimal, for reading: g", sprintf("%.17g", ref$g), "\n")
  cat("# decimal, for reading: curve", sprintf("%.17g", ref$curve), "\n")
}
