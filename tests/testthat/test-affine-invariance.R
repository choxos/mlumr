# The verdicts of check_identification() and of the check of mlumr() do not
# depend on where or in what units a covariate is measured: every finding
# (identified, not identified, not established, a mirror image, a set) is
# the same after each covariate is moved by 1e9 or multiplied by 1e-6 or
# 1e6.

test_that("identification verdicts are invariant to affine changes", {
  changes <- list(shift = c(1e9, 1), small = c(0, 1e-6), large = c(0, 1e6))
  for (name in names(.aff_specs())) {
    spec <- .aff_specs()[[name]]
    ref <- .aff_outcome(spec)
    for (ch in names(changes)) {
      got <- .aff_outcome(spec, changes[[ch]][[1L]], changes[[ch]][[2L]])
      expect_identical(got, ref, label = paste(name, "under", ch))
    }
  }
})

test_that("a slope only category shape informs stays refused far from zero", {
  # One complete row of C without patients, shared cut points, a normal
  # covariate: an exact mirror at every location and spread. Before the
  # intercepts were eliminated exactly, a location of 1e3 or more left the
  # constant column of C's intercept at rounding size, the slope was
  # called identified and the fit went through.
  for (loc in c(0, 1e3, 1e6, 1e9)) for (s in c(1, 1e-3, 1e3)) {
    dat <- .aff_data("ordered", "one", loc, s, covs = "x")
    lay <- .layout_skeleton(dat, model = "relaxed", intercepts = "study",
                            cutpoints = "shared")
    tab <- .identification_table(dat, lay, "logit")
    c_row <- tab$label %in% "C"
    what <- paste("location", loc, "spread", s)
    expect_false(tab$identified[c_row], label = what)
    expect_match(tab$reason[c_row], "mirror image", label = what)
    expect_error(.build_layout(dat, model = "relaxed", link = "logit",
                               cutpoints = "shared"), "mirror image",
                 label = what)
  }
})

test_that("a rank that calls a column separated must clear the bound", {
  set.seed(2026)
  z <- matrix(stats::rnorm(30), 10L, 3L)
  expect_true(.column_separated(z, 3L))
  # A column in the span of the others up to rounding is not separated,
  # whatever the floating point rank says.
  z[, 3L] <- z[, 1L] * 0.3 - z[, 2L] * 1.7
  z[, 3L] <- z[, 3L] + z[, 3L] * .Machine$double.eps * c(1, -1)
  expect_false(.column_separated(z, 3L))
  # Constant rows of one set center to exact zeros at any location.
  x <- matrix(1e9 + c(0.25, 0.25, 0.25, 0.5, 0.75, 1), 3L)
  expect_identical(.center_exact(x)[, 1L], c(0, 0, 0))
  expect_identical(.center_on_first(x)[, 2L], c(0, 0.25, 0.5))
})
