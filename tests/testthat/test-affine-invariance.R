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
    expect_true(is.na(tab$identified[c_row]), label = what)
    expect_identical(nrow(.mirror_symmetries(dat, lay, "logit")), 1L,
                     label = what)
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

# A column that a combination of the others matches up to `delta`, with
# `delta` above the rank tolerance and below the rounding bound.
.near_dependent <- function(delta) {
  set.seed(2026)
  a <- matrix(stats::rnorm(40), 20L, 2L)
  u <- stats::rnorm(20)
  u <- qr.resid(qr(a), u)
  m <- cbind(a, a %*% c(0.3, -1.7) + delta * u / sqrt(sum(u^2)))
  d <- svd(m)$d
  list(m = m, tol = max(dim(m)) * .Machine$double.eps * max(d))
}

test_that("a rank above the tolerance but inside the rounding bound is weak", {
  nd <- .near_dependent(2e-13)
  # The floating point rank separates the third column ...
  expect_identical(.design_rank(nd$m, nd$tol), 3L)
  expect_true(.identified_on(nd$m, 3L, nd$tol))
  # ... and the rounding bound does not.
  expect_false(.column_separated(nd$m, 3L))
  expect_false(.identified_realized(list(z_realized = nd$m,
                                         tol_realized = nd$tol), NULL, 3L))
  sys <- list(N = matrix(0, 20L, 0L), S = nd$m)
  expect_true(is.na(.ordered_identifies(sys)(3L)))
  # Separated well beyond the bound, every route says identified.
  far <- .near_dependent(1e-6)
  expect_true(.column_separated(far$m, 3L))
  expect_true(.ordered_identifies(list(N = matrix(0, 20L, 0L),
                                       S = far$m))(3L))
})

test_that("the design calls a slope separated only by rounding not established", {
  # C's three rows: z's means are twice x's up to 4e-12, above the rank
  # tolerance of the design and inside its rounding bound.
  rows <- data.frame(study = "S3", x_mean = c(0.1, 0.3, 0.7), x_sd = 1,
                     z_mean = 2 * c(0.1, 0.3, 0.7) + c(0, 0, 4e-12),
                     z_sd = 1)
  set.seed(2026)
  n <- 40L
  ipd <- data.frame(trt = rep(c("A", "B"), each = n),
                    study = rep(c("S1", "S2"), each = n),
                    x = stats::rnorm(2L * n), z = stats::rnorm(2L * n),
                    y = stats::rnorm(2L * n))
  agd <- data.frame(trt = "C", study = "S3", rows[, -1L], n = 100L,
                    m = 0.4, se = 0.1)
  dat <- combine_data(
    set_ipd(ipd, "trt", "y", c("x", "z"), family = "normal",
            study = "study"),
    set_agd(agd, "trt", family = "normal", outcome_n = "n",
            outcome_mean = "m", outcome_se = "se",
            cov_means = c("x_mean", "z_mean"), cov_sds = c("x_sd", "z_sd"),
            study = "study")
  )
  lay <- .layout_skeleton(dat, model = "relaxed", intercepts = "study")
  tab <- .identification_table(dat, lay, NULL)
  c_rows <- tab$label %in% "C"
  expect_true(all(is.na(tab$identified[c_rows])))
  expect_match(tab$reason[c_rows][[1L]], "scale of rounding", fixed = TRUE)
})
