# Covariate centering must not depend on how the aggregate evidence is
# TABULATED. Centering is likelihood-invariant (the intercept absorbs the
# shift) but NOT prior-invariant: the intercept prior is placed on the centered
# intercept, so a center that moves when one comparator subgroup is split into
# two statistically equivalent rows silently changes the induced raw-scale
# prior, and with it the sparse-data posterior.

make_sd <- function(n_ipd, ipd_mean, agd_means, agd_weights, n_int = 8,
                    field = "n_agd") {
  X_ipd <- matrix(ipd_mean, nrow = n_ipd, ncol = 1)
  n_rows <- length(agd_means)
  X_int <- array(0, dim = c(n_rows, n_int, 1))
  for (r in seq_len(n_rows)) X_int[r, , 1] <- agd_means[r]
  sd <- list(X_ipd = X_ipd, X_int = X_int)
  sd[[field]] <- agd_weights
  sd
}

center_of <- function(sd, family = "binomial", agd_means = NULL) {
  mlumr:::.mlumr_center_covariates(
    sd, center = TRUE, family = family, agd_means = agd_means
  )$cov_center
}

test_that("centering is invariant to splitting one AgD row into equivalent rows", {
  # 100 IPD patients at covariate mean 0; comparator population of 200 at mean 10.
  whole <- make_sd(100, 0, agd_means = 10, agd_weights = 200)
  split2 <- make_sd(100, 0, agd_means = c(10, 10), agd_weights = c(100, 100))
  split10 <- make_sd(100, 0, agd_means = rep(10, 10), agd_weights = rep(20, 10))

  expect_equal(center_of(whole), center_of(split2), tolerance = 1e-12)
  expect_equal(center_of(whole), center_of(split10), tolerance = 1e-12)

  # Unequal but summing splits are equivalent too.
  uneven <- make_sd(100, 0, agd_means = c(10, 10, 10),
                    agd_weights = c(150, 30, 20))
  expect_equal(center_of(whole), center_of(uneven), tolerance = 1e-12)
})

test_that("weights fall back to equal when no usable field is present", {
  sd <- make_sd(100, 0, agd_means = c(10, 10), agd_weights = c(NA, NA))
  w <- mlumr:::.agd_center_weights(sd, "binomial", 2L)
  expect_equal(w, c(1, 1))
  # Non-positive weights are rejected too.
  sd2 <- make_sd(100, 0, agd_means = c(10, 10), agd_weights = c(0, 5))
  expect_equal(mlumr:::.agd_center_weights(sd2, "binomial", 2L), c(1, 1))
})

test_that("each family's center reads its own aggregate field", {
  # Every candidate field holds different weights, so the family's center
  # weights show which one it reads.
  sd <- make_sd(100, 0, agd_means = c(10, 10), agd_weights = c(30, 70))
  sd$agd_weight <- c(2, 3)
  sd$E_agd <- c(11, 13)
  expected <- list(binomial = c(30, 70), normal = c(2, 3),
                   poisson = c(11, 13), negbinomial = c(11, 13))
  for (fam in names(expected)) {
    expect_equal(mlumr:::.center_weights(sd, fam, 2L)$agd, expected[[fam]],
                 label = fam)
  }
})

test_that("declared AgD means make centering independent of the QMC realization", {
  low <- make_sd(100, 0, agd_means = 9.5, agd_weights = 200, n_int = 8)
  high <- make_sd(100, 0, agd_means = 10.2, agd_weights = 200, n_int = 128)

  expect_equal(center_of(low, agd_means = 10),
               center_of(high, agd_means = 10), tolerance = 1e-12)
  expect_false(isTRUE(all.equal(center_of(low), center_of(high))))
})


test_that("qr = TRUE rejects a design it cannot invert", {
  # set_ipd() permits a constant covariate with a warning. In a relaxed model
  # that covariate's index column is exactly collinear with the index
  # intercept, so the combined design loses rank and solve() on R would fail
  # with an opaque LAPACK error. The model is still estimable with qr = FALSE.
  X_ipd <- cbind(a = rep(2, 5), b = c(0, 1, 0, 1, 0))
  X_int <- array(0, dim = c(1, 4, 2))
  X_int[1, , 1] <- c(1, 2, 3, 4)
  X_int[1, , 2] <- c(0, 1, 1, 0)
  sd <- list(X_ipd = X_ipd, X_int = X_int)

  lay <- .classic_qr_layout(sd, "relaxed")
  expect_error(
    mlumr:::.mlumr_qr_design(sd, lay, qr = TRUE),
    "full-rank design"
  )
  expect_silent(mlumr:::.mlumr_qr_design(sd, lay, qr = FALSE))
  expect_equal(mlumr:::.mlumr_qr_design(sd, lay, qr = FALSE)$nB, 6L)

  tiny <- list(X_ipd = matrix(c(1, 2), nrow = 1),
               X_int = array(c(1, 2), dim = c(1, 1, 2)))
  expect_error(
    mlumr:::.mlumr_qr_design(tiny, .classic_qr_layout(tiny, "relaxed"),
                             qr = TRUE),
    "at least as many rows"
  )
})
