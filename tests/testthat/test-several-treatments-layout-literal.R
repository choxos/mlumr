# The index fields mlumr() sends for data of the second shape, written by hand
# from the design of `.net_data()` (helper-network-fixtures.R), one fixture
# per intercept mode. The parity test builds its expected fields with the
# same layout functions as mlumr(), so it cannot see an error inside them;
# these values are read off the fixture instead:
#
#   S1  patient-level  A  30 patients           arm 1, population 1
#   S2  patient-level  B  20 patients           arm 2, population 2
#   S3  aggregate      C  three subgroup rows   arm 3, population 3
#   S4  aggregate      B  one row               arm 4, population 4
#
# Treatments are numbered in order of first appearance, patient-level sources
# first: A 1, B 2, C 3. The second shape reports no effect pairs or slope
# differences from Stan (its effects are formed in R from the population
# estimands), so those fields are empty.

.literal_data <- function() {
  d <- .net_distr()
  .net_integrate(.net_data(), x1 = d$x1, x2 = d$x2)
}

.literal_sent <- function(...) {
  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  suppressWarnings(.several_fit(.literal_data(), ...))
  env$stan_data
}

# Fields every mode shares: the populations (one per study) and no effects.
.expect_literal_common <- function(sd) {
  expect_identical(sd$n_pop, 4L)
  expect_identical(as.integer(sd$pop_ipd), c(rep(1L, 30L), rep(2L, 20L)))
  expect_identical(as.integer(sd$pop_agd), c(3L, 3L, 3L, 4L))
  expect_identical(c(sd$n_effect, sd$n_delta), c(0L, 0L))
  expect_length(sd$effect_mu, 0L)
  expect_length(sd$effect_ref, 0L)
  expect_length(sd$effect_pop, 0L)
  expect_length(sd$delta_slope, 0L)
  expect_length(sd$delta_ref, 0L)
}

test_that("study intercepts with shared slopes send the fixture's indices", {
  sd <- .literal_sent(model = "spfa", intercepts = "study")
  # One intercept per arm: S1 (A), S2 (B), S3 (C), S4 (B).
  expect_identical(sd$n_mu, 4L)
  expect_identical(as.integer(sd$trt_of_mu), c(1L, 2L, 3L, 2L))
  expect_identical(as.integer(sd$mu_ipd), c(rep(1L, 30L), rep(2L, 20L)))
  expect_identical(as.integer(sd$mu_agd), c(3L, 3L, 3L, 4L))
  # One slope group; x1 and x2 are slopes 1 and 2.
  expect_identical(sd$n_slope, 1L)
  expect_identical(as.integer(sd$slope_of_mu), c(1L, 1L, 1L, 1L))
  expect_identical(unname(sd$slope_map), matrix(c(1L, 2L), 1L, 2L))
  expect_identical(sd$hierarchical, 0L)
  .expect_literal_common(sd)
})

test_that("treatment intercepts with x1 relaxed send the fixture's indices", {
  sd <- .literal_sent(model = "relaxed", relax = "x1",
                      intercepts = "treatment")
  # One intercept per treatment; S4 is a study of B, so its row takes 2.
  expect_identical(sd$n_mu, 3L)
  expect_identical(as.integer(sd$trt_of_mu), c(1L, 2L, 3L))
  expect_identical(as.integer(sd$mu_ipd), c(rep(1L, 30L), rep(2L, 20L)))
  expect_identical(as.integer(sd$mu_agd), c(3L, 3L, 3L, 2L))
  # A group per treatment. x1: A 1, B 3, C 4; x2 shared: 2.
  expect_identical(sd$n_slope, 3L)
  expect_identical(as.integer(sd$slope_of_mu), c(1L, 2L, 3L))
  expect_identical(unname(sd$slope_map),
                   matrix(c(1L, 3L, 4L, 2L, 2L, 2L), 3L, 2L))
  expect_identical(sd$hierarchical, 0L)
  .expect_literal_common(sd)
})

test_that("hierarchical intercepts with slope classes send the fixture's indices", {
  sd <- .literal_sent(model = "relaxed", relax = "x1",
                      slope_class = c(A = "k1", B = "k2", C = "k2"),
                      intercepts = "hierarchical",
                      prior_het = prior_normal(0, 0.5))
  # Study intercepts as under "study", around a mean per treatment.
  expect_identical(sd$n_mu, 4L)
  expect_identical(c(sd$hierarchical, sd$n_trt), c(1L, 3L))
  expect_identical(as.integer(sd$trt_of_mu), c(1L, 2L, 3L, 2L))
  expect_identical(as.integer(sd$mu_ipd), c(rep(1L, 30L), rep(2L, 20L)))
  expect_identical(as.integer(sd$mu_agd), c(3L, 3L, 3L, 4L))
  # Groups k1 (A) and k2 (B, C). x1: k1 1, k2 3; x2 shared: 2.
  expect_identical(sd$n_slope, 2L)
  expect_identical(as.integer(sd$slope_of_mu), c(1L, 2L, 2L, 2L))
  expect_identical(unname(sd$slope_map), matrix(c(1L, 3L, 2L, 2L), 2L, 2L))
  .expect_literal_common(sd)
})
