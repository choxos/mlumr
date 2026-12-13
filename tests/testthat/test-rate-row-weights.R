# The weights of the aggregate rows of a count population in its estimands:
# the Stan field `agd_target_weight`, which only the generated quantities
# read, and the R readers that weigh the rows as the program did.

test_that("every count fit sends the weights its estimands read", {
  f <- .sim_exponential(n_ipd = 40L, n_agd = 60L)
  pairs <- list(c("poisson", "poisson"), c("negbinomial", "negbinomial"),
                c("binomial", "poisson"), c("poisson", "binomial"),
                c("poisson", "negbinomial"), c("negbinomial", "poisson"))
  for (p in pairs) {
    sd <- suppressMessages(
      .mixed_capture(.mixed_data(p[[1L]], p[[2L]], f))$stan_data
    )
    info <- paste(p, collapse = " / ")
    expect_identical(sd$agd_target_weight, sd$E_agd, info = info)
    # One row keeps its dimension, which rstan needs for an array.
    expect_identical(dim(sd$agd_target_weight), 1L, info = info)
  }
  # Binary data alone send none.
  sd <- .mixed_capture(.mixed_data("binomial", "binomial", f))$stan_data
  expect_length(sd$agd_target_weight, 0L)
})

test_that("rows of a count population are weighted by the field sent", {
  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  fit <- suppressWarnings(.several_fit(.sim_strata("poisson")$data,
                                       model = "spfa"))
  sd <- fit$stan_data
  expect_identical(sd$agd_target_weight, sd$E_agd)
  pops <- fit$layout$populations
  pop <- pops$pop[pops$label == "S2"]
  rows <- which(fit$layout$pop_agd == pop)
  expect_length(rows, 2L)
  n_int <- sd$n_int
  share <- function(w) c(sum(w[seq_len(n_int)]), sum(w[n_int + seq_len(n_int)]))
  E <- as.numeric(sd$E_agd[rows])
  expect_equal(share(mlumr:::.target_rows(fit, pop)$w), E / sum(E),
               tolerance = 1e-14)
  # The weights are read from the field, not from the exposures.
  fit$stan_data$agd_target_weight[rows] <- c(1, 3)
  expect_equal(share(mlumr:::.target_rows(fit, pop)$w), c(0.25, 0.75),
               tolerance = 1e-14)
})

test_that("a count fit made without target weights is read with its exposures", {
  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  fit <- suppressWarnings(.several_fit(.sim_strata("poisson")$data,
                                       model = "spfa"))
  pops <- fit$layout$populations
  pop <- pops$pop[pops$label == "S2"]
  rows <- which(fit$layout$pop_agd == pop)
  now <- mlumr:::.target_rows(fit, pop)
  fit$stan_data$agd_target_weight <- NULL
  legacy <- mlumr:::.target_rows(fit, pop)
  expect_identical(legacy, now)
  # Not the equal weights a fit without any weight field falls back to.
  n_int <- fit$stan_data$n_int
  E <- as.numeric(fit$stan_data$E_agd[rows])
  expect_equal(sum(legacy$w[seq_len(n_int)]), E[[1L]] / sum(E),
               tolerance = 1e-14)
  expect_false(isTRUE(all.equal(E[[1L]] / sum(E), 0.5)))
})
