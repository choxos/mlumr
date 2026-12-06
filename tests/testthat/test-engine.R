test_that("default engine is rstan", {
  withr::local_options(list(mlumr.stan_engine = NULL))
  expect_equal(mlumr_engine(), "rstan")
})

test_that("setting engine to rstan works", {
  withr::local_options(list(mlumr.stan_engine = NULL))
  mlumr_engine("rstan")
  expect_equal(mlumr_engine(), "rstan")
})

test_that("setting engine to invalid value errors", {
  expect_error(mlumr_engine("jags"), "`engine` must be 'rstan' or 'cmdstanr'")
  expect_error(mlumr_engine("c"), "`engine` must be 'rstan' or 'cmdstanr'")
  expect_error(mlumr_engine(c("rstan", "cmdstanr")),
               "`engine` must be 'rstan' or 'cmdstanr'")
})

test_that("cmdstanr is not selected when it cannot be installed here", {
  withr::local_options(list(mlumr.stan_engine = "rstan"))
  local_mocked_bindings(.cmdstan_available = function() FALSE)
  expect_message(out <- mlumr_engine("cmdstanr"), "Engine unchanged \\(rstan\\)")
  expect_identical(out, "rstan")
  expect_identical(getOption("mlumr.stan_engine"), "rstan")
})

test_that("cmdstanr is selected once cmdstanr and CmdStan are available", {
  withr::local_options(list(mlumr.stan_engine = "rstan"))
  local_mocked_bindings(.cmdstan_available = function() TRUE)
  skip_if_not_installed("cmdstanr")
  expect_message(mlumr_engine("cmdstanr"), "set to: cmdstanr")
  expect_identical(mlumr_engine(), "cmdstanr")
})

test_that("get_engine returns option value", {
  withr::local_options(list(mlumr.stan_engine = "cmdstanr"))
  expect_equal(mlumr:::get_engine(), "cmdstanr")
})

test_that("get_engine rejects invalid option values", {
  withr::local_options(list(mlumr.stan_engine = "bad"))
  expect_error(mlumr:::get_engine(), "`engine` must be 'rstan' or 'cmdstanr'")
})


test_that("cmdstanr backend fits a model end-to-end", {
  skip_on_cran()
  skip_if_not_installed("cmdstanr")
  skip_if_not(cmdstan_is_usable(), "CmdStan not available")

  set.seed(2026)
  n <- 50
  x1 <- rbinom(n, 1, 0.5)
  y <- rbinom(n, 1, plogis(-0.5 + 0.8 * x1))
  ipd_df <- data.frame(trt = "A", outcome = y, x1 = x1)
  agd_df <- data.frame(trt = "B", n_total = 100, n_events = 35, x1_mean = 0.4)

  ipd <- set_ipd(ipd_df, "trt", "outcome", "x1")
  agd <- set_agd(agd_df, "trt", outcome_n = "n_total",
                 outcome_r = "n_events", cov_means = "x1_mean")
  dat <- combine_data(ipd, agd)
  dat <- add_integration(dat, n_int = 32,
                         x1 = distr(qbern, prob = x1_mean))

  fit <- mlumr(dat, model = "spfa", engine = "cmdstanr",
               chains = 2, iter = 500, warmup = 250, refresh = 0, seed = 2026)

  expect_s3_class(fit, "mlumr_fit")
  expect_equal(fit$family, "binomial")
  expect_equal(fit$engine, "cmdstanr")
  expect_true("mu_index" %in% names(fit$draws))
  expect_true("variable" %in% names(fit$summary))
  expect_true("mean" %in% names(fit$summary))
  expect_true("Rhat" %in% names(fit$summary))
  expect_true(is.numeric(fit$diagnostics$n_divergent))
  expect_true(is.numeric(fit$diagnostics$n_max_treedepth))
  expect_false(file.exists(file.path("inst", "stan", "mlumr_binary")))

  # se_mean is the Monte Carlo SE of the mean of the draws, chain by chain;
  # a risk ratio is skewed, where a rank-normalized ESS would misstate it.
  # The native fit keeps the Stan program's names for these two.
  vars <- c("mu_index", "rr_index")
  native <- c("mu[1]", "rr[1]")
  arr <- fit$stanfit$draws(variables = native)
  expected <- vapply(native, function(v) {
    posterior::mcse_mean(posterior::extract_variable_matrix(arr, v))
  }, numeric(1))
  got <- fit$summary$se_mean[match(vars, fit$summary$variable)]
  expect_equal(got, unname(expected))
})
