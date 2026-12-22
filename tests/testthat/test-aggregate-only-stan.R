# Sampled fits of aggregate data alone: recovery of the intercepts and slopes
# under treatment intercepts (identified between studies, three studies of
# each treatment), and the functions that need draws the program
# reproduces. Short chains: two chains of 300 draws after 300 of warmup.
#
# Recovery: for each family and each of three data sets (seeds 2026, 2027
# and 2028, the sampler at seed 2026) every intercept and slope must lie
# within three posterior SDs of its true value. The intercepts are set at
# x = 0, so the fits use `center = FALSE`.

.agd_only_stan_fit <- function(family, seed) {
  sim <- .agd_only_sim(family, per_trt = 3L, n = 500L, n_int = 32L,
                       seed = seed)
  fit <- suppressWarnings(suppressMessages(mlumr(
    sim$data, model = "spfa", intercepts = "treatment", center = FALSE,
    chains = 2, iter = 600, warmup = 300, seed = 2026, refresh = 0,
    verbose = FALSE
  )))
  list(fit = fit, sim = sim)
}

test_that("fits of aggregate data alone recover the intercepts and slopes", {
  skip_on_cran()
  skip_if_not_installed("rstan")
  for (family in c("binomial", "normal", "poisson", "negbinomial")) {
    for (seed in 2026:2028) {
      out <- .agd_only_stan_fit(family, seed)
      draws <- as.data.frame(out$fit$draws)
      names <- c(sprintf("mu[%d]", 1:3), "beta[1,1]", "beta[1,2]")
      truth <- unname(out$sim$truth[c("A", "B", "C", "x1", "x2")])
      z <- (colMeans(draws[names]) - truth) /
        vapply(draws[names], stats::sd, 1)
      expect_true(all(abs(z) < 3),
                  label = sprintf("%s, seed %d: z = %s", family, seed,
                                  paste(round(z, 2), collapse = ", ")))
      expect_identical(out$fit$stan_data$n_ipd, 0L)
    }
  }
})

test_that("the resolution check and moment matching read a fit without patients", {
  skip_on_cran()
  skip_if_not_installed("rstan")
  out <- .agd_only_stan_fit("binomial", 2026L)
  res <- suppressWarnings(suppressMessages(check_resolution(out$fit)))
  expect_s3_class(res, "mlumr_resolution")
  loo <- suppressWarnings(suppressMessages(
    calculate_loo(out$fit, moment_match = TRUE)
  ))
  expect_s3_class(loo, "psis_loo")
  expect_identical(nrow(loo$pointwise), 9L)
})

test_that("a survival fit of reconstructed curves alone recovers its parameters", {
  skip_on_cran()
  skip_if_not_installed("rstan")
  dat <- .agd_only_survival(n = 150L, per_trt = 3L, n_int = 16L)
  fit <- suppressWarnings(suppressMessages(mlumr(
    dat, model = "spfa", intercepts = "treatment", distribution = "weibull",
    aux_by = "none", center = FALSE, chains = 2, iter = 600, warmup = 300,
    seed = 2026, refresh = 0, verbose = FALSE
  )))
  expect_identical(fit$stan_data$n_ipd, 0L)
  expect_equal(fit$diagnostics$n_divergent, 0)
  draws <- as.data.frame(fit$draws)
  names <- c(sprintf("mu[%d]", 1:3), "beta[1,1]", "beta[1,2]", "aux_raw[1,1]")
  truth <- c(.agd_only_mu, .agd_only_beta, 1.2)
  z <- (colMeans(draws[names]) - truth) / vapply(draws[names], stats::sd, 1)
  expect_true(all(abs(z) < 3), label = paste("z =", paste(round(z, 2),
                                                          collapse = ", ")))
  # The posterior is narrower than the prior: the arms inform the slopes.
  expect_true(all(vapply(draws[names[4:5]], stats::sd, 1) < 0.5))
  expect_s3_class(suppressWarnings(suppressMessages(check_resolution(fit))),
                  "mlumr_resolution")
  loo <- suppressWarnings(suppressMessages(
    calculate_loo(fit, unit = "arm", moment_match = TRUE)
  ))
  expect_identical(nrow(loo$pointwise), 9L)
})
