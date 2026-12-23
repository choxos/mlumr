# Units without which the posterior is improper have no leave-one-out score.

.improper_small_normal <- function(x = c(0, 0, 1, 1), y = c(0, 0, 1, 2)) {
  ipd <- set_ipd(data.frame(trt = "A", y = y, x = x), "trt", "y", "x",
                 family = "normal")
  agd <- set_agd(data.frame(trt = "B", n = 20, y = 0, se = 1, x_mean = 0,
                            x_sd = 0.5),
                 "trt", family = "normal", outcome_n = "n", outcome_mean = "y",
                 outcome_se = "se", cov_means = "x_mean", cov_sds = "x_sd")
  add_integration(combine_data(ipd, agd), n_int = 32L, verbose = FALSE,
                  x = distr(qnorm, mean = x_mean, sd = x_sd))
}

.improper_units <- function(fit, unit = "observation") {
  view <- .tieagg_diagnostic_view(fit)$stan_data
  n <- as.integer(view$n_ipd)
  agd <- n + seq_len(length(view$agd_time) + (fit$family != "survival") *
                       view$n_agd_rows)
  groups <- if (unit == "arm") list(agd) else as.list(agd)
  mlumr:::.improper_without(fit, c(as.list(seq_len(n)), groups))
}

test_that("a patient who alone leaves residual variation is found", {
  # Without patient 3 or 4 the other three are fitted exactly.
  fit <- .mm_mock_fit(.improper_small_normal())
  expect_identical(.improper_units(fit), 3:4)
  fit <- .mm_mock_fit(.improper_small_normal(),
                      prior_sigma = prior_lognormal(0, 1))
  expect_identical(.improper_units(fit), integer(0))
  fit <- .mm_mock_fit(.improper_small_normal(c(0, 0, 1, 1, 2),
                                             c(0, 1, 1, 2, 4)))
  expect_identical(.improper_units(fit), integer(0))
})

test_that("the only evidence of a flat intercept is found", {
  ipd <- set_ipd(data.frame(trt = "A", y = rep(0:1, 5)), "trt", "y")
  agd <- set_agd(data.frame(trt = "B", n = 20, r = 10), "trt",
                 outcome_n = "n", outcome_r = "r")
  dat <- add_integration(combine_data(ipd, agd), verbose = FALSE)
  fit <- .mm_mock_fit(dat, prior_intercept = prior_flat())
  expect_identical(.improper_units(fit), 11L)
  expect_identical(.improper_units(fit, "arm"), 11L)
  expect_identical(.improper_units(.mm_mock_fit(dat)), integer(0))
})

test_that("an event time, or a contradicting censored one, can be the last", {
  arm <- function(trt, time, status) {
    data.frame(trt = trt, study = paste0("S", trt), time = time,
               status = status)
  }
  survival_fit <- function(...) {
    ipd <- set_ipd(arm("A", c(1, 1, 2), c(1, 1, 0)), "trt",
                   family = "survival", time = "time", status = "status",
                   study = "study")
    agd <- set_agd_surv(arm("B", c(1, 2, 2), 1), "trt", time = "time",
                        status = "status", study = "study")
    dat <- suppressMessages(combine_data(ipd, agd))
    .mm_mock_fit(add_integration(dat, verbose = FALSE), ...)
  }
  # Patient 3 is censored after the tied events; without the first
  # pseudo-individual the other two are tied.
  expect_identical(.improper_units(survival_fit(distribution = "lognormal")),
                   3:4)
  expect_identical(.improper_units(survival_fit(distribution = "weibull")),
                   integer(0))
})

test_that("such a unit has no score, and its readers say so", {
  skip_on_cran()
  skip_if_not_installed("loo")
  fit <- suppressWarnings(suppressMessages(mlumr(
    .improper_small_normal(), chains = 2, iter = 600, warmup = 300,
    seed = 2026, refresh = 0, verbose = FALSE
  )))
  expect_warning(out <- calculate_loo(fit),
                 "each one of patient 3 \\(A\\) and patient 4 \\(A\\)")
  expect_identical(which(is.na(out$pointwise[, "elpd_loo"])),
                   c("log_lik_ipd[3]" = 3L, "log_lik_ipd[4]" = 4L))
  expect_identical(out$diagnostics$pareto_k[3:4], c(Inf, Inf))
  expect_true(is.na(out$elpd_loo) && all(is.na(out$estimates)))
  expect_output(print(out), "elpd_loo")
  # A refit would sample the improper posterior.
  matched <- suppressWarnings(suppressMessages(calculate_loo(
    fit, moment_match = list(refit = 4, refit_iter = 600, refit_chains = 2)
  )))
  expect_null(matched$refit)
  expect_true(is.na(matched$pointwise[4L, "elpd_loo"]))
  expect_match(testthat::capture_warnings(calculate_waic(fit)),
               "not an estimate of leave-one-out", all = FALSE)
  expect_error(suppressMessages(loo_R2(fit)), "leave-one-out mean of every")
})
