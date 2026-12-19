# Rows whose likelihood can be zero (agd_likelihood = "binomial2" or
# "binomial_moments"): importance sampling stays refused for the units that
# hold them, and a requested refit scores those units from samples without
# them. Pure tests with the sampler replaced; the last test samples.

# A two-treatment fit with two-parameter binomial rows, whose stored draws
# and terms come from the installed program at drawn parameter values.
.zs_fit <- function(S = 400L) {
  withr::local_seed(2026)
  n <- 120
  x1 <- stats::rbinom(n, 1, 0.5)
  ipd <- set_ipd(data.frame(trt = "A", y = stats::rbinom(n, 1, 0.4), x1 = x1),
                 "trt", "y", "x1")
  agd <- set_agd(data.frame(trt = "B", n = c(150, 100), r = c(50, 70),
                            x1_mean = c(0.4, 0.5)),
                 "trt", outcome_n = "n", outcome_r = "r", cov_means = "x1_mean")
  dat <- add_integration(combine_data(ipd, agd), n_int = 32, verbose = FALSE,
                         x1 = distr(qbern, prob = x1_mean))
  fit <- .mm_mock_fit(dat, model = "spfa", agd_likelihood = "binomial2")
  model <- .loo_mm_model(fit)
  pars <- matrix(stats::rnorm(S * length(model$pars), 0, 0.1), S)
  colnames(pars) <- .loo_mm_column_names(model$pars)
  upars <- .loo_mm_unconstrain(model, pars)
  ll <- .loo_mm_log_lik(model, fit, upars)
  colnames(ll) <- c(sprintf("log_lik_ipd[%d]", seq_len(n)),
                    sprintf("log_lik_agd[%d]", 1:2))
  lp__ <- apply(upars, 1L, function(u) {
    rstan::log_prob(model$instance, u, adjust_transform = TRUE)
  })
  fit$draws <- as.data.frame(cbind(pars, ll, lp__ = lp__), optional = TRUE)
  fit$chain_ids <- rep(1:2, each = S / 2L)
  fit
}

.zs_sampler <- function(draws, rhat = 1) {
  function(object, model_cut, sd_cut, inits, iter, seed, adapt_delta = NULL) {
    list(draws = draws, chain_id = rep(1:4, each = nrow(draws) / 4L),
         adapt_delta = 0.8, divergent = 0, treedepth = 0, rhat = rhat,
         ess_bulk = 1000, ess_tail = 1000, seconds = 0)
  }
}

test_that("without a refit, LOO of such a fit is refused and names the refit route", {
  skip_if_not_installed("loo")
  fit <- .zs_fit()
  expect_error(calculate_loo(fit), "whose likelihood is zero", fixed = TRUE)
  expect_error(calculate_loo(fit), "moment_match = list(refit = \"flagged\")",
               fixed = TRUE)
  expect_error(calculate_loo(fit, moment_match = TRUE),
               "whose likelihood is zero", fixed = TRUE)
  expect_error(calculate_loo(fit, moment_match = list(refit = "none")),
               "whose likelihood is zero", fixed = TRUE)
})

test_that("a requested refit scores every unit that holds such a row, never by importance sampling", {
  skip_if_not_installed("loo")
  fit <- .zs_fit()
  stored <- .loo_mm_draws(fit, .loo_mm_model(fit))
  local_mocked_bindings(.loo_refit_sample = .zs_sampler(stored), .package = "mlumr")
  msgs <- character(0)
  res <- withCallingHandlers(
    suppressWarnings(calculate_loo(fit, moment_match = list(refit = "flagged"))),
    message = function(m) {
      msgs <<- c(msgs, conditionMessage(m))
      invokeRestart("muffleMessage")
    }
  )
  # Both aggregate rows are refitted; no patient is.
  rf <- res$refit
  expect_identical(rf$unit, 121:122)
  expect_identical(rf$result, rep("refitted", 2L))
  mm <- res$moment_match
  zero <- mm[mm$unit %in% 121:122, ]
  expect_identical(zero$status, rep("refitted", 2L))
  expect_identical(zero$stop, rep("not matched: its likelihood can be zero", 2L))
  expect_identical(zero$steps, c("", ""))
  expect_identical(unname(res$pointwise[121:122, "elpd_loo"]), rf$elpd)
  # Patients keep their PSIS terms.
  ll <- extract_log_lik(fit)
  plain <- suppressWarnings(loo::loo(
    ll, r_eff = .relative_eff_from_log_lik(ll, .chain_id(fit))
  ))
  expect_identical(res$pointwise[1:120, "elpd_loo"], plain$pointwise[1:120, "elpd_loo"])
  # The same under unit = "aggregate": one unit, refitted.
  agg <- suppressMessages(suppressWarnings(calculate_loo(
    fit, unit = "aggregate", moment_match = list(refit = 121L)
  )))
  expect_identical(agg$refit$unit, 121L)
  expect_identical(agg$refit$result, "refitted")
})

test_that("a refit naming other units still refits, and never matches, the units that can be zero", {
  skip_if_not_installed("loo")
  fit <- .zs_fit()
  stored <- .loo_mm_draws(fit, .loo_mm_model(fit))
  local_mocked_bindings(.loo_refit_sample = .zs_sampler(stored), .package = "mlumr")
  # A patient is named; the aggregate unit is refitted too, and only the
  # patient is matched, although the threshold is below every k.
  res <- suppressMessages(suppressWarnings(calculate_loo(
    fit, unit = "aggregate",
    moment_match = list(refit = 1L, k_threshold = -10, max_iters = 1L)
  )))
  expect_identical(res$refit$unit, c(1L, 121L))
  expect_false(121L %in% res$moment_match_blocks$unit)
  mm <- res$moment_match
  expect_identical(mm$stop[mm$unit == 121L], "not matched: its likelihood can be zero")
  expect_identical(mm$steps[mm$unit == 121L], "")
  expect_identical(sum(mm$unit == 121L), 1L)
})

test_that("a unit of such a fit whose refit fails stops the call by name", {
  skip_if_not_installed("loo")
  fit <- .zs_fit()
  stored <- .loo_mm_draws(fit, .loo_mm_model(fit))
  local_mocked_bindings(.loo_refit_sample = .zs_sampler(stored, rhat = 1.2),
                        .package = "mlumr")
  expect_error(suppressWarnings(calculate_loo(fit, unit = "aggregate",
                                              moment_match = list(refit = "flagged"))),
               paste0("calculate_loo() cannot score all aggregate rows: its ",
                      "aggregate rows can have likelihood zero"), fixed = TRUE)
})

test_that("a refit whose likelihood is zero at every draw gives minus infinity, reported", {
  skip_if_not_installed("loo")
  e <- .loo_refit_estimate(rep(-Inf, 400L), rep(1:4, each = 100L),
                           stats::rnorm(400L, -3), rep(1:4, each = 100L))
  expect_identical(e$method, "mean")
  expect_identical(e$elpd, -Inf)
  expect_true(e$all_zero)
  # Some zeros are values of the mean, not failures.
  some <- c(rep(-Inf, 100L), withr::with_seed(2026, stats::rnorm(300L, -3, 0.01)))
  e2 <- .loo_refit_estimate(some, rep(1:4, each = 100L), stats::rnorm(400L, -3, 0.01),
                            rep(1:4, each = 100L))
  expect_equal(e2$mean, .log_sum_exp(some) - log(400), tolerance = 1e-12)
  expect_false(e2$all_zero)
  # Through calculate_loo(): the unit's term and the totals are minus
  # infinity, and the message says so.
  fit <- .zs_fit()
  stored <- .loo_mm_draws(fit, .loo_mm_model(fit))
  local_mocked_bindings(
    .loo_refit_sample = .zs_sampler(stored),
    .loo_refit_estimate = function(ll_h, chain_h, ll_f, chain_f, ...) {
      e
    },
    .package = "mlumr"
  )
  msgs <- character(0)
  res <- withCallingHandlers(
    suppressWarnings(calculate_loo(fit, unit = "aggregate",
                                   moment_match = list(refit = "flagged"))),
    message = function(m) {
      msgs <<- c(msgs, conditionMessage(m))
      invokeRestart("muffleMessage")
    }
  )
  expect_identical(unname(res$pointwise[121L, "elpd_loo"]), -Inf)
  expect_identical(unname(res$estimates["elpd_loo", "Estimate"]), -Inf)
  expect_true(res$refit$all_zero)
  said <- paste0("The likelihood of all aggregate rows is zero at every draw ",
                 "of the posterior without it, so its log predictive density ",
                 "is minus infinity")
  expect_match(paste(msgs, collapse = " "), said, fixed = TRUE)
})

test_that("a refit of each two-parameter binomial row samples and scores it", {
  skip_on_cran()
  skip_if_not_installed("loo")
  # Four comparator rows that agree, so that each row's held-out posterior
  # is informed by the other three (all of them together would leave the
  # comparator intercept to its prior).
  fit <- suppressWarnings(mlumr(.mm_binary_data(r4 = 66), model = "spfa",
                                agd_likelihood = "binomial2", chains = 2,
                                iter = 1000, warmup = 500, refresh = 0,
                                seed = 2026, verbose = FALSE, engine = "rstan"))
  expect_error(suppressWarnings(calculate_loo(fit)),
               "whose likelihood is zero", fixed = TRUE)
  res <- suppressMessages(suppressWarnings(calculate_loo(
    fit, moment_match = list(refit = "flagged", refit_iter = 4000L,
                             refit_adapt_delta = 0.99)
  )))
  rf <- res$refit
  rows <- fit$stan_data$n_ipd + 1:4
  expect_identical(rf$unit, rows)
  expect_identical(rf$result, rep("refitted", 4L))
  expect_true(all(rf$identity < 1e-8))
  expect_true(all(is.finite(rf$elpd)))
  expect_identical(unname(res$pointwise[rows, "elpd_loo"]), rf$elpd)
})
