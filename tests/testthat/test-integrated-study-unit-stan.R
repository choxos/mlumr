# The study unit under hierarchical intercepts on sampled fits: the closed
# form of a normal outcome, a comparison with refitting without each study,
# moment matching, WAIC, compare_models() across intercept modes, and fits
# from either engine or read back from disk. No pass rule rests on one
# draw of the sampler: the deletion check allows three Monte Carlo SEs.

.isu_fit <- function(dat, family, intercepts = "hierarchical", iter = 2000L,
                     engine = "rstan", seed = 2026L) {
  pr <- .isu_priors()
  if (family != "normal") pr$prior_sigma <- NULL
  if (intercepts != "hierarchical") pr$prior_trt <- pr$prior_het <- NULL
  suppressWarnings(suppressMessages(do.call(mlumr, c(list(
    dat, model = "spfa", intercepts = intercepts, center = FALSE,
    chains = 2, iter = iter, warmup = iter / 2, seed = seed, refresh = 0,
    verbose = FALSE, engine = engine
  ), pr))))
}

.isu_cache <- local({
  cache <- list()
  function(key, make) {
    if (is.null(cache[[key]])) cache[[key]] <<- make()
    cache[[key]]
  }
})

test_that("the integrated study terms of a normal fit match the closed form", {
  skip_on_cran()
  skip_if_not_installed("loo")
  fit <- .isu_cache("normal", function() .isu_fit(.isu_data("normal"), "normal"))
  got <- suppressMessages(.log_lik_by_unit(fit, "study"))
  expect_lt(max(abs(got - .isu_normal_closed_form(fit))), 1e-8)
  # tau as the program draws it, through the transform the unit inverts.
  model <- .loo_mm_model(fit)
  u <- .loo_mm_unconstrain(model, .loo_mm_draws(fit, model))
  expect_equal(exp(u[, match("tau.1", model$pars)]), fit$draws[["tau[1]"]],
               tolerance = 1e-12)
})

test_that("the integrated unit estimates leaving each study out of a normal fit", {
  skip_on_cran()
  skip_if_not_installed("loo")
  fit <- .isu_cache("normal", function() .isu_fit(.isu_data("normal"), "normal"))
  res <- suppressMessages(suppressWarnings(calculate_loo(fit, unit = "study")))
  studies <- fit$data$studies$study
  checked <- 0L
  # The threshold of the loo package for the number of draws.
  threshold <- min(1 - 1 / log10(nrow(fit$draws)), 0.7)
  for (j in seq_along(studies)) {
    k <- res$diagnostics$pareto_k[j]
    if (k >= threshold) next
    refit <- .isu_fit(.isu_data("normal", drop = studies[j]), "normal",
                      iter = 3000L)
    ref <- .isu_deletion_reference(fit, refit, j)
    exact <- ref$elpd
    mcse_exact <- ref$mcse
    mcse <- sqrt(res$pointwise[j, "mcse_elpd_loo"]^2 + mcse_exact^2)
    expect_lt(abs(res$pointwise[j, "elpd_loo"] - exact), 3 * mcse,
              label = paste("study", studies[j]))
    checked <- checked + 1L
  }
  expect_gt(checked, 1L)
})

test_that("moment matching runs on the integrated study unit", {
  skip_on_cran()
  skip_if_not_installed("loo")
  fit <- .isu_cache("normal", function() .isu_fit(.isu_data("normal"), "normal"))
  plain <- suppressMessages(suppressWarnings(calculate_loo(fit, unit = "study")))
  k <- plain$diagnostics$pareto_k
  # The highest k is matched whatever the draws.
  msgs <- character(0)
  res <- withCallingHandlers(
    suppressWarnings(calculate_loo(
      fit, unit = "study", moment_match = list(k_threshold = sort(k, TRUE)[2L])
    )),
    message = function(m) {
      msgs <<- c(msgs, conditionMessage(m))
      invokeRestart("muffleMessage")
    }
  )
  matched <- res$moment_match$unit
  expect_true(which.max(k) %in% matched)
  expect_identical(res$moment_match$k_before, k[matched])
  expect_identical(res$pointwise[-matched, , drop = FALSE],
                   plain$pointwise[-matched, , drop = FALSE])
  expect_true(all(is.finite(res$pointwise[, "elpd_loo"])))
  expect_match(msgs, "integrated over the between-study", all = FALSE)
  expect_match(msgs, "Moment matching: \\d+ of 6 unit\\(s\\)", all = FALSE)
})

test_that("WAIC and compare_models() read the integrated terms on real fits", {
  skip_on_cran()
  skip_if_not_installed("loo")
  dat <- .isu_data("binomial")
  hier <- .isu_cache("binary", function() .isu_fit(dat, "binomial"))
  treat <- .isu_fit(dat, "binomial", intercepts = "treatment")
  integrated <- suppressMessages(.log_lik_by_unit(hier, "study"))
  expect_identical(suppressMessages(suppressWarnings(
    calculate_waic(hier, unit = "study")
  )), suppressWarnings(loo::waic(integrated)))
  utils::capture.output(cmp <- suppressMessages(suppressWarnings(
    compare_models(treatment = treat, hierarchical = hier, criterion = "loo",
                   unit = "study")
  )))
  expect_identical(nrow(cmp), 2L)
  # The conditional terms of the other units are unchanged.
  ll <- extract_log_lik(hier)
  expect_identical(suppressWarnings(calculate_loo(hier)), suppressWarnings(
    loo::loo(ll, r_eff = .relative_eff_from_log_lik(ll, .chain_id(hier)))
  ))
})

test_that("a fit from either engine, or read back from disk, gives the same unit", {
  skip_on_cran()
  skip_if_not_installed("loo")
  fit <- .isu_cache("binary", function() {
    .isu_fit(.isu_data("binomial"), "binomial")
  })
  live <- suppressMessages(.log_lik_by_unit(fit, "study"))
  path <- withr::local_tempfile(fileext = ".rds")
  saveRDS(fit, path)
  expect_identical(suppressMessages(.log_lik_by_unit(readRDS(path), "study")),
                   live)
  skip_if_not(cmdstan_is_usable())
  cfit <- .isu_fit(.isu_data("binomial"), "binomial", engine = "cmdstanr")
  before <- suppressMessages(.log_lik_by_unit(cfit, "study"))
  expect_true(all(is.finite(before)))
  unlink(cfit$stanfit$output_files())
  expect_identical(suppressMessages(.log_lik_by_unit(cfit, "study")), before)
})
