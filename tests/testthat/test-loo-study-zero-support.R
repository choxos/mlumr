# The study unit of a fit whose aggregate rows can have likelihood zero
# (agd_likelihood = "binomial2" or "binomial_moments"). Importance sampling
# and WAIC read the full posterior, which does not reach the values at which
# a held-out study's rows cannot occur, so they are refused; a refit without
# the study scores it, as it scores an arm or a row. The reasons that hold
# for every estimator (a source or treatment of one study, study intercepts)
# come first. Pure tests with the refit's sampler replaced; the brute-force
# comparisons are in test-loo-refit-cells.R.

.szs_two <- function(...) {
  .program_draws(.mm_mock_fit(.tts_data(...), model = "spfa",
                              agd_likelihood = "binomial2"))
}

.szs_network <- function(intercepts = "treatment",
                         agd_likelihood = "binomial2") {
  sim <- .sim_several("binomial", intercepts,
                      per_trt = if (intercepts == "hierarchical") 3L else 2L)
  args <- list(sim$data, model = "spfa", intercepts = intercepts,
               agd_likelihood = agd_likelihood)
  if (intercepts == "hierarchical") args$prior_het <- prior_normal(0, 0.5)
  .program_draws(do.call(.mm_mock_fit, args))
}

.szs_loo <- function(fit, ...) {
  suppressMessages(suppressWarnings(calculate_loo(fit, unit = "study", ...)))
}

.szs_refit <- list(refit = "flagged")

# The labels of the studies, and those that hold an aggregate row.
.szs_labels <- function(fit) {
  view <- .tieagg_diagnostic_view(fit)
  units <- .log_lik_units(fit, "study")
  n_ipd <- fit$stan_data$n_ipd
  .loo_unit_labels(view, "study", units$groups, n_ipd,
                   ncol(units$log_lik) - n_ipd)
}

.szs_aggregate_studies <- function(fit) {
  n_ipd <- fit$stan_data$n_ipd
  groups <- .log_lik_units(fit, "study")$groups
  .szs_labels(fit)[vapply(groups, function(g) any(g > n_ipd), logical(1))]
}

test_that("a requested refit scores each study of a two-treatment fit with such rows", {
  skip_if_not_installed("loo")
  withr::local_options(mlumr.binomial2_scores_noted = TRUE)
  fit <- .szs_two()
  local_mocked_bindings(.loo_refit_sample = .pulled_sampler(fit),
                        .package = "mlumr")
  res <- .szs_loo(fit, moment_match = .szs_refit)
  expect_identical(nrow(res$pointwise), 4L)
  # The comparator studies are refitted; the patients' studies keep their
  # PSIS or matched terms.
  rf <- res$refit
  expect_identical(rf$label, c("study G1", "study G2"))
  expect_identical(rf$result, rep("refitted", 2L))
  expect_identical(unname(res$pointwise[3:4, "elpd_loo"]), rf$elpd)
  mm <- res$moment_match
  expect_identical(mm$status[mm$unit %in% 3:4], rep("refitted", 2L))
  expect_false(any(mm$status[mm$unit %in% 1:2] %in% c("refitted", "zero support")))
})

test_that("a requested refit scores each study of a fit of the second shape with such rows", {
  skip_if_not_installed("loo")
  withr::local_options(mlumr.binomial2_scores_noted = TRUE)
  for (intercepts in c("treatment", "hierarchical")) {
    fit <- .szs_network(intercepts)
    local_mocked_bindings(.loo_refit_sample = .pulled_sampler(fit),
                          .package = "mlumr")
    # One study named, so that no unit is refitted for its Pareto k: the
    # refits are those of the studies holding aggregate rows.
    aggregate <- .szs_aggregate_studies(fit)
    j <- match(aggregate[1L], .szs_labels(fit))
    res <- .szs_loo(fit, moment_match = list(refit = j))
    rf <- res$refit
    expect_identical(rf$label, aggregate, info = intercepts)
    expect_true(all(rf$result == "refitted"), info = intercepts)
    expect_false(any(c("study S1", "study S3") %in% rf$label), info = intercepts)
    expect_identical(unname(res$pointwise[rf$unit, "elpd_loo"]), rf$elpd,
                     info = intercepts)
  }
})

test_that("a study holding patients and such rows is refitted as one unit", {
  skip_if_not_installed("loo")
  withr::local_options(mlumr.binomial2_scores_noted = TRUE)
  fit <- .szs_two(studies_ipd = c("P1", "G1"))
  local_mocked_bindings(.loo_refit_sample = .pulled_sampler(fit),
                        .package = "mlumr")
  res <- .szs_loo(fit, moment_match = .szs_refit)
  expect_identical(res$refit$label, c("study G1", "study G2"))
  n_ipd <- fit$stan_data$n_ipd
  g1 <- .log_lik_units(fit, "study")$groups[[2L]]
  expect_true(any(g1 <= n_ipd) && any(g1 > n_ipd))
})

test_that("without a refit, each call refuses in its own words", {
  skip_if_not_installed("loo")
  withr::local_options(mlumr.binomial2_scores_noted = TRUE)
  fits <- list(two = .szs_two(), network = .szs_network())
  for (shape in names(fits)) {
    fit <- fits[[shape]]
    for (mm in list(FALSE, TRUE, list(refit = "none"))) {
      err <- expect_error(.szs_loo(fit, moment_match = mm),
                          paste0("calculate_loo() cannot compute PSIS-LOO for ",
                                 "this fit on `unit = \"study\"`"),
                          fixed = TRUE, info = shape)
      msg <- conditionMessage(err)
      expect_match(msg, "with or without moment matching", fixed = TRUE)
      expect_match(msg, "moment_match = list(refit = \"flagged\")", fixed = TRUE)
      expect_no_match(msg, "WAIC reads", fixed = TRUE)
      expect_no_match(msg, "WAIC is not an estimate", fixed = TRUE)
    }
    for (unit in c("observation", "arm", "aggregate")) {
      expect_error(suppressMessages(calculate_loo(fit, unit = unit)),
                   sprintf("for this fit on `unit = \"%s\"`", unit),
                   fixed = TRUE, info = shape)
    }
    err <- expect_error(suppressMessages(calculate_waic(fit, unit = "study")),
                        paste0("calculate_waic() cannot compute WAIC for this ",
                               "fit on `unit = \"study\"`"),
                        fixed = TRUE, info = shape)
    expect_match(conditionMessage(err), "WAIC reads the full posterior only",
                 fixed = TRUE)
    expect_match(conditionMessage(err),
                 "calculate_loo(unit = \"study\", moment_match = list(refit = \"flagged\"))",
                 fixed = TRUE)
    expect_error(suppressMessages(compare_models(
      a = fit, b = fit, criterion = "loo", unit = "study"
    )), "compare_models() cannot compute PSIS-LOO for a on `unit = \"study\"`",
    fixed = TRUE)
    expect_error(suppressMessages(compare_models(
      a = fit, b = fit, criterion = "waic", unit = "study"
    )), "compare_models() cannot compute WAIC for a on `unit = \"study\"`",
    fixed = TRUE)
  }
})

test_that("compare_models scores the study unit of such fits by refits", {
  skip_if_not_installed("loo")
  withr::local_options(mlumr.binomial2_scores_noted = TRUE)
  fit <- .szs_two()
  local_mocked_bindings(.loo_refit_sample = .pulled_sampler(fit),
                        .package = "mlumr")
  out <- suppressMessages(suppressWarnings(utils::capture.output(
    compare_models(a = fit, b = fit, criterion = "loo", unit = "study",
                   moment_match = .szs_refit)
  )))
  expect_true(any(grepl("Model Comparison (LOO)", out, fixed = TRUE)))
  # A refit that fails while one model is scored stops naming the call made.
  stored <- .loo_mm_draws(fit, .loo_mm_model(fit))
  local_mocked_bindings(
    .loo_refit_sample = function(object, model_cut, sd_cut, inits, iter, seed,
                                 adapt_delta = NULL) {
      list(draws = stored, chain_id = rep(1:4, each = nrow(stored) / 4L),
           adapt_delta = 0.8, divergent = 0, treedepth = 0, rhat = 2,
           ess_bulk = 1000, ess_tail = 1000, seconds = 0)
    },
    .package = "mlumr"
  )
  expect_error(suppressMessages(suppressWarnings(utils::capture.output(
    compare_models(a = fit, b = fit, criterion = "loo", unit = "study",
                   moment_match = .szs_refit)
  ))), "compare_models() stopped scoring a: calculate_loo() cannot score study G1",
  fixed = TRUE)
})

test_that("the reasons that hold for every estimator come before the likelihood's", {
  skip_if_not_installed("loo")
  withr::local_options(mlumr.binomial2_scores_noted = TRUE)
  one <- .szs_two(studies_agd = rep("G1", 4L))
  local_mocked_bindings(.loo_refit_sample = .pulled_sampler(one),
                        .package = "mlumr")
  why <- "the comparator rows hold one study (G1)"
  for (mm in list(FALSE, TRUE, .szs_refit)) {
    expect_error(.szs_loo(one, moment_match = mm),
                 paste0("`unit = \"study\"` is not available in calculate_loo(): ",
                        why), fixed = TRUE)
  }
  expect_error(suppressMessages(calculate_waic(one, unit = "study")),
               paste0("`unit = \"study\"` is not available in calculate_waic(): ",
                      why), fixed = TRUE)
  for (criterion in c("loo", "waic")) {
    expect_error(suppressMessages(compare_models(
      a = one, b = one, criterion = criterion, unit = "study"
    )), paste0("compare_models() cannot use `unit = \"study\"` for a: ", why),
    fixed = TRUE)
  }
  study <- .szs_network("study")
  for (mm in list(FALSE, .szs_refit)) {
    expect_error(.szs_loo(study, moment_match = mm),
                 paste0("`unit = \"study\"` is not available in calculate_loo(): ",
                        "under intercepts = \"study\""), fixed = TRUE)
  }
  expect_error(suppressMessages(calculate_waic(study, unit = "study")),
               "is not available in calculate_waic(): under intercepts = \"study\"",
               fixed = TRUE)
})

test_that("a refit carries a declared categorical group's points through", {
  skip_if_not_installed("loo")
  withr::local_options(mlumr.binomial2_scores_noted = TRUE)
  # A three-level variable coded by the indicators g2 and g3 and declared
  # with categorical(): each integration point holds one level. The refit
  # binds the stored points with the held-out rows taken out, so a kept
  # row's points are its declared levels, unchanged.
  withr::local_seed(2026)
  n <- 120L
  code <- sample(0:2, n, TRUE, prob = c(0.6, 0.2, 0.2))
  ipd <- set_ipd(data.frame(trt = "A", study = rep(c("P1", "P2"), n / 2L),
                            y = stats::rbinom(n, 1, 0.4), x = stats::rnorm(n),
                            g2 = as.integer(code == 1), g3 = as.integer(code == 2)),
                 "trt", "y", c("x", "g2", "g3"), study = "study")
  agd <- set_agd(data.frame(trt = "B", study = c("G1", "G1", "G2", "G2"),
                            n = c(150, 120, 100, 200), r = c(50, 45, 32, 80),
                            x_mean = 0, x_sd = 1, g2_mean = c(0.2, 0.3, 0.25, 0.2),
                            g3_mean = c(0.2, 0.1, 0.2, 0.3)),
                 "trt", outcome_n = "n", outcome_r = "r",
                 cov_means = c("x_mean", "g2_mean", "g3_mean"),
                 cov_sds = c("x_sd", NA, NA), study = "study")
  dat <- suppressWarnings(add_integration(
    combine_data(ipd, agd), n_int = 32L, verbose = FALSE,
    x = distr(stats::qnorm, mean = x_mean, sd = x_sd),
    g = categorical(g2 = g2_mean, g3 = g3_mean)
  ))
  fit <- .program_draws(.mm_mock_fit(dat, model = "spfa",
                                     agd_likelihood = "binomial2"))
  sd <- .loo_mm_sampler_data(fit)
  X <- sd$X_int
  # Every point is one level: on the covariates' own scale (the stored
  # points are centered) the indicators are 0 or 1 and at most one is 1.
  g <- match(c("g2", "g3"), dimnames(X)[[3L]])
  raw <- sweep(X[, , g, drop = FALSE], 3L, sd$cov_center[g], "+")
  expect_true(all(abs(raw - round(raw)) < 1e-12) && all(round(raw) %in% c(0, 1)) &&
                all(round(raw[, , 1L] + raw[, , 2L]) <= 1))
  model <- .loo_mm_model(fit)
  u <- .mm_points(model)
  ll <- .loo_mm_log_lik(model, fit, u)
  n_ipd <- fit$stan_data$n_ipd
  for (unit in c("observation", "study")) {
    groups <- .log_lik_units(fit, unit)$groups
    for (g in groups[vapply(groups, function(g) any(g > n_ipd), logical(1))]) {
      cut <- .loo_refit_cut(fit, g)
      kept <- setdiff(seq_len(dim(X)[1L]), g[g > n_ipd] - n_ipd)
      expect_identical(unname(cut$X_int), unname(X[kept, , , drop = FALSE]),
                       info = unit)
      expect_lt(.loo_refit_identity(model, .loo_refit_model(fit, cut), u,
                                    rowSums(ll[, g, drop = FALSE])), 1e-10)
    }
  }
  local_mocked_bindings(.loo_refit_sample = .pulled_sampler(fit),
                        .package = "mlumr")
  res <- .szs_loo(fit, moment_match = .szs_refit)
  expect_identical(res$refit$label, c("study G1", "study G2"))
  expect_true(all(res$refit$result == "refitted"))
})
