# The exact-target refit of moment_match = list(refit = ...): the data
# without a unit remove exactly its terms, on every installed program and
# unit type, at points away from any draws; the plain mean and the bridge
# against closed forms; and the wiring of a refit into the result, with the
# sampler replaced. No sampling.

.refit_specs <- function() {
  list(
    binary = list(.mm_binary_data(), model = "spfa"),
    normal = list(.mm_normal_data(), model = "spfa"),
    poisson = list(.mm_count_data("poisson"), model = "spfa"),
    negbinomial = list(.mm_count_data("negbinomial"), model = "spfa"),
    joint = list(.mm_joint_data(), model = "spfa", intercepts = "treatment", qr = TRUE),
    joint_hierarchical = list(.mm_joint_data(), model = "spfa",
                              intercepts = "hierarchical",
                              prior_het = prior_normal(0, 0.5)),
    network = list(.sim_several("binomial", "treatment")$data, model = "spfa",
                   intercepts = "treatment"),
    tied_weibull = list(.mm_tied_survival_data(), model = "spfa",
                        distribution = "weibull", aux_by = ".trt",
                        intercepts = "treatment", optimization = "all"),
    tied_mspline = list(.mm_tied_survival_data(), model = "spfa",
                        distribution = "mspline", n_knots = 3, aux_by = ".trt",
                        intercepts = "treatment", optimization = "all")
  )
}

# A few units of each type: the first patient, then the first and last
# units holding aggregate data, any joint cohort and any tied
# pseudo-individual.
.refit_some_units <- function(fit, groups) {
  n_ipd <- fit$stan_data$n_ipd
  agd <- which(vapply(groups, function(g) any(g > n_ipd), logical(1)))
  sd <- fit$stan_data
  extra <- integer(0)
  if (isTRUE(sd$G > 0L)) {
    extra <- c(extra, agd[vapply(groups[agd], function(g) {
      any((g - n_ipd) %in% sd$joint_row)
    }, logical(1))])
  }
  if (!is.null(attr(sd, "tieagg_map"))) {
    map <- attr(sd, "tieagg_map")
    tied <- which(sd$agd_count[map] > 1L)
    extra <- c(extra, agd[vapply(groups[agd], function(g) {
      any((g - n_ipd) %in% tied)
    }, logical(1))][1L])
  }
  unique(stats::na.omit(c(if (n_ipd) 1L, agd[1L], utils::tail(agd, 1L), extra)))
}

test_that("the data without a unit remove exactly its terms, on every program and unit", {
  for (nm in names(.refit_specs())) {
    spec <- .refit_specs()[[nm]]
    fit <- do.call(.mm_mock_fit, spec)
    model <- .loo_mm_model(fit)
    u <- .mm_points(model)
    ll <- .loo_mm_log_lik(model, fit, u)
    for (unit in c("observation", "arm", "aggregate", "study")) {
      groups <- tryCatch(suppressWarnings(.log_lik_units(fit, unit))$groups,
                         error = function(e) NULL)
      if (is.null(groups)) next
      for (i in .refit_some_units(fit, groups)) {
        info <- sprintf("%s, %s %d", nm, unit, i)
        g <- groups[[i]]
        cut <- .loo_refit_model(fit, .loo_refit_cut(fit, g))
        dev <- .mm_log_prob(model, u) - .mm_log_prob(cut, u) - rowSums(ll[, g, drop = FALSE])
        expect_lt(diff(range(dev)), 1e-8 * max(1, abs(dev)), label = info)
        expect_lt(.loo_refit_identity(model, cut, u, rowSums(ll[, g, drop = FALSE])),
                  1e-10, label = info)
      }
    }
  }
})

test_that("a survival arm keeps its basis and integration points when its data go", {
  fit <- .mm_mock_fit(.mm_tied_survival_data(), model = "spfa",
                      distribution = "mspline", n_knots = 3, aux_by = ".trt",
                      intercepts = "treatment", optimization = "all")
  groups <- .log_lik_units(fit, "aggregate")$groups
  sd <- .loo_refit_cut(fit, groups[[length(groups)]])
  # Every pseudo-individual is gone; the arms' rows, their covariates at
  # the integration points and the spline basis stay as fitted.
  expect_identical(as.integer(sd$n_agd), 0L)
  expect_identical(sd$n_agd_rows, fit$stan_data$n_agd_rows)
  expect_identical(sd$X_int, fit$stan_data$X_int)
  expect_identical(sd$lscoef_weights, fit$stan_data$lscoef_weights)
  expect_identical(sd$R_inv, fit$stan_data$R_inv)
  expect_identical(sd$prior_intercept_sd, fit$stan_data$prior_intercept_sd)
})

test_that("a tied pseudo-individual lowers its retained row's multiplicity", {
  fit <- .mm_mock_fit(.mm_tied_survival_data(), model = "spfa",
                      distribution = "weibull", aux_by = ".trt",
                      intercepts = "treatment", optimization = "all")
  sd0 <- fit$stan_data
  map <- attr(sd0, "tieagg_map")
  j <- which(sd0$agd_count[map] > 1L)[1L]
  sd <- .loo_refit_cut(fit, sd0$n_ipd + j)
  expect_identical(as.integer(sd$n_agd), as.integer(sd0$n_agd))
  expect_identical(as.vector(sd$agd_count),
                   as.vector(sd0$agd_count) - tabulate(map[j], length(sd0$agd_count)))
})

# Draws of f = N(0, 1) and of h = N(mu, s^2), with L = f / h up to a
# constant: the leave-one-out density of L under h is known.
.refit_gauss <- function(mu, s, n = 4000L) {
  withr::local_seed(2026)
  xf <- stats::rnorm(n)
  xh <- stats::rnorm(n, mu, s)
  log_l <- function(x) stats::dnorm(x, log = TRUE) - stats::dnorm(x, mu, s, log = TRUE)
  # m = E_h[f / h] = 1, so the exact log density is 0.
  list(ll_h = log_l(xh), ll_f = log_l(xf), chain = rep(1:4, each = n / 4L))
}

test_that("the plain mean is used when it is well estimated, the bridge otherwise", {
  skip_if_not_installed("loo")
  near <- .refit_gauss(0.5, 1.2)
  e <- .loo_refit_estimate(near$ll_h, near$chain, near$ll_f, near$chain)
  expect_identical(e$method, "mean")
  expect_lt(abs(e$elpd), 4 * e$mcse + 1e-3)
  far <- .refit_gauss(4, 2)
  e <- .loo_refit_estimate(far$ll_h, far$chain, far$ll_f, far$chain)
  # Under h the likelihood's large values are rare: the plain mean is too
  # uncertain, the bridge is not.
  expect_gt(e$mean_mcse, 0.02)
  expect_identical(e$method, "bridge")
  expect_lt(abs(e$elpd), 4 * e$mcse + 0.02)
  expect_gt(e$overlap, 0)
  apart <- .refit_gauss(12, 2)
  e <- .loo_refit_estimate(apart$ll_h, apart$chain, apart$ll_f, apart$chain)
  expect_true(is.na(e$method))
  expect_true(is.na(e$elpd))
  expect_match(e$reason, "both too uncertain|the bridge did not converge")
})

test_that("the bridge stays finite when the two samples are far apart", {
  skip_if_not_installed("loo")
  # As where the refit samples a parameter from its prior: the unit's log
  # likelihood at the refit's draws reaches far below the full posterior's.
  withr::local_seed(2026)
  ll_f <- stats::rnorm(2000L, -212, 2)
  ll_h <- -212 - exp(stats::rnorm(4000L, 9, 3))
  e <- NULL
  expect_no_error(e <- .loo_refit_estimate(ll_h, rep(1:4, each = 1000L), ll_f,
                                           rep(1:2, each = 1000L)))
  expect_true(is.na(e$method))
  expect_match(e$reason, "both too uncertain|the bridge did not converge")
  # The same samples shifted by a constant move the bridge by that constant.
  near <- .refit_gauss(4, 2)
  a <- .loo_refit_estimate(near$ll_h, near$chain, near$ll_f, near$chain)
  b <- .loo_refit_estimate(near$ll_h - 5000, near$chain, near$ll_f - 5000, near$chain)
  expect_equal(b$bridge, a$bridge - 5000, tolerance = 1e-10)
  expect_equal(b$bridge_mcse, a$bridge_mcse, tolerance = 1e-8)
})

test_that("a bridge whose iteration does not converge is not accepted", {
  skip_if_not_installed("loo")
  # Samples 1000 nats apart with no spread: the terms of both sides are
  # constant, so their SE is zero and their effective sizes are the draws,
  # yet the fixed point oscillates and never settles.
  ch <- rep(1:4, each = 1000L)
  e <- suppressWarnings(.loo_refit_estimate(rep(-1000, 4000L), ch, rep(0, 4000L), ch))
  expect_false(e$bridge_converged)
  expect_identical(e$bridge_iterations, 1000L)
  expect_gt(abs(e$bridge_change), 1)
  expect_true(is.na(e$method))
  expect_true(is.na(e$elpd))
  expect_match(e$reason, "the bridge did not converge", fixed = TRUE)
  # A bridge that converges says so, with the k and effective size of its
  # terms as the estimate's.
  near <- .refit_gauss(4, 2)
  b <- .loo_refit_estimate(near$ll_h, near$chain, near$ll_f, near$chain)
  expect_identical(b$method, "bridge")
  expect_true(b$bridge_converged)
  expect_lt(b$bridge_iterations, 1000L)
  expect_identical(b$k, b$bridge_k)
  expect_equal(b$n_eff, min(b$ess_refit, b$ess_full))
})

test_that("no dispersed start is made up where the program has no density", {
  fit <- .mm_program_fit()
  cut <- .loo_refit_model(fit, .loo_refit_cut(fit, 121L))
  x <- matrix(NaN, 10L, cut$n_upars)
  expect_error(.loo_refit_inits(cut, x, 4L, 2026L),
               "no dispersed starting point has a finite log density", fixed = TRUE)
})

test_that("the starting points are valid draws of the program without the unit", {
  fit <- .mm_program_fit()
  model <- .loo_mm_model(fit)
  cut <- .loo_refit_model(fit, .loo_refit_cut(fit, 121L))
  x <- .loo_mm_unconstrain(model, .loo_mm_draws(fit, model))
  inits <- .loo_refit_inits(cut, x, 4L, 2026L)
  expect_length(inits, 4L)
  for (v in inits) {
    expect_setequal(names(v), setdiff(cut$sfi$param_names(), "lp__"))
    u <- rstan::unconstrain_pars(cut$instance, v)
    expect_true(is.finite(rstan::log_prob(cut$instance, u, adjust_transform = TRUE)))
  }
  # Three start at distinct stored draws; the last is dispersed.
  starts <- t(vapply(inits, function(v) rstan::unconstrain_pars(cut$instance, v),
                     numeric(ncol(x))))
  hit <- apply(starts, 1L, function(s) any(colSums(abs(t(x) - s)) < 1e-10))
  expect_identical(hit, c(TRUE, TRUE, TRUE, FALSE))
})

test_that("refit settings are checked", {
  expect_error(.moment_match_settings(list(refit = "all")),
               "`moment_match$refit` must be \"none\", \"flagged\"", fixed = TRUE)
  expect_error(.moment_match_settings(list(refit = c(2, 2))), "distinct units")
  expect_error(.moment_match_settings(list(refit = 0)), "distinct units")
  expect_error(.moment_match_settings(list(refit_chains = 1)), "at least 2")
  expect_error(.moment_match_settings(list(refit_iter = 100)), "at least 200")
  expect_error(.moment_match_settings(list(refit_seed = 1.5)), "whole number")
  expect_error(.moment_match_settings(list(refit_adapt_delta = 1)),
               "`moment_match$refit_adapt_delta` must be one number between 0 and 1.",
               fixed = TRUE)
  expect_identical(.moment_match_settings(list(refit = "flagged"))$refit, "flagged")
  skip_if_not_installed("loo")
  fit <- .mm_program_fit()
  expect_error(suppressWarnings(calculate_loo(fit, moment_match = list(refit = 500))),
               "names unit(s) 500, but under unit = \"observation\" the fit has 122",
               fixed = TRUE)
})

# The sampler replaced by draws given here, so that the wiring is checked
# without sampling.
.refit_mocked <- function(fit, draws_of, rhat = 1, divergent = 0, ...) {
  local_mocked_bindings(
    .loo_refit_sample = function(object, model_cut, sd_cut, inits, iter, seed,
                                 adapt_delta = NULL) {
      d <- draws_of(model_cut)
      list(draws = d, chain_id = rep(seq_along(inits), each = nrow(d) / length(inits)),
           adapt_delta = adapt_delta %||% 0.8, divergent = divergent, treedepth = 0,
           rhat = rhat, ess_bulk = 1000, ess_tail = 1000, seconds = 0)
    },
    .package = "mlumr"
  )
  msgs <- character(0)
  res <- withCallingHandlers(
    suppressWarnings(calculate_loo(fit, unit = "aggregate", moment_match = list(...))),
    message = function(m) {
      msgs <<- c(msgs, conditionMessage(m))
      invokeRestart("muffleMessage")
    }
  )
  list(res = res, msg = paste(msgs, collapse = " "))
}

test_that("a refitted unit replaces its matched estimate, with status refitted", {
  skip_if_not_installed("loo")
  fit <- .mm_program_fit()
  model <- .loo_mm_model(fit)
  stored <- .loo_mm_draws(fit, model)
  plain <- suppressMessages(suppressWarnings(
    calculate_loo(fit, unit = "aggregate", moment_match = list(max_iters = 3L))
  ))
  # The stored draws stand in for the refit's: the wiring, not the value.
  r <- .refit_mocked(fit, function(m) stored, max_iters = 3L, refit = "flagged",
                     refit_chains = 4L, refit_seed = 2026L)
  res <- r$res
  i <- 121L
  expect_identical(res$moment_match$status[res$moment_match$unit == i], "refitted")
  rf <- res$refit
  # The printed diagnostics read the refit's k and effective size; matching's
  # k stays in moment_match and in the refit's record.
  expect_identical(unname(res$diagnostics$pareto_k[i]), rf$k)
  expect_identical(unname(res$diagnostics$n_eff[i]), rf$n_eff)
  expect_identical(rf$matched_k, res$moment_match$k[res$moment_match$unit == i])
  expect_identical(rf$matched_k, unname(plain$diagnostics$pareto_k[i]))
  expect_true(is.finite(rf$k))
  expect_identical(rf$unit, i)
  expect_identical(rf$result, "refitted")
  expect_lt(rf$identity, 1e-10)
  expect_equal(unname(res$pointwise[i, "elpd_loo"]), rf$elpd)
  expect_equal(unname(res$pointwise[i, "mcse_elpd_loo"]), rf$mcse)
  expect_equal(rf$matched_elpd, unname(plain$pointwise[i, "elpd_loo"]))
  expect_equal(res$pointwise[i, "elpd_loo"] + res$pointwise[i, "p_loo"],
               plain$pointwise[i, "elpd_loo"] + plain$pointwise[i, "p_loo"],
               tolerance = 1e-12)
  expect_identical(res$pointwise[-i, ], plain$pointwise[-i, ])
  expect_equal(res$estimates["elpd_loo", "Estimate"], sum(res$pointwise[, "elpd_loo"]))
  # The estimate is the plain mean or the bridge of the draws given.
  ll_h <- rowSums(.loo_mm_log_lik(model, fit, .loo_mm_unconstrain(model, stored))[, 121:122])
  expect_equal(rf$mean, .log_sum_exp(ll_h) - log(length(ll_h)), tolerance = 1e-12)
  expect_match(r$msg, "Refitted without the unit, by sampling the posterior without it: all aggregate rows",
               fixed = TRUE)
  expect_match(attr(res, "moment_match_note"), "1 refitted", fixed = TRUE)
})

test_that("a refit that fails its checks keeps the matched estimate and says why", {
  skip_if_not_installed("loo")
  fit <- .mm_program_fit()
  model <- .loo_mm_model(fit)
  stored <- .loo_mm_draws(fit, model)
  plain <- suppressMessages(suppressWarnings(
    calculate_loo(fit, unit = "aggregate", moment_match = list(max_iters = 3L))
  ))
  r <- .refit_mocked(fit, function(m) stored, rhat = 1.0104, max_iters = 3L,
                     refit = 121L)
  res <- r$res
  expect_identical(res$moment_match$status, plain$moment_match$status)
  expect_identical(res$pointwise, plain$pointwise)
  expect_match(res$refit$result, "did not pass the convergence checks", fixed = TRUE)
  # An Rhat just above the limit of 1.01 does not print as the limit.
  expect_match(res$refit$result, "largest Rhat 1.011", fixed = TRUE)
  expect_match(r$msg, "Not refitted, so their matched estimates stand: all aggregate rows",
               fixed = TRUE)
})

test_that("a refit with a divergent transition is declined and names the remedy", {
  skip_if_not_installed("loo")
  fit <- .mm_program_fit()
  model <- .loo_mm_model(fit)
  stored <- .loo_mm_draws(fit, model)
  plain <- suppressMessages(suppressWarnings(
    calculate_loo(fit, unit = "aggregate", moment_match = list(max_iters = 3L))
  ))
  # One divergence among thousands of draws declines the refit, and the
  # adapt_delta asked for reaches the sampler and the message.
  r <- .refit_mocked(fit, function(m) stored, divergent = 1, max_iters = 3L,
                     refit = 121L, refit_adapt_delta = 0.95)
  expect_identical(r$res$pointwise, plain$pointwise)
  expect_identical(r$res$moment_match$status, plain$moment_match$status)
  declined <- paste0("did not pass the convergence checks (divergent 1, ",
                     "at the largest tree depth 0")
  remedy <- "raise moment_match$refit_adapt_delta (it was 0.95) and refit"
  expect_match(r$res$refit$result, declined, fixed = TRUE)
  expect_match(r$res$refit$result, remedy, fixed = TRUE)
  ok <- .refit_mocked(fit, function(m) stored, max_iters = 3L, refit = 121L)
  expect_no_match(ok$res$refit$result, "refit_adapt_delta", fixed = TRUE)
})

test_that("the bridge's SE rests on the serial correlation of its own terms", {
  skip_if_not_installed("loo")
  # Slow chains with rare independent jumps where the unit's likelihood is
  # large: the likelihood looks uncorrelated, the bounded bridge terms do
  # not. f = N(0, 1), h = N(3, 2^2), L = f / h.
  withr::local_seed(2026)
  ar <- function(n, rho) {
    as.numeric(stats::filter(sqrt(1 - rho^2) * stats::rnorm(n), rho,
                             method = "recursive"))
  }
  ch <- rep(1:4, each = 1000L)
  xh <- 3 + 2 * unlist(lapply(1:4, function(c) ar(1000L, 0.99)))
  jump <- stats::runif(4000L) < 0.01
  xh[jump] <- stats::rnorm(sum(jump), -0.5, 0.3)
  xf <- unlist(lapply(1:4, function(c) ar(1000L, 0.99)))
  ll <- function(x) stats::dnorm(x, log = TRUE) - stats::dnorm(x, 3, 2, log = TRUE)
  e <- suppressWarnings(.loo_refit_estimate(ll(xh), ch, ll(xf), ch))
  expect_true(e$bridge_converged)
  reff <- function(x) {
    loo::relative_eff(matrix(exp(x - max(x)), ncol = 1L), chain_id = ch)
  }
  n_h <- 4000 * reff(ll(xh))
  n_f <- 4000 * reff(ll(xf))
  s_f <- n_f / (n_f + n_h)
  s_h <- n_h / (n_f + n_h)
  t_h <- ll(xh) - log(s_f * exp(ll(xh)) + s_h * exp(e$bridge))
  t_f <- -log(s_f * exp(ll(xf)) + s_h * exp(e$bridge))
  rel <- function(lt) {
    t <- exp(lt - max(lt))
    stats::var(t) / mean(t)^2
  }
  own <- sqrt(rel(t_h) / (4000 * reff(t_h)) + rel(t_f) / (4000 * reff(t_f)))
  by_lik <- sqrt(rel(t_h) / n_h + rel(t_f) / n_f)
  expect_equal(e$bridge_mcse, own, tolerance = 1e-8)
  # Here the two differ: the likelihood's efficiency would understate it.
  expect_gt(own / by_lik, 1.1)
})

test_that("a unit named for a refit is matched even below the threshold", {
  skip_if_not_installed("loo")
  fit <- .mm_program_fit()
  model <- .loo_mm_model(fit)
  stored <- .loo_mm_draws(fit, model)
  k <- suppressWarnings(calculate_loo(fit))$diagnostics$pareto_k
  low <- which.min(k)
  local_mocked_bindings(
    .loo_refit_sample = function(object, model_cut, sd_cut, inits, iter, seed,
                                 adapt_delta = NULL) {
      list(draws = stored, chain_id = rep(1:4, each = nrow(stored) / 4L),
           divergent = 0, treedepth = 0, rhat = 1, ess_bulk = 1000,
           ess_tail = 1000, seconds = 0)
    },
    .package = "mlumr"
  )
  res <- suppressMessages(suppressWarnings(calculate_loo(
    fit, moment_match = list(k_threshold = max(k) + 0.1, refit = low)
  )))
  expect_identical(res$moment_match$unit, low)
  expect_identical(res$refit$unit, low)
})
