# check_resolution(): the reweighting and its verdicts on draws of known
# law, the finer data a fit is read on, the estimands and the refusals.
# The program's log density and output are replaced here by functions of
# the Stan data; the Stan tests run the programs.

# A backend that returns `S` draws per chain of every variable the program
# reports, standard normal, so that every estimand varies over the draws.
.rc_backend <- function(S = 50L) {
  function(engine, model_name, stan_data, chains, ...) {
    v <- .program_variable_names(model_name, stan_data)
    n <- S * chains
    withr::local_seed(2026)
    draws <- as.data.frame(matrix(stats::rnorm(n * length(v)), n, length(v),
                                  dimnames = list(NULL, v)), optional = TRUE)
    list(native_fit = NULL, draws = draws,
         chain_ids = rep(seq_len(chains), each = S),
         summary_df = data.frame(variable = v, mean = 0, sd = 1,
                                 `2.5%` = -2, `97.5%` = 2, Rhat = 1,
                                 n_eff = 1000, ess_tail = 1000,
                                 check.names = FALSE),
         n_divergent = 0L, n_max_td = 0L, n_chains_requested = chains,
         n_chains_returned = chains)
  }
}

.rc_mock_fit <- function(data, ...) {
  local_mocked_bindings(.mlumr_fit_backend = .rc_backend(), .package = "mlumr")
  suppressMessages(suppressWarnings(mlumr(
    data, ..., chains = 2, iter = 51, warmup = 1, seed = 2026, refresh = 0,
    verbose = FALSE
  )))
}

# Draws of a known law: the fitted posterior N(0, 1), a finer posterior
# N(mu_f, 1) through the log ratio, and an estimand whose own integral moves
# by `delta`.
.rc_toy <- function(S = 4000L, mu_f = 0.3, delta = 0, label = "fit") {
  theta <- stats::rnorm(S)
  list(lr = stats::dnorm(theta, mu_f, log = TRUE) -
         stats::dnorm(theta, 0, log = TRUE),
       chain_id = rep(1:4, each = S / 4L), coarse = cbind(theta),
       fine = cbind(theta + delta),
       labels = data.frame(estimand = "theta", source = "toy"),
       n_int = 16L, n_fine = 32L, label = label)
}

test_that("the reweighted shift recovers a known move of the posterior", {
  skip_if_not_installed("loo")
  withr::local_seed(2026)
  for (i in 1:5) {
    cmp <- .rc_toy(mu_f = 0.3, delta = 0.1)
    est <- .resolution_assess(list(cmp), 1, tolerance = 0.05)$estimands
    # The exact finer mean is mu_f + delta; the shift is in fitted SDs.
    expect_lt(abs(est$fine_mean - 0.4), 4 * est$fine_mcse + 0.02)
    expect_lt(abs(est$shift * est$sd - (est$fine_mean - est$mean)), 1e-12)
    expect_equal(est$integral, 0.1 / est$sd, tolerance = 1e-10)
    expect_equal(est$integral + est$posterior, est$shift, tolerance = 1e-12)
    expect_lt(abs(est$posterior * est$sd - 0.3), 4 * est$fine_mcse + 0.03)
    expect_identical(est$verdict, "beyond tolerance")
  }
})

test_that("the verdicts follow the tolerance and the Monte Carlo error", {
  skip_if_not_installed("loo")
  withr::local_seed(2026)
  cmp <- .rc_toy(S = 8000L, mu_f = 0, delta = 0)
  # No move: within tolerance.
  expect_identical(.resolution_assess(list(cmp), 1, 0.05)$estimands$verdict,
                   "within tolerance")
  # The estimand's own integral moves by 0.2 SD: beyond 0.05, within 0.5.
  cmp$fine <- cmp$coarse + 0.2 * stats::sd(cmp$coarse[, 1])
  expect_identical(.resolution_assess(list(cmp), 1, 0.05)$estimands$verdict,
                   "beyond tolerance")
  expect_identical(.resolution_assess(list(cmp), 1, 0.5)$estimands$verdict,
                   "within tolerance")
  # A shift that the Monte Carlo error does not place: not assessed.
  noisy <- .rc_toy(S = 400L, mu_f = 0.05)
  out <- .resolution_assess(list(noisy), 1, tolerance = 0.05)$estimands
  expect_gt(out$mcse, 0)
  band <- abs(out$shift) + c(-2, 2) * out$mcse
  if (band[1L] <= 0.05 && band[2L] > 0.05) {
    expect_identical(out$verdict, "not assessed")
  }
  # The verdicts at a tolerance just below and just above the band.
  lo <- .resolution_assess(list(noisy), 1, abs(out$shift) - 2 * out$mcse -
                             1e-6)$estimands$verdict
  hi <- .resolution_assess(list(noisy), 1, abs(out$shift) + 2 * out$mcse +
                             1e-6)$estimands$verdict
  expect_identical(c(lo, hi), c("beyond tolerance", "within tolerance"))
})

test_that("weights that are not trusted leave every estimand not assessed", {
  skip_if_not_installed("loo")
  withr::local_seed(2026)
  far <- .rc_toy(S = 2000L, mu_f = 4)
  out <- .resolution_assess(list(far), 1, tolerance = 0.05)
  expect_gt(out$components$pareto_k, out$components$k_threshold)
  expect_false(out$components$trusted)
  expect_identical(out$estimands$verdict, "not assessed")
  v <- .resolution_verdict(out$estimands, out$components, 16L, 32L)
  expect_identical(v$verdict, "not assessed")
  expect_match(v$advice, "too far .* to be reweighted")
  expect_match(v$advice, "n_int = 32")
  # The default threshold is that of loo for the number of draws.
  expect_equal(out$components$k_threshold, min(1 - 1 / log10(2000), 0.7))
  # A k below the threshold but too few effective draws.
  near <- .rc_toy(S = 2000L, mu_f = 0.5)
  ok <- .resolution_assess(list(near), 1, 0.05)$components
  expect_true(ok$trusted)
  few <- .resolution_assess(list(near), 1, 0.05, min_ess = ok$ess + 1)
  expect_false(few$components$trusted)
  expect_identical(few$estimands$verdict, "not assessed")
  # A threshold given by the caller.
  strict <- .resolution_assess(list(near), 1, 0.05,
                               k_threshold = ok$pareto_k - 0.01)
  expect_false(strict$components$trusted)
})

test_that("equal ratios give equal weights and no Pareto k", {
  skip_if_not_installed("loo")
  wt <- .resolution_weights(rep(-3, 200), rep(1:2, each = 100))
  expect_identical(wt$w, rep(1 / 200, 200))
  expect_true(is.na(wt$k))
  cmp <- .rc_toy(S = 200L)
  cmp$lr <- rep(0, 200)
  cmp$fine <- cmp$coarse
  out <- .resolution_assess(list(cmp), 1, 0.05)
  expect_true(out$components$trusted)
  expect_lt(abs(out$estimands$shift), 1e-14)
  expect_identical(out$estimands$verdict, "within tolerance")
  # An estimand constant over the draws: within when it does not move.
  cmp$coarse[] <- cmp$fine[] <- 2
  expect_identical(.resolution_assess(list(cmp), 1, 0.05)$estimands$verdict,
                   "within tolerance")
  cmp$fine[] <- 2.1
  expect_identical(.resolution_assess(list(cmp), 1, 0.05)$estimands$verdict,
                   "beyond tolerance")
})

test_that("parts are reweighted on their own and mixed at fixed proportions", {
  skip_if_not_installed("loo")
  withr::local_seed(2026)
  a <- .rc_toy(S = 2000L, mu_f = 0, label = "node 1")
  b <- .rc_toy(S = 2000L, mu_f = 0, label = "node 2")
  b$coarse <- b$coarse + 3
  b$fine <- b$fine + 3
  # A ratio that is constant within a part moves nothing: a single
  # reweighting of the stacked draws would move the mixture to part 1.
  a$lr <- rep(5, 2000)
  out <- .resolution_assess(list(a, b), c(1, 5) / 6, tolerance = 0.05)
  est <- out$estimands
  expect_equal(est$fine_mean, est$mean, tolerance = 1e-12)
  expect_identical(est$verdict, "within tolerance")
  m <- c(mean(a$coarse), mean(b$coarse))
  v <- c(stats::var(a$coarse[, 1]), stats::var(b$coarse[, 1]))
  p <- c(1, 5) / 6
  expect_equal(est$mean, sum(p * m))
  expect_equal(est$sd, sqrt(sum(p * (v + (m - sum(p * m))^2))))
  expect_identical(out$components$component, c("node 1", "node 2"))
  expect_identical(out$components$proportion, p)
  # Moves in each part combine at the proportions.
  a$fine <- a$coarse + 0.6
  out2 <- .resolution_assess(list(a, b), p, tolerance = 0.05)$estimands
  expect_equal(out2$fine_mean - out2$mean, 0.6 / 6, tolerance = 1e-12)
})

test_that("parts that hold the same draws give the error of one of them", {
  skip_if_not_installed("loo")
  withr::local_seed(2026)
  one <- .rc_toy(S = 400L, mu_f = 0.05)
  single <- .resolution_assess(list(one), 1, tolerance = 0.05)$estimands
  four <- .resolution_assess(rep(list(one), 4L), rep(0.25, 4L),
                             tolerance = 0.05)$estimands
  expect_equal(four$mcse, single$mcse, tolerance = 1e-12)
  expect_equal(four$fine_mcse, single$fine_mcse, tolerance = 1e-12)
  expect_identical(four$verdict, single$verdict)
})

test_that("the error of a shift holds that of the posterior SD", {
  skip_if_not_installed("loo")
  withr::local_seed(2026)
  S <- 400L
  # Independent draws whose integral moves every one by the same amount: the
  # difference of the means has no error, and D = 1 / sd has the error of
  # the SD, whose variance is D^2 / (2 S) for normal draws.
  move <- function(x, D) {
    cmp <- .rc_toy(S = length(x))
    cmp$lr <- rep(0, length(x))
    cmp$coarse <- cbind(x)
    cmp$fine <- cbind(x + D)
    cmp
  }
  assess <- function(cmp) {
    .resolution_assess(list(cmp), 1, tolerance = 0.05)$estimands
  }
  runs <- vapply(1:100, function(i) {
    est <- assess(move(stats::rnorm(S), 1))
    c(est$shift, est$mcse)
  }, numeric(2))
  expect_equal(mean(runs[2L, ]), sqrt(1 / (2 * S)), tolerance = 0.05)
  covered <- mean(abs(runs[1L, ] - 1) <= stats::qnorm(0.975) * runs[2L, ])
  expect_gt(covered, 0.95 - 4 * sqrt(0.95 * 0.05 / 100))
  # An estimand without a posterior SD keeps numbers that add up.
  flat <- move(rep(0.1, S), 0.2)
  est <- assess(flat)
  expect_identical(c(est$shift, est$integral, est$posterior, est$mcse),
                   c(Inf, Inf, 0, 0))
  expect_identical(est$verdict, "beyond tolerance")
  # A constant of three parts, whose weighted mean is only its rounding away.
  still <- move(rep(0.1, S), 0)
  est <- .resolution_assess(rep(list(still), 3L), c(1, 4, 1) / 6,
                            tolerance = 0.05)$estimands
  expect_identical(c(est$shift, est$mcse), c(0, 0))
  expect_identical(est$verdict, "within tolerance")
})

test_that("the overall verdict is the worst and says what to do", {
  est <- data.frame(verdict = c("within tolerance", "beyond tolerance"))
  comp <- data.frame(trusted = TRUE)
  v <- .resolution_verdict(est, comp, 64L, 128L)
  expect_identical(v$verdict, "beyond tolerance")
  expect_match(v$advice, "Refit at n_int = 128")
  est$verdict[2] <- "not assessed"
  est$reason <- c("", "Monte Carlo error")
  v <- .resolution_verdict(est, comp, 64L, 128L)
  expect_identical(v$verdict, "not assessed")
  expect_match(v$advice, "Monte Carlo error")
  est$verdict[2] <- "within tolerance"
  v <- .resolution_verdict(est, comp, 64L, 128L)
  expect_identical(v$verdict, "within tolerance")
  expect_match(v$advice, "fitted 64 points resolve")
})

test_that("the watched estimands default to the headline ones", {
  fit <- .rc_mock_fit(.rc_binary(16L))
  w <- .resolution_watch(fit, list(), list())
  expect_identical(w, list(marginal_effects = list(), predict = list()))
  expect_identical(.resolution_watch(fit, NULL, list(population = "index")),
                   list(predict = list(population = "index")))
  expect_error(.resolution_watch(fit, NULL, NULL), "nothing to watch")
  expect_error(.resolution_watch(fit, "lor", list()),
               "`effects` must be NULL or a list of named arguments")
  expect_error(.resolution_watch(fit, list(summary = FALSE), list()),
               "sets `summary` of marginal_effects")
  surv <- fit
  surv$family <- "survival"
  expect_identical(.resolution_watch(surv, list(), list())$predict,
                   list(type = "rmst"))
  expect_identical(.resolution_watch(surv, list(), list(type = "survival"))$predict,
                   list(type = "survival"))
})

test_that("the draws of a reader become one column per estimand", {
  wide <- data.frame(a = 1:3 + 0.5, b = 4:6 + 0.5)
  s <- data.frame(variable = c("a", "b"), effect = c("LOR", "RD"),
                  population = "Index", mean = 1)
  r <- .resolution_read_draws(wide, s)
  expect_identical(dim(r$draws), c(3L, 2L))
  expect_identical(r$labels, c("LOR, Index", "RD, Index"))
  long <- data.frame(treatment = rep(c("A", "B"), each = 3), horizon = 5,
                     value = c(1, 2, 3, 10, 20, 30))
  s2 <- data.frame(treatment = c("A", "B"), horizon = 5, mean = c(2, 20))
  r2 <- .resolution_read_draws(long, s2)
  expect_identical(r2$draws, cbind(c(1, 2, 3), c(10, 20, 30)))
  expect_identical(r2$labels, c("A, to t = 5", "B, to t = 5"))
})

test_that("the finer data are the fit's design at more points", {
  dat <- .rc_binary(16L)
  for (qr in c(FALSE, TRUE)) {
    fit <- .rc_mock_fit(dat, qr = qr)
    fine <- .resolution_fine_data(fit, 32L)
    expect_identical(fine$data$n_int, 32L)
    expect_identical(fine$data$integration_points,
                     .integration_at_n_int(fit$data, 32L)$integration_points)
    sd <- fine$stan_data
    expect_identical(sd$n_int, 32L)
    expect_identical(dim(sd$X_int)[2L], 32L)
    expect_equal(sd$X_int, sweep(fine$data$integration_points, 3,
                                 fit$stan_data$cov_center))
    expect_identical(sd$R_inv, fit$stan_data$R_inv)
    expect_identical(sd$Xq_ipd, fit$stan_data$Xq_ipd)
    # The rotated rows of the points are their design times the fitted R_inv.
    layout <- .build_layout(fit$data, model = fit$model)
    d <- .layout_design(layout, fit$stan_data$X_ipd, sd$X_int)$int
    for (k in seq_len(dim(d)[1L])) {
      expect_equal(sd$Xq_int[k, , ], d[k, , ] %*% fit$stan_data$R_inv,
                   tolerance = 1e-12)
    }
    if (qr) {
      # A rotation computed again on the finer points would be another one.
      drop <- c("Xq_ipd", "Xq_int", "R_inv", "qr", "nB")
      fresh <- .mlumr_qr_design(sd[setdiff(names(sd), drop)], layout,
                                qr = TRUE)
      expect_gt(max(abs(fresh$R_inv - fit$stan_data$R_inv)), 1e-6)
    }
    # Every other field is the fit's own, but for empty arrays sized by the
    # number of points.
    same <- setdiff(names(sd), c("n_int", "X_int", "Xq_int"))
    same <- same[lengths(sd[same]) > 0L]
    expect_identical(.resolution_fields_differ(sd[same],
                                               fit$stan_data[same]),
                     character(0))
  }
})

test_that("the Stan data of a fit with a shape regression are rebuilt", {
  d <- .sim_survival_several("two")
  for (args in list(
    list(distribution = "weibull", prior_aux_reg = prior_normal(0, 0.5)),
    list(distribution = "gengamma", center = c(1, 0.2)),
    list(distribution = "mspline", n_knots = 3,
         prior_aux_reg_smooth = prior_exponential(2))
  )) {
    fit <- do.call(.surv_several_fit, c(list(d, aux_regression = ~ x1), args))
    expect_identical(
      .resolution_fields_differ(.resolution_stan_data(fit, fit$data),
                                fit$stan_data),
      character(0), label = args$distribution
    )
  }
})

test_that("a fit whose data or Stan data cannot be rebuilt is refused", {
  skip_if_not_installed("loo")
  fit <- .rc_mock_fit(.rc_binary(16L))
  moved <- fit
  moved$data$integration_points[1, 1, 1] <- 99
  expect_error(.resolution_fine_data(moved, 32L),
               "does not rebuild the points it was fitted with",
               class = "mlumr_resolution_refusal")
  other <- fit
  other$stan_data$prior_intercept_sd <- 123
  expect_error(.resolution_fine_data(other, 32L),
               "differ from those it was fitted with \\(prior_intercept_sd\\)")
  old <- fit
  old$data$integration_specs <- NULL
  expect_error(.resolution_fine_data(old, 32L),
               "store no integration specification")
  none <- fit
  none$data$has_integration <- FALSE
  expect_error(check_resolution(none), "no integration points")
})

test_that("a fit whose aggregate rows are all strata is refused", {
  skip_if_not_installed("loo")
  src <- .strata_sources()
  # The strata are constant in age, which set_strata() notes.
  agd <- suppressWarnings(set_strata(src$agd, data.frame(
    row = c(1, 1, 2, 2), male = c(0, 1, 0, 1), age = c(0.1, 0.1, 0.2, 0.2),
    count = c(60, 40, 25, 25)
  )))
  fit <- .rc_mock_fit(combine_data(src$ipd, agd))
  expect_error(check_resolution(fit), "every aggregate row is given as strata")
  expect_null(.resolution_status_line(fit))
})

test_that("the log ratio must be the change of the aggregate terms", {
  fit <- .rc_mock_fit(.rc_binary(16L))
  gq <- as.matrix(fit$draws)
  S <- nrow(gq)
  expect_silent(.resolution_check_ratio(fit, gq, rep(0, S)))
  agd <- grep("^log_lik_agd\\[", colnames(gq))
  gq2 <- gq
  gq2[, agd[1L]] <- gq2[, agd[1L]] + 0.5
  expect_silent(.resolution_check_ratio(fit, gq2, rep(0.5, S)))
  expect_error(.resolution_check_ratio(fit, gq2, rep(0, S)),
               "not the change of its aggregate likelihood terms")
  gq3 <- gq
  ipd <- grep("^log_lik_ipd\\[", colnames(gq))
  gq3[, ipd[1L]] <- gq3[, ipd[1L]] + 0.5
  expect_error(.resolution_check_ratio(fit, gq3, rep(0, S)),
               "something other than the aggregate rows reads the points")
})

test_that("the refusals of the program's binding are worded for the check", {
  e <- expect_error(.resolution_reword(stop(
    "calculate_loo() cannot use moment matching for this fit: it was ",
    "sampled from the Stan program x, which this version of mlumr no longer ",
    "installs (it installs y). Refit with this version for moment matching, ",
    "or use moment_match = FALSE.", call. = FALSE
  )), class = "mlumr_resolution_refusal")
  expect_identical(conditionMessage(e), paste0(
    "check_resolution() cannot check this fit: it was sampled from the Stan ",
    "program x, which this version of mlumr no longer installs (it installs ",
    "y). Refit with this version to check its resolution."
  ))
  e2 <- expect_error(.resolution_reword(stop(
    "calculate_loo() cannot use moment matching for this fit: the fit does ",
    "not store the draws of beta_tilde[1], which moment matching moves. ",
    "Refit keeping every parameter of the program.", call. = FALSE
  )))
  expect_match(conditionMessage(e2), "beta_tilde\\[1\\], which this check reads")
  expect_error(.resolution_reword(stop("other")), "^other$")
})

test_that("check_resolution() reads the estimands at the finer points", {
  skip_if_not_installed("loo")
  dat <- .rc_binary(16L)
  fit <- .rc_mock_fit(dat)
  local_mocked_bindings(.resolution_stan_engine = .rc_engine(),
                        .package = "mlumr")
  res <- check_resolution(fit, effects = NULL)
  est <- res$estimands
  expect_s3_class(res, "mlumr_resolution")
  expect_identical(res$n_int, 16L)
  expect_identical(res$n_int_fine, 32L)
  expect_identical(est$source, rep("predict", 4L))
  fine <- .resolution_fine_data(fit, 32L)$stan_data
  move <- 10 * (mean(fine$X_int^2) - mean(fit$stan_data$X_int^2))
  expect_gt(abs(move), 1e-4)
  comparator <- grepl("Comparator", est$estimand)
  expect_equal(est$fine_mean[comparator] - est$mean[comparator],
               rep(move, 2), tolerance = 1e-10)
  expect_equal(est$integral[comparator], move / est$sd[comparator],
               tolerance = 1e-10)
  # The patients' own population has no integral part.
  expect_identical(est$integral[!comparator], c(0, 0))
  expect_lt(max(abs(est$posterior[comparator])), 1e-12)
  # The fit keeps its record, and the record silences its status line.
  expect_identical(res$fit$resolution$verdict, res$verdict)
  expect_match(.resolution_status_line(fit), "n_int = 16\\) has not been checked")
  if (identical(res$verdict, "within tolerance")) {
    expect_null(.resolution_status_line(res$fit))
  } else {
    expect_match(.resolution_status_line(res$fit), "was checked")
  }
  expect_message(.resolution_message(fit),
                 "has not been checked; check_resolution\\(fit\\) checks it",
                 class = "mlumr_resolution_status")
  out <- capture.output(print(res))
  expect_lte(length(out), 10L)
  expect_match(out[1L], "16 points against 32")
  expect_match(out[length(out)], "^Verdict: ")
})

test_that("the log ratio reweights the draws toward the finer points", {
  skip_if_not_installed("loo")
  fit <- .rc_mock_fit(.rc_binary(16L))
  local_mocked_bindings(.resolution_stan_engine = .rc_engine(lp_slope = 0),
                        .package = "mlumr")
  flat <- check_resolution(fit, effects = NULL, min_ess = 0)
  local_mocked_bindings(.resolution_stan_engine = .rc_engine(lp_slope = 1),
                        .package = "mlumr")
  # Without a change of the aggregate terms the ratio is refused.
  expect_error(check_resolution(fit, effects = NULL, min_ess = 0),
               "not the change of its aggregate likelihood terms")
  expect_true(all(flat$components$trusted))
})

test_that("check_resolution() checks its arguments", {
  fit <- .rc_mock_fit(.rc_binary(16L))
  expect_error(check_resolution(list()), "must be an mlumr_fit")
  expect_error(check_resolution(fit, factor = 1), "`factor` must be one finite number above 1")
  expect_error(check_resolution(fit, tolerance = 0), "`tolerance`")
  expect_error(check_resolution(fit, refit = NA), "refit")
  expect_error(check_resolution(fit, min_ess = -1), "`min_ess`")
  expect_error(check_resolution(fit, chains = 2), "only with `refit = TRUE`")
})

test_that("refits stop within tolerance or at the cap", {
  skip_if_not_installed("loo")
  fit <- .rc_mock_fit(.rc_binary(16L))
  seen <- new.env()
  seen$refits <- integer(0)
  local_mocked_bindings(
    .resolution_once = function(fit, factor, ...) {
      n <- as.integer(fit$data$n_int)
      verdict <- if (n >= seen$within_at) "within tolerance" else
        "beyond tolerance"
      list(estimands = data.frame(estimand = "e", source = "s", shift = 0.1,
                                  verdict = verdict),
           components = data.frame(pareto_k = 0.1, trusted = TRUE),
           verdict = verdict, advice = "advice.", n_int = n,
           n_int_fine = as.integer(2 * n))
    },
    .resolution_refit = function(fit, n_int, dots) {
      seen$refits <- c(seen$refits, n_int)
      fit$data$n_int <- n_int
      fit
    },
    .package = "mlumr"
  )
  seen$within_at <- 64L
  res <- check_resolution(fit, refit = TRUE, max_n_int = 1024)
  expect_identical(seen$refits, c(32L, 64L))
  expect_identical(res$history$n_int, c(16L, 32L, 64L))
  expect_identical(res$verdict, "within tolerance")
  expect_false(res$capped)
  expect_identical(res$fit$data$n_int, 64L)
  # A cap of 64: the refits at 32 and 64 run, the one at 128 does not.
  seen$refits <- integer(0)
  seen$within_at <- 10000L
  res <- check_resolution(fit, refit = TRUE, max_n_int = 64)
  expect_identical(seen$refits, c(32L, 64L))
  expect_true(res$capped)
  expect_identical(res$fit$data$n_int, 64L)
  expect_match(res$advice, "would exceed max_n_int = 64")
  # Without refit = TRUE nothing is refitted.
  seen$refits <- integer(0)
  res <- check_resolution(fit)
  expect_identical(seen$refits, integer(0))
  expect_identical(nrow(res$history), 1L)
  # The default cap: 16 times the family's default number of points.
  seen$within_at <- 10000L
  res <- check_resolution(fit, refit = TRUE)
  expect_identical(max(seen$refits), 4096L)
})

test_that("an imputed fit is checked and refitted imputation by imputation", {
  dat <- .several_imputed(ks = 1:2)
  local_mocked_bindings(.mlumr_fit_backend = .rc_backend(), .package = "mlumr")
  fit <- suppressMessages(suppressWarnings(mlumr(
    dat, model = "spfa", intercepts = "treatment", chains = 2, iter = 51,
    warmup = 1, seed = 2026, refresh = 0, verbose = FALSE
  )))
  parts <- .resolution_parts(fit)
  expect_length(parts, 2L)
  expect_identical(vapply(parts, `[[`, 1, "proportion"), c(0.5, 0.5))
  expect_identical(vapply(parts, `[[`, "", "label"),
                   c("imputation 1", "imputation 2"))
  re <- suppressMessages(suppressWarnings(.resolution_refit(fit, 128L,
                                                            list())))
  expect_s3_class(re, "mlumr_mi_fit")
  expect_identical(vapply(re$fits, function(f) f$data$n_int, 1L),
                   c(128L, 128L))
  for (k in 1:2) {
    expect_identical(re$fits[[k]]$data$integration_points,
                     .integration_at_n_int(fit$fits[[k]]$data,
                                           128L)$integration_points)
  }
  expect_match(.resolution_status_line(fit), "n_int = 64")
  # Marked parts say nothing; the whole says the line once.
  quiet <- .resolution_quiet_parts(fit)
  expect_null(.resolution_status_line(quiet$fits[[1L]]))
  expect_match(.resolution_status_line(fit$fits[[1L]]), "n_int = 64")
  expect_match(.resolution_status_line(quiet), "n_int = 64")
})

test_that("a pooled fit is checked node by node at the rule's weights", {
  fit <- list(joint_pool = list(
    nodes = data.frame(node = 1:3, rho = c(0.1, 0.3, 0.5),
                       weight = c(1, 4, 1) / 6),
    fits = lapply(1:3, function(k) {
      structure(list(k = k), class = c("mlumr_fit", "list"))
    })
  ))
  class(fit) <- c("mlumr_fit", "list")
  parts <- .resolution_parts(fit)
  expect_identical(vapply(parts, function(p) p$fit$k, 1L), 1:3)
  expect_equal(vapply(parts, `[[`, 1, "proportion"), c(1, 4, 1) / 6)
  expect_match(parts[[2L]]$label, "^node 2 \\(rho 0.3\\)$")
})

test_that("a pooled fit is refitted from its data and pooled again", {
  fit <- .rc_mock_fit(.rc_joint_data(cor = NULL))
  expect_length(fit$joint_pool$fits, 3L)
  parts <- .resolution_parts(fit)
  expect_equal(vapply(parts, `[[`, 1, "proportion"), c(1, 4, 1) / 6)
  local_mocked_bindings(.mlumr_fit_backend = .rc_backend(), .package = "mlumr")
  re <- suppressMessages(suppressWarnings(.resolution_refit(fit, 32L, list())))
  expect_length(re$joint_pool$fits, 3L)
  expect_identical(re$data$n_int, 32L)
  expect_identical(vapply(re$joint_pool$fits, function(f) f$data$n_int, 1L),
                   rep(32L, 3L))
  expect_identical(re$joint_pool$nodes$rho, fit$joint_pool$nodes$rho)
})

test_that("draws that have not converged leave every estimand not assessed", {
  skip_if_not_installed("loo")
  withr::local_seed(2026)
  cmp <- .rc_toy(S = 2000L, mu_f = 0, delta = 0)
  cmp$rhat <- 1.004
  ok <- .resolution_assess(list(cmp), 1, 0.05)
  expect_true(ok$components$converged)
  expect_identical(ok$estimands$verdict, "within tolerance")
  # One chain stuck elsewhere: the draws are not a sample of the posterior,
  # whatever the weights say.
  cmp$rhat <- 1.53
  out <- .resolution_assess(list(cmp), 1, 0.05)
  expect_false(out$components$converged)
  expect_true(out$components$trusted)
  expect_identical(out$estimands$verdict, "not assessed")
  v <- .resolution_verdict(out$estimands, out$components, 16L, 32L)
  expect_identical(v$verdict, "not assessed")
  expect_match(v$advice, "have not converged \\(largest Rhat 1.53")
  # A refit at more points does not mend it, so the refits stop there.
  fit <- .rc_mock_fit(.rc_binary(16L))
  seen <- new.env()
  seen$refits <- 0L
  local_mocked_bindings(
    .resolution_once = function(fit, factor, ...) {
      n <- as.integer(fit$data$n_int)
      list(estimands = data.frame(estimand = "e", source = "s", shift = 0.1,
                                  verdict = "not assessed"),
           components = data.frame(pareto_k = 0.1, trusted = TRUE,
                                   max_rhat = 1.53, converged = FALSE),
           verdict = "not assessed", advice = "advice.", n_int = n,
           n_int_fine = 2L * n)
    },
    .resolution_refit = function(fit, n_int, dots) {
      seen$refits <- seen$refits + 1L
      fit$data$n_int <- n_int
      fit
    },
    .package = "mlumr"
  )
  res <- check_resolution(fit, refit = TRUE)
  expect_identical(seen$refits, 0L)
  expect_identical(nrow(res$history), 1L)
})

test_that("an estimand undefined at some draws is not assessed, the others judged", {
  skip_if_not_installed("loo")
  withr::local_seed(2026)
  cmp <- .rc_toy(S = 4000L, mu_f = 0, delta = 0)
  cmp$coarse <- cbind(cmp$coarse, cmp$coarse[, 1] * 2)
  cmp$fine <- cbind(cmp$fine, cmp$fine[, 1] * 2 + 0.6)
  cmp$labels <- data.frame(estimand = c("median", "theta2"), source = "toy")
  # A median not reached at five draws of the fitted reading, and a ratio
  # over zero at one draw of the finer reading.
  cmp$coarse[1:5, 1] <- NA
  cmp$fine[9, 1] <- Inf
  out <- .resolution_assess(list(cmp), 1, 0.05)
  est <- out$estimands
  expect_identical(est$verdict, c("not assessed", "beyond tolerance"))
  expect_identical(est$reason, c("undefined at 6 of 4000 draws", ""))
  expect_identical(est$undefined, c(6L, 0L))
  expect_true(is.na(est$shift[1L]))
  v <- .resolution_verdict(est, out$components, 16L, 32L)
  expect_identical(v$verdict, "beyond tolerance")
  expect_match(v$advice, "1 estimand\\(s\\) are not finite at some draws")
  expect_match(v$advice, "median\\. They are not assessed; the others are judged")
  # Only undefined estimands: the overall verdict is not assessed.
  one <- cmp
  one$coarse <- one$coarse[, 1, drop = FALSE]
  one$fine <- one$fine[, 1, drop = FALSE]
  one$labels <- one$labels[1L, ]
  est1 <- .resolution_assess(list(one), 1, 0.05)
  v1 <- .resolution_verdict(est1$estimands, est1$components, 16L, 32L)
  expect_identical(v1$verdict, "not assessed")
  expect_identical(.resolution_max_shift(c(NA, -0.2, 0.1)), 0.2)
  expect_true(is.na(.resolution_max_shift(NA_real_)))
})

test_that("every computed number the check branches on may be undefined", {
  skip_if_not_installed("loo")
  # The Monte Carlo error of a series that is not finite is not a number.
  expect_true(is.na(.resolution_mc_error(c(1, NA, -1), rep(1L, 3))))
  expect_true(is.na(.resolution_mc_error(c(1, Inf, -1), rep(1L, 3))))
  # Weights: a Pareto k or an effective sample size that is not a number is
  # not trusted; equal weights (no k) are.
  expect_true(.resolution_trusted(NA_real_, 500, 0.7, 100))
  expect_false(.resolution_trusted(NaN, 500, 0.7, 100))
  expect_false(.resolution_trusted(0.2, NA_real_, 0.7, 100))
  # A draw whose density at the finer points is zero gets weight zero; a
  # ratio that is not a number is refused.
  withr::local_seed(2026)
  lr <- stats::rnorm(400, 0, 0.1)
  lr[3] <- -Inf
  wt <- .resolution_weights(lr, rep(1:2, each = 200))
  expect_identical(wt$w[3], 0)
  expect_equal(sum(wt$w), 1)
  lr[4] <- NaN
  expect_error(.resolution_weights(lr), "not a number, infinite",
               class = "mlumr_resolution_refusal")
  expect_error(.resolution_weights(rep(-Inf, 10)), "minus infinity")
  # Comparisons of stored and recomputed numbers: the same infinity, or
  # both not a number, agree.
  expect_identical(.resolution_relative_gap(c(1, -Inf, NA), c(1, -Inf, NA)),
                   0)
  expect_identical(.resolution_relative_gap(c(1, -Inf), c(1, Inf)), Inf)
  expect_identical(.resolution_relative_gap(c(1, 2), c(1, NA)), Inf)
  expect_equal(.resolution_relative_gap(2.5, 2), 0.25)
  expect_identical(.resolution_relative_gap(numeric(0), numeric(0)), 0)
})

# The status lines a call says, counted, whether or not a caller passed
# them on as plain messages.
.rc_status_lines <- function(code) {
  lines <- character(0)
  withCallingHandlers(
    suppressWarnings(code),
    message = function(m) {
      text <- conditionMessage(m)
      if (grepl("resolution of the integration points", text)) {
        lines <<- c(lines, text)
      }
      invokeRestart("muffleMessage")
    }
  )
  lines
}

test_that("a fit says once that its resolution was not checked", {
  local_mocked_bindings(.mlumr_fit_backend = .rc_backend(), .package = "mlumr")
  run <- function(dat, verbose, ...) {
    mlumr(dat, ..., chains = 2, iter = 51, warmup = 1, seed = 2026,
          refresh = 0, verbose = verbose)
  }
  said <- .rc_status_lines(fit <- run(.rc_binary(16L), TRUE))
  expect_identical(said, paste0(
    "The resolution of the integration points (n_int = 16) has not been ",
    "checked; check_resolution(fit) checks it.\n"
  ))
  expect_length(.rc_status_lines(run(.rc_binary(16L), FALSE)), 0L)
  expect_length(.rc_status_lines(check_diagnostics(fit)), 1L)
  # A stored check within tolerance at the fit's own n_int: nothing; one at
  # another n_int, or not within tolerance: the line again, or the verdict.
  fit$resolution <- list(verdict = "within tolerance", n_int = 16L,
                         n_int_fine = 32L, tolerance = 0.05, max_shift = 0.01)
  expect_length(.rc_status_lines(check_diagnostics(fit)), 0L)
  fit$resolution$verdict <- "beyond tolerance"
  expect_match(.rc_status_lines(check_diagnostics(fit)),
               "was checked: beyond tolerance")
  # Imputed data: one line for the call, not one per imputation.
  mi <- NULL
  expect_length(.rc_status_lines(
    mi <- run(.several_imputed(ks = 1:2), TRUE, model = "spfa",
              intercepts = "treatment")
  ), 1L)
  expect_length(.rc_status_lines(check_diagnostics(mi)), 1L)
  expect_length(.rc_status_lines(run(.several_imputed(ks = 1:2), FALSE,
                                     model = "spfa",
                                     intercepts = "treatment")), 0L)
  # A fit pooled over an estimated correlation: one line, not one per node.
  pooled <- NULL
  expect_length(.rc_status_lines(
    pooled <- run(.rc_joint_data(cor = NULL), TRUE)
  ), 1L)
  expect_length(.rc_status_lines(check_diagnostics(pooled)), 1L)
})

test_that("a fit whose rows are all strata says nothing about resolution", {
  local_mocked_bindings(.mlumr_fit_backend = .rc_backend(), .package = "mlumr")
  src <- .strata_sources()
  agd <- suppressWarnings(set_strata(src$agd, data.frame(
    row = c(1, 1, 2, 2), male = c(0, 1, 0, 1), age = c(0.1, 0.1, 0.2, 0.2),
    count = c(60, 40, 25, 25)
  )))
  said <- .rc_status_lines(fit <- mlumr(
    combine_data(src$ipd, agd), chains = 2, iter = 51, warmup = 1,
    seed = 2026, refresh = 0, verbose = TRUE
  ))
  expect_length(said, 0L)
  expect_length(.rc_status_lines(check_diagnostics(fit)), 0L)
})

test_that("print and summary show a stored check of the resolution", {
  fit <- .rc_mock_fit(.rc_binary(16L))
  plain <- utils::capture.output(print(fit))
  expect_false(any(grepl("Resolution of the integration points", plain)))
  fit$resolution <- list(verdict = "beyond tolerance", n_int = 16L,
                         n_int_fine = 32L, tolerance = 0.05, max_shift = 0.31)
  shown <- paste0("Resolution of the integration points: beyond tolerance ",
                  "at n_int = 16 against 32 points (largest shift 0.31 ",
                  "posterior SD, tolerance 0.05)")
  expect_true(any(utils::capture.output(print(fit)) == shown))
  expect_true(any(utils::capture.output(summary(fit)) == shown))
  net <- .rc_mock_fit(.sim_several("binomial", "study", n_int = 16L)$data,
                      model = "spfa", intercepts = "study", center = FALSE)
  net$resolution <- fit$resolution
  expect_true(any(utils::capture.output(print(net)) == shown))
  expect_true(any(utils::capture.output(summary(net)) == shown))
  local_mocked_bindings(.mlumr_fit_backend = .rc_backend(), .package = "mlumr")
  mi <- suppressMessages(suppressWarnings(mlumr(
    .several_imputed(ks = 1:2), model = "spfa", intercepts = "treatment",
    chains = 2, iter = 51, warmup = 1, seed = 2026, refresh = 0,
    verbose = FALSE
  )))
  mi$resolution <- fit$resolution
  expect_true(any(utils::capture.output(print(mi)) == shown))
  expect_true(any(utils::capture.output(summary(mi)) == shown))
})

test_that("the status line follows verbose on every path that fits", {
  local_mocked_bindings(.mlumr_fit_backend = .rc_backend(), .package = "mlumr")
  run <- function(dat, verbose, ...) {
    mlumr(dat, ..., chains = 2, iter = 51, warmup = 1, seed = 2026,
          refresh = 0, verbose = verbose)
  }
  # A fit pooled over an estimated correlation, quiet.
  expect_length(.rc_status_lines(run(.rc_joint_data(cor = NULL), FALSE)), 0L)
  # Imputed data whose imputations are each pooled: one line for the call
  # when verbose, none otherwise.
  mi_pooled <- .rc_joint_imputed()
  fit <- NULL
  expect_length(.rc_status_lines(fit <- run(mi_pooled, TRUE)), 1L)
  expect_s3_class(fit, "mlumr_mi_fit")
  expect_false(is.null(fit$fits[[1L]]$joint_pool))
  expect_length(.rc_status_lines(run(mi_pooled, FALSE)), 0L)
  expect_length(.rc_status_lines(check_diagnostics(fit)), 1L)
  # Refits read for their estimates say none, whatever `verbose` says, and
  # their other messages still follow it.
  one <- run(.rc_binary(16L), FALSE)
  said <- character(0)
  withCallingHandlers(
    suppressWarnings(integration_sensitivity(one, cor_scale = 0,
                                             verbose = TRUE)),
    message = function(m) {
      said <<- c(said, conditionMessage(m))
      invokeRestart("muffleMessage")
    }
  )
  expect_true(any(grepl("Fitting complete", said)))
  expect_false(any(grepl("resolution of the integration points", said)))
  expect_length(.rc_status_lines(prior_sensitivity(
    one, prior_beta_scales = 1, verbose = TRUE
  )), 0L)
  expect_length(.rc_status_lines(prior_sensitivity(
    one, prior_beta_scales = 1, verbose = FALSE
  )), 0L)
  # The refit of check_resolution(refit = TRUE) carries its own check, which
  # print() shows; it says no line on the way.
  expect_length(.rc_status_lines(.resolution_refit(one, 32L, list())), 0L)
})

test_that("a family the builder does not know is refused by name", {
  fit <- .rc_mock_fit(.rc_binary(16L))
  made_up <- fit
  made_up$family <- "made_up_family"
  expect_error(.resolution_stan_data(made_up, made_up$data), paste0(
    "check_resolution\\(\\) cannot check this fit: its family or likelihood ",
    "\"made_up_family\" is not one whose Stan data this check rebuilds"
  ), class = "mlumr_resolution_refusal")
  expect_error(check_resolution(made_up), "\"made_up_family\"",
               class = "mlumr_resolution_refusal")
  side <- fit
  side$likelihood[["agd"]] <- "made_up_rows"
  expect_error(.resolution_stan_data(side, side$data), "\"made_up_rows\"")
  # The families and aggregate likelihoods it knows pass the guard.
  expect_true(.resolution_known_family(fit))
  fit$likelihood[["agd"]] <- "binomial2"
  expect_true(.resolution_known_family(fit))
})

test_that("an estimand label leaves out missing fields and contrast parts", {
  expect_identical(.estimand_label(data.frame(
    variable = "lor[A vs B, S1]", effect = "LOR", treatment_a = "A",
    study_a = NA, treatment_b = "B", study_b = NA, contrast = "A vs B",
    population = "S1", study_effect = "typical", mean = 0.1
  )), "LOR, A vs B, S1, typical")
  expect_identical(.estimand_label(list(effect = "HR", population = "Index",
                                        at_time = 2.5)),
                   "HR, Index, at t = 2.5")
  expect_identical(.estimand_label(list(treatment = "A", study = NA,
                                        population = "", horizon = 5)),
                   "A, to t = 5")
  expect_identical(.estimand_label(list(study = NA_character_)), "")
  # A row without a contrast keeps its treatments and studies.
  expect_identical(.estimand_label(list(treatment_a = "A", study_a = "S1",
                                        treatment_b = "B", study_b = NA)),
                   "A, S1, B")
})

test_that("labels of every reader carry no missing field", {
  local_mocked_bindings(.resolution_stan_engine = .rc_engine(),
                        .package = "mlumr")
  read <- function(fit, fun, ...) {
    d <- suppressMessages(suppressWarnings(fun(fit, ..., summary = FALSE)))
    s <- suppressMessages(suppressWarnings(fun(fit, ..., summary = TRUE)))
    .resolution_read_draws(d, s)$labels
  }
  clean <- function(lab, label) {
    expect_false(any(grepl("(^|, )NA(,|$)", lab)), label = label)
    expect_false(anyDuplicated(lab) > 0L, label = label)
    expect_true(all(nzchar(lab)), label = label)
  }
  target <- data.frame(x1 = c(0, 1), x2 = c(0, 1))
  # Two treatments: effects, predictions, a target population.
  two <- .rc_mock_fit(.rc_binary(16L))
  lab <- read(two, marginal_effects)
  clean(lab, "two treatments, effects")
  expect_true("LOR, Comparator" %in% lab)
  clean(read(two, predict.mlumr_fit), "two treatments, predictions")
  lab <- read(two, marginal_effects, newdata = target)
  clean(lab, "two treatments, target")
  expect_true("LOR, Target" %in% lab)
  # Several treatments: by study, by treatment (no study in the rows),
  # hierarchical (with the study effect), and a target population.
  for (ic in c("study", "treatment", "hierarchical")) {
    fit <- .rc_mock_fit(.sim_several("binomial", ic, n_int = 16L)$data,
                        model = "spfa", intercepts = ic, center = FALSE,
                        prior_het = if (ic == "hierarchical") {
                          prior_normal(0, 0.5)
                        })
    lab <- read(fit, marginal_effects, population = ".all")
    clean(lab, paste(ic, "effects"))
    clean(read(fit, predict.mlumr_fit, population = ".all"),
          paste(ic, "predictions"))
    clean(read(fit, marginal_effects, newdata = target),
          paste(ic, "target"))
    if (ic == "treatment") expect_true("LOR, A vs B, S1" %in% lab)
    if (ic == "hierarchical") expect_true("LOR, A vs B, S1, typical" %in% lab)
    res <- check_resolution(fit, min_ess = 0)
    clean(res$estimands$estimand, paste(ic, "check_resolution()"))
    out <- utils::capture.output(print(res))
    expect_false(any(grepl("(^|, )NA(,| \\()", out)), label = ic)
  }
  # Conditional effects at a covariate profile.
  cond <- suppressMessages(suppressWarnings(conditional_effects(
    two, newdata = data.frame(x1 = 0, x2 = 1)
  )))
  labs <- vapply(seq_len(nrow(cond)), function(i) {
    .estimand_label(as.data.frame(cond)[i, , drop = FALSE])
  }, "")
  clean(labs, "conditional effects")
})

test_that("survival labels name the time of a hazard ratio", {
  local_mocked_bindings(.mlumr_fit_backend = .rc_backend(), .package = "mlumr")
  surv <- suppressMessages(suppressWarnings(mlumr(
    sim_survival_data(n_ipd = 60, n_agd = 60, n_int = 16),
    distribution = "weibull", chains = 2, iter = 51, warmup = 1,
    seed = 2026, refresh = 0, verbose = FALSE
  )))
  read <- function(...) {
    d <- suppressMessages(suppressWarnings(marginal_effects(
      surv, ..., summary = FALSE
    )))
    s <- suppressMessages(suppressWarnings(marginal_effects(
      surv, ..., summary = TRUE
    )))
    .resolution_read_draws(d, s)$labels
  }
  t2 <- surv$pred_times[[2L]]
  lab <- read(effect = "hr", at_time = t2)
  expect_true(all(grepl(sprintf("at t = %s", format(t2)), lab, fixed = TRUE)))
  expect_false(any(grepl("NA", lab)))
})

test_that("a table's labels keep the contrast parts that tell rows apart", {
  # The same two treatments contrasted in two studies and the same target:
  # the contrast text alone would repeat, so the studies are kept.
  tab <- data.frame(
    variable = c("lor[1]", "lor[2]", "lor[3]"), effect = "LOR",
    treatment_a = c("A", "A", "A"), study_a = c("S1", "S2", "S1"),
    treatment_b = "B", study_b = c("S3", "S4", "S3"),
    contrast = "A vs B", population = c("S1", "S1", "S2"),
    stringsAsFactors = FALSE
  )
  lab <- .estimand_labels(tab)
  expect_false(anyDuplicated(lab) > 0L)
  # The first part that tells them apart is enough.
  expect_identical(lab, c("LOR, S1, A vs B, S1", "LOR, S2, A vs B, S1",
                          "LOR, S1, A vs B, S2"))
  # Where the contrast names its rows, its parts stay out.
  tab$contrast <- c("S1 (A) vs S3 (B)", "S2 (A) vs S4 (B)", "S1 (A) vs S3 (B)")
  expect_identical(.estimand_labels(tab),
                   c("LOR, S1 (A) vs S3 (B), S1", "LOR, S2 (A) vs S4 (B), S1",
                     "LOR, S1 (A) vs S3 (B), S2"))
  # Rows a label cannot tell apart keep the program's name.
  same <- data.frame(variable = c("a", "b"), effect = "LOR", mean = 1:2)
  expect_identical(.estimand_labels(same), c("LOR, a", "LOR, b"))
})

test_that("the labels of one check are unique for every shape of data", {
  local_mocked_bindings(.resolution_stan_engine = .rc_engine(),
                        .package = "mlumr")
  unique_labels <- function(res, label) {
    key <- paste(res$estimands$source, res$estimands$estimand)
    expect_false(anyDuplicated(key) > 0L, label = label)
    expect_false(any(grepl("(^|, )NA(,|$)", res$estimands$estimand)),
                 label = label)
  }
  target <- data.frame(x1 = c(0, 1), x2 = c(0, 1))
  two <- .rc_mock_fit(.rc_binary(16L))
  unique_labels(check_resolution(two, min_ess = 0), "two treatments")
  unique_labels(check_resolution(two, effects = list(newdata = target),
                                 predictions = list(newdata = target),
                                 min_ess = 0), "two treatments, target")
  for (ic in c("study", "treatment", "hierarchical")) {
    fit <- .rc_mock_fit(.sim_several("binomial", ic, n_int = 16L)$data,
                        model = "spfa", intercepts = ic, center = FALSE,
                        prior_het = if (ic == "hierarchical") {
                          prior_normal(0, 0.5)
                        })
    unique_labels(check_resolution(fit, min_ess = 0), ic)
    unique_labels(check_resolution(fit, effects = list(newdata = target),
                                   predictions = list(newdata = target),
                                   min_ess = 0), paste(ic, "target"))
  }
  cond <- as.data.frame(suppressMessages(suppressWarnings(conditional_effects(
    two, newdata = data.frame(x1 = c(0, 1), x2 = c(1, 0))
  ))))
  # Covariate profiles differ in a number the label shows only when needed.
  cl <- .estimand_labels(cond)
  expect_false(anyDuplicated(cl) > 0L)
  expect_true(all(grepl("^profile [12], ", cl)))
  local_mocked_bindings(.mlumr_fit_backend = .rc_backend(), .package = "mlumr")
  surv <- suppressMessages(suppressWarnings(mlumr(
    sim_survival_data(n_ipd = 60, n_agd = 60, n_int = 16),
    distribution = "weibull", chains = 2, iter = 51, warmup = 1,
    seed = 2026, refresh = 0, verbose = FALSE
  )))
  times <- surv$pred_times[2:3]
  res <- suppressWarnings(check_resolution(
    surv, effects = list(effect = "hr", at_time = times), min_ess = 0
  ))
  unique_labels(res, "survival at several times")
  for (t in times) {
    expect_true(any(grepl(sprintf("at t = %s", format(t)),
                          res$estimands$estimand, fixed = TRUE)))
  }
})

test_that("no verdict is given where the finer support can be larger", {
  skip_if_not_installed("loo")
  local_mocked_bindings(.resolution_stan_engine = .rc_engine(),
                        .package = "mlumr")
  # Event risk plogis(mu) without x2 and plogis(mu + b) with it, x2 of one
  # patient in four at 8 points and of five in sixteen at 16 points. The
  # aggregate row has 114 events of 300.
  base <- .rc_mock_fit(.rc_coarse(8L), model = "spfa", center = FALSE,
                       qr = FALSE, agd_likelihood = "binomial2")
  size <- function(mu, b, share) {
    p <- stats::plogis(cbind(mu, mu + b))
    300 * ((1 - share) * p[, 1] + share * p[, 2])^2 /
      ((1 - share) * p[, 1]^2 + share * p[, 2]^2)
  }
  with_slope <- function(b) {
    fit <- base
    fit$draws$mu_comparator <- rep(-3, length(b))
    fit$draws[["beta[1]"]] <- 0
    fit$draws[["beta[2]"]] <- b
    fit
  }
  S <- nrow(base$draws)
  # Every draw is possible at 8 points; the effective number of patients of
  # the last ones is just above the events, and larger at 16 points.
  end <- stats::uniroot(function(b) size(-3, b, 0.25) - 114, c(1, 6))$root
  at_end <- with_slope(seq(end - 1, end - 0.01, length.out = S))
  slack <- .row_support_slack(at_end)
  expect_equal(slack[, 1L], log(size(-3, at_end$draws[["beta[2]"]], 0.25) /
                                  114), tolerance = 1e-10)
  expect_true(all(slack > 0))
  expect_true(all(size(-3, at_end$draws[["beta[2]"]], 0.3125) > 114))
  res <- check_resolution(at_end, min_ess = 0)
  expect_identical(unique(res$estimands$reason), "support may be larger")
  expect_identical(res$verdict, "not assessed")
  expect_true(res$components$support_grows)
  expect_match(res$advice, "no draws there for the check to reweight")
  # Draws clearly inside the support are judged.
  inside <- with_slope(seq(0.4, 0.6, length.out = S))
  res <- check_resolution(inside, min_ess = 0)
  expect_false(res$components$support_grows)
  expect_false(any(res$estimands$reason == "support may be larger"))
  # Another likelihood is positive everywhere.
  plain <- .rc_mock_fit(.rc_coarse(8L), model = "spfa")
  expect_null(.row_support_slack(plain))
})
