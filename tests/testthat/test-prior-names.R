# Names in `prior_beta` and `prior_beta_comparator` identify covariates on
# every path that takes them: two-treatment fits, survival, data with more
# than two treatments, multiply imputed data and the sensitivity refits. The
# fits run against a replaced backend, so nothing is sampled.

.pn <- function(m, s) prior_normal(m, s)

# The value of `expr` and the messages of the warnings it raised.
.pn_run <- function(expr) {
  seen <- character()
  value <- withCallingHandlers(expr, warning = function(w) {
    seen <<- c(seen, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
  list(value = value, warnings = seen)
}

.pn_moved <- function(warnings) {
  grep("named in an order", warnings, fixed = TRUE, value = TRUE)
}

# Two-treatment data with covariates x1 and x2, in that model order.
.pn_classic <- function() {
  d <- .net_distr()
  .net_integrate(.net_classic(), x1 = d$x1, x2 = d$x2)
}

test_that("an unnamed list or a list named in model order is read quietly", {
  cov <- c("age", "sex")
  plain <- list(.pn(1, 2), .pn(3, 4))
  expect_no_warning(r <- .resolve_prior_names(plain, NULL, cov))
  expect_identical(r$prior_beta, plain)
  expect_null(r$prior_beta_comparator)
  ordered <- list(age = .pn(1, 2), sex = .pn(3, 4))
  expect_no_warning(r <- .resolve_prior_names(ordered, ordered, cov))
  expect_identical(r$prior_beta, ordered)
  expect_identical(r$prior_beta_comparator, ordered)
  one <- .pn(0, 1)
  expect_identical(.resolve_prior_names(one, NULL, cov)$prior_beta, one)
})

test_that("a permutation is honored with one warning showing the change", {
  cov <- c("age", "sex")
  rev <- list(sex = .pn(-0.4, 0.1), age = .pn(0.02, 0.005))
  r <- .pn_run(.resolve_prior_names(rev, rev, cov))
  expect_identical(r$value$prior_beta,
                   list(age = .pn(0.02, 0.005), sex = .pn(-0.4, 0.1)))
  expect_identical(r$value$prior_beta_comparator, r$value$prior_beta)
  # One warning names both arguments and both assignments.
  expect_length(r$warnings, 1L)
  w <- r$warnings
  expect_match(w, "`prior_beta` is named", fixed = TRUE)
  expect_match(w, "`prior_beta_comparator` is named", fixed = TRUE)
  expect_match(w, "This fit gives age normal(0.02, 0.005), sex normal(-0.4, 0.1)",
               fixed = TRUE)
  expect_match(w, "0.2.2 read the list by position and gave age normal(-0.4, 0.1), sex normal(0.02, 0.005)",
               fixed = TRUE)
  expect_match(w, "unname()", fixed = TRUE)
  # Every call that reorders a list warns.
  expect_warning(.resolve_prior_names(rev, NULL, cov), "named in an order",
                 fixed = TRUE)
  # unname() keeps the positional reading.
  expect_no_warning(r <- .resolve_prior_names(unname(rev), NULL, cov))
  expect_identical(r$prior_beta, unname(rev))
})

test_that("unknown, missing, duplicated and blank names are refused together", {
  cov <- c("age", "sex")
  expect_error(.resolve_prior_names(list(bmi = .pn(0, 1), weight = .pn(0, 1)),
                                    NULL, cov),
               "Unknown: bmi, weight. Missing: age, sex.", fixed = TRUE)
  expect_error(.resolve_prior_names(list(sex = .pn(0, 1), sex = .pn(0, 2)),
                                    NULL, cov),
               "Missing: age. Duplicated: sex.", fixed = TRUE)
  expect_error(.resolve_prior_names(list(sex = .pn(0, 1), .pn(0, 2)),
                                    NULL, cov),
               "Unnamed element(s): 2. Missing: age.", fixed = TRUE)
  expect_error(.resolve_prior_names(.pn(0, 1), list(age = .pn(0, 1)), cov),
               "Names in `prior_beta_comparator` identify covariates",
               fixed = TRUE)
  # An element that is not a prior is refused by name, before any reordering.
  expect_error(.resolve_prior_names(list(sex = 0.1, age = .pn(0, 1)), NULL,
                                    cov),
               "Prior for prior_beta[sex] must be a list", fixed = TRUE)
  # A covariate whose name starts with "distribution" is a name, not a prior.
  named <- list(distribution_x = .pn(0, 1), sex = .pn(0, 2))
  expect_identical(
    .resolve_prior_names(named, NULL, c("distribution_x", "sex"))$prior_beta,
    named
  )
})

test_that("a two-treatment fit applies named priors to their covariates", {
  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  dat <- .pn_classic()
  rev <- list(x2 = .pn(-0.4, 0.1), x1 = .pn(0.02, 0.005))
  r <- .pn_run(.several_fit(dat, model = "relaxed", prior_beta = rev,
                            prior_beta_comparator = rev))
  expect_length(.pn_moved(r$warnings), 1L)
  sent <- env$stan_data
  expect_equal(unname(sent$prior_slope_mean[1, ]), c(0.02, -0.4))
  expect_equal(unname(sent$prior_slope_sd[2, ]), c(0.005, 0.1))
  # The fit stores, and prior_summary() returns, the lists in model order.
  fit <- r$value
  expect_identical(names(fit$priors$beta), c("x1", "x2"))
  expect_identical(names(fit$priors$beta_comparator), c("x1", "x2"))
  out <- NULL
  utils::capture.output(out <- prior_summary(fit))
  expect_identical(out$beta_resolved$mean, c(x1 = 0.02, x2 = -0.4))
  expect_identical(out$beta_comparator_resolved$sd, c(x1 = 0.005, x2 = 0.1))
  expect_identical(names(out$beta_resolved$sd_x), c("x1", "x2"))
  # Every fit with a reordered list warns.
  r <- .pn_run(.several_fit(dat, model = "spfa", prior_beta = rev))
  expect_length(.pn_moved(r$warnings), 1L)
  # unname() is read by position, as 0.2.2 did.
  r <- .pn_run(.several_fit(dat, model = "spfa", prior_beta = unname(rev)))
  expect_length(.pn_moved(r$warnings), 0L)
  expect_equal(unname(env$stan_data$prior_slope_mean[1, ]), c(-0.4, 0.02))
  expect_error(.several_fit(dat, prior_beta = list(x2 = .pn(0, 1),
                                                   x3 = .pn(0, 1))),
               "Unknown: x3. Missing: x1.", fixed = TRUE)
})

test_that("a survival fit applies named priors to their covariates", {
  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  dat <- sim_survival_data(n_ipd = 40, n_agd = 40, n_int = 16)
  rev <- list(male = .pn(-0.4, 0.1), age = .pn(0.02, 0.005))
  r <- .pn_run(.several_fit(dat, distribution = "weibull", model = "relaxed",
                            prior_beta = rev, prior_beta_comparator = rev))
  expect_length(.pn_moved(r$warnings), 1L)
  expect_equal(as.numeric(env$stan_data$prior_beta_mean), c(0.02, -0.4))
  expect_equal(as.numeric(env$stan_data$prior_beta_comparator_sd),
               c(0.005, 0.1))
})

test_that("with more than two treatments every slope group takes the named prior", {
  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  d <- .net_distr()
  dat <- .net_integrate(.net_data(), x1 = d$x1, x2 = d$x2)
  rev <- list(x2 = .pn(-0.4, 0.1), x1 = .pn(0.02, 0.005))
  r <- .pn_run(.several_fit(dat, model = "relaxed", relax = "x1",
                            prior_beta = rev))
  expect_length(.pn_moved(r$warnings), 1L)
  means <- env$stan_data$prior_slope_mean
  expect_gt(nrow(means), 1L)
  for (g in seq_len(nrow(means))) {
    expect_equal(unname(means[g, ]), c(0.02, -0.4))
  }
  expect_identical(names(r$value$priors$beta), c("x1", "x2"))
})

test_that("multiply imputed data resolve the names once, for the call", {
  frame <- function(k) {
    i <- seq_len(40)
    data.frame(trt = "A", y = rep(c(0, 1, 1, 0, 1), length.out = 40),
               x1 = round(sin(1.3 * i) + 0.1 * k, 3),
               x2 = as.numeric(sin(1.3 * i + k) > 0))
  }
  agd <- set_agd(data.frame(trt = "B", n = 80, r = 30, x1_mean = 0.1,
                            x1_sd = 1, x2_mean = 0.5),
                 "trt", outcome_n = "n", outcome_r = "r",
                 cov_means = c("x1_mean", "x2_mean"), cov_sds = c("x1_sd", NA))
  ipd <- set_ipd(imputations(frame(1), frame(2)), "trt", "y", c("x1", "x2"))
  dat <- add_integration(combine_data(ipd, agd), n_int = 64, verbose = FALSE,
                         x1 = distr(qnorm, mean = x1_mean, sd = x1_sd),
                         x2 = distr(qbern, prob = x2_mean))
  sent <- list()
  local_mocked_bindings(
    .mlumr_fit_backend = function(engine, model_name, stan_data, ...) {
      sent[[length(sent) + 1L]] <<- stan_data
      .capture_backend_result(.program_variable_names(model_name, stan_data))
    },
    .package = "mlumr"
  )
  rev <- list(x2 = .pn(-0.4, 0.1), x1 = .pn(0.02, 0.005))
  r <- .pn_run(.several_fit(dat, model = "relaxed", prior_beta = rev,
                            prior_beta_comparator = rev))
  moved <- .pn_moved(r$warnings)
  expect_length(moved, 1L)
  expect_false(grepl("Imputation", moved, fixed = TRUE))
  expect_length(sent, 2L)
  for (s in sent) {
    expect_equal(unname(s$prior_slope_mean[1, ]), c(0.02, -0.4))
    expect_equal(unname(s$prior_slope_mean[2, ]), c(0.02, -0.4))
  }
})

test_that("refits replay the resolved priors in model order, quietly", {
  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  dat <- .pn_classic()
  rev <- list(x2 = .pn(-0.4, 0.1), x1 = .pn(0.02, 0.005))
  fit <- suppressWarnings(.several_fit(dat, model = "relaxed",
                                       prior_beta = rev,
                                       prior_beta_comparator = rev))
  sent <- env$stan_data
  args <- .refit_args(fit, verbose = FALSE)
  expect_identical(names(args$prior_beta), c("x1", "x2"))
  expect_identical(names(args$prior_beta_comparator), c("x1", "x2"))
  r <- .pn_run(.refit(args, list()))
  expect_length(.pn_moved(r$warnings), 0L)
  expect_identical(env$stan_data, sent)
  # A prior-sensitivity refit rescales the lists in model order.
  args <- .prior_sensitivity_args(
    fit, .rescale_prior_beta(fit$priors$beta, 0.5), verbose = FALSE,
    .rescale_prior_beta(fit$priors$beta_comparator, 0.5)
  )
  r <- .pn_run(.refit(args, list()))
  expect_length(.pn_moved(r$warnings), 0L)
  expect_equal(unname(env$stan_data$prior_slope_mean[1, ]), c(0.02, -0.4))
  # The same fit with more than two treatments replays its one prior_beta.
  d <- .net_distr()
  net <- .net_integrate(.net_data(), x1 = d$x1, x2 = d$x2)
  fit <- suppressWarnings(.several_fit(net, model = "spfa", prior_beta = rev))
  sent <- env$stan_data
  r <- .pn_run(.refit(.refit_args(fit, verbose = FALSE), list()))
  expect_length(.pn_moved(r$warnings), 0L)
  expect_identical(env$stan_data, sent)
})

test_that("a fit saved before names were resolved replays its lists by position", {
  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  dat <- .pn_classic()
  rev <- list(x2 = .pn(-0.4, 0.1), x1 = .pn(0.02, 0.005))
  # What such a fit sent to Stan, and the list as it stored it.
  fit <- suppressWarnings(.several_fit(dat, model = "relaxed",
                                       prior_beta = unname(rev),
                                       prior_beta_comparator = unname(rev)))
  sent <- env$stan_data
  fit$priors$beta <- fit$priors$beta_comparator <- rev
  fit$priors$beta_order <- NULL
  args <- .refit_args(fit, verbose = FALSE)
  expect_null(names(args$prior_beta))
  expect_null(names(args$prior_beta_comparator))
  r <- .pn_run(.refit(args, list()))
  expect_length(.pn_moved(r$warnings), 0L)
  expect_identical(env$stan_data, sent)
  # A single prior keeps its fields.
  fit$priors$beta <- .pn(0, 1)
  expect_identical(.refit_args(fit, verbose = FALSE)$prior_beta, .pn(0, 1))
  # A fit made now is replayed as stored.
  marked <- suppressWarnings(.several_fit(dat, model = "relaxed",
                                          prior_beta = rev))
  expect_identical(marked$priors$beta_order, "model")
  expect_identical(.refit_args(marked, verbose = FALSE)$prior_beta,
                   marked$priors$beta)
})

test_that("replaying an older fit with an autoscaled nonzero mean warns once", {
  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  dat <- .pn_classic()
  auto <- list(.pn(0, 1), prior_normal(0.5, 1, autoscale = TRUE))
  fit <- .several_fit(dat, model = "spfa", prior_beta = auto)
  sweep <- function(f) {
    .pn_run(prior_sensitivity(f, prior_beta_scales = c(0.5, 1, 2),
                              verbose = FALSE))$warnings
  }
  location <- function(w) {
    grep("rescales only the width", w, fixed = TRUE, value = TRUE)
  }
  expect_length(location(sweep(fit)), 0L)
  old <- fit
  old$priors$beta_order <- NULL
  expect_length(location(sweep(old)), 1L)
  # A zero mean has nothing to move.
  old$priors$beta <- list(.pn(0, 1), prior_normal(0, 1, autoscale = TRUE))
  expect_length(location(sweep(old)), 0L)
})
