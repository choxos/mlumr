# Exact event times that the locations fit exactly: the likelihood grows
# without bound as a scale goes to zero or a shape grows.

.exact_arm <- function(time, trt, study, status = 1L, ...) {
  data.frame(trt = trt, study = study, time = time, status = status, ...)
}

.exact_fit_run <- function(ipd, agd, ..., x = FALSE) {
  i <- set_ipd(ipd, "trt", covariates = if (x) "x", family = "survival",
               time = "time", status = "status", study = "study")
  a <- set_agd_surv(agd, "trt", time = "time", status = "status",
                    study = "study", cov_means = if (x) "x_mean",
                    cov_sds = if (x) "x_sd")
  points <- if (x) {
    list(n_int = 8L, x = distr(qnorm, mean = x_mean, sd = x_sd))
  }
  dat <- do.call(add_integration, c(
    list(suppressMessages(combine_data(i, a)), verbose = FALSE), points
  ))
  local_mocked_bindings(
    .mlumr_fit_backend = function(...) stop("engine reached"),
    .package = "mlumr"
  )
  suppressMessages(mlumr(dat, ..., verbose = FALSE))
}

test_that("tied event times with a scale at zero are refused", {
  a <- .exact_arm(c(1, 1), "A", "S1")
  b <- .exact_arm(c(1, 2), "B", "S2")
  for (dist in c("lognormal", "gengamma")) {
    expect_error(.exact_fit_run(a, b, distribution = dist),
                 "improper as the scale goes to zero")
  }
  # Two arms with ties of their own and one shape.
  shared <- .exact_arm(c(1, 2, 2, 2), "A", "S1", status = c(0, 1, 1, 1))
  other <- .exact_arm(c(1, 3, 3, 3), "B", "S2", status = c(0, 1, 1, 1))
  expect_error(
    .exact_fit_run(shared, other, distribution = "lognormal", aux_by = "none",
                   prior_aux = prior_exponential(1),
                   prior_intercept = prior_flat()),
    "all 6 exact event times"
  )
  # A log-normal scale prior has every negative moment.
  expect_warning(
    expect_error(.exact_fit_run(a, b, distribution = "lognormal",
                                prior_aux = prior_lognormal(0, 1)),
                 "engine reached"),
    "alone sets the scale"
  )
})

test_that("a contradicting censored patient or a spread of times is enough", {
  b <- .exact_arm(c(1, 2), "B", "S2")
  runs <- function(a) {
    expect_error(.exact_fit_run(a, b, distribution = "lognormal"),
                 "engine reached")
  }
  runs(.exact_arm(c(1, 1, 2), "A", "S1", status = c(1, 1, 0)))
  runs(.exact_arm(c(1, 2, 3), "A", "S1"))
  # Censored before the events, the third patient contradicts nothing.
  expect_error(
    .exact_fit_run(.exact_arm(c(1, 1, 0.5), "A", "S1", status = c(1, 1, 0)), b,
                   distribution = "lognormal"), "improper"
  )
})

test_that("reconstructed patients are fitted by any integration point", {
  a <- .exact_arm(c(0.5, 1, 2, 4), "A", "S1", x = c(0, 1, 1, 0))
  fit <- function(time, status = 1L, ipd = a) {
    .exact_fit_run(ipd, .exact_arm(time, "B", "S2", status, x_mean = 0,
                                   x_sd = 1), distribution = "lognormal",
                   x = TRUE)
  }
  # An intercept and a slope fit two distinct times, not three.
  expect_error(fit(c(1, 1, 2)), "improper")
  expect_error(fit(c(1, 1, 2, 3)), "engine reached")
  # The slope is free to reach a time censored later at another point.
  expect_error(fit(c(1, 1, 9), c(1, 1, 0)), "improper")
})

test_that("a growing shape needs moments of its prior", {
  a <- .exact_arm(rep(2, 4), "A", "S1")
  b <- .exact_arm(c(1, 2, 3), "B", "S2")
  fit <- function(dist, prior, ipd = a) {
    .exact_fit_run(ipd, b, distribution = dist, prior_aux = prior)
  }
  for (dist in c("weibull-aft", "loglogistic")) {
    expect_error(fit(dist, prior_cauchy(0, 1)), "improper as the shape grows")
    expect_error(fit(dist, prior_student_t(4, 0, 1)), "engine reached")
    expect_error(fit(dist, prior_normal(0, 1)), "engine reached")
  }
  # Under proportional hazards the linear predictor holds the shape unless
  # every time is 1.
  expect_error(fit("weibull", prior_cauchy(0, 1)), "engine reached")
  expect_error(fit("weibull", prior_cauchy(0, 1), transform(a, time = 1)),
               "improper as the shape grows")
})

test_that("an arm whose fit depends on the points chosen is warned about", {
  rows <- function(points, X, time, status) {
    list(group = 1, status = status, count = rep(1, length(time)), X = X,
         points = points, time = log(time),
         lower = log(time), upper = ifelse(status == 0, Inf, log(time)))
  }
  patients <- rows(FALSE, cbind(1, 0, c(0, 1, 1)), exp(c(0, 1, 1)), rep(1, 3))
  arm <- function(late) {
    rows(TRUE, cbind(0, 1, c(3, 0, 1)), exp(c(0, 0, late)), c(1, 1, 0))
  }
  found <- function(late) {
    mlumr:::.unbounded_exact_times(list(patients, arm(late)), diag(3), 1)
  }
  # The first point is the farthest from the origin and fits the events, which
  # leaves the others below them; events at x = 0 would allow the late time.
  expect_true(found(-1))
  expect_identical(found(2), NA)
})
