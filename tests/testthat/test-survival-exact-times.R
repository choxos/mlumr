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
  # Under proportional hazards a normal prior of the linear predictor holds
  # the shape unless every time is 1.
  expect_error(fit("weibull", prior_cauchy(0, 1)), "engine reached")
  expect_error(fit("weibull", prior_cauchy(0, 1), transform(a, time = 1)),
               "improper as the shape grows")
})

test_that("a linear predictor with a power tail moves with the shape", {
  # The density of the shape behaves as a^-1 or more from `n` tied events on.
  run <- function(dist, n, df, intercept = prior_student_t(df, 0, 1),
                  later = NULL) {
    a <- .exact_arm(c(rep(2, n), later), "A", "S1",
                    status = rep(1:0, c(n, length(later))))
    .exact_fit_run(a, .exact_arm(c(1, 2, 3, 5), "B", "S2"),
                   distribution = dist, prior_intercept = intercept,
                   prior_aux = prior_student_t(df, 0, 1))
  }
  first <- list(weibull = c(3, 5), gompertz = c(3, 5), gamma = c(4, 6))
  for (dist in names(first)) for (df in 1:2) {
    n <- first[[dist]][df]
    expect_error(run(dist, n, df), "improper as the shape grows")
    expect_error(run(dist, n - 1, df), "engine reached")
    expect_error(run(dist, n, df, intercept = prior_normal(0, 10)),
                 "engine reached")
    # A patient still at risk later contradicts the location of the events.
    expect_error(run(dist, n, df, later = 3), "engine reached")
  }
})

test_that("a move counts the coefficients and shape groups it holds", {
  move <- function(x, df) {
    list(map = matrix(as.numeric(seq_len(3) %in% x), 3L), df = df)
  }
  arm <- function(x, time) {
    list(group = 1, status = rep(1, length(time)), X = x, points = FALSE,
         count = rep(1, length(time)), time = time, lower = time, upper = time)
  }
  # Two studies' intercepts and a slope; study 1 has four tied events at x = 1.
  tied <- list(arm(cbind(1, 0, rep(1, 4)), rep(log(2), 4)))
  fits <- function(moves, held = matrix(0, 0, 3), df = 1) {
    mlumr:::.unbounded_moving_times(tied, 2L, df, moves, held)
  }
  expect_true(fits(list(move(1, 2))))
  expect_false(fits(list(move(1, 3))))
  # The cheaper of two ways counts, and one prior for both intercepts holds
  # the other study at the cost of a rank.
  expect_true(fits(list(move(1, 3), move(3, 2))))
  other <- cbind(0, 1, c(0, 1))
  expect_false(fits(list(move(3, 2)), other))
  expect_true(fits(list(list(map = diag(3)[, 1:2], df = 1)), other))
  expect_false(fits(list(list(map = diag(3)[, 1:2], df = 2)), other))
  expect_true(fits(list(list(map = diag(3)[, 1:2], df = 2)),
                   matrix(0, 0, 3)))
  # Nothing heavy-tailed, and nothing to move.
  expect_false(fits(list()))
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

test_that("times that follow an arm's integration points are fitted", {
  found <- function(X, time, excess = 1, discrete = FALSE) {
    arm <- list(group = 1, status = rep(1, length(time)),
                count = rep(1, length(time)), X = X, points = TRUE,
                discrete = discrete, time = time, lower = time, upper = time)
    mlumr:::.unbounded_exact_times(list(arm), diag(ncol(X)), excess)
  }
  line <- cbind(1, 0:3)
  # Three distinct times on a line of the points, at rank two; the order of
  # the times and of the points does not matter, nor do the units.
  expect_true(found(line, c(0, 1, 2)))
  expect_true(found(line[c(3, 1, 4, 2), ], log(c(8, 2, 4))))
  expect_true(found(cbind(1, 1000 * (0:3) + 7), c(0, 1, 2)))
  expect_false(found(line, c(0, 1, 2.1)))
  expect_false(found(line, c(0, 1, 2), excess = 2))
  # Two binary covariates: the times 1, 2, 3 and 6 are additive on the log
  # scale, and 1, 2, 3 and 5 are not.
  cells <- cbind(1, c(0, 1, 0, 1), c(0, 0, 1, 1))
  expect_true(found(cells, log(c(1, 6, 3, 2))))
  expect_false(found(cells, log(c(1, 2, 3, 5))))
  # Three times at points on a line leave the third dimension open, where
  # independent points would use it.
  expect_true(found(rbind(cbind(line, 0), c(1, 0, 1)), c(0, 1, 2)))
  # A search that ends early settles nothing for discrete covariates. Points
  # of continuous ones fit more times than the rank only by a coincidence.
  set.seed(2026)
  expect_false(found(cbind(1, matrix(stats::rnorm(256), 64)),
                     log(stats::rexp(30))))
  cells <- cbind(1, as.matrix(expand.grid(rep(list(0:1), 4))))
  expect_identical(found(cells, log(2:9), discrete = TRUE), NA)
})

test_that("censored patients that meet at one time pin a location", {
  found <- function(time, status, x = c(0, 0, 0, 1, 1), excess = 1) {
    time <- log(time)
    mlumr:::.unbounded_exact_times(list(list(
      group = 1, status = status, count = rep(1, length(time)),
      X = cbind(1, x), points = FALSE, time = time,
      lower = ifelse(status == 2, -Inf, time),
      upper = ifelse(status == 0, Inf, time)
    )), diag(2), excess)
  }
  # Censored on the right and on the left at one time, two patients leave one
  # slope: three events at x = 0 are one more than the rank.
  expect_true(found(rep(1, 5), c(1, 1, 1, 0, 2)))
  expect_false(found(rep(1, 4), c(1, 1, 0, 2), x = c(0, 0, 1, 1)))
  # With room between them they cost no rank, and crossed they fit nothing.
  expect_true(found(c(1, 1, 1, 2), c(1, 1, 0, 2), x = c(0, 0, 1, 1)))
  expect_false(found(c(1, 1, 1, 2, 1), c(1, 1, 1, 0, 2)))
  # Two pairs that pin the slope at different values.
  expect_false(found(c(1, 1, 1, 2, 2, 8, 8), c(1, 1, 1, 0, 2, 0, 2),
                     x = c(0, 0, 0, 1, 1, 2, 2)))
  expect_true(found(c(1, 1, 1, 2, 2, 4, 4), c(1, 1, 1, 0, 2, 0, 2),
                    x = c(0, 0, 0, 1, 1, 2, 2)))
})
