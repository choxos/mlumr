# naive() and stc() on every survival model and data shape mlumr() takes: the
# likelihood behind them, against flexsurv where flexsurv can fit the data
# and against the truth where it cannot.

# Weibull times with a covariate, seen through delayed entry and visits every
# `gap` after entry. An event is exact, or known only to lie between two
# visits; before the first visit that is left censoring. Follow-up ends at a
# visit, so an interval never reaches past it.
sim_coarsened <- function(n, shape = 1.3, slope = 0.3, gap = 0.25,
                          entry = TRUE, exact = 0.4) {
  x <- stats::rnorm(n)
  t0 <- stats::rweibull(n, shape, exp(slope * x))
  delay <- if (entry) stats::runif(n, 0, 0.6) else numeric(n)
  end <- delay + gap * sample(2:10, n, replace = TRUE)
  keep <- t0 > delay
  x <- x[keep]
  t0 <- t0[keep]
  delay <- delay[keep]
  end <- end[keep]
  event <- t0 <= end
  visit_before <- delay + floor((t0 - delay) / gap) * gap
  seen_exactly <- stats::runif(length(x)) < exact
  status <- ifelse(!event, 0L,
                   ifelse(seen_exactly, 1L,
                          ifelse(visit_before == delay, 2L, 3L)))
  obs <- data.frame(
    .time = ifelse(status == 0L, end,
                   ifelse(status == 1L, t0, visit_before + gap)),
    .start_time = ifelse(status == 3L, visit_before, 0),
    .delay_time = delay,
    .status = status
  )
  list(obs = obs, x = x)
}
no_covariates <- function(n) matrix(numeric(0), nrow = n, ncol = 0L)

test_that("the likelihood is flexsurv's on the data flexsurv fits", {
  skip_if_not_installed("flexsurv")
  set.seed(2026)
  n <- 200L
  x <- stats::rnorm(n)
  t0 <- stats::rweibull(n, 1.3, exp(0.3 * x))
  cens <- stats::runif(n, 0.4, 3)
  event <- as.integer(t0 <= cens)
  time <- pmin(t0, cens)
  grid <- cbind(x = stats::rnorm(32, 0.2))
  agree <- function(obs, X, response, dist) {
    frame <- data.frame(x = if (ncol(X)) X[, 1] else numeric(nrow(obs)))
    form <- if (ncol(X)) response ~ x else response ~ 1
    reference <- flexsurv::flexsurvreg(form, data = frame, dist = dist)
    fit <- .surv_ml_fit(obs, X, .surv_model_parametric(dist))
    expect_identical(fit$convergence, 0L)
    expect_equal(fit$loglik, reference$loglik, tolerance = 1e-7)
    newdata <- if (ncol(X)) data.frame(x = grid[, 1]) else NULL
    rmst <- mean(summary(reference, newdata = newdata, type = "rmst", t = 2,
                         ci = FALSE, tidy = TRUE)$est)
    expect_equal(.surv_ml_standardize(fit, grid, 2)$rmst, rmst,
                 tolerance = 1e-4)
  }

  right <- data.frame(.time = time, .start_time = 0, .delay_time = 0,
                      .status = event)
  for (dist in c("exp", "weibull", "gompertz", "lnorm", "llogis", "gamma",
                 "gengamma")) {
    agree(right, cbind(x = x), survival::Surv(time, event), dist)
  }
  # The comparator arm has no covariates.
  agree(right, no_covariates(n), survival::Surv(time, event), "weibull")

  delay <- pmin(stats::runif(n, 0, 0.3), time / 2)
  delayed <- transform(right, .delay_time = delay)
  agree(delayed, cbind(x = x), survival::Surv(delay, time, event), "weibull")
  agree(delayed, cbind(x = x), survival::Surv(delay, time, event), "gengamma")

  # Events known to a quarter; those in the first quarter are left-censored.
  before <- floor(t0 * 4) / 4
  left <- event == 1L & before == 0
  coarse <- data.frame(
    .time = ifelse(event == 1L, before + 0.25, cens),
    .start_time = ifelse(event == 1L & !left, before, 0),
    .delay_time = 0,
    .status = ifelse(event == 0L, 0L, ifelse(left, 2L, 3L))
  )
  response <- survival::Surv(
    ifelse(event == 0L, cens, ifelse(left, NA_real_, before)),
    ifelse(event == 1L, before + 0.25, NA_real_),
    type = "interval2"
  )
  agree(coarse, cbind(x = x), response, "weibull")
  agree(coarse, cbind(x = x), response, "lnorm")
})

test_that("delayed entry with left and interval censoring recovers the truth", {
  skip_on_cran()
  skip_if_not_installed("flexsurv")
  set.seed(2026)
  sim <- sim_coarsened(8000L)
  expect_true(all(0:3 %in% sim$obs$.status))
  X <- cbind(x = sim$x)
  fit <- .surv_ml_fit(sim$obs, X, .surv_model_parametric("weibull"))
  expect_identical(fit$convergence, 0L)
  expect_equal(exp(fit$base), c(1.3, 1), tolerance = 0.05)
  expect_equal(unname(fit$beta), 0.3, tolerance = 0.1)

  # Dropping the entry times is another likelihood, and a wrong one.
  ignored <- .surv_ml_fit(transform(sim$obs, .delay_time = 0), X,
                          .surv_model_parametric("weibull"))
  expect_gt(exp(ignored$base[1]), 1.5)

  # The M-spline baseline reaches the same restricted mean survival.
  grid <- cbind(x = stats::rnorm(100))
  truth <- mean(vapply(grid[, 1], function(v) {
    stats::integrate(stats::pweibull, 0, 2, shape = 1.3, scale = exp(0.3 * v),
                     lower.tail = FALSE)$value
  }, numeric(1)))
  knots <- .knots_from_times(sim$obs$.time,
                             sim$obs$.time[sim$obs$.status == 1L], 7L)
  spline <- .surv_ml_fit(sim$obs, X,
                         .surv_model_spline(.build_mspline_basis(knots, 3L)))
  expect_identical(spline$convergence, 0L)
  expect_equal(.surv_ml_standardize(spline, grid, 2)$rmst, truth,
               tolerance = 0.03)
  # Proportional hazards: the Weibull slope times minus the shape.
  expect_equal(unname(spline$beta), -1.3 * 0.3, tolerance = 0.1)
})

test_that("the spline gradient is the derivative of its likelihood", {
  set.seed(2026)
  sim <- sim_coarsened(300L)
  X <- cbind(x = sim$x)
  for (degree in c(3L, 0L)) {
    knots <- .knots_from_times(sim$obs$.time,
                               sim$obs$.time[sim$obs$.status == 1L], 4L)
    fit <- .surv_ml_fit(sim$obs, X,
                        .surv_model_spline(.build_mspline_basis(knots, degree)))
    theta <- fit$par + stats::rnorm(length(fit$par), sd = 0.2)
    numeric_gradient <- vapply(seq_along(theta), function(j) {
      step <- replace(numeric(length(theta)), j, 1e-5)
      (fit$negloglik(theta + step) - fit$negloglik(theta - step)) / 2e-5
    }, numeric(1))
    expect_equal(fit$gradient(theta), numeric_gradient, tolerance = 1e-5)
  }
})

test_that("stc() fits the M-spline and piecewise-exponential baselines", {
  skip_on_cran()
  skip_if_not_installed("flexsurv")
  dat <- sim_survival_data(seed = 2026)
  followup <- min(max(dat$ipd$data$.time), max(dat$agd$pseudo_ipd$.time))
  weibull <- stc(dat, distribution = "weibull", n_boot = 0,
                 rmst_horizon = followup)
  for (distribution in c("mspline", "pexp")) {
    expect_no_warning(res <- stc(dat, distribution = distribution, n_boot = 0))
    expect_false(res$approximated)
    expect_identical(res$distribution_fit, distribution)
    # No extrapolation of the arm with the shorter follow-up by default.
    expect_equal(res$horizon, followup)
    # The data are Weibull, so the flexible fits land near the Weibull one.
    expect_equal(res$rmst_index, weibull$rmst_index, tolerance = 0.05)
    expect_equal(res$rmst_comparator, weibull$rmst_comparator,
                 tolerance = 0.05)
    expect_output(print(res), "flexible-baseline survival extension")
    expect_output(print(res), paste("Distribution:", distribution))
  }
  expect_warning(
    stc(dat, distribution = "mspline", n_boot = 0,
        rmst_horizon = 1.5 * followup),
    "extrapolated as constant"
  )
  # Fewer knots is another baseline.
  coarse <- stc(dat, distribution = "pexp", n_boot = 0, n_knots = 1L)
  fine <- stc(dat, distribution = "pexp", n_boot = 0)
  expect_false(isTRUE(all.equal(coarse$estimate, fine$estimate)))

  # Knots given by hand, as mlumr() takes them for study-specific baselines.
  own <- list(
    index = list(internal = c(1, 3), boundary = c(0, 60)),
    comparator = list(internal = c(2, 4), boundary = c(0, 60))
  )
  placed <- stc(dat, distribution = "pexp", n_boot = 0, knots = own)
  expect_true(is.finite(placed$estimate))
  expect_false(isTRUE(all.equal(placed$estimate, fine$estimate)))
  expect_error(stc(dat, distribution = "pexp", n_boot = 0,
                   knots = own["index"]),
               "`index` and `comparator`")
  expect_error(stc(dat, distribution = "weibull", n_boot = 0, knots = own),
               "applies only to")
  short <- own
  short$index$boundary <- c(0, 0.01)
  expect_error(stc(dat, distribution = "pexp", n_boot = 0, knots = short),
               "index knots")

  boot <- stc(dat, distribution = "pexp", n_boot = 20, seed = 2026)
  expect_identical(boot$n_boot_ok, 20L)
  expect_true(is.finite(boot$se) && boot$se > 0)
})

test_that("stc() takes delayed entry and left and interval censoring", {
  skip_on_cran()
  skip_if_not_installed("flexsurv")
  dat <- sim_survival_data(seed = 2026)
  plain <- stc(dat, distribution = "weibull", n_boot = 0)

  # Delayed entry in both arms: the estimate is the one flexsurv gives the
  # same counting-process data.
  delayed <- dat
  delayed$ipd$data$.delay_time <- pmin(0.05, delayed$ipd$data$.time / 2)
  delayed$agd$pseudo_ipd$.delay_time <-
    pmin(0.05, delayed$agd$pseudo_ipd$.time / 2)
  res <- stc(delayed, distribution = "weibull", n_boot = 0,
             rmst_horizon = plain$horizon)
  pseudo <- delayed$agd$pseudo_ipd
  reference <- flexsurv::flexsurvreg(
    survival::Surv(.delay_time, .time, .status) ~ 1, data = pseudo,
    dist = "weibull"
  )
  expect_equal(
    res$rmst_comparator,
    summary(reference, type = "rmst", t = plain$horizon, ci = FALSE,
            tidy = TRUE)$est[1],
    tolerance = 1e-4
  )
  expect_false(isTRUE(all.equal(res$rmst_comparator, plain$rmst_comparator)))

  # A third of the index events known only to an interval or as earlier than
  # the recorded time, alone and together with delayed entry.
  coarsen <- function(d) {
    rows <- which(d$ipd$data$.status == 1L)
    interval <- rows[seq(1, length(rows), by = 3)]
    left <- rows[seq(2, length(rows), by = 6)]
    d$ipd$data$.status[interval] <- 3L
    d$ipd$data$.start_time[interval] <- pmax(d$ipd$data$.time[interval] * 0.8,
                                             d$ipd$data$.delay_time[interval])
    d$ipd$data$.time[interval] <- d$ipd$data$.time[interval] * 1.2
    d$ipd$data$.status[left] <- 2L
    d
  }
  for (d in list(coarsen(dat), coarsen(delayed))) {
    for (distribution in c("weibull", "gengamma", "mspline", "pexp")) {
      res <- suppressWarnings(stc(d, distribution = distribution, n_boot = 0,
                                  rmst_horizon = 5))
      expect_true(is.finite(res$estimate))
      expect_gt(res$rmst_index, 0)
      # Widening a few intervals moves the estimate a little, not far.
      expect_equal(res$rmst_index, plain$rmst_index, tolerance = 0.5)
    }
  }
  boot <- suppressWarnings(stc(coarsen(delayed), distribution = "weibull",
                               n_boot = 10, seed = 2026, rmst_horizon = 5))
  expect_gte(boot$n_boot_ok, 8L)
  expect_true(is.finite(boot$se))

  # An arm whose events are all interval-censored still has events.
  all_interval <- dat
  events <- all_interval$agd$pseudo_ipd$.status == 1L
  all_interval$agd$pseudo_ipd$.status[events] <- 3L
  all_interval$agd$pseudo_ipd$.start_time[events] <-
    all_interval$agd$pseudo_ipd$.time[events] * 0.9
  for (distribution in c("weibull", "mspline", "pexp")) {
    res <- stc(all_interval, distribution = distribution, n_boot = 0)
    expect_true(is.finite(res$estimate))
    expect_equal(res$rmst_comparator, plain$rmst_comparator, tolerance = 0.2)
  }
})

test_that("naive() fits interval-censored data with a piecewise baseline", {
  skip_on_cran()
  dat <- sim_survival_data(seed = 2026)
  cox <- naive(dat)
  expect_identical(cox$method, "cox")
  expect_output(print(cox), "Log Hazard Ratio \\(Cox\\)")

  # On exact times the piecewise model approaches the Cox model as its
  # knots multiply.
  z <- stats::qnorm(0.975)
  dense <- .naive_survival_pexp(dat, 0.95, z, n_knots = 40L)
  expect_equal(dense$estimate, cox$estimate, tolerance = 0.02)
  expect_equal(dense$se, cox$se, tolerance = 0.03, ignore_attr = TRUE)
  default <- .naive_survival_pexp(dat, 0.95, z)
  expect_equal(default$estimate, cox$estimate, tolerance = 0.1)

  coarse <- dat
  rows <- which(coarse$ipd$data$.status == 1L)
  interval <- rows[seq(1, length(rows), by = 2)]
  coarse$ipd$data$.status[interval] <- 3L
  coarse$ipd$data$.start_time[interval] <- coarse$ipd$data$.time[interval] * 0.9
  coarse$ipd$data$.time[interval] <- coarse$ipd$data$.time[interval] * 1.1
  coarse$agd$pseudo_ipd$.status[which(coarse$agd$pseudo_ipd$.status == 1L)[1:5]] <- 2L
  res <- naive(coarse)
  expect_s3_class(res, "mlumr_naive")
  expect_identical(res$method, "pexp")
  expect_equal(res$estimate, cox$estimate, tolerance = 0.25)
  expect_equal(res$ci_upper - res$estimate, z * res$se)
  expect_identical(res$events_index, cox$events_index)
  expect_true(is.finite(res$median_index))
  expect_output(print(res), "piecewise-exponential baseline")

  # Delayed entry as well: the medians are not reported.
  delayed <- coarse
  delayed$ipd$data$.delay_time <- pmin(delayed$ipd$data$.time / 4,
                                       delayed$ipd$data$.start_time)
  res_delayed <- naive(delayed)
  expect_true(is.finite(res_delayed$estimate))
  expect_true(is.na(res_delayed$median_index))

  # An arm without an event has no treatment coefficient.
  empty <- coarse
  empty$agd$pseudo_ipd$.status[] <- 0L
  expect_error(naive(empty), "at least one event in each arm")
})
