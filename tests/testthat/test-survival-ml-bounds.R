# An unsmoothed spline baseline of the likelihood fits: a coefficient that is
# estimated as zero, and a baseline the censoring does not identify in every
# direction, beside a hazard ratio it does identify.

# Times seen only at visits every `gap`, as in a trial that assesses the
# event at scheduled visits; follow-up ends at a visit. A fraction `exact`
# of the events is seen at its time.
sim_visits <- function(n, gap, exact = 0) {
  t0 <- stats::rweibull(n, 1.3, 1)
  end <- gap * sample(2:10, n, replace = TRUE)
  event <- t0 <= end
  before <- floor(t0 / gap) * gap
  seen <- stats::runif(n) < exact
  status <- ifelse(!event, 0L, ifelse(seen, 1L, ifelse(before == 0, 2L, 3L)))
  data.frame(
    .time = ifelse(status == 0L, end, ifelse(status == 1L, t0, before + gap)),
    .start_time = ifelse(status == 3L, before, 0),
    .delay_time = 0, .status = status
  )
}

# Both arms through the exported constructors, with a covariate naive()
# does not use.
visits_data <- function(index, comparator) {
  surv <- function(d) {
    survival::Surv(
      ifelse(d$.status == 2L, NA_real_,
             ifelse(d$.status == 3L, d$.start_time, d$.time)),
      ifelse(d$.status == 0L, NA_real_, d$.time),
      type = "interval2"
    )
  }
  ipd <- data.frame(trt = "A", x = seq_len(nrow(index)) / nrow(index))
  agd <- data.frame(trt = "B", x_mean = 0.5, x_sd = 0.3)[
    rep(1L, nrow(comparator)),
  ]
  combine_data(
    set_ipd(ipd, "trt", covariates = "x", family = "survival",
            Surv = surv(index)),
    set_agd_surv(agd, "trt", Surv = surv(comparator), cov_means = "x_mean",
                 cov_sds = "x_sd", cov_types = "continuous")
  )
}

# The first 29 pairs of arms of 30 patients with visits every quarter. With
# the knots of naive() at quantiles of the interval midpoints, the third and
# the 29th have pieces of the baseline whose hazards the visits do not
# separate, and the fourth has a piece whose hazard is estimated as zero.
visit_pairs <- function() {
  set.seed(2026)
  lapply(1:29, function(r) {
    list(index = sim_visits(30L, 0.25), comparator = sim_visits(30L, 0.25))
  })
}

# The derivative of the log likelihood in the coefficient exp(base_j) at
# zero, the others at the fit, from the likelihood itself.
slope_at_zero <- function(fit, j) {
  at <- function(value) {
    theta <- fit$par
    theta[j] <- log(max(value, .Machine$double.xmin))
    -fit$negloglik(theta)
  }
  step <- 1e-7 * max(exp(fit$par[seq_along(fit$base)]))
  (at(step) - at(0)) / step
}

test_that("naive() fits interval-censored data whatever the visits identify", {
  pairs <- visit_pairs()
  for (r in c(3L, 4L, 29L)) {
    res <- naive(visits_data(pairs[[r]]$index, pairs[[r]]$comparator))
    expect_identical(res$method, "pexp")
    expect_true(is.finite(res$estimate))
    expect_gt(res$se, 0.2)
    expect_lt(res$se, 0.4)
  }

  # In the 29th, the pieces either side of the knots at 0.125 and 0.6875
  # take hazards the visits cannot tell apart: the likelihood is flat in two
  # directions of the baseline, and the hazard ratio does not move along
  # them. Without those two knots the model reaches the same maximum and
  # identifies every parameter, so its covariance is the check.
  pooled <- rbind(pairs[[29]]$index, pairs[[29]]$comparator)
  arm <- cbind(index = rep(c(1, 0), each = 30L))
  res <- naive(visits_data(pairs[[29]]$index, pairs[[29]]$comparator))
  fit_with <- function(internal) {
    knots <- list(internal = internal, boundary = res$knots$boundary)
    .surv_ml_fit(pooled, arm,
                 .surv_model_spline(.build_mspline_basis(knots, 0L)))
  }
  full <- fit_with(res$knots$internal)
  expect_identical(ncol(full$flat), 2L)
  expect_equal(unname(full$beta), res$estimate)
  # A caller that needs the whole matrix still has it refused, and so does
  # one that reports a coefficient of the first two pieces, which moves
  # along a flat direction.
  expect_error(.surv_ml_covariance(full, "pooled"), "not identified")
  expect_error(.surv_ml_covariance(full, "pooled", reported = 1L),
               "moves along a direction")
  fewer <- fit_with(setdiff(res$knots$internal, c(0.125, 0.6875)))
  expect_identical(ncol(fewer$flat), 0L)
  expect_equal(fewer$loglik, full$loglik, tolerance = 1e-9)
  last <- length(fewer$par)
  se <- sqrt(.surv_ml_covariance(fewer, "pooled")[last, last])
  expect_lt(abs(unname(fewer$beta) - res$estimate) / se, 1e-4)
  expect_equal(res$se, se, tolerance = 1e-4)
})

test_that("a coefficient is zero by its derivative at zero, not its size", {
  # Right-censored times over a cubic basis with three knots. The
  # quasi-Newton steps in the log coefficients leave the first coefficient
  # accounting for billionths of an event, yet the likelihood rises as it
  # leaves zero: at the maximum it accounts for most of an event. The last
  # coefficient is zero.
  set.seed(2026)
  n <- 200L
  x <- stats::rnorm(n)
  t0 <- stats::rweibull(n, 1.3, exp(0.3 * x))
  cens <- stats::runif(n, 0.4, 3)
  obs <- data.frame(.time = pmin(t0, cens), .start_time = 0, .delay_time = 0,
                    .status = as.integer(t0 <= cens))
  knots <- .knots_from_times(obs$.time, obs$.time[obs$.status == 1L], 3L)
  below <- .surv_ml_fit(obs, cbind(x = x),
                        .surv_model_spline(.build_mspline_basis(knots, 3L)))
  # Left, interval and exact times with delayed entry over seven knots. The
  # quasi-Newton steps leave the fourth, sixth, ninth and tenth coefficients
  # each accounting for under a millionth of an event. At the maximum the
  # ninth accounts for two events, and the others are zero, as is the first.
  set.seed(2026)
  sim <- sim_coarsened(100L)
  knots <- .knots_from_times(sim$obs$.time,
                             sim$obs$.time[sim$obs$.status == 1L], 7L)
  above <- .surv_ml_fit(sim$obs, cbind(x = sim$x),
                        .surv_model_spline(.build_mspline_basis(knots, 3L)))
  for (fit in list(below, above)) {
    expect_identical(fit$convergence, 0L)
    n_base <- length(fit$base)
    slopes <- vapply(seq_len(n_base), function(j) slope_at_zero(fit, j),
                     numeric(1))
    expect_identical(fit$at_bound[seq_len(n_base)], slopes < 0)
    # The curvature is taken where the free parameters are at their maximum:
    # the Newton decrement, the rise in the log likelihood a Newton step
    # promises, is below the optimizer's tolerance.
    free <- !fit$at_bound
    slope <- fit$gradient(fit$par)[free]
    expect_lt(sum(slope * solve(fit$hessian(fit$par)[free, free], slope)),
              1e-9)
    expect_true(all(is.finite(diag(.surv_ml_covariance(fit, "one"))[
      !fit$at_bound
    ])))
  }
  expect_identical(which(below$at_bound), 7L)
  expect_identical(which(above$at_bound), c(1L, 4L, 6L, 10L))
})

test_that("the zeros and the estimates do not depend on order or unit", {
  set.seed(2026)
  sim <- sim_coarsened(100L)
  order <- sample(nrow(sim$obs))
  rescaled <- function(obs, by) {
    times <- c(".time", ".start_time", ".delay_time")
    obs[times] <- obs[times] * by
    obs
  }
  fit_one <- function(obs, x) {
    knots <- .knots_from_times(obs$.time, obs$.time[obs$.status == 1L], 7L)
    fit <- .surv_ml_fit(obs, cbind(x = x),
                        .surv_model_spline(.build_mspline_basis(knots, 3L)))
    last <- length(fit$par)
    fit$se <- sqrt(.surv_ml_covariance(fit, "one")[last, last])
    fit
  }
  here <- fit_one(sim$obs, sim$x)
  for (there in list(fit_one(sim$obs[order, ], sim$x[order]),
                     fit_one(rescaled(sim$obs, 7.3), sim$x))) {
    expect_identical(there$at_bound, here$at_bound)
    expect_lt(abs(unname(there$beta - here$beta)) / here$se, 1e-4)
    expect_equal(there$se, here$se, tolerance = 1e-4)
    # The coefficients of an M-spline basis carry no unit of time.
    free <- !here$at_bound[seq_along(here$base)]
    expect_equal(there$base[free], here$base[free], tolerance = 1e-4)
  }

  # The same through naive(), for data whose baseline the visits leave flat
  # in two directions.
  pair <- visit_pairs()[[29]]
  res <- naive(visits_data(pair$index, pair$comparator))
  for (moved in list(
    visits_data(pair$index[order[order <= 30L], ],
                pair$comparator[rev(seq_len(30L)), ]),
    visits_data(rescaled(pair$index, 7.3), rescaled(pair$comparator, 7.3))
  )) {
    again <- naive(moved)
    expect_lt(abs(again$estimate - res$estimate) / res$se, 1e-4)
    expect_equal(again$se, res$se, tolerance = 1e-4)
  }
})
