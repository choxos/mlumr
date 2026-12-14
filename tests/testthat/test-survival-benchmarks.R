# naive() and stc() on every survival model and data shape mlumr() takes: the
# likelihood behind them, against flexsurv where flexsurv can fit the data
# and against the truth where it cannot.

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

test_that("the smoothing of a spline runs from a constant hazard to none", {
  skip_if_not_installed("flexsurv")
  set.seed(2026)
  n <- 300L
  x <- stats::rnorm(n)
  t0 <- stats::rweibull(n, 1.6, exp(0.3 * x))
  cens <- stats::runif(n, 0.4, 3)
  obs <- data.frame(.time = pmin(t0, cens), .start_time = 0, .delay_time = 0,
                    .status = as.integer(t0 <= cens))
  X <- cbind(x = x)
  constant <- flexsurv::flexsurvreg(
    survival::Surv(.time, .status) ~ x, data = cbind(obs, x = x), dist = "exp"
  )$loglik
  for (degree in c(3L, 0L)) {
    spec <- .build_mspline_basis(
      .knots_from_times(obs$.time, obs$.time[obs$.status == 1L], 7L), degree
    )
    at <- function(sd) .surv_ml_fit(obs, X, .surv_model_spline(spec, sd))
    free <- .surv_ml_fit(obs, X, .surv_model_spline(spec))
    expect_equal(at(0.01)$loglik, constant, tolerance = 1e-3)
    expect_equal(at(1000)$loglik, free$loglik, tolerance = 1e-5)
    # However much or little the smoothing, the optimizer stops at the fit.
    for (sd in c(1e-4, 0.01, 1, 100)) {
      expect_identical(as.integer(at(sd)$convergence), 0L)
    }
    expect_equal(at(1e-4)$loglik, constant, tolerance = 1e-6)
    # Less smoothing fits no worse, and the penalty is what was paid.
    logliks <- vapply(c(0.03, 0.1, 0.3, 1, 3), function(sd) at(sd)$loglik,
                      numeric(1))
    expect_true(all(diff(logliks) > 0))
    expect_gt(at(0.3)$penalty, 0)
    expect_identical(free$penalty, 0)

    # The gradient carries the penalty.
    fit <- at(0.5)
    theta <- fit$par + stats::rnorm(length(fit$par), sd = 0.2)
    numeric_gradient <- vapply(seq_along(theta), function(j) {
      step <- replace(numeric(length(theta)), j, 1e-5)
      (fit$negloglik(theta + step) - fit$negloglik(theta - step)) / 2e-5
    }, numeric(1))
    expect_equal(fit$gradient(theta), numeric_gradient, tolerance = 1e-5)

    # The level of the hazard is not smoothed: the same fit at any origin.
    # The penalized likelihood the optimizer maximizes is flat there, so it
    # agrees to many digits; the penalty alone moves with the parameters,
    # which the optimizer places to about a millionth of a standard error.
    moved <- .surv_ml_fit(obs, cbind(x = x + 200), .surv_model_spline(spec, 0.5))
    expect_equal(moved$loglik - moved$penalty, fit$loglik - fit$penalty,
                 tolerance = 1e-8)
    expect_equal(moved$penalty, fit$penalty, tolerance = 1e-5)

    # The chosen value is inside the range searched, for data whose hazard
    # rises: neither the constant hazard nor the unpenalized fit.
    chosen <- .surv_smoothing_sd(obs, X, spec)
    expect_gt(chosen, 0.05)
    expect_lt(chosen, 5)
  }
  # One coefficient has no steps to smooth.
  single <- .build_mspline_basis(list(internal = numeric(0),
                                      boundary = c(0, 3)), 0L)
  expect_null(.surv_smoothing_sd(obs, X, single))
  expect_null(.surv_model_spline(single, 1)$smoothing_sd)
})

test_that("the spline Hessian is the derivative of its gradient", {
  set.seed(2026)
  sim <- sim_coarsened(120L)
  # Every kind of time, and delayed entry, in one data set.
  expect_true(all(0:3 %in% sim$obs$.status))
  expect_true(any(sim$obs$.delay_time > 0))
  knots <- .knots_from_times(sim$obs$.time,
                             sim$obs$.time[sim$obs$.status == 1L], 4L)
  for (degree in c(3L, 0L)) {
    spec <- .build_mspline_basis(knots, degree)
    for (sd in list(NULL, 0.5)) {
      for (X in list(cbind(x = sim$x), no_covariates(nrow(sim$obs)))) {
        fit <- .surv_ml_fit(sim$obs, X, .surv_model_spline(spec, sd))
        # Away from the optimum, where every term of the curvature counts.
        theta <- fit$par + stats::rnorm(length(fit$par), sd = 0.2)
        hessian <- fit$hessian(theta)
        expect_equal(hessian, t(hessian), tolerance = 1e-12)
        numeric_hessian <- vapply(seq_along(theta), function(j) {
          step <- replace(numeric(length(theta)), j, 1e-5)
          (fit$gradient(theta + step) - fit$gradient(theta - step)) / 2e-5
        }, numeric(length(theta)))
        expect_equal(hessian, numeric_hessian, tolerance = 1e-6)
      }
    }
  }
})

test_that("the origin and unit of a covariate do not change the fit", {
  skip_if_not_installed("flexsurv")
  set.seed(2026)
  sim <- sim_coarsened(400L)
  grid <- stats::rnorm(40)
  moved <- function(v) 200 + 50 * v
  knots <- .knots_from_times(sim$obs$.time,
                             sim$obs$.time[sim$obs$.status == 1L], 5L)
  models <- list(
    weibull = .surv_model_parametric("weibull"),
    piecewise = .surv_model_spline(.build_mspline_basis(knots, 0L)),
    mspline = .surv_model_spline(.build_mspline_basis(knots, 3L))
  )
  # The restricted mean at the parameters `theta`, and its standard error
  # by the delta method. A spline coefficient estimated as zero is held fixed,
  # and its rows of the covariance are `NA`, so the delta method runs in the
  # other parameters. Nothing is lost: the restricted mean moves with the log
  # of a coefficient in proportion to the coefficient, which is zero.
  rmst_at <- function(fit, X, theta = c(fit$base, fit$beta)) {
    n_base <- length(fit$base)
    fit$base <- theta[seq_len(n_base)]
    fit$beta <- theta[-seq_len(n_base)]
    .surv_ml_standardize(fit, X, 2)$rmst
  }
  rmst_se <- function(fit, X) {
    theta <- c(fit$base, fit$beta)
    free <- which(!fit$at_bound)
    slope <- vapply(free, function(j) {
      step <- replace(numeric(length(theta)), j, 1e-4)
      (rmst_at(fit, X, theta + step) - rmst_at(fit, X, theta - step)) / 2e-4
    }, numeric(1))
    covariance <- .surv_ml_covariance(fit, "one")[free, free]
    sqrt(drop(slope %*% covariance %*% slope))
  }
  # The optimizer stops on the change in the log likelihood, which places
  # the parameters only to within a few ten-thousandths of a standard error
  # of the maximum. So the two fits agree on the log likelihood to many
  # digits, and on the slope and the restricted mean to a thousandth of
  # their standard errors.
  agree <- function(obs, x, model, name) {
    here <- .surv_ml_fit(obs, cbind(x = x), model)
    there <- .surv_ml_fit(obs, cbind(x = moved(x)), model)
    expect_equal(there$loglik, here$loglik, tolerance = 1e-9,
                 label = paste(name, "log likelihood"))
    last <- length(here$par)
    se <- sqrt(.surv_ml_covariance(here, "one")[last, last])
    expect_lt(abs(unname(there$beta) * 50 - unname(here$beta)) / se, 1e-3,
              label = paste(name, "slope difference in standard errors"))
    expect_lt(abs(rmst_at(there, cbind(moved(grid))) -
                    rmst_at(here, cbind(grid))) / rmst_se(here, cbind(grid)),
              1e-3,
              label = paste(name, "restricted mean difference in standard errors"))
    # So do the standard errors, on the scale of the covariate.
    expect_equal(sqrt(.surv_ml_covariance(there, "one")[last, last]) * 50, se,
                 tolerance = 1e-3, label = paste(name, "standard error"))
    here
  }
  for (name in names(models)) agree(sim$obs, sim$x, models[[name]], name)

  # Fewer patients over fewer knots: the likelihood falls as the first two
  # cubic coefficients or the last leave zero, and they are estimated as
  # zero.
  set.seed(2026)
  few <- sim_coarsened(150L)
  knots <- .knots_from_times(few$obs$.time,
                             few$obs$.time[few$obs$.status == 1L], 4L)
  here <- agree(few$obs, few$x,
                .surv_model_spline(.build_mspline_basis(knots, 3L)),
                "mspline at its bound")
  expect_identical(which(here$at_bound), c(1L, 2L, 8L))
  expect_gt(rmst_se(here, cbind(grid)), 0)
})

test_that("the likelihood keeps its digits and its starting values", {
  skip_if_not_installed("flexsurv")
  # A short interval late in follow-up, after a hazard so high that the
  # cumulative hazard at its two ends is the same number to rounding.
  model <- .surv_model_spline(.build_mspline_basis(
    list(internal = c(1, 2), boundary = c(0, 3)), 0L
  ))
  obs <- data.frame(.time = c(0.5, 1.5, 2.5, 2.5),
                    .start_time = c(0, 0, 2.2, 0), .delay_time = 0,
                    .status = c(1L, 1L, 3L, 0L))
  fit <- .surv_ml_fit(obs, no_covariates(4L), model)
  steep <- c(25, 0, -14)
  expect_lt(fit$negloglik(steep), 1e100)
  expect_true(all(is.finite(fit$gradient(steep))))
  # Where the likelihood is undefined the optimizer is given numbers.
  expect_true(all(is.finite(fit$gradient(c(800, 800, 800)))))
  expect_true(is.finite(fit$negloglik(c(800, 800, 800))))

  # A constant hazard to start from, whatever the spacing of the knots.
  uneven <- .build_mspline_basis(
    list(internal = c(0.01, 0.02, 0.05, 4), boundary = c(0, 10)), 3L
  )
  start <- .surv_model_spline(uneven)$init(
    data.frame(.time = c(2, 4, 6), .delay_time = 0, .status = c(1L, 0L, 1L)),
    no_covariates(3L)
  )
  hazard <- drop(.eval_basis(uneven, c(0.005, 0.03, 1, 9)) %*% exp(start))
  expect_equal(hazard, rep(2 / 12, 4))

  # Covariates named as the starting fit names its own columns.
  set.seed(2026)
  sim <- sim_coarsened(300L)
  X <- cbind(.t = sim$x, .e = stats::rnorm(length(sim$x)))
  named <- .surv_ml_fit(sim$obs, X, .surv_model_parametric("weibull"))
  expect_identical(named$convergence, 0L)
  expect_equal(unname(named$beta[1]), 0.3, tolerance = 0.5)

  # A covariate that repeats another is not identified, and is not returned.
  twice <- .surv_ml_fit(sim$obs, cbind(a = sim$x, b = sim$x), model)
  expect_error(.surv_ml_covariance(twice, "index"), "not identified")
})

test_that("the restricted mean is found however far the horizon", {
  skip_if_not_installed("flexsurv")
  set.seed(2026)
  n <- 200L
  x <- stats::rnorm(n)
  t0 <- stats::rweibull(n, 1.3, exp(0.3 * x))
  cens <- stats::runif(n, 0.4, 3)
  obs <- data.frame(.time = pmin(t0, cens), .start_time = 0, .delay_time = 0,
                    .status = as.integer(t0 <= cens))
  fit <- .surv_ml_fit(obs, cbind(x = x), .surv_model_parametric("weibull"))
  grid <- cbind(x = stats::rnorm(16))
  # The Weibull restricted mean in closed form, at the fitted parameters.
  shape <- exp(fit$base[1])
  scale <- exp(fit$base[2] + drop(grid %*% fit$beta))
  for (horizon in c(0.01, 2, 1e3, 1e6)) {
    want <- mean(scale * gamma(1 + 1 / shape) *
                   stats::pgamma((horizon / scale)^shape, 1 / shape))
    expect_equal(.surv_ml_standardize(fit, grid, horizon)$rmst, want,
                 tolerance = 1e-6)
  }
  # A spline baseline is a constant hazard past its last knot.
  knots <- .knots_from_times(obs$.time, obs$.time[obs$.status == 1L], 3L)
  spec <- .build_mspline_basis(knots, 3L)
  one <- grid[1, , drop = FALSE]
  last <- knots$boundary[2]
  span <- 1e6 - last
  past_last <- function(spline) {
    rate <- exp(spline$model$hazard(last)$logh(spline$base,
                                               drop(one %*% spline$beta)))
    list(rate = rate, to_last = .surv_ml_standardize(spline, one, last),
         to_horizon = .surv_ml_standardize(spline, one, 1e6)$rmst)
  }
  # Unsmoothed, the last coefficient is estimated as zero: no hazard past
  # the last knot, so the whole span is survived.
  zero <- past_last(.surv_ml_fit(obs, cbind(x = x), .surv_model_spline(spec)))
  expect_identical(zero$rate, 0)
  expect_equal(zero$to_horizon,
               zero$to_last$rmst + exp(-zero$to_last$cumhaz) * span,
               tolerance = 1e-6)
  # Smoothed, every coefficient is positive and so is the rate there.
  positive <- past_last(.surv_ml_fit(obs, cbind(x = x),
                                     .surv_model_spline(spec, 1)))
  expect_gt(positive$rate, 0)
  expect_equal(
    positive$to_horizon,
    positive$to_last$rmst + exp(-positive$to_last$cumhaz) *
      -expm1(-positive$rate * span) / positive$rate,
    tolerance = 1e-6
  )
})

test_that("the restricted mean of a flexsurv fit holds at any horizon", {
  skip_if_not_installed("flexsurv")
  dat <- sim_survival_data(seed = 2026)
  ipd <- dat$ipd$data
  pseudo <- dat$agd$pseudo_ipd
  ipd$event <- as.integer(ipd$.status == 1L)
  pseudo$event <- as.integer(pseudo$.status == 1L)
  grid <- .stc_comparator_data(dat, dat$covariates, "survival")$newdata
  fit_a <- flexsurv::flexsurvreg(survival::Surv(.time, event) ~ age + male,
                                 data = ipd, dist = "weibull")
  fit_b <- flexsurv::flexsurvreg(survival::Surv(.time, event) ~ 1,
                                 data = pseudo, dist = "weibull")
  # The Weibull restricted mean in closed form, averaged over the grid.
  closed <- function(fit, newdata, horizon) {
    est <- fit$res[, "est"]
    scale <- est[["scale"]] * exp(drop(
      as.matrix(newdata[, names(est)[-(1:2)], drop = FALSE]) %*% est[-(1:2)]
    ))
    shape <- est[["shape"]]
    mean(scale * gamma(1 + 1 / shape) *
           stats::pgamma((horizon / scale)^shape, 1 / shape))
  }
  for (horizon in c(2, 1e4)) {
    res <- suppressWarnings(
      stc(dat, distribution = "weibull", n_boot = 0, rmst_horizon = horizon)
    )
    expect_equal(res$rmst_index, closed(fit_a, grid, horizon),
                 tolerance = 1e-6)
    expect_equal(res$rmst_comparator, closed(fit_b, pseudo[1L, ], horizon),
                 tolerance = 1e-6)
  }
})

# Two arms that share a baseline shape: index patients with a covariate, and
# comparator pseudo-patients whose covariate is known only through its
# integration points. Delayed entry and left and interval censoring in both.
sim_shared <- function(n_a = 80L, n_b = 60L, n_int = 8L, ...) {
  a <- sim_coarsened(n_a, ...)
  b <- sim_coarsened(n_b, ...)
  list(obs_a = a$obs, X_a = cbind(x = a$x), obs_b = b$obs,
       X_int = cbind(x = stats::qnorm(stats::ppoints(n_int), 0.3)))
}

test_that("the shared-shape likelihood averages over the comparator covariates", {
  skip_if_not_installed("flexsurv")
  set.seed(2026)
  s <- sim_shared()
  # Every kind of observation, each after a late entry, in both arms.
  for (obs in list(s$obs_a, s$obs_b)) {
    expect_setequal(obs$.status[obs$.delay_time > 0], 0:3)
  }
  # Each patient's likelihood, conditioned on surviving to entry, from the
  # survival function and the density alone.
  one <- function(o, surv, dens) {
    entry <- surv(o$.delay_time)
    switch(o$.status + 1L,
           surv(o$.time), dens(o$.time), entry - surv(o$.time),
           surv(o$.start_time) - surv(o$.time)) / entry
  }
  direct <- function(fit, surv_at, dens_at) {
    lp <- function(X) drop(X %*% fit$beta)
    index <- vapply(seq_len(nrow(s$obs_a)), function(i) {
      at <- lp(cbind(0, s$X_a))[i]
      log(one(s$obs_a[i, ], surv_at(at), dens_at(at)))
    }, numeric(1))
    points <- lp(cbind(1, s$X_int))
    comparator <- vapply(seq_len(nrow(s$obs_b)), function(j) {
      log(mean(vapply(points, function(at) {
        one(s$obs_b[j, ], surv_at(at), dens_at(at))
      }, numeric(1))))
    }, numeric(1))
    list(index = index, comparator = comparator)
  }
  for (dist in c("weibull", "gengamma")) {
    fit <- .surv_joint_fit_parametric(s$obs_a, s$X_a, s$obs_b, s$X_int,
                                      .surv_model_parametric(dist))
    expect_identical(fit$convergence, 0L)
    def <- flexsurv::flexsurv.dists[[dist]]
    pars <- function(at) {
      lapply(seq_along(def$pars), function(j) {
        def$inv.transforms[[j]](fit$base[j] +
                                  if (def$pars[j] == def$location) at else 0)
      })
    }
    # flexsurv takes the Weibull functions from stats.
    p_fun <- get(paste0("p", dist), envir = asNamespace("flexsurv"))
    d_fun <- get(paste0("d", dist), envir = asNamespace("flexsurv"))
    want <- direct(
      fit,
      function(at) {
        function(t) do.call(p_fun, c(list(t), pars(at), lower.tail = FALSE))
      },
      function(at) {
        function(t) do.call(d_fun, c(list(t), pars(at)))
      }
    )
    got <- fit$terms(fit$par)
    expect_equal(got$index, want$index, tolerance = 1e-8)
    expect_equal(got$comparator, want$comparator, tolerance = 1e-8)
    expect_equal(fit$loglik, sum(want$index) + sum(want$comparator),
                 tolerance = 1e-10)
  }
  # A spline baseline, from the M-spline basis and its integral.
  times <- c(s$obs_a$.time, s$obs_b$.time)
  knots <- .knots_from_times(times, times, 3L)
  spec <- .build_mspline_basis(knots, 3L)
  fit <- .surv_joint_fit_spline(s$obs_a, s$X_a, s$obs_b, s$X_int,
                                .surv_model_spline(spec, 1))
  expect_identical(fit$convergence, 0L)
  basis <- function(t, integral) {
    drop(splines2::mSpline(t, knots = knots$internal, degree = 3L,
                           Boundary.knots = knots$boundary,
                           intercept = TRUE, integral = integral))
  }
  coef <- exp(fit$base)
  cumulative <- function(at, t) exp(at) * sum(coef * basis(t, TRUE))
  want <- direct(
    fit,
    function(at) {
      function(t) if (t <= 0) 1 else exp(-cumulative(at, t))
    },
    function(at) {
      function(t) exp(at) * sum(coef * basis(t, FALSE)) * exp(-cumulative(at, t))
    }
  )
  got <- fit$terms(fit$par)
  expect_equal(got$index, want$index, tolerance = 1e-8)
  expect_equal(got$comparator, want$comparator, tolerance = 1e-8)
})

test_that("with no covariates the shared-shape fit is a pooled fit with a treatment term", {
  skip_if_not_installed("flexsurv")
  set.seed(2026)
  s <- sim_shared(entry = FALSE, exact = 1)
  none <- function(n) matrix(numeric(0), n, 0L)
  stacked <- rbind(s$obs_a, s$obs_b)
  stacked$comparator <- rep(0:1, c(nrow(s$obs_a), nrow(s$obs_b)))
  fit <- .surv_joint_fit_parametric(s$obs_a, none(nrow(s$obs_a)), s$obs_b,
                                    none(4L), .surv_model_parametric("weibull"))
  reference <- flexsurv::flexsurvreg(
    survival::Surv(.time, .status) ~ comparator, data = stacked,
    dist = "weibull"
  )
  expect_equal(fit$loglik, reference$loglik, tolerance = 1e-8)
  expect_equal(c(fit$base, fit$beta), unname(reference$res.t[, "est"]),
               tolerance = 1e-4)
  # The spline fit is the one-arm fit of the stacked data with the
  # comparator as a covariate.
  times <- stacked$.time
  spec <- .build_mspline_basis(.knots_from_times(times, times, 3L), 3L)
  model <- .surv_model_spline(spec, 0.5)
  shared <- .surv_joint_fit_spline(s$obs_a, none(nrow(s$obs_a)), s$obs_b,
                                   none(4L), model)
  pooled <- .surv_ml_fit(stacked, cbind(comparator = stacked$comparator), model)
  # The penalized likelihood, which is flat at the maximum; the likelihood
  # alone moves with the parameters.
  expect_equal(shared$loglik - shared$penalty, pooled$loglik - pooled$penalty,
               tolerance = 1e-8)
  expect_equal(shared$penalty, pooled$penalty, tolerance = 1e-6)
  expect_equal(c(shared$base, shared$beta), c(pooled$base, pooled$beta),
               tolerance = 1e-5)
})

test_that("the shared-shape gradient and information are the derivatives", {
  skip_if_not_installed("flexsurv")
  set.seed(2026)
  s <- sim_shared()
  # One integration point far out, where its hazard overflows and its
  # weight is zero.
  s$X_int <- rbind(s$X_int, x = 40)
  times <- c(s$obs_a$.time, s$obs_b$.time)
  spec <- .build_mspline_basis(.knots_from_times(times, times, 3L), 3L)
  fits <- list(
    .surv_joint_fit_parametric(s$obs_a, s$X_a, s$obs_b, s$X_int,
                               .surv_model_parametric("weibull")),
    .surv_joint_fit_spline(s$obs_a, s$X_a, s$obs_b, s$X_int,
                           .surv_model_spline(spec, 0.5))
  )
  for (fit in fits) {
    expect_identical(fit$convergence, 0L)
    # Away from the maximum, where the gradient is not zero.
    at <- unname(fit$par) + 0.05
    h <- 1e-5
    moved <- function(f, j) {
      step <- replace(numeric(length(at)), j, h)
      (f(at + step) - f(at - step)) / (2 * h)
    }
    numeric_gradient <- vapply(seq_along(at), moved, numeric(1),
                               f = fit$negloglik)
    expect_true(all(is.finite(fit$gradient(at))))
    expect_equal(fit$gradient(at), numeric_gradient, tolerance = 1e-5)
    numeric_hessian <- vapply(seq_along(at), moved, numeric(length(at)),
                              f = fit$gradient)
    expect_equal(fit$hessian(at), numeric_hessian, tolerance = 1e-5)
  }
})

test_that("a fit from a nearby one reaches the maximum of a fit from its own start", {
  skip_if_not_installed("flexsurv")
  set.seed(2026)
  s <- sim_shared()
  times <- c(s$obs_a$.time, s$obs_b$.time)
  spec <- .build_mspline_basis(.knots_from_times(times, times, 3L), 3L)
  full <- list(
    parametric = .surv_joint_fit_parametric(s$obs_a, s$X_a, s$obs_b, s$X_int,
                                            .surv_model_parametric("weibull")),
    spline = .surv_joint_fit_spline(s$obs_a, s$X_a, s$obs_b, s$X_int,
                                    .surv_model_spline(spec, 0.5))
  )
  a <- sample(nrow(s$obs_a), replace = TRUE)
  b <- sample(nrow(s$obs_b), replace = TRUE)
  refit <- function(fit, warm) {
    fitter <- if (is.null(fit$model$map)) {
      .surv_joint_fit_parametric
    } else {
      .surv_joint_fit_spline
    }
    fitter(s$obs_a[a, ], s$X_a[a, , drop = FALSE], s$obs_b[b, ], s$X_int,
           fit$model, warm = warm)
  }
  for (fit in full) {
    near <- refit(fit, fit)
    own <- refit(fit, NULL)
    expect_identical(near$convergence, 0L)
    # The penalized likelihood, which is flat at the maximum; the likelihood
    # alone moves with the parameters.
    expect_equal(near$loglik - near$penalty, own$loglik - own$penalty,
                 tolerance = 1e-9)
    expect_equal(c(near$base, near$beta), c(own$base, own$beta),
                 tolerance = 1e-4)
  }
  # The smoothing chosen from the full fit is the one chosen afresh.
  expect_equal(
    .surv_joint_smoothing_sd(s$obs_a[a, ], s$X_a[a, , drop = FALSE],
                             s$obs_b[b, ], s$X_int, spec,
                             warm = full$spline),
    .surv_joint_smoothing_sd(s$obs_a[a, ], s$X_a[a, , drop = FALSE],
                             s$obs_b[b, ], s$X_int, spec),
    tolerance = 0.02
  )
  # Newton's steps are damped where the curvature is not positive definite.
  objective <- function(p) p[1]^4 - p[1]^2 + p[2]^2
  newton <- .surv_newton(c(0.1, 1), objective, function(p) {
    list(gradient = c(4 * p[1]^3 - 2 * p[1], 2 * p[2]),
         hessian = diag(c(12 * p[1]^2 - 2, 2)))
  })
  expect_equal(abs(newton$par), c(sqrt(0.5), 0), tolerance = 1e-4)
  # Where they stall, at most 100 quasi-Newton steps follow, and a maximum
  # not reached in them is reported as not converged.
  unbounded <- .surv_joint_optimize(
    0, function(p) -p, function(p) -1,
    function(p) list(gradient = NaN, hessian = matrix(0)),
    warm = TRUE, unit = 1
  )
  expect_false(identical(unbounded$convergence, 0L))
})

test_that("a fit stopped where the likelihood is not finite has not converged", {
  skip_if_not_installed("flexsurv")
  set.seed(2026)
  s <- sim_shared()
  times <- c(s$obs_a$.time, s$obs_b$.time)
  spec <- .build_mspline_basis(.knots_from_times(times, times, 3L), 3L)
  fits <- list(
    list(fitter = .surv_joint_fit_parametric,
         model = .surv_model_parametric("weibull"), far = c(0, -800)),
    list(fitter = .surv_joint_fit_spline,
         model = .surv_model_spline(spec, 0.5), far = 800)
  )
  for (case in fits) {
    full <- case$fitter(s$obs_a, s$X_a, s$obs_b, s$X_int, case$model)
    # A start so far out that every cumulative hazard overflows: the
    # gradient there is set to zero, which a quasi-Newton step reads as a
    # maximum.
    far <- full
    far$base <- full$base + case$far
    stuck <- suppressWarnings(
      case$fitter(s$obs_a, s$X_a, s$obs_b, s$X_int, case$model, warm = far)
    )
    expect_false(is.finite(stuck$loglik))
    expect_false(identical(as.integer(stuck$convergence), 0L))
    expect_error(.validate_surv_ml_fit(stuck, "both"),
                 "both arms together did not converge")
  }
  # The optimizer alone, at a point with no gradient and no finite value.
  undefined <- .Machine$double.xmax^0.5
  for (warm in c(TRUE, FALSE)) {
    stopped <- .surv_joint_optimize(
      0, function(p) undefined, function(p) 0,
      function(p) list(gradient = 0, hessian = matrix(1)),
      warm = warm, unit = 1
    )
    expect_false(identical(as.integer(stopped$convergence), 0L))
  }
})

test_that("stc() fits one baseline shape for both arms", {
  skip_if_not_installed("flexsurv")
  dat <- sim_survival_data(seed = 2026, n_ipd = 80, n_agd = 80, n_int = 8)
  ipd <- dat$ipd$data
  pseudo <- dat$agd$pseudo_ipd
  cov_names <- dat$covariates
  X_a <- .stc_survival_design(ipd, cov_names)
  X_int <- .stc_survival_design(
    .stc_comparator_data(dat, cov_names, "survival")$newdata, cov_names
  )
  # The restricted means are those of the shared-shape fit, the index arm at
  # the first column's 0 and the comparator at its 1, here from the Weibull
  # survival function itself.
  res <- stc(dat, distribution = "weibull", aux_by = "none", n_boot = 0)
  fit <- .surv_joint_fit_parametric(ipd, X_a, pseudo, X_int,
                                    .surv_model_parametric("weibull"))
  natural <- fit$model$natural_base(fit$base)
  rmst <- function(arm) {
    lp <- drop(cbind(arm, X_int) %*% fit$beta)
    stats::integrate(function(t) {
      vapply(t, function(u) {
        mean(stats::pweibull(u, natural[["shape"]],
                             natural[["scale"]] * exp(lp),
                             lower.tail = FALSE))
      }, numeric(1))
    }, 0, res$horizon, rel.tol = 1e-10)$value
  }
  expect_equal(res$rmst_index, rmst(0), tolerance = 1e-6)
  expect_equal(res$rmst_comparator, rmst(1), tolerance = 1e-6)
  expect_identical(res$aux_by, "none")
  expect_identical(stc(dat, n_boot = 0)$aux_by, ".study")
  expect_equal(res$horizon, min(max(ipd$.time), max(pseudo$.time)))
  expect_identical(names(stc(dat, distribution = "gengamma", aux_by = "none",
                             n_boot = 0)$family_par), "shared")

  # A spline baseline shared by both arms has mlumr()'s pooled knots, and
  # its default horizon is the follow-up both arms observed, as for every
  # baseline.
  spline <- stc(dat, distribution = "mspline", aux_by = "none", n_boot = 0,
                n_knots = 4)
  expect_identical(spline$knots, make_knots(dat, n_knots = 4)[
    c("internal", "boundary")
  ])
  expect_identical(names(spline$smoothing_sd), "shared")
  expect_equal(spline$horizon, min(max(ipd$.time), max(pseudo$.time)))
  expect_equal(stc(dat, distribution = "mspline", n_boot = 0)$horizon,
               spline$horizon)
  # The knots it reports can be given back.
  expect_equal(stc(dat, distribution = "mspline", aux_by = "none",
                   n_boot = 0, knots = spline$knots)$estimate,
               spline$estimate)
  printed <- paste(utils::capture.output(print(spline)), collapse = "\n")
  expect_match(printed, "Baseline shape: shared by both arms", fixed = TRUE)
  expect_match(printed, "Smoothing SD: [0-9.]+ \\(shared baseline\\)")

  # The bootstrap chooses the shared smoothing again in each resample.
  chosen <- 0L
  choose <- .surv_joint_smoothing_sd
  local_mocked_bindings(.surv_joint_smoothing_sd = function(...) {
    chosen <<- chosen + 1L
    choose(...)
  })
  boot <- stc(dat, distribution = "pexp", aux_by = "none", n_boot = 3,
              seed = 2026, n_knots = 4)
  expect_identical(chosen, 1L + 3L)
  expect_identical(boot$n_boot_ok, 3L)
  expect_true(is.finite(boot$se) && boot$se > 0)
  expect_identical(
    stc(dat, distribution = "pexp", aux_by = "none", n_boot = 3,
        seed = 2026, n_knots = 4)$se,
    boot$se
  )

  # With two treatments ".trt" is the per arm fit of ".study", as in mlumr().
  expect_identical(stc(dat, aux_by = ".trt", n_boot = 0)$estimate,
                   stc(dat, n_boot = 0)$estimate)
  # Refused as mlumr() refuses them.
  expect_error(stc(dat, aux_by = "arm", n_boot = 0), "must be NULL")
  by_arm <- list(index = spline$knots, comparator = spline$knots)
  expect_error(stc(dat, distribution = "mspline", aux_by = "none",
                   n_boot = 0, knots = by_arm),
               "shared knot specification")
  binary <- suppressWarnings(add_integration(
    combine_data(
      set_ipd(data.frame(trt = "A", y = rep(0:1, 20), x = stats::rnorm(40)),
              "trt", "y", "x"),
      set_agd(data.frame(trt = "B", n = 40, r = 12, x_mean = 0, x_sd = 1),
              "trt", outcome_n = "n", outcome_r = "r", cov_means = "x_mean",
              cov_sds = "x_sd", cov_types = "continuous")
    ),
    n_int = 8, x = distr(qnorm, mean = x_mean, sd = x_sd), verbose = FALSE
  ))
  expect_error(stc(binary, aux_by = "none"), "only used for family = 'survival'")
  expect_error(stc(binary, mspline_degree = 3), "survival baseline hazard")
})

test_that("stc() takes mspline_degree as mlumr() does", {
  dat <- sim_survival_data(seed = 2026, n_ipd = 80, n_agd = 80, n_int = 8)
  expect_identical(
    stc(dat, distribution = "pexp", n_boot = 0, n_knots = 4,
        mspline_degree = 0)$estimate,
    stc(dat, distribution = "pexp", n_boot = 0, n_knots = 4)$estimate
  )
  # The degree names the distribution, so a value that contradicts it is
  # refused with the message of mlumr().
  for (call in list(
    quote(stc(dat, distribution = "mspline", n_boot = 0, mspline_degree = 0)),
    quote(mlumr(dat, distribution = "mspline", mspline_degree = 0,
                seed = 2026))
  )) {
    expect_error(eval(call), "contradicts `distribution = \"mspline\"`")
  }
  expect_error(stc(dat, distribution = "weibull", n_boot = 0,
                   mspline_degree = 3), "applies only to the flexible")
  expect_error(stc(dat, distribution = "mspline", n_boot = 0,
                   mspline_degree = 2.5), "non-negative integer")
})

test_that("stc() takes one study per source unless the baseline is shared", {
  skip_if_not_installed("flexsurv")
  set.seed(2026)
  ipd <- data.frame(trt = "A", time = stats::rexp(100), status = 1L,
                    age = stats::rnorm(100), study = rep(c("S1", "S2"), 50))
  agd <- data.frame(trt = "B", time = stats::rexp(80), status = 1L,
                    age_mean = 0.2, age_sd = 1)
  dat <- suppressWarnings(add_integration(
    combine_data(
      set_ipd(ipd, "trt", covariates = "age", family = "survival",
              time = "time", status = "status", study = "study"),
      set_agd_surv(agd, "trt", time = "time", status = "status",
                   cov_means = "age_mean", cov_sds = "age_sd",
                   cov_types = "continuous")
    ),
    n_int = 8, age = distr(qnorm, mean = age_mean, sd = age_sd),
    verbose = FALSE
  ))
  # Two studies in a source would be pooled into one baseline per source
  # without a word.
  expect_error(stc(dat, distribution = "exponential", n_boot = 0),
               "exactly one index study and one comparator study")
  expect_error(mlumr(dat, distribution = "exponential", seed = 2026),
               "exactly one index study and one comparator study")
  expect_true(is.finite(stc(dat, distribution = "exponential",
                            aux_by = "none", n_boot = 0)$estimate))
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
    # Each arm has its own smoothing, which the result and the print report.
    expect_named(res$smoothing_sd, c("index", "comparator"))
    expect_true(all(res$smoothing_sd > 0.01 & res$smoothing_sd < 10))
    expect_output(print(res), "Smoothing SD")
  }
  expect_null(weibull$smoothing_sd)
  # Past the shorter follow-up, up to the longer one, names the shorter arm.
  longer <- max(c(dat$ipd$data$.time, dat$agd$pseudo_ipd$.time))
  expect_warning(
    stc(dat, distribution = "mspline", n_boot = 0, rmst_horizon = longer),
    "beyond the follow-up of the (index|comparator) arm"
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
  expect_no_warning(
    smooth <- stc(dat, distribution = "mspline", n_boot = 20, seed = 2026)
  )
  expect_identical(smooth$n_boot_ok, 20L)
  # A comparator whose hazard is close to constant takes the most smoothing
  # searched, and its resamples still fit.
  flat_hazard <- sim_survival_data(seed = 2026 + 63)
  expect_no_warning(
    heavy <- stc(flat_hazard, distribution = "mspline", n_boot = 30,
                 seed = 2026, rmst_horizon = 3)
  )
  expect_lt(heavy$smoothing_sd[["comparator"]], 0.02)
  expect_identical(heavy$n_boot_ok, 30L)
  # The bootstrap chooses the smoothing of both arms again in each resample,
  # so its standard errors carry that choice.
  chosen <- 0L
  choose <- .surv_smoothing_sd
  local_mocked_bindings(.surv_smoothing_sd = function(...) {
    chosen <<- chosen + 1L
    choose(...)
  })
  stc(dat, distribution = "pexp", n_boot = 3, seed = 2026)
  expect_identical(chosen, 2L * (1L + 3L))
  expect_true(is.finite(smooth$se) && smooth$se > 0)
  expect_true(is.finite(smooth$log_chr_se))

  # The result says where the knots are, and they are mlumr()'s: with tied
  # comparator times both arms take the knot count the two can share.
  expect_identical(fine$knots$index$boundary, c(0, max(dat$ipd$data$.time)))
  expect_length(fine$knots$index$internal, 7L)
  expect_null(weibull$knots)
  tied <- sim_survival_data(seed = 2026, round_agd = 0)
  bases <- suppressMessages(.matched_per_study_bases(
    tied$ipd$data, tied$agd$pseudo_ipd, 7L, 0L
  ))
  expect_lt(bases$n_knots, 7L)
  expect_message(
    shared <- stc(tied, distribution = "pexp", n_boot = 0), "Reduced `n_knots`"
  )
  for (arm in c("index", "comparator")) {
    expect_identical(shared$knots[[arm]]$internal, bases[[arm]]$internal)
  }
})

test_that("stc() takes delayed entry and left and interval censoring", {
  skip_on_cran()
  skip_if_not_installed("flexsurv")
  dat <- sim_survival_data(seed = 2026)
  # Integrated to the longer follow-up, past the comparator's.
  longer <- max(c(dat$ipd$data$.time, dat$agd$pseudo_ipd$.time))
  plain <- stc(dat, distribution = "weibull", n_boot = 0,
               rmst_horizon = longer)

  # Delayed entry in both arms: the estimate is the one flexsurv gives the
  # same counting-process data.
  delayed <- dat
  delayed$ipd$data$.delay_time <- pmin(0.05, delayed$ipd$data$.time / 2)
  delayed$agd$pseudo_ipd$.delay_time <-
    pmin(0.05, delayed$agd$pseudo_ipd$.time / 2)
  # A horizon past the comparator's follow-up is checked.
  expect_warning(
    res <- stc(delayed, distribution = "weibull", n_boot = 0,
               rmst_horizon = plain$horizon),
    "beyond the follow-up of the comparator arm"
  )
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

  # Half the index events seen only at visits every half unit of time: known
  # to the interval between two visits, or as earlier than the first. Alone
  # and together with delayed entry.
  coarsen <- function(d) {
    rows <- which(d$ipd$data$.status == 1L)
    rows <- rows[seq(1, length(rows), by = 2)]
    visit_before <- floor(d$ipd$data$.time[rows] * 2) / 2
    d$ipd$data$.status[rows] <- ifelse(visit_before == 0, 2L, 3L)
    d$ipd$data$.start_time[rows] <- visit_before
    d$ipd$data$.time[rows] <- visit_before + 0.5
    d
  }
  expect_true(all(2:3 %in% coarsen(dat)$ipd$data$.status))
  for (exact in list(dat, delayed)) {
    # The same restriction time for every fit, inside every follow-up.
    at <- stc(exact, distribution = "weibull", n_boot = 0, rmst_horizon = 4)
    for (distribution in c("weibull", "gengamma", "mspline", "pexp")) {
      expect_no_warning(suppressMessages(
        res <- stc(coarsen(exact), distribution = distribution, n_boot = 0,
                   rmst_horizon = 4)
      ))
      # Seeing some events only at visits moves the estimate a little.
      expect_equal(res$rmst_index, at$rmst_index, tolerance = 0.1)
      expect_equal(res$rmst_comparator, at$rmst_comparator, tolerance = 0.1)
    }
  }
  boot <- suppressWarnings(stc(coarsen(delayed), distribution = "weibull",
                               n_boot = 10, seed = 2026, rmst_horizon = 4))
  expect_gte(boot$n_boot_ok, 8L)
  expect_true(is.finite(boot$se))

  # An arm known only to have had its events before one time has no upper
  # bound on its hazard, with any baseline.
  unbounded <- dat
  unbounded$agd$pseudo_ipd$.status[] <- 2L
  unbounded$agd$pseudo_ipd$.time[] <- 2
  for (distribution in c("weibull", "mspline", "pexp")) {
    expect_error(stc(unbounded, distribution = distribution, n_boot = 0),
                 "Every time in the comparator arm is left-censored")
  }
  # A covariate that repeats another, or does not vary, is not identified,
  # and a smoothed baseline does not hide it.
  repeated <- dat
  repeated$ipd$data$male <- repeated$ipd$data$age
  constant <- dat
  constant$ipd$data$male <- 1
  for (distribution in c("mspline", "pexp")) {
    expect_error(stc(repeated, distribution = distribution, n_boot = 0),
                 "not identified")
    expect_error(stc(constant, distribution = distribution, n_boot = 0),
                 "constant or repeats another")
  }

  # An arm whose events are all interval-censored still has events.
  all_interval <- dat
  events <- all_interval$agd$pseudo_ipd$.status == 1L
  all_interval$agd$pseudo_ipd$.status[events] <- 3L
  all_interval$agd$pseudo_ipd$.start_time[events] <-
    all_interval$agd$pseudo_ipd$.time[events] * 0.9
  for (distribution in c("weibull", "lognormal", "gamma", "mspline", "pexp")) {
    at <- stc(dat, distribution = distribution, n_boot = 0, rmst_horizon = 4)
    res <- stc(all_interval, distribution = distribution, n_boot = 0,
               rmst_horizon = 4)
    expect_true(is.finite(res$estimate))
    expect_equal(res$rmst_comparator, at$rmst_comparator, tolerance = 0.1)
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

  expect_identical(res$knots$boundary[1], 0)
  expect_length(res$knots$internal, 7L)

  # Delayed entry in one arm: its median is not estimated, and the print
  # does not call that "not reached"; the other arm keeps its median.
  delayed <- coarse
  delayed$ipd$data$.delay_time <- pmin(delayed$ipd$data$.time / 4,
                                       delayed$ipd$data$.start_time)
  res_delayed <- naive(delayed)
  expect_true(is.finite(res_delayed$estimate))
  expect_true(is.na(res_delayed$median_index))
  expect_identical(res_delayed$median_comparator, res$median_comparator)
  expect_output(print(res_delayed), "not estimated under delayed entry")

  # Few exact times: the knots follow the events, wherever in their
  # intervals they fell, and not the two or three times known exactly.
  mostly <- dat
  for (arm in c("ipd", "agd")) {
    d <- if (arm == "ipd") mostly$ipd$data else mostly$agd$pseudo_ipd
    rows <- which(d$.status == 1L)[-1]
    d$.status[rows] <- 3L
    d$.start_time[rows] <- d$.time[rows] * 0.9
    d$.time[rows] <- d$.time[rows] * 1.1
    if (arm == "ipd") mostly$ipd$data <- d else mostly$agd$pseudo_ipd <- d
  }
  res_mostly <- naive(mostly)
  expect_length(res_mostly$knots$internal, 7L)
  expect_equal(res_mostly$estimate, cox$estimate, tolerance = 0.25)
  expect_equal(res_mostly$se, cox$se, tolerance = 0.25, ignore_attr = TRUE)

  # Every patient known only to have had the event before one time, a
  # different time in each arm: nothing compares the two hazards.
  before <- dat
  before$ipd$data$.status[] <- 2L
  before$ipd$data$.time[] <- 1
  before$agd$pseudo_ipd$.status[] <- 2L
  before$agd$pseudo_ipd$.time[] <- 2
  expect_error(naive(before), "Every time in the index arm is left-censored")
  # In one arm alone its hazard still has no upper bound.
  one_arm <- dat
  one_arm$agd$pseudo_ipd$.status[] <- 2L
  one_arm$agd$pseudo_ipd$.time[] <- 2
  expect_error(naive(one_arm),
               "Every time in the comparator arm is left-censored")

  # An arm without an event has no treatment coefficient.
  empty <- coarse
  empty$agd$pseudo_ipd$.status[] <- 0L
  expect_error(naive(empty), "at least one event in each arm")
})
