# What the distinct reports of survival data settle: the derivatives of their
# contributions, on designs whose reports look like more than they tell, and
# against the oracle that differentiates independent distribution functions.

# Patients of A with interval2 times, and one covariate value in B and C.
.sr_data <- function(patients) {
  withr::local_seed(2026)
  patients$trt <- "A"
  patients$study <- "S1"
  a <- set_ipd(patients, "trt", covariates = "x", family = "survival",
               Surv = survival::Surv(patients$lo, patients$hi,
                                     type = "interval2"), study = "study")
  arms <- lapply(c("B", "C"), function(k) {
    set_agd_surv(
      data.frame(trt = k, study = paste0("S", k), status = 1L, x_mean = 0,
                 x_sd = 0, time = stats::rexp(30, 0.5) + 0.05),
      "trt", time = "time", status = "status", cov_means = "x_mean",
      cov_sds = "x_sd", cov_types = "continuous", study = "study"
    )
  })
  suppressWarnings(suppressMessages(add_integration(
    combine_data(list(a), arms), n_int = 8, verbose = FALSE,
    x = distr(qnorm, mean = x_mean, sd = x_sd)
  )))
}

.sr_censored_both_ways <- function() {
  .sr_data(data.frame(x = rep(c(0, 0, 1, 1), 5L),
                      lo = rep(c(NA, 1), 10L), hi = rep(c(1, NA), 10L)))
}

.sr_fit <- function(data, ...) {
  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  said <- character(0)
  fit <- withCallingHandlers(
    suppressMessages(mlumr(data, model = "spfa", center = FALSE,
                           verbose = FALSE, ...)),
    warning = function(w) {
      said <<- c(said, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  list(fit = fit, said = said)
}

test_that("left and right censoring at one time tell one number a profile", {
  dat <- .sr_censored_both_ways()
  # The probabilities at two settings of (mu, beta, sigma).
  s <- function(mu, b, sigma) stats::pnorm(-(mu + b * 0:1) / sigma)
  expect_equal(s(0.3, 0.4, 1), s(0.6, 0.8, 2), tolerance = 1e-14)
  chk <- check_identification(dat, model = "spfa", verbose = FALSE)
  expect_true(is.na(chk$parameters$identified))
  expect_match(chk$parameters$reason, "report too few distinct times")
  got <- .sr_fit(dat, distribution = "lognormal")
  expect_true(is.na(got$fit$layout$identification$identified))
  expect_match(got$said, "report too few distinct times", all = FALSE)
  # Without a shape the two numbers give the location and the slope.
  got <- .sr_fit(dat, distribution = "exponential")
  expect_true(got$fit$layout$identification$identified)
})

test_that("one time a profile does not tell a slope from a shape coefficient", {
  got <- .sr_fit(.sr_censored_both_ways(), distribution = "weibull",
                 aux_regression = ~ x)
  expect_true(is.na(got$fit$shape_identification$identified))
  expect_match(got$said, "to settle its shape coefficient", all = FALSE)
  # A second time does.
  dat <- .sr_data(data.frame(x = rep(0:1, each = 12L),
                             lo = rep(c(NA, 1, NA, 2), 6L),
                             hi = rep(c(1, NA, 2, NA), 6L)))
  got <- .sr_fit(dat, distribution = "weibull", aux_regression = ~ x)
  expect_true(got$fit$shape_identification$identified)
  expect_true(got$fit$layout$identification$identified)
})

test_that("a flexible baseline absorbs a slope never seen over one piece", {
  # More reports a profile than the check reads first.
  half <- function(x) {
    data.frame(x = x, time = seq(0.2, 1.9, length.out = 60L) + 2 * x,
               status = rep(1:0, 30L), entry = 2 * x)
  }
  together <- function(x) {
    transform(half(x), time = seq(0.2, 3.9, length.out = 60L), entry = 0)
  }
  design <- function(rows) {
    a <- cbind(rbind(rows(0), rows(1)), trt = "A", study = "S1")
    a <- set_ipd(a, "trt", covariates = "x", family = "survival",
                 time = "time", status = "status", entry_time = "entry",
                 study = "study")
    b <- lapply(0:1, function(x) {
      d <- cbind(rows(x), trt = "B", study = paste0("T", x), x_mean = x)
      set_agd_surv(d, "trt", time = "time", status = "status",
                   entry_time = "entry", cov_means = "x_mean",
                   cov_types = "binary", study = "study")
    })
    suppressWarnings(suppressMessages(add_integration(
      combine_data(list(a), b), n_int = 4, verbose = FALSE,
      x = distr(qbern, prob = x_mean)
    )))
  }
  fit <- function(dat, ...) {
    .sr_fit(dat, aux_by = "none", intercepts = "treatment",
            knots = list(internal = 2, boundary = c(0, 4)), ...)$fit
  }
  apart <- fit(design(half), distribution = "pexp")
  expect_true(is.na(apart$layout$identification$identified))
  chk <- suppressWarnings(check_identification(apart, verbose = FALSE))
  expect_true(is.na(chk$parameters$identified))
  # The ridge: the slope against the weights of the two pieces.
  sd <- apart$stan_data
  x <- apart$data$ipd$data$x
  loglik <- function(mu, beta, w) {
    eta <- mu + beta * x
    sum(sd$ipd_status * (log(drop(sd$b_ipd %*% w)) + eta) -
          drop((sd$ib_ipd - sd$ib_ipd_delay) %*% w) * exp(eta))
  }
  expect_equal(loglik(log(2 / 3), log(3), c(3, 1) / 4),
               loglik(0, 0, c(1, 1) / 2), tolerance = 1e-12)
  # Profiles at risk over the same pieces, and a parametric shape, tell it.
  told <- fit(design(together), distribution = "pexp")
  expect_true(told$layout$identification$identified)
  reports <- .survival_distinct_reports(apart$data, apart$layout, "none")
  expect_lt(nrow(.fewer_reports(reports)$obs), nrow(reports$obs))
  parametric <- .sr_fit(design(half), distribution = "weibull",
                        aux_by = "none", intercepts = "treatment")$fit
  expect_true(parametric$layout$identification$identified)
})

test_that("the contributions are those of independent distribution functions", {
  times <- data.frame(.time = c(1, 2.2, 1, 1.4, 2.2),
                      .start_time = c(0, 0, 0, 1.1, 1.3),
                      .delay_time = c(0, 0.5, 0.5, 0, 0.5))
  status <- c(0, 1, 2, 3, 3)
  for (dist in c("exponential", "weibull", "gompertz", "exponential-aft",
                 "weibull-aft", "lognormal", "loglogistic", "gamma",
                 "gengamma")) {
    info <- .survival_distribution_info(dist)
    shapes <- c(0.3, -0.4)[seq_len(info$n_aux)]
    f <- .so_functions(dist, 0.2, shapes)
    entry <- f$surv(times$.delay_time)
    lik <- cbind(f$surv(times$.time), f$dens(times$.time),
                 entry - f$surv(times$.time),
                 f$surv(times$.start_time) - f$surv(times$.time))
    expect_equal(
      .survival_contribution(info$dist_code, times, status, rep(0.2, 5L),
                             matrix(shapes, 5L, info$n_aux, byrow = TRUE)),
      log(lik[cbind(1:5, status + 1)] / entry), tolerance = 1e-10,
      label = dist
    )
  }
})

test_that("no verdict of TRUE goes past the rank of the contributions", {
  skip_on_cran()
  dists <- c("exponential", "exponential-aft", "weibull", "gompertz",
             "weibull-aft", "lognormal", "loglogistic", "gamma", "gengamma",
             "pexp", "mspline")
  told <- character(0)
  for (i in 2012:2033) {
    dist <- dists[[i %% 11L + 1L]]
    info <- .survival_distribution_info(dist)
    dat <- .so_few_reports(.so_make_data(i), i)
    aux_by <- if (i %% 2L) ".trt" else "none"
    lay <- .layout_skeleton(
      dat, model = "relaxed",
      intercepts = if (i %% 3L) "treatment" else "study"
    )
    aux <- if (i %% 4L < 2L && !info$dist_code %in% c(1L, 4L)) "x1"
    knots <- if (info$kind == "flexible") {
      list(internal = 1.3, boundary = c(0, 2.5), degree = info$mspline_degree)
    }
    surv <- list(dist = info$dist_code, covariates = aux, bases = function() {
      rep(list(.build_mspline_basis(knots, knots$degree)),
          .survival_shape_groups(dat, lay, aux_by)$n)
    })
    reports <- .survival_reports_settle(dat, lay, aux_by, surv,
                                        .survival_baseline_kind(info))
    withr::with_seed(i, {
      oracle <- .so_any_oracle(dat, lay, aux_by, dist, aux, knots)
    })
    label <- paste(dist, i)
    rule <- vapply(seq_along(oracle$slope), reports$slope, logical(1))
    expect_identical(rule, oracle$slope == "TRUE", label = label)
    if (length(aux)) {
      expect_identical(reports$shape(1L), all(oracle$coef == "TRUE"),
                       label = label)
    }
    tab <- .identification_table(dat, lay, NULL, aux_by = aux_by,
                                 baseline = .survival_baseline_kind(info),
                                 surv = surv)$identified
    expect_true(all(oracle$slope[tab %in% TRUE] == "TRUE"), label = label)
    expect_true(all(oracle$slope[tab %in% FALSE] == "FALSE"), label = label)
    told <- c(told, oracle$slope)
  }
  # The designs hold every kind of slope.
  expect_true(all(c("TRUE", "FALSE", "shape", "late") %in% told))
})
