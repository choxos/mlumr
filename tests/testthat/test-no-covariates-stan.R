# Sampled fits with no covariates against exact posteriors and against
# naive(). Under a prior flat on the linear predictor the intercept of an
# arm has a posterior in closed form: a Beta on the risk (logit link), a
# Gamma on the rate (Poisson, and exponential survival times), a normal on
# the mean. The priors here are normal(0, 100), whose effect is far below
# the Monte Carlo error; the normal family is exact at any prior.

.nocov_stan_fit <- function(data, ...) {
  suppressWarnings(suppressMessages(mlumr(
    data, chains = 2, iter = 2500, warmup = 500, seed = 2026, refresh = 0,
    verbose = FALSE, ...
  )))
}

# Posterior means within four Monte Carlo standard errors of the exact ones,
# and SDs within 6% of them.
.expect_exact_posterior <- function(fit, variables, mean, sd, label) {
  draws <- as.matrix(fit$draws[variables])
  s <- fit$summary
  n_eff <- s$n_eff[match(variables, s$variable)]
  z <- (colMeans(draws) - mean) / (sd / sqrt(pmin(n_eff, nrow(draws))))
  ratio <- apply(draws, 2L, stats::sd) / sd
  expect_true(all(abs(z) < 4),
              label = paste(label, "z", paste(round(z, 2), collapse = " ")))
  expect_true(all(abs(ratio - 1) < 0.06),
              label = paste(label, "SD ratio",
                            paste(round(ratio, 3), collapse = " ")))
}

test_that("aggregate normal rows without covariates give the conjugate posterior", {
  skip_on_cran()
  skip_if_not_installed("rstan")
  dat <- .nocov_data("normal", "rows")
  y <- dat$agd$data$.y
  w <- 1 / dat$agd$data$.se^2
  # An informative prior, so that the prior is checked with the likelihood.
  prior <- prior_normal(0.5, 0.1)
  for (qr in c(FALSE, TRUE)) {
    fit <- .nocov_stan_fit(dat, prior_intercept = prior, qr = qr)
    v <- 1 / (w + 1 / 0.1^2)
    .expect_exact_posterior(fit, sprintf("mu[%d]", 1:4),
                            v * (w * y + 0.5 / 0.1^2), sqrt(v),
                            paste("study, qr", qr))
  }
  # One intercept per treatment pools its rows by their precision.
  fit <- .nocov_stan_fit(dat, prior_intercept = prior,
                         intercepts = "treatment")
  g <- c(1, 2, 2, 3)
  v <- 1 / (tapply(w, g, sum) + 1 / 0.1^2)
  .expect_exact_posterior(fit, sprintf("mu[%d]", 1:3),
                          as.vector(v * (tapply(w * y, g, sum) + 0.5 / 0.1^2)),
                          as.vector(sqrt(v)), "treatment")
})

test_that("arms without covariates give their exact posteriors, with patients or not", {
  skip_on_cran()
  skip_if_not_installed("rstan")
  flat <- prior_normal(0, 100)
  for (shape in c("patients", "rows")) {
    # Events, and patients or time at risk, of each arm.
    dat <- .nocov_data("binomial", shape)
    p <- dat$ipd$data
    r <- c(if (!is.null(p)) sum(p$.outcome), dat$agd$data$.r)
    n <- c(if (!is.null(p)) nrow(p), dat$agd$data$.n)
    fit <- .nocov_stan_fit(dat, prior_intercept = flat)
    .expect_exact_posterior(fit, sprintf("mu[%d]", 1:4),
                            digamma(r) - digamma(n - r),
                            sqrt(trigamma(r) + trigamma(n - r)),
                            paste("binomial", shape))

    dat <- .nocov_data("poisson", shape)
    p <- dat$ipd$data
    r <- c(if (!is.null(p)) sum(p$.outcome), dat$agd$data$.r)
    e <- c(if (!is.null(p)) sum(p$.exposure), dat$agd$data$.E)
    fit <- .nocov_stan_fit(dat, prior_intercept = flat)
    .expect_exact_posterior(fit, sprintf("mu[%d]", 1:4),
                            digamma(r) - log(e), sqrt(trigamma(r)),
                            paste("poisson", shape))

    dat <- .nocov_data("survival", shape)
    d <- rbind(dat$ipd$data[c(".arm", ".time", ".status")],
               dat$agd$pseudo_ipd[c(".arm", ".time", ".status")])
    r <- as.vector(tapply(d$.status, d$.arm, sum))
    e <- as.vector(tapply(d$.time, d$.arm, sum))
    fit <- .nocov_stan_fit(dat, prior_intercept = flat,
                           distribution = "exponential")
    .expect_exact_posterior(fit, sprintf("mu[%d]", 1:4),
                            digamma(r) - log(e), sqrt(trigamma(r)),
                            paste("exponential survival", shape))
  }
})

test_that("contrasts without covariates agree with naive() under flat priors", {
  skip_on_cran()
  skip_if_not_installed("rstan")
  flat <- prior_normal(0, 100)
  for (family in c("binomial", "normal", "poisson", "negbinomial")) {
    dat <- .nocov_data(family, "patients")
    crude <- suppressMessages(naive(dat))
    crude <- crude[crude$effect == c(binomial = "LOR", normal = "MD",
                                     poisson = "RR",
                                     negbinomial = "RR")[[family]], ]
    if (!family %in% c("binomial", "normal")) {
      crude$estimate <- log(crude$estimate)
    }
    fit <- .nocov_stan_fit(dat, prior_intercept = flat)
    mu <- as.matrix(fit$draws[sprintf("mu[%d]", 1:4)])
    a <- match(crude$study_a, fit$layout$mu$study)
    b <- match(crude$study_b, fit$layout$mu$study)
    d <- mu[, a] - mu[, b]
    z <- (colMeans(d) - crude$estimate) / crude$se
    ratio <- apply(d, 2L, stats::sd) / crude$se
    expect_true(all(abs(z) < 0.15),
                label = paste(family, paste(round(z, 3), collapse = " ")))
    expect_true(all(abs(ratio - 1) < 0.1),
                label = paste(family, paste(round(ratio, 3), collapse = " ")))
  }
})

test_that("ordered data without covariates give the maximum likelihood fit under flat priors", {
  skip_on_cran()
  skip_if_not_installed("rstan")
  for (shape in c("patients", "rows")) {
    dat <- .nocov_data("ordered", shape)
    counts <- rbind(if (shape == "patients") tabulate(dat$ipd$data$.outcome, 3L),
                    as.matrix(dat$agd$data[sprintf(".cat_%d", 1:3)]))
    # P(above low) = plogis(mu), P(high) = plogis(mu - exp(gap)).
    nll <- function(p) {
      above <- stats::plogis(p[1:4])
      high <- stats::plogis(p[1:4] - exp(p[[5L]]))
      -sum(counts * log(cbind(1 - above, above - high, high)))
    }
    ml <- stats::optim(rep(0, 5), nll, method = "BFGS", hessian = TRUE,
                       control = list(reltol = 1e-14))
    se <- sqrt(diag(solve(ml$hessian)))[1:4]
    fit <- .nocov_stan_fit(dat, prior_intercept = prior_normal(0, 100))
    mu <- as.matrix(fit$draws[sprintf("mu[%d]", 1:4)])
    z <- (colMeans(mu) - ml$par[1:4]) / se
    ratio <- apply(mu, 2L, stats::sd) / se
    expect_true(all(abs(z) < 0.15),
                label = paste(shape, paste(round(z, 3), collapse = " ")))
    expect_true(all(abs(ratio - 1) < 0.1),
                label = paste(shape, paste(round(ratio, 3), collapse = " ")))
  }
})

test_that("one patient and one prediction time reach the programs as arrays", {
  skip_on_cran()
  skip_if_not_installed("rstan")
  # rstan refuses a bare vector of length one for a declared array.
  run <- function(ipd, agd, ...) {
    fit <- suppressWarnings(suppressMessages(mlumr(
      combine_data(ipd, agd), engine = "rstan", chains = 1, iter = 40,
      warmup = 20, seed = 2026, refresh = 0, verbose = FALSE, ...
    )))
    nrow(fit$draws)
  }
  one <- data.frame(trt = "A", y = 1, E = 2)
  b <- data.frame(trt = "B", n = 10, r = 3, E = 20, m = 1, se = 0.5)
  expect_identical(run(set_ipd(one, "trt", "y"),
                       set_agd(b, "trt", outcome_n = "n", outcome_r = "r")),
                   20L)
  expect_identical(run(
    set_ipd(one, "trt", "y", family = "normal"),
    set_agd(b, "trt", family = "normal", outcome_mean = "m", outcome_se = "se")
  ), 20L)
  expect_identical(run(
    set_ipd(one, "trt", "y", family = "poisson", exposure = "E"),
    set_agd(b, "trt", family = "poisson", outcome_r = "r", outcome_E = "E")
  ), 20L)
  surv <- function(times, trt) {
    d <- data.frame(trt = trt, t = times, st = 1)
    if (trt == "A") {
      set_ipd(d, "trt", family = "survival", time = "t", status = "st")
    } else {
      set_agd_surv(d, "trt", time = "t", status = "st")
    }
  }
  expect_identical(run(surv(5, "A"), surv(c(4, 9, 10), "B"),
                       distribution = "exponential"), 20L)
  expect_identical(run(surv(c(5, 8, 12), "A"), surv(c(4, 9, 10), "B"),
                       distribution = "weibull", pred_times = 12), 20L)
})
