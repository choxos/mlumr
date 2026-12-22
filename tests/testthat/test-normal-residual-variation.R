# A normal fit whose covariates reproduce the outcome exactly has an improper
# posterior for the residual SD, and the sampler does not report it.

# The fields of the Stan data the check reads, for one patient-level arm with
# one covariate and proper normal priors.
.normal_stub <- function(y, x, sigma = "normal", intercept = "normal") {
  list(y_ipd = y, X_ipd = cbind(x), X_int = array(0, c(0, 1, 1)), n_cov = 1L,
       n_mu = 1L, n_slope = 1L, n_slope_par = 1L, slope_map = matrix(1L),
       slope_of_mu = 1L, mu_ipd = rep(1L, length(y)), mu_agd = integer(),
       prior_sigma_dist = .prior_dist_codes[[sigma]],
       prior_intercept_dist = .prior_dist_codes[[intercept]],
       prior_slope_dist = 0L, prior_intercept_df = 1, prior_slope_df = 1)
}

test_that("an exactly fitting design is refused at any outcome scale", {
  for (scale in c(1e-6, 1, 1e6)) {
    d <- .normal_stub(c(0, 0, 1, 1) * scale, c(-0.5, -0.5, 0.5, 0.5))
    expect_error(mlumr:::.check_normal_residual_variation(d), "improper")
  }
  # An exact fit with a large offset is still an exact fit.
  offset <- .normal_stub(1e15 + 3 * (0:49), 0:49)
  expect_error(mlumr:::.check_normal_residual_variation(offset), "improper")
})

test_that("a constant outcome is refused and a saturated design warns", {
  flat <- .normal_stub(rep(2, 5), c(1, 2, 3, 4, 5))
  expect_error(mlumr:::.check_normal_residual_variation(flat), "constant")
  saturated <- .normal_stub(c(1, 3), c(0, 1))
  expect_warning(mlumr:::.check_normal_residual_variation(saturated),
                 "as many free columns as rows")
})

test_that("ordinary data passes silently at any scale", {
  set.seed(2026)
  x <- rnorm(100)
  y <- 1 + 0.5 * x + rnorm(100)
  for (scale in c(1e-6, 1, 1e6)) {
    d <- .normal_stub(y * scale, x)
    expect_silent(mlumr:::.check_normal_residual_variation(d))
  }
})

test_that("a log link is judged on log(y) when every outcome is positive", {
  x <- c(-1, 0, 1, 2)
  d <- .normal_stub(exp(0.5 + x), x)
  expect_silent(mlumr:::.check_normal_residual_variation(d, "identity"))
  expect_error(mlumr:::.check_normal_residual_variation(d, "log"), "improper")
  # A negative outcome is at a distance from every fitted mean.
  negative <- .normal_stub(c(-1, 0, 1, 2), x)
  expect_silent(mlumr:::.check_normal_residual_variation(negative, "log"))
})

test_that("mlumr() refuses before it reaches the engine", {
  local_mocked_bindings(
    .mlumr_fit_backend = function(...) stop("engine reached"),
    .package = "mlumr"
  )
  make_data <- function(y) {
    ipd <- set_ipd(data.frame(trt = "A", y = y, x = c(-0.5, -0.5, 0.5, 0.5)),
                   "trt", "y", "x", family = "normal")
    agd <- set_agd(data.frame(trt = "B", n_total = 100, y_mean = 0.4,
                              y_se = 0.1, x_mean = 0.1, x_sd = 0.5),
                   "trt", family = "normal", outcome_n = "n_total",
                   outcome_mean = "y_mean", outcome_se = "y_se",
                   cov_means = "x_mean", cov_sds = "x_sd")
    suppressWarnings(
      add_integration(combine_data(ipd, agd), n_int = 32,
                      x = distr(qnorm, mean = x_mean, sd = x_sd))
    )
  }
  expect_error(suppressWarnings(mlumr(make_data(c(0, 0, 1, 1)))), "improper")
  set.seed(2026)
  expect_error(suppressWarnings(mlumr(make_data(rnorm(4)))), "engine reached")
})

.capture_normal <- function(ipd, ..., covariates = NULL, agd_trt = "B") {
  local_mocked_bindings(
    .mlumr_fit_backend = function(...) stop("engine reached"),
    .package = "mlumr"
  )
  one <- function(d) {
    set_ipd(d, "trt", "y", covariates, family = "normal", study = "study")
  }
  agd <- data.frame(study = "S9", trt = agd_trt, n = 40, y = 0.5, se = 0.1,
                    x_mean = 0, x_sd = 1)
  covs <- if (length(covariates)) list(cov_means = "x_mean", cov_sds = "x_sd")
  agd <- do.call(set_agd, c(list(
    agd, "trt", family = "normal", outcome_n = "n", outcome_mean = "y",
    outcome_se = "se", study = "study"
  ), covs))
  dat <- combine_data(lapply(split(ipd, ipd$study), one), agd)
  points <- if (length(covariates)) {
    list(n_int = 32L, x = distr(qnorm, mean = x_mean, sd = x_sd))
  }
  dat <- do.call(add_integration, c(list(dat, verbose = FALSE), points))
  mlumr(dat, ..., verbose = FALSE)
}

test_that("a log-normal residual SD prior keeps an exact fit proper", {
  exact <- data.frame(study = "S1", trt = "A", y = 1:3, x = 0:2)
  constant <- transform(exact, y = 2)
  ln <- prior_lognormal(0, 1)
  for (case in list(list(exact, "covariates fit the outcome exactly"),
                    list(constant, "outcome is constant"))) {
    expect_warning(
      expect_error(.capture_normal(case[[1L]], covariates = "x",
                                   prior_sigma = ln), "engine reached"),
      paste0(case[[2L]], ".*alone set the residual SD")
    )
    # The log Student t has no negative moment.
    expect_error(.capture_normal(case[[1L]], covariates = "x",
                                 prior_sigma = prior_log_student_t(5, 0, 1)),
                 "improper")
  }
})

test_that("zeros under the log link are judged by the tails of the priors", {
  zeros <- data.frame(study = "S1", trt = "A", y = c(0, 0))
  fit <- function(d, ...) .capture_normal(d, link = "log", ...)
  expect_error(fit(zeros, prior_intercept = prior_cauchy(0, 1)), "improper")
  expect_warning(expect_error(fit(zeros), "engine reached"),
                 "alone set the residual SD")
  # One zero alone leaves a power of 1 / |log(sigma)| that integrates for
  # more than one degree of freedom.
  expect_error(fit(zeros[1, ], prior_intercept = prior_cauchy(0, 1)),
               "improper")
  expect_warning(
    expect_error(fit(zeros[1, ], prior_intercept = prior_student_t(2, 0, 1)),
                 "engine reached"), "alone set the residual SD"
  )
  # Ordinary counts of zeros, or a negative outcome, leave residuals.
  for (y in list(c(0, 0, 1, 2), c(0, 0, -1))) {
    expect_no_warning(expect_error(
      fit(data.frame(study = "S1", trt = "A", y = y),
          prior_intercept = prior_cauchy(0, 1)), "engine reached"
    ), message = "residual SD")
  }
  # The zeros at x = 1 and 2 need the slope, whose prior is normal; the
  # positive outcomes at x = 0 hold the intercept.
  slope <- .normal_stub(c(0, 0, 0, 2, 2), c(1, 2, 2, 0, 0),
                        intercept = "student_t")
  expect_warning(mlumr:::.check_normal_residual_variation(slope, "log"),
                 "alone set")
  slope$prior_slope_dist <- 1L
  for (intercept in 1:0) {
    slope$prior_intercept_dist <- intercept
    expect_error(mlumr:::.check_normal_residual_variation(slope, "log"),
                 "improper")
  }
  # A shared slope that falls would send the mean of an aggregate arm with
  # points on both sides of zero to infinity, but not that of one with none.
  slope$n_mu <- slope$mu_agd <- 2L
  slope$slope_of_mu <- c(1L, 1L)
  slope$X_int <- array(c(0, 1), c(1, 2, 1))
  expect_error(mlumr:::.check_normal_residual_variation(slope, "log"),
               "improper")
  slope$X_int <- array(c(-1, 1), c(1, 2, 1))
  expect_warning(mlumr:::.check_normal_residual_variation(slope, "log"),
                 class = "mlumr_posterior_not_established")
  # Zeros on both sides of a positive outcome cannot all fall.
  between <- .normal_stub(c(0, 0, 2, 2), c(-1, 1, 0, 0),
                          intercept = "student_t")
  expect_silent(mlumr:::.check_normal_residual_variation(between, "log"))
})

test_that("the residual and between-study SDs cannot vanish together", {
  d <- data.frame(study = c("S1", "S2", "S3", "S4"),
                  trt = c("A", "A", "B", "B"), y = c(0, 0, 1, 1))
  fit <- function(d, ..., prior_het = prior_normal(0, 1)) {
    suppressWarnings(.capture_normal(d, agd_trt = "C", model = "spfa",
                                     intercepts = "hierarchical",
                                     prior_het = prior_het, ...))
  }
  expect_error(fit(d), "tau.*go to zero together")
  # One patient beyond the rank is not enough for two scales.
  expect_error(fit(d[1:3, ]), "engine reached")
  expect_error(fit(transform(d, y = c(0, 0.1, 1, 1))), "engine reached")
  # It is for two log Student t priors, or for one of them without a mean.
  log_t <- function(df) prior_log_student_t(df, 0, 1)
  expect_error(fit(d[1:3, ], prior_het = log_t(1)), "go to zero together")
  expect_error(fit(d[1:3, ], prior_het = log_t(5)), "engine reached")
  expect_error(fit(d[1:3, ], prior_het = log_t(5), prior_sigma = log_t(5)),
               "go to zero together")
  expect_error(fit(d, prior_het = log_t(5)), "go to zero together")
  # Either log-normal prior keeps the pair away from the origin.
  ln <- prior_lognormal(0, 1)
  expect_error(fit(d, prior_het = ln), "engine reached")
  expect_error(fit(d, prior_sigma = ln), "engine reached")
  # A log-normal between-study prior does not bound the residual SD.
  twice <- rbind(d, d)
  expect_error(fit(twice, prior_het = ln), "improper")
})
