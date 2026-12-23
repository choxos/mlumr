# One compilation per file: the environment is built on the first call and
# reused by every test after it.
expose_family_numerical_functions <- local({
  cached <- NULL
  function() {
    if (!is.null(cached)) return(cached)
    stan_dir <- system.file("stan", package = "mlumr")
    skip_if(stan_dir == "", "installed Stan includes not found")
    code <- paste(
      "functions {",
      "#include include/numerical_functions.stan",
      "#include include/binary_functions.stan",
      "#include include/binomial2_functions.stan",
      "}",
      sep = "\n"
    )
    env <- new.env()
    suppressWarnings(
      rstan::expose_stan_functions(
        rstan::stanc(model_code = code, isystem = stan_dir,
                     allow_undefined = TRUE),
        env = env
      )
    )
    cached <<- env
    env
  }
})

test_that("binary log probabilities remain exact for extreme predictors", {
  skip_on_cran()
  env <- expose_family_numerical_functions()

  expect_equal(env$log_event_prob_binary(-20, 2L),
               pnorm(-20, log.p = TRUE), tolerance = 1e-12)
  expect_equal(env$log_event_prob_binary(-800, 3L), -800,
               tolerance = 1e-12)
  expect_equal(env$log_nonevent_prob_binary(10, 3L), -exp(10),
               tolerance = 1e-12)

  eta <- c(-1000, -750)
  expected <- max(eta) + log(sum(exp(eta - max(eta)))) - log(length(eta))
  expect_equal(env$log_mean_event_binary(eta, 1L), expected,
               tolerance = 1e-12)
  expect_equal(env$integrated_binomial_lpmf(1L, 1L, eta, 1L), expected,
               tolerance = 1e-12)
  expect_equal(env$integrated_binomial_lpmf(0L, 1L, rep(10, 2), 3L),
               -exp(10), tolerance = 1e-12)
})

test_that("log-scale mean and contrast helpers preserve finite results", {
  skip_on_cran()
  env <- expose_family_numerical_functions()

  x <- c(800, 799)
  expected_mean <- 800 + log((1 + exp(-1)) / 2)
  expect_equal(env$log_mean_exp_vec(x), expected_mean, tolerance = 1e-12)

  weights <- c(1, 3)
  expected_weighted <- 800 + log((1 + 3 * exp(-1)) / 4)
  expect_equal(env$log_weighted_mean_exp_vec(x, weights), expected_weighted,
               tolerance = 1e-12)

  expected_difference <- exp(710 + log1p(-exp(709.999 - 710)))
  expect_true(is.finite(expected_difference))
  expect_equal(env$exp_difference(710, 709.999), expected_difference,
               tolerance = 1e-11)
  expect_equal(env$exp_difference(710, 710), 0)
})

test_that("R log-scale helpers preserve extreme marginal contrasts", {
  expect_equal(
    mlumr:::.weighted_log_mean_exp(c(800, 799), c(1e308, 1e308)),
    800 + log((1 + exp(-1)) / 2),
    tolerance = 1e-12
  )
  expect_equal(mlumr:::.normalize_weights(c(1e308, 1e308)), c(0.5, 0.5))

  low <- mlumr:::.binary_log_probs(c(-750, -751), "logit")
  expect_equal(exp(low$event[1] - low$event[2]), exp(1), tolerance = 1e-12)
  expect_identical(mlumr:::.stc_hypot(Inf, 1), Inf)
})

test_that("the two-parameter binomial is the binomial when the probabilities do not spread", {
  skip_on_cran()
  env <- expose_family_numerical_functions()
  inv <- list(stats::plogis, stats::pnorm, function(e) -expm1(-exp(e)))
  for (link in 1:3) {
    for (eta in c(-2.5, -0.3, 0.8)) {
      p <- inv[[link]](eta)
      # With one probability the row is the binomial of size n exactly, so
      # r = n has its binomial density too.
      for (rn in list(c(0L, 40L), c(13L, 40L), c(39L, 40L), c(0L, 1L),
                      c(40L, 40L), c(1L, 1L))) {
        got <- env$integrated_binomial2_lpmf(rn[1L], rn[2L], rep(eta, 8L),
                                             link)
        expect_equal(got, stats::dbinom(rn[1L], rn[2L], p, log = TRUE),
                     tolerance = 1e-10)
      }
    }
  }

  # With spread: the binomial of real size n * mean(p)^2 / mean(p^2) and
  # probability mean(p^2) / mean(p), which has the mean and the variance of
  # the events.
  eta <- c(-2, -1.2, -0.4, 0.1, 0.9)
  for (link in 1:3) {
    p <- inv[[link]](eta)
    n_star <- 50 * mean(p)^2 / mean(p^2)
    p_star <- mean(p^2) / mean(p)
    expect_equal(n_star * p_star, 50 * mean(p), tolerance = 1e-12)
    expect_equal(n_star * p_star * (1 - p_star), 50 * mean(p * (1 - p)),
                 tolerance = 1e-12)
    r <- 12L
    expect_equal(env$integrated_binomial2_lpmf(r, 50L, eta, link),
                 lgamma(n_star + 1) - lgamma(r + 1) - lgamma(n_star - r + 1) +
                   r * log(p_star) + (n_star - r) * log1p(-p_star),
                 tolerance = 1e-10)
    # More events than the size: no density.
    expect_identical(env$integrated_binomial2_lpmf(50L, 50L, eta, link), -Inf)
  }
})

test_that("the two-parameter binomial takes an exact n* = r and rare risks", {
  skip_on_cran()
  env <- expose_family_numerical_functions()
  # n* = r exactly, computed a few units in the last place below r: the
  # value r log(p*), not a rejection.
  expect_equal(env$integrated_binomial2_lpmf(4L, 5L,
                                             stats::qlogis(c(1, 3) / 128),
                                             1L),
               -15.74295813, tolerance = 1e-9)
  expect_equal(env$integrated_binomial2_lpmf(4L, 5L,
                                             stats::qlogis(c(1, 3) / 64), 1L),
               -12.97036941, tolerance = 1e-9)
  expect_equal(env$integrated_binomial2_lpmf(5L, 10L, c(-Inf, 0), 1L),
               5 * log(0.5), tolerance = 1e-12)
  # At rare equal risks the general expression meets the equal-risk value,
  # n log(1 - plogis(-34)).
  tied <- 1e9 * stats::plogis(34, log.p = TRUE)
  for (h in c(-1e-8, 0, 1e-8)) {
    expect_equal(env$integrated_binomial2_lpmf(0L, 1000000000L,
                                               c(-34, -34 + h), 1L),
                 tied, tolerance = 1e-7, label = h)
  }
  # Every probability 1 among 65536 points: r N and n j are compared in
  # reals, past the range of an int.
  expect_identical(env$integrated_binomial2_lpmf(1L, 65537L,
                                                 rep(Inf, 65536L), 1L), -Inf)
})

test_that("the two-parameter binomial allows only the rounding of n*", {
  skip_on_cran()
  env <- expose_family_numerical_functions()
  # n* short of r by 0.03125 events, a relative 3.2e-11: a real shortfall,
  # refused. A relative 1e-10 let it through with log weight +2.46.
  eta <- c(-100, rep(100, 31))
  p <- stats::plogis(eta)
  expect_lt(1000000001 * mean(p)^2 / mean(p^2), 968750001 - 0.03)
  expect_identical(env$integrated_binomial2_lpmf(968750001L, 1000000001L,
                                                 eta, 1L), -Inf)
  # r = n with a spread of the probabilities at rounding level, all of
  # them 1 in double precision: equal points, not a rejection.
  eta <- c(40, 41)
  expect_equal(env$integrated_binomial2_lpmf(10L, 10L, eta, 1L) /
                 (10 * mean(stats::plogis(eta, log.p = TRUE))), 1,
               tolerance = 1e-12)
  # The sizes enter lgamma() as reals: n + 1 overflows an int.
  n <- .Machine$integer.max
  expect_equal(env$integrated_binomial2_lpmf(0L, n, rep(-30, 4L), 1L),
               n * stats::plogis(30, log.p = TRUE), tolerance = 1e-12)
  expect_equal(env$integrated_binomial2_lpmf(n, n, rep(30, 4L), 1L),
               n * stats::plogis(30, log.p = TRUE), tolerance = 1e-12)
})

test_that("the two-parameter binomial reads a row inside the allowance at n* = r", {
  skip_on_cran()
  env <- expose_family_numerical_functions()
  # 32 points repeated 2,048 times: the allowance now holds the
  # 0.03125-event shortfall, and the general expression gave +2.458544.
  got <- env$integrated_binomial2_lpmf(968750001L, 1000000001L,
                                       rep(c(-100, rep(100, 31)), 2048L), 1L)
  expect_true(is.finite(got))
  expect_lte(got, 0)
  # A shortfall of one event at N = 2^20 was the pole of lgamma(n* - r + 1);
  # finite on both sides of a perturbation of a quarter of the points.
  N <- 2^20
  eta <- c(rep(-800, N / 4), rep(0, 3 * N / 4))
  expect_true(is.finite(env$integrated_binomial2_lpmf(1500000001L,
                                                      2000000000L, eta, 1L)))
  eta[(N / 4 + 1):(N / 2)] <- 4e-5
  expect_true(is.finite(env$integrated_binomial2_lpmf(1500000001L,
                                                      2000000000L, eta, 1L)))
})

test_that("the plain binomial row takes its sizes in reals", {
  skip_on_cran()
  env <- expose_family_numerical_functions()
  # n + 1 overflows an int at n = 2147483647. Even risks, since the plain
  # row's log mean loses the digits of a rare risk.
  n <- .Machine$integer.max
  expect_equal(env$integrated_binomial_lpmf(0L, n, rep(0, 4L), 1L),
               -n * log(2), tolerance = 1e-12)
})

test_that("the two-parameter binomial takes its endpoints exactly", {
  skip_on_cran()
  env <- expose_family_numerical_functions()
  # An infinite predictor gives an event probability of exactly 0 or 1
  # under every link. Before these were taken exactly, every case below was
  # NaN. With every probability 0 or 1, j of them 1 among N points, the
  # count is n j / N for certain.
  for (link in 1:3) {
    expect_identical(env$integrated_binomial2_lpmf(0L, 2L, c(-Inf, -Inf),
                                                   link), 0)
    expect_identical(env$integrated_binomial2_lpmf(1L, 2L, c(-Inf, -Inf),
                                                   link), -Inf)
    expect_identical(env$integrated_binomial2_lpmf(1L, 2L, c(-Inf, Inf),
                                                   link), 0)
    expect_identical(env$integrated_binomial2_lpmf(1L, 3L, c(-Inf, Inf),
                                                   link), -Inf)
    expect_identical(env$integrated_binomial2_lpmf(2L, 2L, c(Inf, Inf),
                                                   link), 0)
    # Every event with probabilities that differ: no density.
    expect_identical(env$integrated_binomial2_lpmf(10L, 10L,
                                                   c(-1.5, 0.2, 1.1), link),
                     -Inf)
  }
  # A row of one probability has size n exactly, so r = n never rounds
  # below it.
  for (eta in seq(-3, 3, by = 0.25)) {
    expect_equal(env$integrated_binomial2_lpmf(40L, 40L, rep(eta, 5L), 1L),
                 40 * stats::plogis(eta, log.p = TRUE), tolerance = 1e-12)
  }
})

test_that("a certain cloglog event has a finite gradient", {
  skip_on_cran()
  # A patient, and an aggregate row of 3 events in 10 at the predictors 0
  # and `far`, whose rate exp(far) overflows past 709.78. The derivatives are
  # those at a predictor of 100, where the event is as certain.
  at <- function(ipd_x, agd_x) {
    ipd <- set_ipd(data.frame(trt = "A", y = c(0, 1, 1), x = c(0, 1, ipd_x)),
                   "trt", "y", "x")
    agd <- set_agd(data.frame(trt = "B", n = 10, r = 3, x_mean = agd_x / 2,
                              x_sd = agd_x / 2),
                   "trt", outcome_n = "n", outcome_r = "r",
                   cov_means = "x_mean", cov_sds = "x_sd")
    q2 <- function(p, top) ifelse(p < 0.5, 0, top)
    dat <- suppressWarnings(add_integration(
      combine_data(ipd, agd), n_int = 2L, verbose = FALSE,
      x = distr(q2, top = 2 * x_mean)
    ))
    env <- new.env()
    local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                          .package = "mlumr")
    suppressWarnings(.several_fit(dat, link = "cloglog", center = FALSE,
                                  prior_beta = prior_normal(0, 1000)))
    fit <- suppressWarnings(rstan::sampling(
      stanmodels$mlumr_binary, data = env$stan_data, chains = 1, iter = 1,
      algorithm = "Fixed_param", refresh = 0, seed = 2026
    ))
    as.vector(rstan::grad_log_prob(fit, c(0, 0, 1)))
  }
  ref <- at(100, 100)
  expect_equal(at(710, 100), ref, tolerance = 1e-12)
  expect_equal(at(100, 712), ref, tolerance = 1e-12)
})
