# `optimization` reaches the survival models as the data flag `reuse_arm_eta`
# (and as aggregated comparator rows, tested in test-tieagg-fit.R), travels
# with the fit, and is replayed by prior_sensitivity(). The numerical
# equivalence of the two settings is tested natively by
# tests/parity/reuse-parity-gate.R, which runs every case under both.
# Because the settings are equivalent by design, no test of values here can
# show that a program reads the flag; tests/repo/test-survival-reuse-contract.R
# does, by resolving each program's flag branches and comparing the result with
# the frozen baseline and with the baseline plus the reuse.

.captured_stan_data <- function(dat, ...) {
  local_mocked_bindings(
    .mlumr_fit_backend = function(engine, model_name, stan_data, ...) {
      stop(structure(class = c("captured_stan_data", "condition"),
                     list(message = "captured", call = NULL,
                          stan_data = stan_data)))
    },
    .package = "mlumr"
  )
  res <- tryCatch(
    suppressWarnings(mlumr(dat, ..., chains = 1, iter = 2, warmup = 1,
                           refresh = 0, verbose = FALSE, seed = 2026)),
    captured_stan_data = function(cond) cond
  )
  expect_s3_class(res, "captured_stan_data")
  res$stan_data
}

test_that("survival fits pass the flag the argument sets", {
  dat <- sim_survival_data(n_ipd = 40, n_agd = 50, n_int = 8)
  for (distribution in c("weibull", "mspline")) {
    on <- .captured_stan_data(dat, distribution = distribution)
    off <- .captured_stan_data(dat, distribution = distribution,
                               optimization = "none")
    expect_identical(on$reuse_arm_eta, 1L, info = distribution)
    expect_identical(off$reuse_arm_eta, 0L, info = distribution)
    # These data hold no ties, so nothing else depends on the setting.
    on$reuse_arm_eta <- off$reuse_arm_eta <- NULL
    expect_identical(on, off, info = distribution)
    flag <- function(optimization) {
      .captured_stan_data(dat, distribution = distribution,
                          optimization = optimization)$reuse_arm_eta
    }
    expect_identical(flag("reuse"), 1L, info = distribution)
    expect_identical(flag("tieagg"), 0L, info = distribution)
    # A logical keeps its 0.2.1 meaning.
    expect_identical(flag(TRUE), 1L, info = distribution)
    expect_identical(flag(FALSE), 0L, info = distribution)
  }
})

test_that("a logical is read as in 0.2.1", {
  expect_identical(.resolve_optimization(TRUE), "reuse")
  expect_identical(.resolve_optimization(FALSE), "none")
  for (value in c("all", "reuse", "tieagg", "none")) {
    expect_identical(.resolve_optimization(value), value)
  }
  expect_identical(formals(mlumr)$optimization, "all")
})

test_that("other families get no flag", {
  ipd <- set_ipd(data.frame(trt = "A", y = c(0, 1, 1, 0, 1, 0),
                            x = c(-1, 0.2, 0.5, -0.3, 1.1, 0.4)),
                 "trt", "y", "x", family = "binomial")
  agd <- set_agd(data.frame(trt = "B", n = 100, r = 40, x_mean = 0.1,
                            x_sd = 0.8),
                 "trt", outcome_n = "n", outcome_r = "r",
                 cov_means = "x_mean", cov_sds = "x_sd", family = "binomial")
  dat <- suppressWarnings(add_integration(
    combine_data(ipd, agd), n_int = 8,
    x = distr(qnorm, mean = x_mean, sd = x_sd), verbose = FALSE))
  sd <- .captured_stan_data(dat, optimization = FALSE)
  expect_false("reuse_arm_eta" %in% names(sd))
})

test_that("optimization must be one of its four values or a logical", {
  dat <- sim_survival_data(n_ipd = 40, n_agd = 50, n_int = 8)
  for (bad in list(NA, "yes", c(TRUE, FALSE), 1, NULL, NA_character_,
                   c("all", "none"), "ALL")) {
    expect_error(mlumr(dat, optimization = bad, seed = 2026, verbose = FALSE),
                 "`optimization` must be one of \"all\", \"reuse\"",
                 fixed = TRUE)
  }
})

test_that("prior_sensitivity() replays the setting, and older fits the old computation", {
  mk <- function(controls) {
    structure(
      list(family = "survival", model = "spfa", link = "log",
           engine = "rstan", data = list(covariates = "age"),
           distribution = "weibull",
           sampling_args = list(chains = 2, iter = 600, warmup = 300),
           model_controls = controls,
           surv_controls = list(aux_by = ".study", n_knots = 7L,
                                mspline_degree = NA_integer_),
           priors = list(intercept = prior_normal(0, 10),
                         beta = prior_normal(0, 2.5))),
      class = "mlumr_fit"
    )
  }
  replay <- function(controls) {
    mlumr:::.prior_sensitivity_args(mk(controls), prior_normal(0, 1),
                                    FALSE)$optimization
  }
  for (value in c("all", "reuse", "tieagg", "none")) {
    expect_identical(
      replay(list(center = TRUE, qr = FALSE, optimization = value)), value)
  }
  # A 0.2.1 fit records a logical: reuse alone, or nothing.
  expect_identical(
    replay(list(center = TRUE, qr = FALSE, optimization = TRUE)), "reuse")
  expect_identical(
    replay(list(center = TRUE, qr = FALSE, optimization = FALSE)), "none")
  # A fit made before the argument existed used no optimization.
  expect_identical(replay(list(center = TRUE, qr = FALSE)), "none")
  expect_error(prior_sensitivity(mk(list()), optimization = "all"),
               "cannot override", fixed = TRUE)
})

# The package's own compiled models (the rstan path every CRAN user takes): one
# log density and one gradient under both settings, at the same points.
test_that("both settings give one log density through the package's models", {
  skip_on_cran()
  dat <- sim_survival_data(n_ipd = 60, n_agd = 80, n_int = 16)
  for (distribution in c("weibull", "mspline")) {
    for (model in c("spfa", "relaxed")) {
      info <- paste(distribution, model)
      fit_with <- function(optimization) {
        suppressWarnings(fit_survival_test(
          dat, model = model, distribution = distribution, chains = 1,
          iter = 40, warmup = 20, engine = "rstan", verbose = FALSE,
          optimization = optimization))
      }
      on <- fit_with("reuse")
      off <- fit_with("none")
      expect_identical(on$model_controls$optimization, "reuse", info = info)
      expect_identical(off$model_controls$optimization, "none", info = info)
      np <- rstan::get_num_upars(on$stanfit)
      u <- withr::with_seed(2026, matrix(stats::rnorm(3 * np, sd = 0.3), 3))
      for (k in seq_len(nrow(u))) {
        expect_equal(rstan::log_prob(off$stanfit, u[k, ]),
                     rstan::log_prob(on$stanfit, u[k, ]),
                     tolerance = 1e-10, info = info)
        expect_equal(rstan::grad_log_prob(off$stanfit, u[k, ]),
                     rstan::grad_log_prob(on$stanfit, u[k, ]),
                     tolerance = 1e-8, info = info)
      }
    }
  }
})

test_that("CmdStan reads the flag under both settings", {
  skip_on_cran()
  skip_if_not(cmdstan_is_usable(), "CmdStan is not usable")
  dat <- sim_survival_data(n_ipd = 60, n_agd = 80, n_int = 16)
  fits <- lapply(c("reuse", "none"), function(optimization) {
    suppressWarnings(fit_survival_test(
      dat, chains = 1, iter = 200, warmup = 100, engine = "cmdstanr",
      verbose = FALSE, optimization = optimization))
  })
  # The data file CmdStan read carries the flag each setting dispatches.
  sent <- vapply(fits, cmdstan_data_int, integer(1), name = "reuse_arm_eta")
  expect_identical(sent, c(1L, 0L))
  means <- vapply(fits, function(f) {
    f$summary$mean[f$summary$variable == "rmst_diff_comparator"]
  }, numeric(1))
  sds <- vapply(fits, function(f) {
    f$summary$sd[f$summary$variable == "rmst_diff_comparator"]
  }, numeric(1))
  expect_true(all(is.finite(means)))
  # One seed and one model: the draws may coincide, and at most drift apart.
  expect_lt(abs(diff(means)), 0.5 * max(sds))
})
