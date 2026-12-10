# The covariate center: with `center = TRUE` the pooled mean weighted by the
# population each row represents, person-time on both sides for the count
# families; with a numeric `center` the profile given. The backend is
# replaced, so no sampler runs.

# The Stan data mlumr() sends, captured before any sampling.
.cc_stan_data <- function(dat, ...) {
  local_mocked_bindings(
    .mlumr_fit_backend = function(engine, model_name, stan_data, ...) {
      stop(structure(class = c("cc_stan_data", "condition"),
                     list(message = "captured", call = NULL,
                          stan_data = stan_data)))
    },
    .package = "mlumr"
  )
  res <- tryCatch(
    suppressWarnings(mlumr(dat, ..., chains = 1, iter = 2, warmup = 1,
                           refresh = 0, verbose = FALSE, seed = 2026)),
    cc_stan_data = function(cond) cond
  )
  expect_s3_class(res, "cc_stan_data")
  res$stan_data
}

.cc_center <- function(dat, ...) unname(.cc_stan_data(dat, ...)$cov_center)

# Two-treatment count data: patients with ages `age` and exposures `E`, an
# aggregate source with one row per element of `agd_mean`. Exposures are
# multiplied by `scale` (12 turns years into months).
.cc_count_data <- function(family = "poisson", age, E, agd_mean, agd_E,
                           scale = 1) {
  n <- length(age)
  ipd <- data.frame(trt = "A", age = age, t = E * scale,
                    y = rep(0:3, length.out = n))
  agd <- data.frame(trt = "B", age_mean = agd_mean, age_sd = 5,
                    E = agd_E * scale, n = 60L, r = 25L)
  i <- set_ipd(ipd, "trt", "y", "age", family = family, exposure = "t")
  a <- set_agd(agd, "trt", family = family, outcome_r = "r", outcome_E = "E",
               outcome_n = "n", cov_means = "age_mean", cov_sds = "age_sd")
  add_integration(combine_data(i, a), n_int = 32L, verbose = FALSE,
                  age = distr(qnorm, mean = age_mean, sd = age_sd))
}

test_that("a count center does not depend on the unit of time", {
  age <- rep(c(42, 55, 61, 48), 30)
  E <- rep(c(0.5, 1, 2, 1.5), 30)
  for (family in c("poisson", "negbinomial")) {
    years <- .cc_count_data(family, age, E, agd_mean = 66, agd_E = 150)
    months <- .cc_count_data(family, age, E, agd_mean = 66, agd_E = 150,
                             scale = 12)
    hand <- (sum(age * E) + 66 * 150) / (sum(E) + 150)
    expect_equal(.cc_center(years), hand, tolerance = 1e-12, label = family)
    expect_equal(.cc_center(months), .cc_center(years), tolerance = 1e-10,
                 label = family)
  }
})

test_that("120 patients aged 50 and 120 aged 70, one year each, center at 60", {
  age <- rep(c(49, 51), 60)
  for (family in c("poisson", "negbinomial")) {
    for (scale in c(1, 12)) {
      dat <- .cc_count_data(family, age, rep(1, 120), agd_mean = 70,
                            agd_E = 120, scale = scale)
      expect_identical(.cc_center(dat), 60,
                       label = paste(family, "scale", scale))
    }
  }
})

test_that("patients count by their exposure", {
  # Ages 40 and 60 with exposures 0.5 and 1.5: the patients' side averages
  # 55, not 50, so with an aggregate mean of 55 the center is 55.
  age <- rep(c(40, 60), 10)
  E <- rep(c(0.5, 1.5), 10)
  for (family in c("poisson", "negbinomial")) {
    dat <- .cc_count_data(family, age, E, agd_mean = 55, agd_E = 30)
    expect_equal(.cc_center(dat), 55, tolerance = 1e-12, label = family)
  }
})

test_that("splitting an aggregate row by person-time leaves the center alone", {
  age <- rep(c(40, 60), 10)
  E <- rep(c(0.5, 1.5), 10)
  # 70 over 120 person-years, or 65 over 40 and 72.5 over 80.
  whole <- .cc_count_data("poisson", age, E, agd_mean = 70, agd_E = 120)
  split <- .cc_count_data("poisson", age, E, agd_mean = c(65, 72.5),
                          agd_E = c(40, 80))
  hand <- (sum(age * E) + 70 * 120) / (sum(E) + 120)
  expect_equal(.cc_center(whole), hand, tolerance = 1e-12)
  expect_equal(.cc_center(split), hand, tolerance = 1e-12)
})

# Several treatments: two patient-level studies and two aggregate ones.
.cc_network <- function(family = "poisson", scale = 1) {
  ipd <- function(trt, study, n, shift, E) {
    i <- seq_len(n)
    df <- data.frame(trt = trt, study = study,
                     y = rep(c(0, 1, 3, 2, 1), length.out = n),
                     x1 = round(shift + sin(1.7 * i) * 1.2, 2),
                     x2 = rep(c(0, 1, 1, 0, 0, 1, 0), length.out = n),
                     E = rep(E, length.out = n) * scale)
    set_ipd(df, "trt", "y", c("x1", "x2"), family = family, study = "study",
            exposure = "E")
  }
  agd <- function(trt, study, x1, x2, E) {
    df <- data.frame(trt = trt, study = study, n = 40, r = 25, E = E * scale,
                     x1_mean = x1, x1_sd = 1, x2_mean = x2)
    set_agd(df, "trt", family = family, outcome_n = "n", outcome_r = "r",
            outcome_E = "E", cov_means = c("x1_mean", "x2_mean"),
            cov_sds = c("x1_sd", NA), study = "study")
  }
  dat <- combine_data(
    ipd = list(ipd("A", "S1", 30, 0, c(0.5, 1, 2)),
               ipd("B", "S2", 20, 0.3, c(1.5, 0.8))),
    agd = list(agd("C", "S3", c(-0.6, 0.4, 0.9), c(0.2, 0.7, 0.4),
                   c(30, 45, 25)),
               agd("B", "S4", 0.1, 0.5, 90))
  )
  add_integration(dat, n_int = 64L, verbose = FALSE,
                  x1 = distr(qnorm, mean = x1_mean, sd = x1_sd),
                  x2 = distr(qbern, prob = x2_mean))
}

test_that("a count center with several treatments is person-time weighted", {
  for (family in c("poisson", "negbinomial")) {
    years <- .cc_network(family)
    months <- .cc_network(family, scale = 12)
    sd_years <- .cc_stan_data(years, model = "spfa")
    x <- as.matrix(years$ipd$data[, c("x1", "x2")])
    e <- years$ipd$data$.exposure
    means <- as.matrix(years$agd$data[, c("x1_mean", "x2_mean")])
    w <- years$agd$data$.E
    hand <- (colSums(x * e) + colSums(means * w)) / (sum(e) + sum(w))
    expect_equal(unname(sd_years$cov_center), unname(hand),
                 tolerance = 1e-12, label = family)
    expect_equal(.cc_center(months, model = "spfa"),
                 unname(sd_years$cov_center), tolerance = 1e-10,
                 label = family)
  }
})

test_that("binomial, normal and survival centers count patients once", {
  data <- .two_treatment_capture_data()
  for (family in c("binomial", "normal")) {
    dat <- data[[paste0(family, "_rows2")]]$integrated
    x <- as.matrix(dat$ipd$data[, c("x1", "x2")])
    means <- as.matrix(dat$agd$data[, c("x1_mean", "x2_mean")])
    # Both families weight the two rows by their sample sizes, 40 and 25.
    hand <- (colSums(x) + colSums(means * c(40, 25))) / (nrow(x) + 65)
    expect_equal(.cc_center(dat), unname(hand), tolerance = 1e-12,
                 label = family)
  }
  # A single normal row without a sample size counts once.
  normal <- .capture_glm_data("normal", 1L)$combined
  normal$agd$data$.n <- NULL
  normal <- .capture_integrate(normal)
  x <- as.matrix(normal$ipd$data[, c("x1", "x2")])
  hand <- (colSums(x) + c(0.3, 0.5)) / (nrow(x) + 1)
  expect_equal(.cc_center(normal), unname(hand), tolerance = 1e-12)
  # Survival: each patient once, the arm by its 16 reconstructed patients.
  dat <- data$survival_right$integrated
  x <- as.matrix(dat$ipd$data[, c("x1", "x2")])
  hand <- (colSums(x) + 16 * c(0.3, 0.5)) / (nrow(x) + 16)
  expect_equal(.cc_center(dat, distribution = "weibull"), unname(hand),
               tolerance = 1e-12)
})

test_that("the center weights are not the estimand weights", {
  # The patients' exposures enter the center only; the comparator estimand
  # weights are still the aggregate person-time, and nothing new is sent.
  age <- rep(c(40, 60), 10)
  E <- rep(c(0.5, 1.5), 10)
  dat <- .cc_count_data("poisson", age, E, agd_mean = 55, agd_E = 30)
  sd <- .cc_stan_data(dat)
  w <- mlumr:::.center_weights(sd, "poisson", 1L)
  expect_equal(w$ipd, E)
  expect_equal(w$agd, 30)
  expect_null(mlumr:::.center_weights(sd, "binomial", 1L)$ipd)
  expect_identical(get_family_config("poisson")$comp_weight_field, "E_agd")
})

# ---- A numeric center -------------------------------------------------------

.cc_binary <- function() .two_treatment_capture_data()$binomial_rows2$integrated

test_that("a numeric center is the profile, by position or by name", {
  dat <- .cc_binary()
  raw <- .cc_stan_data(dat, center = FALSE)
  positional <- .cc_stan_data(dat, center = c(0.1, 0.5))
  expect_identical(positional$cov_center, c(x1 = 0.1, x2 = 0.5))
  expect_equal(positional$X_ipd, sweep(raw$X_ipd, 2, c(0.1, 0.5)),
               tolerance = 1e-15)
  expect_equal(positional$X_int, sweep(raw$X_int, 3, c(0.1, 0.5)),
               tolerance = 1e-15)
  expect_identical(.cc_stan_data(dat, center = c(x1 = 0.1, x2 = 0.5)),
                   positional)
  expect_identical(.cc_stan_data(dat, center = c(x2 = 0.5, x1 = 0.1)),
                   positional)
  expect_identical(.cc_stan_data(dat, center = c(0L, 1L))$cov_center,
                   c(x1 = 0, x2 = 1))
})

test_that("a numeric center equal to the automatic one gives the same Stan data", {
  data <- .two_treatment_capture_data()
  for (id in c("binomial_rows2", "poisson_rows2", "negbinomial_rows1")) {
    dat <- data[[id]]$integrated
    auto <- .cc_stan_data(dat)
    expect_identical(.cc_stan_data(dat, center = auto$cov_center), auto,
                     label = id)
    expect_identical(.cc_stan_data(dat, center = unname(auto$cov_center)),
                     auto, label = id)
  }
  one <- .cc_count_data("poisson", rep(c(40, 60), 10), rep(c(0.5, 1.5), 10),
                        agd_mean = 55, agd_E = 30)
  auto <- .cc_stan_data(one)
  expect_identical(.cc_stan_data(one, center = auto$cov_center), auto)
})

test_that("a numeric center that does not fit the covariates is refused", {
  dat <- .cc_binary()
  expect_error(.cc_stan_data(dat, center = 0.1),
               "one value per covariate \\(2: `x1`, `x2`\\), not 1")
  expect_error(.cc_stan_data(dat, center = c(0.1, 0.2, 0.3)),
               "one value per covariate \\(2: `x1`, `x2`\\), not 3")
  expect_error(.cc_stan_data(dat, center = c(0.1, NA)), "finite values")
  expect_error(.cc_stan_data(dat, center = c(0.1, Inf)), "finite values")
  expect_error(.cc_stan_data(dat, center = c(x1 = 0.1, 0.5)),
               "must name every covariate")
  expect_error(.cc_stan_data(dat, center = c(x1 = 0.1, x3 = 0.5)),
               "not a covariate: `x3`; not named: `x2`")
  expect_error(.cc_stan_data(dat, center = c(x1 = 0.1, x1 = 0.5)),
               "named more than once: `x1`; not named: `x2`")
  expect_error(mlumr(NULL, center = "yes"),
               "`center` must be TRUE, FALSE or a numeric vector")
})

test_that("the fit records the center asked for, and a refit replays it", {
  dat <- .cc_binary()
  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  asked <- c(x2 = 0.5, x1 = 0.1)
  fit <- suppressWarnings(.several_fit(dat, center = asked))
  expect_identical(fit$model_controls$center, asked)
  expect_identical(fit$stan_data$cov_center, c(x1 = 0.1, x2 = 0.5))
  sent <- env$stan_data
  env$stan_data <- NULL
  suppressWarnings(prior_sensitivity(fit, prior_beta_scales = 2,
                                     verbose = FALSE))
  expect_identical(env$stan_data$cov_center, c(x1 = 0.1, x2 = 0.5))
  expect_identical(env$stan_data$X_ipd, sent$X_ipd)
  expect_identical(env$stan_data$X_int, sent$X_int)
  expect_identical(.refit_args(fit, verbose = FALSE)$center, asked)
})
