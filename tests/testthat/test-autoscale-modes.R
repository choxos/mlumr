# The autoscale modes of a coefficient prior. With k = 1 / sd(x), or
# sd(y) / sd(x) for the normal identity link, "scale" gives location `mean`
# and scale `k * sd`, and "standardized" gives `k * mean` and `k * sd`. TRUE
# is "standardized", as in 0.2.2, and a fit warns once when a bare TRUE meets
# a nonzero mean. Expected values are computed from the data's own SDs. The
# fits run against a replaced backend, so nothing is sampled.

# The value of `expr` and the messages of the warnings it raised.
.am_run <- function(expr) {
  seen <- character()
  value <- withCallingHandlers(expr, warning = function(w) {
    seen <<- c(seen, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
  list(value = value, warnings = seen)
}

.am_bare <- function(warnings) {
  grep("is read as `autoscale = \"standardized\"`", warnings, fixed = TRUE,
       value = TRUE)
}

# Two-treatment binomial data with covariates x1 and x2.
.am_classic <- function() {
  d <- .net_distr()
  .net_integrate(.net_classic(), x1 = d$x1, x2 = d$x2)
}

.am_sd_x <- function(dat) {
  vapply(dat$covariates, function(v) stats::sd(dat$ipd$data[[v]]),
         numeric(1))
}

# Two-treatment normal data with one covariate, age.
.am_normal <- function() {
  set.seed(2026)
  age <- stats::rnorm(120, 60, 8)
  ipd <- set_ipd(data.frame(trt = "A", age = age,
                            y = 140 + 0.5 * (age - 60) +
                              stats::rnorm(120, 0, 20)),
                 treatment = "trt", outcome = "y", covariates = "age",
                 family = "normal")
  agd <- set_agd(data.frame(trt = "B", n = 80, y_mean = 145, y_se = 2,
                            age_mean = 65, age_sd = 8),
                 treatment = "trt", family = "normal", outcome_n = "n",
                 outcome_mean = "y_mean", outcome_se = "y_se",
                 cov_means = "age_mean", cov_sds = "age_sd")
  suppressWarnings(
    add_integration(combine_data(ipd, agd), n_int = 32, verbose = FALSE,
                    age = distr(qnorm, mean = age_mean, sd = age_sd))
  )
}

test_that("the constructors take the four autoscale values and refuse others", {
  for (a in list(FALSE, TRUE, "scale", "standardized")) {
    expect_identical(prior_normal(0.5, 1, autoscale = a)$autoscale, a)
    expect_identical(prior_student_t(5, 0.5, 1, autoscale = a)$autoscale, a)
    expect_identical(prior_cauchy(0.5, 1, autoscale = a)$autoscale, a)
  }
  allowed <- "`autoscale` must be one of FALSE, TRUE, \"scale\" or \"standardized\"."
  for (bad in list(NA, NA_character_, "Scale", "TRUE", "standardised",
                   c(TRUE, FALSE), c("scale", "standardized"), 1, NULL)) {
    expect_error(prior_normal(autoscale = bad), allowed, fixed = TRUE)
    expect_error(prior_student_t(autoscale = bad), allowed, fixed = TRUE)
  }
})

test_that("the resolver gives each mode its location and scale", {
  sd_x <- c(2, 10)
  for (dist in c("normal", "student_t")) {
    p <- function(a) {
      if (dist == "normal") prior_normal(0.5, 4, autoscale = a) else
        prior_student_t(5, 0.5, 4, autoscale = a)
    }
    # Binomial and every other link with unit-free coefficients: k = 1 / sd_x.
    none <- stan_prior_fields_beta(p(FALSE), 2, sd_x = sd_x)
    expect_equal(none$mean, c(0.5, 0.5))
    expect_equal(none$sd, c(4, 4))
    scale <- stan_prior_fields_beta(p("scale"), 2, sd_x = sd_x)
    expect_equal(scale$mean, c(0.5, 0.5))
    expect_equal(scale$sd, 4 / sd_x)
    expect_identical(scale$autoscale_mode, c("scale", "scale"))
    std <- stan_prior_fields_beta(p("standardized"), 2, sd_x = sd_x)
    expect_equal(std$mean, 0.5 / sd_x)
    expect_equal(std$sd, 4 / sd_x)
    expect_identical(std$autoscale_mode, c("standardized", "standardized"))
    expect_identical(stan_prior_fields_beta(p(TRUE), 2, sd_x = sd_x), std)
    # The normal identity link: k = sd_y / sd_x.
    scale_y <- stan_prior_fields_beta(p("scale"), 2, sd_x = sd_x, sd_y = 20)
    expect_equal(scale_y$mean, c(0.5, 0.5))
    expect_equal(scale_y$sd, 4 * 20 / sd_x)
    std_y <- stan_prior_fields_beta(p("standardized"), 2, sd_x = sd_x,
                                    sd_y = 20)
    expect_equal(std_y$mean, 0.5 * 20 / sd_x)
    expect_equal(std_y$sd, 4 * 20 / sd_x)
    expect_identical(stan_prior_fields_beta(p(TRUE), 2, sd_x = sd_x,
                                            sd_y = 20), std_y)
    # A prior used as written ignores the outcome SD.
    expect_equal(stan_prior_fields_beta(p(FALSE), 2, sd_x = sd_x,
                                        sd_y = 20)$mean, c(0.5, 0.5))
  }
  # The worked example of ?prior_normal: logit link, age SD 10 years.
  ex <- function(a) {
    unlist(stan_prior_fields_beta(prior_normal(0.02, 0.1, autoscale = a), 1,
                                  sd_x = 10)[c("mean", "sd")])
  }
  expect_equal(ex("scale"), c(mean = 0.02, sd = 0.01))
  expect_equal(ex("standardized"), c(mean = 0.002, sd = 0.01))
  expect_equal(ex(TRUE), ex("standardized"))
})

test_that("a list mixes modes and literal priors element by element", {
  f <- stan_prior_fields_beta(
    list(prior_normal(1, 2, autoscale = "scale"),
         prior_normal(1, 2, autoscale = "standardized"),
         prior_normal(1, 2, autoscale = TRUE),
         prior_normal(1, 2)),
    4, sd_x = c(2, 4, 5, 8), sd_y = 3
  )
  expect_equal(f$mean, c(1, 3 / 4, 3 / 5, 1))
  expect_equal(f$sd, c(3, 3 / 2, 6 / 5, 2))
  expect_identical(f$autoscale, c(TRUE, TRUE, TRUE, FALSE))
  expect_identical(f$autoscale_mode,
                   c("scale", "standardized", "standardized", "none"))
  st <- stan_prior_fields_beta(
    list(prior_student_t(4, -1, 3, autoscale = "scale"),
         prior_student_t(4, -1, 3, autoscale = "standardized")),
    2, sd_x = c(3, 0.5)
  )
  expect_equal(st$mean, c(-1, -2))
  expect_equal(st$sd, c(1, 6))
  expect_identical(st$df, 4)
})

test_that("a covariate with no SD is not divided by one, in either mode", {
  for (a in list("scale", "standardized", TRUE)) {
    expect_warning(
      f <- stan_prior_fields_beta(prior_normal(0.5, 2, autoscale = a), 2,
                                  sd_x = c(0, 4),
                                  covariate_names = c("flat", "age")),
      "`autoscale` is requested for covariate(s) with no usable empirical SD in the IPD (zero or undefined): flat.",
      fixed = TRUE
    )
    expect_equal(f$sd, c(2, 0.5))
    expect_equal(f$mean[[1]], 0.5)
  }
})

test_that("ignored autoscale values warn on every prior that ignores them", {
  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  dat <- .am_classic()
  norm <- .am_normal()
  for (a in list(TRUE, "scale", "standardized")) {
    expect_warning(
      .validate_hierarchical_priors(prior_normal(0, 1, autoscale = a),
                                    prior_normal(0, 1)),
      "`autoscale` on prior_trt or prior_het is ignored", fixed = TRUE
    )
    r <- .am_run(.several_fit(dat, prior_intercept = prior_normal(
      0, 10, autoscale = a
    )))
    expect_true(any(grepl("`autoscale` on prior_intercept is ignored",
                          r$warnings, fixed = TRUE)))
    expect_identical(env$stan_data$prior_intercept_sd, 10)
    r <- .am_run(.several_fit(norm, prior_sigma = prior_normal(
      0, 2, autoscale = a
    )))
    expect_true(any(grepl("`autoscale` on prior_sigma is ignored",
                          r$warnings, fixed = TRUE)))
  }
})

test_that("TRUE and \"standardized\" send what 0.2.2 sent; \"scale\" keeps the mean", {
  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  dat <- .am_classic()
  k <- 1 / .am_sd_x(dat)
  sent <- function(a) {
    suppressWarnings(.several_fit(
      dat, model = "relaxed",
      prior_beta = prior_normal(0.5, 2, autoscale = a),
      prior_beta_comparator = prior_normal(-0.3, 1, autoscale = a)
    ))
    env$stan_data
  }
  for (a in list(TRUE, "standardized")) {
    s <- sent(a)
    expect_equal(as.numeric(s$prior_beta_mean), unname(0.5 * k))
    expect_equal(as.numeric(s$prior_beta_sd), unname(2 * k))
    expect_equal(as.numeric(s$prior_beta_comparator_mean), unname(-0.3 * k))
    expect_equal(as.numeric(s$prior_beta_comparator_sd), unname(k))
  }
  expect_identical(sent(TRUE), sent("standardized"))
  s <- sent("scale")
  expect_equal(as.numeric(s$prior_beta_mean), c(0.5, 0.5))
  expect_equal(as.numeric(s$prior_beta_sd), unname(2 * k))
  expect_equal(as.numeric(s$prior_beta_comparator_mean), c(-0.3, -0.3))
  expect_equal(as.numeric(s$prior_beta_comparator_sd), unname(k))
})

test_that("the normal identity link carries sd(y) into a standardized location only", {
  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  dat <- .am_normal()
  k <- stats::sd(dat$ipd$data$.outcome) / stats::sd(dat$ipd$data$age)
  sent <- function(a) {
    suppressWarnings(.several_fit(
      dat, prior_beta = prior_normal(0.5, 1, autoscale = a)
    ))
    env$stan_data
  }
  for (a in list(TRUE, "standardized")) {
    expect_equal(as.numeric(sent(a)$prior_beta_mean), 0.5 * k)
    expect_equal(as.numeric(sent(a)$prior_beta_sd), k)
  }
  expect_equal(as.numeric(sent("scale")$prior_beta_mean), 0.5)
  expect_equal(as.numeric(sent("scale")$prior_beta_sd), k)
})

test_that("several-treatment and survival fits apply the modes", {
  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  d <- .net_distr()
  net <- .net_integrate(.net_data(), x1 = d$x1, x2 = d$x2)
  k <- unname(1 / .am_sd_x(net))
  slopes <- function(a) {
    suppressWarnings(.several_fit(
      net, model = "relaxed", relax = "x1",
      prior_beta = prior_normal(0.5, 2, autoscale = a)
    ))
    env$stan_data
  }
  for (a in list(TRUE, "standardized", "scale")) {
    s <- slopes(a)
    loc <- if (identical(a, "scale")) c(0.5, 0.5) else 0.5 * k
    expect_gt(nrow(s$prior_slope_mean), 1L)
    for (g in seq_len(nrow(s$prior_slope_mean))) {
      expect_equal(unname(s$prior_slope_mean[g, ]), loc)
      expect_equal(unname(s$prior_slope_sd[g, ]), 2 * k)
    }
  }

  surv <- sim_survival_data(n_ipd = 40, n_agd = 40, n_int = 16)
  k <- unname(1 / .am_sd_x(surv))
  for (a in list(TRUE, "standardized", "scale")) {
    suppressWarnings(.several_fit(
      surv, distribution = "weibull", model = "relaxed",
      prior_beta = prior_normal(0.5, 2, autoscale = a),
      prior_beta_comparator = prior_normal(-0.3, 1, autoscale = a)
    ))
    s <- env$stan_data
    std <- !identical(a, "scale")
    expect_equal(as.numeric(s$prior_beta_mean),
                 if (std) 0.5 * k else c(0.5, 0.5))
    expect_equal(as.numeric(s$prior_beta_sd), 2 * k)
    expect_equal(as.numeric(s$prior_beta_comparator_mean),
                 if (std) -0.3 * k else c(-0.3, -0.3))
    expect_equal(as.numeric(s$prior_beta_comparator_sd), k)
  }
})

test_that("a zero mean gives the same Stan data in every mode", {
  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  dat <- .am_classic()
  k <- unname(1 / .am_sd_x(dat))
  sent <- lapply(list(TRUE, "scale", "standardized"), function(a) {
    r <- .am_run(.several_fit(
      dat, model = "relaxed",
      prior_beta = prior_normal(0, 2, autoscale = a),
      prior_beta_comparator = prior_student_t(5, 0, 1, autoscale = a)
    ))
    expect_length(.am_bare(r$warnings), 0L)
    env$stan_data
  })
  expect_identical(sent[[1]], sent[[2]])
  expect_identical(sent[[1]], sent[[3]])
  expect_equal(as.numeric(sent[[1]]$prior_beta_mean), c(0, 0))
  expect_equal(as.numeric(sent[[1]]$prior_beta_sd), 2 * k)
  expect_equal(as.numeric(sent[[1]]$prior_beta_comparator_sd), k)
  # The same holds under the normal identity link.
  norm <- .am_normal()
  sent <- lapply(list(TRUE, "scale", "standardized"), function(a) {
    suppressWarnings(.several_fit(norm,
                                  prior_beta = prior_normal(0, 1,
                                                            autoscale = a)))
    env$stan_data
  })
  expect_identical(sent[[1]], sent[[2]])
  expect_identical(sent[[1]], sent[[3]])
})

test_that("a bare TRUE with a nonzero mean warns once per fit, naming each coefficient", {
  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  dat <- .am_classic()
  k <- 1 / .am_sd_x(dat)
  num <- function(x) format(signif(x, 4), scientific = FALSE, trim = TRUE)
  r <- .am_run(.several_fit(
    dat, model = "relaxed",
    prior_beta = list(prior_normal(0.5, 1, autoscale = TRUE),
                      prior_normal(0, 1, autoscale = TRUE)),
    prior_beta_comparator = list(prior_normal(0.3, 2, autoscale = TRUE),
                                 prior_normal(-0.2, 1, autoscale = TRUE))
  ))
  w <- .am_bare(r$warnings)
  expect_length(w, 1L)
  row <- "%s for %s: location %s and scale %s; \"scale\" gives location %s."
  expect_match(w, sprintf(row, "prior_beta", "x1", num(0.5 * k[[1]]),
                          num(k[[1]]), "0.5"), fixed = TRUE)
  # x2 of prior_beta has a zero mean, where the modes agree.
  expect_false(grepl("prior_beta for x2", w, fixed = TRUE))
  expect_match(w, sprintf(row, "prior_beta_comparator", "x1",
                          num(0.3 * k[[1]]), num(2 * k[[1]]), "0.3"),
               fixed = TRUE)
  expect_match(w, sprintf(row, "prior_beta_comparator", "x2",
                          num(-0.2 * k[[2]]), num(k[[2]]), "-0.2"),
               fixed = TRUE)
  expect_match(w, "`autoscale = \"standardized\"` keeps these priors",
               fixed = TRUE)
  expect_match(w, "`autoscale = \"scale\"` uses the mean as written",
               fixed = TRUE)
  expect_match(w, "A future release will require the mode to be stated",
               fixed = TRUE)
  # The fit stores the mode it used.
  expect_identical(r$value$priors$beta[[1]]$autoscale, "standardized")
  expect_identical(r$value$priors$beta_comparator[[2]]$autoscale,
                   "standardized")
  # Comparator rows appear only for a comparator prior the user gave.
  r <- .am_run(.several_fit(dat, model = "relaxed",
                            prior_beta = prior_normal(0.5, 1,
                                                      autoscale = TRUE)))
  w <- .am_bare(r$warnings)
  expect_length(w, 1L)
  expect_match(w, "prior_beta for x2", fixed = TRUE)
  expect_false(grepl("prior_beta_comparator", w, fixed = TRUE))
  # Silent for the stated modes, for zero means and for priors as written.
  for (p in list(prior_normal(0.5, 1, autoscale = "scale"),
                 prior_normal(0.5, 1, autoscale = "standardized"),
                 prior_normal(0, 1, autoscale = TRUE),
                 prior_normal(0.5, 1))) {
    r <- .am_run(.several_fit(dat, model = "relaxed", prior_beta = p,
                              prior_beta_comparator = p))
    expect_length(.am_bare(r$warnings), 0L)
  }
})

test_that("the mode of a named element travels with its covariate", {
  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  dat <- .am_classic()
  k <- unname(1 / .am_sd_x(dat))
  rev <- list(x2 = prior_normal(0.5, 1, autoscale = "scale"),
              x1 = prior_normal(0.5, 1, autoscale = "standardized"))
  fit <- suppressWarnings(.several_fit(dat, prior_beta = rev))
  expect_equal(as.numeric(env$stan_data$prior_beta_mean), c(0.5 * k[[1]], 0.5))
  expect_equal(as.numeric(env$stan_data$prior_beta_sd), k)
  expect_identical(fit$priors$beta_resolved$autoscale_mode,
                   c(x1 = "standardized", x2 = "scale"))
  # A bare TRUE is named by its covariate after the reordering.
  rev$x1$autoscale <- TRUE
  r <- .am_run(.several_fit(dat, prior_beta = rev))
  w <- .am_bare(r$warnings)
  expect_length(w, 1L)
  expect_match(w, "prior_beta for x1:", fixed = TRUE)
  expect_false(grepl("prior_beta for x2", w, fixed = TRUE))
})

test_that("multiply imputed data warn once for the call", {
  frame <- function(k) {
    i <- seq_len(40)
    data.frame(trt = "A", y = rep(c(0, 1, 1, 0, 1), length.out = 40),
               x1 = round(sin(1.3 * i) + 0.1 * k, 3),
               x2 = as.numeric(sin(1.3 * i + k) > 0))
  }
  agd <- set_agd(data.frame(trt = "B", n = 80, r = 30, x1_mean = 0.1,
                            x1_sd = 1, x2_mean = 0.5),
                 "trt", outcome_n = "n", outcome_r = "r",
                 cov_means = c("x1_mean", "x2_mean"), cov_sds = c("x1_sd", NA))
  ipd <- set_ipd(imputations(frame(1), frame(2), frame(3)), "trt", "y",
                 c("x1", "x2"))
  dat <- add_integration(combine_data(ipd, agd), n_int = 64, verbose = FALSE,
                         x1 = distr(qnorm, mean = x1_mean, sd = x1_sd),
                         x2 = distr(qbern, prob = x2_mean))
  sent <- list()
  local_mocked_bindings(
    .mlumr_fit_backend = function(engine, model_name, stan_data, ...) {
      sent[[length(sent) + 1L]] <<- stan_data
      .capture_backend_result(.program_variable_names(model_name, stan_data))
    },
    .package = "mlumr"
  )
  sd_x2 <- vapply(1:3, function(k) stats::sd(frame(k)$x2), numeric(1))
  expect_gt(length(unique(round(sd_x2, 8))), 1L)
  r <- .am_run(.several_fit(dat, model = "relaxed",
                            prior_beta = prior_normal(0.5, 1,
                                                      autoscale = TRUE)))
  w <- .am_bare(r$warnings)
  expect_length(w, 1L)
  expect_false(startsWith(w, "Imputation"))
  expect_match(w, "These are the values in imputation 1", fixed = TRUE)
  expect_length(sent, 3L)
  # The standardized location follows each imputation's covariate SD.
  for (k in 1:3) {
    expect_equal(as.numeric(sent[[k]]$prior_beta_mean)[[2]], 0.5 / sd_x2[[k]])
  }
  for (f in r$value$fits) {
    expect_identical(f$priors$beta$autoscale, "standardized")
  }
  # "scale" keeps one location across imputations, quietly.
  sent <- list()
  r <- .am_run(.several_fit(dat, prior_beta = prior_normal(0.5, 1,
                                                           autoscale = "scale")))
  expect_length(.am_bare(r$warnings), 0L)
  for (k in 1:3) {
    expect_equal(as.numeric(sent[[k]]$prior_beta_mean), c(0.5, 0.5))
    expect_equal(as.numeric(sent[[k]]$prior_beta_sd)[[2]], 1 / sd_x2[[k]])
  }
})

test_that("prior_summary() reports the resolved prior and footnote per mode", {
  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  dat <- .am_classic()
  k <- unname(1 / .am_sd_x(dat))
  fit <- suppressWarnings(.several_fit(
    dat, prior_beta = list(prior_normal(0.5, 1, autoscale = "scale"),
                           prior_normal(0.5, 1, autoscale = "standardized"))
  ))
  out <- NULL
  printed <- utils::capture.output(out <- prior_summary(fit))
  expect_equal(unname(out$beta_resolved$mean), c(0.5, 0.5 * k[[2]]))
  expect_equal(unname(out$beta_resolved$sd), k)
  x1 <- grep("^\\s+x1\\s", printed, value = TRUE)
  x2 <- grep("^\\s+x2\\s", printed, value = TRUE)
  expect_match(x1, "\\sscale\\s")
  expect_match(x2, "standardized")
  expect_match(x2, format(round(0.5 * k[[2]], 3)), fixed = TRUE)
  std_note <- paste("(standardized rows: mean = user_mean / sd_x and",
                    "scale = user_scale / sd_x;")
  expect_true(any(grepl(std_note, printed, fixed = TRUE)))
  expect_true(any(grepl("(scale rows: scale = user_scale / sd_x; the mean is as given,",
                        printed, fixed = TRUE)))
  # One mode prints only its own footnote.
  fit <- suppressWarnings(.several_fit(
    dat, prior_beta = prior_normal(0.5, 1, autoscale = "scale")
  ))
  printed <- utils::capture.output(prior_summary(fit))
  expect_false(any(grepl("standardized rows", printed, fixed = TRUE)))
  expect_true(any(grepl("scale rows", printed, fixed = TRUE)))
})

test_that("prior_summary() reads a fit saved by 0.2.2 as standardized", {
  # 0.2.2 stored a logical `autoscale`, no mode, and the rescaled location.
  priors <- list(
    intercept = prior_normal(0, 10),
    beta = list(prior_normal(0, 2.5), prior_normal(0.5, 2.5, autoscale = TRUE)),
    beta_resolved = list(mean = c(0, 0.25), sd = c(2.5, 1.25), dist = 0L,
                         df = 3, autoscale = c(FALSE, TRUE), sd_x = c(1, 2),
                         covariate_names = c("age", "bmi"), sd_y = c(1, 1))
  )
  fit <- structure(list(priors = priors), class = "mlumr_fit")
  printed <- utils::capture.output(prior_summary(fit))
  bmi <- grep("^\\s+bmi\\s", printed, value = TRUE)
  expect_match(bmi, "0.25 +1.25 +standardized")
  expect_match(grep("^\\s+age\\s", printed, value = TRUE), "\\sno\\s")
  expect_true(any(grepl("standardized rows: mean = user_mean / sd_x",
                        printed, fixed = TRUE)))
  expect_false(any(grepl("scale rows", printed, fixed = TRUE)))
  # A stored mode that contradicts the logical flag is refused.
  priors$beta_resolved$autoscale_mode <- c("scale", "scale")
  expect_error(prior_summary(structure(list(priors = priors),
                                       class = "mlumr_fit")),
               "malformed", fixed = TRUE)
})

test_that("refits replay each mode with the prior the fit used, quietly", {
  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  dat <- .am_classic()
  replay <- function(fit) {
    out <- list()
    r <- .am_run(prior_sensitivity(fit, prior_beta_scales = 2,
                                   verbose = FALSE))
    out$prior <- env$stan_data
    out$prior_warnings <- r$warnings
    r <- .am_run(integration_sensitivity(fit, cor_scale = 1, verbose = FALSE))
    out$integration <- env$stan_data
    out$integration_warnings <- r$warnings
    out
  }
  fields <- c("prior_beta_mean", "prior_beta_sd", "prior_beta_comparator_mean",
              "prior_beta_comparator_sd")
  for (a in list("scale", "standardized")) {
    fit <- suppressWarnings(.several_fit(
      dat, model = "relaxed",
      prior_beta = prior_normal(0.5, 2, autoscale = a),
      prior_beta_comparator = prior_normal(-0.3, 2, autoscale = a)
    ))
    sent <- env$stan_data
    out <- replay(fit)
    expect_identical(out$prior[fields], sent[fields])
    expect_identical(out$integration[fields], sent[fields])
    expect_length(.am_bare(c(out$prior_warnings, out$integration_warnings)),
                  0L)
  }
})

test_that("a fit saved by 0.2.2 replays its bare TRUE as standardized, quietly", {
  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  dat <- .am_classic()
  k <- unname(1 / .am_sd_x(dat))
  fit <- suppressWarnings(.several_fit(
    dat, model = "relaxed",
    prior_beta = prior_normal(0.5, 2, autoscale = TRUE),
    prior_beta_comparator = prior_normal(-0.3, 2, autoscale = TRUE)
  ))
  # What 0.2.2 stored: a bare TRUE, no mode and no order mark.
  old <- fit
  old$priors$beta$autoscale <- TRUE
  old$priors$beta_comparator$autoscale <- TRUE
  old$priors$beta_order <- NULL
  old$priors$beta_resolved$autoscale_mode <- NULL
  old$priors$beta_comparator_resolved$autoscale_mode <- NULL
  args <- .refit_args(old, verbose = FALSE)
  expect_identical(args$prior_beta$autoscale, "standardized")
  expect_identical(args$prior_beta_comparator$autoscale, "standardized")
  check <- function(s) {
    expect_equal(as.numeric(s$prior_beta_mean), 0.5 * k)
    expect_equal(as.numeric(s$prior_beta_sd), 2 * k)
    expect_equal(as.numeric(s$prior_beta_comparator_mean), -0.3 * k)
    expect_equal(as.numeric(s$prior_beta_comparator_sd), 2 * k)
  }
  r <- .am_run(prior_sensitivity(old, prior_beta_scales = 2, verbose = FALSE))
  check(env$stan_data)
  seen <- r$warnings
  r <- .am_run(integration_sensitivity(old, cor_scale = 1, verbose = FALSE))
  check(env$stan_data)
  seen <- c(seen, r$warnings)
  expect_length(.am_bare(seen), 0L)
  expect_false(any(grepl("rescales only the width", seen, fixed = TRUE)))
})
