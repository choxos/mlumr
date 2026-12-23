# The log-normal, log Student t and flat priors, and when a flat one is
# refused.

.pf_fit <- function(dat, ..., model = "spfa") {
  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  fit <- suppressMessages(suppressWarnings(
    .several_fit(dat, model = model, ...)
  ))
  list(fit = fit, sent = env$stan_data)
}

test_that("priors on the log carry the location and scale of the log", {
  ln <- prior_lognormal(log(0.2), 0.68)
  expect_identical(ln$distribution, "lognormal")
  expect_identical(stan_prior_fields(ln),
                   list(mean = log(0.2), sd = 0.68, dist = 3L, df = 3))
  lt <- prior_log_student_t(5, -1, 0.5)
  expect_identical(stan_prior_fields(lt),
                   list(mean = -1, sd = 0.5, dist = 4L, df = 5))
  expect_error(prior_lognormal(0, 0), "sdlog")
  expect_error(prior_lognormal(Inf, 1), "meanlog")
  expect_error(prior_log_student_t(-1, 0, 1), "df")
  expect_error(prior_lognormal(), "missing")
  expect_identical(stan_prior_fields(prior_flat()),
                   list(mean = 0, sd = 1, dist = 5L, df = 3))
  expect_true(validate_prior(prior_flat(), "x"))
})

test_that("the drawn density of a prior on the log is its density", {
  ln <- prior_lognormal(-1, 0.5)
  lt <- prior_log_student_t(4, -1, 0.5)
  x <- c(0.05, 0.4, 2)
  expect_equal(.prior_density_fun(ln, 0)(x), stats::dlnorm(x, -1, 0.5))
  f <- .prior_density_fun(lt, 0)
  expect_equal(f(x), stats::dt((log(x) + 1) / 0.5, 4) / (0.5 * x))
  expect_identical(f(0), 0)
  expect_equal(stats::integrate(function(u) f(exp(u)) * exp(u), -40,
                                40)$value, 1, tolerance = 1e-6)
  expect_true(all(.prior_quantile_range(lt, 0) > 0))
})

test_that("each argument takes the priors its parameter can have", {
  dat <- .sim_several("normal", "hierarchical")$data
  ln <- prior_lognormal(-1, 0.5)
  hier <- function(...) {
    .pf_fit(dat, intercepts = "hierarchical", ...)
  }
  r <- hier(prior_het = ln, prior_sigma = prior_log_student_t(4, 0, 1))
  expect_identical(r$sent$prior_het_dist, 3L)
  expect_identical(r$sent$prior_het_location, -1)
  expect_identical(r$sent$prior_sigma_dist, 4L)
  expect_identical(r$sent$prior_sigma_df, 4)
  out <- utils::capture.output(prior_summary(r$fit))
  expect_true(any(grepl("lognormal(meanlog = -1, sdlog = 0.5)", out,
                        fixed = TRUE)))
  expect_true(any(grepl("log_student_t(df = 4, meanlog = 0, sdlog = 1)", out,
                        fixed = TRUE)))
  for (arg in c("prior_intercept", "prior_beta", "prior_trt")) {
    args <- c(list(dat, intercepts = "hierarchical", prior_het = ln),
              stats::setNames(list(ln), arg))
    expect_error(do.call(.pf_fit, args),
                 paste(arg, "does not support log-normal priors"))
  }
  expect_error(hier(prior_het = prior_flat()), "`prior_het` cannot be prior_flat")
  expect_error(hier(prior_het = ln, prior_sigma = prior_flat()),
               "`prior_sigma` cannot be prior_flat")
  surv <- .sim_survival_several("three")
  expect_error(.surv_several_fit(surv, prior_aux = prior_flat()),
               "`prior_aux` cannot be prior_flat")
  expect_error(.surv_several_fit(surv, distribution = "pexp",
                                 prior_smooth = prior_flat()),
               "`prior_smooth` cannot be prior_flat")
  expect_error(.om_fit(.om_data(), model = "spfa", prior_aux = prior_flat()),
               "`prior_aux` cannot be prior_flat")
  expect_identical(.om_fit(.om_data(), model = "spfa", prior_aux = ln)$stan_data$prior_aux_dist,
                   3L)
})

test_that("a flat prior reaches the program where the data bound it", {
  for (family in c("binomial", "normal", "poisson", "negbinomial")) {
    dat <- .sim_several(family, "study")$data
    r <- .pf_fit(dat, prior_intercept = prior_flat(), prior_beta = prior_flat())
    expect_identical(r$sent$prior_intercept_dist, 5L, info = family)
    expect_true(all(r$sent$prior_slope_dist == 5L), info = family)
    expect_true(all(is.finite(unlist(r$sent[grepl("^prior", names(r$sent))]))))
    out <- utils::capture.output(prior_summary(r$fit))
    expect_length(grep("flat (improper)", out, fixed = TRUE), 2L)
    expect_error(plot_prior_posterior(r$fit), "is flat")
    expect_error(prior_sensitivity(r$fit), "no scale to vary")
  }
  dat <- .sim_several("binomial", "hierarchical")$data
  r <- .pf_fit(dat, intercepts = "hierarchical", prior_trt = prior_flat(),
               prior_het = prior_normal(0, 1))
  expect_identical(r$sent$prior_trt_dist, 5L)
  surv <- .surv_several_fit(.sim_survival_several("three"),
                            prior_intercept = prior_flat(),
                            prior_beta = prior_flat())
  expect_identical(surv$sent$prior_intercept_dist, 5L)
  # Rows that report the lowest category on its own.
  dat <- .om_data(agd = matrix(c(20, 15, 11, 9, 25, 5, 14, 10, 15, 30, 9, 8,
                                 10, 12, 7, 5), 4L))
  om <- .om_fit(dat, model = "spfa", prior_intercept = prior_flat(),
                prior_beta = prior_flat())
  expect_identical(om$stan_data$prior_intercept_dist, 5L)
})

test_that("a flat prior is refused where the data do not bound it", {
  flat <- prior_flat()
  # An arm without events.
  dat <- .sim_several("binomial", "study")$data
  dat$agd$data$.r[1L] <- 0L
  expect_error(.pf_fit(dat, prior_intercept = flat),
               "with and without the event, and 1 of 6 intercepts")
  expect_s3_class(.pf_fit(dat, prior_beta = flat)$fit, "mlumr_fit")
  # A Cauchy coefficient prior has no first moment.
  dat <- .sim_several("binomial", "study")$data
  expect_error(.pf_fit(dat, prior_intercept = flat,
                       prior_beta = prior_cauchy(0, 1)),
               "more than 6 degrees of freedom")
  # An ordered row whose lowest category is merged with the next.
  expect_error(.om_fit(.om_data(), model = "spfa", prior_intercept = flat),
               "in the lowest category and above it, and 1 of 6")
  # Patients separated by a covariate.
  dat$ipd$data$.outcome <- as.integer(dat$ipd$data$x1 > 0)
  expect_error(.pf_fit(dat, prior_beta = flat), "separate the patients")
  # The likelihood of a normal outcome with the log link never vanishes.
  norm <- .sim_several("normal", "study")$data
  norm$ipd$data$.outcome <- exp(norm$ipd$data$.outcome)
  norm$agd$data$.y <- 1
  expect_error(.pf_fit(norm, link = "log", prior_intercept = flat),
               "under the log link")
  # Two-treatment comparator coefficients never take one.
  two <- .mixed_data("poisson", "poisson")
  expect_error(.pf_fit(two, model = "relaxed", prior_beta = flat),
               "`prior_beta_comparator` cannot be prior_flat")
  r <- .pf_fit(two, model = "relaxed", prior_beta = flat,
               prior_beta_comparator = prior_normal(0, 1))
  expect_identical(as.vector(r$sent$prior_slope_dist), c(5L, 0L))
  # A shape prior without moments, and events seen only after entry.
  surv <- .sim_survival_several("three")
  expect_error(.surv_several_fit(surv, prior_intercept = flat,
                                 prior_aux = prior_cauchy(0, 1)),
               "`prior_aux` must have finite moments")
  expect_error(.surv_several_fit(.knots_layout_data(), distribution = "pexp",
                                 prior_intercept = flat),
               "observed from time zero, and 1 of 3")
})

test_that("a prior on the log is swept by its scale", {
  p <- .rescale_prior_het(prior_lognormal(-1, 0.5), 2)
  expect_identical(p[c("distribution", "mean", "sd")],
                   list(distribution = "lognormal", mean = -1, sd = 2))
})

test_that("a flat slope prior reads the means of rows given as strata", {
  # Treatment B has two rows with the same profiles in other numbers: means
  # -0.5 and 0.5, both 0 unweighted, which tell the intercept and slope of B.
  ipd <- set_ipd(data.frame(study = rep(c("S1", "S4"), each = 6L),
                            trt = rep(c("A", "C"), each = 6L),
                            y = c(1, 3, 2, 5, 4, 6, 2, 2, 5, 1, 3, 4),
                            x = c(-1, 0, 1, 2, -2, 0.5)),
                 treatment = "trt", study = "study", outcome = "y",
                 covariates = "x", family = "normal")
  agd <- set_agd(data.frame(study = c("S2", "S3"), trt = "B", n = 4,
                            y = c(1, 2), se = 0.3, x_mean = c(-0.5, 0.5),
                            x_sd = 1),
                 treatment = "trt", study = "study", family = "normal",
                 outcome_n = "n", outcome_mean = "y", outcome_se = "se",
                 cov_means = "x_mean", cov_sds = "x_sd",
                 cov_types = "continuous")
  agd <- set_strata(agd, data.frame(row = c(1, 1, 2, 2), x = c(-1, 1, -1, 1),
                                    count = c(3, 1, 1, 3)))
  dat <- suppressMessages(add_integration(combine_data(ipd, agd), n_int = 8L,
                                          verbose = FALSE))
  r <- .pf_fit(dat, model = "relaxed", intercepts = "treatment",
               prior_intercept = prior_flat(), prior_beta = prior_flat())
  expect_true(all(r$sent$prior_slope_dist == 5L))
})

test_that("a flat location asks moments of a flexible baseline's smoothing", {
  flat <- prior_flat()
  agd <- set_agd_surv(
    data.frame(study = "S2", trt = "B", time = c(0.6, 1.5, 2), status = 1L),
    treatment = "trt", study = "study", time = "time", status = "status"
  )
  # Treatment A by intervals: (from, to], NA where still at risk.
  fit <- function(from, to, ...) {
    ipd <- set_ipd(data.frame(study = "S1", trt = rep("A", length(from))),
                   treatment = "trt", study = "study", family = "survival",
                   Surv = survival::Surv(from, to, type = "interval2"))
    dat <- suppressMessages(add_integration(combine_data(ipd, agd),
                                            verbose = FALSE))
    knots <- list(internal = 1, boundary = c(0, 2), n_knots = 1L)
    .pf_fit(dat, distribution = "pexp",
            knots = list(index = knots, comparator = knots), ...)
  }
  cauchy <- prior_cauchy(0, 1)
  between <- function(...) fit(c(0.5, 0.5), c(2, NA), ...)
  expect_error(between(prior_intercept = flat, prior_smooth = cauchy),
               "`prior_smooth` needs as many finite moments")
  expect_error(between(prior_intercept = flat,
                       prior_smooth = prior_log_student_t(9, 0, 1)),
               "`prior_smooth` needs")
  ok <- function(r) expect_s3_class(r$fit, "mlumr_fit")
  ok(between(prior_intercept = flat, prior_smooth = prior_student_t(2, 0, 1)))
  ok(between(prior_intercept = flat))
  ok(between(prior_smooth = cauchy))
  # An exact event bounds its location whatever the smoothing SD.
  ok(fit(c(0.5, 1.5), c(0.5, 1.5), prior_intercept = flat,
         prior_smooth = cauchy))
  # At the knot its hazard is that of the next piece, seen only if observed.
  expect_error(fit(c(0.5, 1), c(0.5, 1), prior_intercept = flat),
               "falls on an internal knot")
  ok(fit(c(0.5, 1, 1.5), c(0.5, 1, NA), prior_intercept = flat))
  ok(fit(c(0.5, 1), c(0.5, 1)))
})

test_that("flat slopes beside binary rows ask moments of what they depend on", {
  flat <- prior_flat()
  # Treatment A has counts at one covariate value per study, so its patients
  # tell the slope only given the intercepts.
  fit <- function(..., y = c(1, 0), x1 = c(1, 2)) {
    ipd <- lapply(c("S1", "S2"), function(s) {
      set_ipd(data.frame(trt = "A", study = s, y = y, x = x1, E = 1),
              treatment = "trt", study = "study", outcome = "y",
              covariates = "x", exposure = "E", family = "poisson")
    })
    agd <- set_agd(data.frame(trt = "B", study = "S3", n = 10, r = 5, fu = 1,
                              x_mean = 1, x_sd = 1),
                   treatment = "trt", study = "study", family = "binomial",
                   outcome_n = "n", outcome_r = "r", follow_up = "fu",
                   cov_means = "x_mean", cov_sds = "x_sd")
    dat <- suppressMessages(suppressWarnings(add_integration(
      combine_data(ipd, agd), n_int = 8L, verbose = FALSE,
      x = distr(qnorm, mean = x_mean, sd = x_sd)
    )))
    .pf_fit(dat, intercepts = "hierarchical", prior_trt = flat,
            prior_beta = flat, center = FALSE, ...)
  }
  cauchy <- prior_cauchy(0, 1)
  half <- prior_normal(0, 1)
  expect_error(fit(prior_intercept = cauchy, prior_het = half),
               "1 finite moment of `prior_intercept`")
  expect_error(fit(prior_intercept = half, prior_het = cauchy),
               "1 finite moment of `prior_het`")
  ok <- function(r) expect_s3_class(r$fit, "mlumr_fit")
  ok(fit(prior_intercept = prior_student_t(2, 0, 1), prior_het = half))
  # Events at two covariate values within a study tell the slope alone.
  ok(fit(prior_intercept = cauchy, prior_het = cauchy, y = c(1, 2)))
})
