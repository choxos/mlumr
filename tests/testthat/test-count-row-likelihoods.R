# The two-moment count model and the exact likelihood of binary aggregate
# rows: their codes in the Stan data, the rows each can read, the cost guard,
# and survival data, which reach neither.

# Row 1 as strata; row 2 with covariates that cannot vary when `fixed`.
.count_row_data <- function(fixed = FALSE) {
  src <- .strata_sources()
  if (fixed) {
    src$agd$data$male_mean[2L] <- 1
    src$agd$data$age_sd[2L] <- 0
  }
  combine_data(src$ipd, suppressWarnings(set_strata(src$agd,
                                                    .strata_table())))
}

test_that("the binary codes include the moment model and the exact likelihood", {
  expect_identical(.binary_agd_codes[c("binomial_moments", "binomial_exact")],
                   c(binomial_moments = 5L, binomial_exact = 6L))
  expect_true(all(vapply(c(1L, 2L, 5L, 6L), .binary_agd_code, logical(1))))
  expect_false(any(vapply(list(3L, 4L, NULL, NA_integer_), .binary_agd_code,
                          logical(1))))
})

test_that("mlumr() sends code 5 or 6 to either program", {
  dat <- .strata_integrate(.count_row_data(fixed = TRUE))
  codes <- c(binomial_moments = 5L, binomial_exact = 6L)
  for (lik in names(codes)) {
    cap <- .mixed_capture(dat, agd_likelihood = lik)
    expect_identical(cap$stan_data$agd_family, codes[[lik]])
    expect_identical(cap$model_name, "mlumr_binary")
  }
  counts <- .mixed_data("poisson", "binomial")
  cap <- .mixed_capture(counts, agd_likelihood = "binomial_moments")
  expect_identical(cap$stan_data$agd_family, 5L)
  expect_identical(cap$model_name, "mlumr_poisson")
  expect_identical(as.integer(cap$stan_data$n_agd),
                   as.integer(counts$agd$data$.n))
  expect_length(cap$stan_data$follow_up_agd, 1L)
})

test_that("the exact likelihood reads only strata or homogeneous rows", {
  dat <- .strata_integrate(.count_row_data())
  expect_error(.mixed_capture(dat, agd_likelihood = "binomial_exact"),
               "row 2 \\(treatment B[^)]*\\) has none")
  # A grid of equal points is not evidence: the declared SD still varies.
  flat <- dat
  flat$integration_points[2L, , ] <- rep(flat$integration_points[2L, 1L, ],
                                         each = dim(flat$integration_points)[2L])
  expect_error(.mixed_capture(flat, agd_likelihood = "binomial_exact"),
               "has none")
  ok <- .strata_integrate(.count_row_data(fixed = TRUE))
  cap <- .mixed_capture(ok, agd_likelihood = "binomial_exact")
  expect_identical(cap$stan_data$agd_family, 6L)
  expect_identical(as.integer(cap$stan_data$stratified), c(1L, 0L))
  # A homogeneous row whose points differ is read as the plain binomial of
  # points it does not have.
  spread <- ok
  spread$integration_points[2L, 1L, "age"] <- 0.5
  expect_error(.mixed_capture(spread, agd_likelihood = "binomial_exact"),
               "row 2 \\(treatment B[^)]*\\) has none.*vary at")
  # A stratified row whose points are not its table.
  moved <- ok
  moved$integration_points[1L, 1L, "age"] <- 0.9
  expect_error(.mixed_capture(moved, agd_likelihood = "binomial_exact"),
               "row 1 \\(treatment B[^)]*\\) do not carry its strata")
  # A table attached after the points were drawn is refused, not dropped.
  src <- .strata_sources()
  src$agd$data$male_mean[2L] <- 1
  src$agd$data$age_sd[2L] <- 0
  late <- .strata_integrate(combine_data(src$ipd, src$agd))
  late$agd$strata <- ok$agd$strata
  expect_error(.mixed_capture(late, agd_likelihood = "binomial_exact"),
               "row 1 \\(treatment B[^)]*\\) has strata.*do not carry")
})

test_that("the exact likelihood counts its terms and guards its cost", {
  expect_identical(.exact_row_terms(rep(500, 4), 1000), 502503)
  # Symmetric in events and non-events, and nothing for one stratum.
  expect_identical(.exact_row_terms(c(30, 40, 30), 20),
                   .exact_row_terms(c(30, 40, 30), 80))
  expect_identical(.exact_row_terms(c(0, 100, 0), 40), 0)
  src <- .strata_sources()
  agd <- set_agd(data.frame(trt = "B", n = 2000, r = 1000, male_prop = 0.5,
                            age_mean = 0.1, age_sd = 0.1),
                 "trt", outcome_n = "n", outcome_r = "r",
                 cov_means = c("male_prop", "age_mean"),
                 cov_sds = c(NA, "age_sd"))
  big <- data.frame(row = 1, male = c(0, 1, 0, 1), age = c(0, 0, 0.2, 0.2),
                    count = 500)
  dat <- combine_data(src$ipd, suppressWarnings(set_strata(agd, big)))
  expect_warning(.check_exact_cost(dat), "502,503 terms.*row 1")
  withr::local_options(mlumr.exact_max_terms = 1e5)
  expect_error(.check_exact_cost(dat), "above the limit of 1e\\+05|100,000")
  # The limit holds below the warning's threshold too: 11 terms.
  small <- data.frame(row = 1, male = c(0, 1, 0), age = c(0, 0, 0.2),
                      count = c(1, 3, 3))
  agd6 <- set_agd(data.frame(trt = "B", n = 7, r = 3, male_prop = 3 / 7,
                             age_mean = 0.6 / 7, age_sd = 0.1),
                  "trt", outcome_n = "n", outcome_r = "r",
                  cov_means = c("male_prop", "age_mean"),
                  cov_sds = c(NA, "age_sd"))
  dat6 <- combine_data(src$ipd, suppressWarnings(set_strata(agd6, small)))
  expect_identical(.exact_row_terms(small$count, 3), 11)
  withr::local_options(mlumr.exact_max_terms = 10)
  expect_error(.check_exact_cost(dat6), "above the limit of 10")
  # One stratum of 1e8 patients has no convolution, but its table of
  # coefficients is stored; near the integer range it cannot be indexed.
  withr::local_options(mlumr.exact_max_terms = 5e6)
  one <- function(n) {
    a <- set_agd(data.frame(trt = "B", n = n, r = 5, male_prop = 0,
                            age_mean = 0, age_sd = 0),
                 "trt", outcome_n = "n", outcome_r = "r",
                 cov_means = c("male_prop", "age_mean"),
                 cov_sds = c(NA, "age_sd"))
    table <- data.frame(row = 1, male = 0, age = 0, count = n)
    combine_data(src$ipd, suppressWarnings(set_strata(a, table)))
  }
  expect_error(.check_exact_cost(one(1e8)), "0 terms per evaluation of the log density and stores 100,000,0")
  withr::local_options(mlumr.exact_max_terms = Inf)
  expect_error(.check_exact_cost(one(.Machine$integer.max)),
               "longer than the integer range")
})

test_that("survival data reach no binary code", {
  surv <- sim_survival_data(n_ipd = 40, n_agd = 40, n_int = 8)
  for (lik in .agd_likelihood_names) {
    expect_error(.resolve_likelihoods(surv, agd_likelihood = lik),
                 "family = \"survival\"")
  }
  testthat::local_mocked_bindings(
    .mlumr_fit_backend = function(engine, model_name, stan_data, ...) {
      stop(structure(class = c("captured_stan_data", "condition"),
                     list(message = "captured", call = NULL,
                          stan_data = stan_data)))
    },
    .package = "mlumr"
  )
  cap <- tryCatch(mlumr(surv, distribution = "weibull", chains = 1, iter = 2,
                        warmup = 1, refresh = 0, verbose = FALSE, seed = 2026),
                  captured_stan_data = function(cond) cond)
  expect_false(any(c("agd_family", "log_w_int", "c_int", "weighted") %in%
                     names(cap$stan_data)))
  expect_false(.binary_agd_code(cap$stan_data$agd_family))
})

test_that("labels, refits and the row likelihood know both names", {
  dat <- .count_row_data(fixed = TRUE)
  for (lik in c("binomial_moments", "binomial_exact")) {
    expect_identical(.agd_row_likelihood(dat, lik), lik)
    expect_true(.agd_rows_match_variance(lik))
    fit <- structure(list(family = "binomial", data = dat,
                          likelihood = list(ipd = "binomial", agd = lik)),
                     class = "mlumr_fit")
    expect_identical(.refit_args(fit, verbose = FALSE)$agd_likelihood, lik)
  }
  label <- function(lik) {
    .likelihood_label(structure(list(
      family = "binomial", likelihood = list(ipd = "binomial", agd = lik)
    ), class = "mlumr_fit"))
  }
  expect_match(label("binomial_moments"), "two-moment count model")
  expect_match(label("binomial_exact"),
               "exact Poisson binomial conditional on declared strata")
  expect_error(.resolve_likelihoods(dat, agd_likelihood = "exact"),
               "\"binomial_moments\".*\"binomial_exact\"")
})

test_that("compare_models() ranks the binary row likelihoods with a note", {
  dat <- .strata_integrate(.count_row_data(fixed = TRUE))
  # The program's variables do not depend on the code of the rows, and the
  # compiled program may predate codes 5 and 6, so it is asked under code 1.
  local_mocked_bindings(
    .mlumr_fit_backend = function(engine, model_name, stan_data, ...) {
      stan_data$agd_family <- 1L
      .capture_backend_result(.program_variable_names(model_name, stan_data))
    },
    .package = "mlumr"
  )
  fit <- function(...) {
    suppressWarnings(mlumr(dat, ..., chains = 1, iter = 2, warmup = 1,
                           seed = 2026, refresh = 0, verbose = FALSE))
  }
  fits <- list(plain = fit(), moments = fit(agd_likelihood = "binomial_moments"),
               exact = fit(agd_likelihood = "binomial_exact"))
  expect_identical(vapply(fits, function(f) f$stan_data$agd_family,
                          integer(1)),
                   c(plain = 1L, moments = 5L, exact = 6L))
  # The three score the same data: the code of the likelihood is not data.
  expect_true(.assert_same_scoring_data(fits, names(fits)))
  expect_message(try(compare_models(fits$plain, fits$moments, fits$exact),
                     silent = TRUE),
                 "different observation models")
  expect_message(try(compare_models(fits$plain, fits$exact), silent = TRUE),
                 "different predictive questions")
  expect_no_message(try(compare_models(fits$moments, fits$moments),
                        silent = TRUE),
                    message = "different observation models")
})

test_that("PSIS-LOO of two-treatment two-moment rows is refused on every unit", {
  skip_if_not_installed("loo")
  dat <- .strata_integrate(.count_row_data(fixed = TRUE))
  local_mocked_bindings(
    .mlumr_fit_backend = function(engine, model_name, stan_data, ...) {
      stan_data$agd_family <- 1L
      .capture_backend_result(.program_variable_names(model_name, stan_data))
    },
    .package = "mlumr"
  )
  fit <- function(...) {
    suppressWarnings(mlumr(dat, ..., chains = 1, iter = 2, warmup = 1,
                           seed = 2026, refresh = 0, verbose = FALSE))
  }
  moments <- fit(agd_likelihood = "binomial_moments")
  for (unit in c("observation", "arm", "aggregate")) {
    expect_error(calculate_loo(moments, unit = unit),
                 "agd_likelihood = \"binomial_moments\", whose likelihood",
                 fixed = TRUE)
  }
  # Each source holds one study, a reason that holds for every estimator
  # and so comes first.
  expect_error(calculate_loo(moments, unit = "study"),
               "`unit = \"study\"` is not available in calculate_loo(): ",
               fixed = TRUE)
  expect_error(compare_models(plain = fit(), moments = moments,
                              criterion = "loo"),
               "compare_models() cannot compute PSIS-LOO for moments",
               fixed = TRUE)
  moments$draws <- moments$draws[rep(1L, 4L), , drop = FALSE]
  moments$chain_ids <- rep(1L, 4L)
  expect_warning(calculate_waic(moments),
                 "only two counts are possible", fixed = TRUE)
})

test_that("covariates named as arguments of order() are read as columns", {
  # Points are compared with the strata table after sorting both.
  covs <- c("method", "decreasing")
  points <- cbind(method = c(1, 0, 1), decreasing = c(0, 1, 1))
  data <- list(covariates = covs, agd = list(strata = data.frame(
    .row = 1L, points[c(3, 1, 2), ], .count = c(5, 3, 2)
  )))
  sent <- list(c_int = matrix(c(3L, 2L, 5L), 1L), n_agd = 10L,
               X_int = array(points, c(1L, 3L, 2L)))
  expect_true(.exact_row_reconciled(data, sent, 1L))
  sent$X_int[1L, 1L, 1L] <- 0.5
  expect_false(.exact_row_reconciled(data, sent, 1L))
})

test_that("the moment model holds where its variances underflow", {
  skip_on_cran()
  # Two patients of one stratum each: the mean and the variance fix the law,
  # so the likelihood is that of two trials of their own probabilities.
  fun <- new.env()
  suppressWarnings(rstan::expose_stan_functions(
    rstan::stanc(model_code = paste(
      "functions {", "#include include/numerical_functions.stan",
      "#include include/binary_functions.stan",
      "#include include/binomial2_functions.stan",
      "#include include/binomial_moments_functions.stan", "}", sep = "\n"
    ), isystem = dirname(stan_source_path("mlumr_binary.stan")),
    allow_undefined = TRUE), env = fun
  ))
  ll <- function(r, eta, link) {
    fun$integrated_binomial_moments_lpmf(r, 2L, eta, link, log(c(0.5, 0.5)),
                                         c(1, 1))
  }
  # No event at non-event probabilities exp(-300) and exp(-500), and at
  # exp(-400) and exp(-500), whose spread underflows as well.
  expect_equal(ll(0L, log(c(300, 500)), 3L), -800, tolerance = 1e-12)
  expect_equal(ll(0L, log(c(400, 500)), 3L), -900, tolerance = 1e-12)
  expect_equal(ll(2L, c(-300, -600), 1L), -900, tolerance = 1e-12)
  expect_equal(ll(2L, c(-1000, 2), 1L), -1000 + stats::plogis(2, log.p = TRUE),
               tolerance = 1e-12)
  # One certain event and one certain non-event.
  expect_equal(ll(1L, c(-720, 720), 1L), 0, tolerance = 1e-12)
  expect_equal(ll(0L, c(-720, 720), 1L), -720, tolerance = 1e-12)
  expect_equal(ll(2L, c(-720, 720), 1L), -720, tolerance = 1e-12)
  # Ordinary probabilities, for the same identity.
  p <- stats::plogis(c(-3, -2))
  expect_equal(ll(1L, c(-3, -2), 1L),
               log(p[1] * (1 - p[2]) + p[2] * (1 - p[1])), tolerance = 1e-12)
})
