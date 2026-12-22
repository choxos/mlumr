# Every exported function that takes a fit works on a fit of data with more
# than two treatments or studies. The inventory is read from NAMESPACE, so a
# new export fails here until it is classified.

# Exports and registered methods that take an mlumr_fit, or an mlumr_mi_fit
# of fits to imputed data, by what they do with one of the second shape. Each
# entry calls the function on `fit`, which is either. None refuses one fit of
# that shape.
.consumers_refusing <- list()

# The ones that take such a fit. An estimand needs its target population
# named when the fit has several.
.consumers_working <- list(
  predict.mlumr_fit = function(fit) predict(fit, population = ".all"),
  predict.mlumr_mi_fit = function(fit) predict(fit, population = ".all"),
  marginal_effects = function(fit) marginal_effects(fit, population = ".all"),
  conditional_effects = function(fit) {
    conditional_effects(fit, newdata = data.frame(x1 = 0, x2 = 0))
  },
  conditional_predict = function(fit) {
    conditional_predict(fit, newdata = data.frame(x1 = 0, x2 = 0))
  },
  posterior_ranks = function(fit) {
    posterior_ranks(fit, lower_better = FALSE, population = ".all")
  },
  posterior_rank_probs = function(fit) {
    posterior_rank_probs(fit, lower_better = FALSE, population = ".all")
  },
  print.mlumr_fit = function(fit) print(fit),
  print.mlumr_mi_fit = function(fit) print(fit),
  summary.mlumr_fit = function(fit) summary(fit),
  summary.mlumr_mi_fit = function(fit) summary(fit),
  prior_summary = function(fit) prior_summary(fit),
  prior_summary.mlumr_fit = function(fit) prior_summary(fit),
  prior_summary.mlumr_mi_fit = function(fit) prior_summary(fit),
  # "not applicable" for the families of this file; ordered fits are read in
  # test-ordered-diagnostics.R.
  check_row_fit = function(fit) check_row_fit(fit),
  check_diagnostics = function(fit) check_diagnostics(fit),
  check_binomial2 = function(fit) check_binomial2(fit),
  check_identification = function(fit) check_identification(fit),
  nominal_independence = function(fit) nominal_independence(fit),
  # Every second-shape fit of these tests has hierarchical intercepts.
  plot_study_intercepts = function(fit) invisible(plot_study_intercepts(fit)),
  # The program is replaced by functions of the Stan data: a mocked fit's
  # draws are not the program's.
  check_resolution = function(fit) {
    if (!requireNamespace("loo", quietly = TRUE)) return(invisible(NULL))
    testthat::local_mocked_bindings(.resolution_stan_engine = .rc_engine(),
                                    .package = "mlumr")
    check_resolution(.consumer_draws(fit), min_ess = 0)
  },
  calculate_dic = function(fit) calculate_dic(.consumer_draws(fit)),
  calculate_loo = function(fit) {
    suppressWarnings(calculate_loo(.consumer_draws(fit)))
  },
  calculate_waic = function(fit) {
    suppressWarnings(calculate_waic(.consumer_draws(fit)))
  },
  compare_models = function(fit) {
    fit <- .consumer_draws(fit)
    suppressWarnings(compare_models(fit, fit))
  },
  bayes_R2 = function(fit) suppressMessages(bayes_R2(.consumer_draws(fit))),
  bayes_R2.mlumr_fit = function(fit) {
    suppressMessages(bayes_R2(.consumer_draws(fit)))
  },
  bayes_R2.mlumr_mi_fit = function(fit) {
    suppressMessages(bayes_R2(.consumer_draws(fit)))
  },
  loo_R2 = function(fit) {
    suppressMessages(suppressWarnings(loo_R2(.consumer_draws(fit))))
  },
  loo_R2.mlumr_fit = function(fit) {
    suppressMessages(suppressWarnings(loo_R2(.consumer_draws(fit))))
  },
  loo_R2.mlumr_mi_fit = function(fit) {
    suppressMessages(suppressWarnings(loo_R2(.consumer_draws(fit))))
  },
  `loo::loo_predictive_metric.mlumr_fit` = function(fit) {
    suppressMessages(suppressWarnings(loo::loo_predictive_metric(.consumer_draws(fit))))
  },
  `loo::loo_predictive_metric.mlumr_mi_fit` = function(fit) {
    suppressMessages(suppressWarnings(loo::loo_predictive_metric(.consumer_draws(fit))))
  },
  # The refits repeat the warnings the fit gave.
  prior_sensitivity = function(fit) {
    suppressWarnings(prior_sensitivity(fit, prior_beta_scales = 1,
                                       verbose = FALSE,
                                       estimand = list(population = ".all")))
  },
  integration_sensitivity = function(fit) {
    suppressWarnings(integration_sensitivity(
      fit, cor_scale = 0, verbose = FALSE,
      estimand = list(population = ".all")
    ))
  },
  # Built, not drawn: the mocked fit has one draw, too few for a density.
  plot_prior_posterior = function(fit) invisible(plot_prior_posterior(fit)),
  # Fits of counts only; other families are refused by name, whatever the
  # shape of the data.
  fitted_rate = function(fit) {
    one <- if (inherits(fit, "mlumr_mi_fit")) fit$fits[[1L]] else fit
    if (.is_count_family(one$family)) return(fitted_rate(fit))
    testthat::expect_error(fitted_rate(fit), "fitted_rate() reads fits of counts",
                           fixed = TRUE)
  },
  "priorsense::log_prior_draws.mlumr_fit" = function(fit) {
    log_prior_draws.mlumr_fit(fit)
  },
  "priorsense::log_lik_draws.mlumr_fit" = function(fit) {
    log_lik_draws.mlumr_fit(fit)
  },
  "priorsense::create_priorsense_data.mlumr_fit" = function(fit) {
    if (inherits(fit, "mlumr_mi_fit") ||
          requireNamespace("priorsense", quietly = TRUE)) {
      create_priorsense_data.mlumr_fit(fit)
    }
  },
  "priorsense::create_priorsense_data.mlumr_mi_fit" = function(fit) {
    create_priorsense_data.mlumr_mi_fit(fit)
  }
)

# Working entries that refuse a fit to imputed data in either shape, naming
# `fit$fits[[k]]`.
.consumers_imputed_refused <- c(
  "calculate_dic", "calculate_loo", "calculate_waic", "compare_models",
  "bayes_R2", "bayes_R2.mlumr_fit", "bayes_R2.mlumr_mi_fit", "loo_R2",
  "loo_R2.mlumr_fit", "loo_R2.mlumr_mi_fit",
  "loo::loo_predictive_metric.mlumr_fit", "loo::loo_predictive_metric.mlumr_mi_fit",
  "prior_sensitivity",
  "integration_sensitivity", "plot_prior_posterior", "plot_study_intercepts",
  "priorsense::log_prior_draws.mlumr_fit",
  "priorsense::log_lik_draws.mlumr_fit",
  "priorsense::create_priorsense_data.mlumr_fit",
  "priorsense::create_priorsense_data.mlumr_mi_fit"
)

# A mocked fit has one draw of zeros; the criteria need draws whose pointwise
# log likelihood is the program's, and real fits carry `phi[1]`. A fit to
# imputed data is passed on as it is.
.consumer_draws <- function(fit) {
  if (!inherits(fit, "mlumr_fit")) return(fit)
  fit <- .estimand_draws(fit, 200L)
  if (!is.null(fit$draws[["inv_sqrt_phi[1]"]])) {
    fit$draws[["phi[1]"]] <- 1 / fit$draws[["inv_sqrt_phi[1]"]]^2
  }
  fit
}

# Exports that take data, priors, distribution parameters, or the output of a
# function above, and never an mlumr_fit.
.consumers_no_fit <- c(
  "add_integration", "categorical", "check_integration", "combine_data",
  "compare_populations",
  "dbern", "default_prior_aux", "imputations", "default_prior_beta",
  "default_prior_dispersion", "default_prior_intercept", "default_prior_sigma",
  "default_prior_aux_reg", "default_prior_aux_reg_smooth",
  "default_prior_smooth", "default_prior_trt", "dgamma", "distr", "dlogitnorm", "geom_km",
  "make_knots", "mlumr", "mlumr_engine", "mlumr_forest", "naive",
  "pbern",
  "pgamma", "plogitnorm", "prior_cauchy", "prior_exponential", "prior_flat",
  "prior_log_student_t", "prior_lognormal", "prior_normal", "prior_student_t",
  "qbern", "qgamma", "qgent", "qlogitnorm", "qlogt",
  "set_agd", "set_agd_surv", "set_ipd", "set_strata", "stc",
  "unnest_integration",
  "plot.mlumr_conditional_effects", "plot.mlumr_marginal_effects",
  "plot.mlumr_population_comparison", "plot.mlumr_prediction",
  "print.mlumr_marginal_effects", "print.mlumr_prediction",
  "print.mlumr_rank_probs",
  "print.mlumr_ranks", "plot.mlumr_rank_probs", "plot.mlumr_ranks",
  "print.mlumr_agd_surv", "print.mlumr_binomial2_check",
  "print.mlumr_categorical", "print.mlumr_data",
  "print.mlumr_dic", "print.mlumr_fitted_rate", "print.mlumr_psis_loo",
  "print.mlumr_resolution", "print.mlumr_row_fit",
  "print.mlumr_imputations", "print.mlumr_mi_data", "print.mlumr_mi_ipd",
  "print.mlumr_naive", "print.mlumr_naive_network",
  "print.mlumr_nominal_independence",
  "print.mlumr_population_comparison", "print.mlumr_stc",
  "print.mlumr_stc_network",
  "print.summary.mlumr_data", "prior_summary.default", "summary.mlumr_data",
  "summary.mlumr_mi_data", "summary.mlumr_naive",
  "summary.mlumr_naive_network", "summary.mlumr_stc",
  "summary.mlumr_stc_network"
)

# Exports and S3 methods named in NAMESPACE, as `name` or `generic.class`.
.namespace_entries <- function() {
  lines <- readLines(system.file("NAMESPACE", package = "mlumr"))
  exports <- sub("^export\\((.*)\\)$", "\\1", grep("^export\\(", lines,
                                                   value = TRUE))
  methods <- grep("^S3method\\(", lines, value = TRUE)
  methods <- sub("^S3method\\(([^,]+),([^)]+)\\)$", "\\1.\\2", methods)
  c(exports, methods)
}

test_that("every export is classified for fits of the second shape", {
  known <- c(names(.consumers_refusing), names(.consumers_working),
             .consumers_no_fit)
  entries <- .namespace_entries()
  expect_identical(setdiff(entries, known), character(0))
  expect_identical(setdiff(known, entries), character(0))
})

test_that("print, summary, prior_summary, the checks and the estimands take a second-shape fit", {
  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  for (family in c("binomial", "normal", "negbinomial")) {
    sim <- .sim_several(family, "hierarchical")
    fit <- suppressWarnings(.several_fit(
      sim$data, model = "relaxed", relax = "x1",
      slope_class = c(A = "k1", B = "k2", C = "k2"),
      intercepts = "hierarchical", prior_het = prior_normal(0, 0.5)
    ))
    for (name in names(.consumers_working)) {
      expect_no_error(utils::capture.output(.consumers_working[[name]](fit)),
                      message = paste(family, name))
    }
    printed <- utils::capture.output(print(fit))
    expect_true(any(grepl("hierarchical", printed)))
    expect_true(any(grepl("S1 \\(A\\)", printed)))
    expect_true(any(grepl("B vs A", printed)))
    expect_true(any(grepl("between-study SD", printed)))
    expect_false(any(grepl("Index|Comparator", printed)))
    expect_true(any(grepl("check_identification()", printed, fixed = TRUE)))
    summ <- utils::capture.output(summary(fit))
    expect_true(any(grepl("check_identification() names the studies", summ,
                          fixed = TRUE)))
    expect_true(any(grepl("x2: k1, k2", summ, fixed = TRUE)))
    expect_true(any(grepl("x1: k2", summ, fixed = TRUE)))
    expect_true(any(grepl("Identification:", summ, fixed = TRUE)))
    if (family == "normal") expect_true(any(grepl("Residual SD", summ)))
    if (family == "negbinomial") expect_true(any(grepl("Dispersion", summ)))
    priors <- utils::capture.output(prior_summary(fit))
    expect_true(any(grepl("Mean intercept of the first treatment (mu_0)",
                          priors, fixed = TRUE)))
    expect_true(any(grepl("Treatment differences (d_trt)", priors,
                          fixed = TRUE)))
    expect_true(any(grepl("Between-study SD (tau, half-normal", priors,
                          fixed = TRUE)))
    expect_false(any(grepl("mu_index|comparator", priors)))
  }
  sim <- .sim_several("binomial", "treatment")
  fit <- .several_fit(sim$data, model = "spfa", intercepts = "treatment")
  printed <- utils::capture.output(print(fit))
  expect_true(any(grepl("one per treatment", printed)))
  expect_false(any(grepl("tau|d_trt", printed)))
  priors <- utils::capture.output(prior_summary(fit))
  expect_true(any(grepl("Intercepts (mu, one per treatment)", priors,
                        fixed = TRUE)))
  expect_false(any(grepl("d_trt|tau", priors)))
})

test_that("the same consumers take a fit to imputed second-shape data", {
  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  expect_warning(
    fit <- .several_fit(.several_imputed(), model = "spfa",
                        intercepts = "hierarchical",
                        prior_het = prior_normal(0, 0.5)),
    "Zhou and Reiter", fixed = TRUE
  )
  expect_s3_class(fit, "mlumr_mi_fit")
  expect_identical(env$calls, 2L)
  for (name in setdiff(names(.consumers_working),
                       .consumers_imputed_refused)) {
    expect_no_error(utils::capture.output(.consumers_working[[name]](fit)),
                    message = name)
  }
  for (name in .consumers_imputed_refused) {
    what <- sub("\\.mlumr_(mi_)?fit$", "", sub("^(loo|priorsense)::", "", name))
    expect_error(.consumers_working[[name]](fit), paste0(
      what, "() does not take a fit to multiply imputed data"
    ), fixed = TRUE, info = name)
  }
})

test_that("the intercept headings count arms, not studies", {
  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  # A two-arm aggregate study beside two single-arm studies: three studies,
  # four intercepts. B has two studies, for the hierarchical intercepts.
  dat <- suppressMessages(combine_data(
    .net_ipd("A", "S1", 30),
    list(.net_agd(rbind(.net_agd_frame("B", "S2", 0.1, 0.5),
                        .net_agd_frame("C", "S2", 0.2, 0.4))),
         .net_agd(.net_agd_frame("B", "S3", -0.1, 0.6)))
  ))
  dat <- do.call(.net_integrate, c(list(dat), .net_distr()))
  for (intercepts in c("study", "hierarchical")) {
    fit <- suppressWarnings(.several_fit(
      dat, model = "spfa", intercepts = intercepts,
      prior_het = if (intercepts == "hierarchical") prior_normal(0, 0.5)
    ))
    expect_identical(fit$layout$n_mu, 4L)
    printed <- utils::capture.output(print(fit))
    heading <- grep("^Intercepts:", printed, value = TRUE)
    expect_match(heading, "one per study arm", fixed = TRUE)
    expect_false(grepl("one per study \\(", heading))
    expect_true(any(grepl("S2 (B)", printed, fixed = TRUE)))
    expect_true(any(grepl("S2 (C)", printed, fixed = TRUE)))
  }
  fit <- .several_fit(dat, model = "spfa")
  priors <- utils::capture.output(prior_summary(fit))
  expect_true(any(grepl("Intercepts (mu, one per study arm)", priors,
                        fixed = TRUE)))
})
