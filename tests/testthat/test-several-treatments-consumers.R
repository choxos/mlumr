# Every exported function that takes a fit either works on a fit of data with
# more than two treatments or studies, or refuses it by name. The inventory is
# read from NAMESPACE, so a new export fails here until it is classified.

# Exports and registered methods that take an mlumr_fit, by what they do with
# one of the second shape. Each entry calls the function on `fit`.
.consumers_refusing <- list(
  predict.mlumr_fit = function(fit) predict(fit),
  marginal_effects = function(fit) marginal_effects(fit),
  conditional_effects = function(fit) conditional_effects(fit),
  conditional_predict = function(fit) conditional_predict(fit),
  calculate_dic = function(fit) calculate_dic(fit),
  calculate_loo = function(fit) calculate_loo(fit),
  calculate_waic = function(fit) calculate_waic(fit),
  compare_models = function(fit) compare_models(fit, fit),
  bayes_R2 = function(fit) bayes_R2(fit),
  bayes_R2.mlumr_fit = function(fit) bayes_R2(fit),
  loo_R2 = function(fit) loo_R2(fit),
  loo_R2.mlumr_fit = function(fit) loo_R2(fit),
  prior_sensitivity = function(fit) prior_sensitivity(fit),
  integration_sensitivity = function(fit) integration_sensitivity(fit),
  plot_prior_posterior = function(fit) plot_prior_posterior(fit),
  check_identification = function(fit) check_identification(fit)
)

# The ones that take such a fit in this version.
.consumers_working <- list(
  print.mlumr_fit = function(fit) print(fit),
  summary.mlumr_fit = function(fit) summary(fit),
  prior_summary = function(fit) prior_summary(fit),
  prior_summary.mlumr_fit = function(fit) prior_summary(fit),
  check_diagnostics = function(fit) check_diagnostics(fit)
)

# A fit object of the second shape: its data are what the refusals read.
.network_consumer_fit <- function() {
  d <- .net_distr()
  dat <- .net_integrate(.net_data(), x1 = d$x1, x2 = d$x2)
  structure(list(data = dat, family = "binomial", model = "spfa"),
            class = c("mlumr_fit", "list"))
}

# Exports that take data, priors, distribution parameters, or the output of a
# function above, and never an mlumr_fit.
.consumers_no_fit <- c(
  "add_integration", "check_integration", "combine_data", "compare_populations",
  "dbern", "default_prior_aux", "default_prior_beta",
  "default_prior_dispersion", "default_prior_intercept", "default_prior_sigma",
  "default_prior_smooth", "default_prior_trt", "dgamma", "distr", "dlogitnorm", "geom_km",
  "make_knots", "mlumr", "mlumr_engine", "mlumr_forest", "naive", "pbern",
  "pgamma", "plogitnorm", "prior_cauchy", "prior_exponential", "prior_normal",
  "prior_student_t", "qbern", "qgamma", "qgent", "qlogitnorm", "qlogt",
  "set_agd", "set_agd_surv", "set_ipd", "stc", "unnest_integration",
  "plot.mlumr_conditional_effects", "plot.mlumr_marginal_effects",
  "plot.mlumr_population_comparison", "plot.mlumr_prediction",
  "print.mlumr_agd_surv", "print.mlumr_data", "print.mlumr_dic",
  "print.mlumr_naive", "print.mlumr_population_comparison", "print.mlumr_stc",
  "print.summary.mlumr_data", "prior_summary.default", "summary.mlumr_data",
  "summary.mlumr_naive", "summary.mlumr_stc"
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

# Each call is caught on its own, so every function is checked.
.expect_not_available <- function(expr, what) {
  msg <- tryCatch({
    force(expr)
    "returned without an error"
  }, error = conditionMessage)
  expect_match(msg, paste0(
    "^", what, "\\(\\) is not available yet for fits to data with more than ",
    "two treatments or studies"
  ), label = what)
}

test_that("every export is classified for fits of the second shape", {
  known <- c(names(.consumers_refusing), names(.consumers_working),
             .consumers_no_fit)
  entries <- .namespace_entries()
  expect_identical(setdiff(entries, known), character(0))
  expect_identical(setdiff(known, entries), character(0))
})

test_that("the consumers not converted yet refuse a second-shape fit by name", {
  fit <- .network_consumer_fit()
  for (name in names(.consumers_refusing)) {
    what <- sub("\\.mlumr_fit$", "", name)
    .expect_not_available(.consumers_refusing[[name]](fit), what)
  }
})
