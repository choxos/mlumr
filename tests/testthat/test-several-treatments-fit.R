# mlumr() on data with more than two treatments or studies: what reaches the
# backend under each intercept mode and slope rule, what the fit stores, and
# what is refused. The backend is replaced; the compiled program checks the
# Stan data it is sent (`chains = 0`) and reports the variable names.

.slope_class_abc <- c(A = "k1", B = "k2", C = "k2")

test_that("each intercept mode and slope rule reaches the backend with its layout", {
  sim <- .sim_several("binomial", "study")
  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  het <- prior_normal(0, 0.5)
  study_trt <- c(1L, 2L, 1L, 2L, 3L, 3L)

  # Study intercepts, shared slopes: one intercept per study, IPD first.
  fit <- .several_fit(sim$data, model = "spfa")
  sd <- env$stan_data
  expect_identical(env$model_name, "mlumr_binary")
  expect_identical(sd$n_mu, 6L)
  expect_identical(as.integer(sd$trt_of_mu), study_trt)
  expect_identical(as.integer(sd$mu_ipd), rep(1:2, c(150L, 150L)))
  expect_identical(as.integer(sd$mu_agd), 3:6)
  expect_identical(c(sd$n_slope, sd$hierarchical), c(1L, 0L))
  expect_identical(unname(sd$slope_map), matrix(1:2, 1L))
  expect_identical(c(sd$n_effect, sd$n_delta), c(0L, 0L))
  expect_identical(sd$n_pop, 6L)

  # Treatment intercepts, x1 relaxed: one intercept and one x1 slope per
  # treatment, one shared x2 slope.
  fit <- .several_fit(sim$data, model = "relaxed", relax = "x1",
                      intercepts = "treatment")
  sd <- env$stan_data
  expect_identical(sd$n_mu, 3L)
  expect_identical(as.integer(sd$trt_of_mu), 1:3)
  expect_identical(as.integer(sd$mu_agd), c(1L, 2L, 3L, 3L))
  expect_identical(as.integer(sd$slope_of_mu), 1:3)
  expect_identical(unname(sd$slope_map), cbind(c(1L, 3L, 4L), 2L))

  # Hierarchical intercepts, slopes by class: B and C share theirs.
  fit <- suppressWarnings(.several_fit(
    sim$data, model = "relaxed", slope_class = .slope_class_abc,
    intercepts = "hierarchical", prior_het = het
  ))
  sd <- env$stan_data
  expect_identical(sd$n_mu, 6L)
  expect_identical(c(sd$hierarchical, sd$n_trt), c(1L, 3L))
  expect_identical(as.integer(sd$trt_of_mu), study_trt)
  expect_identical(as.integer(sd$slope_of_mu), c(1L, 2L, 1L, 2L, 2L, 2L))
  expect_identical(unname(sd$slope_map), matrix(1:4, 2L, byrow = TRUE))
  expect_identical(c(sd$prior_het_location, sd$prior_het_scale,
                     sd$prior_het_dist), c(0, 0.5, 0))
  # Every slope group takes the `prior_beta` fields, normal(0, 2.5).
  expect_identical(sd$prior_slope_mean, matrix(0, 2L, 2L))
  expect_identical(sd$prior_slope_sd, matrix(2.5, 2L, 2L))
  expect_identical(as.integer(sd$prior_slope_dist), c(0L, 0L))
  # The default treatment difference prior, normal(0, 10).
  expect_identical(c(sd$prior_trt_mean, sd$prior_trt_sd, sd$prior_trt_dist),
                   c(0, 10, 0))
  expect_true(all(c("mu_0[1]", "d_trt[1]", "d_trt[2]", "tau[1]", "z_mu[6]") %in%
                    fit$summary$variable))
})

test_that("every family of the second shape reaches its program", {
  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  programs <- c(binomial = "mlumr_binary", normal = "mlumr_normal",
                poisson = "mlumr_poisson", negbinomial = "mlumr_poisson")
  for (family in names(programs)) {
    sim <- .sim_several(family, "study")
    fit <- .several_fit(sim$data, model = "spfa")
    expect_identical(env$model_name, programs[[family]], label = family)
    expect_identical(env$stan_data$n_mu, 6L, label = family)
    if (family %in% c("poisson", "negbinomial")) {
      expect_identical(env$stan_data$overdispersed,
                       as.integer(family == "negbinomial"), label = family)
    }
  }
})

test_that("a second-shape fit keeps the program's names and stores its layout", {
  sim <- .sim_several("binomial", "study")
  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  fit <- .several_fit(sim$data, model = "spfa")
  vars <- fit$summary$variable
  expect_true(all(c("mu[1]", "mu[6]", "beta[1,1]", "beta[1,2]", "p_pop[6,6]",
                    "log_lik_ipd[300]", "log_lik_agd[4]") %in% vars))
  expect_false(any(grepl("index|comparator|^lor|^rd|^rr", vars)))
  expect_identical(colnames(fit$draws)[colnames(fit$draws) %in% vars],
                   vars[vars %in% colnames(fit$draws)])
  expect_s3_class(fit$layout, "mlumr_layout")
  expect_identical(fit$layout$mu$study, c("S1", "S3", "S2", "S4", "S5", "S6"))
  expect_identical(fit$model_controls[c("intercepts", "relax", "slope_class")],
                   list(intercepts = "study", relax = NULL, slope_class = NULL))
  expect_null(fit$priors$beta_comparator)
  expect_false(any(c("trt", "het") %in% names(fit$priors)))

  fit <- suppressWarnings(.several_fit(sim$data, model = "spfa",
                                       intercepts = "hierarchical",
                                       prior_het = prior_normal(0, 0.5)))
  expect_identical(fit$priors$het, prior_normal(0, 0.5))
  expect_identical(fit$priors$trt, default_prior_trt())
  expect_identical(fit$model_controls$intercepts, "hierarchical")
})

test_that("the default treatment difference prior is in outcome units for normal identity", {
  sim <- .sim_several("normal", "hierarchical")
  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  fit <- suppressWarnings(.several_fit(sim$data, model = "spfa",
                                       intercepts = "hierarchical",
                                       prior_het = prior_normal(0, 0.5)))
  sd <- env$stan_data
  expect_gt(sd$prior_trt_sd, 10)
  expect_identical(sd$prior_trt_sd, sd$prior_intercept_sd)
  expect_identical(fit$priors$trt_resolved$sd, sd$prior_trt_sd)
  # A prior written out is used as given.
  fit <- suppressWarnings(.several_fit(sim$data, model = "spfa",
                                       intercepts = "hierarchical",
                                       prior_trt = prior_normal(0, 2),
                                       prior_het = prior_normal(0, 0.5)))
  expect_identical(env$stan_data$prior_trt_sd, 2)
})

test_that("data of the second shape need a stated slope rule", {
  sim <- .sim_several("binomial", "study")
  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  expect_error(.several_fit(sim$data), "need `model`")
  expect_null(env$calls)
})

test_that("an unidentified slope stops the fit, naming group, covariate and fixes", {
  d <- .net_distr()
  dat <- .net_integrate(.net_data(c_rows = 1L), x1 = d$x1, x2 = d$x2)
  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  err <- expect_error(.several_fit(dat, model = "relaxed"),
                      "do not identify these slopes")
  expect_match(conditionMessage(err), "group 'C', covariate x1", fixed = TRUE)
  expect_match(conditionMessage(err), "group 'C', covariate x2", fixed = TRUE)
  expect_match(conditionMessage(err), "single row")
  for (fix in c("model = \"spfa\"", "`slope_class`", "`relax`",
                "intercepts = \"treatment\"", "subgroup rows")) {
    expect_match(conditionMessage(err), fix, fixed = TRUE)
  }
  expect_null(env$calls)
})

test_that("hierarchical intercepts warn once when few studies repeat a treatment", {
  sim <- .sim_several("binomial", "hierarchical")
  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  warnings <- character(0)
  withCallingHandlers(
    .several_fit(sim$data, model = "spfa", intercepts = "hierarchical",
                 prior_het = prior_normal(0, 0.5)),
    warning = function(w) {
      warnings <<- c(warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  few <- grepl("beyond the first of each treatment", warnings)
  expect_identical(sum(few), 1L)
  expect_match(warnings[few], "here 3 in all", fixed = TRUE)
})

test_that("hierarchical intercepts are refused without replication or prior_het", {
  d <- .net_distr()
  one_each <- .net_integrate(combine_data(
    ipd = list(.net_ipd("A", "S1", 30), .net_ipd("B", "S2", 20, shift = 0.3)),
    agd = list(.net_agd(.net_c_rows(3L)))
  ), x1 = d$x1, x2 = d$x2)
  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  expect_error(.several_fit(one_each, model = "spfa",
                            intercepts = "hierarchical",
                            prior_het = prior_normal(0, 0.5)),
               "need a treatment with two or more studies")
  sim <- .sim_several("binomial", "hierarchical")
  err <- expect_error(.several_fit(sim$data, model = "spfa",
                                   intercepts = "hierarchical"),
                      "needs `prior_het`")
  expect_match(conditionMessage(err), "no default")
  expect_error(.several_fit(sim$data, model = "spfa",
                            intercepts = "hierarchical",
                            prior_trt = prior_exponential(1),
                            prior_het = prior_normal(0, 0.5)),
               "prior_trt does not support exponential")
  expect_null(env$calls)
})

test_that("priors that do not apply to the data are refused or ignored", {
  sim <- .sim_several("binomial", "study")
  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  expect_error(.several_fit(sim$data, model = "spfa",
                            prior_beta_comparator = prior_normal(0, 1)),
               "`prior_beta` is the prior of the slopes of every group")
  .several_fit(sim$data, model = "spfa")
  plain <- env$stan_data
  expect_warning(
    .several_fit(sim$data, model = "spfa", prior_trt = prior_normal(0, 2),
                 prior_het = prior_normal(0, 0.5)),
    "which this fit does not have, so they are ignored"
  )
  expect_identical(env$stan_data, plain)
})

test_that("aggregate data alone are fitted where the table identifies them", {
  d <- .net_distr()
  agd_only <- .net_integrate(combine_data(agd = list(
    .net_agd(.net_c_rows(3L)),
    .net_agd(.net_agd_frame("B", "S4", 0.1, 0.5, n = 80, r = 30))
  )), x1 = d$x1, x2 = d$x2)
  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  # Study C's three rows identify the shared slopes within the study.
  fit <- .several_fit(agd_only, model = "spfa")
  expect_true(all(fit$layout$identification$identified))
  expect_identical(env$stan_data$n_ipd, 0L)
})

test_that("two-treatment data take intercepts = \"treatment\" and nothing else new", {
  d <- .net_distr()
  dat <- .net_integrate(.net_classic(), x1 = d$x1, x2 = d$x2)
  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  fit <- .several_fit(dat, model = "spfa")
  plain <- env$stan_data
  expect_null(fit$layout)
  expect_identical(names(fit$model_controls), c("center", "qr", "optimization"))
  expect_true(all(c("mu_index", "mu_comparator") %in% fit$summary$variable))

  .several_fit(dat, model = "spfa", intercepts = "treatment")
  expect_identical(env$stan_data, plain)
  expect_warning(.several_fit(dat, model = "spfa",
                              prior_het = prior_normal(0, 0.5)),
                 "so they are ignored")
  expect_identical(env$stan_data, plain)
  calls <- env$calls
  expect_error(.several_fit(dat, intercepts = "study"))
  expect_error(.several_fit(dat, intercepts = "hierarchical",
                            prior_het = prior_normal(0, 0.5)))
  expect_error(.several_fit(dat, model = "relaxed", relax = "x1"))
  expect_error(.several_fit(dat, model = "relaxed",
                            slope_class = c(A = "k", B = "k")))
  expect_identical(env$calls, calls)
})
