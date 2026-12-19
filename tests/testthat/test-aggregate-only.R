# mlumr() on data of the second shape that hold aggregate sources only, and
# what each function that reads such data or such a fit does. No sampler
# runs: the backend is replaced (helper-aggregate-only.R). The Stan-guarded
# fits are in test-aggregate-only-stan.R.

# ---- the fit and its Stan data ---------------------------------------------

test_that("Stan data of aggregate data alone equal those built by hand", {
  sim <- .agd_only_sim("binomial", n_int = 8L,
                       n = c(300, 420, 360, 500, 280, 440))
  dat <- sim$data
  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  .agd_only_fit(dat, model = "spfa", intercepts = "treatment")
  sd <- env$stan_data

  agd <- dat$agd$data
  K <- nrow(agd)
  M <- 8L
  covs <- c("x1", "x2")
  n <- as.integer(agd$.n)
  means <- cbind(agd$x1_mean, agd$x2_mean)
  center <- colSums(means * n) / sum(n)
  x_int <- dat$integration_points
  for (j in 1:2) x_int[, , j] <- x_int[, , j] - center[[j]]
  mu_agd <- match(agd$.trt, c("A", "B", "C"))
  xq_int <- array(0, c(K, M, 5L))
  for (k in seq_len(K)) {
    xq_int[k, , mu_agd[[k]]] <- 1
    xq_int[k, , 4:5] <- x_int[k, , ]
  }
  hand <- list(
    n_ipd = 0L, n_cov = 2L,
    X_ipd = matrix(numeric(0), 0L, 2L, dimnames = list(NULL, covs)),
    n_agd_rows = K, n_int = M, X_int = x_int,
    prior_intercept_mean = 0, prior_intercept_sd = 10,
    prior_intercept_dist = 0L, prior_intercept_df = 3,
    prior_beta_mean = as.array(c(0, 0)), prior_beta_sd = as.array(c(2.5, 2.5)),
    prior_beta_dist = 0L, prior_beta_df = 3,
    prior_beta_comparator_mean = as.array(c(0, 0)),
    prior_beta_comparator_sd = as.array(c(2.5, 2.5)),
    prior_beta_comparator_dist = 0L, prior_beta_comparator_df = 3,
    link = 1L, y_ipd = as.array(integer(0)), n_agd = as.array(n),
    r_agd = as.array(as.integer(agd$.r)), agd_family = 1L,
    E_agd = as.array(numeric(0)), agd_target_weight = as.array(numeric(0)),
    follow_up_ipd = as.array(numeric(0)),
    weighted = 0L, stratified = as.array(integer(0)),
    c_int = matrix(integer(0), 0L, M),
    cov_center = stats::setNames(center, covs),
    qr = 0L, nB = 5L, Xq_ipd = matrix(numeric(0), 0L, 5L), Xq_int = xq_int,
    R_inv = diag(5L), n_mu = 3L, n_slope = 1L, slope_of_mu = c(1L, 1L, 1L),
    mu_ipd = as.array(integer(0)), mu_agd = as.array(mu_agd),
    prior_slope_mean = matrix(0, 1L, 2L), prior_slope_sd = matrix(2.5, 1L, 2L),
    prior_slope_dist = as.array(0L), prior_slope_df = as.array(3),
    n_pop = K, pop_ipd = as.array(integer(0)), pop_agd = as.array(seq_len(K)),
    n_effect = 0L, effect_mu = integer(0), effect_ref = integer(0),
    effect_pop = integer(0), n_delta = 0L,
    delta_slope = as.array(integer(0)), delta_ref = as.array(integer(0)),
    n_slope_par = 2L, slope_map = matrix(1:2, 1L, 2L), hierarchical = 0L,
    n_trt = 3L, trt_of_mu = as.array(1:3)
  )
  for (f in names(hand)) {
    got <- sd[[f]]
    want <- hand[[f]]
    expect_equal(unname(got), unname(want), tolerance = 1e-14, label = f)
    expect_identical(dim(got), dim(want), label = paste(f, "dim"))
    expect_identical(storage.mode(got), storage.mode(want),
                     label = paste(f, "type"))
  }
  expect_identical(names(sd$cov_center), covs)
  expect_identical(colnames(sd$X_ipd), covs)
})

test_that("the default priors of a normal fit take the outcome SD of the rows", {
  sim <- .agd_only_sim("normal", n_int = 8L)
  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  out <- .agd_only_fit(sim$data, model = "spfa", intercepts = "treatment")
  # The SD of the stacked patients, from the rows' summaries.
  agd <- sim$data$agd$data
  n <- agd$.n
  s2 <- agd$.se^2 * n
  ybar <- sum(n * agd$.y) / sum(n)
  sd_y <- sqrt((sum((n - 1) * s2) + sum(n * (agd$.y - ybar)^2)) /
                 (sum(n) - 1))
  sd <- env$stan_data
  expect_equal(sd$prior_intercept_sd, 10 * sd_y, tolerance = 1e-14)
  expect_equal(as.vector(sd$prior_slope_sd), rep(2.5 * sd_y, 2),
               tolerance = 1e-14)
  expect_equal(sd$prior_sigma_scale, 2.5 * sd_y, tolerance = 1e-14)
  expect_equal(out$fit$priors$outcome_sd, sd_y, tolerance = 1e-14)
  expect_output(prior_summary(out$fit), "outcome SD of the aggregate rows",
                fixed = TRUE)
  expect_identical(sd$y_ipd, as.array(numeric(0)))
})

test_that("the outcome SD of the rows is the SD of their stacked patients", {
  withr::local_seed(2026)
  y <- list(stats::rnorm(40, 1, 2), stats::rnorm(25, -0.5, 1),
            stats::rnorm(60, 0.3, 1.5))
  se <- vapply(y, function(v) stats::sd(v) / sqrt(length(v)), 1)
  agd <- data.frame(.n = lengths(y), .y = vapply(y, mean, 1), .se = se)
  expect_equal(.agd_outcome_sd(list(agd = list(data = agd))),
               stats::sd(unlist(y)), tolerance = 1e-12)
})

test_that("the covariate SDs of the rows are those of their declared laws", {
  sim <- .agd_only_sim("binomial", n_int = 8L,
                       n = c(300, 420, 360, 500, 280, 440))
  dat <- sim$data
  # Normal laws: the mixture of N(m_k, s_k^2) weighted by the patients, in
  # closed form; the quadrature of 4096 bins understates a normal variance
  # by 3.2e-4 of itself.
  agd <- dat$agd$data
  n <- agd$.n
  closed <- vapply(c("x1", "x2"), function(cv) {
    m <- agd[[paste0(cv, "_mean")]]
    s <- agd[[paste0(cv, "_sd")]]
    xbar <- sum(n * m) / sum(n)
    sqrt(sum(n * (s^2 + (m - xbar)^2)) / sum(n))
  }, 1)
  expect_equal(.agd_pooled_covariate_sds(dat), closed, tolerance = 1e-3)
  # And autoscaling divides by them.
  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  .agd_only_fit(dat, model = "spfa", intercepts = "treatment",
                prior_beta = prior_normal(0, 1, autoscale = "scale"))
  expect_equal(as.vector(env$stan_data$prior_slope_sd),
               unname(1 / .agd_pooled_covariate_sds(dat)), tolerance = 1e-14)
})

test_that("the reference SDs do not move with the integration points", {
  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  prior_fields <- function(dat) {
    .agd_only_fit(dat, model = "spfa", intercepts = "treatment",
                  prior_beta = prior_normal(0.2, 1,
                                            autoscale = "standardized"))
    env$stan_data[grep("^prior_", names(env$stan_data))]
  }
  base <- .agd_only_sim("normal", n_int = 32L)$data
  ref <- prior_fields(base)
  for (n_int in c(64L, 256L)) {
    again <- .agd_only_sim("normal", n_int = n_int)$data
    expect_identical(prior_fields(again), ref, label = paste("n_int", n_int))
  }
  legacy <- suppressWarnings(add_integration(
    base, n_int = 32L, verbose = FALSE, construction = "legacy",
    x1 = distr(stats::qnorm, mean = x1_mean, sd = x1_sd),
    x2 = distr(stats::qnorm, mean = x2_mean, sd = x2_sd)
  ))
  expect_identical(prior_fields(legacy), ref, label = "legacy construction")
})

test_that("a row given as strata enters the reference by its strata", {
  df <- data.frame(trt = c("A", "B"), study = c("S1", "S2"), n = c(100, 80),
                   r = c(30, 20), male_mean = c(0.4, 0.5),
                   age_mean = c(0.1, 0.2), age_sd = c(0.2, 0.3))
  src <- lapply(split(df, df$study), function(x) {
    set_agd(x, "trt", outcome_n = "n", outcome_r = "r",
            cov_means = c("male_mean", "age_mean"), cov_sds = c(NA, "age_sd"),
            study = "study")
  })
  # Row 1 of S1: 60 patients at (0, 0) and 40 at (1, 0.25).
  src[[1]] <- suppressWarnings(set_strata(src[[1]], .strata_table()))
  dat <- .strata_integrate(combine_data(agd = unname(src)), n_int = 16L)
  mo <- .agd_row_moments(dat)
  expect_equal(unname(mo$mean[1, ]), c(0.4, 0.1), tolerance = 1e-14)
  expect_equal(unname(mo$var[1, ]), c(0.24, 0.24 * 0.25^2), tolerance = 1e-14)
})

test_that("a one-way subgroup table enters the reference as its arm", {
  df <- data.frame(trt = c("A", "A", "A", "B"),
                   study = c("S1", "S1", "S1", "S2"),
                   sub = c(NA, "x2 == 0", "x2 == 1", NA),
                   n = c(200, 140, 60, 150), r = c(60, 35, 25, 40),
                   x1_mean = c(-0.4, NA, NA, 0.3), x1_sd = c(1, NA, NA, 0.8),
                   x2_mean = c(0.3, NA, NA, 0.6))
  make <- function(d, subgroup) {
    src <- lapply(split(d, d$study), function(x) {
      args <- list(x, "trt", outcome_n = "n", outcome_r = "r",
                   cov_means = c("x1_mean", "x2_mean"),
                   cov_sds = c("x1_sd", NA),
                   cov_types = c("continuous", "binary"), study = "study")
      if (subgroup && any(!is.na(x$sub))) args$subgroup <- "sub"
      do.call(set_agd, args)
    })
    suppressMessages(suppressWarnings(add_integration(
      combine_data(agd = unname(src)), n_int = 16L, verbose = FALSE,
      x1 = distr(stats::qnorm, mean = x1_mean, sd = x1_sd),
      x2 = distr(qbern, prob = x2_mean)
    )))
  }
  table <- make(df, TRUE)
  overall <- make(df[!(df$sub %in% c("x2 == 0", "x2 == 1")), ], FALSE)
  expect_identical(nrow(table$agd$data), 3L)
  expect_equal(.agd_pooled_covariate_sds(table),
               .agd_pooled_covariate_sds(overall), tolerance = 1e-14)
})

test_that("the weights of the rows' reference are the center's, by family", {
  for (family in c("binomial", "normal", "poisson", "negbinomial")) {
    sim <- .agd_only_sim(family, n_int = 8L)
    env <- new.env()
    local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                          .package = "mlumr")
    .agd_only_fit(sim$data, model = "spfa", intercepts = "treatment")
    sd <- env$stan_data
    expect_identical(
      .agd_reference_weights(sim$data, family),
      .agd_center_weights(sd, family, sd$n_agd_rows),
      label = family
    )
    # Without patients the center is the weighted mean of the declared means.
    w <- .agd_reference_weights(sim$data, family)
    means <- cbind(sim$data$agd$data$x1_mean, sim$data$agd$data$x2_mean)
    expect_equal(unname(sd$cov_center), colSums(means * w) / sum(w),
                 tolerance = 1e-14, label = family)
  }
})

test_that("a normal fit without row sizes is refused by name when a prior needs them", {
  sim <- .agd_only_sim("normal", n_int = 8L)
  dat <- sim$data
  dat$agd$data$.n[2] <- NA
  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  expect_error(.agd_only_fit(dat, model = "spfa", intercepts = "treatment"),
               "no size of at least 2")
  expect_null(env$calls)
  # Priors written out need no outcome unit.
  out <- .agd_only_fit(dat, model = "spfa", intercepts = "treatment",
                       prior_intercept = prior_normal(0, 5),
                       prior_beta = prior_normal(0, 1),
                       prior_sigma = prior_normal(0, 1))
  expect_identical(env$stan_data$prior_intercept_sd, 5)
  expect_identical(env$calls, 1L)
})

test_that("with patients the Stan data are those of the code before this change", {
  frozen <- readRDS(test_path("fixtures", "patient-stan-data.rds"))
  cases <- .patient_stan_data_cases()
  expect_identical(names(frozen), names(cases))
  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  for (id in names(cases)) {
    env$stan_data <- NULL
    suppressWarnings(suppressMessages(do.call(mlumr, c(
      list(cases[[id]]$data()), cases[[id]]$args,
      list(chains = 1, iter = 2, warmup = 1, seed = 2026, refresh = 0,
           verbose = FALSE)
    ))))
    now <- env$stan_data
    attributes(now) <- attributes(now)["names"]
    was <- frozen[[id]]
    attributes(was) <- attributes(was)["names"]
    expect_frozen(.qr_sign_convention(now), .qr_sign_convention(was), id)
    expect_identical(names(now), names(was), label = id)
  }
})

# ---- identification ----------------------------------------------------------

test_that("a slope the table does not identify is refused with its message", {
  sim <- .agd_only_sim("binomial", n_int = 8L)
  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  # Study intercepts: each study's one row is absorbed by its intercept.
  err <- expect_error(.agd_only_fit(sim$data, model = "spfa",
                                    intercepts = "study"),
                      "do not identify these slopes")
  expect_match(conditionMessage(err), "single row", fixed = TRUE)
  expect_null(env$calls)
})

test_that("a slope the table does not establish fits with its warning", {
  sim <- .agd_only_sim("binomial", n_int = 8L)
  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  out <- .agd_only_fit(sim$data, model = "relaxed", intercepts = "treatment")
  tab <- out$fit$layout$identification
  expect_true(all(is.na(tab$identified)))
  expect_true(all(vapply(tab$reason, function(r) {
    any(grepl(r, out$warnings, fixed = TRUE))
  }, logical(1))))
  expect_identical(env$calls, 1L)
})

test_that("check_identification() reads aggregate data alone", {
  sim <- .agd_only_sim("binomial", n_int = 8L, strata = TRUE)
  out <- check_identification(sim$data, model = "spfa",
                              intercepts = "treatment", verbose = FALSE)
  expect_true(all(out$parameters$identified))
  expect_identical(unique(out$sources$type), "agd")
  # Study S1's strata inform the slopes within the study.
  s1 <- out$sources[out$sources$study == "S1", ]
  expect_true(all(startsWith(s1$role, "within-study")))
})

test_that("a fit says once which slopes rest on differences between studies", {
  sim <- .agd_only_sim("binomial", n_int = 8L)
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(new.env()),
                        .package = "mlumr")
  out <- .agd_only_fit(sim$data, model = "spfa", intercepts = "treatment",
                       verbose = TRUE)
  hit <- grepl("informed between studies only", out$messages, fixed = TRUE)
  expect_identical(sum(hit), 1L)
  expect_match(out$messages[hit], "`x1` and `x2`", fixed = TRUE)
  # Under study intercepts only the strata of study S1 inform the slopes,
  # within that study: no message.
  strat <- .agd_only_sim("binomial", n_int = 8L, strata = TRUE)
  rows <- .between_study_slopes(
    strat$data, .build_layout(strat$data, model = "spfa",
                              intercepts = "study"), "logit"
  )
  expect_identical(nrow(rows), 0L)
  # With patients under SPFA the slopes rest on the patients.
  several <- .sim_several("binomial", "treatment", n_int = 8L)
  out <- .agd_only_fit(several$data, model = "spfa", intercepts = "treatment",
                       verbose = TRUE)
  expect_false(any(grepl("between studies only", out$messages)))
})

test_that("the residual SD of a normal fit without patients follows its prior", {
  sim <- .agd_only_sim("normal", n_int = 8L)
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(new.env()),
                        .package = "mlumr")
  out <- .agd_only_fit(sim$data, model = "spfa", intercepts = "treatment",
                       verbose = TRUE)
  expect_true(any(grepl("`sigma` follows its prior", out$messages,
                        fixed = TRUE)))
  several <- .sim_several("normal", "treatment", n_int = 8L)
  out <- .agd_only_fit(several$data, model = "spfa", intercepts = "treatment",
                       verbose = TRUE)
  expect_false(any(grepl("follows its prior", out$messages, fixed = TRUE)))
})

test_that("survival data without patients are refused by name", {
  dat <- .agd_only_survival()
  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  expect_error(.agd_only_fit(dat, model = "spfa", intercepts = "treatment",
                             distribution = "weibull", aux_by = ".trt"),
               "does not yet fit survival data without patient-level data")
  expect_null(env$calls)
})

test_that("ordered data without patients are refused by name", {
  cats <- c("none", "mild", "moderate", "severe")
  agd_df <- data.frame(trt = c("A", "B", "C", "A", "B", "C"),
                       study = paste0("S", 1:6),
                       x_mean = c(-0.2, 0.1, 0.3, 0, 0.2, -0.1), x_sd = 1,
                       c1 = c(20, 15, 11, 18, 14, 12),
                       c2 = c(15, 14, 10, 16, 15, 11),
                       c3 = c(9, 10, 12, 8, 11, 13),
                       c4 = c(6, 8, 10, 5, 9, 11))
  agd <- set_agd(agd_df, "trt", family = "ordered",
                 outcome_r = c("c1", "c2", "c3", "c4"), categories = cats,
                 cov_means = "x_mean", cov_sds = "x_sd", study = "study")
  dat <- suppressWarnings(add_integration(
    suppressMessages(combine_data(agd = list(agd))), n_int = 8L,
    verbose = FALSE, x = distr(stats::qnorm, mean = x_mean, sd = x_sd)
  ))
  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  expect_error(.agd_only_fit(dat, model = "spfa", intercepts = "treatment"),
               "does not yet fit ordered data without patient-level data")
  expect_null(env$calls)
})

# ---- functions that read such a fit ------------------------------------------

.agd_only_fits <- function() {
  one <- function(family) {
    sim <- .agd_only_sim(family, n_int = 8L)
    out <- .agd_only_fit(sim$data, model = "spfa", intercepts = "treatment")
    list(data = sim$data, fit = out$fit)
  }
  families <- c("binomial", "normal", "poisson", "negbinomial")
  stats::setNames(lapply(families, one), families)
}

test_that("the reading functions work on a fit without patients", {
  local_mocked_bindings(.mlumr_fit_backend = .agd_only_backend(new.env()),
                        .package = "mlumr")
  for (f in .agd_only_fits()) {
    fit <- f$fit
    family <- fit$family
    expect_output(print(fit), "ML-UMR", info = family)
    expect_output(summary(fit))
    expect_type(check_identification(fit, verbose = FALSE), "list")
    expect_s3_class(compare_populations(f$data), "mlumr_population_comparison")
    for (pop in c("S2", ".agd", ".all")) {
      expect_s3_class(predict(fit, population = pop), "mlumr_prediction")
      expect_s3_class(marginal_effects(fit, population = pop),
                      "mlumr_marginal_effects")
    }
    nd <- data.frame(x1 = c(-0.5, 0, 0.5), x2 = c(0.2, 0, -0.2))
    expect_s3_class(predict(fit, newdata = nd), "mlumr_prediction")
    expect_s3_class(marginal_effects(fit, newdata = nd),
                    "mlumr_marginal_effects")
    expect_s3_class(conditional_effects(fit, newdata = nd[1, ]),
                    "mlumr_conditional_effects")
    expect_s3_class(conditional_predict(fit, newdata = nd[1, ]), "data.frame")
    expect_s3_class(posterior_ranks(fit, population = "S1",
                                    lower_better = TRUE), "mlumr_ranks")
    expect_s3_class(posterior_rank_probs(fit, population = "S1",
                                         lower_better = TRUE),
                    "mlumr_rank_probs")
    for (unit in c("observation", "arm", "study")) {
      loo <- suppressWarnings(calculate_loo(fit, unit = unit))
      expect_s3_class(loo, "psis_loo")
      expect_identical(nrow(loo$pointwise),
                       switch(unit, observation = 6L, arm = 6L, study = 6L))
      expect_s3_class(suppressWarnings(calculate_waic(fit, unit = unit)),
                      "waic")
    }
    expect_s3_class(calculate_dic(fit), "mlumr_dic")
    expect_s3_class(suppressWarnings(compare_models(fit, fit)), "data.frame")
    expect_no_error(suppressMessages(check_diagnostics(fit)))
    expect_output(prior_summary(fit), "Priors for ML-UMR Fit")
    expect_s3_class(plot(marginal_effects(fit, population = "S1")), "ggplot")
    expect_s3_class(plot(predict(fit, population = "S1")), "ggplot")
    expect_s3_class(plot_prior_posterior(fit), "ggplot")
  }
})

test_that("baseline calibration and refits read a fit without patients", {
  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .agd_only_backend(env),
                        .package = "mlumr")
  f <- .agd_only_fits()$binomial
  nd <- data.frame(x1 = c(-0.5, 0, 0.5), x2 = c(0.2, 0, -0.2))
  expect_s3_class(marginal_effects(f$fit, newdata = nd, baseline = 0.4,
                                   baseline_trt = "A"),
                  "mlumr_marginal_effects")
  before <- env$calls
  ps <- suppressWarnings(suppressMessages(prior_sensitivity(
    f$fit, prior_beta_scales = c(1, 2), estimand = list(population = "S1"),
    verbose = FALSE
  )))
  expect_s3_class(ps, "data.frame")
  isens <- suppressWarnings(suppressMessages(integration_sensitivity(
    f$fit, cor_scale = 0.5, estimand = list(population = "S1"),
    verbose = FALSE
  )))
  expect_s3_class(isens, "data.frame")
  expect_gt(env$calls, before)
  # The scenario's correlation does not enter a marginal SD.
  expect_identical(env$stan_data$prior_slope_sd, f$fit$stan_data$prior_slope_sd)
  # Every refit had no patients.
  expect_identical(env$stan_data$n_ipd, 0L)
})

test_that("functions defined on patients refuse a fit without them by name", {
  local_mocked_bindings(.mlumr_fit_backend = .agd_only_backend(new.env()),
                        .package = "mlumr")
  fits <- .agd_only_fits()
  for (f in fits) {
    expect_error(bayes_R2(f$fit), "has no patient-level data")
    expect_error(loo_R2(f$fit), "has no patient-level data")
    expect_error(calculate_loo(f$fit, unit = "aggregate"),
                 "that unit is all of its data")
    expect_error(calculate_waic(f$fit, unit = "aggregate"),
                 "that unit is all of its data")
    err <- expect_error(marginal_effects(f$fit, population = ".ipd"),
                        "this fit has none: every study is aggregate")
    expect_no_match(conditionMessage(err), "every patient-level study),",
                    fixed = TRUE)
    expect_s3_class(naive(f$data), "mlumr_naive_network")
    # No arm has an outcome model: the targeted rows are not available and
    # the crude contrasts are naive()'s.
    res <- suppressWarnings(stc(f$data, population = "S1"))
    expect_identical(unique(res$adjustment[!is.na(res$population)]),
                     "not available")
    out <- utils::capture.output(print(res))
    expect_identical(sum(grepl("No row is adjusted", out, fixed = TRUE)), 1L)
  }
  # Data with patients do not say it.
  several <- .sim_several("binomial", "treatment", n_int = 8L)$data
  out <- utils::capture.output(print(suppressWarnings(
    stc(several, population = "S1")
  )))
  expect_false(any(grepl("No row is adjusted", out, fixed = TRUE)))
  expect_error(marginal_effects(fits$normal$fit, effect = "smd",
                                population = "S1"),
               "follows its prior")
  expect_s3_class(marginal_effects(fits$normal$fit, effect = "md",
                                   population = "S1"),
                  "mlumr_marginal_effects")
})

test_that("multiply imputed data do not apply to aggregate rows", {
  # imputations() completes patients' covariates; set_agd() takes one data
  # frame, so data without patients are never imputed data.
  df <- data.frame(trt = "A", n = 10, r = 3, x1_mean = 0)
  expect_error(set_agd(imputations(list(df, df)), "trt", outcome_n = "n",
                       outcome_r = "r", cov_means = "x1_mean"))
})

test_that("autoscale names the rows when a covariate has no SD without patients", {
  sim <- .agd_only_sim("binomial", n_int = 8L, strata = TRUE)
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(new.env()),
                        .package = "mlumr")
  ref <- .prior_reference_sds(sim$data, "binomial", "logit")
  ref$sd_x[["x2"]] <- 0
  expect_warning(
    stan_prior_fields_beta(prior_normal(0, 1, autoscale = "scale"), 2L,
                           sd_x = ref$sd_x, covariate_names = c("x1", "x2")),
    "no usable empirical SD in the aggregate rows' covariate distributions"
  )
})

test_that("ordered data without patients: mlumr() refuses the family, stc() reads rows", {
  cats <- c("none", "mild", "moderate", "severe")
  arm <- function(counts, trt, study) {
    counts <- matrix(counts, ncol = 4L)
    df <- data.frame(trt = trt, study = study, c1 = counts[, 1],
                     c2 = counts[, 2], c3 = counts[, 3], c4 = counts[, 4],
                     x_mean = 0.1, x_sd = 1)
    set_agd(df, "trt", family = "ordered",
            outcome_r = c("c1", "c2", "c3", "c4"), categories = cats,
            cov_means = "x_mean", cov_sds = "x_sd", study = "study")
  }
  integrate <- function(dat) {
    suppressWarnings(add_integration(
      dat, n_int = 8L, verbose = FALSE,
      x = distr(stats::qnorm, mean = x_mean, sd = x_sd)
    ))
  }
  # A and B in study S1, B again in S2, C in S3.
  dat <- integrate(combine_data(agd = list(
    arm(rbind(c(10, 14, 12, 8), c(5, 10, 12, 9)), c("A", "B"), "S1"),
    arm(c(20, 10, 6, 5), "B", "S2"),
    arm(c(5, 10, 12, 9), "C", "S3")
  )))
  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  ordered <- "does not take ordered categorical outcomes yet"
  expect_error(.agd_only_fit(dat, model = "spfa", intercepts = "treatment"),
               paste("mlumr()", ordered), fixed = TRUE)
  expect_error(check_identification(dat, model = "spfa"),
               paste("check_identification()", ordered), fixed = TRUE)
  expect_null(env$calls)
  # stc() keeps its rows: observed within S1, not available elsewhere, the
  # crude contrasts unadjusted; nothing adjusted, and the printout says why
  # once.
  res <- suppressWarnings(stc(dat, population = "S1"))
  expect_setequal(unique(res$adjustment),
                  c("observed", "not available", "unadjusted"))
  expect_false(any(res$adjustment == "adjusted"))
  out <- utils::capture.output(print(res))
  expect_identical(sum(grepl("No row is adjusted", out, fixed = TRUE)), 1L)
  expect_s3_class(suppressWarnings(naive(dat)), "mlumr_naive_network")
})

# Data without patients with a categorical group declared in
# add_integration(): three levels, the reference and g2, g3.
.agd_only_categorical <- function(ordered = TRUE, table = FALSE) {
  rows <- data.frame(trt = rep(c("A", "B", "C"), each = 2L),
                     study = paste0("S", 1:6),
                     n = c(300, 420, 360, 500, 280, 440),
                     r = c(90, 150, 120, 200, 70, 160),
                     x_mean = c(-0.4, 0.3, 0.1, 0.6, -0.2, 0.5), x_sd = 1,
                     g2_mean = c(0.2, 0.3, 0.25, 0.4, 0.35, 0.15),
                     g3_mean = c(0.3, 0.1, 0.35, 0.2, 0.25, 0.4),
                     sub = NA_character_, stringsAsFactors = FALSE)
  if (table) {
    # Study S1 reported overall and by the levels of the group.
    s1 <- rows[rep(1L, 4L), ]
    s1$sub <- c(NA, 'g == "reference"', 'g == "g2"', 'g == "g3"')
    s1$n <- c(300, 150, 60, 90)
    s1$r <- c(90, 40, 20, 30)
    s1[-1L, c("x_mean", "x_sd", "g2_mean", "g3_mean")] <- NA
    rows <- rbind(s1, rows[-1L, ])
  }
  src <- lapply(split(rows, factor(rows$study, levels = unique(rows$study))),
                function(d) {
                  args <- list(d, "trt", outcome_n = "n", outcome_r = "r",
                               cov_means = c("x_mean", "g2_mean", "g3_mean"),
                               cov_sds = c("x_sd", NA, NA), study = "study")
                  if (any(!is.na(d$sub))) {
                    args$subgroup <- "sub"
                    args$subgroup_categorical <- "g"
                  }
                  do.call(set_agd, args)
                })
  suppressMessages(suppressWarnings(add_integration(
    combine_data(agd = unname(src)), n_int = 32L, verbose = FALSE,
    x = distr(stats::qnorm, mean = x_mean, sd = x_sd),
    g = categorical(g2 = g2_mean, g3 = g3_mean, ordered = ordered)
  )))
}

test_that("a declared categorical group enters the reference by its level masses", {
  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  plain <- .agd_only_categorical()
  n <- plain$agd$data$.n
  for (ordered in c(TRUE, FALSE)) {
    for (table in c(FALSE, TRUE)) {
      what <- sprintf("ordered %s, table %s", ordered, table)
      dat <- .agd_only_categorical(ordered, table)
      mo <- .agd_row_moments(dat)
      # Each indicator is Bernoulli with its declared level mass, exactly.
      p <- dat$agd$data[, c("g2_mean", "g3_mean")]
      expect_identical(unname(mo$mean[, c("g2", "g3")]), unname(as.matrix(p)),
                       label = what)
      expect_identical(unname(mo$var[, c("g2", "g3")]),
                       unname(as.matrix(p * (1 - p))), label = what)
      # The pooled indicator SD is that of a Bernoulli at the weighted mean
      # level mass, and a table by level enters as its arm.
      pbar <- colSums(as.matrix(plain$agd$data[, c("g2_mean", "g3_mean")]) *
                        n) / sum(n)
      expect_equal(unname(.agd_pooled_covariate_sds(dat)[c("g2", "g3")]),
                   unname(sqrt(pbar * (1 - pbar))), tolerance = 1e-14,
                   label = what)
      # The table splits S1 into its levels; the center and the identification
      # read them as before.
      out <- .agd_only_fit(dat, model = "spfa", intercepts = "treatment")
      means <- as.matrix(plain$agd$data[, c("x_mean", "g2_mean", "g3_mean")])
      expect_equal(unname(env$stan_data$cov_center),
                   unname(colSums(means * n) / sum(n)), tolerance = 1e-14,
                   label = what)
      expect_true(all(out$fit$layout$identification$identified), label = what)
    }
  }
  # Under study intercepts only the table of S1 informs the slopes of its
  # indicators, within the study.
  tab <- check_identification(.agd_only_categorical(TRUE, TRUE),
                              model = "spfa", intercepts = "study",
                              verbose = FALSE)
  g <- tab$parameters[tab$parameters$covariate %in% c("g2", "g3"), ]
  expect_true(all(g$identified))
})
