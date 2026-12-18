# prior_sensitivity(), integration_sensitivity() and plot_prior_posterior()
# on fits to data with more than two treatments or studies. The refits run
# against a replaced backend whose draws are a function of the Stan data it
# is sent, so a table built from the wrong refit, or from the original fit,
# differs from the one expected.

# A backend that records each call and returns draws on which the program's
# generated quantities agree (helper-several-estimands.R). The parameter
# draws are seeded by the priors and the integration points sent, so two
# calls with the same Stan data get the same draws and two calls that differ
# in a prior or in the points do not.
.sensitivity_backend <- function(sent, family) {
  function(engine, model_name, stan_data, ...) {
    sent$calls[[length(sent$calls) + 1L]] <- c(
      list(engine = engine, stan_data = stan_data), list(...)
    )
    key <- round(1000 * (7 * sum(stan_data$prior_beta_sd) +
                           13 * stan_data$prior_trt_sd +
                           31 * stan_data$prior_het_scale +
                           sum(abs(stan_data$X_int))))
    fake <- list(stan_data = stan_data, family = family,
                 model_name = model_name)
    draws <- .estimand_draws(fake, n_draws = 20L,
                             seed = 2026 + key %% 1e7)$draws
    result <- .capture_backend_result(names(draws))
    result$draws <- draws
    result
  }
}

# Mock the backend for the calling test; returns the record of calls.
.sensitivity_mock <- function(family, env = parent.frame()) {
  sent <- new.env(parent = emptyenv())
  sent$calls <- list()
  local_mocked_bindings(.mlumr_fit_backend = .sensitivity_backend(sent, family),
                        .package = "mlumr", .env = env)
  sent
}

# The table without the columns that name the scenario.
.effect_rows <- function(tab, drop) {
  out <- tab[, setdiff(names(tab), drop), drop = FALSE]
  rownames(out) <- NULL
  out
}

# marginal_effects() as a plain data frame, as the tables hold it.
.plain_effects <- function(fit, ...) {
  out <- as.data.frame(marginal_effects(fit, ...))
  attributes(out)[c("family", "weights", "standardize_by")] <- NULL
  out
}

# The Stan data fields of each prior swept.
.prior_fields <- list(
  beta = as.vector(outer(c("prior_beta_", "prior_beta_comparator_",
                           "prior_slope_"),
                         c("mean", "sd", "dist", "df"), paste0)),
  trt = c("prior_trt_mean", "prior_trt_sd", "prior_trt_dist", "prior_trt_df"),
  het = c("prior_het_location", "prior_het_scale", "prior_het_dist",
          "prior_het_df")
)

.without <- function(call, fields) {
  call$stan_data[fields] <- NULL
  call
}

test_that("prior_sensitivity() gives one block per refit, each the rows marginal_effects() gives", {
  sent <- .sensitivity_mock("normal")
  sim <- .sim_several("normal", "hierarchical", per_trt = 3L)
  layout <- list(model = "relaxed", relax = "x1",
                 slope_class = c(A = "k1", B = "k2", C = "k2"),
                 intercepts = "hierarchical", center = FALSE)
  # Priors written out, which the model uses as given.
  own <- list(prior_beta = prior_normal(0, 2), prior_trt = prior_normal(0, 5),
              prior_het = prior_normal(0, 0.5))
  fit <- suppressWarnings(do.call(.several_fit, c(list(sim$data), layout,
                                                  own)))
  estimand <- list(population = c("S2", "S5"), pool = "treatment",
                   weights = "n", study_effect = "observed")
  out <- suppressWarnings(prior_sensitivity(
    fit, prior_beta_scales = c(1, 4), prior_trt_scales = 3,
    prior_het_scales = 0.2, estimand = estimand, verbose = FALSE
  ))
  expect_length(sent$calls, 5L)
  expected <- .plain_effects(fit, population = c("S2", "S5"),
                             pool = "treatment", weights = "n",
                             study_effect = "observed")
  expect_named(out, c("prior", "scale", names(expected)))
  expect_identical(out$prior, rep(c("beta", "beta", "trt", "het"),
                                  each = nrow(expected)))
  expect_identical(out$scale, rep(c(1, 4, 3, 0.2), each = nrow(expected)))
  expect_identical(attr(out, "weights"),
                   attr(marginal_effects(fit, population = "S2",
                                         pool = "treatment", weights = "n",
                                         study_effect = "observed"),
                        "weights"))

  # Each block is marginal_effects() of a fit made directly under the prior
  # of its row, through the same backend.
  direct <- list(
    utils::modifyList(own, list(prior_beta = prior_normal(0, 1))),
    utils::modifyList(own, list(prior_beta = prior_normal(0, 4))),
    utils::modifyList(own, list(prior_trt = prior_normal(0, 3))),
    utils::modifyList(own, list(prior_het = prior_normal(0, 0.2)))
  )
  blocks <- split(out, rep(seq_along(direct), each = nrow(expected)))
  for (i in seq_along(direct)) {
    fit_i <- suppressWarnings(do.call(.several_fit, c(list(sim$data), layout,
                                                      direct[[i]])))
    expect_identical(sent$calls[[i + 1L]], sent$calls[[length(sent$calls)]],
                     info = i)
    want <- .plain_effects(fit_i, population = c("S2", "S5"),
                           pool = "treatment", weights = "n",
                           study_effect = "observed")
    info <- paste("block", i)
    expect_identical(.effect_rows(blocks[[i]], c("prior", "scale")), want,
                     info = info)
    # The draws differ between the refits, so no block is the fit's own.
    expect_false(identical(want$mean, expected$mean), info = info)
  }
  means <- lapply(blocks, `[[`, "mean")
  expect_identical(anyDuplicated(means), 0L)

  # The hierarchical priors alone, and the printed table.
  n <- length(sent$calls)
  printed <- utils::capture.output(het <- suppressWarnings(prior_sensitivity(
    fit, prior_beta_scales = NULL, prior_het_scales = c(0.2, 1),
    estimand = list(population = "S1")
  )))
  expect_length(sent$calls, n + 2L)
  expect_identical(unique(het$prior), "het")
  expect_true(any(grepl("with every other prior at the fit's own", printed,
                        fixed = TRUE)))
  expect_false(any(grepl("beta-prior SCALES", printed, fixed = TRUE)))
})

test_that("each refit replays the fit and changes only the prior it sweeps", {
  modes <- list(
    study = list(model = "spfa"),
    treatment = list(model = "relaxed", relax = "x1"),
    hierarchical = list(model = "relaxed",
                        slope_class = c(A = "k1", B = "k2", C = "k2"))
  )
  for (family in c("binomial", "normal", "poisson", "negbinomial")) {
    for (intercepts in names(modes)) {
      sent <- .sensitivity_mock(family)
      sim <- .sim_several(family, intercepts,
                          per_trt = if (intercepts == "hierarchical") 3L else 2L)
      args <- c(list(sim$data, intercepts = intercepts, center = FALSE),
                modes[[intercepts]])
      hier <- intercepts == "hierarchical"
      if (hier) args$prior_het <- prior_student_t(3, 0, 0.7)
      if (family == "normal") {
        # Standardized coefficients, in outcome SDs under the identity link.
        args$prior_beta <- prior_normal(0, 1.5, autoscale = TRUE)
      }
      info <- paste(family, intercepts)
      fit <- suppressWarnings(do.call(.several_fit, args))
      original <- sent$calls[[1L]]
      own <- list(beta = if (family == "normal") 1.5 else 2.5,
                  trt = if (hier) 10, het = if (hier) 0.7)
      other <- list(beta = 0.4, trt = if (hier) 2, het = if (hier) 0.1)
      swept <- names(Filter(Negate(is.null), own))
      call_args <- list(fit, verbose = FALSE,
                        estimand = list(population = ".all"))
      scale_args <- function(s) {
        out <- list(prior_beta_scales = s$beta)
        if (hier) out <- c(out, list(prior_trt_scales = s$trt,
                                     prior_het_scales = s$het))
        out
      }
      at_own <- suppressWarnings(do.call(prior_sensitivity,
                                         c(call_args, scale_args(own))))
      # At the fit's own scales every refit sends what the fit sent, the
      # default treatment-difference prior times the outcome SD included.
      for (k in seq_along(swept)) {
        expect_identical(sent$calls[[1L + k]], original, info = info)
      }
      expected <- .plain_effects(fit, population = ".all")
      for (p in swept) {
        expect_identical(.effect_rows(at_own[at_own$prior == p, ],
                                      c("prior", "scale")),
                         expected, info = paste(info, p))
      }
      n <- length(sent$calls)
      suppressWarnings(do.call(prior_sensitivity,
                               c(call_args, scale_args(other))))
      for (k in seq_along(swept)) {
        call <- sent$calls[[n + k]]
        p <- swept[[k]]
        expect_identical(.without(call, .prior_fields[[p]]),
                         .without(original, .prior_fields[[p]]),
                         info = paste(info, p))
        expect_false(identical(call$stan_data[.prior_fields[[p]]],
                               original$stan_data[.prior_fields[[p]]]),
                     info = paste(info, p))
      }
    }
  }
})

test_that("the swept scales are the priors' own scales", {
  sent <- .sensitivity_mock("normal")
  sim <- .sim_several("normal", "hierarchical", per_trt = 3L)
  fit <- suppressWarnings(.several_fit(
    sim$data, model = "spfa", intercepts = "hierarchical",
    prior_het = prior_exponential(2)
  ))
  sd_y <- fit$priors$outcome_sd
  original <- sent$calls[[1L]]$stan_data
  suppressWarnings(prior_sensitivity(
    fit, prior_beta_scales = 3, prior_trt_scales = 4, prior_het_scales = 0.25,
    estimand = list(population = "S1"), verbose = FALSE
  ))
  beta <- sent$calls[[2L]]$stan_data
  trt <- sent$calls[[3L]]$stan_data
  het <- sent$calls[[4L]]$stan_data
  # The default coefficient and treatment-difference priors are in outcome
  # SDs under the identity link, and so are their swept scales.
  expect_equal(as.vector(beta$prior_beta_sd), rep(3 * sd_y, 2))
  expect_equal(trt$prior_trt_sd, 4 * sd_y)
  expect_identical(trt$prior_trt_mean, original$prior_trt_mean)
  # The between-study SD prior is used as given: an exponential prior keeps
  # its family, and its scale is its mean.
  expect_identical(het$prior_het_dist, original$prior_het_dist)
  expect_equal(het$prior_het_scale, 0.25)
  expect_identical(original$prior_het_scale, 0.5)

  expect_identical(.rescale_prior_het(prior_exponential(2), 0.25),
                   prior_exponential(4))
  t3 <- .rescale_prior_het(prior_student_t(3, 0, 1), 0.3)
  expect_identical(t3, prior_student_t(3, 0, 0.3))
})

test_that("prior_sensitivity() refuses what a fit of several treatments does not have", {
  sent <- .sensitivity_mock("binomial")
  sim <- .sim_several("binomial", "study")
  fit <- .several_fit(sim$data, model = "spfa")
  calls <- length(sent$calls)
  refuse <- function(pattern, ..., x = fit) {
    expect_error(prior_sensitivity(x, ..., verbose = FALSE), pattern,
                 fixed = TRUE)
  }
  pop <- list(population = "S1")
  refuse("`prior_het_scales` sweeps a prior of hierarchical intercepts",
         prior_het_scales = 1, estimand = pop)
  refuse("`prior_trt_scales` sweeps a prior of hierarchical intercepts",
         prior_trt_scales = 1, estimand = pop)
  refuse("`prior_beta_comparator_scales` applies to two-treatment data",
         prior_beta_comparator_scales = 1, estimand = pop)
  refuse("`prior_beta_scales` must be one or more positive finite numbers",
         prior_beta_scales = NULL, estimand = pop)
  # marginal_effects() has no default target here, so neither do the refits.
  refuse("several study populations and none is the target by default")
  refuse("`estimand` must be a named list", estimand = list(".all"))
  refuse("`estimand` cannot set `probs`",
         estimand = list(population = "S1", probs = 0.5))
  refuse("`weights` apply with pool = \"treatment\"",
         estimand = list(population = "S1", weights = "n"))
  expect_identical(length(sent$calls), calls)

  # A two-treatment fit has no such arguments.
  d <- .net_distr()
  classic <- .several_fit(.net_integrate(.net_classic(), x1 = d$x1,
                                         x2 = d$x2), model = "spfa")
  calls <- length(sent$calls)
  refuse("`estimand` applies to survival fits and to fits of data with more",
         estimand = pop, x = classic)
  refuse("`prior_het_scales` sweeps a prior of hierarchical intercepts",
         prior_het_scales = 1, x = classic)
  expect_identical(length(sent$calls), calls)
})

.cor2 <- function(r, covs = c("x1", "x2")) {
  matrix(c(1, r, r, 1), 2, dimnames = list(covs, covs))
}

# The fields of the Stan data that carry the integration points.
.points_fields <- c("X_int", "Xq_int")

test_that("integration_sensitivity() rebuilds the points of the studies a scenario names", {
  for (family in c("binomial", "normal", "poisson", "negbinomial")) {
    sent <- .sensitivity_mock(family)
    sim <- .sim_several(family, "study")
    args <- list(model = "spfa", center = FALSE)
    fit <- suppressWarnings(do.call(.several_fit, c(list(sim$data), args)))
    original <- sent$calls[[1L]]
    out <- suppressWarnings(integration_sensitivity(
      fit, cor = list(s4 = list(S4 = .cor2(0.6))), cor_scale = 0,
      estimand = list(population = ".all"), verbose = FALSE
    ))
    expect_length(sent$calls, 4L)
    expect_identical(sent$calls[[2L]], original, info = family)
    s4 <- which(sim$data$agd$data$.study == "S4")
    for (k in 3:4) {
      call <- sent$calls[[k]]
      expect_identical(.without(call, .points_fields),
                       .without(original, .points_fields), info = family)
    }
    # The named study's points move and no other row's.
    call <- sent$calls[[3L]]
    for (f in .points_fields) {
      expect_identical(call$stan_data[[f]][-s4, , , drop = FALSE],
                       original$stan_data[[f]][-s4, , , drop = FALSE],
                       info = paste(family, f))
      expect_false(identical(call$stan_data[[f]][s4, , ],
                             original$stan_data[[f]][s4, , ]),
                   info = paste(family, f))
    }

    expected <- .plain_effects(fit, population = ".all")
    scenario_cols <- c("scenario", "description", "copula_repaired")
    expect_named(out, c(scenario_cols, names(expected)))
    expect_identical(out$scenario, rep(c("original", "s4", "cor_scale 0"),
                                       each = nrow(expected)))
    blocks <- split(out, rep(1:3, each = nrow(expected)))
    expect_identical(.effect_rows(blocks[[1L]], scenario_cols), expected,
                     info = family)
    # The s4 block is that of a fit to the data integrated at the scenario.
    rebuilt <- .regenerate_integration(sim$data, list(S4 = .cor2(0.6)))$data
    direct <- suppressWarnings(do.call(.several_fit, c(list(rebuilt), args)))
    expect_identical(sent$calls[[length(sent$calls)]], call, info = family)
    expect_identical(.effect_rows(blocks[[2L]], scenario_cols),
                     .plain_effects(direct, population = ".all"),
                     info = family)
    expect_false(identical(blocks[[2L]]$mean, expected$mean), info = family)
  }
})

test_that("integration_sensitivity() replays a relaxed fit with hierarchical intercepts", {
  sent <- .sensitivity_mock("normal")
  sim <- .sim_several("normal", "hierarchical", per_trt = 3L)
  args <- list(model = "relaxed", relax = "x1",
               slope_class = c(A = "k1", B = "k2", C = "k2"),
               intercepts = "hierarchical", prior_het = prior_normal(0, 0.5),
               center = FALSE)
  fit <- suppressWarnings(do.call(.several_fit, c(list(sim$data), args)))
  original <- sent$calls[[1L]]
  estimand <- list(population = "S7", study_effect = "mean")
  printed <- utils::capture.output(out <- suppressWarnings(
    integration_sensitivity(fit, cor = list(s7 = list(S7 = .cor2(-0.4))),
                            cor_scale = NULL, estimand = estimand)
  ))
  # The printed call ran its refits verbosely; nothing else differs.
  quiet <- function(call) call[names(call) != "verbose"]
  expect_identical(quiet(sent$calls[[2L]]), quiet(original))
  call <- sent$calls[[3L]]
  expect_identical(quiet(.without(call, .points_fields)),
                   quiet(.without(original, .points_fields)))
  s7 <- which(sim$data$agd$data$.study == "S7")
  expect_identical(call$stan_data$X_int[-s7, , , drop = FALSE],
                   original$stan_data$X_int[-s7, , , drop = FALSE])
  expect_false(identical(call$stan_data$X_int[s7, , ],
                         original$stan_data$X_int[s7, , ]))
  scenario_cols <- c("scenario", "description", "copula_repaired")
  expected <- .plain_effects(fit, population = "S7", study_effect = "mean")
  expect_identical(.effect_rows(out[out$scenario == "original", ],
                                scenario_cols), expected)
  rebuilt <- .regenerate_integration(sim$data, list(S7 = .cor2(-0.4)))$data
  direct <- suppressWarnings(do.call(.several_fit, c(list(rebuilt), args)))
  expect_identical(.effect_rows(out[out$scenario == "s7", ], scenario_cols),
                   .plain_effects(direct, population = "S7",
                                  study_effect = "mean"))
  expect_true(any(grepl("studies it gives a correlation", printed,
                        fixed = TRUE)))
})

# Three treatments in three studies: A's patients in S1, and the aggregate
# studies S2 (B), given as strata, and S3 (C), whose points are drawn.
.strata_three <- function() {
  src <- .strata_sources()
  ipd <- set_ipd(cbind(src$ipd$data[, c("male", "age")], study = "S1",
                       trt = "A", y = src$ipd$data$.outcome),
                 "trt", "y", c("male", "age"), study = "study")
  agd <- set_agd(data.frame(trt = c("B", "C"), study = c("S2", "S3"),
                            n = c(100, 50), r = c(30, 20),
                            male_prop = c(0.4, 0.5), age_mean = c(0.1, 0.2),
                            age_sd = c(0.1231, 0.3)),
                 "trt", outcome_n = "n", outcome_r = "r", study = "study",
                 cov_means = c("male_prop", "age_mean"),
                 cov_sds = c(NA, "age_sd"))
  .strata_integrate(combine_data(list(ipd), list(set_strata(agd,
                                                            .strata_table()))))
}

test_that("integration_sensitivity() keeps the rows given as strata", {
  sent <- .sensitivity_mock("binomial")
  dat <- .strata_three()
  expect_identical(dat$integration_specs$studies$S2$cor_source, "strata")
  fit <- suppressWarnings(.several_fit(dat, model = "spfa", center = FALSE))
  original <- sent$calls[[1L]]
  m <- .cor2(0.5, c("male", "age"))
  out <- suppressWarnings(integration_sensitivity(
    fit, cor = list(s3 = list(S3 = m), every = m), cor_scale = 0,
    estimand = list(population = c("S2", "S3")), verbose = FALSE
  ))
  expect_identical(unique(out$scenario),
                   c("original", "s3", "every", "cor_scale 0"))
  expect_length(sent$calls, 5L)
  expect_identical(sent$calls[[2L]], original)
  for (k in 3:5) {
    call <- sent$calls[[k]]
    # The strata, their counts and every other field are those of the fit.
    expect_identical(.without(call, .points_fields),
                     .without(original, .points_fields), info = k)
    for (f in .points_fields) {
      expect_identical(call$stan_data[[f]][1L, , ],
                       original$stan_data[[f]][1L, , ], info = paste(k, f))
    }
  }
  # The drawn study moves under a correlation of its own or one for all.
  for (k in 3:4) {
    expect_false(identical(sent$calls[[k]]$stan_data$X_int[2L, , ],
                           original$stan_data$X_int[2L, , ]), info = k)
  }
  # A scenario that names the study of strata is refused, with its label.
  calls <- length(sent$calls)
  expect_error(integration_sensitivity(fit, cor = list(bad = list(S2 = m)),
                                       cor_scale = NULL, verbose = FALSE,
                                       estimand = list(population = "S2")),
               paste0("Scenario `bad` gives a correlation for study S2, ",
                      "whose rows are all given as strata"), fixed = TRUE)
  expect_error(integration_sensitivity(
    fit, cor = list(flat = list(S3 = matrix(c(1, 0.2, 0.5, 1), 2))),
    cor_scale = NULL, verbose = FALSE, estimand = list(population = "S2")
  ), "Scenario `flat`, study S3: `cor` must be a valid correlation matrix",
  fixed = TRUE)
  expect_error(integration_sensitivity(fit, cor_scale = 0, verbose = FALSE),
               "several study populations and none is the target by default",
               fixed = TRUE)
  expect_identical(length(sent$calls), calls)
})

# The prior curve plot_prior_posterior() drew for one parameter, against the
# density of `prior` on the same grid.
.expect_prior_curve <- function(p, par, prior, lower = -Inf, info = par) {
  curve <- p$layers[[2L]]$data
  curve <- curve[curve$parameter == par, , drop = FALSE]
  expect_gt(nrow(curve), 0L)
  want <- .prior_density_fun(prior, lower)(curve$value)
  expect_equal(curve$density, want, tolerance = 1e-12, info = info)
}

test_that("plot_prior_posterior() draws the priors prior_summary() prints", {
  for (intercepts in c("study", "treatment", "hierarchical")) {
    sent <- .sensitivity_mock("normal")
    hier <- intercepts == "hierarchical"
    sim <- .sim_several("normal", intercepts, per_trt = if (hier) 3L else 2L)
    fit <- suppressWarnings(.several_fit(
      sim$data, model = "relaxed", relax = "x1",
      slope_class = c(A = "k1", B = "k2", C = "k2"), intercepts = intercepts,
      prior_beta = list(x1 = prior_normal(0, 1, autoscale = TRUE),
                        x2 = prior_normal(0.2, 2)),
      prior_het = if (hier) prior_normal(0, 0.4)
    ))
    priors <- fit$priors
    printed <- utils::capture.output(prior_summary(fit))
    shown <- function(prior) {
      any(grepl(.format_prior(prior), printed, fixed = TRUE))
    }
    p <- plot_prior_posterior(fit)
    pars <- if (hier) {
      c("mu_0[1]", "d_trt[1]", "d_trt[2]", "tau[1]")
    } else {
      sprintf("mu[%d]", seq_len(fit$layout$n_mu))
    }
    expect_identical(unique(p$layers[[2L]]$data$parameter), pars,
                     info = intercepts)
    # The intercept prior as the model used it: the default times the
    # outcome SD, which prior_summary() prints as "used as".
    expect_false(identical(priors$intercept_resolved, priors$intercept))
    expect_true(shown(priors$intercept_resolved), info = intercepts)
    .expect_prior_curve(p, pars[[1L]], priors$intercept_resolved,
                        info = intercepts)
    if (hier) {
      expect_true(shown(priors$trt_resolved))
      expect_true(shown(priors$het))
      .expect_prior_curve(p, "d_trt[2]", priors$trt_resolved)
      .expect_prior_curve(p, "tau[1]", priors$het, lower = 0)
      expect_error(plot_prior_posterior(fit, pars = "mu[2]"),
                   "mu[a] = mu_0 + d_trt + tau * z_mu[a]", fixed = TRUE)
      # The standardized residual of a study has the standard normal prior
      # the program gives it.
      .expect_prior_curve(plot_prior_posterior(fit, pars = "z_mu[1]"),
                          "z_mu[1]", prior_normal(0, 1))
    } else {
      expect_error(plot_prior_posterior(fit, pars = "mu_0[1]"),
                   "Not in the fit's posterior draws", fixed = TRUE)
    }
    # A slope takes the prior of its covariate, in every group.
    br <- priors$beta_resolved
    slopes <- c("beta[1,1]", "beta[2,1]", "beta[1,2]")
    p <- plot_prior_posterior(fit, pars = c(slopes, "sigma"))
    for (par in slopes[1:2]) {
      .expect_prior_curve(p, par, prior_normal(br$mean[[1L]], br$sd[[1L]]),
                          info = paste(intercepts, par))
    }
    .expect_prior_curve(p, "beta[1,2]", prior_normal(0.2, 2))
    expect_true(any(grepl(format(br$sd[[1L]], digits = 3), printed,
                          fixed = TRUE)))
    .expect_prior_curve(p, "sigma", priors$sigma_resolved, lower = 0)
  }
})

test_that("plot_prior_posterior() draws the dispersion of a negative binomial fit", {
  sent <- .sensitivity_mock("negbinomial")
  sim <- .sim_several("negbinomial", "treatment")
  fit <- suppressWarnings(.several_fit(sim$data, model = "spfa",
                                       intercepts = "treatment"))
  p <- plot_prior_posterior(fit, pars = c("mu[3]", "inv_sqrt_phi[1]"))
  .expect_prior_curve(p, "inv_sqrt_phi[1]", fit$priors$aux, lower = 0)
  # The dispersion itself is a transform of that parameter.
  fit$draws$`phi[1]` <- 1 / fit$draws$`inv_sqrt_phi[1]`^2
  expect_error(plot_prior_posterior(fit, pars = "phi[1]"),
               "No prior is recorded", fixed = TRUE)
})

test_that("`estimand` takes the full names of marginal_effects() arguments only", {
  sent <- .sensitivity_mock("binomial")
  sim <- .sim_several("binomial", "study")
  fit <- suppressWarnings(.several_fit(sim$data, model = "spfa",
                                       center = FALSE))
  nd <- data.frame(x1 = c(0, 1), x2 = c(0.5, -0.5))
  # Without an abbreviation, the refits under two scales differ.
  out <- suppressWarnings(prior_sensitivity(
    fit, prior_beta_scales = c(0.1, 2), verbose = FALSE,
    estimand = list(newdata = nd, effect = "rd")
  ))
  blocks <- split(out$mean, out$scale)
  expect_false(isTRUE(all.equal(blocks[[1L]], blocks[[2L]])))
  calls <- length(sent$calls)
  # `obj` would match `object` and `summ` `summary` by partial matching.
  for (fun in list(prior_sensitivity, integration_sensitivity)) {
    expect_error(fun(fit, verbose = FALSE,
                     estimand = list(obj = fit, newdata = nd, effect = "rd")),
                 "`estimand` takes the arguments of marginal_effects() by",
                 fixed = TRUE)
    expect_error(fun(fit, verbose = FALSE,
                     estimand = list(newdata = nd, summ = FALSE)),
                 "not arguments of marginal_effects(): `summ`", fixed = TRUE)
    expect_error(fun(fit, verbose = FALSE,
                     estimand = list(newdata = nd, newdata = nd)),
                 "`estimand` names `newdata` more than once", fixed = TRUE)
    expect_error(fun(fit, verbose = FALSE,
                     estimand = list(object = fit, newdata = nd)),
                 "`estimand` cannot set `object`", fixed = TRUE)
  }
  expect_identical(length(sent$calls), calls)
})
