# The stored log prior (`lprior`, `lprior_parts`) and power-scaling with
# priorsense.

.lp_dens <- function(x, p) {
  dens <- switch(p$distribution,
    normal = stats::dnorm(x, p$mean, p$sd, log = TRUE),
    student_t = stats::dt((x - p$mean) / p$sd, p$df, log = TRUE) - log(p$sd),
    lognormal = stats::dlnorm(x, p$mean, p$sd, log = TRUE)
  )
  sum(dens)
}

# A short fit whose program, engine and priors are real.
.lp_fit <- function(dat, ..., engine = "rstan") {
  suppressMessages(suppressWarnings(
    mlumr(dat, ..., engine = engine, chains = 2, iter = 300, warmup = 200,
          seed = 2026, refresh = 0, verbose = FALSE)
  ))
}

test_that("the components follow the program and its data", {
  expect_identical(
    .lprior_tags("mlumr_binary", list(hierarchical = 0L, n_trt = 2L, n_cov = 1L)),
    c("intercept", "slope")
  )
  expect_identical(
    .lprior_tags("mlumr_normal", list(hierarchical = 1L, n_trt = 3L, n_cov = 0L)),
    c("intercept", "trt", "het", "sigma")
  )
  base <- list(hierarchical = 0L, n_trt = 2L, n_cov = 1L)
  expect_identical(.lprior_tags("mlumr_poisson", c(base, overdispersed = 0L)),
                   c("intercept", "slope"))
  expect_identical(.lprior_tags("mlumr_ordered", c(base, n_cat = 2L)),
                   c("intercept", "slope"))
  expect_identical(
    .lprior_tags("mlumr_survival", c(base, dist = 9L, n_aux_cov = 1L)),
    c("intercept", "slope", "aux", "aux2", "aux_reg")
  )
  expect_identical(
    .lprior_tags("mlumr_survival", c(base, dist = 1L, n_aux_cov = 0L)),
    c("intercept", "slope")
  )
  expect_identical(
    .lprior_tags("mlumr_survival_mspline", c(base, n_aux_cov = 0L)),
    c("intercept", "slope", "smooth")
  )
})

test_that("every program names as many components as it reports", {
  count <- function(sent, program) {
    names <- .program_variable_names(program, sent)
    expect_identical(sum(startsWith(names, "lprior_parts[")),
                     length(.lprior_tags(program, sent)), info = program)
    expect_true("lprior" %in% names)
  }
  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  run <- function(dat, ...) {
    suppressMessages(suppressWarnings(.several_fit(dat, model = "spfa", ...)))
    count(env$stan_data, env$model_name)
  }
  for (family in c("binomial", "normal", "poisson", "negbinomial")) {
    run(.sim_several(family, "study")$data)
    run(.sim_several(family, "hierarchical")$data, intercepts = "hierarchical",
        prior_het = prior_normal(0, 1))
  }
  run(.om_data())
  surv <- .sim_survival_several("three")
  for (d in c("exponential", "weibull", "gengamma", "mspline")) {
    run(surv, distribution = d)
  }
  run(surv, distribution = "gengamma", aux_regression = ~ x1)
  run(surv, distribution = "pexp", aux_regression = ~ x1)
})

test_that("the convergence checks leave the stored log prior out", {
  fit <- list(family = "binomial", stan_data = list(), summary = data.frame(
    variable = c("mu[1]", "lprior", "lprior_parts[1]"), Rhat = c(1, NaN, NaN)
  ))
  expect_identical(.judged_summary(fit)$variable, "mu[1]")
})

test_that("the stored log prior is the density of the priors at the draws", {
  skip_on_cran()
  skip_if_not_installed("rstan")
  priors <- list(prior_intercept = prior_normal(0, 3),
                 prior_beta = prior_student_t(4, 0, 1),
                 prior_het = prior_lognormal(-1, 0.5),
                 prior_trt = prior_normal(0, 2))
  dat <- .sim_several("binomial", "hierarchical")$data
  fit <- do.call(.lp_fit, c(list(dat, model = "spfa",
                                 intercepts = "hierarchical"), priors))
  got <- .lprior_matrix(fit)
  d <- fit$draws
  by_draw <- function(cols, p) {
    apply(as.matrix(d[, cols, drop = FALSE]), 1L, .lp_dens, p = p)
  }
  want <- cbind(
    lprior_intercept = by_draw("mu_0[1]", priors$prior_intercept),
    lprior_trt = by_draw(grep("^d_trt\\[", names(d)), priors$prior_trt),
    lprior_het = by_draw("tau[1]", priors$prior_het),
    lprior_slope = by_draw(grep("^beta\\[", names(d)), priors$prior_beta)
  )
  expect_equal(got[, colnames(want)], want, tolerance = 1e-8,
               ignore_attr = TRUE)
  expect_equal(got[, "lprior"], rowSums(want), tolerance = 1e-8,
               ignore_attr = TRUE)
  # A fit without the stored columns is read through the installed program.
  old <- fit
  old$draws <- d[, !startsWith(names(d), "lprior")]
  expect_equal(.lprior_matrix(old), got, tolerance = 1e-8)
  # One whose priors are not the program's is refused.
  old$stan_data$prior_intercept_sd <- 1
  expect_error(.lprior_matrix(old), "log prior of this fit cannot be computed")
})

test_that("the flat component of a fit raises no convergence warning", {
  skip_on_cran()
  skip_if_not_installed("rstan")
  said <- testthat::capture_warnings(suppressMessages(mlumr(
    .sim_several("normal", "study")$data, model = "spfa",
    prior_intercept = prior_flat(), engine = "rstan", chains = 2, iter = 600,
    warmup = 300, seed = 2026, refresh = 0, verbose = FALSE
  )))
  expect_false(any(grepl("lprior|NaN|NA ", said)))
})

test_that("priorsense reads a fit", {
  skip_on_cran()
  skip_if_not_installed("rstan")
  skip_if_not_installed("priorsense")
  dat <- .sim_several("normal", "study")$data
  fit <- .lp_fit(dat, model = "spfa", prior_intercept = prior_flat())
  # The flat component does not vary, so it is not offered.
  lp <- priorsense::log_prior_draws(fit)
  expect_identical(posterior::variables(lp),
                   c("lprior", "lprior_slope", "lprior_sigma"))
  expect_identical(posterior::nchains(lp), 2L)
  expect_identical(posterior::variables(priorsense::log_prior_draws(
    fit, joint = TRUE
  )), "lprior")
  ll <- priorsense::log_lik_draws(fit, joint = TRUE)
  expect_equal(ll$log_lik, rowSums(extract_log_lik(fit)), ignore_attr = TRUE)
  path <- withr::local_tempfile(fileext = ".rds")
  saveRDS(fit, path)
  for (f in list(fit, readRDS(path))) {
    ps <- suppressWarnings(priorsense::powerscale_sensitivity(
      f, variable = c("sigma", "beta[1,1]")
    ))
    expect_identical(as.character(ps$variable), c("sigma", "beta[1,1]"))
    expect_true(all(is.finite(c(ps$prior, ps$likelihood))))
  }
  # The whole prior is scaled once: the total, not the total with its
  # components; and a selection scales only what it names.
  sens <- function(x, ...) {
    suppressWarnings(priorsense::powerscale_sensitivity(
      x, variable = "beta[1,1]", component = "prior", ...
    ))$prior
  }
  psd <- priorsense::create_priorsense_data(fit)
  total <- priorsense::create_priorsense_data(
    psd$draws, log_prior = priorsense::log_prior_draws(fit, joint = TRUE),
    log_lik = priorsense::log_lik_draws(fit)
  )
  whole <- sens(fit)
  expect_equal(whole, sens(total))
  expect_equal(sens(fit, prior_selection = c("slope", "sigma")), whole)
  expect_gt(abs(sens(fit, prior_selection = "sigma") - whole), 1e-6)
  scaled <- suppressWarnings(priorsense::powerscale(
    fit, component = "prior", alpha = 0.8, prior_selection = "slope"
  ))
  expect_true("beta[1,1]" %in% posterior::variables(scaled))
  steps <- suppressWarnings(priorsense::powerscale_sequence(fit, length = 3))
  expect_s3_class(steps, "powerscaled_sequence")
  # Without `variable`, parameters and estimands alone are summarized.
  all <- suppressWarnings(priorsense::powerscale_sensitivity(fit))
  expect_true(all(c("sigma", "beta[1,1]") %in% all$variable))
  expect_false(any(grepl("^(lprior|log_lik|eta_ipd|lp__)", all$variable)))
  expect_error(priorsense::powerscale_sensitivity(fit, moment_match = TRUE),
               "does not support `moment_match = TRUE`")
  expect_error(priorsense::create_priorsense_data(
    structure(list(), class = "mlumr_mi_fit")
  ), "fit$fits[[k]]", fixed = TRUE)
})

test_that("priorsense reads a survival, a count and a CmdStan fit", {
  skip_on_cran()
  skip_if_not_installed("rstan")
  skip_if_not_installed("priorsense")
  read <- function(fit, components) {
    lp <- priorsense::log_prior_draws(fit)
    expect_identical(posterior::variables(lp),
                     c("lprior", paste0("lprior_", components)))
    ps <- suppressWarnings(priorsense::powerscale_sensitivity(
      fit, variable = grep("^mu", names(fit$draws), value = TRUE)[1L]
    ))
    expect_true(is.finite(ps$prior))
  }
  surv <- .sim_survival_several("three")
  read(.lp_fit(surv, model = "spfa", distribution = "weibull"),
       c("intercept", "slope", "aux"))
  read(.lp_fit(surv, model = "spfa", distribution = "pexp", n_knots = 3),
       c("intercept", "slope", "smooth"))
  read(.lp_fit(.mixed_data("negbinomial", "negbinomial")),
       c("intercept", "slope", "dispersion"))
  read(.lp_fit(.om_data(), model = "spfa"), c("intercept", "slope", "cut"))
  skip_if(!cmdstan_is_usable())
  read(.lp_fit(.mixed_data("binomial", "binomial"), engine = "cmdstanr"),
       c("intercept", "slope"))
})
