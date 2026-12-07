# The two-treatment case of the general coefficient layout: what
# `.mlumr_general_layout()` adds to the Stan data, and how
# `.two_treatment_names()` and `.two_treatment_order()` store the output of
# the binary, normal and Poisson programs.

layout_data <- function(model, n_cov = 2L) {
  list(
    model = model,
    n_cov = n_cov, n_ipd = 3L, n_agd_rows = 2L,
    prior_beta_mean = rep(0, n_cov), prior_beta_sd = rep(2.5, n_cov),
    prior_beta_dist = 0L, prior_beta_df = 0,
    prior_beta_comparator_mean = rep(0.2, n_cov),
    prior_beta_comparator_sd = rep(0.7, n_cov),
    prior_beta_comparator_dist = 1L, prior_beta_comparator_df = 5
  )
}

# The layout of two-treatment data with the rows of `stan_data`: patients on
# the index treatment, aggregate rows (subgroups) on the comparator.
general_layout <- function(stan_data) {
  n_cov <- stan_data$n_cov
  covs <- paste0("x", seq_len(n_cov))
  ipd <- data.frame(trt = "A", y = rep(0:1, length.out = stan_data$n_ipd))
  agd <- data.frame(trt = "B", n = rep(50, stan_data$n_agd_rows), r = 20)
  for (j in seq_len(n_cov)) {
    ipd[[covs[[j]]]] <- sin(seq_len(stan_data$n_ipd) * j)
    agd[[paste0(covs[[j]], "_mean")]] <- seq_len(stan_data$n_agd_rows) / 10
  }
  # One patient has constant covariates, which set_ipd() reports.
  ipd_source <- withCallingHandlers(
    set_ipd(ipd, "trt", "y", covs),
    warning = function(w) {
      if (stan_data$n_ipd == 1L) invokeRestart("muffleWarning")
    }
  )
  dat <- combine_data(
    ipd_source,
    set_agd(agd, "trt", outcome_n = "n",
            outcome_r = "r", cov_means = paste0(covs, "_mean"))
  )
  layout <- .build_layout(dat, model = stan_data$model)
  .mlumr_general_layout(stan_data, layout)
}

test_that("SPFA is two intercepts on one slope group", {
  out <- general_layout(layout_data("spfa"))
  expect_identical(out$n_mu, 2L)
  expect_identical(out$n_slope, 1L)
  expect_identical(out$slope_of_mu, c(1L, 1L))
  expect_identical(as.integer(out$mu_ipd), rep(1L, 3L))
  expect_identical(as.integer(out$mu_agd), rep(2L, 2L))
  # The comparator prior fields are in SPFA data too and must not be used.
  expect_identical(dim(out$prior_slope_mean), c(1L, 2L))
  expect_identical(out$prior_slope_sd[1, ], c(2.5, 2.5))
  expect_identical(as.integer(out$prior_slope_dist), 0L)
  expect_identical(out$n_delta, 0L)
  expect_length(out$delta_slope, 0L)
})

test_that("the relaxed model is one slope group per treatment", {
  out <- general_layout(layout_data("relaxed"))
  expect_identical(out$n_slope, 2L)
  expect_identical(out$slope_of_mu, 1:2)
  expect_identical(out$prior_slope_mean[2, ], c(0.2, 0.2))
  expect_identical(out$prior_slope_sd[2, ], c(0.7, 0.7))
  expect_identical(as.integer(out$prior_slope_dist), c(0L, 1L))
  expect_identical(as.numeric(out$prior_slope_df), c(0, 5))
  expect_identical(out$n_delta, 1L)
  expect_identical(as.integer(out$delta_slope), 1L)
  expect_identical(as.integer(out$delta_ref), 2L)
})

test_that("populations and effects are index against comparator in each", {
  out <- general_layout(layout_data("spfa"))
  expect_identical(out$n_pop, 2L)
  expect_identical(as.integer(out$pop_ipd), rep(1L, 3L))
  expect_identical(as.integer(out$pop_agd), rep(2L, 2L))
  expect_identical(out$effect_mu, c(1L, 1L))
  expect_identical(out$effect_ref, c(2L, 2L))
  expect_identical(out$effect_pop, 1:2)
})

test_that("length-one fields keep a dimension for rstan", {
  sd <- layout_data("spfa", n_cov = 1L)
  sd$n_ipd <- 1L
  sd$n_agd_rows <- 1L
  out <- general_layout(sd)
  for (field in c("mu_ipd", "mu_agd", "pop_ipd", "pop_agd",
                  "prior_slope_dist", "prior_slope_df")) {
    expect_false(is.null(dim(out[[field]])), info = field)
  }
  expect_identical(dim(out$prior_slope_mean), c(1L, 1L))
})

test_that("program output is stored under the index and comparator names", {
  spfa <- c("beta_tilde[1]", "allbeta[3]", "mu[1]", "mu[2]", "beta[1,1]",
            "beta[1,2]", "eta_ipd[1]", "p_pop[1,1]", "p_pop[2,1]",
            "p_pop[1,2]", "p_pop[2,2]", "log_p_pop[1,2]", "log_q_pop[2,1]",
            "lor[1]", "lor[2]", "rd[1]", "rr[2]", "log_lik_ipd[1]", "lp__")
  expect_identical(
    .two_treatment_names(spfa, "binomial", "spfa"),
    c("beta_tilde[1]", "allbeta[3]", "mu_index", "mu_comparator", "beta[1]",
      "beta[2]", "eta_ipd[1]", "p_index_index", "p_comparator_index",
      "p_index_comparator", "p_comparator_comparator",
      "log_p_index_comparator", "log_q_comparator_index", "lor_index",
      "lor_comparator", "rd_index", "rr_comparator", "log_lik_ipd[1]", "lp__")
  )
  relaxed <- c("beta[1,1]", "beta[2,1]", "beta[1,2]", "beta[2,2]",
               "delta_beta[1,1]", "delta_beta[1,2]")
  expect_identical(
    .two_treatment_names(relaxed, "binomial", "relaxed"),
    c("beta_index[1]", "beta_comparator[1]", "beta_index[2]",
      "beta_comparator[2]", "delta_beta[1]", "delta_beta[2]")
  )
})

test_that("stored variables are in the order of a two-treatment fit", {
  program <- c("lp__", "beta_tilde[1]", "allbeta[1]", "mu[1]", "mu[2]",
               "beta[1,1]", "beta[2,1]", "beta[1,2]", "beta[2,2]",
               "eta_ipd[1]", "eta_ipd[2]", "p_pop[1,1]", "p_pop[2,1]",
               "p_pop[1,2]", "p_pop[2,2]", "log_p_pop[1,1]", "log_p_pop[2,1]",
               "log_p_pop[1,2]", "log_p_pop[2,2]", "log_q_pop[1,1]",
               "log_q_pop[2,1]", "log_q_pop[1,2]", "log_q_pop[2,2]", "lor[1]",
               "lor[2]", "rd[1]", "rd[2]", "rr[1]", "rr[2]",
               "delta_beta[1,1]", "delta_beta[1,2]", "log_lik_ipd[1]",
               "log_lik_ipd[2]", "log_lik_agd[1]", "treedepth__")
  stored <- .two_treatment_names(program, "binomial", "relaxed")
  expect_identical(
    stored[.two_treatment_order(stored, "binomial")],
    c("lp__", "beta_tilde[1]", "allbeta[1]", "mu_index", "mu_comparator",
      "beta_index[1]", "beta_index[2]", "beta_comparator[1]",
      "beta_comparator[2]", "eta_ipd[1]", "eta_ipd[2]", "lor_index",
      "lor_comparator", "rd_index", "rd_comparator", "rr_index",
      "rr_comparator", "p_index_index", "p_comparator_index",
      "p_index_comparator", "p_comparator_comparator", "log_p_index_index",
      "log_q_index_index", "log_p_comparator_index", "log_q_comparator_index",
      "log_p_index_comparator", "log_q_index_comparator",
      "log_p_comparator_comparator", "log_q_comparator_comparator",
      "delta_beta[1]", "delta_beta[2]", "log_lik_ipd[1]", "log_lik_ipd[2]",
      "log_lik_agd[1]", "treedepth__")
  )
})

test_that("normal and Poisson output is stored under the names of 0.2.2", {
  normal <- c("lp__", "beta_tilde[1]", "sigma", "allbeta[1]", "mu[1]", "mu[2]",
              "beta[1,1]", "beta[2,1]", "theta_ipd[1]", "y_pop[1,1]",
              "y_pop[2,1]", "y_pop[1,2]", "y_pop[2,2]", "link_y_pop[1,1]",
              "link_y_pop[2,1]", "link_y_pop[1,2]", "link_y_pop[2,2]",
              "delta[1]", "delta[2]", "delta_beta[1,1]", "log_lik_ipd[1]",
              "log_lik_agd[1]")
  stored <- .two_treatment_names(normal, "normal", "relaxed")
  expect_identical(
    stored[.two_treatment_order(stored, "normal")],
    c("lp__", "beta_tilde[1]", "sigma", "allbeta[1]", "mu_index",
      "mu_comparator", "beta_index[1]", "beta_comparator[1]", "theta_ipd[1]",
      "delta_index", "delta_comparator", "y_index_index",
      "y_comparator_index", "y_index_comparator", "y_comparator_comparator",
      "link_y_index_index", "link_y_comparator_index",
      "link_y_index_comparator", "link_y_comparator_comparator",
      "delta_beta[1]", "log_lik_ipd[1]", "log_lik_agd[1]")
  )
  poisson <- c("beta_tilde[1]", "allbeta[1]", "mu[1]", "mu[2]", "beta[1,1]",
               "log_lambda_ipd[1]", "delta[1]", "delta[2]", "rate_pop[1,1]",
               "rate_pop[2,1]", "rate_pop[1,2]", "rate_pop[2,2]",
               "log_rate_pop[1,1]", "log_rate_pop[2,1]", "log_rate_pop[1,2]",
               "log_rate_pop[2,2]", "log_lik_ipd[1]", "lp__")
  stored <- .two_treatment_names(poisson, "poisson", "spfa")
  expect_identical(
    stored[.two_treatment_order(stored, "poisson")],
    c("beta_tilde[1]", "allbeta[1]", "mu_index", "mu_comparator", "beta[1]",
      "log_lambda_ipd[1]", "delta_index", "delta_comparator",
      "rate_index_index", "rate_comparator_index", "rate_index_comparator",
      "rate_comparator_comparator", "log_rate_index_index",
      "log_rate_comparator_index", "log_rate_index_comparator",
      "log_rate_comparator_comparator", "log_lik_ipd[1]", "lp__")
  )
})

test_that("every general-layout family names its program and its estimands", {
  for (family in c("binomial", "normal", "poisson")) {
    cfg <- get_family_config(family)
    expect_true(isTRUE(cfg$general_layout), info = family)
    expect_true(cfg$stan_prefix %in% names(stanmodels), info = family)
    # The response scale comes first and is what predict() reads.
    expect_identical(unname(cfg$program_estimands[1L]), cfg$predict_prefix,
                     info = family)
  }
})

test_that("a pars selection by stored name reaches the program's variables", {
  expect_identical(
    .two_treatment_native(c("mu_index", "beta_comparator", "beta",
                            "p_index_comparator", "log_q_comparator_index",
                            "lor_comparator", "delta_beta", "log_lik_agd",
                            "mu"), "binomial"),
    c("mu", "beta", "beta", "p_pop", "log_q_pop", "lor", "delta_beta",
      "log_lik_agd", "mu")
  )
  expect_identical(
    .two_treatment_native(c("delta_index", "link_y_index_index", "sigma"),
                          "normal"),
    c("delta", "link_y_pop", "sigma")
  )
  # Kept variables: every program variable that holds one of them.
  keep <- .two_treatment_pars(
    list(pars = c("beta_tilde", "mu_index", "mu_comparator"), chains = 2),
    "binomial"
  )
  expect_identical(keep$pars, c("beta_tilde", "mu"))
  expect_identical(keep$chains, 2)
  # Left-out variables: only those named whole; the rest is dropped after.
  drop <- .two_treatment_pars(
    list(pars = c("log_lik_agd", "mu_index"), include = FALSE), "binomial"
  )
  expect_identical(drop$pars, "log_lik_agd")
  expect_false(drop$include)
  none <- .two_treatment_pars(list(pars = "mu_index", include = FALSE),
                              "binomial")
  expect_null(none$pars)
  expect_null(none$include)
})

test_that("pars is a selection only where rstan applies it as one", {
  expect_true(.is_pars_selection("mu_index"))
  expect_true(.is_pars_selection(c("mu_index", "lor_index"), include = TRUE))
  # Kept variables: rstan's default, an empty vector and any missing value
  # all mean every variable.
  expect_false(.is_pars_selection(NULL))
  expect_false(.is_pars_selection(NA))
  expect_false(.is_pars_selection(character(0)))
  expect_false(.is_pars_selection(c("mu_index", NA)))
  # Left-out variables: a missing value next to a name is ignored, and a lone
  # `NA` is rstan's own case.
  expect_true(.is_pars_selection("mu_index", include = FALSE))
  expect_true(.is_pars_selection(c("mu_index", NA), include = FALSE))
  expect_false(.is_pars_selection(NA, include = FALSE))
  expect_false(.is_pars_selection(character(0), include = FALSE))
  drop <- .two_treatment_pars(
    list(pars = c("log_lik_agd", "mu_index", NA), include = FALSE), "binomial"
  )
  expect_identical(drop$pars, "log_lik_agd")
})

test_that("a pars selection is applied to the stored names", {
  stored <- c("beta_tilde[1]", "mu_index", "mu_comparator", "beta[1]",
              "p_index_index", "p_comparator_index", "lor_index", "lp__")
  kept <- function(pars, include = TRUE) {
    stored[.two_treatment_stored(stored, list(pars = pars, include = include),
                                 "binomial")]
  }
  expect_identical(kept(c("beta_tilde", "mu_index")),
                   c("beta_tilde[1]", "mu_index", "lp__"))
  # Kept variables come in the order the selection gives them.
  expect_identical(kept(c("lor_index", "p_comparator_index", "mu_index")),
                   c("lor_index", "p_comparator_index", "mu_index", "lp__"))
  expect_identical(kept("mu_index", include = FALSE),
                   setdiff(stored, "mu_index"))
  # The program's own name selects every part of the variable.
  expect_identical(kept("mu"), c("mu_index", "mu_comparator", "lp__"))
  expect_identical(kept("p_pop", include = FALSE),
                   setdiff(stored, c("p_index_index", "p_comparator_index")))
})
