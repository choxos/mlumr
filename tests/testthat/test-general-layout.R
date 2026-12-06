# The two-treatment case of the general coefficient layout: what
# `.mlumr_general_layout()` adds to the Stan data and how
# `.two_treatment_names()` names the program's output.

layout_data <- function(model, n_cov = 2L) {
  list(
    n_cov = n_cov, n_ipd = 3L, n_agd_rows = 2L,
    prior_beta_mean = rep(0, n_cov), prior_beta_sd = rep(2.5, n_cov),
    prior_beta_dist = 0L, prior_beta_df = 0,
    prior_beta_comparator_mean = rep(0.2, n_cov),
    prior_beta_comparator_sd = rep(0.7, n_cov),
    prior_beta_comparator_dist = 1L, prior_beta_comparator_df = 5
  )
}

test_that("SPFA is two intercepts on one slope group", {
  out <- .mlumr_general_layout(layout_data("spfa"), model = "spfa")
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
  out <- .mlumr_general_layout(layout_data("relaxed"), model = "relaxed")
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
  out <- .mlumr_general_layout(layout_data("spfa"), model = "spfa")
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
  out <- .mlumr_general_layout(sd, model = "spfa")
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
