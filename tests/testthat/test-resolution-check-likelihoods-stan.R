# check_resolution() on fits of the installed programs that the first tests
# did not reach: two-treatment data with imputed patients, aggregate rows
# read by the two-parameter binomial, and sides of different families. On
# each part of each fit: the Stan data rebuilt at the fitted n_int are the
# fit's, the program's output on them reproduces every stored draw, the
# change of the log density at the finer points is the change of the
# aggregate terms at every draw, and an estimand is judged.

.rcl_identities <- function(fit, label) {
  for (part in .resolution_parts(fit)) {
    f <- part$fit
    lab <- paste(label, part$label)
    same <- .integration_at_n_int(f$data, f$data$n_int)
    expect_identical(.resolution_fields_differ(.resolution_stan_data(f, same),
                                               f$stan_data),
                     character(0), label = paste(lab, "Stan data rebuilt"))
    engine <- .resolution_stan_engine(f)
    again <- engine$evaluate(f$stan_data, lp = FALSE)$gq
    cols <- intersect(colnames(again), names(f$draws))
    expect_lt(.resolution_relative_gap(again[, cols, drop = FALSE],
                                       as.matrix(f$draws[, cols])), 1e-8,
              label = paste(lab, "stored draws reproduced"))
    fine <- .resolution_fine_data(f, 2L * f$data$n_int)
    at <- engine$evaluate(fine$stan_data)
    expect_silent(.resolution_check_ratio(f, at$gq,
                                          at$lp - engine$lp_fitted))
  }
}

test_that("imputed patients, two-parameter binomial rows and mixed sides", {
  skip_on_cran()
  skip_if_not_installed("loo")
  frames <- .sim_exponential(n_ipd = 300L, n_agd = 300L, follow_up = 2)
  mi <- add_integration(
    combine_data(set_ipd(imputations(.rcl_mi_frame(1), .rcl_mi_frame(2)),
                         "trt", "y", c("x1", "x2")),
                 set_agd(data.frame(trt = "B", n = 200, r = 70, x1_mean = 0.1,
                                    x1_sd = 1, x2_mean = 0.5),
                         "trt", outcome_n = "n", outcome_r = "r",
                         cov_means = c("x1_mean", "x2_mean"),
                         cov_sds = c("x1_sd", NA))),
    n_int = 16L, verbose = FALSE,
    x1 = distr(stats::qnorm, mean = x1_mean, sd = x1_sd),
    x2 = distr(qbern, prob = x2_mean)
  )
  specs <- list(
    imputed = list(dat = mi, args = list(), parts = 2L),
    binomial2 = list(dat = .mixed_data("binomial", "binomial", frames,
                                       n_int = 16L),
                     args = list(link = "cloglog",
                                 agd_likelihood = "binomial2")),
    binary_beside_counts = list(dat = .mixed_data("binomial", "poisson",
                                                  frames, n_int = 16L),
                                args = list()),
    counts_beside_binary = list(dat = .mixed_data("poisson", "binomial",
                                                  frames, n_int = 16L),
                                args = list()),
    counts_beside_binary_binomial2 = list(
      dat = .mixed_data("poisson", "binomial", frames, n_int = 16L),
      args = list(agd_likelihood = "binomial2")
    ),
    negbinomial_beside_poisson = list(
      dat = .mixed_data("negbinomial", "poisson", frames, n_int = 16L),
      args = list()
    )
  )
  for (nm in names(specs)) {
    fit <- suppressWarnings(do.call(.rc_fit, c(
      list(specs[[nm]]$dat, iter = 600L, model = "spfa"), specs[[nm]]$args
    )))
    .rcl_identities(fit, nm)
    res <- check_resolution(fit)
    expect_identical(nrow(res$components), specs[[nm]]$parts %||% 1L,
                     label = nm)
    expect_true(any(res$estimands$verdict %in% c("within tolerance",
                                                 "beyond tolerance")),
                label = paste(nm, "an estimand judged"))
  }
})
