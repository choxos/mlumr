# One short sampled ordered fit per link: the pointwise log likelihood the
# program stores for each patient and each aggregate row equals R/ordered.R's
# on the same draws, which is what the observation, arm and aggregate units
# of calculate_loo() and calculate_waic() sum.

.om_stan_fit <- function(link) {
  suppressMessages(suppressWarnings(mlumr(
    .om_data(), model = "spfa", link = link, cutpoints = "treatment",
    chains = 2, iter = 300, warmup = 150, seed = 2026, refresh = 0,
    verbose = FALSE
  )))
}

# R/ordered.R's log likelihood of every patient and row, draw by draw.
.om_r_log_lik <- function(fit) {
  sd <- fit$stan_data
  d <- fit$draws
  link <- fit$link
  n_gap <- sd$n_cat - 2L
  set_of_mu <- if (sd$cut_per_treatment == 1L) sd$trt_of_mu else
    rep(1L, sd$n_mu)
  counts <- ifelse(sd$reported == 1L, sd$r_agd, NA)
  t(vapply(seq_len(nrow(d)), function(s) {
    draw <- d[s, ]
    mu <- vapply(seq_len(sd$n_mu), function(a) draw[[sprintf("mu[%d]", a)]],
                 numeric(1))
    beta <- vapply(seq_len(sd$n_cov),
                   function(j) draw[[sprintf("beta[1,%d]", j)]], numeric(1))
    gap <- function(t) {
      vapply(seq_len(n_gap),
             function(g) draw[[sprintf("cut_gap[%d,%d]", t, g)]], numeric(1))
    }
    ipd <- vapply(seq_len(sd$n_ipd), function(i) {
      a <- sd$mu_ipd[i]
      .ordered_patient_loglik(sd$y_ipd[i], mu[a] + sum(sd$X_ipd[i, ] * beta),
                              gap(set_of_mu[a]), link)
    }, numeric(1))
    agd <- vapply(seq_len(sd$n_agd_rows), function(k) {
      a <- sd$mu_agd[k]
      x <- matrix(sd$X_int[k, , ], sd$n_int)
      .ordered_row_loglik(counts[k, ], mu[a] + drop(x %*% beta),
                          gap(set_of_mu[a]), link)
    }, numeric(1))
    c(ipd, agd)
  }, numeric(sd$n_ipd + sd$n_agd_rows)))
}

test_that("a sampled ordered fit scores each patient and row as R/ordered.R", {
  skip_on_cran()
  skip_if_not_installed("loo")
  for (link in c("logit", "probit", "cloglog")) {
    fit <- .om_stan_fit(link)
    expect_s3_class(fit, "mlumr_fit")
    expect_identical(fit$family, "ordered")
    stored <- .log_lik_by_unit(fit, "observation")
    expect_true(all(is.finite(stored)), label = link)
    expect_equal(unname(stored), .om_r_log_lik(fit), tolerance = 1e-8,
                 label = link)
    for (unit in c("observation", "arm", "aggregate")) {
      loo_fit <- suppressWarnings(calculate_loo(fit, unit = unit))
      expect_true(is.finite(loo_fit$estimates["elpd_loo", "Estimate"]),
                  label = paste(link, unit))
      waic_fit <- suppressWarnings(calculate_waic(fit, unit = unit))
      expect_true(is.finite(waic_fit$estimates["elpd_waic", "Estimate"]),
                  label = paste(link, unit))
    }
    expect_output(print(fit), "Cut points")
    # The resolution check's two identities at every stored draw: the log
    # density moves at finer points by the change of the aggregate terms
    # alone, and the patients' terms do not move.
    fine <- .resolution_fine_data(fit, 2L * fit$data$n_int)
    engine <- .resolution_stan_engine(fit)
    at <- engine$evaluate(fine$stan_data)
    lr <- at$lp - engine$lp_fitted
    cols <- function(pattern) grep(pattern, colnames(at$gq), value = TRUE)
    agd <- cols("^log_lik_agd\\[")
    ipd <- cols("^log_lik_ipd\\[")
    stored <- as.matrix(fit$draws)
    expect_equal(lr, rowSums(at$gq[, agd]) - rowSums(stored[, agd]),
                 tolerance = 1e-8, label = paste(link, "aggregate change"))
    expect_equal(unname(at$gq[, ipd]), unname(stored[, ipd]),
                 tolerance = 1e-10, label = paste(link, "patients"))
    expect_true(isTRUE(.resolution_check_ratio(fit, at$gq, lr)))
  }
})
