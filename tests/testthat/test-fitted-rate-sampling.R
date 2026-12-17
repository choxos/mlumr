# fitted_rate() on sampled Poisson fits: one of three treatments
# (helper-several-treatments.R: A, B and C, two patient-level and four
# aggregate studies), under study and under hierarchical intercepts. The
# checks are identities on the same posterior draws, not bounds on their
# values: a patient arm's fitted rate is its patients' expected counts, the
# program's `log_lambda_ipd` (log exposure included), summed and divided by
# their exposure; an aggregate arm of one row is its study, whose rate the
# program reports as `rate_pop` at the arm's own intercept. And a
# two-treatment fit (spfa and relaxed), whose draws carry the names
# `mu_index`, `mu_comparator` and `beta` or `beta_index`, `beta_comparator`.

.fr_sampled <- function(intercepts) {
  sim <- .sim_several("poisson", intercepts,
                      per_trt = if (intercepts == "hierarchical") 3L else 2L)
  args <- list(sim$data, model = "spfa", intercepts = intercepts,
               chains = 2, iter = 600, warmup = 300, seed = 2026,
               refresh = 0, verbose = FALSE)
  if (intercepts == "hierarchical") args$prior_het <- prior_normal(0, 0.5)
  suppressWarnings(do.call(mlumr, args))
}

for (intercepts in c("study", "hierarchical")) {
  test_that(paste("fitted rates are the program's on its draws:", intercepts), {
    skip_on_cran()
    skip_if_not_installed("rstan")
    fit <- .fr_sampled(intercepts)
    d <- fitted_rate(fit, summary = FALSE)
    tab <- fitted_rate(fit)
    lay <- fit$layout
    sd <- fit$stan_data
    arms <- fit$data$arms
    expect_identical(tab$variable, names(d))
    expect_true(all(is.finite(as.matrix(d)) & as.matrix(d) > 0))
    for (j in seq_len(nrow(arms))) {
      s <- arms$study[[j]]
      col <- sprintf("fitted_rate[%s (%s)]", s, arms$treatment[[j]])
      if (arms$type[[j]] == "ipd") {
        i <- which(fit$data$ipd$data$.study == s)
        lam <- exp(as.matrix(fit$draws[sprintf("log_lambda_ipd[%d]", i)]))
        expect_equal(d[[col]], unname(rowSums(lam)) / sum(sd$E_ipd[i]),
                     tolerance = 1e-10, info = paste(intercepts, s))
      } else {
        pop <- lay$populations$pop[lay$populations$label == s]
        a <- lay$mu_agd[fit$data$agd$data$.study == s]
        expect_length(a, 1L)
        expect_equal(d[[col]],
                     fit$draws[[sprintf("rate_pop[%d,%d]", a, pop)]],
                     tolerance = 1e-10, info = paste(intercepts, s))
      }
    }
    expect_equal(tab$mean, unname(colMeans(d)), tolerance = 1e-12)
  })
}

test_that("fitted rates of a two-treatment fit are the program's on its draws", {
  skip_on_cran()
  skip_if_not_installed("rstan")
  dat <- .mixed_data("poisson", "poisson",
                     .sim_exponential(n_ipd = 150L, n_agd = 150L))
  for (model in c("spfa", "relaxed")) {
    fit <- suppressWarnings(mlumr(dat, model = model, chains = 2, iter = 600,
                                  warmup = 300, seed = 2026, refresh = 0,
                                  verbose = FALSE))
    d <- fitted_rate(fit, summary = FALSE)
    sd <- fit$stan_data
    lam <- exp(as.matrix(fit$draws[sprintf("log_lambda_ipd[%d]",
                                           seq_len(sd$n_ipd))]))
    expect_equal(d[[1L]], unname(rowSums(lam)) / sum(sd$E_ipd),
                 tolerance = 1e-10, info = model)
    expect_equal(d[[2L]], fit$draws[["rate_comparator_comparator"]],
                 tolerance = 1e-10, info = model)
  }
})
