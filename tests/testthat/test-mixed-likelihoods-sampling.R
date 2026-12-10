# One data set read four ways. Event times from an exponential model with
# one covariate (helper-mixed-likelihoods.R, seed 2026), 1500 patients in each
# arm, every patient followed for 2 time units: the index arm as patients and
# the comparator as one aggregate row, each read either as a binary outcome
# by the follow-up time or as an event count over the person-time at risk.
#
#   binomial / binomial   both binary, complementary log-log link; with equal
#                         follow-up the offset log(2) sits in both intercepts
#   poisson / poisson     both counts
#   binomial / poisson    the pairs on the shared log hazard
#   poisson / binomial
#
# Under the shared prognostic factors the difference of the two intercepts is
# the conditional log hazard ratio in every reading. Each posterior mean must
# lie within 3 posterior SDs of the true value, and the four must agree with
# one another: each difference within 3 times the larger of the two SDs. The
# binary readings and the count readings use different information (whether
# the event happened by t, or the time at risk), so they are not equal, but
# they estimate one quantity. The two-parameter binomial is fitted to the
# binary aggregate row of the same data as well.

.sampling_frames <- function() {
  .sim_exponential(n_ipd = 1500L, n_agd = 1500L, follow_up = 2)
}

.sampling_cache <- new.env()
.sampling_fit <- function(ipd, agd, agd_likelihood = NULL) {
  key <- paste(ipd, agd, agd_likelihood %||% "", sep = "_")
  if (is.null(.sampling_cache[[key]])) {
    frames <- .sampling_cache$frames %||% .sampling_frames()
    .sampling_cache$frames <- frames
    dat <- .mixed_data(ipd, agd, frames)
    link <- if (ipd == "binomial" && agd == "binomial") "cloglog"
    .sampling_cache[[key]] <- mlumr(dat, model = "spfa", link = link,
                                    agd_likelihood = agd_likelihood,
                                    chains = 4, iter = 1500, warmup = 750,
                                    seed = 2026, refresh = 0, verbose = FALSE)
  }
  .sampling_cache[[key]]
}
.log_hr_draws <- function(fit) fit$draws$mu_index - fit$draws$mu_comparator
.readings <- list(c("binomial", "binomial"), c("poisson", "poisson"),
                  c("binomial", "poisson"), c("poisson", "binomial"))

.expect_recovers <- function(fit, truth) {
  d <- .log_hr_draws(fit)
  expect_lte(abs(mean(d) - truth), 3 * stats::sd(d))
  rhat <- fit$summary$Rhat[is.finite(fit$summary$Rhat)]
  expect_lt(max(rhat), 1.01)
}

for (r in .readings) {
  label <- sprintf("%s patients with %s rows recover the log hazard ratio",
                   r[1L], r[2L])
  test_that(label, {
    skip_on_cran()
    fit <- .sampling_fit(r[1L], r[2L])
    .expect_recovers(fit, .sampling_frames()$log_hr)
    expect_equal(fit$diagnostics$n_divergent, 0)
  })
}

test_that("the four readings of one data set agree", {
  skip_on_cran()
  d <- lapply(.readings, function(r) .log_hr_draws(.sampling_fit(r[1L], r[2L])))
  for (pair in utils::combn(length(d), 2L, simplify = FALSE)) {
    a <- d[[pair[1L]]]
    b <- d[[pair[2L]]]
    expect_lte(abs(mean(a) - mean(b)), 3 * max(stats::sd(a), stats::sd(b)))
  }
})

test_that("a binary and count fit reports rates whichever side is binary", {
  skip_on_cran()
  for (r in .readings[3:4]) {
    fit <- .sampling_fit(r[1L], r[2L])
    expect_identical(c(fit$family, fit$link), c("poisson", "log"))
    expect_identical(fit$likelihood, c(ipd = r[1L], agd = r[2L]))
    # The rate ratio of the populations is the hazard ratio under the shared
    # prognostic factors.
    expect_equal(log(fit$draws$delta_index), .log_hr_draws(fit),
                 tolerance = 1e-8)
    expect_equal(log(fit$draws$delta_comparator), .log_hr_draws(fit),
                 tolerance = 1e-8)
    pred <- predict(fit)
    expect_identical(nrow(pred), 4L)
    expect_true(all(pred$mean > 0))
    me <- marginal_effects(fit)
    expect_identical(unique(me$effect), "RR")
    expect_true(all(is.finite(suppressMessages(bayes_R2(fit, summary = FALSE)))))
    expect_output(print(fit), "Likelihood: ")
  }
})

test_that("the pointwise terms of a pair are each side's own likelihood", {
  skip_on_cran()
  fit <- .sampling_fit("binomial", "poisson")
  sd <- fit$stan_data
  draw <- fit$draws[17L, ]
  eta <- draw$mu_index + drop(sd$X_ipd %*% draw[["beta[1]"]]) +
    log(sd$follow_up_ipd)
  p <- -expm1(-exp(eta))
  expect_equal(unlist(draw[sprintf("log_lik_ipd[%d]", seq_len(sd$n_ipd))],
                      use.names = FALSE),
               ifelse(sd$y_ipd == 1L, log(p), log1p(-p)), tolerance = 1e-10)
  eta_int <- draw$mu_comparator + sd$X_int[1L, , 1L] * draw[["beta[1]"]]
  expect_equal(draw[["log_lik_agd[1]"]],
               stats::dpois(sd$r_agd[1L], sd$E_agd[1L] * mean(exp(eta_int)),
                            log = TRUE),
               tolerance = 1e-10)

  fit <- .sampling_fit("poisson", "binomial")
  sd <- fit$stan_data
  draw <- fit$draws[17L, ]
  eta_int <- draw$mu_comparator + sd$X_int[1L, , 1L] * draw[["beta[1]"]] +
    log(sd$follow_up_agd[1L])
  p <- -expm1(-exp(eta_int))
  expect_equal(draw[["log_lik_agd[1]"]],
               lchoose(sd$n_agd[1L], sd$r_agd[1L]) +
                 sd$r_agd[1L] * log(mean(p)) +
                 (sd$n_agd[1L] - sd$r_agd[1L]) * log(mean(1 - p)),
               tolerance = 1e-10)
  expect_identical(ncol(extract_log_lik(fit)), sd$n_ipd + 1L)
})

test_that("the two-parameter binomial rows recover the log hazard ratio", {
  skip_on_cran()
  for (r in list(c("binomial", "binomial"), c("poisson", "binomial"))) {
    fit <- .sampling_fit(r[1L], r[2L], agd_likelihood = "binomial2")
    expect_identical(fit$likelihood[["agd"]], "binomial2")
    .expect_recovers(fit, .sampling_frames()$log_hr)
    expect_equal(fit$diagnostics$n_divergent, 0)
    # Next to the plain binomial of the same row.
    a <- .log_hr_draws(fit)
    b <- .log_hr_draws(.sampling_fit(r[1L], r[2L]))
    expect_lte(abs(mean(a) - mean(b)), 3 * max(stats::sd(a), stats::sd(b)))
  }
})
