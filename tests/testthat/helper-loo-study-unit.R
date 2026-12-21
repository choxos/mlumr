# Fixtures for the study unit: two-treatment data whose sources hold several
# studies, and mocked fits of either data shape whose stored draws and terms
# come from the installed programs, so that moment matching and the refit
# route run on them.

# Index patients in studies P1 and P2, comparator rows in studies G1 and G2.
.tts_data <- function(n = 60L, studies_ipd = c("P1", "P2"),
                      studies_agd = c("G1", "G1", "G2", "G2"), seed = 2026) {
  withr::local_seed(seed)
  x1 <- stats::rbinom(n, 1, 0.5)
  x2 <- stats::rnorm(n)
  y <- stats::rbinom(n, 1, stats::plogis(-0.3 + 0.8 * x1 + 0.3 * x2))
  ipd <- set_ipd(data.frame(trt = "A", study = rep_len(studies_ipd, n), y = y,
                            x1 = x1, x2 = x2),
                 "trt", "y", c("x1", "x2"), study = "study")
  agd <- set_agd(data.frame(trt = "B", study = studies_agd,
                            n = c(150, 120, 100, 200)[seq_along(studies_agd)],
                            r = c(50, 45, 32, 80)[seq_along(studies_agd)],
                            x1_mean = c(0.45, 0.5, 0.4, 0.5)[seq_along(studies_agd)],
                            x2_mean = 0, x2_sd = 1),
                 "trt", outcome_n = "n", outcome_r = "r",
                 cov_means = c("x1_mean", "x2_mean"), cov_sds = c(NA, "x2_sd"),
                 study = "study")
  suppressWarnings(add_integration(combine_data(ipd, agd), n_int = 32L, verbose = FALSE,
                                   x1 = distr(qbern, prob = x1_mean),
                                   x2 = distr(stats::qnorm, mean = x2_mean, sd = x2_sd)))
}

# A mocked fit whose stored draws and terms come from the installed program
# at drawn parameter values.
.tts_fit <- function(dat = .tts_data(), S = 400L) {
  fit <- .mm_mock_fit(dat, model = "spfa")
  model <- .loo_mm_model(fit)
  withr::local_seed(2026)
  pars <- matrix(stats::rnorm(S * length(model$pars), 0, 0.15), S)
  colnames(pars) <- .loo_mm_column_names(model$pars)
  upars <- .loo_mm_unconstrain(model, pars)
  ll <- .loo_mm_log_lik(model, fit, upars)
  n_ipd <- fit$stan_data$n_ipd
  colnames(ll) <- c(sprintf("log_lik_ipd[%d]", seq_len(n_ipd)),
                    sprintf("log_lik_agd[%d]", seq_len(ncol(ll) - n_ipd)))
  lp__ <- apply(upars, 1L, function(u) {
    rstan::log_prob(model$instance, u, adjust_transform = TRUE)
  })
  fit$draws <- as.data.frame(cbind(pars, ll, lp__ = lp__), optional = TRUE)
  fit$chain_ids <- rep(1:2, each = S / 2L)
  fit
}

# Program draws for any mocked fit: unconstrained draws around zero,
# constrained by the program, with the terms and the log density the program
# gives at them.
.program_draws <- function(fit, S = 400L, sd = 0.1) {
  model <- .loo_mm_model(fit)
  withr::local_seed(2026)
  u <- matrix(stats::rnorm(S * model$n_upars, 0, sd), S)
  cols <- .loo_mm_column_names(model$pars)
  pars <- t(vapply(seq_len(S), function(s) {
    model$sfi$constrain_pars(u[s, ])[seq_along(cols)]
  }, numeric(length(cols))))
  colnames(pars) <- cols
  ll <- .loo_mm_log_lik(model, fit, u)
  n_ipd <- fit$stan_data$n_ipd
  colnames(ll) <- c(sprintf("log_lik_ipd[%d]", seq_len(n_ipd)),
                    sprintf("log_lik_agd[%d]", seq_len(ncol(ll) - n_ipd)))
  lp__ <- apply(u, 1L, function(x) {
    rstan::log_prob(model$instance, x, adjust_transform = TRUE)
  })
  fit$draws <- as.data.frame(cbind(pars, ll, lp__ = lp__), optional = TRUE)
  fit$chain_ids <- rep(1:2, each = S / 2L)
  fit
}

# A stand-in for the refit's sampler: the fit's stored draws pulled toward
# their mean, so that every refit's estimate passes its checks and a test
# sees which units are refitted, not the quality of mocked draws.
.pulled_sampler <- function(fit, pull = 0.02) {
  d <- .loo_mm_draws(fit, .loo_mm_model(fit))
  m <- colMeans(d)
  d <- sweep(sweep(d, 2L, m) * pull, 2L, m, "+")
  function(object, model_cut, sd_cut, inits, iter, seed, adapt_delta = NULL) {
    list(draws = d, chain_id = rep(1:4, each = nrow(d) / 4L),
         adapt_delta = 0.8, divergent = 0, treedepth = 0, rhat = 1,
         ess_bulk = 1000, ess_tail = 1000, seconds = 0)
  }
}
