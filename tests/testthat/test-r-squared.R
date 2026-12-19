# Bayesian and leave-one-out R squared on the index patients of a fit.
# Bayesian: var(mu) / (var(mu) + var_res) per draw, mu the fitted means of the
# patient rows on the outcome scale. Leave-one-out: 1 - weighted mean squared
# leave-one-out error over the weighted variance of y, per Bayesian bootstrap
# draw of Dirichlet weights, truncated to [-1, 1].

# ---- A fit built from stored draws ------------------------------------------

# Patient rows with two covariates and one aggregate row; the pointwise log
# likelihood of the patients is the family's own density at the fitted means,
# so PSIS sees a coherent model.
rsq_mock_fit <- function(family = "normal", link = NULL, model = "spfa",
                         n_ipd = 30L, n_draws = 200L, seed = 2026) {
  withr::local_seed(seed)
  link <- link %||% switch(family, binomial = "logit", normal = "identity",
                           "log")
  x <- cbind(stats::rnorm(n_ipd), stats::rnorm(n_ipd))
  exposure <- stats::runif(n_ipd, 0.5, 2)
  b_true <- c(0.6, -0.4)
  log_normal <- family == "normal" && link == "log"
  scale_b <- if (log_normal) 0.1 else 1
  mu_0 <- switch(family, binomial = -0.2, normal = if (log_normal) log(50) else 3,
                 log(2))
  eta_true <- mu_0 + scale_b * as.vector(x %*% b_true)
  if (family %in% c("poisson", "negbinomial")) {
    eta_true <- eta_true + log(exposure)
  }
  mean_true <- if (family == "binomial") stats::plogis(eta_true) else
    if (link == "log") exp(eta_true) else eta_true
  y <- switch(family,
    binomial = stats::rbinom(n_ipd, 1, mean_true),
    normal = stats::rnorm(n_ipd, mean_true, 1),
    poisson = stats::rpois(n_ipd, mean_true),
    negbinomial = stats::rnbinom(n_ipd, size = 5, mu = mean_true)
  )
  draws <- data.frame(mu_index = stats::rnorm(n_draws, mu_0, 0.05),
                      mu_comparator = stats::rnorm(n_draws, 0, 0.05))
  slopes <- cbind(stats::rnorm(n_draws, scale_b * b_true[1], 0.03),
                  stats::rnorm(n_draws, scale_b * b_true[2], 0.03))
  if (model == "spfa") {
    draws[["beta[1]"]] <- slopes[, 1]
    draws[["beta[2]"]] <- slopes[, 2]
  } else {
    draws[["beta_index[1]"]] <- slopes[, 1]
    draws[["beta_index[2]"]] <- slopes[, 2]
    draws[["beta_comparator[1]"]] <- slopes[, 1] + 1
    draws[["beta_comparator[2]"]] <- slopes[, 2] - 1
  }
  if (family == "normal") draws$sigma <- stats::rgamma(n_draws, 400, 400)
  if (family == "negbinomial") draws$phi <- stats::rgamma(n_draws, 50, 10)
  eta <- draws$mu_index + slopes %*% t(x)
  mu <- switch(family,
    binomial = stats::plogis(eta),
    normal = if (link == "log") exp(eta) else eta,
    sweep(exp(eta), 2, exposure, "*")
  )
  ll <- switch(family,
    binomial = t(apply(mu, 1, function(m) stats::dbinom(y, 1, m, log = TRUE))),
    normal = t(vapply(seq_len(n_draws), function(d) {
      stats::dnorm(y, mu[d, ], draws$sigma[d], log = TRUE)
    }, numeric(n_ipd))),
    poisson = t(apply(mu, 1, function(m) stats::dpois(y, m, log = TRUE))),
    negbinomial = t(vapply(seq_len(n_draws), function(d) {
      stats::dnbinom(y, size = draws$phi[d], mu = mu[d, ], log = TRUE)
    }, numeric(n_ipd)))
  )
  for (i in seq_len(n_ipd)) draws[[paste0("log_lik_ipd[", i, "]")]] <- ll[, i]
  draws[["log_lik_agd[1]"]] <- stats::rnorm(n_draws, -3, 0.1)

  sd <- list(n_ipd = n_ipd, n_agd_rows = 1L, X_ipd = x, y_ipd = y)
  if (family %in% c("poisson", "negbinomial")) sd$E_ipd <- exposure
  structure(list(
    family = family, link = link, model = model, draws = draws,
    stan_data = sd, data = list(covariates = c("x1", "x2")),
    sampling_args = list(chains = 2L), mu_true = mu
  ), class = "mlumr_fit")
}

rsq_families <- c("binomial", "normal", "poisson", "negbinomial")

quiet_r2 <- function(expr) suppressWarnings(suppressMessages(expr))

# ---- Bayesian R squared -----------------------------------------------------

rsq_fitted <- function(fit) suppressMessages(mlumr:::.ipd_fitted_means(fit))

test_that("the fitted means are the family's mean on the outcome scale", {
  for (family in rsq_families) {
    fit <- rsq_mock_fit(family)
    fitted <- rsq_fitted(fit)
    expect_equal(fitted$mu, unname(fit$mu_true), tolerance = 1e-12,
                 info = family)
    expect_identical(fitted$y, fit$stan_data$y_ipd, info = family)
  }
  fit <- rsq_mock_fit("normal", link = "log")
  expect_equal(rsq_fitted(fit)$mu, unname(fit$mu_true), tolerance = 1e-12)
  fit <- rsq_mock_fit("binomial", model = "relaxed")
  expect_equal(rsq_fitted(fit)$mu, unname(fit$mu_true), tolerance = 1e-12)
})

test_that("bayes_R2 is the hand computation for each family's residual variance", {
  for (family in rsq_families) {
    fit <- rsq_mock_fit(family, n_draws = 5L)
    mu <- fit$mu_true
    got <- quiet_r2(bayes_R2(fit, summary = FALSE))
    expect_length(got, 5L)
    for (d in 1:5) {
      m <- mu[d, ]
      v_res <- switch(family,
        binomial = mean(m * (1 - m)),
        normal = fit$draws$sigma[d]^2,
        poisson = mean(m),
        negbinomial = mean(m + m^2 / fit$draws$phi[d])
      )
      v_mu <- sum((m - mean(m))^2) / (length(m) - 1)
      expect_equal(got[d], v_mu / (v_mu + v_res), tolerance = 1e-12,
                   info = paste(family, d))
    }
  }
})

test_that("bayes_R2 lies in [0, 1] and summarizes its draws", {
  for (family in rsq_families) {
    fit <- rsq_mock_fit(family)
    r2 <- quiet_r2(bayes_R2(fit, summary = FALSE))
    expect_true(all(r2 >= 0 & r2 <= 1), info = family)
    s <- quiet_r2(bayes_R2(fit, probs = c(0.1, 0.9)))
    expect_s3_class(s, "data.frame")
    expect_identical(s$statistic, "bayes_R2")
    expect_equal(s$mean, mean(r2))
    expect_equal(s$q10, unname(stats::quantile(r2, 0.1)))
  }
})

test_that("the message says the aggregate rows are not part of it", {
  fit <- rsq_mock_fit()
  expect_message(bayes_R2(fit), "index patients only")
  expect_message(suppressWarnings(loo_R2(fit)), "index patients only")
})

# ---- Leave-one-out R squared ------------------------------------------------

test_that("the leave-one-out value is the direct computation for fixed weights", {
  withr::local_seed(2026)
  n <- 12L
  y <- stats::rnorm(n, 5, 2)
  mu_loo <- y + stats::rnorm(n, 0, 0.5)
  e <- mu_loo - y
  # Equal weights: one minus the sum of squared errors over the total sum of
  # squares.
  w_eq <- matrix(1 / n, 1, n)
  expect_equal(mlumr:::.loo_r2_from_weights(y, mu_loo, w_eq),
               1 - sum(e^2) / sum((y - mean(y))^2), tolerance = 1e-12)
  # Unequal fixed weights, row by row.
  w <- matrix(stats::rexp(3 * n), 3, n)
  w <- w / rowSums(w)
  got <- mlumr:::.loo_r2_from_weights(y, mu_loo, w)
  for (s in 1:3) {
    ws <- w[s, ]
    var_y <- sum(ws * (y - sum(ws * y))^2) * n / (n - 1)
    mse <- sum(ws * e^2) * n / (n - 1)
    expect_equal(got[s], max(-1, min(1, 1 - mse / var_y)), tolerance = 1e-12,
                 info = paste("row", s))
  }
})

test_that("an offset added to the outcomes and the predictions changes nothing", {
  withr::local_seed(2026)
  n <- 40L
  y <- stats::rnorm(n, 0, 2)
  mu_loo <- y + stats::rnorm(n, 0.3, 1)
  w <- matrix(stats::rexp(50 * n), 50, n)
  w <- w / rowSums(w)
  base <- mlumr:::.loo_r2_from_weights(y, mu_loo, w)
  expect_equal(mlumr:::.loo_r2_from_weights(y + 1e8, mu_loo + 1e8, w), base,
               tolerance = 1e-6)
})

test_that("constant outcomes give no value instead of a clipped one", {
  withr::local_seed(2026)
  n <- 30L
  w <- matrix(stats::rexp(200 * n), 200, n)
  w <- w / rowSums(w)
  for (v in c(0.1, 1 / 3, 3)) {
    got <- mlumr:::.loo_r2_from_weights(rep(v, n),
                                        v + stats::rnorm(n, 0, 0.1), w)
    expect_false(any(got %in% 1), info = paste("y =", v))
    expect_true(all(is.na(got)), info = paste("y =", v))
  }
  # All zero, as for a binary outcome without events.
  got <- mlumr:::.loo_r2_from_weights(rep(0, n), stats::runif(n, 0, 0.2), w)
  expect_true(all(is.na(got)))
})

test_that("the leave-one-out value is the per-row weighted computation", {
  withr::local_seed(2026)
  n <- 25L
  y <- stats::rnorm(n, 1e6, 1)
  mu_loo <- y + stats::rnorm(n, 0, 0.5)
  w <- matrix(stats::rexp(20 * n), 20, n)
  w <- w / rowSums(w)
  got <- mlumr:::.loo_r2_from_weights(y, mu_loo, w)
  for (s in 1:20) {
    ws <- w[s, ]
    ybar <- sum(ws * y)
    var_y <- sum(ws * (y - ybar)^2) * n / (n - 1)
    mse <- sum(ws * (mu_loo - y)^2) * n / (n - 1)
    expect_equal(got[s], max(-1, min(1, 1 - mse / var_y)), tolerance = 1e-8,
                 info = paste("row", s))
  }
})

test_that("loo_R2 refuses index outcomes that are all equal", {
  fit <- rsq_mock_fit("binomial")
  fit$stan_data$y_ipd[] <- 1
  expect_error(quiet_r2(loo_R2(fit)), "same outcome")
})

test_that("the value is truncated to [-1, 1]", {
  y <- c(1, 2, 3, 4)
  w <- matrix(1 / 4, 1, 4)
  expect_identical(mlumr:::.loo_r2_from_weights(y, y + 100, w), -1)
  expect_identical(mlumr:::.loo_r2_from_weights(y, y, w), 1)
})

test_that("a biased prediction lowers the value where an error variance would not", {
  withr::local_seed(2026)
  n <- 50L
  y <- stats::rnorm(n, 0, 1)
  mu_loo <- y + 2 + stats::rnorm(n, 0, 0.05)
  w <- matrix(stats::rexp(20 * n), 20, n)
  w <- w / rowSums(w)
  e <- mu_loo - y
  weighted_var <- function(v) {
    rowSums(w * (matrix(v, nrow(w), n, byrow = TRUE) - as.vector(w %*% v))^2) *
      n / (n - 1)
  }
  var_y <- weighted_var(y)
  var_e <- weighted_var(e)
  variance_form <- 1 - var_e / var_y
  got <- mlumr:::.loo_r2_from_weights(y, mu_loo, w)
  expect_true(all(variance_form > 0.9))
  expect_true(all(got < 0))
})

test_that("loo_R2 is PSIS leave-one-out means with seeded Dirichlet weights", {
  skip_if_not_installed("loo")
  for (family in rsq_families) {
    fit <- rsq_mock_fit(family)
    got <- quiet_r2(loo_R2(fit, summary = FALSE, seed = 11))
    ll <- as.matrix(fit$draws[, paste0("log_lik_ipd[", 1:30, "]")])
    r_eff <- loo::relative_eff(exp(sweep(ll, 2, apply(ll, 2, max))),
                               chain_id = rep(1:2, each = 100))
    psis <- suppressWarnings(loo::psis(-ll, r_eff = r_eff))
    mu_loo <- suppressWarnings(
      loo::E_loo(fit$mu_true, psis, log_ratios = -ll)
    )$value
    w <- withr::with_seed(11, matrix(stats::rexp(200 * 30), 200, 30))
    w <- w / rowSums(w)
    expect_equal(got, mlumr:::.loo_r2_from_weights(fit$stan_data$y_ipd,
                                                   mu_loo, w),
                 tolerance = 1e-10, info = family)
    expect_true(all(got >= -1 & got <= 1), info = family)
  }
})

test_that("loo_R2 warns when only the Pareto k of the means is high", {
  skip_if_not_installed("loo")
  fit <- rsq_mock_fit()
  n_draws <- nrow(fit$draws)
  withr::local_seed(2026)
  # Light-tailed log likelihoods give well-behaved ratios, while a Cauchy
  # intercept gives fitted means with tails too heavy for PSIS.
  for (i in 1:30) {
    fit$draws[[paste0("log_lik_ipd[", i, "]")]] <- stats::rnorm(n_draws, -1, 0.1)
  }
  fit$draws$mu_index <- stats::rcauchy(n_draws, 3, 0.5)
  ll <- as.matrix(fit$draws[, paste0("log_lik_ipd[", 1:30, "]")])
  r_eff <- loo::relative_eff(exp(sweep(ll, 2, apply(ll, 2, max))),
                             chain_id = rep(1:2, each = n_draws / 2))
  psis <- loo::psis(-ll, r_eff = r_eff)
  k_max <- min(1 - 1 / log10(n_draws), 0.7)
  expect_true(all(loo::pareto_k_values(psis) < k_max))
  mu <- suppressMessages(mlumr:::.ipd_fitted_means(fit))$mu
  k_mean <- loo::E_loo(mu, psis, log_ratios = -ll)$pareto_k
  expect_true(all(k_mean > k_max))
  expect_warning(suppressMessages(loo_R2(fit)),
                 "Pareto k of the leave-one-out mean is above 0.57 for 30 of 30")
})

test_that("R squared needs only the index patients' columns", {
  skip_if_not_installed("loo")
  for (model in c("spfa", "relaxed")) {
    fit <- rsq_mock_fit("binomial", model = model)
    lean <- fit
    unused <- "^(mu_comparator|beta_comparator\\[|log_lik_agd\\[)"
    lean$draws <- lean$draws[, !grepl(unused, names(lean$draws))]
    expect_identical(quiet_r2(bayes_R2(lean, summary = FALSE)),
                     quiet_r2(bayes_R2(fit, summary = FALSE)), info = model)
    expect_identical(quiet_r2(loo_R2(lean, summary = FALSE)),
                     quiet_r2(loo_R2(fit, summary = FALSE)), info = model)
  }
})

test_that("the seed fixes the weights and the global stream is untouched", {
  skip_if_not_installed("loo")
  fit <- rsq_mock_fit()
  set.seed(99)
  before <- .Random.seed
  a <- quiet_r2(loo_R2(fit, summary = FALSE, seed = 5))
  expect_identical(.Random.seed, before)
  b <- quiet_r2(loo_R2(fit, summary = FALSE, seed = 5))
  expect_identical(a, b)
  expect_identical(.Random.seed, before)
  d <- quiet_r2(loo_R2(fit, summary = FALSE))
  expect_identical(d, quiet_r2(loo_R2(fit, summary = FALSE, seed = 2026)))
  expect_false(identical(a, d))
  expect_identical(.Random.seed, before)
  s <- quiet_r2(loo_R2(fit))
  expect_identical(s$statistic, "loo_R2")
})

# ---- Refusals ---------------------------------------------------------------

test_that("survival fits are refused by name with a pointer to the curves", {
  fit <- rsq_mock_fit()
  fit$family <- "survival"
  expect_error(bayes_R2(fit), "not defined for survival fits.*geom_km")
  expect_error(loo_R2(fit), "not defined for survival fits.*geom_km")
})

test_that("arguments are checked", {
  fit <- rsq_mock_fit()
  expect_error(bayes_R2(fit, summary = NA), "summary")
  expect_error(loo_R2(fit, seed = -1), "seed")
  expect_error(loo_R2(fit, seed = c(1, 2)), "seed")
  expect_error(bayes_R2(fit, probs = 2), "probs")
  small <- rsq_mock_fit(n_ipd = 1L)
  expect_error(quiet_r2(bayes_R2(small)), "at least two index patients")
  bare <- fit
  bare$draws <- bare$draws[, !grepl("^log_lik_ipd", names(bare$draws))]
  expect_error(quiet_r2(loo_R2(bare)), "log_lik_ipd")
})

# ---- Fitted models ----------------------------------------------------------

rsq_fit_family <- function(family) {
  withr::local_seed(2026)
  n <- 80L
  ipd_df <- data.frame(trt = "A", x = stats::rnorm(n))
  args_agd <- list(cov_means = "x_mean", cov_sds = "x_sd", family = family)
  if (family == "binomial") {
    ipd_df$y <- stats::rbinom(n, 1, stats::plogis(-0.3 + 0.8 * ipd_df$x))
    agd_df <- data.frame(trt = "B", n = 100, r = 45, x_mean = 0.2, x_sd = 1)
    args_agd <- c(args_agd, outcome_n = "n", outcome_r = "r")
  } else if (family == "normal") {
    ipd_df$y <- 10 + 2 * ipd_df$x + stats::rnorm(n)
    agd_df <- data.frame(trt = "B", n = 100, m = 11, se = 0.2, x_mean = 0.2,
                         x_sd = 1)
    args_agd <- c(args_agd, outcome_n = "n", outcome_mean = "m",
                  outcome_se = "se")
  } else {
    ipd_df$E <- stats::runif(n, 0.5, 1.5)
    rate <- ipd_df$E * exp(0.5 + 0.6 * ipd_df$x)
    ipd_df$y <- if (family == "poisson") stats::rpois(n, rate) else
      stats::rnbinom(n, size = 4, mu = rate)
    agd_df <- data.frame(trt = "B", n = 100, r = 190, E = 100, x_mean = 0.2,
                         x_sd = 1)
    args_agd <- c(args_agd, outcome_n = "n", outcome_r = "r",
                  outcome_E = "E")
  }
  ipd <- if (family %in% c("poisson", "negbinomial")) {
    set_ipd(ipd_df, "trt", "y", "x", family = family, exposure = "E")
  } else {
    set_ipd(ipd_df, "trt", "y", "x", family = family)
  }
  agd <- do.call(set_agd, c(list(agd_df, "trt"), args_agd))
  dat <- suppressWarnings(add_integration(
    combine_data(ipd, agd), n_int = 32, verbose = FALSE,
    x = distr(qnorm, mean = x_mean, sd = x_sd)
  ))
  suppressWarnings(mlumr(dat, chains = 2, iter = 400, warmup = 200,
                         seed = 2026, refresh = 0, verbose = FALSE))
}

test_that("a fitted model of each family gives both values", {
  skip_on_cran()
  skip_if_not_installed("loo")
  for (family in rsq_families) {
    fit <- rsq_fit_family(family)
    fitted <- rsq_fitted(fit)
    # The fitted means reproduce the log likelihood Stan stored.
    y <- fitted$y
    ll <- as.matrix(fit$draws[, paste0("log_lik_ipd[", seq_along(y), "]")])
    dens <- switch(family,
      binomial = t(apply(fitted$mu, 1, stats::dbinom, x = y, size = 1,
                         log = TRUE)),
      normal = t(vapply(seq_len(nrow(fitted$mu)), function(d) {
        stats::dnorm(y, fitted$mu[d, ], fit$draws$sigma[d], log = TRUE)
      }, numeric(length(y)))),
      poisson = t(apply(fitted$mu, 1, stats::dpois, x = y, log = TRUE)),
      negbinomial = t(vapply(seq_len(nrow(fitted$mu)), function(d) {
        stats::dnbinom(y, size = fit$draws$phi[d], mu = fitted$mu[d, ],
                       log = TRUE)
      }, numeric(length(y))))
    )
    expect_equal(unname(dens), unname(ll), tolerance = 1e-6, info = family)
    b <- quiet_r2(bayes_R2(fit, summary = FALSE))
    l <- quiet_r2(loo_R2(fit, summary = FALSE))
    expect_true(all(b >= 0 & b <= 1), info = family)
    expect_true(all(l >= -1 & l <= 1), info = family)
    # The covariate carries signal, so the fit beats the mean of y.
    expect_gt(mean(b), 0.05, label = paste(family, "bayes_R2"))
    expect_gt(stats::median(l), 0, label = paste(family, "loo_R2"))
  }
})

test_that("loo_predictive_metric() is loo's function on the inputs of loo_R2()", {
  skip_if_not_installed("loo")
  for (family in rsq_families) {
    fit <- rsq_mock_fit(family)
    ll <- as.matrix(fit$draws[, paste0("log_lik_ipd[", 1:30, "]")])
    r_eff <- loo::relative_eff(exp(sweep(ll, 2, apply(ll, 2, max))),
                               chain_id = rep(1:2, each = 100))
    metrics <- c("mae", "rmse", "mse",
                 if (family == "binomial") c("acc", "balanced_acc"))
    for (m in metrics) {
      got <- quiet_r2(loo::loo_predictive_metric(fit, metric = m))
      want <- suppressWarnings(loo::loo_predictive_metric(
        unname(fit$mu_true), fit$stan_data$y_ipd, ll, metric = m, r_eff = r_eff
      ))
      expect_equal(got, want, tolerance = 1e-12, info = paste(family, m))
    }
  }
  expect_error(quiet_r2(loo::loo_predictive_metric(rsq_mock_fit("normal"),
                                                   metric = "acc")),
               "is for binary outcomes", fixed = TRUE)
  surv <- rsq_mock_fit("normal")
  surv$family <- "survival"
  expect_error(quiet_r2(loo::loo_predictive_metric(surv)),
               "The leave-one-out predictive metric is not defined for survival fits",
               fixed = TRUE)
  expect_message(loo::loo_predictive_metric(rsq_mock_fit("normal")),
                 "The leave-one-out predictive metric uses the index patients only",
                 fixed = TRUE)
})
