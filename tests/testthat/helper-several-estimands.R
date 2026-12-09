# Fits of the second shape whose draws hang together: parameter draws are
# drawn at random, the program's generated quantities are computed from them
# by rstan::gqs(), and the intercepts and slopes are added as the program
# forms them without the QR step. Nothing is sampled, so the estimands can be
# checked draw by draw against the program's own output.

# The transformed parameters `mu[a]` and `beta[g,c]` of parameter draws.
.estimand_parameters <- function(stan_data, n_draws) {
  n_mu <- stan_data$n_mu
  slopes <- matrix(stats::rnorm(n_draws * stan_data$n_slope_par, 0, 0.3),
                   n_draws)
  pars <- list()
  if (stan_data$hierarchical == 1L) {
    k <- stan_data$n_trt
    mu_0 <- stats::rnorm(n_draws, -0.3, 0.3)
    d <- matrix(stats::rnorm(n_draws * (k - 1L), 0.3, 0.3), n_draws)
    tau <- stats::runif(n_draws, 0.2, 0.9)
    z <- matrix(stats::rnorm(n_draws * n_mu), n_draws)
    mu <- mu_0 + cbind(0, d)[, stan_data$trt_of_mu, drop = FALSE] + tau * z
    pars <- c(pars, stats::setNames(as.data.frame(slopes),
                                    sprintf("beta_tilde[%d]",
                                            seq_len(ncol(slopes)))),
              list(`mu_0[1]` = mu_0),
              stats::setNames(as.data.frame(d),
                              sprintf("d_trt[%d]", seq_len(k - 1L))),
              list(`tau[1]` = tau),
              stats::setNames(as.data.frame(z), sprintf("z_mu[%d]",
                                                        seq_len(n_mu))))
  } else {
    mu <- matrix(stats::rnorm(n_draws * n_mu, -0.2, 0.5), n_draws)
    coef <- cbind(mu, slopes)
    pars <- stats::setNames(as.data.frame(coef),
                            sprintf("beta_tilde[%d]", seq_len(ncol(coef))))
  }
  list(pars = pars, mu = mu, slopes = slopes)
}

# Give `fit` `n_draws` draws that the program's generated quantities match.
.estimand_draws <- function(fit, n_draws = 20L, seed = 2026) {
  withr::local_seed(seed)
  sd <- fit$stan_data
  stopifnot(!isTRUE(as.logical(sd$qr)))
  p <- .estimand_parameters(sd, n_draws)
  pars <- p$pars
  if (fit$family == "normal") pars$sigma <- stats::runif(n_draws, 0.6, 1.4)
  if (fit$family == "negbinomial") {
    pars$`inv_sqrt_phi[1]` <- stats::runif(n_draws, 0.2, 0.6)
  }
  pars <- as.data.frame(pars, check.names = FALSE)
  program <- get_family_config(fit$family)$stan_prefix
  utils::capture.output(
    gq <- rstan::gqs(stanmodels[[program]], data = sd,
                     draws = as.matrix(pars))
  )
  gq <- as.data.frame(as.matrix(gq), check.names = FALSE)
  map <- sd$slope_map
  beta <- list()
  for (g in seq_len(nrow(map))) {
    for (c in seq_len(ncol(map))) {
      beta[[sprintf("beta[%d,%d]", g, c)]] <- p$slopes[, map[g, c]]
    }
  }
  mu <- stats::setNames(as.data.frame(p$mu),
                        sprintf("mu[%d]", seq_len(ncol(p$mu))))
  fit$draws <- cbind(pars, mu, as.data.frame(beta, check.names = FALSE), gq)
  fit
}

# A fit of simulated data of the second shape with consistent draws.
.estimand_fit <- function(family = "binomial", intercepts = "study",
                          model = "spfa", ..., per_trt = NULL,
                          n_draws = 20L, sim = NULL) {
  per_trt <- per_trt %||% if (intercepts == "hierarchical") 3L else 2L
  sim <- sim %||% .sim_several(family, intercepts, per_trt = per_trt)
  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  args <- list(...)
  if (intercepts == "hierarchical" && is.null(args$prior_het)) {
    args$prior_het <- prior_normal(0, 0.5)
  }
  fit <- suppressWarnings(do.call(.several_fit, c(
    list(sim$data, model = model, intercepts = intercepts), args
  )))
  .estimand_draws(fit, n_draws)
}

# Data of the second shape with two treatments: A in a patient-level study S1
# and an aggregate study S2, B in an aggregate study S3.
.sim_two_treatments <- function() {
  withr::local_seed(2026)
  n <- 120
  x1 <- stats::rnorm(n)
  x2 <- stats::rnorm(n)
  y <- stats::rbinom(n, 1, stats::plogis(-0.2 + 0.5 * x1 - 0.3 * x2))
  ipd <- set_ipd(data.frame(trt = "A", study = "S1", y = y, x1 = x1, x2 = x2),
                 "trt", "y", c("x1", "x2"), study = "study")
  agd <- set_agd(data.frame(trt = c("A", "B"), study = c("S2", "S3"),
                            n = c(150, 160), r = c(60, 80),
                            x1_mean = c(0.3, -0.2), x1_sd = 1,
                            x2_mean = c(0.1, 0), x2_sd = 0.9),
                 "trt", outcome_n = "n", outcome_r = "r", study = "study",
                 cov_means = c("x1_mean", "x2_mean"),
                 cov_sds = c("x1_sd", "x2_sd"))
  dat <- combine_data(ipd = list(ipd), agd = list(agd))
  list(data = add_integration(
    dat, n_int = 64L, verbose = FALSE,
    x1 = distr(stats::qnorm, mean = x1_mean, sd = x1_sd),
    x2 = distr(stats::qnorm, mean = x2_mean, sd = x2_sd)
  ))
}
