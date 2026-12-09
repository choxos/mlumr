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
