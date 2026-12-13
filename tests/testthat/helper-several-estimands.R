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
    tau <- stats::runif(n_draws, 0.2, 6)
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
  shapes <- if (fit$family == "survival") .survival_shape_draws(sd, n_draws)
  pars <- c(pars, shapes$pars)
  pars <- as.data.frame(pars, check.names = FALSE)
  # The program mlumr() ran, which is that of the patients' likelihood: for
  # binary patients beside count rows the binary program, not the one of
  # the fit's family.
  program <- sub("_(spfa|relaxed)$", "", fit$model_name)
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
  fit$draws <- do.call(cbind, c(
    list(pars, mu, as.data.frame(beta, check.names = FALSE)),
    if (!is.null(shapes)) list(shapes$transformed), list(gq)
  ))
  fit
}

# Shape parameters of the survival programs at random, with the transformed
# parameters the readers take from them: the parametric shapes of each
# group (`aux_raw[1,g]`, `aux2_raw[1,g]`) and of each intercept
# (`aux_of_mu[a]`), or the spline innovations and smoothing SDs of each
# group with the simplex of each group (`scoef[j,g]`) and intercept.
.survival_shape_draws <- function(sd, n_draws) {
  n_g <- sd$n_aux_group
  grp <- sd$aux_group_of_mu
  pars <- list()
  tr <- list()
  if (is.null(sd$n_scoef)) {
    nonexp <- !(sd$dist %in% c(1L, 4L))
    gengamma <- sd$dist == 9L
    aux <- matrix(stats::runif(n_draws * n_g, 0.7, 1.5), n_draws)
    aux2 <- matrix(stats::runif(n_draws * n_g, 0.6, 1.4), n_draws)
    for (g in seq_len(n_g)) {
      if (nonexp) pars[[sprintf("aux_raw[1,%d]", g)]] <- aux[, g]
      if (gengamma) pars[[sprintf("aux2_raw[1,%d]", g)]] <- aux2[, g]
    }
    for (a in seq_along(grp)) {
      tr[[sprintf("aux_of_mu[%d]", a)]] <- if (nonexp) aux[, grp[a]] else 1
      tr[[sprintf("aux2_of_mu[%d]", a)]] <- if (gengamma) aux2[, grp[a]] else 1
    }
  } else {
    k <- sd$n_scoef
    lmean <- matrix(sd$lscoef_prior_mean, k - 1L, n_g)
    lw <- matrix(sd$lscoef_weights, k - 1L, n_g)
    for (g in seq_len(n_g)) {
      u <- matrix(stats::rnorm(n_draws * (k - 1L)), n_draws)
      sig <- stats::runif(n_draws, 0.2, 1)
      for (j in seq_len(k - 1L)) {
        pars[[sprintf("u_lscoef[%d,%d]", j, g)]] <- u[, j]
      }
      pars[[sprintf("sigma_smooth[%d]", g)]] <- sig
      l <- t(apply(u, 1L, function(v) cumsum(v * lw[, g]))) * sig +
        matrix(lmean[, g], n_draws, k - 1L, byrow = TRUE)
      s <- exp(cbind(0, l))
      s <- s / rowSums(s)
      for (j in seq_len(k)) tr[[sprintf("scoef[%d,%d]", j, g)]] <- s[, j]
    }
    for (a in seq_along(grp)) {
      for (j in seq_len(k)) {
        tr[[sprintf("scoef_of_mu[%d,%d]", a, j)]] <-
          tr[[sprintf("scoef[%d,%d]", j, grp[a])]]
      }
    }
  }
  # The parameters in the programs' order: every group's, column by column.
  list(pars = pars[order(match(sub(",.*|\\[.*", "", names(pars)),
                               c("aux_raw", "aux2_raw", "u_lscoef",
                                 "sigma_smooth")))],
       transformed = as.data.frame(tr, check.names = FALSE))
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

# Data of the second shape with aggregate studies of several rows: S2 and S6
# report two strata of one arm each, of unequal sizes and exposures, and S5
# has an arm of B and an arm of C. A is in S1 and S2, B in S3, S4 and S5, C
# in S5 and S6. With `strata = TRUE` the first row of S2 (60 patients) and
# the first of S6 (90) are given as strata (set_strata()), three profiles
# each in unequal counts.
.sim_strata <- function(family = "binomial", outcome_n = FALSE,
                        strata = FALSE, weights = NULL) {
  withr::local_seed(2026)
  ipd <- lapply(list(c("A", "S1", 0), c("B", "S3", -0.3)), function(s) {
    n <- 150
    x1 <- stats::rnorm(n, as.numeric(s[3]))
    x2 <- stats::rnorm(n, -as.numeric(s[3]), 0.8)
    eta <- -0.2 + 0.5 * x1 - 0.3 * x2
    E <- stats::runif(n, 0.5, 2)
    y <- switch(family, binomial = stats::rbinom(n, 1, stats::plogis(eta)),
                normal = stats::rnorm(n, eta),
                stats::rpois(n, E * exp(eta)))
    set_ipd(data.frame(trt = s[1], study = s[2], y = y, x1 = x1, x2 = x2,
                       E = E),
            "trt", "y", c("x1", "x2"), family = family, study = "study",
            exposure = if (family %in% c("poisson", "negbinomial")) "E")
  })
  df <- data.frame(
    trt = c("A", "A", "B", "B", "C", "C", "C"),
    study = c("S2", "S2", "S4", "S5", "S5", "S6", "S6"),
    n = c(60, 180, 150, 120, 200, 90, 140),
    r = c(20, 70, 60, 50, 90, 30, 60),
    E = c(50, 260, 140, 100, 210, 60, 170),
    y_mean = c(-0.1, 0.2, 0.3, 0.1, 0.4, -0.2, 0),
    y_se = 0.1,
    x1_mean = c(0.1, 0.5, -0.2, 0.3, 0.3, 0.6, -0.4), x1_sd = 1,
    x2_mean = c(0, 0.2, 0.1, -0.3, -0.3, 0.2, 0), x2_sd = 0.9
  )
  source_of <- function(rows, counts) {
    args <- list(df[rows, ], "trt", family = family, study = "study",
                 cov_means = c("x1_mean", "x2_mean"),
                 cov_sds = c("x1_sd", "x2_sd"))
    # `weights`, when given, is the rate_row_weights of count rows.
    if (!is.null(weights) && family %in% c("poisson", "negbinomial")) {
      args$rate_row_weights <- weights
    }
    do.call(set_agd, c(args, switch(
      family,
      binomial = list(outcome_n = "n", outcome_r = "r"),
      normal = list(outcome_n = "n", outcome_mean = "y_mean",
                    outcome_se = "y_se"),
      # Without their sizes, the rows of a study are weighted by their
      # exposures.
      poisson = c(list(outcome_r = "r", outcome_E = "E"),
                  if (counts) list(outcome_n = "n")
                  else if (is.null(weights)) {
                    list(rate_row_weights = "exposure")
                  }),
      negbinomial = list(outcome_n = "n", outcome_r = "r", outcome_E = "E")
    )))
  }
  # outcome_n = "partial" gives the Poisson counts of every study but S6,
  # which comes from a second source.
  agd <- if (identical(outcome_n, "partial")) {
    list(source_of(df$study != "S6", TRUE), source_of(df$study == "S6", FALSE))
  } else {
    list(source_of(seq_len(nrow(df)), isTRUE(outcome_n)))
  }
  if (strata) {
    # Whole patients whose summaries are not those declared, which
    # set_strata() notes in a warning.
    table <- data.frame(row = c(1, 1, 1, 6, 6, 6),
                        x1 = c(-1, 0.2, 1.1, -0.5, 0.6, 1.5),
                        x2 = c(0.4, -0.3, 0.1, 0, 0.8, -0.6),
                        count = c(10, 30, 20, 50, 25, 15))
    agd[[1L]] <- suppressWarnings(set_strata(agd[[1L]], table))
  }
  dat <- suppressMessages(combine_data(ipd = ipd, agd = agd))
  list(data = add_integration(
    dat, n_int = 64L, verbose = FALSE,
    x1 = distr(stats::qnorm, mean = x1_mean, sd = x1_sd),
    x2 = distr(stats::qnorm, mean = x2_mean, sd = x2_sd)
  ))
}
