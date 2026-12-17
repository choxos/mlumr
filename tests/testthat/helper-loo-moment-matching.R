# Data for the Stan tests of moment matching.

# Two-treatment data whose comparator arm has four aggregate rows, the last
# of which (`r4` events of 200) disagrees with the others, so that it has a
# high Pareto k under `unit = "observation"`.
.mm_binary_data <- function(seed = 2026, r4 = 130) {
  withr::local_seed(seed)
  n <- 200
  x1 <- stats::rbinom(n, 1, 0.5)
  x2 <- stats::rnorm(n)
  y <- stats::rbinom(n, 1, stats::plogis(-0.3 + 0.8 * x1 + 0.3 * x2))
  ipd <- set_ipd(data.frame(trt = "A", y = y, x1 = x1, x2 = x2),
                 "trt", "y", c("x1", "x2"))
  agd <- set_agd(data.frame(trt = "B", n = c(150, 120, 100, 200),
                            r = c(50, 45, 32, r4),
                            x1_mean = c(0.45, 0.5, 0.4, 0.5),
                            x2_mean = c(0, 0.1, -0.1, 0.1), x2_sd = 1),
                 "trt", outcome_n = "n", outcome_r = "r",
                 cov_means = c("x1_mean", "x2_mean"), cov_sds = c(NA, "x2_sd"))
  add_integration(combine_data(ipd, agd), n_int = 64, verbose = FALSE,
                  x1 = distr(qbern, prob = x1_mean),
                  x2 = distr(stats::qnorm, mean = x2_mean, sd = x2_sd))
}

# The same with a normal outcome; the last row's mean is `y4`.
.mm_normal_data <- function(seed = 2026, y4 = 2.3) {
  withr::local_seed(seed)
  n <- 200
  x1 <- stats::rbinom(n, 1, 0.5)
  x2 <- stats::rnorm(n)
  y <- 1 + 0.5 * x1 + 0.3 * x2 + stats::rnorm(n)
  ipd <- set_ipd(data.frame(trt = "A", y = y, x1 = x1, x2 = x2),
                 "trt", "y", c("x1", "x2"), family = "normal")
  agd <- set_agd(data.frame(trt = "B", n = 100, y_mean = c(1.4, 1.5, 1.45, y4),
                            y_se = 0.1, x1_mean = c(0.45, 0.5, 0.4, 0.5),
                            x2_mean = c(0, 0.1, -0.1, 0.1), x2_sd = 1),
                 "trt", family = "normal", outcome_n = "n",
                 outcome_mean = "y_mean", outcome_se = "y_se",
                 cov_means = c("x1_mean", "x2_mean"), cov_sds = c(NA, "x2_sd"))
  add_integration(combine_data(ipd, agd), n_int = 64, verbose = FALSE,
                  x1 = distr(qbern, prob = x1_mean),
                  x2 = distr(stats::qnorm, mean = x2_mean, sd = x2_sd))
}

# Counts over an exposure: Poisson rows, or negative binomial arm totals.
.mm_count_data <- function(family = c("poisson", "negbinomial"), seed = 2026) {
  family <- match.arg(family)
  withr::local_seed(seed)
  n <- 200
  ipd <- data.frame(trt = "A", x1 = stats::rbinom(n, 1, 0.5),
                    pyears = stats::runif(n, 0.5, 2))
  mu <- ipd$pyears * exp(0.4 + 0.3 * ipd$x1)
  ipd$events <- if (family == "poisson") stats::rpois(n, mu) else
    stats::rnbinom(n, size = 1.5, mu = mu)
  agd <- data.frame(trt = "B", n = c(180L, 120L), n_events = c(260L, 150L),
                    pyears = c(200, 130), x1_mean = c(0.4, 0.6))
  agd_args <- list(agd, "trt", family = family, outcome_r = "n_events",
                   outcome_E = "pyears", cov_means = "x1_mean",
                   rate_row_weights = "exposure")
  if (family == "negbinomial") agd_args$outcome_n <- "n"
  dat <- combine_data(
    set_ipd(ipd, "trt", "events", "x1", family = family, exposure = "pyears"),
    do.call(set_agd, agd_args)
  )
  add_integration(dat, n_int = 32L, x1 = distr(qbern, prob = x1_mean),
                  verbose = FALSE)
}

# Data of the second shape with a joint cohort, two subgroup tables of one
# cohort at a supplied latent correlation: A patients in S1 and an A row in
# S4; B the cohort in S2, whose record is the first aggregate row, and
# three ordinary rows in S3, the last of which disagrees with the others.
# Under treatment intercepts each treatment is in two studies. With
# `cor = NULL` the latent correlation is estimated from the patients, and
# mlumr() pools fits at three nodes.
.mm_joint_data <- function(n = 160L, n_int = 32L,
                           cor = matrix(c(1, 0.3, 0.3, 1), 2L)) {
  withr::local_seed(2026)
  x1 <- stats::rnorm(n)
  x2 <- stats::rbinom(n, 1, stats::plogis(0.8 * x1 - 0.4))
  y <- stats::rbinom(n, 1, stats::plogis(-0.3 + 0.6 * x1 - 0.5 * x2))
  ipd <- set_ipd(data.frame(trt = "A", study = "S1", y = y, x1 = x1, x2 = x2),
                 "trt", "y", c("x1", "x2"), study = "study")
  none <- rep(NA, 4L)
  cohort <- set_agd(
    data.frame(trt = "B", study = "S2",
               sub = c(NA, "x1 < 0", "x1 >= 0", "x2 == 0", "x2 == 1"),
               n = c(200, 100, 100, 120, 80), r = c(95, 40, 55, 60, 35),
               x1_mean = c(0, none), x1_sd = c(1, none), x2_mean = c(0.4, none)),
    "trt", outcome_n = "n", outcome_r = "r",
    cov_means = c("x1_mean", "x2_mean"), cov_sds = c("x1_sd", NA),
    study = "study", subgroup = "sub", subgroup_method = "joint"
  )
  rows <- set_agd(
    data.frame(trt = c("B", "B", "B", "A"), study = c("S3", "S3", "S3", "S4"),
               n = c(150, 120, 100, 150), r = c(50, 40, 60, 55),
               x1_mean = c(0.1, 0, -0.1, 0), x1_sd = 1,
               x2_mean = c(0.45, 0.4, 0.35, 0.4)),
    "trt", outcome_n = "n", outcome_r = "r",
    cov_means = c("x1_mean", "x2_mean"), cov_sds = c("x1_sd", NA),
    study = "study"
  )
  suppressMessages(suppressWarnings(add_integration(
    combine_data(ipd, list(cohort, rows)), n_int = n_int, verbose = FALSE,
    cor = cor, cor_adjust = if (is.null(cor)) "spearman" else "none",
    x1 = distr(stats::qnorm, mean = x1_mean, sd = x1_sd),
    x2 = distr(qbern, prob = x2_mean)
  )))
}

# Survival data of three treatments, A patients in S1 and aggregate arms of
# A, B and C in two studies each, with a Weibull shape per treatment and
# every time in whole months (the time unit is a year), so that tie
# aggregation merges pseudo-individuals. With `outlier`, the first patient
# has a late event at a high-risk profile, so that some patient has a high
# Pareto k.
.mm_tied_survival_data <- function(outlier = TRUE) {
  dat <- .sim_survival_several("replicated",
                               shape = c(A = 0.9, B = 1.3, C = 1.6))
  months <- function(t) pmax(round(t * 12), 1) / 12
  dat$agd$pseudo_ipd$.time <- months(dat$agd$pseudo_ipd$.time)
  dat$ipd$data$.time <- months(dat$ipd$data$.time)
  if (outlier) {
    dat$ipd$data$.time[1] <- 8
    dat$ipd$data$.status[1] <- 1L
    dat$ipd$data$x1[1] <- 2.5
  }
  dat
}

# Conjugate toys of the pure tests of moment matching, with closed-form
# leave-one-out; shared by the files that test the matching loop.

# Draws are exact posterior draws, four "chains" of 1000.
.toy_chain <- rep(1:4, each = 1000L)
.toy_y <- c(-0.3, 0.2, 0.4, -0.1, 0.1, 5.5)   # the last one is an outlier

# The log Jacobian of sigma^2 = exp(2 u) is added to the toy's log density
# in the unconstrained space, where the densities of moved draws are compared.
.toy_jacobian <- TRUE

# The default threshold at 4000 draws.
.toy_threshold <- 0.5

# Normal mean, known variance one, prior N(0, 10^2). The posterior and each
# leave-one-out posterior are normal; the predictive density of a held-out
# point is N(m_-i, 1 + v_-i).
.toy_known_variance <- function() {
  y <- .toy_y
  post <- function(yy) {
    p <- length(yy) + 1 / 100
    c(m = sum(yy) / p, v = 1 / p)
  }
  withr::local_seed(2026)
  pp <- post(y)
  mu <- stats::rnorm(4000L, pp[["m"]], sqrt(pp[["v"]]))
  exact <- vapply(seq_along(y), function(i) {
    q <- post(y[-i])
    stats::dnorm(y[i], q[["m"]], sqrt(1 + q[["v"]]), log = TRUE)
  }, numeric(1))
  lik <- function(m) {
    vapply(y, function(yi) stats::dnorm(yi, m, 1, log = TRUE), numeric(length(m)))
  }
  ll <- lik(mu)
  engine <- list(
    draws = cbind(mu = mu),
    unconstrain = function(p) p,
    log_prob = function(u) {
      stats::dnorm(u[, 1], 0, 10, log = TRUE) + rowSums(lik(u[, 1]))
    },
    log_lik = function(u) lik(u[, 1]),
    ll = ll
  )
  list(engine = engine, exact = exact, ll = ll)
}

# Normal mean and variance with the conjugate normal inverse gamma prior:
# sigma^2 ~ IG(2, 2), mu | sigma^2 ~ N(0, sigma^2 / 0.1). The leave-one-out
# predictive density is Student t with 2 a_-i degrees of freedom, location
# m_-i and squared scale b_-i (k_-i + 1) / (a_-i k_-i). The engine moves
# (mu, log sigma).
.toy_scale <- function(jacobian = .toy_jacobian) {
  y <- .toy_y
  m0 <- 0
  k0 <- 0.1
  a0 <- 2
  b0 <- 2
  nig <- function(yy) {
    n <- length(yy)
    kn <- k0 + n
    c(m = (k0 * m0 + sum(yy)) / kn, k = kn, a = a0 + n / 2,
      b = b0 + 0.5 * sum((yy - mean(yy))^2) +
        k0 * n * (mean(yy) - m0)^2 / (2 * kn))
  }
  withr::local_seed(2026)
  q <- nig(y)
  s2 <- 1 / stats::rgamma(4000L, q[["a"]], q[["b"]])
  mu <- stats::rnorm(4000L, q[["m"]], sqrt(s2 / q[["k"]]))
  exact <- vapply(seq_along(y), function(i) {
    r <- nig(y[-i])
    sc <- sqrt(r[["b"]] * (r[["k"]] + 1) / (r[["a"]] * r[["k"]]))
    stats::dt((y[i] - r[["m"]]) / sc, 2 * r[["a"]], log = TRUE) - log(sc)
  }, numeric(1))
  lik <- function(m, s) {
    vapply(y, function(yi) stats::dnorm(yi, m, s, log = TRUE), numeric(length(m)))
  }
  engine <- list(
    draws = cbind(mu = mu, sigma = sqrt(s2)),
    unconstrain = function(p) cbind(p[, 1], log(p[, 2])),
    log_prob = function(u) {
      s2 <- exp(2 * u[, 2])
      dens <- -(a0 + 1) * log(s2) - b0 / s2 +
        stats::dnorm(u[, 1], m0, sqrt(s2 / k0), log = TRUE) +
        rowSums(lik(u[, 1], sqrt(s2)))
      if (jacobian) dens + log(2) + 2 * u[, 2] else dens
    },
    log_lik = function(u) lik(u[, 1], exp(u[, 2])),
    ll = lik(mu, sqrt(s2))
  )
  list(engine = engine, exact = exact, ll = engine$ll)
}

.toy_run <- function(toy) {
  ll <- toy$ll
  r_eff <- .relative_eff_from_log_lik(ll, .toy_chain)
  loo0 <- suppressWarnings(loo::loo(ll, r_eff = r_eff))
  loo1 <- suppressWarnings(.loo_mm_run(loo0, toy$engine,
                                       as.list(seq_len(ncol(ll))), r_eff,
                                       list(), .toy_threshold))
  list(before = loo0, after = loo1)
}


# A two-treatment binary fit whose stored draws and terms come from the
# installed program at drawn parameter values, as a fit's would.
.mm_program_fit <- function(S = 400L) {
  withr::local_seed(2026)
  n <- 120
  x1 <- stats::rbinom(n, 1, 0.5)
  ipd <- set_ipd(data.frame(trt = "A", y = stats::rbinom(n, 1, 0.4), x1 = x1),
                 "trt", "y", "x1")
  agd <- set_agd(data.frame(trt = "B", n = c(150, 100), r = c(50, 70),
                            x1_mean = c(0.4, 0.5)),
                 "trt", outcome_n = "n", outcome_r = "r", cov_means = "x1_mean")
  dat <- add_integration(combine_data(ipd, agd), n_int = 32, verbose = FALSE,
                         x1 = distr(qbern, prob = x1_mean))
  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  fit <- suppressWarnings(.several_fit(dat, model = "spfa"))
  model <- .loo_mm_model(fit)
  withr::local_seed(2026)
  center <- c(-0.4, -0.2, 0.3)[seq_along(model$pars)]
  pars <- sweep(matrix(stats::rnorm(S * length(model$pars), 0, 0.15), S), 2,
                center, "+")
  colnames(pars) <- .loo_mm_column_names(model$pars)
  upars <- .loo_mm_unconstrain(model, pars)
  ll <- .loo_mm_log_lik(model, fit, upars)
  colnames(ll) <- c(sprintf("log_lik_ipd[%d]", seq_len(n)),
                    sprintf("log_lik_agd[%d]", 1:2))
  lp__ <- apply(upars, 1L, function(u) {
    rstan::log_prob(model$instance, u, adjust_transform = TRUE)
  })
  fit$draws <- as.data.frame(cbind(pars, ll, lp__ = lp__), optional = TRUE)
  fit$chain_ids <- rep(1:2, each = S / 2L)
  fit
}

# Fits of mocked sampling whose Stan data the installed programs bind, and
# points of the unconstrained space away from any draws.

.mm_mock_fit <- function(dat, ...) {
  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  suppressMessages(suppressWarnings(.several_fit(dat, ...)))
}

.mm_points <- function(model, n = 3L, sd = 0.3) {
  withr::local_seed(2026)
  matrix(stats::rnorm(n * model$n_upars, 0, sd), n)
}

.mm_log_prob <- function(model, u) {
  apply(u, 1L, function(x) {
    rstan::log_prob(model$instance, x, adjust_transform = TRUE,
                    gradient = FALSE)
  })
}

# The program bound to the fit's data with some fields changed.
.mm_bound <- function(fit, ...) {
  fit$stan_data <- utils::modifyList(fit$stan_data, list(...))
  .loo_mm_model(fit)
}
