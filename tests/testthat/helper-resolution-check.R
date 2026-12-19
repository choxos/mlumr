# Data for the tests of check_resolution(): small two-treatment data of each
# family with a continuous covariate, so that the number of integration
# points moves the aggregate likelihood.

.rc_covariates <- function(n, seed) {
  withr::local_seed(seed)
  data.frame(x1 = stats::rnorm(n), x2 = stats::rbinom(n, 1, 0.4))
}

.rc_integrate <- function(dat, n_int, ...) {
  suppressWarnings(add_integration(
    dat, n_int = n_int, verbose = FALSE, ...,
    x1 = distr(stats::qnorm, mean = x1_mean, sd = x1_sd),
    x2 = distr(qbern, prob = x2_mean)
  ))
}

# Binary outcome; the aggregate rows differ in their covariate means.
.rc_binary <- function(n_int = 16L, seed = 2026) {
  x <- .rc_covariates(300, seed)
  withr::local_seed(seed)
  y <- stats::rbinom(300, 1, stats::plogis(-0.5 + 0.9 * x$x1 + 0.6 * x$x2))
  ipd <- set_ipd(cbind(trt = "A", y = y, x), "trt", "y", c("x1", "x2"))
  agd <- set_agd(data.frame(trt = "B", n = c(300, 300), r = c(120, 160),
                            x1_mean = c(0.2, 0.6), x1_sd = c(1, 1.2),
                            x2_mean = c(0.35, 0.5)),
                 "trt", outcome_n = "n", outcome_r = "r",
                 cov_means = c("x1_mean", "x2_mean"), cov_sds = c("x1_sd", NA),
                 cov_types = c("continuous", "binary"))
  .rc_integrate(combine_data(ipd, agd), n_int)
}

# Normal outcome under the identity link: the points move a row's mean
# through the prevalence of the binary covariate they hold.
.rc_normal <- function(n_int = 16L, seed = 2026) {
  x <- .rc_covariates(300, seed)
  # Another stream than the covariates', or the noise would repeat x1.
  withr::local_seed(seed + 1L)
  y <- 1 + 0.4 * x$x1 + 1.5 * x$x2 + stats::rnorm(300, 0, 0.5)
  ipd <- set_ipd(cbind(trt = "A", y = y, x), "trt", "y", c("x1", "x2"),
                 family = "normal")
  agd <- set_agd(data.frame(trt = "B", n = 250, y_mean = c(1.2, 1.6),
                            y_se = 0.04, x1_mean = c(0.2, 0.6),
                            x1_sd = c(1, 1.2), x2_mean = c(0.35, 0.5)),
                 "trt", family = "normal", outcome_n = "n",
                 outcome_mean = "y_mean", outcome_se = "y_se",
                 cov_means = c("x1_mean", "x2_mean"), cov_sds = c("x1_sd", NA),
                 cov_types = c("continuous", "binary"))
  .rc_integrate(combine_data(ipd, agd), n_int)
}

# Counts over an exposure, Poisson or negative binomial.
.rc_count <- function(family = c("poisson", "negbinomial"), n_int = 16L,
                      seed = 2026) {
  family <- match.arg(family)
  x <- .rc_covariates(300, seed)
  withr::local_seed(seed)
  ipd <- cbind(trt = "A", x, pyears = stats::runif(300, 0.5, 2))
  mu <- ipd$pyears * exp(0.2 + 0.6 * x$x1 + 0.3 * x$x2)
  ipd$events <- if (family == "poisson") stats::rpois(300, mu) else
    stats::rnbinom(300, size = 2, mu = mu)
  agd <- data.frame(trt = "B", n = c(200L, 200L), n_events = c(330L, 420L),
                    pyears = c(250, 260), x1_mean = c(0.2, 0.6),
                    x1_sd = c(1, 1.2), x2_mean = c(0.35, 0.5))
  agd_args <- list(agd, "trt", family = family, outcome_r = "n_events",
                   outcome_E = "pyears", cov_means = c("x1_mean", "x2_mean"),
                   cov_sds = c("x1_sd", NA),
                   cov_types = c("continuous", "binary"),
                   rate_row_weights = "exposure")
  if (family == "negbinomial") agd_args$outcome_n <- "n"
  dat <- combine_data(
    set_ipd(ipd, "trt", "events", c("x1", "x2"), family = family,
            exposure = "pyears"),
    do.call(set_agd, agd_args)
  )
  .rc_integrate(dat, n_int)
}

# The constructed case: a strong binary effect modifier whose prevalence,
# 0.3, 8 points cannot hold (they give 0.25, 16 points 0.3125).
.rc_coarse <- function(n_int = 8L, seed = 2026, n_agd = 300) {
  withr::local_seed(seed)
  n <- 400
  x1 <- stats::rnorm(n)
  x2 <- stats::rbinom(n, 1, 0.3)
  y <- stats::rbinom(n, 1, stats::plogis(-1 + 0.3 * x1 + 2 * x2))
  ipd <- set_ipd(data.frame(trt = "A", y = y, x1 = x1, x2 = x2), "trt", "y",
                 c("x1", "x2"))
  agd <- set_agd(data.frame(trt = "B", n = n_agd, r = round(0.38 * n_agd),
                            x1_mean = 0,
                            x1_sd = 1, x2_mean = 0.3),
                 "trt", outcome_n = "n", outcome_r = "r",
                 cov_means = c("x1_mean", "x2_mean"), cov_sds = c("x1_sd", NA),
                 cov_types = c("continuous", "binary"))
  .rc_integrate(combine_data(ipd, agd), n_int)
}

.rc_fit <- function(dat, seed = 2026, iter = 1000L, chains = 2L, ...) {
  suppressWarnings(mlumr(dat, chains = chains, iter = iter, warmup = iter / 2,
                         refresh = 0, seed = seed, verbose = FALSE, ...))
}

# The Monte Carlo error of a posterior mean over chains.
.rc_mcse <- function(x, chain_id) {
  .resolution_mc_error(x - mean(x), chain_id)
}

# A cohort reported as two subgroup tables, as in the tests of the joint
# law: overall, by x1 (continuous) and by x2 (binary). `method = "joint"`
# makes it a joint arm; "primary" keeps the rows of x1 as subgroup rows.
.rc_joint_agd <- function(method = "joint", ...) {
  rows <- data.frame(
    trt = "B", sub = c(NA, "x1 < 0", "x1 >= 0", "x2 == 0", "x2 == 1"),
    n = c(200, 100, 100, 120, 80), r = c(60, 20, 40, 30, 30),
    x1_mean = c(0, NA, NA, NA, NA), x1_sd = c(1, NA, NA, NA, NA),
    x2_mean = c(0.4, NA, NA, NA, NA), stringsAsFactors = FALSE
  )
  set_agd(rows, "trt", outcome_n = "n", outcome_r = "r",
          cov_means = c("x1_mean", "x2_mean"), cov_sds = c("x1_sd", NA),
          cov_types = c("continuous", "binary"), subgroup = "sub",
          subgroup_method = method, ...)
}

# `cor = NULL`: the latent correlation is estimated from the patients, and
# mlumr() pools fits at three nodes of its distribution.
.rc_joint_data <- function(agd = .rc_joint_agd(), n_int = 16L,
                           cor = matrix(c(1, 0.3, 0.3, 1), 2L)) {
  withr::local_seed(2026)
  x1 <- stats::rnorm(300)
  ipd <- set_ipd(data.frame(trt = "A", y = stats::rbinom(300, 1, 0.4),
                            x1 = x1,
                            x2 = stats::rbinom(300, 1, stats::plogis(1.2 * x1))),
                 "trt", "y", c("x1", "x2"))
  suppressWarnings(add_integration(
    combine_data(ipd, agd), n_int = n_int, verbose = FALSE, cor = cor,
    cor_adjust = if (is.null(cor)) "spearman" else "none",
    x1 = distr(stats::qnorm, mean = x1_mean, sd = x1_sd),
    x2 = distr(qbern, prob = x2_mean)
  ))
}

# A stand-in for the program: the log density and the output at the stored
# draws under any Stan data. The log density moves with the mean square of
# the points times `lp_slope`; the comparator-population predictions with
# the mean square of the points times 10.
.rc_engine <- function(lp_slope = 0) {
  function(fit) {
    S <- nrow(fit$draws)
    msq <- function(sd) mean(sd$X_int^2)
    evaluate <- function(stan_data, rows = NULL, lp = TRUE) {
      rows <- rows %||% seq_len(S)
      gq <- as.matrix(fit$draws[rows, , drop = FALSE])
      move <- grep("_comparator$", colnames(gq))
      move <- intersect(move, grep("^p_", colnames(gq)))
      gq[, move] <- gq[, move] + 10 * (msq(stan_data) - msq(fit$stan_data))
      list(lp = if (lp) lp_slope * msq(stan_data) * seq_along(rows),
           gq = gq)
    }
    list(lp_fitted = lp_slope * msq(fit$stan_data) * seq_len(S),
         evaluate = evaluate)
  }
}

# The cohort of `.rc_joint_agd()` with five times the patients and outcomes
# that depend on both covariates, in the patients and in the rows, so that
# the points move the aggregate likelihood.
.rc_joint_strong <- function(method = "joint", n_int = 8L,
                             construction = "ranked", ...) {
  withr::local_seed(2026)
  risk <- function(x1, x2) stats::plogis(-0.5 + 1.2 * x1 + 1.5 * x2)
  big <- data.frame(x1 = stats::rnorm(2e5))
  big$x2 <- stats::rbinom(2e5, 1, stats::pnorm(qnorm(0.4) + 0.5 * big$x1))
  big$p <- risk(big$x1, big$x2)
  rows <- list(TRUE, big$x1 < 0, big$x1 >= 0, big$x2 == 0, big$x2 == 1)
  n <- c(1000, 500, 500, 600, 400)
  r <- round(n * vapply(rows, function(i) mean(big$p[i]), 1))
  # Each table splits the overall row's patients and events.
  r[1L] <- r[2L] + r[3L]
  r[5L] <- r[1L] - r[4L]
  agd <- set_agd(data.frame(
    trt = "B", sub = c(NA, "x1 < 0", "x1 >= 0", "x2 == 0", "x2 == 1"),
    n = n, r = r, x1_mean = c(0, NA, NA, NA, NA),
    x1_sd = c(1, NA, NA, NA, NA), x2_mean = c(0.4, NA, NA, NA, NA),
    stringsAsFactors = FALSE
  ), "trt", outcome_n = "n", outcome_r = "r",
  cov_means = c("x1_mean", "x2_mean"), cov_sds = c("x1_sd", NA),
  cov_types = c("continuous", "binary"), subgroup = "sub",
  subgroup_method = method, ...)
  x1 <- stats::rnorm(400)
  x2 <- stats::rbinom(400, 1, stats::pnorm(qnorm(0.4) + 0.5 * x1))
  ipd <- set_ipd(data.frame(trt = "A", y = stats::rbinom(400, 1, risk(x1, x2)),
                            x1 = x1, x2 = x2), "trt", "y", c("x1", "x2"))
  suppressWarnings(add_integration(
    combine_data(ipd, agd), n_int = n_int, verbose = FALSE,
    construction = construction,
    cor = matrix(c(1, 0.5, 0.5, 1), 2L), cor_adjust = "none",
    x1 = distr(stats::qnorm, mean = x1_mean, sd = x1_sd),
    x2 = distr(qbern, prob = x2_mean)
  ))
}

# Imputed patients beside the cohort of `.rc_joint_agd()`, with the latent
# correlation estimated from each imputation's patients, so that mlumr()
# pools three fits within each imputation.
.rc_joint_imputed <- function(n_int = 16L) {
  withr::local_seed(2026)
  y <- stats::rbinom(300, 1, 0.4)
  # Only the covariates move between imputations.
  frame <- function(k) {
    withr::local_seed(2026 + k)
    x1 <- stats::rnorm(300)
    data.frame(trt = "A", y = y, x1 = x1,
               x2 = stats::rbinom(300, 1, stats::plogis(1.2 * x1)))
  }
  ipd <- set_ipd(imputations(frame(1), frame(2)), "trt", "y", c("x1", "x2"))
  suppressWarnings(add_integration(
    combine_data(ipd, .rc_joint_agd()), n_int = n_int, verbose = FALSE,
    cor = NULL, cor_adjust = "spearman",
    x1 = distr(stats::qnorm, mean = x1_mean, sd = x1_sd),
    x2 = distr(qbern, prob = x2_mean)
  ))
}

# Completed patient data set `k` of two-treatment data: the outcome is the
# same in every imputation, the covariates move with `k`.
.rcl_mi_frame <- function(k) {
  withr::local_seed(2026)
  x1 <- stats::rnorm(200)
  x2 <- stats::rbinom(200, 1, 0.5)
  y <- stats::rbinom(200, 1, stats::plogis(-0.4 + 0.7 * x1 + 0.5 * x2))
  withr::local_seed(2026 + k)
  data.frame(trt = "A", y = y, x1 = x1 + stats::rnorm(200, 0, 0.2),
             x2 = x2)
}
