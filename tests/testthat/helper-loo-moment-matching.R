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
