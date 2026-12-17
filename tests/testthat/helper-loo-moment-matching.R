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
