# Data for the pairs of families whose linear predictors share one scale.
#
# A patient of treatment j with covariate x has event rate
# exp(mu[j] + beta * x), and every patient is followed for `follow_up`. The
# patient's events in that time are Poisson with mean follow_up times the
# rate, so the count reading is exact, and whether the patient had any event
# is binary with probability 1 - exp(-follow_up * rate), the complementary
# log-log reading with offset log(follow_up). The events of both readings
# are the same events. Every patient contributes the same person-time, so
# the covariate distribution of the patients is also that of the
# person-time: the aggregate row's covariate mean and SD serve its binary
# and its count reading alike. (Counting time at risk only up to a first
# event would weight patients by how long they stayed event-free, and the
# patients' covariate SD would no longer describe the count row.)
#
# The index patients (A) are individual rows; the comparator (B) is one
# aggregate row: its patients, the patients with an event, the events, the
# person-time, and the covariate mean and SD.
.sim_exponential <- function(n_ipd = 300L, n_agd = 300L, follow_up = 2,
                             mu = c(-1.2, -0.7), beta = 0.4, seed = 2026) {
  withr::local_seed(seed)
  x_i <- stats::rnorm(n_ipd, 0.3, 1)
  k_i <- stats::rpois(n_ipd, follow_up * exp(mu[1L] + beta * x_i))
  x_c <- stats::rnorm(n_agd, 0, 1)
  k_c <- stats::rpois(n_agd, follow_up * exp(mu[2L] + beta * x_c))
  ipd <- data.frame(trt = "A", x1 = x_i, event = as.integer(k_i > 0L),
                    count = k_i, pyears = follow_up, fu = follow_up)
  agd <- data.frame(trt = "B", n = n_agd, r = sum(k_c > 0L),
                    r_count = sum(k_c), pyears = n_agd * follow_up,
                    fu = follow_up, x1_mean = mean(x_c),
                    x1_sd = stats::sd(x_c))
  list(ipd = ipd, agd = agd, log_hr = mu[1L] - mu[2L])
}

# One family per side. A binomial side reads whether each patient had an
# event, and `fu` as its follow-up only when the other side counts events; a
# count side reads the events and the person-time.
.mixed_sources <- function(frames, ipd_family, agd_family, ...) {
  timed <- ipd_family != agd_family
  ipd_y <- if (ipd_family == "binomial") "event" else "count"
  ipd_args <- list(frames$ipd, "trt", ipd_y, "x1", family = ipd_family)
  if (ipd_family == "binomial") {
    if (timed) ipd_args$follow_up <- "fu"
  } else {
    ipd_args$exposure <- "pyears"
  }
  agd_r <- if (agd_family == "binomial") "r" else "r_count"
  agd_args <- list(frames$agd, "trt", family = agd_family, outcome_r = agd_r,
                   cov_means = "x1_mean", cov_sds = "x1_sd", ...)
  if (agd_family %in% c("binomial", "negbinomial")) agd_args$outcome_n <- "n"
  if (agd_family != "binomial") agd_args$outcome_E <- "pyears"
  if (agd_family == "binomial" && timed) agd_args$follow_up <- "fu"
  list(ipd = do.call(set_ipd, ipd_args), agd = do.call(set_agd, agd_args))
}

# `...` goes to set_agd(), such as `rate_row_weights`.
.mixed_data <- function(ipd_family, agd_family, frames = .sim_exponential(),
                        n_int = 32L, ...) {
  src <- .mixed_sources(frames, ipd_family, agd_family, ...)
  add_integration(combine_data(src$ipd, src$agd), n_int = n_int,
                  x1 = distr(stats::qnorm, mean = x1_mean, sd = x1_sd),
                  verbose = FALSE)
}

# What mlumr() hands the sampler, or the condition it stops with first.
.mixed_capture <- function(dat, ...) {
  testthat::local_mocked_bindings(
    .mlumr_fit_backend = function(engine, model_name, stan_data, ...) {
      stop(structure(class = c("captured_stan_data", "condition"),
                     list(message = "captured", call = NULL,
                          stan_data = stan_data, model_name = model_name)))
    },
    .package = "mlumr"
  )
  tryCatch(
    mlumr(dat, ..., chains = 1, iter = 2, warmup = 1, refresh = 0,
          verbose = FALSE, seed = 2026),
    captured_stan_data = function(cond) cond
  )
}
