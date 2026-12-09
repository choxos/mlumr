# Data for the pairs of families whose linear predictors share one scale:
# event times from an exponential model, read as a binary outcome by a
# follow-up time, or as an event count over the person-time at risk.
#
# A patient of treatment j with covariate x has hazard exp(mu[j] + beta * x).
# The index patients (A) are individual rows; the comparator (B) is one
# aggregate row: its patients, events by the follow-up time, person-time and
# covariate mean and SD. Every patient is followed for `follow_up`, so the
# events of the binary and of the count reading are the same events.
.sim_exponential <- function(n_ipd = 300L, n_agd = 300L, follow_up = 2,
                             mu = c(-1.2, -0.7), beta = 0.4, seed = 2026) {
  withr::local_seed(seed)
  x_i <- stats::rnorm(n_ipd, 0.3, 1)
  t_i <- stats::rexp(n_ipd, exp(mu[1L] + beta * x_i))
  x_c <- stats::rnorm(n_agd, 0, 1)
  t_c <- stats::rexp(n_agd, exp(mu[2L] + beta * x_c))
  ipd <- data.frame(trt = "A", x1 = x_i,
                    event = as.integer(t_i <= follow_up),
                    pyears = pmin(t_i, follow_up), fu = follow_up)
  agd <- data.frame(trt = "B", n = n_agd, r = sum(t_c <= follow_up),
                    pyears = sum(pmin(t_c, follow_up)), fu = follow_up,
                    x1_mean = mean(x_c), x1_sd = stats::sd(x_c))
  list(ipd = ipd, agd = agd, log_hr = mu[1L] - mu[2L])
}

# One family per side. A binomial side reads `fu` as its follow-up only when
# the other side counts events; a count side reads the person-time.
.mixed_sources <- function(frames, ipd_family, agd_family) {
  timed <- ipd_family != agd_family
  ipd_args <- list(frames$ipd, "trt", "event", "x1", family = ipd_family)
  if (ipd_family == "binomial") {
    if (timed) ipd_args$follow_up <- "fu"
  } else {
    ipd_args$exposure <- "pyears"
  }
  agd_args <- list(frames$agd, "trt", family = agd_family, outcome_r = "r",
                   cov_means = "x1_mean", cov_sds = "x1_sd")
  if (agd_family %in% c("binomial", "negbinomial")) agd_args$outcome_n <- "n"
  if (agd_family != "binomial") agd_args$outcome_E <- "pyears"
  if (agd_family == "binomial" && timed) agd_args$follow_up <- "fu"
  list(ipd = do.call(set_ipd, ipd_args), agd = do.call(set_agd, agd_args))
}

.mixed_data <- function(ipd_family, agd_family, frames = .sim_exponential(),
                        n_int = 32L) {
  src <- .mixed_sources(frames, ipd_family, agd_family)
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
