# Fixtures for naive() and stc() on data of several treatments.

# The same two sources, one patient-level arm of A in study S1 and one
# aggregate arm of B in study S2, as two-treatment data and as data of the
# second shape. combine_data() routes two such sources to the two-treatment
# shape, so the second is built by `.combine_network()` itself; it is given
# the integration points of the first, so that both standardize over the
# same comparator population.
.bench_two <- function(family = "binomial") {
  withr::local_seed(2026)
  n <- 120
  x1 <- stats::rnorm(n)
  x2 <- stats::rnorm(n, 0.2, 0.8)
  E <- stats::runif(n, 0.5, 2)
  eta <- -0.3 + 0.5 * x1 - 0.3 * x2
  y <- switch(family,
              binomial = stats::rbinom(n, 1L, stats::plogis(eta)),
              normal = stats::rnorm(n, 2 + eta, 1),
              stats::rnbinom(n, mu = E * exp(eta), size = 2))
  count <- family %in% c("poisson", "negbinomial")
  ipd <- set_ipd(data.frame(trt = "A", study = "S1", y = y, x1 = x1, x2 = x2,
                            E = E),
                 "trt", "y", c("x1", "x2"), family = family, study = "study",
                 exposure = if (count) "E")
  df <- data.frame(trt = "B", study = "S2", n = 200, r = 70, E = 230,
                   y_mean = 2.1, y_se = 0.08, x1_mean = 0.3, x1_sd = 1,
                   x2_mean = 0, x2_sd = 0.9)
  args <- list(df, "trt", family = family, study = "study",
               cov_means = c("x1_mean", "x2_mean"),
               cov_sds = c("x1_sd", "x2_sd"))
  agd <- do.call(set_agd, c(args, switch(
    family,
    binomial = list(outcome_n = "n", outcome_r = "r"),
    normal = list(outcome_n = "n", outcome_mean = "y_mean",
                  outcome_se = "y_se"),
    poisson = list(outcome_r = "r", outcome_E = "E"),
    negbinomial = list(outcome_n = "n", outcome_r = "r", outcome_E = "E")
  )))
  classic <- add_integration(
    combine_data(ipd, agd), n_int = 64L, verbose = FALSE,
    x1 = distr(stats::qnorm, mean = x1_mean, sd = x1_sd),
    x2 = distr(stats::qnorm, mean = x2_mean, sd = x2_sd)
  )
  network <- .combine_network(list(ipd), list(agd))
  network <- .attach_integration_points(network, classic$integration_points,
                                        classic$n_int, NULL, NULL, NULL)
  list(classic = classic, network = network)
}

# The rows of a several-treatment benchmark for one effect and pair label.
.bench_row <- function(res, effect, contrast, population = NA) {
  at <- if (is.na(population)) {
    is.na(res$population)
  } else {
    res$population %in% population
  }
  keep <- res$effect == toupper(effect) & res$contrast == contrast & at
  out <- res[keep, , drop = FALSE]
  stopifnot(nrow(out) == 1L)
  out
}

# One arm's rows of simulated data of the second shape.
.bench_ipd_arm <- function(dat, study) {
  dat$ipd$data[dat$ipd$data$.study == study, , drop = FALSE]
}

.bench_agd_arm <- function(dat, study) {
  dat$agd$data[dat$agd$data$.study == study, , drop = FALSE]
}
