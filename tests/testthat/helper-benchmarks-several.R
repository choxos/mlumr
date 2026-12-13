# Fixtures for naive() and stc() on data of several treatments.

# The same two sources, one patient-level arm of A in study S1 and one
# aggregate arm of B in study S2, as two-treatment data and as data of the
# second shape. combine_data() routes two such sources to the two-treatment
# shape, so the second is built by `.combine_network()` itself; it is given
# the integration points of the first, so that both standardize over the
# same comparator population (`bare` and `bare_classic` have no integration
# points). With `rows = 2` the aggregate arm has two
# strata of unequal size, exposure and covariate distribution. Count rows
# declare `rate_row_weights = weights`; under "patients" Poisson rows give
# their sizes.
.bench_two <- function(family = "binomial", rows = 1L, weights = "exposure") {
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
  if (rows == 2L) {
    df <- rbind(df, data.frame(trt = "B", study = "S2", n = 80, r = 41,
                               E = 60, y_mean = 1.7, y_se = 0.15,
                               x1_mean = -0.4, x1_sd = 0.7, x2_mean = 0.5,
                               x2_sd = 1.2))
  }
  args <- list(df, "trt", family = family, study = "study",
               cov_means = c("x1_mean", "x2_mean"),
               cov_sds = c("x1_sd", "x2_sd"))
  agd <- do.call(set_agd, c(args, switch(
    family,
    binomial = list(outcome_n = "n", outcome_r = "r"),
    normal = list(outcome_n = "n", outcome_mean = "y_mean",
                  outcome_se = "y_se"),
    poisson = c(list(outcome_r = "r", outcome_E = "E",
                     rate_row_weights = weights),
                if (weights == "patients") list(outcome_n = "n")),
    negbinomial = list(outcome_n = "n", outcome_r = "r", outcome_E = "E",
                       rate_row_weights = weights)
  )))
  classic <- add_integration(
    combine_data(ipd, agd), n_int = 64L, verbose = FALSE,
    x1 = distr(stats::qnorm, mean = x1_mean, sd = x1_sd),
    x2 = distr(stats::qnorm, mean = x2_mean, sd = x2_sd)
  )
  network <- .combine_network(list(ipd), list(agd))
  bare <- network
  network <- .attach_integration_points(network, classic$integration_points,
                                        classic$n_int, NULL, NULL, NULL)
  list(classic = classic, network = network, bare = bare,
       bare_classic = combine_data(ipd, agd))
}

# Three aggregate arms of counts, each in its own study, and no
# patient-level data.
.bench_aggregate_only <- function(family = "negbinomial") {
  arm <- function(trt, study, n, r, E) {
    set_agd(data.frame(trt = trt, study = study, n = n, r = r, E = E,
                       x_mean = 0.1, x_sd = 0.7),
            "trt", family = family, outcome_n = "n", outcome_r = "r",
            outcome_E = "E", cov_means = "x_mean", cov_sds = "x_sd",
            study = "study")
  }
  combine_data(NULL, list(arm("A", "S1", 100, 30, 120),
                          arm("A", "S2", 60, 25, 70),
                          arm("B", "S3", 90, 40, 100),
                          arm("C", "S4", 80, 20, 90)))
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

# Two patient-level arms of A (S1) and B (S2) with overdispersed counts and
# an aggregate arm of C (S3), with integration points.
.bench_three <- function() {
  withr::local_seed(2026)
  arm <- function(trt, study, n, mu0, shift) {
    x1 <- stats::rnorm(n, shift)
    x2 <- stats::rnorm(n, 0.2, 0.8)
    E <- stats::runif(n, 0.5, 2)
    y <- stats::rnbinom(n, mu = E * exp(mu0 + 0.5 * x1 - 0.3 * x2), size = 2)
    set_ipd(data.frame(trt = trt, study = study, y = y, x1 = x1, x2 = x2,
                       E = E),
            "trt", "y", c("x1", "x2"), family = "negbinomial",
            study = "study", exposure = "E")
  }
  agd <- set_agd(data.frame(trt = "C", study = "S3", n = 150, r = 160,
                            E = 170, x1_mean = 0.4, x1_sd = 1, x2_mean = 0,
                            x2_sd = 0.9),
                 "trt", family = "negbinomial", outcome_n = "n",
                 outcome_r = "r", outcome_E = "E",
                 cov_means = c("x1_mean", "x2_mean"),
                 cov_sds = c("x1_sd", "x2_sd"), study = "study")
  dat <- combine_data(list(arm("A", "S1", 150, -0.2, 0),
                           arm("B", "S2", 130, 0.1, 0.3)), agd)
  add_integration(dat, n_int = 64L, verbose = FALSE,
                  x1 = distr(stats::qnorm, mean = x1_mean, sd = x1_sd),
                  x2 = distr(stats::qnorm, mean = x2_mean, sd = x2_sd))
}

# Aggregate binomial arms only: A and B in S1, A in S2.
.bench_shared_study <- function() {
  agd <- set_agd(data.frame(trt = c("A", "B", "A"),
                            study = c("S1", "S1", "S2"),
                            n = 100, r = c(40, 30, 70), x_mean = 0.1,
                            x_sd = 0.7),
                 "trt", outcome_n = "n", outcome_r = "r",
                 cov_means = "x_mean", cov_sds = "x_sd", study = "study")
  suppressMessages(combine_data(NULL, agd))
}

# Four patient-level arms, A in S1 and S2, B in S3 and S4; S1 has `n1`
# patients and, for counts, far more overdispersion. With `drop = TRUE`
# S1 is left out (the other arms are the same draws).
.bench_four <- function(family, n1 = 40L, drop = FALSE) {
  withr::local_seed(2026)
  count <- family == "negbinomial"
  arm <- function(trt, study, n, size) {
    x1 <- stats::rnorm(n)
    x2 <- stats::rnorm(n, 0.2, 0.8)
    E <- stats::runif(n, 0.5, 2)
    eta <- -0.3 + 0.5 * x1 - 0.3 * x2
    y <- if (count) {
      stats::rnbinom(n, mu = E * exp(eta), size = size)
    } else {
      stats::rnorm(n, 2 + eta, 1)
    }
    # One patient has no covariate variation, which set_ipd() warns about.
    quiet <- if (n == 1L) suppressWarnings else identity
    quiet(set_ipd(data.frame(trt = trt, study = study, y = y, x1 = x1,
                             x2 = x2, E = E),
                  "trt", "y", c("x1", "x2"), family = family,
                  study = "study", exposure = if (count) "E"))
  }
  arms <- list(arm("A", "S1", n1, 0.1), arm("A", "S2", 60L, 2),
               arm("B", "S3", 60L, 2), arm("B", "S4", 60L, 2))
  if (drop) arms <- arms[-1L]
  suppressMessages(combine_data(arms))
}

# The pooled rows of a benchmark, without their variable names.
.bench_pooled <- function(res) {
  out <- as.data.frame(res)[c("effect", "contrast", "population", "estimate",
                              "se", "adjustment")]
  rownames(out) <- NULL
  out
}
