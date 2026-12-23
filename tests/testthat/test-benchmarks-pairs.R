# naive() and stc() for patient-level and aggregate data of two families
# that share one rate: timed binomial / Poisson, Poisson / timed binomial,
# negative binomial / Poisson and Poisson / negative binomial.

# Two binary rows, (n, r, t) = (4, 2, 1) and (4, 3, 2), fitted exactly by
# the constant rate log(2): 1 - exp(-log 2) = 1 / 2 and
# 1 - exp(-2 log 2) = 3 / 4. The information of the log rate there is
# 4 log(2)^2 + 16 log(2)^2 / 3 = 28 log(2)^2 / 3.
.two_rows <- data.frame(n = c(4, 4), r = c(2, 3), t = c(1, 2))
.two_rows_var <- 3 / (28 * log(2)^2)

# Small data of each pair, two-treatment or of the second shape. A binary
# side is the two rows above, as eight patients or as two aggregate rows;
# `scale` multiplies every time and exposure. The two binary rows declare
# `rate_row_weights`, "exposure" (person-time) unless given.
.pair_sources <- function(ipd_family, agd_family, scale = 1,
                          counts = c(0, 2, 1, 3, 0, 1, 4, 2),
                          rate_row_weights = "exposure") {
  x <- c(-1, -0.5, 0, 0.5, 1, 1.5, -1.5, 0.2)
  ipd <- if (ipd_family == "binomial") {
    set_ipd(data.frame(trt = "A", study = "S1", y = c(1, 1, 0, 0, 1, 1, 1, 0),
                       x = x, fu = rep(c(1, 2), each = 4) * scale),
            "trt", "y", "x", study = "study", follow_up = "fu")
  } else {
    set_ipd(data.frame(trt = "A", study = "S1", y = counts, x = x,
                       E = c(1, 2, 1.5, 2, 1, 1, 3, 2) * scale),
            "trt", "y", "x", family = ipd_family, study = "study",
            exposure = "E")
  }
  agd <- if (agd_family == "binomial") {
    set_agd(data.frame(trt = "B", study = "S2", n = .two_rows$n,
                       r = .two_rows$r, fu = .two_rows$t * scale,
                       x_mean = c(0.1, 0.3), x_sd = 1),
            "trt", outcome_n = "n", outcome_r = "r", follow_up = "fu",
            cov_means = "x_mean", cov_sds = "x_sd", study = "study",
            rate_row_weights = rate_row_weights)
  } else {
    set_agd(data.frame(trt = "B", study = "S2", n = 40, r = 30, E = 50 * scale,
                       x_mean = 0.1, x_sd = 1),
            "trt", family = agd_family, outcome_n = "n", outcome_r = "r",
            outcome_E = "E", cov_means = "x_mean", cov_sds = "x_sd",
            study = "study")
  }
  list(ipd = ipd, agd = agd)
}

.pair_data <- function(ipd_family, agd_family, ...) {
  src <- .pair_sources(ipd_family, agd_family, ...)
  combine_data(src$ipd, src$agd)
}

.pair_network <- function(ipd_family, agd_family, ...) {
  src <- .pair_sources(ipd_family, agd_family, ...)
  .combine_network(list(src$ipd), list(src$agd))
}

.pairs <- list(c("binomial", "poisson"), c("poisson", "binomial"),
               c("negbinomial", "poisson"), c("poisson", "negbinomial"))

test_that("binary rows at unequal times give the grouped cloglog fit", {
  rows <- .timed_binary_arm(.two_rows$n, .two_rows$r, .two_rows$t, TRUE)
  expect_equal(rows$score, log(log(2)), tolerance = 1e-10)
  expect_equal(rows$rate, log(2), tolerance = 1e-10)
  expect_equal(rows$var, .two_rows_var, tolerance = 1e-8)
  # The same eight patients, one row each, give the model variance, which
  # equals the strata variance here because both rows fit exactly.
  patients <- .timed_binary_arm(rep(1, 8), c(1, 1, 0, 0, 1, 1, 1, 0),
                                rep(c(1, 2), each = 4), FALSE)
  expect_equal(patients$score, rows$score, tolerance = 1e-10)
  expect_equal(patients$var, rows$var, tolerance = 1e-8)
  # Every time scaled by 10 moves the log rate by -log(10) only.
  scaled <- .timed_binary_arm(.two_rows$n, .two_rows$r, 10 * .two_rows$t,
                              TRUE)
  expect_equal(scaled$score, rows$score - log(10), tolerance = 1e-10)
  expect_equal(scaled$var, rows$var, tolerance = 1e-8)
})

test_that("binary rows at one time give the binomial cloglog formulas", {
  p <- 13 / 30
  one <- .timed_binary_arm(30, 13, 2, TRUE)
  expect_equal(one$score, link_fun(p, "cloglog") - log(2))
  expect_equal(one$var, binomial_link_variance(p, 30, "cloglog"))
  # Strata of different risks at one time: the delta method of the pooled
  # proportion, as the binomial naive() forms it.
  strata <- .timed_binary_arm(c(10, 30), c(2, 20), c(2, 2), TRUE)
  p <- 22 / 40
  w <- c(10, 30) / 40
  var_p <- sum(w^2 * c(0.2, 2 / 3) * c(0.8, 1 / 3) / c(10, 30))
  expect_equal(strata$score, link_fun(p, "cloglog") - log(2))
  expect_equal(strata$var,
               link_derivative_response(p, "cloglog")^2 * var_p)
  # The grouped fit at nearly one time is continuous with the closed form.
  near <- .timed_binary_arm(c(10, 30), c(2, 20), c(2, 2 * (1 + 1e-10)), TRUE)
  expect_equal(near$score, strata$score, tolerance = 1e-8)
  expect_equal(near$var, strata$var, tolerance = 1e-8)
})

test_that("a binary arm with no events or all events is corrected once", {
  # At one time: the pseudo-count of the binomial naive().
  p <- 0.5 / 11
  zero <- .timed_binary_arm(10, 0, 2, TRUE)
  expect_identical(zero$rate, 0)
  expect_equal(zero$score, link_fun(p, "cloglog") - log(2))
  expect_equal(zero$var, binomial_link_variance(p, 10, "cloglog"))
  full <- .timed_binary_arm(c(4, 6), c(4, 6), c(1, 1), TRUE)
  expect_identical(full$rate, Inf)
  expect_equal(full$score, link_fun(10.5 / 11, "cloglog"))
  # At unequal times the log rate solves sum(n P(a)) = N p*, and splitting
  # a row changes nothing.
  uneq <- .timed_binary_arm(c(4, 4), c(0, 0), c(1, 2), TRUE)
  p <- 0.5 / 9
  expect_equal(sum(c(4, 4) * -expm1(-c(1, 2) * exp(uneq$score))), 8 * p,
               tolerance = 1e-10)
  z <- c(1, 2) * exp(uneq$score)
  expect_equal(uneq$var, 1 / sum(c(4, 4) * z^2 / expm1(z)))
  split <- .timed_binary_arm(c(2, 2, 4), c(0, 0, 0), c(1, 1, 2), TRUE)
  expect_equal(split$score, uneq$score, tolerance = 1e-10)
  expect_equal(split$var, uneq$var, tolerance = 1e-10)
})

test_that("naive() compares a timed binary arm and a count arm on the log rate", {
  # Poisson patients against the two binary rows.
  dat <- .pair_data("poisson", "binomial")
  res <- naive(dat)
  ipd <- dat$ipd$data
  log_rate <- log(sum(ipd$.outcome) / sum(ipd$.exposure))
  expect_identical(res$family, "poisson")
  expect_equal(res$estimate, log_rate - log(log(2)), tolerance = 1e-10)
  expect_equal(res$se, sqrt(1 / sum(ipd$.outcome) + .two_rows_var),
               tolerance = 1e-8)
  expect_equal(res$rate_comparator, log(2), tolerance = 1e-10)
  expect_equal(res$exposure_comparator, sum(.two_rows$n * .two_rows$t))
  # The same rows as eight patients against Poisson rows.
  dat1 <- .pair_data("binomial", "poisson")
  res1 <- naive(dat1)
  expect_equal(res1$estimate, log(log(2)) - log(30 / 50), tolerance = 1e-10)
  expect_equal(res1$se, sqrt(.two_rows_var + 1 / 30), tolerance = 1e-8)
  expect_equal(res1$rate_index, log(2), tolerance = 1e-10)
  # Rescaling every time and exposure leaves both contrasts as they are.
  for (p in .pairs[1:2]) {
    a <- naive(.pair_data(p[1L], p[2L]))
    b <- naive(.pair_data(p[1L], p[2L], scale = 7))
    expect_equal(b$estimate, a$estimate, tolerance = 1e-8)
    expect_equal(b$se, a$se, tolerance = 1e-8)
  }
})

test_that("the interval of a timed binary arm at one time is Clopper-Pearson", {
  src <- .pair_sources("poisson", "binomial")
  agd <- set_agd(data.frame(trt = "B", n = 30, r = 13, fu = 2, x_mean = 0,
                            x_sd = 1),
                 "trt", outcome_n = "n", outcome_r = "r", follow_up = "fu",
                 cov_means = "x_mean", cov_sds = "x_sd")
  res <- naive(combine_data(src$ipd, agd), conf_level = 0.9)
  cp <- .clopper_pearson_interval(13, 30, 0.9)
  expect_equal(res$rate_comparator_lower, -log1p(-cp$lower) / 2)
  expect_equal(res$rate_comparator_upper, -log1p(-cp$upper) / 2)
  expect_equal(res$rate_comparator, -log1p(-13 / 30) / 2)
})

test_that("naive() reads negative binomial patients beside Poisson rows", {
  counts <- c(0, 6, 0, 5, 0, 1, 9, 0)
  dat <- .pair_data("negbinomial", "poisson", counts = counts)
  res <- naive(dat)
  ipd <- dat$ipd$data
  fit <- .fit_count_glm(.outcome ~ 1 + offset(log(.exposure)), ipd,
                        "negbinomial")
  expect_gt(fit$inv_phi, 0)
  share <- ipd$.exposure / sum(ipd$.exposure)
  # The dispersion adds to the patient-level arm only; the Poisson rows
  # contribute 1 / R.
  expect_identical(res$family, "negbinomial")
  expect_equal(res$phi, 1 / fit$inv_phi)
  expect_equal(res$se^2, 1 / sum(counts) + fit$inv_phi * sum(share^2) + 1 / 30)
  expect_equal(res$estimate, log(sum(counts) / sum(ipd$.exposure)) -
                 log(30 / 50))
})

test_that("pairs 3 and 4 have the Poisson estimates at the Poisson limit", {
  # Counts no more variable than a Poisson model allows: 1 / phi is 0.
  pois <- naive(.pair_data("poisson", "poisson"))
  three <- naive(.pair_data("negbinomial", "poisson"))
  expect_identical(three$phi, Inf)
  expect_equal(three$estimate, pois$estimate)
  expect_equal(three$se, pois$se)
  # Poisson patients beside negative binomial rows: the estimate is the
  # Poisson one, and nothing estimates the rows' dispersion.
  expect_warning(four <- naive(.pair_data("poisson", "negbinomial")),
                 "negative binomial aggregate rows of B is not estimated")
  expect_equal(four$estimate, pois$estimate)
  expect_true(is.na(four$se) && is.na(four$ci_lower) && is.na(four$ci_upper))
  expect_true(is.na(four$rate_comparator_lower))
  expect_equal(four$rate_index_se, pois$rate_index_se)
  expect_true(is.na(four$phi))
  printed <- paste(utils::capture.output(print(four)), collapse = "\n")
  expect_match(printed, "not estimated (the patient-level counts are Poisson)",
               fixed = TRUE)
  expect_no_match(printed, "Poisson standard errors", fixed = TRUE)
})

test_that("a homogeneous negative binomial row adds 1 / (n phi)", {
  # One comparator row of n patients sharing one rate and splitting its
  # exposure equally: the extra variance of its log rate is 1 / (n phi),
  # which the Poisson rows of pair 3 do not carry.
  withr::local_seed(2026)
  ipd <- set_ipd(data.frame(trt = "A", y = stats::rnbinom(80, mu = 2,
                                                          size = 1.5),
                            x = stats::rnorm(80), E = 1),
                 "trt", "y", "x", family = "negbinomial", exposure = "E")
  rows <- data.frame(trt = "B", n = 40, r = 30, E = 50, x_mean = 0,
                     x_sd = 1)
  agd <- function(family) {
    set_agd(rows, "trt", family = family, outcome_n = "n", outcome_r = "r",
            outcome_E = "E", cov_means = "x_mean", cov_sds = "x_sd")
  }
  same <- naive(combine_data(ipd, agd("negbinomial")))
  three <- naive(combine_data(ipd, agd("poisson")))
  expect_true(is.finite(same$phi))
  expect_equal(same$se^2 - three$se^2, 1 / (40 * same$phi))
  expect_equal(three$phi, same$phi)
})

test_that("a pair with a binary side takes the log or cloglog link only", {
  dat <- .pair_data("binomial", "poisson")
  ref <- naive(dat)
  for (link in c("log", "cloglog")) {
    expect_equal(naive(dat, link = link)$estimate, ref$estimate)
  }
  for (link in c("logit", "probit")) {
    expect_error(naive(dat, link = link),
                 "Use link = NULL, \"log\" or \"cloglog\"", fixed = TRUE)
  }
})

test_that("naive() pools imputed data of a pair", {
  src <- .pair_sources("binomial", "poisson")
  frames <- lapply(1:2, function(k) {
    data.frame(trt = "A", y = c(1, 1, 0, 0, 1, 1, 1, 0),
               x = seq(-1, 1, length.out = 8) + k / 10,
               fu = rep(c(1, 2), each = 4))
  })
  ipd <- set_ipd(imputations(frames), "trt", "y", "x", follow_up = "fu")
  agd <- set_agd(data.frame(trt = "B", r = 30, E = 50, x_mean = 0.1,
                            x_sd = 1),
                 "trt", family = "poisson", outcome_r = "r", outcome_E = "E",
                 cov_means = "x_mean", cov_sds = "x_sd")
  res <- naive(combine_data(ipd, agd))
  one <- naive(.pair_data("binomial", "poisson"))
  expect_equal(res$estimate, one$estimate)
  expect_equal(res$se, one$se)
  expect_length(res$imputations, 2L)
  # A standard error that is NA in every imputation pools to NA.
  ipd4 <- set_ipd(imputations(lapply(frames, function(f) {
    f$y <- c(0, 2, 1, 3, 0, 1, 4, 2)
    f$E <- 1
    f
  })), "trt", "y", "x", family = "poisson", exposure = "E")
  agd4 <- set_agd(data.frame(trt = "B", n = 40, r = 30, E = 50,
                             x_mean = 0.1, x_sd = 1),
                  "trt", family = "negbinomial", outcome_n = "n",
                  outcome_r = "r", outcome_E = "E", cov_means = "x_mean",
                  cov_sds = "x_sd")
  four <- suppressWarnings(naive(combine_data(ipd4, agd4)))
  expect_true(is.na(four$se))
  expect_true(is.finite(four$estimate))
})

test_that("naive() of a pair has the same contrast in either shape", {
  for (p in .pairs) {
    classic <- suppressWarnings(naive(.pair_data(p[1L], p[2L])))
    network <- suppressWarnings(naive(.pair_network(p[1L], p[2L])))
    # Rate ratios, whichever side is binary.
    expect_identical(network$effect, "RR")
    expect_identical(attr(network, "family"), classic$family)
    expect_equal(log(network$estimate), classic$estimate, tolerance = 1e-10)
    expect_equal(network$se, classic$se, tolerance = 1e-10)
    expect_equal(attr(network, "phi"), classic$phi)
  }
  expect_warning(naive(.pair_network("poisson", "negbinomial")),
                 "aggregate rows of S2 \\(B\\) is not estimated")
})

test_that("naive() contrasts sharing a timed binary arm covary through it", {
  src_a <- .pair_sources("poisson", "binomial")
  ipd_b <- set_ipd(data.frame(trt = "C", study = "S3",
                              y = c(1, 1, 2, 0, 3, 1, 0, 2),
                              x = seq(-1, 1, length.out = 8), E = 1.5),
                   "trt", "y", "x", family = "poisson", study = "study",
                   exposure = "E")
  dat <- combine_data(list(src_a$ipd, ipd_b), src_a$agd)
  res <- naive(dat)
  v <- attr(res, "vcov")
  ab <- which(res$contrast == "S1 (A) vs S2 (B)")
  cb <- which(res$contrast == "S3 (C) vs S2 (B)")
  ac <- which(res$contrast == "S1 (A) vs S3 (C)")
  # The treatments are in the order of the data, A, C, B, so B is the later
  # arm of both rows; A is the earlier arm of one and C of the other.
  expect_equal(v[ab, cb], .two_rows_var, tolerance = 1e-8)
  expect_equal(v[ab, ac], 1 / 13)
  expect_equal(v[ac, cb], -1 / 10)
  expect_equal(unname(diag(v)), res$se^2)
})

# stc() --------------------------------------------------------------------

.pair_grid <- function(dat, n_int = 32L) {
  add_integration(dat, n_int = n_int, verbose = FALSE,
                  x = distr(stats::qnorm, mean = x_mean, sd = x_sd))
}

# Two patients with Poisson counts 1 and 2 at x = 0 and 1, each with
# exposure 1 / log(2): the regression fits the rates log(2) and log(4)
# exactly. The comparator: 5 of 8 patients with an event by t = 1, on a grid
# of equal mass at x = 0 and 1. Both survivals through t are 3 / 8.
.heterogeneous_null <- function(t = 1) {
  ipd <- set_ipd(data.frame(trt = "A", y = c(1, 2), x = c(0, 1),
                            E = 1 / log(2)),
                 "trt", "y", "x", family = "poisson", exposure = "E")
  agd <- set_agd(data.frame(trt = "B", n = 8, r = 5, fu = t, x_mean = 0.5,
                            x_sd = 0.5),
                 "trt", outcome_n = "n", outcome_r = "r", follow_up = "fu",
                 cov_means = "x_mean", cov_sds = "x_sd")
  dat <- suppressWarnings(.pair_grid(combine_data(ipd, agd), n_int = 2L))
  dat$integration_points[1L, , "x"] <- c(0, 1)
  dat
}

test_that("stc() of Poisson patients and binary rows compares cumulative hazards", {
  res <- stc(.heterogeneous_null())
  # S_A = (1/2 + 1/4) / 2 = 3/8 = S_B: the ratio is exactly one, where the
  # ratio of the index mean rate to the comparator's average hazard is not.
  expect_equal(exp(res$estimate), 1, tolerance = 1e-9)
  expect_false(isTRUE(all.equal(exp(res$estimate), 1.06004, tolerance = 1e-4)))
  expect_equal(1.5 * log(2) / -log(3 / 8), 1.06004, tolerance = 1e-5)
  expect_equal(res$rate_hat_index, -log(3 / 8))
  expect_equal(res$rate_comparator, -log(3 / 8))
  expect_identical(res$family, "poisson")
  expect_identical(res$follow_up, 1)
  expect_match(paste(utils::capture.output(print(res)), collapse = "\n"),
               "comparator's follow-up (t = 1)", fixed = TRUE)
  # Near t = 0 the projected index rate is the mean rate less t Var / 2.
  small <- stc(.heterogeneous_null(t = 1e-3))
  expect_equal(small$rate_hat_index,
               1.5 * log(2) - 1e-3 * log(2)^2 / 8, tolerance = 1e-9)
})

test_that("stc() reads binary rows at unequal times on their own schedule", {
  dat <- .pair_grid(.pair_data("poisson", "binomial"))
  res <- stc(dat)
  fit <- res$glm_fit
  # The comparator side is the grouped fit of the two rows.
  expect_equal(res$rate_comparator, log(2), tolerance = 1e-10)
  # The index side: each row's risk by its own time over its own grid.
  n_int <- dim(dat$integration_points)[2L]
  rate <- function(k) {
    exp(stats::coef(fit)[[1L]] +
          stats::coef(fit)[[2L]] * dat$integration_points[k, , "x"])
  }
  q <- vapply(1:2, function(k) mean(-expm1(-.two_rows$t[k] * rate(k))),
              numeric(1))
  score <- function(a) {
    sum(.two_rows$n * .two_rows$t * (q / -expm1(-.two_rows$t * exp(a)) - 1))
  }
  a <- stats::uniroot(score, c(-5, 5), tol = 1e-12)$root
  expect_equal(log(res$rate_hat_index), a, tolerance = 1e-8)
  expect_equal(res$estimate, a - log(log(2)), tolerance = 1e-8)
  # The gradient of the index log rate, against central differences.
  newdata <- .stc_comparator_data(dat, "x", "poisson")$newdata
  beta <- stats::coef(fit)
  proj <- .stc_timed_projection(fit, newdata, beta, .two_rows$n, .two_rows$t,
                                n_int)
  h <- 1e-6
  numeric_grad <- vapply(seq_along(beta), function(j) {
    up <- down <- beta
    up[j] <- up[j] + h
    down[j] <- down[j] - h
    (.stc_timed_projection(fit, newdata, up, .two_rows$n, .two_rows$t,
                           n_int)$score -
       .stc_timed_projection(fit, newdata, down, .two_rows$n, .two_rows$t,
                             n_int)$score) / (2 * h)
  }, numeric(1))
  expect_equal(unname(proj$grad), numeric_grad, tolerance = 1e-6)
  V <- stats::vcov(fit)
  expect_equal(res$se^2, drop(t(proj$grad) %*% V %*% proj$grad) +
                 .two_rows_var, tolerance = 1e-8)
  # At nearly one time the grouped projection meets the closed form.
  one <- .stc_timed_projection(fit, newdata, beta, .two_rows$n, c(2, 2),
                               n_int)
  near <- .stc_timed_projection(fit, newdata, beta, .two_rows$n,
                                c(2, 2 * (1 + 1e-10)), n_int)
  expect_equal(near$score, one$score, tolerance = 1e-8)
  expect_equal(near$grad, one$grad, tolerance = 1e-6)
  # Rescaling every time and exposure leaves the contrast as it is.
  scaled <- stc(.pair_grid(.pair_data("poisson", "binomial", scale = 7)))
  expect_equal(scaled$estimate, res$estimate, tolerance = 1e-8)
  expect_equal(scaled$se, res$se, tolerance = 1e-8)
})

test_that("stc() fits timed binary patients by cloglog with the follow-up offset", {
  dat <- .pair_grid(.pair_data("binomial", "poisson"))
  res <- stc(dat)
  ipd <- dat$ipd$data
  fit <- glm(.outcome ~ x + offset(log(.follow_up)),
             family = binomial(link = "cloglog"), data = ipd)
  expect_equal(stats::coef(res$glm_fit), stats::coef(fit))
  # The count standardization: the mean unit rate over the Poisson rows'
  # grid, against the crude comparator rate.
  rate <- exp(stats::coef(fit)[[1L]] +
                stats::coef(fit)[[2L]] * dat$integration_points[1L, , "x"])
  expect_equal(res$estimate, log(mean(rate)) - log(30 / 50))
  grad <- colSums(rate / sum(rate) *
                    cbind(1, dat$integration_points[1L, , "x"]))
  expect_equal(res$se^2, drop(t(grad) %*% stats::vcov(fit) %*% grad) + 1 / 30)
  expect_identical(res$family, "poisson")
  skip_if_not_installed("detectseparation")
  # The exact check runs on the design, which the offset does not change.
  expect_identical(res$separation$status, "not_separated")
})

test_that("stc() refuses quasi-separated timed binary patients", {
  skip_if_not_installed("detectseparation")
  # Separated except at x = 4: the fitted values alone do not show it, so
  # only the exact check, run on the design without the offset, refuses.
  src <- .pair_sources("binomial", "poisson")
  ipd <- set_ipd(data.frame(trt = "A", y = c(0, 0, 0, 0, 1, 1, 1, 1),
                            x = c(1, 2, 3, 4, 4, 5, 6, 7), fu = 2),
                 "trt", "y", "x", follow_up = "fu")
  dat <- .pair_grid(combine_data(ipd, src$agd))
  expect_error(suppressWarnings(stc(dat)),
               "a linear combination of the covariates separates the outcome",
               fixed = TRUE)
})

test_that("stc() of negative binomial patients and Poisson rows adds no row dispersion", {
  counts <- c(0, 6, 0, 5, 0, 1, 9, 0)
  res <- stc(.pair_grid(.pair_data("negbinomial", "poisson", counts = counts)))
  same <- stc(.pair_grid(.pair_data("negbinomial", "negbinomial",
                                    counts = counts)))
  expect_identical(res$family, "negbinomial")
  expect_true(is.finite(res$phi))
  expect_equal(res$phi, same$phi)
  expect_equal(res$estimate, same$estimate)
  # Poisson rows add only 1 / R; the negative binomial ones also their
  # extra variation.
  expect_equal(res$se^2 - res$rate_comparator_se^2 / (30 / 50)^2,
               same$se^2 - same$rate_comparator_se^2 / (30 / 50)^2)
  expect_lt(res$se, same$se)
  expect_equal(res$rate_comparator_se, sqrt(30) / 50)
})

test_that("stc() of pairs 3 and 4 has the Poisson estimates at the Poisson limit", {
  pois <- stc(.pair_grid(.pair_data("poisson", "poisson")))
  three <- stc(.pair_grid(.pair_data("negbinomial", "poisson")))
  expect_identical(three$phi, Inf)
  expect_equal(three$estimate, pois$estimate)
  expect_equal(three$se, pois$se)
  expect_warning(four <- stc(.pair_grid(.pair_data("poisson", "negbinomial"))),
                 "aggregate rows of B is not estimated")
  expect_equal(four$estimate, pois$estimate)
  expect_equal(four$rate_hat_index_se, pois$rate_hat_index_se)
  expect_true(is.na(four$se) && is.na(four$ci_lower) && is.na(four$rd_se))
  expect_true(is.na(four$phi))
  expect_match(paste(utils::capture.output(print(four)), collapse = "\n"),
               "not estimated (the patient-level counts are Poisson)",
               fixed = TRUE)
})

test_that("stc() of a pair takes the log or cloglog link and needs a grid", {
  for (p in .pairs[1:2]) {
    dat <- .pair_grid(.pair_data(p[1L], p[2L]))
    ref <- stc(dat)
    expect_equal(stc(dat, link = "cloglog")$estimate, ref$estimate)
    expect_error(stc(dat, link = "logit"),
                 "Use link = NULL, \"log\" or \"cloglog\"", fixed = TRUE)
    expect_error(stc(.pair_data(p[1L], p[2L])),
                 "requires comparator-population integration points",
                 fixed = TRUE)
  }
  expect_error(stc(.pair_grid(.pair_data("negbinomial", "poisson")),
                   link = "cloglog"))
})

test_that("stc() refuses Poisson patients without events beside binary rows", {
  dat <- .pair_grid(.pair_data("poisson", "binomial", counts = rep(0, 8)))
  expect_error(stc(dat), "no events", fixed = TRUE)
})

test_that("stc() pools imputed data of a pair", {
  frames <- lapply(1:2, function(k) {
    data.frame(trt = "A", y = c(0, 2, 1, 3, 0, 1, 4, 2),
               x = c(-1, -0.5, 0, 0.5, 1, 1.5, -1.5, 0.2) + k / 10,
               E = c(1, 2, 1.5, 2, 1, 1, 3, 2))
  })
  ipd <- set_ipd(imputations(frames), "trt", "y", "x", family = "poisson",
                 exposure = "E")
  src <- .pair_sources("poisson", "binomial")
  res <- stc(.pair_grid(combine_data(ipd, src$agd)))
  each <- vapply(res$imputations, `[[`, numeric(1), "estimate")
  expect_equal(res$estimate, mean(each))
  expect_length(each, 2L)
  expect_false(each[[1L]] == each[[2L]])
})

# stc() for data of the second shape ----------------------------------------

.pair_network_grid <- function(ipd_family, agd_family, ...) {
  classic <- .pair_grid(.pair_data(ipd_family, agd_family, ...))
  network <- .attach_integration_points(
    .pair_network(ipd_family, agd_family, ...), classic$integration_points,
    classic$n_int, NULL, NULL, NULL
  )
  list(classic = classic, network = network)
}

test_that("stc() of a pair has the same contrast in either shape", {
  for (p in .pairs) {
    d <- .pair_network_grid(p[1L], p[2L])
    classic <- suppressWarnings(stc(d$classic))
    network <- suppressWarnings(stc(d$network, population = "S2"))
    row <- .bench_row(network, "rr", "S1 (A) vs S2 (B)", "S2")
    expect_identical(attr(network, "family"), classic$family)
    expect_equal(log(row$estimate), classic$estimate, tolerance = 1e-8)
    expect_equal(row$se, classic$se, tolerance = 1e-8)
    expect_equal(attr(network, "phi"), classic$phi)
  }
  d <- .pair_network_grid("poisson", "binomial")
  row <- .bench_row(stc(d$network, population = "S2"), "rr",
                    "S1 (A) vs S2 (B)", "S2")
  expect_match(row$note, "follow-up of S2 (B) (t = 1, 2)", fixed = TRUE)
  expect_warning(
    four <- stc(.pair_network_grid("poisson", "negbinomial")$network,
                population = "S2"),
    "aggregate rows of S2 \\(B\\) is not estimated"
  )
  expect_match(paste(utils::capture.output(summary(four)), collapse = "\n"),
               "Dispersion: not estimated", fixed = TRUE)
})

test_that("stc() reads a modeled arm on the schedule of the binary arm it meets", {
  src <- .pair_sources("poisson", "binomial")
  binary_rows <- function(rows) {
    set_agd(rows, "trt", outcome_n = "n", outcome_r = "r", follow_up = "fu",
            cov_means = "x_mean", cov_sds = "x_sd", study = "study")
  }
  rows <- data.frame(trt = c("B", "C"), study = "S2", n = c(10, 8),
                     r = c(4, 5), fu = c(1, 3), x_mean = c(0.2, -0.1),
                     x_sd = 1)
  dat <- suppressMessages(.pair_grid(combine_data(src$ipd,
                                                  binary_rows(rows))))
  res <- suppressMessages(stc(dat, population = "S2"))
  # Each row is the two-treatment stc() of the patients against that arm,
  # on its own follow-up: the projections of A differ by schedule.
  for (k in 1:2) {
    classic <- .pair_grid(combine_data(src$ipd, binary_rows(rows[k, ])))
    classic$integration_points[1L, , ] <- dat$integration_points[k, , ]
    two <- stc(classic)
    row <- .bench_row(res, "rr", sprintf("S1 (A) vs S2 (%s)", rows$trt[[k]]),
                      "S2")
    expect_equal(log(row$estimate), two$estimate, tolerance = 1e-8)
    expect_equal(row$se, two$se, tolerance = 1e-8)
    expect_match(row$note, sprintf("follow-up of S2 (%s) (t = %d)",
                                   rows$trt[[k]], rows$fu[[k]]),
                 fixed = TRUE)
  }
  # A pooled with its own binary arm meets two binary arms of their own
  # schedules, and no one schedule reads the modeled arm.
  rows$trt <- c("A", "B")
  dat <- suppressMessages(.pair_grid(combine_data(src$ipd,
                                                  binary_rows(rows))))
  pooled <- suppressMessages(stc(dat, population = "S2", pool = "treatment",
                                 weights = "n"))
  row <- pooled[pooled$effect == "RR" & pooled$population %in% "S2", ]
  expect_identical(row$adjustment, "not available")
  expect_match(row$note, "binary aggregate arms S2 (A), S2 (B)",
               fixed = TRUE)
  expect_match(row$note, "one binary aggregate arm only", fixed = TRUE)
})

test_that("stc() with several treatments of a pair weighs binary rows by person-time", {
  # Two modeled arms compared in the population of binary rows: the rows
  # enter by n t, as the fit weighs them, and the ratio is of mean rates.
  src <- .pair_sources("poisson", "binomial")
  ipd_c <- set_ipd(data.frame(trt = "C", study = "S3",
                              y = c(1, 1, 2, 0, 3, 1, 0, 2),
                              x = seq(-1, 1, length.out = 8), E = 1.5),
                   "trt", "y", "x", family = "poisson", study = "study",
                   exposure = "E")
  dat <- .pair_grid(combine_data(list(src$ipd, ipd_c), src$agd))
  res <- stc(dat, population = "S2")
  row <- .bench_row(res, "rr", "S1 (A) vs S3 (C)", "S2")
  expect_identical(row$note, "ratio of mean rates")
  w <- rep(.two_rows$n * .two_rows$t, each = dim(dat$integration_points)[2L])
  x <- c(t(dat$integration_points[, , "x"]))
  fit_a <- attr(res, "models")[["S1 (A)"]]
  fit_c <- attr(res, "models")[["S3 (C)"]]
  mean_rate <- function(fit) {
    sum(w * exp(stats::coef(fit)[[1L]] + stats::coef(fit)[[2L]] * x)) / sum(w)
  }
  expect_equal(log(row$estimate), log(mean_rate(fit_a) / mean_rate(fit_c)))
})

# Two Poisson patient arms, A and C, and a negative binomial aggregate arm B.
.pair4_three <- function() {
  src <- .pair_sources("poisson", "negbinomial")
  ipd_c <- set_ipd(data.frame(trt = "C", study = "S3",
                              y = c(1, 1, 2, 0, 3, 1, 0, 2),
                              x = seq(-1, 1, length.out = 8), E = 1.5),
                   "trt", "y", "x", family = "poisson", study = "study",
                   exposure = "E")
  .pair_grid(combine_data(list(src$ipd, ipd_c), src$agd))
}

test_that("an unestimated dispersion blanks only the rows that read its arm", {
  dat <- .pair4_three()
  for (res in list(suppressWarnings(naive(dat)),
                   suppressWarnings(stc(dat, population = "S2")))) {
    v <- attr(res, "vcov")
    ac <- which(res$contrast == "S1 (A) vs S3 (C)")
    reads_b <- grepl("S2 (B)", res$contrast, fixed = TRUE)
    expect_length(ac, 1L)
    expect_identical(sum(reads_b), 2L)
    expect_true(is.finite(res$se[[ac]]) && is.finite(v[ac, ac]))
    expect_equal(v[ac, ac], res$se[[ac]]^2)
    expect_true(all(is.na(res$se[reads_b])))
    expect_true(all(is.finite(res$estimate)))
    expect_true(all(is.na(v[ac, reads_b])) && all(is.na(v[reads_b, ac])))
  }
})

test_that("pooled rows with an unestimated dispersion have NA errors", {
  dat <- .pair4_three()
  for (res in list(suppressWarnings(naive(dat, pool = "treatment",
                                          weights = "n")),
                   suppressWarnings(stc(dat, population = "S2",
                                        pool = "treatment",
                                        weights = "n")))) {
    rows <- grepl("B", res$contrast, fixed = TRUE) & !is.na(res$estimate)
    expect_true(any(rows))
    expect_true(all(is.finite(res$estimate[rows])))
    expect_true(all(is.na(res$se[rows])))
  }
})

test_that("Poisson aggregate arms with no modeled arm need no dispersion", {
  # Negative binomial patients of A with weight zero: no arm is modeled, and
  # the Poisson arms of S2 have their Poisson errors.
  src <- .pair_sources("negbinomial", "poisson")
  agd <- set_agd(data.frame(trt = c("A", "B"), study = "S2", r = c(30, 20),
                            E = c(50, 40), x_mean = 0.1, x_sd = 1),
                 "trt", family = "poisson", outcome_r = "r",
                 outcome_E = "E", cov_means = "x_mean", cov_sds = "x_sd",
                 study = "study", rate_row_weights = "exposure")
  dat <- suppressMessages(.pair_grid(combine_data(src$ipd, agd)))
  w <- data.frame(treatment = c("A", "A", "B"), study = c("S1", "S2", "S2"),
                  weight = c(0, 1, 1))
  expect_no_warning(res <- suppressMessages(
    stc(dat, population = "S2", pool = "treatment", weights = w)
  ))
  expect_true(is.na(attr(res, "phi")))
  row <- res[res$effect == "RR" & res$population %in% "S2", ]
  expect_identical(row$adjustment, "observed")
  expect_equal(row$se, sqrt(1 / 30 + 1 / 20))
  # naive() likewise: no patient arm enters, so nothing estimated phi.
  expect_no_warning(crude <- suppressMessages(
    naive(dat, pool = "treatment", weights = w)
  ))
  expect_true(is.na(attr(crude, "phi")))
  expect_equal(crude$se[crude$effect == "RR"], sqrt(1 / 30 + 1 / 20))
  expect_no_match(paste(utils::capture.output(print(crude)), collapse = "\n"),
                  "none beyond the Poisson model", fixed = TRUE)
})

test_that("imputed data of several treatments of a pair are pooled", {
  frames <- lapply(1:2, function(k) {
    data.frame(trt = "A", study = "S1", y = c(0, 2, 1, 3, 0, 1, 4, 2),
               x = seq(-1, 1, length.out = 8) + k / 10, E = 1)
  })
  ipd <- set_ipd(imputations(frames), "trt", "y", "x", family = "poisson",
                 study = "study", exposure = "E")
  ipd_c <- set_ipd(data.frame(trt = "C", study = "S3", y = c(1, 0, 2, 1),
                              x = c(-1, 0, 1, 0.5), E = 1),
                   "trt", "y", "x", family = "poisson", study = "study",
                   exposure = "E")
  dat <- combine_data(list(ipd, ipd_c), .pair_sources("poisson",
                                                      "binomial")$agd)
  calls <- list(naive = function(d) naive(d),
                stc = function(d) stc(d, population = "S1"))
  for (f in calls) {
    res <- f(dat)
    expect_identical(attr(res, "mi")$m, dat$m)
    expect_identical(res$variable, f(dat$imputations[[1L]])$variable)
  }
})

# A Poisson fit and its comparator grid, for projections at chosen
# coefficients.
.projection_setup <- function() {
  dat <- .pair_grid(.pair_data("poisson", "binomial"))
  list(fit = stc(dat)$glm_fit,
       newdata = .stc_comparator_data(dat, "x", "poisson")$newdata,
       n_int = dim(dat$integration_points)[2L])
}

test_that("the projection on a binary schedule holds at long follow-up", {
  # A rate of exactly 1 at every point: log rate 0 and intercept derivative
  # 1 on every schedule, however small the survival through t.
  s <- .projection_setup()
  for (t in list(c(35, 36), c(40, 80), c(40, 40))) {
    proj <- .stc_timed_projection(s$fit, s$newdata, c(0, 0), c(4, 4), t,
                                  s$n_int)
    expect_equal(proj$score, 0, tolerance = 1e-9)
    expect_equal(proj$grad[[1L]], 1, tolerance = 1e-9)
  }
  # At one time the log cumulative hazard is used directly: a log rate of
  # 800 is representable although the rate is not.
  proj <- .stc_timed_projection(s$fit, s$newdata, c(800, 0), c(4, 4),
                                c(2, 2), s$n_int)
  expect_equal(proj$score, 800)
  expect_equal(proj$grad[[1L]], 1)
  # Small cumulative hazards: rates 1e-6 and 2e-6 at equal weight give the
  # marginal rate 1.5e-6 and intercept derivative 1, at one time and at two.
  small <- s$newdata[c(1L, 2L, 1L, 2L), , drop = FALSE]
  small$x <- c(0, log(2), 0, log(2))
  for (t in list(1e-12, c(1e-12, 2e-12))) {
    k <- seq_len(2L * length(t))
    proj <- .stc_timed_projection(s$fit, small[k, , drop = FALSE],
                                  c(log(1e-6), 1), rep(1, length(t)), t, 2L)
    expect_equal(exp(proj$score), 1.5e-6, tolerance = 1e-9)
    expect_equal(proj$grad[[1L]], 1, tolerance = 1e-9)
  }
  # Log cumulative hazards of -710 and 0, more than the exponential range
  # apart: S = (1 + exp(-1)) / 2 and the intercept derivative
  # exp(-1) / 2 / (S H).
  far <- s$newdata[1:2, , drop = FALSE]
  far$x <- c(-710, 0)
  proj <- .stc_timed_projection(s$fit, far, c(0, 1), 1, 1, 2L)
  surv <- (1 + exp(-1)) / 2
  expect_equal(exp(proj$score), -log(surv), tolerance = 1e-12)
  expect_equal(proj$grad[[1L]], exp(-1) / 2 / (surv * -log(surv)),
               tolerance = 1e-12)
  # At unequal times a survival that underflows to zero is refused by name.
  expect_error(.stc_timed_projection(s$fit, s$newdata, c(7, 0), c(4, 4),
                                     c(1, 2), s$n_int),
               "leave no survivor through t in double precision",
               fixed = TRUE)
})

test_that("an arm with every event has no rate difference", {
  src <- .pair_sources("poisson", "binomial")
  full <- set_agd(data.frame(trt = "B", n = 8, r = 8, fu = 2, x_mean = 0.1,
                             x_sd = 1),
                  "trt", outcome_n = "n", outcome_r = "r", follow_up = "fu",
                  cov_means = "x_mean", cov_sds = "x_sd")
  check <- function(res) {
    expect_identical(res$rate_comparator, Inf)
    expect_true(is.finite(res$estimate) && is.finite(res$se))
    expect_true(is.na(res$rd) && is.na(res$rd_se))
    expect_true(is.na(res$rd_lower) && is.na(res$rd_upper))
    expect_no_error(utils::capture.output(print(res)))
  }
  dat <- .pair_grid(combine_data(src$ipd, full))
  check(naive(dat))
  check(stc(dat))
  # Two identical imputations pool the constant infinite rate through.
  frames <- rep(list(data.frame(trt = "A", y = c(0, 2, 1, 3, 0, 1, 4, 2),
                                x = c(-1, -0.5, 0, 0.5, 1, 1.5, -1.5, 0.2),
                                E = c(1, 2, 1.5, 2, 1, 1, 3, 2))), 2L)
  ipd <- set_ipd(imputations(frames), "trt", "y", "x", family = "poisson",
                 exposure = "E")
  imputed <- .pair_grid(combine_data(ipd, full))
  check(naive(imputed))
  check(stc(imputed))
  # Imputations that disagree on an infinite rate pool to NA.
  expect_true(is.na(.rubin_rules(c(Inf, 2), c(0.1, 0.1), 0.95)$estimate))
  expect_identical(.rubin_rules(c(Inf, Inf), c(0.1, 0.1), 0.95)$estimate,
                   Inf)
  # Binary patients with every event: the index rate is the infinite one.
  every <- set_ipd(data.frame(trt = "A", y = 1, x = c(-1, 0, 1, 2),
                              fu = c(1, 1, 2, 2)),
                   "trt", "y", "x", follow_up = "fu")
  one <- naive(combine_data(every, .pair_sources("binomial",
                                                 "poisson")$agd))
  expect_identical(one$rate_index, Inf)
  expect_true(is.finite(one$estimate))
  expect_true(is.na(one$rd) && is.na(one$rd_se))
})

test_that("prediction sets only the offset the fitted model uses", {
  # Poisson data whose covariate is named .follow_up, as earlier
  # constructors allowed: rates 1 at .follow_up = 0 and 4 at 1, and every
  # comparator point at 0, so the standardized rate is 1.
  ipd <- set_ipd(data.frame(trt = "A", y = c(1, 1, 4, 4), w = c(0, 0, 1, 1),
                            E = 1),
                 "trt", "y", "w", family = "poisson", exposure = "E")
  agd <- set_agd(data.frame(trt = "B", r = 30, E = 50, w_mean = 0.5,
                            w_sd = 0.5),
                 "trt", family = "poisson", outcome_r = "r", outcome_E = "E",
                 cov_means = "w_mean", cov_sds = "w_sd")
  dat <- suppressWarnings(add_integration(
    combine_data(ipd, agd), n_int = 2L, verbose = FALSE,
    w = distr(stats::qnorm, mean = w_mean, sd = w_sd)
  ))
  dat$integration_points[1L, , "w"] <- 0
  names(dat$ipd$data)[names(dat$ipd$data) == "w"] <- ".follow_up"
  dat$covariates <- ".follow_up"
  dimnames(dat$integration_points)[[3L]] <- ".follow_up"
  expect_equal(stc(dat)$rate_hat_index, 1, tolerance = 1e-8)
  # The current constructors refuse a covariate of either offset name.
  for (name in c(".follow_up", ".exposure")) {
    bad <- data.frame(trt = "A", y = 1, v = 0, fu = 1)
    names(bad)[3L] <- name
    expect_error(set_ipd(bad, "trt", "y", name, follow_up = "fu"))
  }
})

# Rows given as strata (set_strata()) -------------------------------------

# Row `row` of a pair's aggregate data given as strata, three patients in
# four at the lower profile, on a grid of four points; and the same data
# unweighted, that row's points set to the patients themselves. A binary
# row of four patients takes x = -0.5 thrice and 0.5 once, a count row of
# forty patients x = 0 thirty times and 1 ten times. The padding repeats
# the last stratum at count 0, so equal weights would read one patient in
# four at the lower profile.
.strata_pair <- function(ipd, agd, combine, row = 1L) {
  binary <- (agd$family %||% "binomial") == "binomial"
  tab <- if (binary) {
    data.frame(row = row, x = c(-0.5, 0.5), count = c(3, 1))
  } else {
    data.frame(row = row, x = c(0, 1), count = c(30, 10))
  }
  # Four points are few for a drawn row, and the strata are not the
  # declared summaries; neither matters to these comparisons.
  grid <- function(a) {
    suppressWarnings(suppressMessages(.pair_grid(combine(ipd, a),
                                                 n_int = 4L)))
  }
  weighted <- grid(suppressWarnings(set_strata(agd, tab)))
  expanded <- grid(agd)
  expanded$integration_points[row, , "x"] <- if (binary) {
    c(-0.5, -0.5, -0.5, 0.5)
  } else {
    c(0, 0, 0, 1)
  }
  list(weighted = weighted, expanded = expanded,
       plain = grid(agd))
}

.two_shapes <- list(
  classic = combine_data,
  network = function(ipd, agd) .combine_network(list(ipd), list(agd))
)

# The log rate ratio and its standard error of a pair's result, in either
# shape.
.pair_contrast <- function(res, label = "S1 (A) vs S2 (B)") {
  if (inherits(res, "mlumr_naive_network") ||
        inherits(res, "mlumr_stc_network")) {
    row <- .bench_row(res, "rr", label, if (all(is.na(res$population))) {
      NA
    } else {
      "S2"
    })
    return(c(log(row$estimate), row$se))
  }
  c(res$estimate, res$se)
}

test_that("stc() of Poisson patients reads binary rows given as strata by their counts", {
  src <- .pair_sources("poisson", "binomial")
  common <- set_agd(data.frame(trt = "B", study = "S2", n = .two_rows$n,
                               r = .two_rows$r, fu = 1, x_mean = c(0.1, 0.3),
                               x_sd = 1),
                    "trt", outcome_n = "n", outcome_r = "r", follow_up = "fu",
                    cov_means = "x_mean", cov_sds = "x_sd", study = "study")
  # At unequal times, the grouped fit on the schedule; at one time, the
  # pooled survival.
  for (agd in list(src$agd, common)) {
    for (shape in names(.two_shapes)) {
      d <- .strata_pair(src$ipd, agd, .two_shapes[[shape]])
      run <- function(dat) {
        .pair_contrast(if (shape == "classic") {
          stc(dat)
        } else {
          stc(dat, population = "S2")
        })
      }
      expect_equal(run(d$weighted), run(d$expanded), tolerance = 1e-10,
                   info = shape)
    }
  }
  # A modeled arm meets the binary arm of the second row: that row's
  # counts, not the first row's.
  rows <- data.frame(trt = c("B", "C"), study = "S2", n = c(10, 8),
                     r = c(4, 5), fu = c(1, 3), x_mean = c(0.2, -0.1),
                     x_sd = 1)
  agd <- set_agd(rows, "trt", outcome_n = "n", outcome_r = "r",
                 follow_up = "fu", cov_means = "x_mean", cov_sds = "x_sd",
                 study = "study")
  tab <- data.frame(row = 2, x = c(-0.5, 0.5), count = c(6, 2))
  grid <- function(a) {
    suppressWarnings(suppressMessages(.pair_grid(combine_data(src$ipd, a),
                                                 n_int = 4L)))
  }
  weighted <- grid(suppressWarnings(set_strata(agd, tab)))
  expanded <- grid(agd)
  expanded$integration_points[2L, , "x"] <- c(-0.5, -0.5, -0.5, 0.5)
  for (trt in c("B", "C")) {
    label <- sprintf("S1 (A) vs S2 (%s)", trt)
    expect_equal(
      .pair_contrast(suppressMessages(stc(weighted, population = "S2")),
                     label),
      .pair_contrast(suppressMessages(stc(expanded, population = "S2")),
                     label),
      tolerance = 1e-10, info = trt
    )
  }
})

test_that("stc() of the other pairs weighs rows given as strata as patients", {
  # Pins behavior that held before: these pairs reach the weighted
  # standardization of single-family count rows.
  for (p in .pairs[-2L]) {
    src <- .pair_sources(p[1L], p[2L])
    for (shape in names(.two_shapes)) {
      d <- .strata_pair(src$ipd, src$agd, .two_shapes[[shape]])
      run <- function(dat) {
        .pair_contrast(suppressWarnings(if (shape == "classic") {
          stc(dat)
        } else {
          stc(dat, population = "S2")
        }))
      }
      expect_equal(run(d$weighted), run(d$expanded), tolerance = 1e-10,
                   info = paste(p[1L], p[2L], shape))
    }
  }
})

test_that("naive() of a pair reads rows given as strata by their totals", {
  # Pins behavior that held before: the crude rates read each row's events,
  # patients, exposure and follow-up, which strata do not change.
  for (p in .pairs) {
    src <- .pair_sources(p[1L], p[2L])
    for (shape in names(.two_shapes)) {
      d <- .strata_pair(src$ipd, src$agd, .two_shapes[[shape]])
      expect_identical(
        .pair_contrast(suppressWarnings(naive(d$weighted))),
        .pair_contrast(suppressWarnings(naive(d$plain))),
        info = paste(p[1L], p[2L], shape)
      )
    }
  }
})

test_that("modeled arms over binary rows given as strata weigh their counts", {
  # Pins behavior that held before: the target rows of two modeled arms
  # compared in a population of binary rows paired with counts.
  src <- .pair_sources("poisson", "binomial")
  d <- .strata_pair(src$ipd, src$agd, .two_shapes$network)
  layout <- .build_layout(d$weighted, model = "spfa")
  pop <- layout$pop_agd[[1L]]
  mass <- function(dat) {
    t <- .bench_target_rows(dat, layout, pop, "poisson", "log")
    tapply(t$w, t$newdata$x, sum)
  }
  m_w <- mass(d$weighted)
  m_e <- mass(d$expanded)
  expect_equal(m_w[names(m_e)], m_e, tolerance = 1e-14)
})

test_that("separation of timed binary patients is a question of the design", {
  agd <- set_agd(data.frame(trt = "B", r = 20, E = 50, x_mean = 0.5), "trt",
                 family = "poisson", outcome_r = "r", outcome_E = "E",
                 cov_means = "x_mean", cov_types = "binary")
  fit_to <- function(time, y) {
    d <- data.frame(trt = "A", x = rep(0:1, each = length(y)), y = y, t = time)
    dat <- combine_data(set_ipd(d, "trt", "y", "x", follow_up = "t"), agd)
    suppressWarnings(stc(add_integration(
      dat, n_int = 16L, verbose = FALSE, x = distr(qbern, prob = x_mean)
    )))
  }
  # Every fitted probability is within 1e-10 of zero or one by the follow-up
  # alone, and a finite rate maximizes the likelihood: the patients without
  # events ask for a low rate, those with events for a high one.
  time <- rep(c(1e-10, 100), c(50, 20))
  y <- rep(0:1, c(50, 20))
  rate <- stats::uniroot(function(r) {
    20 * 100 / expm1(100 * r) - 50 * 1e-10
  }, c(0.01, 5), tol = 1e-12)$root
  res <- fit_to(time, y)
  expect_identical(res$separation$status, "not_separated")
  # The likelihood is so flat that glm() stops short of the last digits.
  expect_equal(res$estimate, log(rate / 0.4), tolerance = 0.1)
  # Twenty events by a time of 1e-12 or 1e-3 beside one event and one
  # non-event by 1: glm() stops at rates of 1e15 and 4500, the maximum is
  # near 20.
  at_maximum <- function(time, y) {
    score <- function(log_rate) {
      rate <- exp(log_rate)
      sum(ifelse(y == 1, time / expm1(rate * time), -time))
    }
    stats::uniroot(score, c(-5, 25), tol = 1e-12)$root - log(0.4)
  }
  for (u in c(1e-12, 1e-3)) {
    time <- rep(c(u, 1), c(20, 2))
    y <- rep(1:0, c(21, 1))
    expect_equal(fit_to(time, y)$estimate, at_maximum(time, y),
                 tolerance = 1e-6)
  }
  # It can stop at a rate of zero too.
  time <- rep(c(1e-9, 1e3), c(50, 20))
  y <- rep(0:1, c(49, 21))
  expect_equal(fit_to(time, y)$estimate, at_maximum(time, y), tolerance = 1e-6)
})
