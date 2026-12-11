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
# `scale` multiplies every time and exposure.
.pair_sources <- function(ipd_family, agd_family, scale = 1,
                          counts = c(0, 2, 1, 3, 0, 1, 4, 2)) {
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
            cov_means = "x_mean", cov_sds = "x_sd", study = "study")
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
