# naive() and stc() on count rows weighted by their patients: the directly
# standardized comparator rate, its variance and its interval.

test_that("a standardized rate weighs the rate of each row by its patients", {
  # Patients 10 and 10, exposures 5 and 20, events 3 and 5.
  s <- .std_count_rate(c(3, 5), c(5, 20), c(10, 10), 0)
  expect_equal(s$rate, 0.425, tolerance = 1e-12)
  expect_equal(s$var_rate, 0.033125, tolerance = 1e-12)
  expect_equal(s$var, 0.033125 / 0.425^2, tolerance = 1e-12)
  # Exposure shares give the crude rate, 8 / 25, and its variance.
  e <- .std_count_rate(c(3, 5), c(5, 20), c(5, 20), 0)
  expect_equal(e$rate, 0.32, tolerance = 1e-12)
  expect_equal(e$var_rate, 0.0128, tolerance = 1e-12)
  expect_equal(e$var, 1 / 8, tolerance = 1e-12)
  # The negative binomial term B adds D^2 B and B.
  b <- .std_count_rate(c(3, 5), c(5, 20), c(10, 10), 0.2)
  expect_equal(b$var_rate, 0.033125 + 0.425^2 * 0.2, tolerance = 1e-12)
  expect_equal(b$var, 0.033125 / 0.425^2 + 0.2, tolerance = 1e-12)
})

test_that("a row without events adds nothing; no events take half of one", {
  s <- .std_count_rate(c(0, 5), c(5, 20), c(10, 10), 0)
  expect_equal(s$rate, 0.125, tolerance = 1e-12)
  expect_equal(s$var_rate, 0.003125, tolerance = 1e-12)
  # No events: h = 0.5 / sum(E), V0 = h sum(w^2 / E) + h^2 B.
  h <- 0.5 / 25
  v0 <- h * (0.25 / 5 + 0.25 / 20) + h^2 * 0.3
  z <- .std_count_rate(c(0, 0), c(5, 20), c(10, 10), 0.3)
  expect_identical(z$rate, 0)
  expect_equal(z$score, log(h), tolerance = 1e-12)
  expect_equal(z$var_rate, v0, tolerance = 1e-12)
  expect_equal(z$var, v0 / h^2, tolerance = 1e-12)
  # Under exposure shares, the crude arm's 0.5 events: 1 / 0.5 + B.
  ze <- .std_count_rate(c(0, 0), c(5, 20), c(5, 20), 0.3)
  expect_equal(ze$var, 2 + 0.3, tolerance = 1e-12)
  expect_equal(ze$var_rate, (0.5 + 0.25 * 0.3) / 25^2, tolerance = 1e-12)
})

test_that("a standardized rate keeps its log variance at any unit of time", {
  # The log rate moves with the unit of exposure and its variance does not,
  # also where a_k^2, or the square of h, leaves the doubles.
  for (case in list(list(r = c(3, 5), B = 0), list(r = c(3, 5), B = 0.2),
                    list(r = c(0, 5), B = 0), list(r = c(0, 0), B = 0.3))) {
    ref <- .std_count_rate(case$r, c(5, 20), c(10, 10), case$B)
    for (unit in c(1e-200, 1e200)) {
      s <- .std_count_rate(case$r, c(5, 20) * unit, c(10, 10), case$B)
      info <- paste(c(case$r, case$B, unit), collapse = " ")
      expect_equal(s$var, ref$var, tolerance = 1e-12, info = info)
      expect_equal(s$score, ref$score - log(unit), tolerance = 1e-12,
                   info = info)
      expect_equal(s$rate * unit, ref$rate, tolerance = 1e-12, info = info)
    }
  }
})

test_that("the gamma interval is Garwood's when the weights are equal", {
  for (x in list(c(3, 5), c(0, 0), c(0, 4), c(12, 40))) {
    ff <- .fay_feuer_interval(x, c(1, 1) / 25, 0.95)
    gw <- .garwood_interval(sum(x), 25, 0.95)
    expect_equal(ff$lower, gw$lower, tolerance = 1e-12)
    expect_equal(ff$upper, gw$upper, tolerance = 1e-12)
  }
  zero <- .fay_feuer_interval(c(0, 0), c(0.1, 0.025), 0.95)
  expect_identical(zero$lower, 0)
  # The upper limit adds an event to the row of the largest weight.
  expect_equal(zero$upper, stats::qgamma(0.975, shape = 1, scale = 0.1),
               tolerance = 1e-12)
  ff <- .fay_feuer_interval(c(3, 5), c(0.1, 0.025), 0.9)
  y <- 0.425
  v <- 0.033125
  expect_equal(ff$lower, stats::qgamma(0.05, shape = y^2 / v, scale = v / y),
               tolerance = 1e-12)
  expect_equal(ff$upper, stats::qgamma(0.95, shape = (y + 0.1)^2 /
                                         (v + 0.01),
                                       scale = (v + 0.01) / (y + 0.1)),
               tolerance = 1e-12)
})

.two_rows_data <- function(weights, n = c(10, 10)) {
  ipd <- set_ipd(data.frame(trt = "A", study = "S1",
                            y = c(0, 2, 1, 0, 3, 1),
                            x = c(-0.5, 0.1, 0.4, 0.9, -0.2, 0.3), E = 1),
                 "trt", "y", "x", family = "poisson", exposure = "E",
                 study = "study")
  agd <- set_agd(data.frame(trt = "B", study = "S2", n = n,
                            r = c(3, 5), E = c(5, 20), x_mean = c(0.2, 0.6),
                            x_sd = 1),
                 "trt", family = "poisson", outcome_r = "r",
                 outcome_E = "E", outcome_n = "n", cov_means = "x_mean",
                 cov_sds = "x_sd", study = "study",
                 rate_row_weights = weights)
  combine_data(ipd, agd)
}

test_that("naive() standardizes the comparator rows to their patients", {
  pat <- naive(.two_rows_data("patients"))
  expect_equal(pat$rate_comparator, 0.425, tolerance = 1e-12)
  expect_equal(pat$rate_comparator_se, sqrt(0.033125), tolerance = 1e-12)
  ff <- .fay_feuer_interval(c(3, 5), c(0.1, 0.025), 0.95)
  expect_equal(pat$rate_comparator_lower, ff$lower, tolerance = 1e-12)
  expect_equal(pat$rate_comparator_upper, ff$upper, tolerance = 1e-12)
  expect_equal(pat$estimate, log(7 / 6) - log(0.425), tolerance = 1e-12)
  expect_equal(pat$se^2, 1 / 7 + 0.033125 / 0.425^2, tolerance = 1e-12)
  expect_identical(pat$comparator_rate, "standardized")
  expect_output(print(pat), "standardized to the patients of its 2")
  # Unequal patients, 30 and 10: a = (0.75 / 5, 0.25 / 20).
  uneq <- naive(.two_rows_data("patients", n = c(30, 10)))
  expect_equal(uneq$rate_comparator, 0.5125, tolerance = 1e-12)
  expect_equal(uneq$rate_comparator_se^2, 0.06828125, tolerance = 1e-12)

  exp <- naive(.two_rows_data("exposure"))
  expect_equal(exp$rate_comparator, 0.32, tolerance = 1e-12)
  expect_equal(exp$rate_comparator_se, sqrt(0.0128), tolerance = 1e-12)
  gw <- .garwood_interval(8, 25, 0.95)
  expect_equal(exp$rate_comparator_lower, gw$lower, tolerance = 1e-12)
  expect_identical(exp$comparator_rate, "crude")
  expect_output(print(exp), "crude rate of its 2 aggregate rows")
})

test_that("rows of one row each keep their results whatever the weighting", {
  one <- function(weights) {
    sim <- .bench_two("poisson", rows = 1L, weights = weights)
    list(naive = naive(sim$classic), stc = stc(sim$classic))
  }
  pat <- one("patients")
  exp <- one("exposure")
  for (m in c("naive", "stc")) {
    keep <- setdiff(names(exp[[m]]), "data")
    expect_identical(pat[[m]][keep], exp[[m]][keep])
    expect_null(pat[[m]]$comparator_rate)
  }
})

test_that("stc() reads the negative binomial spread of unequal rows", {
  sim <- .bench_two("negbinomial", rows = 2L, weights = "patients")
  d <- sim$classic
  res <- suppressWarnings(stc(d))
  agd <- d$agd$data
  n <- agd$.n
  E <- agd$.E
  r <- agd$.r
  q <- n / sum(n)
  # m_k and s_k: the mean rate and mean squared rate over row k's points
  # under the fitted slopes; the intercept cancels.
  b <- stats::coef(res$glm_fit)
  pts <- .bench_points(d, seq_len(nrow(agd)))
  rate <- exp(as.matrix(pts[c("x1", "x2")]) %*% b[c("x1", "x2")])
  rate <- matrix(rate, ncol = nrow(agd))
  m <- .point_col_means(d, rate)
  s <- .point_col_means(d, rate^2)
  # The rows differ in f_k = m_k^2 / s_k.
  expect_gt(abs(diff(m^2 / s)), 1e-3)
  inv_phi <- 1 / res$phi
  B <- inv_phi * sum(q^2 * s / n) / sum(q * m)^2
  a <- q / E
  D <- sum(a * r)
  vp <- sum(a^2 * r)
  expect_equal(res$rate_comparator, D, tolerance = 1e-12)
  expect_equal(res$rate_comparator_se^2, vp + D^2 * B, tolerance = 1e-10)
  expect_identical(res$comparator_rate, "standardized")
})

test_that("stc() under exposure weights keeps the crude comparator", {
  sim <- .bench_two("negbinomial", rows = 2L, weights = "exposure")
  res <- suppressWarnings(stc(sim$classic))
  agd <- sim$classic$agd$data
  expect_equal(res$rate_comparator, sum(agd$.r) / sum(agd$.E),
               tolerance = 1e-12)
  expect_identical(res$comparator_rate, "crude")
})

test_that("two treatments and their network give one standardized answer", {
  label <- "S1 (A) vs S2 (B)"
  for (family in c("poisson", "negbinomial")) {
    sim <- .bench_two(family, rows = 2L, weights = "patients")
    two <- naive(sim$classic)
    net <- naive(sim$network)
    rr <- .bench_row(net, "rr", label)
    expect_equal(log(rr$estimate), two$estimate, tolerance = 1e-12,
                 info = family)
    expect_equal(rr$se, two$se, tolerance = 1e-10, info = family)
    expect_identical(two$comparator_rate, "standardized")
    expect_identical(attr(net, "rate_row_weights")$weighting, "patients")
    expect_output(print(net), "Rates of aggregate count populations")

    two <- stc(sim$classic)
    net <- stc(sim$network, population = "S2")
    rr <- .bench_row(net, "rr", label, "S2")
    expect_equal(log(rr$estimate), two$estimate, tolerance = 1e-12,
                 info = family)
    expect_equal(rr$se, two$se, tolerance = 1e-10, info = family)
    expect_identical(two$comparator_rate, "standardized")
    expect_output(print(net), "Rates of aggregate count populations")
  }
})

test_that("binary rows paired with counts keep a schedule-based rate", {
  ipd <- set_ipd(data.frame(trt = "A", study = "S1",
                            y = c(0, 2, 1, 0, 3, 1),
                            x = c(-0.5, 0.1, 0.4, 0.9, -0.2, 0.3), E = 1),
                 "trt", "y", "x", family = "poisson", exposure = "E",
                 study = "study")
  rows <- data.frame(trt = "B", study = "S2", n = c(40, 60), r = c(10, 30),
                     t = c(1, 2), x_mean = c(0, 0.4), x_sd = 1)
  fit_of <- function(weights) {
    agd <- set_agd(rows, "trt", family = "binomial", outcome_n = "n",
                   outcome_r = "r", follow_up = "t", cov_means = "x_mean",
                   cov_sds = "x_sd", study = "study",
                   rate_row_weights = weights)
    naive(combine_data(ipd, agd))
  }
  pat <- fit_of("patients")
  exp <- fit_of("exposure")
  expect_identical(pat$rate_comparator, exp$rate_comparator)
  expect_identical(pat$comparator_rate, "schedule")
  expect_output(print(pat), "schedule-based")
})

test_that("the schedule-based rate is named wherever it is reported", {
  ipd <- set_ipd(data.frame(trt = "A", study = "S1",
                            y = c(0, 2, 1, 3, 0, 1, 4, 2),
                            x = c(-1, -0.5, 0, 0.5, 1, 1.5, -1.5, 0.2),
                            E = c(1, 2, 1.5, 2, 1, 1, 3, 2)),
                 "trt", "y", "x", family = "poisson", study = "study",
                 exposure = "E")
  agd <- set_agd(data.frame(trt = "B", study = "S2", n = c(4, 6),
                            r = c(2, 3), fu = c(1, 2), x_mean = c(0.1, 0.3),
                            x_sd = 1),
                 "trt", outcome_n = "n", outcome_r = "r", follow_up = "fu",
                 cov_means = "x_mean", cov_sds = "x_sd", study = "study")
  points <- function(d) {
    suppressWarnings(add_integration(
      d, n_int = 16L, verbose = FALSE,
      x = distr(stats::qnorm, mean = x_mean, sd = x_sd)
    ))
  }
  two <- points(combine_data(ipd, agd))
  expect_identical(stc(two)$comparator_rate, "schedule")
  net <- naive(points(.combine_network(list(ipd), list(agd))))
  expect_null(attr(net, "rate_row_weights"))
  expect_true(attr(net, "schedule"))
  expect_output(print(net), "schedule-based rates")
})

test_that("pooled imputations keep the label of the comparator rate", {
  frame <- function(k) {
    data.frame(trt = "A", y = rep(c(0, 2, 1, 3), 10),
               x = round(sin(seq_len(40)) + 0.1 * k, 3), E = 1)
  }
  ipd <- set_ipd(imputations(frame(1), frame(2)), "trt", "y", "x",
                 family = "poisson", exposure = "E")
  agd <- set_agd(data.frame(trt = "B", n = c(10, 30), r = c(3, 5),
                            E = c(5, 20), x_mean = c(0.2, 0.6), x_sd = 1),
                 "trt", family = "poisson", outcome_r = "r",
                 outcome_E = "E", outcome_n = "n", cov_means = "x_mean",
                 cov_sds = "x_sd")
  res <- naive(combine_data(ipd, agd))
  expect_identical(res$comparator_rate, "standardized")
  expect_output(print(res), "standardized to the patients of its 2")
})
