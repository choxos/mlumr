# compare_populations(): overlap effective sample size, c-statistic,
# standardized Euclidean and Mahalanobis distances, energy distance and
# standardized mean differences between the covariates of pairs of studies.

.pop_ipd <- function(trt, x, x2 = NULL, study = NULL) {
  df <- data.frame(trt = trt, y = rep(c(0, 1), length.out = length(x)), x = x)
  covs <- "x"
  if (!is.null(x2)) {
    df$x2 <- x2
    covs <- c("x", "x2")
  }
  if (!is.null(study)) df$study <- study
  set_ipd(df, "trt", "y", covs, study = if (is.null(study)) NULL else "study")
}

.pop_agd <- function(n, x_mean, x_sd = 1) {
  set_agd(data.frame(trt = "B", n = n, r = round(n / 2), x_mean = x_mean,
                     x_sd = x_sd),
          "trt", outcome_n = "n", outcome_r = "r", cov_means = "x_mean",
          cov_sds = "x_sd")
}

.pop_integrate <- function(dat, n_int = 32) {
  add_integration(dat, n_int = n_int, verbose = FALSE,
                  x = distr(qnorm, mean = x_mean, sd = x_sd))
}

# Overlap ESS percentage by hand. `c1` and `c2` are the patients each row
# stands for, summing to the study sizes. The logistic regression is fitted
# with glm() on the stacked rows, each study's weights scaled to sum to 1;
# the percentage counts every row with its patients.
.pop_hand_ess <- function(x1, x2, c1 = rep(1, NROW(x1)), c2 = rep(1, NROW(x2))) {
  x <- rbind(as.matrix(x1), as.matrix(x2))
  y <- rep(c(1, 0), c(NROW(x1), NROW(x2)))
  cw <- c(c1, c2)
  fit <- suppressWarnings(glm(y ~ x, family = quasibinomial(),
                              weights = c(c1 / sum(c1), c2 / sum(c2)),
                              control = glm.control(epsilon = 1e-12,
                                                    maxit = 100)))
  ps <- plogis(predict(fit, type = "link"))
  w <- ifelse(y == 1, 1 - ps, ps)
  100 * sum(cw * w)^2 / sum(cw * w^2) / sum(cw)
}

# Linear predictors of the same logistic regression, split by study.
.pop_hand_eta <- function(x1, x2, c1 = rep(1, NROW(x1)), c2 = rep(1, NROW(x2))) {
  x <- rbind(as.matrix(x1), as.matrix(x2))
  y <- rep(c(1, 0), c(NROW(x1), NROW(x2)))
  fit <- suppressWarnings(glm(y ~ x, family = quasibinomial(),
                              weights = c(c1 / sum(c1), c2 / sum(c2)),
                              control = glm.control(epsilon = 1e-12,
                                                    maxit = 100)))
  eta <- unname(predict(fit, type = "link"))
  list(eta1 = eta[y == 1], eta2 = eta[y == 0])
}

# c-statistic by a double loop over every pair of rows with their weights.
.pop_hand_c <- function(e, c1 = rep(1, length(e$eta1)),
                        c2 = rep(1, length(e$eta2))) {
  total <- 0
  for (i in seq_along(e$eta1)) {
    for (j in seq_along(e$eta2)) {
      total <- total + c1[i] * c2[j] *
        ((e$eta1[i] > e$eta2[j]) + 0.5 * (e$eta1[i] == e$eta2[j]))
    }
  }
  total / (sum(c1) * sum(c2))
}

test_that("both measures match a hand computation for two IPD studies", {
  x1 <- c(0.1, 0.5, -0.2, 0.3, 0.9, -0.4)
  x2 <- c(0.4, 1.1, 0.8, -0.1)
  dat <- combine_data(ipd = list(.pop_ipd("A", x1, study = "S1"),
                                 .pop_ipd("B", x2, study = "S2")))

  # The logistic fit with each study's weights summing to 1, written out.
  y <- rep(c(1, 0), c(6, 4))
  xx <- c(x1, x2)
  fit <- suppressWarnings(glm(y ~ xx, family = binomial(),
                              weights = rep(c(1 / 6, 1 / 4), c(6, 4))))
  ps <- plogis(predict(fit, type = "link"))
  w <- ifelse(y == 1, 1 - ps, ps)
  ess <- sum(w)^2 / sum(w^2)

  res <- compare_populations(dat)
  expect_s3_class(res, "mlumr_population_comparison")
  expect_s3_class(res, "data.frame")
  expect_identical(nrow(res), 1L)
  expect_identical(res$study1, "S1")
  expect_identical(res$study2, "S2")
  expect_identical(res$type1, "ipd")
  expect_identical(res$type2, "ipd")
  expect_equal(res$n1, 6)
  expect_equal(res$n2, 4)
  expect_equal(res$ess_percent, 100 * ess / 10, tolerance = 1e-7)

  pooled <- sqrt((5 * var(x1) + 3 * var(x2)) / 8)
  eu <- compare_populations(dat, method = "euclidean")
  expect_equal(eu$distance, abs(mean(x1) - mean(x2)) / pooled,
               tolerance = 1e-12)
  expect_equal(attr(eu, "pooled_sd"), c(x = pooled), tolerance = 1e-12)
})

test_that("an aggregate study enters through its integration points", {
  x1 <- c(0.1, 0.5, -0.2, 0.3, 0.9, -0.4, 1.2, -0.7)
  dat <- .pop_integrate(combine_data(.pop_ipd("A", x1), .pop_agd(100, 0.4)))
  pts <- unnest_integration(dat)$x

  res <- compare_populations(dat)
  expect_identical(res$type2, "agd")
  # One aggregate row of 100 patients: each of the 32 points stands for
  # 100 / 32 of them.
  expect_equal(res$n2, 100)
  expect_equal(res$ess_percent, .pop_hand_ess(x1, pts, c2 = rep(100 / 32, 32)),
               tolerance = 1e-7)

  eu <- compare_populations(dat, method = "euclidean")
  # The declared mean 0.4 and SD 1, pooled with the sample size of the
  # studies table (100), not the 32 points.
  pooled <- sqrt((7 * var(x1) + 99 * 1) / 106)
  expect_equal(eu$distance, abs(mean(x1) - 0.4) / pooled, tolerance = 1e-9)
})

test_that("identical populations give 100 percent and distance 0", {
  x <- c(0.1, 0.5, -0.2, 0.3, 0.9, -0.4)
  dat <- combine_data(ipd = list(.pop_ipd("A", x, study = "S1"),
                                 .pop_ipd("B", x, study = "S2")))
  res <- compare_populations(dat)
  expect_equal(res$ess_percent, 100, tolerance = 1e-8)
  # Every predictor of a row of S1 has its tie in S2: one half, up to the
  # rounding of masses of 1 / 6 that sum to 1.
  expect_equal(res$c_statistic, 0.5, tolerance = 1e-14)
  expect_equal(compare_populations(dat, method = "euclidean")$distance, 0)
  expect_equal(compare_populations(dat, method = "mahalanobis")$distance, 0)
  expect_identical(compare_populations(dat, method = "energy")$energy, 0)
  expect_equal(compare_populations(dat, method = "smd")$smd, 0)
})

test_that("the order of the pair does not matter", {
  a <- .pop_ipd("A", c(0.1, 0.5, -0.2, 0.3, 0.9, -0.4), study = "S1")
  b <- .pop_ipd("B", c(0.4, 1.1, 0.8, -0.1, 1.5), study = "S2")
  ab <- combine_data(ipd = list(a, b))
  ba <- combine_data(ipd = list(b, a))
  expect_identical(compare_populations(ba)$study1, "S2")
  expect_equal(compare_populations(ab)$ess_percent,
               compare_populations(ba)$ess_percent, tolerance = 1e-10)
  expect_equal(compare_populations(ab, method = "euclidean")$distance,
               compare_populations(ba, method = "euclidean")$distance,
               tolerance = 1e-12)
})

test_that("the propensity model depends on the distributions, not the sizes", {
  # Two covariates of unequal spread, so that the main-effects logistic model
  # is not exactly true of the data and its slopes would move with the
  # relative totals of the studies if the fit weighted each row by 1.
  x1 <- c(0.1, 0.5, -0.2, 0.3, 0.9, -0.4)
  z1 <- c(1, 3, -2, 0.5, 2, -1)
  x2 <- c(0.4, 1.1, 0.8, -0.1, 1.5, 0.7)
  z2 <- c(0.2, 0.3, 0.1, 0.25, 0.4, 0.15)
  pair <- function(k1, k2) {
    combine_data(ipd = list(
      .pop_ipd("A", rep(x1, k1), x2 = rep(z1, k1), study = "S1"),
      .pop_ipd("B", rep(x2, k2), x2 = rep(z2, k2), study = "S2")
    ))
  }
  base <- compare_populations(pair(1, 1))

  # Duplicating every row of both studies changes nothing.
  both <- compare_populations(pair(2, 2))
  expect_equal(both$ess_percent, base$ess_percent, tolerance = 1e-8)
  expect_equal(both$c_statistic, base$c_statistic, tolerance = 1e-12)

  # Duplicating the rows of one study gives the same distribution, so the
  # same fitted model and c-statistic. The percentage is of a pair of 12 and
  # 6 patients now: the original scores with that study's rows counted twice.
  dup <- compare_populations(pair(2, 1))
  expect_equal(dup$c_statistic, base$c_statistic, tolerance = 1e-12)
  expect_equal(dup$ess_percent,
               .pop_hand_ess(cbind(x1, z1), cbind(x2, z2), c1 = rep(2, 6)),
               tolerance = 1e-7)
  expect_equal(c(dup$n1, dup$n2), c(12, 6))
})

test_that("case weights: unit weights for IPD and one row, invariance to splitting", {
  x1 <- c(0.1, 0.5, -0.2, 0.3, 0.9, -0.4, 1.2, -0.7)
  one <- .pop_integrate(combine_data(.pop_ipd("A", x1), .pop_agd(100, 0.4)))
  split <- .pop_integrate(combine_data(.pop_ipd("A", x1),
                                       .pop_agd(c(50, 50), c(0.4, 0.4))))
  r1 <- compare_populations(one)
  r2 <- compare_populations(split)
  expect_equal(r1$n1, 8)
  expect_equal(r2$n2, 100)
  expect_equal(r2$ess_percent, r1$ess_percent, tolerance = 1e-8)
  expect_equal(compare_populations(split, method = "euclidean")$distance,
               compare_populations(one, method = "euclidean")$distance,
               tolerance = 1e-12)

  # Two different subgroups: the points of each row stand for its patients.
  # Multiplying every size by the same factor leaves the fitted model and
  # the c-statistic as they are, and the percentage counts the new patients.
  sub <- .pop_integrate(combine_data(.pop_ipd("A", x1),
                                     .pop_agd(c(30, 70), c(-0.2, 0.9))))
  sub2 <- .pop_integrate(combine_data(.pop_ipd("A", x1),
                                      .pop_agd(c(60, 140), c(-0.2, 0.9))))
  long <- unnest_integration(sub)
  cw <- ifelse(long$.agd_row == 1, 30, 70) / 32
  res <- compare_populations(sub)
  expect_equal(res$n2, 100)
  expect_equal(res$ess_percent, .pop_hand_ess(x1, long$x, c2 = cw),
               tolerance = 1e-7)
  res2 <- compare_populations(sub2)
  expect_equal(res2$c_statistic, res$c_statistic, tolerance = 1e-12)
  expect_equal(res2$ess_percent, .pop_hand_ess(x1, long$x, c2 = 2 * cw),
               tolerance = 1e-7)
})

test_that("complete separation gives 0 with one warning naming the pair", {
  dat <- combine_data(ipd = list(.pop_ipd("A", c(0, 0.2, 0.5, 0.8, 1), study = "S1"),
                                 .pop_ipd("B", c(10, 10.3, 10.6, 11), study = "S2")))
  seen <- character(0)
  res <- withCallingHandlers(
    compare_populations(dat),
    warning = function(w) {
      seen <<- c(seen, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  expect_identical(res$ess_percent, 0)
  expect_identical(res$c_statistic, 1)
  expect_length(seen, 1L)
  expect_match(seen, "S1", fixed = TRUE)
  expect_match(seen, "S2", fixed = TRUE)
  expect_match(seen, "separat")
})

test_that("barely overlapping samples are not flagged", {
  # One row of S2 lies between two rows of S1, so no line separates them.
  dat <- combine_data(ipd = list(.pop_ipd("A", c(1:10), study = "S1"),
                                 .pop_ipd("B", c(9.5, 11:20), study = "S2")))
  expect_no_warning(res <- compare_populations(dat))
  expect_gt(res$ess_percent, 0)
  expect_lt(res$ess_percent, 100)
})

test_that("quasi-complete separation is not zeroed and warns nothing", {
  # x2 is 0 throughout S1 and 1 in some rows of S2: those rows have no
  # counterpart and get overlap weight 0, the rest overlap.
  x <- c(0.1, 0.5, -0.2, 0.3, 0.9, -0.4, 0.2, 0.6)
  # set_ipd() warns that x2 is constant within S1.
  dat <- suppressWarnings(combine_data(ipd = list(
    .pop_ipd("A", x, x2 = rep(0, 8), study = "S1"),
    .pop_ipd("B", x + 0.1, x2 = c(0, 1, 0, 1, 0, 0, 1, 0), study = "S2")
  )))
  expect_no_warning(res <- compare_populations(dat))
  expect_gt(res$ess_percent, 0)
  expect_lt(res$ess_percent, 100)
})

test_that("more than two studies give one row per pair and pool over all", {
  x1 <- c(0.1, 0.5, -0.2, 0.3, 0.9, -0.4)
  x2 <- c(0.4, 1.1, 0.8, -0.1)
  x3 <- c(0.6, 1.5, 0.2, 1.3, 2.1)
  dat <- combine_data(ipd = list(.pop_ipd("A", x1, study = "S1"),
                                 .pop_ipd("B", x2, study = "S2"),
                                 .pop_ipd("C", x3, study = "S3")))
  res <- compare_populations(dat, method = "euclidean")
  expect_identical(res$study1, c("S1", "S1", "S2"))
  expect_identical(res$study2, c("S2", "S3", "S3"))
  pooled <- sqrt((5 * var(x1) + 3 * var(x2) + 4 * var(x3)) / 12)
  expect_equal(res$distance[1], abs(mean(x1) - mean(x2)) / pooled,
               tolerance = 1e-12)
  expect_equal(res$distance[3], abs(mean(x2) - mean(x3)) / pooled,
               tolerance = 1e-12)

  prop <- compare_populations(dat)
  expect_identical(nrow(prop), 3L)
  expect_equal(prop$ess_percent[3], .pop_hand_ess(x2, x3), tolerance = 1e-7)

  expect_output(print(prop), "S2")
  expect_output(print(res), "Euclidean")
  expect_s3_class(plot(prop), "ggplot")
  expect_s3_class(plot(res), "ggplot")
})

test_that("studies within one source are compared separately", {
  ipd <- .pop_ipd("A", c(0.1, 0.5, -0.2, 0.3, 1.9, 1.4, 2.2, 1.6),
                  study = rep(c("P1", "P2"), each = 4))
  dat <- .pop_integrate(combine_data(ipd, .pop_agd(100, 0.4)))
  res <- compare_populations(dat, method = "euclidean")
  expect_identical(paste(res$study1, res$study2),
                   c("P1 P2", "P1 AgD_Study", "P2 AgD_Study"))
  expect_identical(res$type2, c("ipd", "agd", "agd"))
  expect_equal(res$n1, c(4, 4, 4))
})

test_that("covariates restricts the comparison to a subset", {
  dat <- combine_data(ipd = list(
    .pop_ipd("A", c(0.1, 0.5, -0.2, 0.3), x2 = c(1, 2, 3, 4), study = "S1"),
    .pop_ipd("B", c(0.4, 1.1, 0.8, -0.1), x2 = c(2, 2, 5, 1), study = "S2")
  ))
  only_x <- compare_populations(dat, method = "euclidean", covariates = "x")
  expect_identical(attr(only_x, "covariates"), "x")
  x1 <- c(0.1, 0.5, -0.2, 0.3)
  x2 <- c(0.4, 1.1, 0.8, -0.1)
  expect_equal(only_x$distance,
               abs(mean(x1) - mean(x2)) / sqrt((var(x1) + var(x2)) / 2),
               tolerance = 1e-12)
  expect_error(compare_populations(dat, covariates = "age"), "age")
  expect_error(compare_populations(dat, covariates = character(0)),
               "covariates")
})

test_that("refusals: no integration points, zero pooled SD, method, object", {
  x1 <- c(0.1, 0.5, -0.2, 0.3, 0.9, -0.4, 1.2, -0.7)
  classic <- combine_data(.pop_ipd("A", x1), .pop_agd(100, 0.4))
  expect_error(compare_populations(classic), "add_integration")
  expect_error(compare_populations(classic, method = "euclidean"),
               "add_integration")

  network <- combine_data(ipd = list(.pop_ipd("A", x1, study = "S1"),
                                     .pop_ipd("C", x1, study = "S3")),
                          agd = .pop_agd(100, 0.4))
  # Data of the second shape without integration points are still refused.
  expect_error(compare_populations(network), "Run add_integration\\(\\) first")
  expect_error(compare_populations(network, method = "energy"),
               "Run add_integration\\(\\) first")

  constant <- suppressWarnings(combine_data(ipd = list(
    .pop_ipd("A", c(0.1, 0.5, -0.2), x2 = c(1, 1, 1), study = "S1"),
    .pop_ipd("B", c(0.4, 1.1, 0.8), x2 = c(1, 1, 1), study = "S2")
  )))
  expect_error(compare_populations(constant, method = "euclidean"),
               "'x2'")
  expect_silent(compare_populations(constant, method = "euclidean",
                                    covariates = "x"))

  # The zero-SD rule is relative, so a covariate on a tiny scale is kept and
  # gives the distance it has in larger units.
  units <- function(k) {
    combine_data(ipd = list(.pop_ipd("A", k * (0:3), study = "S1"),
                            .pop_ipd("B", k * (1:4), study = "S2")))
  }
  expect_equal(compare_populations(units(1e-9), method = "euclidean")$distance,
               compare_populations(units(1), method = "euclidean")$distance,
               tolerance = 1e-12)

  expect_error(compare_populations(classic, method = "manhattan"),
               "should be one of")
  expect_error(compare_populations(list(ipd = 1)), "combine_data")
})

test_that("two covariates, one binary: the grid for the overlap, the margins for the distance", {
  x1 <- c(0.1, 0.5, -0.2, 0.3, 0.9, -0.4, 1.2, -0.7)
  b1 <- c(0, 1, 1, 0, 1, 0, 0, 1)
  ipd <- set_ipd(data.frame(trt = "A", y = rep(0:1, 4), x = x1, x2 = b1),
                 "trt", "y", c("x", "x2"))
  agd <- set_agd(data.frame(trt = "B", n = 100, r = 40, x_mean = 0.4,
                            x_sd = 1, x2_mean = 0.3),
                 "trt", outcome_n = "n", outcome_r = "r",
                 cov_means = c("x_mean", "x2_mean"), cov_sds = c("x_sd", NA))
  dat <- add_integration(combine_data(ipd, agd), n_int = 64, verbose = FALSE,
                         x = distr(qnorm, mean = x_mean, sd = x_sd),
                         x2 = distr(qbern, prob = x2_mean))
  pts <- unnest_integration(dat)

  res <- compare_populations(dat)
  expect_equal(res$ess_percent,
               .pop_hand_ess(cbind(x1, b1), cbind(pts$x, pts$x2),
                             c2 = rep(100 / 64, 64)),
               tolerance = 1e-7)

  # The declared prevalence 0.3 and its variance 0.3 * 0.7.
  only_b <- compare_populations(dat, method = "euclidean", covariates = "x2")
  pooled <- sqrt((7 * var(b1) + 99 * 0.3 * 0.7) / 106)
  expect_equal(only_b$distance, abs(mean(b1) - 0.3) / pooled,
               tolerance = 1e-12)
})

test_that("count rows: exposure for the moments, no overlap without counts", {
  x1 <- c(0.1, 0.5, -0.2, 0.3, 0.9, -0.4, 1.2, -0.7)
  ipd <- set_ipd(data.frame(trt = "A", y = c(0, 2, 1, 0, 3, 1, 0, 2), x = x1,
                            t = 1),
                 "trt", "y", "x", family = "poisson", exposure = "t")
  agd <- set_agd(data.frame(trt = "B", r = c(10, 30), E = c(20, 60),
                            x_mean = c(-0.2, 0.9), x_sd = 1),
                 "trt", family = "poisson", outcome_r = "r",
                 outcome_E = "E", cov_means = "x_mean", cov_sds = "x_sd",
                 rate_row_weights = "exposure")
  dat <- .pop_integrate(combine_data(ipd, agd))
  long <- unnest_integration(dat)
  cw <- ifelse(long$.agd_row == 1, 0.25, 0.75)

  # Two count rows without outcome_n: no patient shares to fit the
  # propensity model with, so neither measure, with a note that says why.
  res <- compare_populations(dat)
  expect_identical(res$n2, NA_real_)
  expect_identical(res$ess_percent, NA_real_)
  expect_identical(res$c_statistic, NA_real_)
  expect_identical(attr(res, "no_patient_shares"), "AgD_Study")
  expect_output(print(res), "c_statistic are NA .* outcome_n \\(AgD_Study\\)")
  expect_s3_class(plot(res), "ggplot")
  expect_silent(ggplot2::ggplot_build(plot(res)))

  # Pooled with equal study weights, said in the attribute and the print.
  # The declared mixture of the two rows: mean 0.25 * -0.2 + 0.75 * 0.9, and
  # variance 1 plus the spread of the row means.
  m <- 0.25 * -0.2 + 0.75 * 0.9
  v <- 1 + 0.25 * (-0.2 - m)^2 + 0.75 * (0.9 - m)^2
  pooled <- sqrt((var(x1) + v) / 2)
  eu <- compare_populations(dat, method = "euclidean")
  expect_identical(attr(eu, "pooling"), "equal")
  expect_equal(eu$distance, abs(mean(x1) - m) / pooled, tolerance = 1e-9)
  expect_output(print(eu), "equal study weights; size unknown: AgD_Study")

  # One row has share 1: the c-statistic, and no percentage without a size.
  one <- set_agd(data.frame(trt = "B", r = 10, E = 20, x_mean = 0.4, x_sd = 1),
                 "trt", family = "poisson", outcome_r = "r",
                 outcome_E = "E", cov_means = "x_mean", cov_sds = "x_sd")
  dat1 <- .pop_integrate(combine_data(ipd, one))
  x2 <- unnest_integration(dat1)$x
  res1 <- compare_populations(dat1)
  expect_identical(res1$ess_percent, NA_real_)
  expect_equal(res1$c_statistic, .pop_hand_c(.pop_hand_eta(x1, x2)),
               tolerance = 1e-12)
  expect_output(print(res1), "ess_percent is NA .* unknown size \\(AgD_Study\\)")

  # Separated samples have no overlap whatever their sizes: 0, not NA.
  far <- set_agd(data.frame(trt = "B", r = 10, E = 20, x_mean = 50, x_sd = 1),
                 "trt", family = "poisson", outcome_r = "r",
                 outcome_E = "E", cov_means = "x_mean", cov_sds = "x_sd")
  expect_warning(
    sep <- compare_populations(.pop_integrate(combine_data(ipd, far))),
    "separated"
  )
  expect_identical(sep$ess_percent, 0)
})

# Three patient-level studies with two covariates, means centered exactly at
# 0, and the correlation r within each.
.pop_correlated <- function(r, n = 300) {
  set.seed(2026)
  studies <- lapply(seq_along(r), function(k) {
    x <- rnorm(n)
    x2 <- r[k] * x + sqrt(1 - r[k]^2) * rnorm(n)
    .pop_ipd(LETTERS[k], x - mean(x), x2 = x2 - mean(x2),
             study = paste0("S", k))
  })
  combine_data(ipd = studies)
}

test_that("equal means, different correlation: only the energy distance sees it", {
  # S1 and S3 share the correlation 0.8, S2 has -0.8; all means are 0.
  dat <- .pop_correlated(c(0.8, -0.8, 0.8))
  eu <- compare_populations(dat, method = "euclidean")
  ma <- compare_populations(dat, method = "mahalanobis")
  ps <- compare_populations(dat)
  en <- compare_populations(dat, method = "energy")
  expect_lt(max(eu$distance), 1e-10)
  expect_lt(max(ma$distance), 1e-10)
  # Main effects only: at equal means the fitted slopes are 0.
  expect_equal(ps$ess_percent, rep(100, 3), tolerance = 1e-6)
  # S1 against S2 stands out against the control pair S1 against S3, which
  # differ by sampling alone.
  expect_identical(paste(en$study1, en$study2), c("S1 S2", "S1 S3", "S2 S3"))
  expect_gt(en$energy[1], 0.03)
  expect_gt(en$energy[1], 5 * en$energy[2])
  expect_gt(en$energy[3], 5 * en$energy[2])
})

test_that("Mahalanobis: hand computation, one covariate, invariance", {
  x1 <- c(0.1, 0.5, -0.2, 0.3, 0.9, -0.4)
  z1 <- c(1.2, 0.4, 0.9, -0.3, 0.8, 0.1)
  x2 <- c(0.4, 1.1, 0.8, -0.1)
  z2 <- c(0.2, 1.6, 0.3, 0.9)
  dat <- combine_data(ipd = list(.pop_ipd("A", x1, x2 = z1, study = "S1"),
                                 .pop_ipd("B", x2, x2 = z2, study = "S2")))
  S <- (5 * cov(cbind(x1, z1)) + 3 * cov(cbind(x2, z2))) / 8
  hand <- sqrt(mahalanobis(c(mean(x1), mean(z1)), c(mean(x2), mean(z2)), S))
  res <- compare_populations(dat, method = "mahalanobis")
  expect_equal(res$distance, hand, tolerance = 1e-12)
  expect_equal(attr(res, "pooled_sd"), c(x = sqrt(S[1, 1]), x2 = sqrt(S[2, 2])),
               tolerance = 1e-12)

  # One covariate: the Euclidean distance.
  expect_equal(
    compare_populations(dat, method = "mahalanobis", covariates = "x")$distance,
    compare_populations(dat, method = "euclidean", covariates = "x")$distance,
    tolerance = 1e-14
  )

  # The same invertible linear map of the covariates in every study leaves
  # the Mahalanobis distance unchanged and moves the Euclidean one.
  A <- matrix(c(2, 1, 0.5, 3), 2)
  map <- function(x, z) cbind(x, z) %*% t(A) + rep(c(1, -2), each = length(x))
  m1 <- map(x1, z1)
  m2 <- map(x2, z2)
  mapped <- combine_data(ipd = list(
    .pop_ipd("A", m1[, 1], x2 = m1[, 2], study = "S1"),
    .pop_ipd("B", m2[, 1], x2 = m2[, 2], study = "S2")
  ))
  expect_equal(compare_populations(mapped, method = "mahalanobis")$distance,
               res$distance, tolerance = 1e-10)
  expect_false(isTRUE(all.equal(
    compare_populations(mapped, method = "euclidean")$distance,
    compare_populations(dat, method = "euclidean")$distance
  )))
})

test_that("Mahalanobis: a singular covariance names the covariates involved", {
  set.seed(2026)
  make <- function(trt, n, study) {
    a <- rnorm(n)
    set_ipd(data.frame(trt = trt, y = rep(0:1, length.out = n), a = a,
                       b = rnorm(n), c = 2 * a - 1, study = study),
            "trt", "y", c("a", "b", "c"), study = "study")
  }
  # set_ipd() warns that the covariates are collinear.
  dat <- suppressWarnings(combine_data(ipd = list(make("A", 20, "S1"),
                                                  make("B", 15, "S2"))))
  err <- expect_error(compare_populations(dat, method = "mahalanobis"),
                      "singular")
  expect_match(conditionMessage(err), "'a'", fixed = TRUE)
  expect_match(conditionMessage(err), "'c'", fixed = TRUE)
  expect_match(conditionMessage(err), "`covariates`", fixed = TRUE)
  expect_no_match(conditionMessage(err), "'b'", fixed = TRUE)
  expect_silent(compare_populations(dat, method = "mahalanobis",
                                    covariates = c("a", "b")))
})

test_that("energy distance: hand computation with unequal case weights", {
  x1 <- c(0.1, 0.5, -0.2, 0.3, 0.9, -0.4, 1.2, -0.7)
  z1 <- c(1, 0, 2, 1, -1, 0.5, 0, 1)
  ipd <- set_ipd(data.frame(trt = "A", y = rep(0:1, 4), x = x1, x2 = z1),
                 "trt", "y", c("x", "x2"))
  agd <- set_agd(data.frame(trt = "B", n = c(30, 70), r = c(10, 30),
                            x_mean = c(-0.2, 0.9), x_sd = 1,
                            x2_mean = c(0.5, 0), x2_sd = c(1, 2)),
                 "trt", outcome_n = "n", outcome_r = "r",
                 cov_means = c("x_mean", "x2_mean"),
                 cov_sds = c("x_sd", "x2_sd"))
  dat <- add_integration(combine_data(ipd, agd), n_int = 64, verbose = FALSE,
                         x = distr(qnorm, mean = x_mean, sd = x_sd),
                         x2 = distr(qnorm, mean = x2_mean, sd = x2_sd))
  long <- unnest_integration(dat)
  cw <- ifelse(long$.agd_row == 1, 0.3, 0.7)
  pts <- cbind(long$x, long$x2)
  # The declared mixture of the two rows standardizes the points.
  mu <- rbind(c(-0.2, 0.5), c(0.9, 0))
  s2 <- rbind(c(1, 1), c(1, 4))
  m <- colSums(mu * c(0.3, 0.7))
  v <- colSums((s2 + sweep(mu, 2, m)^2) * c(0.3, 0.7))
  sd <- unname(sqrt((7 * apply(cbind(x1, z1), 2, var) + 99 * v) / 106))

  z <- rbind(sweep(cbind(x1, z1), 2, sd, "/"), sweep(pts, 2, sd, "/"))
  D <- as.matrix(dist(z))
  p <- rep(1 / 8, 8)
  q <- cw / 64
  i1 <- 1:8
  i2 <- 8 + seq_along(cw)
  between <- sum(outer(p, q) * D[i1, i2])
  within1 <- sum(outer(p, p) * D[i1, i1])
  within2 <- sum(outer(q, q) * D[i2, i2])
  hand <- (2 * between - within1 - within2) / (2 * between)

  res <- compare_populations(dat, method = "energy")
  expect_equal(res$energy, hand, tolerance = 1e-12)
  expect_equal(unname(attr(res, "pooled_sd")), sd, tolerance = 1e-12)
})

test_that("energy distance: symmetric, between 0 and 1, invariant to splitting", {
  a <- .pop_ipd("A", c(0.1, 0.5, -0.2, 0.3, 0.9, -0.4), study = "S1")
  b <- .pop_ipd("B", c(0.4, 1.1, 0.8, -0.1, 1.5), study = "S2")
  ab <- compare_populations(combine_data(ipd = list(a, b)), method = "energy")
  ba <- compare_populations(combine_data(ipd = list(b, a)), method = "energy")
  expect_equal(ab$energy, ba$energy, tolerance = 1e-12)

  h <- c(ab$energy,
         compare_populations(.pop_correlated(c(0.8, -0.8, 0.3)),
                             method = "energy")$energy)
  far <- combine_data(ipd = list(a, .pop_ipd("B", c(10, 10.3, 10.6, 11),
                                             study = "S2")))
  h <- c(h, compare_populations(far, method = "energy")$energy)
  expect_true(all(h > 0 & h < 1))
  # Far apart samples come close to 1.
  expect_gt(h[length(h)], 0.9)

  x1 <- c(0.1, 0.5, -0.2, 0.3, 0.9, -0.4, 1.2, -0.7)
  one <- .pop_integrate(combine_data(.pop_ipd("A", x1), .pop_agd(100, 0.4)))
  split <- .pop_integrate(combine_data(.pop_ipd("A", x1),
                                       .pop_agd(c(50, 50), c(0.4, 0.4))))
  expect_equal(compare_populations(split, method = "energy")$energy,
               compare_populations(one, method = "energy")$energy,
               tolerance = 1e-12)
})

test_that("SMD: one row per pair and covariate, the L2 norm is the Euclidean distance", {
  set.seed(2026)
  x <- list(rnorm(12), rnorm(9, 0.5), rnorm(10, -0.3, 2))
  z <- list(rbinom(12, 1, 0.3), rbinom(9, 1, 0.6), rbinom(10, 1, 0.5))
  dat <- combine_data(ipd = lapply(1:3, function(k) {
    .pop_ipd(LETTERS[k], x[[k]], x2 = z[[k]], study = paste0("S", k))
  }))
  res <- compare_populations(dat, method = "smd")
  expect_s3_class(res, "mlumr_population_comparison")
  expect_identical(names(res), c("study1", "type1", "study2", "type2",
                                 "covariate", "smd", "n1", "n2"))
  expect_identical(nrow(res), 6L)
  expect_identical(res$covariate, rep(c("x", "x2"), 3))
  expect_identical(res$study1, rep(c("S1", "S1", "S2"), each = 2))
  expect_equal(res$n2, rep(c(9, 10, 10), each = 2))

  # By hand: study1 minus study2 over the SD pooled over all three studies.
  sd_z <- sqrt((11 * var(z[[1]]) + 8 * var(z[[2]]) + 9 * var(z[[3]])) / 28)
  expect_equal(res$smd[res$study1 == "S2" & res$covariate == "x2"],
               (mean(z[[2]]) - mean(z[[3]])) / sd_z, tolerance = 1e-12)

  eu <- compare_populations(dat, method = "euclidean")
  l2 <- tapply(res$smd^2, paste(res$study1, res$study2), function(s) sqrt(sum(s)))
  expect_equal(as.vector(l2[paste(eu$study1, eu$study2)]), eu$distance,
               tolerance = 1e-14)

  top <- attr(res, "max_abs_smd")
  expect_identical(names(top), c("study1", "study2", "covariate",
                                 "max_abs_smd"))
  pair <- paste(res$study1, res$study2)
  expect_equal(top$max_abs_smd,
               as.vector(tapply(abs(res$smd), pair, max)[paste(top$study1,
                                                               top$study2)]),
               tolerance = 1e-14)
  expect_identical(top$covariate, vapply(split(res, pair), function(d) {
    d$covariate[which.max(abs(d$smd))]
  }, "")[paste(top$study1, top$study2)], ignore_attr = TRUE)

  # Swapping the pair flips the sign.
  swapped <- combine_data(ipd = lapply(c(2, 1), function(k) {
    .pop_ipd(LETTERS[k], x[[k]], x2 = z[[k]], study = paste0("S", k))
  }))
  first <- combine_data(ipd = lapply(1:2, function(k) {
    .pop_ipd(LETTERS[k], x[[k]], x2 = z[[k]], study = paste0("S", k))
  }))
  expect_equal(compare_populations(swapped, method = "smd")$smd,
               -compare_populations(first, method = "smd")$smd,
               tolerance = 1e-14)

  expect_output(print(res), "Largest absolute SMD")
  expect_output(print(res), "study1 minus study2")
  expect_s3_class(plot(res), "ggplot")
  for (m in c("mahalanobis", "energy")) {
    expect_output(print(compare_populations(dat, method = m)), "Standardizing")
    expect_s3_class(plot(compare_populations(dat, method = m)), "ggplot")
  }
})

test_that("c-statistic matches a double loop over the pairs of rows", {
  x1 <- c(0.1, 0.5, -0.2, 0.3, 0.9, -0.4)
  x2 <- c(0.4, 1.1, 0.8, -0.1)
  a <- .pop_ipd("A", x1, study = "S1")
  b <- .pop_ipd("B", x2, study = "S2")
  res <- compare_populations(combine_data(ipd = list(a, b)))
  expect_equal(res$c_statistic, .pop_hand_c(.pop_hand_eta(x1, x2)),
               tolerance = 1e-12)
  expect_gt(res$c_statistic, 0.5)
  expect_lt(res$c_statistic, 1)
  # Swapping the pair gives the same value.
  expect_equal(compare_populations(combine_data(ipd = list(b, a)))$c_statistic,
               res$c_statistic, tolerance = 1e-12)
  # Doubling every weight of one study changes nothing.
  dup <- compare_populations(combine_data(ipd = list(
    .pop_ipd("A", rep(x1, 2), study = "S1"), b
  )))
  expect_equal(dup$c_statistic, res$c_statistic, tolerance = 1e-12)

  # An aggregate study of two rows of unequal weight.
  x0 <- c(0.1, 0.5, -0.2, 0.3, 0.9, -0.4, 1.2, -0.7)
  sub <- .pop_integrate(combine_data(.pop_ipd("A", x0),
                                     .pop_agd(c(30, 70), c(-0.2, 0.9))))
  long <- unnest_integration(sub)
  cw <- ifelse(long$.agd_row == 1, 30, 70) / 32
  expect_equal(compare_populations(sub)$c_statistic,
               .pop_hand_c(.pop_hand_eta(x0, long$x, c2 = cw), c2 = cw),
               tolerance = 1e-12)

  # A binary covariate only: the predictors take two values, with ties
  # across the studies.
  b1 <- c(0, 1, 1, 0, 1, 0, 0, 1)
  b2 <- c(1, 1, 0, 1, 1, 1, 0, 1, 1)
  ties <- combine_data(ipd = list(
    .pop_ipd("A", seq_along(b1), x2 = b1, study = "S1"),
    .pop_ipd("B", seq_along(b2), x2 = b2, study = "S2")
  ))
  e <- .pop_hand_eta(b1, b2)
  expect_length(unique(c(e$eta1, e$eta2)), 2L)
  expect_equal(compare_populations(ties, covariates = "x2")$c_statistic,
               .pop_hand_c(e), tolerance = 1e-12)
})

# Data of the second shape (helper-network-fixtures.R): S1 and S2
# patient-level, S3 aggregate with three subgroups of unequal size, S4
# aggregate with one row. `s3` and `s4` are the aggregate rows, so that a test
# can split them across rows and arms; `...` goes to add_integration().
.pop_net <- function(s3 = .net_agd_frame("C", "S3", c(-0.6, 0.4, 0.9),
                                         c(0.2, 0.7, 0.4), n = c(20, 30, 70),
                                         r = c(10, 15, 35)),
                     s4 = .net_agd_frame("B", "S4", 0.1, 0.5, n = 80, r = 30),
                     ...) {
  # combine_data() says that the arms of a study enter as single-arm evidence.
  dat <- suppressMessages(combine_data(
    ipd = list(.net_ipd("A", "S1", 30), .net_ipd("B", "S2", 20, shift = 0.3)),
    agd = list(.net_agd(s3), .net_agd(s4))
  ))
  .net_integrate(dat, x1 = distr(qnorm, mean = x1_mean, sd = x1_sd),
                 x2 = distr(qbern, prob = x2_mean), ...)
}

# An aggregate study by hand: its stored points, each standing for its row's
# patients over n_int (`c`); and the moments of the mixture of its rows, each
# row with its declared means (x1 normal, x2 Bernoulli), declared SDs and the
# correlation of its own points.
.pop_net_study <- function(dat, study) {
  agd <- dat$agd$data
  rows <- which(agd$.study == study)
  n_int <- dim(dat$integration_points)[2]
  a <- agd$.n[rows] / sum(agd$.n[rows])
  x <- do.call(rbind, lapply(rows, function(r) dat$integration_points[r, , ]))
  mu <- cbind(agd$x1_mean[rows], agd$x2_mean[rows])
  m <- colSums(mu * a)
  S <- Reduce(`+`, lapply(seq_along(rows), function(k) {
    s <- c(agd$x1_sd[rows[k]], sqrt(mu[k, 2] * (1 - mu[k, 2])))
    r <- cor(dat$integration_points[rows[k], , ])
    a[k] * (r * outer(s, s) + tcrossprod(mu[k, ] - m))
  }))
  list(x = x, c = rep(agd$.n[rows] / n_int, each = n_int), mean = m, cov = S)
}

test_that("second shape: each aggregate study enters through its own points", {
  dat <- .pop_net()
  ipd <- dat$ipd$data
  s1 <- as.matrix(ipd[ipd$.study == "S1", c("x1", "x2")])
  s2 <- as.matrix(ipd[ipd$.study == "S2", c("x1", "x2")])
  s3 <- .pop_net_study(dat, "S3")
  s4 <- .pop_net_study(dat, "S4")
  # Pooled with n - 1 from the studies table: 30, 20, 120 and 80 patients.
  S <- (29 * cov(s1) + 19 * cov(s2) + 119 * s3$cov + 79 * s4$cov) / 246
  sd <- sqrt(diag(S))

  eu <- compare_populations(dat, method = "euclidean")
  expect_identical(paste(eu$study1, eu$study2),
                   c("S1 S2", "S1 S3", "S1 S4", "S2 S3", "S2 S4", "S3 S4"))
  expect_identical(eu$type1, c("ipd", "ipd", "ipd", "ipd", "ipd", "agd"))
  expect_identical(eu$type2, c("ipd", "agd", "agd", "agd", "agd", "agd"))
  expect_equal(eu$n1, c(30, 30, 30, 20, 20, 120))
  expect_equal(eu$n2, c(20, 120, 80, 120, 80, 80))
  expect_equal(unname(attr(eu, "pooled_sd")), unname(sd), tolerance = 1e-12)
  expect_equal(eu$distance[6], sqrt(sum(((s3$mean - s4$mean) / sd)^2)),
               tolerance = 1e-12)

  smd <- compare_populations(dat, method = "smd")
  expect_equal(smd$smd[smd$study1 == "S1" & smd$study2 == "S3"],
               unname((colMeans(s1) - s3$mean) / sd), tolerance = 1e-12)
  expect_equal(smd$smd[smd$study1 == "S2" & smd$study2 == "S4"],
               unname((colMeans(s2) - s4$mean) / sd), tolerance = 1e-12)

  ma <- compare_populations(dat, method = "mahalanobis")
  expect_equal(ma$distance[6], sqrt(mahalanobis(s3$mean, s4$mean, S)),
               tolerance = 1e-10)
  ps <- compare_populations(dat)
  expect_equal(ps$ess_percent[6],
               .pop_hand_ess(s3$x, s4$x, c1 = s3$c, c2 = s4$c),
               tolerance = 1e-7)

  en <- compare_populations(dat, method = "energy")
  expect_true(all(en$energy > 0 & en$energy < 1))
  for (res in list(eu, smd, ma, ps, en)) {
    expect_output(print(res), "S3")
    expect_s3_class(plot(res), "ggplot")
  }
  expect_output(print(ps), "integration points")
})

test_that("second shape: a study's own specification moves only that study", {
  base <- .pop_net()
  # S4's own x1 margin, shifted by 2: its points move and keep their spread,
  # so the pooled SD and covariance stay as they are. The moment check
  # rightly sees that the points no longer match the declared mean.
  expect_warning(
    shifted <- .pop_net(by_study = list(
      S4 = list(x1 = distr(qnorm, mean = x1_mean + 2, sd = x1_sd))
    )),
    "x1 \\(AgD row 4\\)"
  )
  expect_identical(shifted$integration_points[1:3, , ],
                   base$integration_points[1:3, , ])
  expect_equal(shifted$integration_points[4, , "x1"],
               base$integration_points[4, , "x1"] + 2, tolerance = 1e-12)

  measure <- c(propensity = "ess_percent", euclidean = "distance",
               mahalanobis = "distance", energy = "energy")
  for (m in names(measure)) {
    a <- compare_populations(base, method = m)[[measure[[m]]]]
    b <- compare_populations(shifted, method = m)[[measure[[m]]]]
    # Pairs S1-S4, S2-S4 and S3-S4 are the last of each group of the order.
    touched <- c(FALSE, FALSE, TRUE, FALSE, TRUE, TRUE)
    expect_equal(b[!touched], a[!touched], tolerance = 1e-10, info = m)
    expect_true(all(abs(b[touched] - a[touched]) > 1e-3), info = m)
  }

  # The SMD of x1 against S4 moves by exactly 2 / pooled SD, x2 not at all.
  a <- compare_populations(base, method = "smd")
  b <- compare_populations(shifted, method = "smd")
  sd_x1 <- attr(a, "pooled_sd")[["x1"]]
  x1 <- a$covariate == "x1" & a$study2 == "S4"
  expect_equal(b$smd[x1], a$smd[x1] - 2 / sd_x1, tolerance = 1e-10)
  expect_equal(b$smd[!x1], a$smd[!x1], tolerance = 1e-10)
})

test_that("second shape: splitting a study across rows or arms changes nothing", {
  base <- .pop_net()
  # S3's subgroups (20, 30 and 70 patients) split across arms C and A,
  # unevenly, with the second subgroup in arm C only; S4 split into arms B
  # and C of 60 and 20 patients with the same summaries. Every row's points
  # depend only on its summaries, so the study's points are the same mixture.
  s3 <- .net_agd_frame(c("C", "C", "C", "A", "A"), "S3",
                       c(-0.6, 0.4, 0.9, -0.6, 0.9),
                       c(0.2, 0.7, 0.4, 0.2, 0.4),
                       n = c(5, 30, 60, 15, 10), r = c(2, 15, 30, 8, 5))
  s4 <- .net_agd_frame(c("B", "C"), "S4", 0.1, 0.5, n = c(60, 20),
                       r = c(20, 10))
  split <- .pop_net(s3, s4)
  expect_identical(split$studies$n_arms, c(1L, 1L, 2L, 2L))
  expect_identical(split$studies$n, base$studies$n)

  measure <- c(propensity = "ess_percent", euclidean = "distance",
               mahalanobis = "distance", energy = "energy", smd = "smd")
  for (m in names(measure)) {
    a <- compare_populations(base, method = m)
    b <- compare_populations(split, method = m)
    expect_equal(b[[measure[[m]]]], a[[measure[[m]]]], tolerance = 1e-10,
                 info = m)
    expect_equal(b$n2, a$n2, info = m)
  }
})

test_that("second shape: reconstructed survival arms weigh their pseudo-patients", {
  ipd_df <- data.frame(trt = "A", time = c(2, 3, 5, 7, 8, 11),
                       status = c(1, 0, 1, 1, 0, 1),
                       x = c(0.1, 0.5, -0.2, 0.3, 0.9, -0.4), study = "S9")
  # Study S1: arm a1 of three pseudo-patients and arm a2 of one.
  agd_df <- data.frame(trt = c("B", "B", "B", "C"), time = c(3, 6, 4, 9),
                       status = c(1, 0, 1, 1), x_mean = c(0.2, 0.2, 0.2, 0.6),
                       x_sd = 1, study = "S1",
                       arm = c("a1", "a1", "a1", "a2"))
  dat <- suppressMessages(combine_data(
    set_ipd(ipd_df, "trt", covariates = "x", family = "survival",
            time = "time", status = "status", study = "study"),
    set_agd_surv(agd_df, "trt", time = "time", status = "status",
                 cov_means = "x_mean", cov_sds = "x_sd", study = "study",
                 arm = "arm")
  ))
  dat <- add_integration(dat, n_int = 32, verbose = FALSE,
                         x = distr(qnorm, mean = x_mean, sd = x_sd))
  # The declared mixture of arm a1 (3 pseudo-patients, mean 0.2) and arm a2
  # (1, mean 0.6), both of SD 1.
  m <- 0.75 * 0.2 + 0.25 * 0.6
  v <- 1 + 0.75 * (0.2 - m)^2 + 0.25 * (0.6 - m)^2
  # Pooled with the studies table's 6 patients and 4 pseudo-patients.
  pooled <- sqrt((5 * var(ipd_df$x) + 3 * v) / 8)
  res <- compare_populations(dat, method = "euclidean")
  expect_equal(res$n2, 4)
  expect_equal(res$distance, abs(mean(ipd_df$x) - m) / pooled,
               tolerance = 1e-9)
})

# A patient-level study with marker prevalence exactly 0.5 and an aggregate
# study that declares 0.5, with age N(60, 10) and correlation 0.4.
.pop_marker <- function() {
  set.seed(2026)
  n <- 200
  ipd_df <- data.frame(trt = "A", y = rbinom(n, 1, 0.4),
                       age = rnorm(n, 60, 10), marker = rep(0:1, n / 2))
  agd_df <- data.frame(trt = "B", n = 200, r = 80, age_mean = 60,
                       age_sd = 10, marker_mean = 0.5)
  list(ipd_df = ipd_df, agd_df = agd_df,
       ipd = set_ipd(ipd_df, "trt", "y", c("age", "marker")),
       agd = set_agd(agd_df, "trt", outcome_n = "n", outcome_r = "r",
                     cov_means = c("age_mean", "marker_mean"),
                     cov_sds = c("age_sd", NA)))
}

.pop_marker_integrate <- function(dat, n_int, construction = "ranked") {
  # add_integration() warns that 16 points are few for two covariates.
  suppressWarnings(add_integration(
    dat, n_int = n_int, verbose = FALSE, construction = construction,
    cor = matrix(c(1, 0.4, 0.4, 1), 2),
    cor_adjust = "pearson", cor_margins = list(marker = distr(qbern, prob = 0.5)),
    age = distr(qnorm, mean = age_mean, sd = age_sd),
    marker = distr(qbern, prob = marker_mean)
  ))
}

test_that("SMDs and distances read the declared margins, not the grid", {
  fx <- .pop_marker()
  age <- fx$ipd_df$age
  marker <- fx$ipd_df$marker
  sd_age <- sqrt((199 * var(age) + 199 * 100) / 398)
  sd_marker <- sqrt((199 * var(marker) + 199 * 0.25) / 398)
  prev <- numeric(0)
  for (k in c(16, 64, 256, 1024)) {
    dat <- .pop_marker_integrate(combine_data(fx$ipd, fx$agd), k)
    prev <- c(prev, mean(dat$integration_points[1, , "marker"]))
    smd <- compare_populations(dat, method = "smd")
    # Equal declared and observed prevalence: no difference at any n_int.
    expect_lt(abs(smd$smd[smd$covariate == "marker"]), 1e-12)
    expect_equal(smd$smd[smd$covariate == "age"], (mean(age) - 60) / sd_age,
                 tolerance = 1e-9, info = paste("n_int", k))
    expect_equal(attr(smd, "pooled_sd"), c(age = sd_age, marker = sd_marker),
                 tolerance = 1e-9, info = paste("n_int", k))
    expect_identical(attr(smd, "pooling"), "n - 1")
    expect_equal(compare_populations(dat, method = "euclidean")$distance,
                 abs(mean(age) - 60) / sd_age, tolerance = 1e-9,
                 info = paste("n_int", k))
    expect_output(print(smd), "declared distributions")
  }
  # The ranked points hold the declared prevalence within 1 / (2 n_int);
  # the legacy points miss it on the coarse grids, and the measures above,
  # which read the declared margins, do not move with them.
  expect_true(all(abs(prev - 0.5) <= 0.5 / c(16, 64, 256, 1024) + 1e-12))
  legacy <- vapply(c(16, 64), function(k) {
    dat <- .pop_marker_integrate(combine_data(fx$ipd, fx$agd), k, "legacy")
    expect_lt(abs(compare_populations(dat, method = "smd")$smd[2L]), 1e-12)
    mean(dat$integration_points[1, , "marker"])
  }, numeric(1))
  expect_gt(max(abs(legacy - 0.5)), 0.05)

  # The same on data of the second shape: patient-level S1 against the
  # aggregate S3 that declares the same prevalence.
  ipd1 <- set_ipd(cbind(fx$ipd_df, study = "S1"), "trt", "y",
                  c("age", "marker"), study = "study")
  ipd2 <- set_ipd(cbind(transform(fx$ipd_df, trt = "C"), study = "S2"),
                  "trt", "y", c("age", "marker"), study = "study")
  agd3 <- set_agd(cbind(fx$agd_df, study = "S3"), "trt", outcome_n = "n",
                  outcome_r = "r", cov_means = c("age_mean", "marker_mean"),
                  cov_sds = c("age_sd", NA), study = "study")
  net <- suppressMessages(combine_data(ipd = list(ipd1, ipd2), agd = agd3))
  smd <- compare_populations(.pop_marker_integrate(net, 64), method = "smd")
  one <- smd$study1 == "S1" & smd$study2 == "S3" & smd$covariate == "marker"
  expect_lt(abs(smd$smd[one]), 1e-12)
})

test_that("declared moments: closed forms, row arguments, and none at all", {
  mom <- function(d, row = list()) .distr_moments(d, row, "x", "S9")
  expect_equal(mom(distr(qnorm, mean = 60, sd = 10)), c(60, 10),
               tolerance = 1e-9)
  expect_equal(mom(distr(qbern, prob = 0.3)), c(0.3, sqrt(0.3 * 0.7)),
               tolerance = 1e-12)
  expect_equal(mom(distr(qbern, prob = p), list(p = 0.05)),
               c(0.05, sqrt(0.05 * 0.95)), tolerance = 1e-12)
  expect_equal(mom(distr(qpois, lambda = 3)), c(3, sqrt(3)), tolerance = 1e-9)
  expect_equal(mom(distr(qnbinom, size = 2, mu = 5)), c(5, sqrt(5 + 25 / 2)),
               tolerance = 1e-9)
  expect_equal(mom(distr(qgamma, mean = 4, sd = 1.5)), c(4, 1.5),
               tolerance = 1e-8)
  expect_equal(mom(distr(qlnorm, meanlog = 1, sdlog = 0.5)),
               c(exp(1.125), sqrt((exp(0.25) - 1) * exp(2.25))),
               tolerance = 1e-8)
  # Heavy tails: a skewed lognormal, t on 3 degrees of freedom, and a
  # quantile function without `lower.tail`.
  expect_equal(mom(distr(qlnorm, meanlog = 0, sdlog = 2)),
               c(exp(2), sqrt((exp(4) - 1) * exp(4))), tolerance = 1e-8)
  expect_equal(mom(distr(qt, df = 3)), c(0, sqrt(3)), tolerance = 1e-8)
  plain <- function(p, a) qnorm(p, a, 2)
  expect_equal(mom(distr(plain, a = 1)), c(1, 2), tolerance = 1e-8)
  expect_equal(mom(distr(qbern, prob = 0)), c(0, 0))
  # `lower.tail` counts only as a named formal. A wrapper that accepts `...`
  # and ignores it must not have its lower half read twice; one that passes
  # it on gives the moments of the function it wraps.
  unif <- function(p, lo, hi, ...) lo + (hi - lo) * p
  expect_equal(mom(distr(unif, lo = 40, hi = 80)),
               mom(distr(stats::qunif, min = 40, max = 80)), tolerance = 1e-9)
  expect_equal(mom(distr(unif, lo = 40, hi = 80)), c(60, sqrt(1600 / 12)),
               tolerance = 1e-9)
  passing <- function(p, m, s, ...) stats::qnorm(p, m, s, ...)
  expect_equal(mom(distr(passing, m = 60, s = 10)),
               mom(distr(stats::qnorm, mean = 60, sd = 10)), tolerance = 1e-9)
  pareto <- function(p, a) (1 - p)^(-1 / a)
  expect_equal(mom(distr(pareto, a = 3)), c(1.5, sqrt(0.75)), tolerance = 1e-8)
  # Without a named `lower.tail` the tail stops at the spacing of doubles,
  # too early to tell.
  expect_error(mom(distr(pareto, a = 1.5)), "could not be established")
  # No mean, or no variance.
  expect_error(mom(distr(qcauchy, location = 0, scale = 1)),
               "covariate 'x' in aggregate study 'S9'")
  expect_error(mom(distr(qcauchy)), "has an infinite variance")
  expect_error(mom(distr(qt, df = 2)), "could not be established")

  # The same declarations of a uniform age give the same SMD, 0 against a
  # patient-level study with that distribution.
  age <- stats::qunif((seq_len(200) - 0.5) / 200, 40, 80)
  ipd <- set_ipd(data.frame(trt = "A", y = rep(0:1, 100), age = age),
                 "trt", "y", "age")
  agd <- set_agd(data.frame(trt = "B", n = 200, r = 80, age_mean = 60,
                            age_sd = sqrt(1600 / 12)),
                 "trt", outcome_n = "n", outcome_r = "r",
                 cov_means = "age_mean", cov_sds = "age_sd")
  smd_of <- function(d) {
    dat <- add_integration(combine_data(ipd, agd), n_int = 64,
                           verbose = FALSE, age = d)
    compare_populations(dat, method = "smd")$smd
  }
  smd <- c(smd_of(distr(stats::qunif, min = 40, max = 80)),
           smd_of(distr(unif, lo = 40, hi = 80)))
  expect_lt(max(abs(smd)), 1e-9)

  # A margin without moments stops the one-dimensional measures only.
  x1 <- c(0.1, 0.5, -0.2, 0.3, 0.9, -0.4, 1.2, -0.7)
  # A Cauchy margin has no mean, so the declaration check of
  # add_integration() warns.
  expect_warning(
    dat <- add_integration(
      combine_data(.pop_ipd("A", x1), .pop_agd(100, 0.4)), n_int = 32,
      verbose = FALSE, x = distr(qcauchy, location = x_mean, scale = x_sd)
    ),
    class = "mlumr_integration_declaration"
  )
  expect_error(compare_populations(dat, method = "smd"), "infinite variance")
  expect_true(is.finite(compare_populations(dat)$ess_percent))

  # Data integrated before the specification was stored.
  old <- dat
  old$integration_specs <- NULL
  expect_error(compare_populations(old, method = "euclidean"),
               "Rerun add_integration\\(\\)")
})

test_that("the overlap percentage does not depend on n_int", {
  # The comparator as two disjoint subgroups (marker 0, 50 patients; marker
  # 1, 150), so its points have prevalence exactly 0.75 at every n_int, and
  # the percentage is the same to rounding.
  ipd <- set_ipd(data.frame(trt = "A", y = rep(0:1, 150),
                            high = as.integer(seq_len(300) <= 20)),
                 "trt", "y", "high")
  agd <- set_agd(data.frame(trt = "B", n = c(50, 150), r = c(20, 60),
                            high_mean = c(0, 1)),
                 "trt", outcome_n = "n", outcome_r = "r",
                 cov_means = "high_mean")
  ess <- vapply(c(64, 256, 1024), function(k) {
    dat <- add_integration(combine_data(ipd, agd), n_int = k, verbose = FALSE,
                           high = distr(qbern, prob = high_mean))
    compare_populations(dat)$ess_percent
  }, numeric(1))
  # By hand: the saturated model gives each marker level the score of equal
  # priors; 280 and 20 patients against 50 and 150.
  e <- (c(280, 20) / 300) / (c(280, 20) / 300 + c(50, 150) / 200)
  cm <- c(280, 20, 50, 150)
  o <- c(1 - e, e)
  hand <- 100 * sum(cm * o)^2 / (500 * sum(cm * o^2))
  expect_equal(ess, rep(hand, 3), tolerance = 1e-10)

  # Continuous margins of unequal spread: the percentage settles as the
  # points approach the declared distributions (measured 92.88, 92.54 and
  # 92.46 at 64, 256 and 1024 points).
  set.seed(2026)
  ipd <- set_ipd(data.frame(trt = "A", y = rep(0:1, 150),
                            age = rnorm(300, 55, 8), bmi = rnorm(300, 27, 3)),
                 "trt", "y", c("age", "bmi"))
  agd <- set_agd(data.frame(trt = "B", n = 200, r = 80, age_mean = 62,
                            age_sd = 14, bmi_mean = 28, bmi_sd = 5),
                 "trt", outcome_n = "n", outcome_r = "r",
                 cov_means = c("age_mean", "bmi_mean"),
                 cov_sds = c("age_sd", "bmi_sd"))
  ess <- vapply(c(64, 256, 1024), function(k) {
    dat <- add_integration(combine_data(ipd, agd), n_int = k, verbose = FALSE,
                           age = distr(qnorm, mean = age_mean, sd = age_sd),
                           bmi = distr(qnorm, mean = bmi_mean, sd = bmi_sd))
    compare_populations(dat)$ess_percent
  }, numeric(1))
  expect_lt(abs(ess[[1]] - ess[[3]]), 0.6)
  expect_lt(abs(ess[[2]] - ess[[3]]), 0.15)
})

test_that("an imputation is compared on its own points and declared margins", {
  set.seed(2026)
  y <- rbinom(40, 1, 0.4)
  one_set <- function() data.frame(trt = "A", y = y, x = rnorm(40))
  dat <- add_integration(
    combine_data(set_ipd(imputations(one_set(), one_set()), "trt", "y", "x"),
                 .pop_agd(100, 0.4)),
    n_int = 32, verbose = FALSE, x = distr(qnorm, mean = x_mean, sd = x_sd)
  )
  expect_error(compare_populations(dat),
               "compare_populations() does not take multiply imputed data",
               fixed = TRUE)
  for (k in 1:2) {
    one <- dat$imputations[[k]]
    x <- one$ipd$data$x
    smd <- compare_populations(one, method = "smd")
    expect_equal(smd$smd, (mean(x) - 0.4) / sqrt((39 * var(x) + 99) / 138),
                 tolerance = 1e-9, info = paste("imputation", k))
    pts <- one$integration_points[1, , "x"]
    expect_equal(compare_populations(one)$ess_percent,
                 .pop_hand_ess(x, pts, c2 = rep(100 / 32, 32)),
                 tolerance = 1e-7, info = paste("imputation", k))
  }
})

test_that("a margin declared on upper-tail probabilities has its own moments", {
  mom <- function(d, row = list()) .distr_moments(d, row, "x", "S9")
  expect_equal(mom(distr(stats::qnorm, lower.tail = FALSE)), c(0, 1),
               tolerance = 1e-9)
  # The same distribution read from the other end: the same moments.
  expect_equal(mom(distr(stats::qgamma, shape = 2, rate = 0.5,
                         lower.tail = FALSE)),
               c(4, sqrt(8)), tolerance = 1e-9)
  expect_equal(mom(distr(stats::qlnorm, meanlog = 1, sdlog = 0.5,
                         lower.tail = FALSE)),
               c(exp(1.125), sqrt((exp(0.25) - 1) * exp(2.25))),
               tolerance = 1e-9)
  # Read from the aggregate row, like any other argument.
  expect_equal(mom(distr(stats::qnorm, mean = 2, lower.tail = upper),
                   list(upper = FALSE)), c(2, 1), tolerance = 1e-9)

  # Against patient-level data of the same margin: SMD 0 either way.
  set.seed(2026)
  ipd <- set_ipd(data.frame(trt = "A", y = rep(0:1, 100),
                            x = stats::qgamma((1:200 - 0.5) / 200, 2, 0.5)),
                 "trt", "y", "x")
  agd <- set_agd(data.frame(trt = "B", n = 200, r = 80, x_mean = 4,
                            x_sd = sqrt(8)),
                 "trt", outcome_n = "n", outcome_r = "r",
                 cov_means = "x_mean", cov_sds = "x_sd")
  smd_of <- function(d) {
    dat <- add_integration(combine_data(ipd, agd), n_int = 64,
                           verbose = FALSE, x = d)
    compare_populations(dat, method = "smd")$smd
  }
  expect_equal(smd_of(distr(stats::qgamma, shape = 2, rate = 0.5,
                            lower.tail = FALSE)),
               smd_of(distr(stats::qgamma, shape = 2, rate = 0.5)),
               tolerance = 1e-9)
})

test_that("a heavy tail has its variance when it is finite", {
  mom <- function(d) .distr_moments(d, list(), "x", "S9")
  # Student t: variance df / (df - 2) above 2, however close.
  for (df in c(2.01, 2.1, 2.5, 3, 5, 30)) {
    expect_equal(mom(distr(stats::qt, df = !!df)), c(0, sqrt(df / (df - 2))),
                 tolerance = 1e-9, info = paste("df", df))
  }
  expect_equal(mom(distr(qgent, df = 2.01, location = 1, scale = 2)),
               c(1, 2 * sqrt(2.01 / 0.01)), tolerance = 1e-9)
  # A Pareto quantile function that honors `lower.tail`.
  pareto <- function(p, a, lower.tail = TRUE) {
    (if (lower.tail) 1 - p else p)^(-1 / a)
  }
  for (a in c(2.01, 2.5, 3)) {
    expect_equal(mom(distr(pareto, a = !!a)),
                 c(a / (a - 1), sqrt(a / ((a - 1)^2 * (a - 2)))),
                 tolerance = 1e-9, info = paste("shape", a))
  }

  # Infinite only where the tail index shows it; at the boundary, or for a
  # tail heavier than any power, it could not be established.
  expect_error(mom(distr(stats::qt, df = 1.01)), "has an infinite variance")
  expect_error(mom(distr(stats::qt, df = 1.5)), "has an infinite variance")
  expect_error(mom(distr(pareto, a = 1.5)), "has an infinite variance")
  expect_error(mom(distr(stats::qt, df = 2)), "could not be established")
  expect_error(mom(distr(pareto, a = 2)), "could not be established")
  expect_error(mom(distr(qgent, df = 2)), "could not be established")
  # A lognormal with a large sdlog: the slope is above 1/2 but still falls.
  expect_error(mom(distr(stats::qlnorm, sdlog = 16)),
               "could not be established")
  # The exponential of a t variable: the slope still rises.
  logt <- function(p, df, s, lower.tail = TRUE) {
    exp(s * stats::qt(p, df, lower.tail = lower.tail))
  }
  expect_error(mom(distr(logt, df = 300, s = 0.05)), "could not be established")
  # qlogt() has no finite moment at any finite df, which its quantiles
  # cannot show at a large one; at df = Inf it is the lognormal.
  expect_error(mom(distr(qlogt, df = 5)), "has an infinite variance")
  expect_error(mom(distr(qlogt, df = 1000, scale = 0.02)),
               "has an infinite variance")
  expect_equal(mom(distr(qlogt, df = Inf, scale = 0.5)),
               mom(distr(stats::qlnorm, sdlog = 0.5)), tolerance = 1e-12)
  # df and lower.tail are read as distr() matched them to the formals:
  # positionally, by a partial name, or from a row column.
  lnorm <- mom(distr(stats::qlnorm, 0, 0.5))
  expect_equal(mom(distr(qlogt, Inf, 0, 0.5)), lnorm, tolerance = 1e-12)
  expect_equal(mom(distr(qlogt, d = Inf, scale = 0.5)), lnorm,
               tolerance = 1e-12)
  expect_equal(.distr_moments(distr(qlogt, df = k, scale = 0.5),
                              list(k = Inf), "x", "S9"),
               lnorm, tolerance = 1e-12)
  expect_error(mom(distr(qlogt, 5, 0, 0.5)), "has an infinite variance")
  expect_error(.distr_moments(distr(qlogt, df = k), list(k = 5), "x", "S9"),
               "has an infinite variance")
  expect_equal(mom(distr(stats::qnorm, 0, 1, FALSE)), c(0, 1),
               tolerance = 1e-9)
  # Without df, qlogt() itself stops: no variance is claimed infinite.
  expect_error(mom(distr(qlogt, location = 0, scale = 1)),
               "could not be established")

  # A margin with no spread has its value and SD 0.
  expect_equal(mom(distr(stats::qunif, min = 3.5, max = 3.5)), c(3.5, 0))
})

test_that("count rows enter the overlap with their patients", {
  x1 <- c(0.1, 0.5, -0.2, 0.3, 0.9, -0.4, 1.2, -0.7)
  count_data <- function(family, E, weights = "exposure") {
    ipd <- set_ipd(data.frame(trt = "A", y = c(0, 2, 1, 0, 3, 1, 0, 2),
                              x = x1, t = 1),
                   "trt", "y", "x", family = family, exposure = "t")
    agd <- set_agd(data.frame(trt = "B", r = c(10, 30), n = c(50, 150),
                              E = E, x_mean = c(-0.2, 0.9), x_sd = 1),
                   "trt", family = family, outcome_r = "r", outcome_n = "n",
                   outcome_E = "E", cov_means = "x_mean", cov_sds = "x_sd",
                   rate_row_weights = weights)
    .pop_integrate(combine_data(ipd, agd))
  }
  # Exposure shares 3/4 and 1/4, patient shares 1/4 and 3/4.
  dat <- count_data("poisson", c(300, 100))
  long <- unnest_integration(dat)
  cw <- ifelse(long$.agd_row == 1, 50, 150) / 32
  res <- compare_populations(dat)
  expect_equal(res$ess_percent, .pop_hand_ess(x1, long$x, c2 = cw),
               tolerance = 1e-9)
  expect_equal(res$c_statistic,
               .pop_hand_c(.pop_hand_eta(x1, long$x, c2 = cw), c2 = cw),
               tolerance = 1e-12)
  expect_identical(res$n2, 200)
  expect_length(attr(res, "no_patient_shares"), 0L)
  # The moments keep the exposure shares of the comparator population.
  m <- 0.75 * -0.2 + 0.25 * 0.9
  v <- 1 + 0.75 * (-0.2 - m)^2 + 0.25 * (0.9 - m)^2
  expect_equal(compare_populations(dat, method = "smd")$smd,
               (mean(x1) - m) / sqrt((7 * var(x1) + 199 * v) / 206),
               tolerance = 1e-9)

  # Negative binomial rows always give outcome_n, and enter the same way.
  expect_equal(compare_populations(count_data("negbinomial", c(300, 100))),
               res, ignore_attr = TRUE, tolerance = 1e-12)
  # Exposure in proportion to patients: the shares agree either way.
  prop <- compare_populations(count_data("negbinomial", c(100, 300)))
  expect_equal(prop$ess_percent, res$ess_percent, tolerance = 1e-9)

  # Rows weighted by their patients ("patients", the default): the moments
  # take the patient shares, and the overlap is as before.
  pat <- count_data("poisson", c(300, 100), "patients")
  expect_equal(compare_populations(pat), res, ignore_attr = TRUE,
               tolerance = 1e-12)
  m <- 0.25 * -0.2 + 0.75 * 0.9
  v <- 1 + 0.25 * (-0.2 - m)^2 + 0.75 * (0.9 - m)^2
  expect_equal(compare_populations(pat, method = "smd")$smd,
               (mean(x1) - m) / sqrt((7 * var(x1) + 199 * v) / 206),
               tolerance = 1e-9)
})

test_that("an integer-valued margin declared on the upper tail keeps its moments", {
  mom <- function(d, row = list()) .distr_moments(d, row, "x", "S9")
  # The upper tail is the same distribution, which add_integration() draws
  # on the lower tail.
  pairs <- list(
    list(distr(qbern, prob = 0.3), distr(qbern, prob = 0.3, lower.tail = FALSE)),
    list(distr(qbinom, size = 10, prob = 0.3),
         distr(qbinom, size = 10, prob = 0.3, lower.tail = FALSE)),
    list(distr(qpois, lambda = 3), distr(qpois, lambda = 3, lower.tail = FALSE)),
    list(distr(qnbinom, size = 2, mu = 5),
         distr(qnbinom, size = 2, mu = 5, lower.tail = FALSE))
  )
  truth <- list(c(0.3, sqrt(0.21)), c(3, sqrt(2.1)), c(3, sqrt(3)),
                c(5, sqrt(5 + 25 / 2)))
  for (i in seq_along(pairs)) {
    expect_equal(mom(pairs[[i]][[2L]]), mom(pairs[[i]][[1L]]),
                 tolerance = 1e-12, info = paste("margin", i))
    expect_equal(mom(pairs[[i]][[2L]]), truth[[i]], tolerance = 1e-9,
                 info = paste("margin", i))
  }
  # Read from the aggregate row, like any other argument.
  expect_equal(mom(distr(qbern, prob = 0.3, lower.tail = upper),
                   list(upper = FALSE)), c(0.3, sqrt(0.21)), tolerance = 1e-12)

  # Through compare_populations(): the same SMDs either way.
  x1 <- c(0, 1, 0, 0, 1, 0, 1, 0)
  ipd <- set_ipd(data.frame(trt = "A", y = rep(0:1, 4), b = x1, k = 0:7),
                 "trt", "y", c("b", "k"))
  agd <- set_agd(data.frame(trt = "B", n = 100, r = 40, b_mean = 0.3,
                            k_mean = 3, k_sd = sqrt(3)),
                 "trt", outcome_n = "n", outcome_r = "r",
                 cov_means = c("b_mean", "k_mean"), cov_sds = c(NA, "k_sd"))
  smd_of <- function(upper) {
    dat <- add_integration(
      combine_data(ipd, agd), n_int = 64, verbose = FALSE,
      b = distr(qbern, prob = b_mean, lower.tail = !upper),
      k = distr(qpois, lambda = k_mean, lower.tail = !upper)
    )
    compare_populations(dat, method = "smd")$smd
  }
  expect_equal(smd_of(TRUE), smd_of(FALSE), tolerance = 1e-12)

  # A continuous margin keeps its own reading of both tails.
  d <- distr(stats::qgamma, 2, 0.5, lower.tail = FALSE)
  m <- .continuous_moments(d, list(), function(u) eval_distr(d, u, list()))
  expect_identical(mom(d), c(m[[1L]], sqrt(m[[2L]])))
  expect_error(mom(distr(qlogt, 5, 0, 0.5, FALSE)), "has an infinite variance")
})

test_that("a quantile function whose lower.tail defaults to FALSE", {
  mom <- function(d, row = list()) .distr_moments(d, row, "x", "S9")
  # The distribution is the same as the ordinary one; add_integration()
  # draws it with lower.tail = TRUE.
  upper <- function(p, mean = 0, sd = 1, lower.tail = FALSE) {
    stats::qnorm(p, mean, sd, lower.tail = lower.tail)
  }
  expect_identical(mom(distr(upper)), mom(distr(stats::qnorm)))
  expect_equal(mom(distr(upper)), c(0, 1), tolerance = 1e-12)
  expect_identical(mom(distr(upper, lower.tail = TRUE)),
                   mom(distr(stats::qnorm)))
  counts <- function(p, lambda, lower.tail = FALSE) {
    stats::qpois(p, lambda, lower.tail = lower.tail)
  }
  expect_equal(mom(distr(counts, lambda = 3)), c(3, sqrt(3)),
               tolerance = 1e-9)
  expect_identical(mom(distr(counts, lambda = 3, lower.tail = TRUE)),
                   mom(distr(counts, lambda = 3)))

  # Through compare_populations(): the same SMD as stats::qnorm().
  set.seed(2026)
  ipd <- set_ipd(data.frame(trt = "A", y = rep(0:1, 20), x = rnorm(40, 1)),
                 "trt", "y", "x")
  agd <- set_agd(data.frame(trt = "B", n = 100, r = 40, x_mean = 0, x_sd = 1),
                 "trt", outcome_n = "n", outcome_r = "r",
                 cov_means = "x_mean", cov_sds = "x_sd")
  smd_of <- function(d) {
    dat <- add_integration(combine_data(ipd, agd), n_int = 64,
                           verbose = FALSE, x = d)
    compare_populations(dat, method = "smd")$smd
  }
  expect_identical(smd_of(distr(upper, mean = x_mean, sd = x_sd)),
                   smd_of(distr(stats::qnorm, mean = x_mean, sd = x_sd)))
})

test_that("separated pairs of studies give one warning per call", {
  x <- seq(-1, 1, length.out = 20)
  studies <- function(at) {
    combine_data(ipd = lapply(seq_along(at), function(k) {
      .pop_ipd(LETTERS[k], x + at[k], study = paste0("S", k))
    }))
  }
  warned <- function(dat) {
    out <- character(0)
    withCallingHandlers(res <- compare_populations(dat), warning = function(w) {
      out <<- c(out, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
    list(res = res, warnings = out)
  }
  far <- warned(studies(c(0, 10, 20, 30, 30)))
  expect_identical(sum(far$res$ess_percent == 0), 9L)
  expect_length(far$warnings, 1L)
  expect_match(far$warnings, "9 of the 10 pairs of studies", fixed = TRUE)
  expect_match(far$warnings, paste("'S1' and 'S2', 'S1' and 'S3', 'S1' and",
                                   "'S4', 'S1' and 'S5', 'S2' and 'S3', and 4",
                                   "more."), fixed = TRUE)
  one <- warned(studies(c(0, 10)))
  expect_length(one$warnings, 1L)
  expect_match(one$warnings, "^Studies 'S1' and 'S2' are completely separated")
  expect_length(warned(studies(c(0, 0.1, 0.2)))$warnings, 0L)
})

test_that("two populations under one study label have tiles of their own", {
  x <- seq(-1, 1, length.out = 20)
  agd <- set_agd(data.frame(trt = "B", study = "S", n = 40, r = 20, x_mean = 1,
                            x_sd = 1),
                 "trt", outcome_n = "n", outcome_r = "r", cov_means = "x_mean",
                 cov_sds = "x_sd", study = "study")
  dat <- suppressWarnings(combine_data(.pop_ipd("A", x, study = "S"), agd))
  res <- compare_populations(.pop_integrate(dat), method = "euclidean")
  tiles <- ggplot2::ggplot_build(plot(res))$data[[1L]]
  expect_identical(nrow(unique(tiles[c("x", "y")])), 4L)
  expect_identical(levels(plot(res)$data$study1), c("S (IPD)", "S (AgD)"))
})

test_that("a rare declared prevalence keeps its moments", {
  mom <- function(d, row = list()) .distr_moments(d, row, "x", "S9")
  # Below the probability at which a support without a known law is cut.
  p <- 1e-13
  expect_equal(mom(distr(qbern, prob = p)), c(p, sqrt(p)), tolerance = 1e-12)
  expect_equal(mom(distr(stats::qpois, lambda = p)), c(p, sqrt(p)),
               tolerance = 1e-12)
  expect_equal(mom(distr(stats::qbinom, size = 3, prob = p)),
               c(3 * p, sqrt(3 * p)), tolerance = 1e-12)
  # Each law's own moments, the parameters read from the row and by position.
  row <- list(a = 0.3, s = 4)
  expect_equal(mom(distr(stats::qbinom, s, a), row), c(1.2, sqrt(0.84)))
  expect_equal(mom(distr(stats::qgeom, a, lower.tail = FALSE), row),
               c(0.7 / 0.3, sqrt(0.7) / 0.3))
  expect_equal(mom(distr(stats::qnbinom, size = s, prob = a), row),
               c(4 * 0.7 / 0.3, sqrt(4 * 0.7) / 0.3))
  expect_equal(mom(distr(stats::qnbinom, size = s, mu = a), row),
               c(0.3, sqrt(0.3 + 0.09 / 4)))
  dat <- add_integration(
    combine_data(.pop_ipd("A", rep(0:1, c(30, 10))),
                 set_agd(data.frame(trt = "B", n = 50, r = 20, x_mean = p),
                         "trt", outcome_n = "n", outcome_r = "r",
                         cov_means = "x_mean", cov_types = "binary")),
    n_int = 32, verbose = FALSE, x = distr(qbern, prob = x_mean)
  )
  smd <- compare_populations(dat, method = "smd")
  sd_a <- stats::sd(rep(0:1, c(30, 10)))
  expect_equal(smd$smd, (0.25 - p) / sqrt((39 * sd_a^2 + 49 * p) / 88),
               tolerance = 1e-10)
})
