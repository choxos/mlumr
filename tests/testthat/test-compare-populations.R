# compare_populations(): overlap effective sample size and standardized
# Euclidean distance between the covariate distributions of pairs of studies.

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

# Overlap ESS percentage by hand, from a logistic regression fitted with glm()
# on the stacked rows with case weights.
.pop_hand_ess <- function(x1, x2, c1 = rep(1, NROW(x1)), c2 = rep(1, NROW(x2))) {
  x <- rbind(as.matrix(x1), as.matrix(x2))
  y <- rep(c(1, 0), c(NROW(x1), NROW(x2)))
  cw <- c(c1, c2)
  fit <- suppressWarnings(glm(y ~ x, family = quasibinomial(), weights = cw,
                              control = glm.control(epsilon = 1e-12,
                                                    maxit = 100)))
  ps <- plogis(predict(fit, type = "link") - log(sum(c1)) + log(sum(c2)))
  w <- ifelse(y == 1, 1 - ps, ps)
  100 * sum(cw * w)^2 / sum(cw * w^2) / sum(cw)
}

test_that("both measures match a hand computation for two IPD studies", {
  x1 <- c(0.1, 0.5, -0.2, 0.3, 0.9, -0.4)
  x2 <- c(0.4, 1.1, 0.8, -0.1)
  dat <- combine_data(ipd = list(.pop_ipd("A", x1, study = "S1"),
                                 .pop_ipd("B", x2, study = "S2")))

  # The logistic fit computed with the binomial family directly.
  y <- rep(c(1, 0), c(6, 4))
  xx <- c(x1, x2)
  fit <- glm(y ~ xx, family = binomial())
  ps <- plogis(predict(fit, type = "link") - log(6) + log(4))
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
  expect_equal(res$rows1, 6)
  expect_equal(res$rows2, 4)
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
  # One aggregate row: every point weighs 1 and the total is n_int.
  expect_equal(res$rows2, 32)
  expect_equal(res$ess_percent, .pop_hand_ess(x1, pts), tolerance = 1e-7)

  eu <- compare_populations(dat, method = "euclidean")
  # Pooled with the sample size of the studies table (100), not the 32 points.
  pooled <- sqrt((7 * var(x1) + 99 * var(pts)) / 106)
  expect_equal(eu$distance, abs(mean(x1) - mean(pts)) / pooled,
               tolerance = 1e-12)
})

test_that("identical populations give 100 percent and distance 0", {
  x <- c(0.1, 0.5, -0.2, 0.3, 0.9, -0.4)
  dat <- combine_data(ipd = list(.pop_ipd("A", x, study = "S1"),
                                 .pop_ipd("B", x, study = "S2")))
  expect_equal(compare_populations(dat)$ess_percent, 100, tolerance = 1e-8)
  expect_equal(compare_populations(dat, method = "euclidean")$distance, 0)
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

test_that("the equal-size shift removes the dependence of the score on size", {
  x1 <- c(0.1, 0.5, -0.2, 0.3, 0.9, -0.4)
  x2 <- c(0.4, 1.1, 0.8, -0.1)
  pair <- function(a, b) {
    combine_data(ipd = list(.pop_ipd("A", a, study = "S1"),
                            .pop_ipd("B", b, study = "S2")))
  }
  base <- compare_populations(pair(x1, x2))$ess_percent

  # Duplicating every row of both studies changes nothing.
  expect_equal(compare_populations(pair(rep(x1, 2), rep(x2, 2)))$ess_percent,
               base, tolerance = 1e-8)

  # Duplicating the rows of one study only is not an exact invariance. The
  # shift by the row totals leaves every propensity score where it was (the
  # fitted intercept moves by log 2 and the shift moves it back), but the ESS
  # is a ratio of weighted sums in which that study now counts twice, so the
  # percentage moves a little. What holds exactly is that the duplicated data
  # give the percentage of the original scores with that study's rows counted
  # twice, which is what the hand computation with case weight 2 gives.
  dup <- compare_populations(pair(rep(x1, 2), x2))$ess_percent
  expect_equal(dup, .pop_hand_ess(x1, x2, c1 = rep(2, 6)), tolerance = 1e-7)
  expect_false(isTRUE(all.equal(dup, base, tolerance = 1e-10)))
  expect_equal(dup, base, tolerance = 0.05)
})

test_that("case weights: unit weights for IPD and one row, invariance to splitting", {
  x1 <- c(0.1, 0.5, -0.2, 0.3, 0.9, -0.4, 1.2, -0.7)
  one <- .pop_integrate(combine_data(.pop_ipd("A", x1), .pop_agd(100, 0.4)))
  split <- .pop_integrate(combine_data(.pop_ipd("A", x1),
                                       .pop_agd(c(50, 50), c(0.4, 0.4))))
  r1 <- compare_populations(one)
  r2 <- compare_populations(split)
  expect_equal(r1$rows1, 8)
  # A study's points total n_int whatever the number of rows.
  expect_equal(r2$rows2, 32)
  expect_equal(r2$ess_percent, r1$ess_percent, tolerance = 1e-8)
  expect_equal(compare_populations(split, method = "euclidean")$distance,
               compare_populations(one, method = "euclidean")$distance,
               tolerance = 1e-12)

  # Two different subgroups: the points of each row weigh its share of the
  # study's sample size, and multiplying every size by the same factor
  # changes nothing.
  sub <- .pop_integrate(combine_data(.pop_ipd("A", x1),
                                     .pop_agd(c(30, 70), c(-0.2, 0.9))))
  sub2 <- .pop_integrate(combine_data(.pop_ipd("A", x1),
                                      .pop_agd(c(60, 140), c(-0.2, 0.9))))
  long <- unnest_integration(sub)
  cw <- ifelse(long$.agd_row == 1, 0.3, 0.7)
  res <- compare_populations(sub)
  expect_equal(res$rows2, 32)
  expect_equal(res$ess_percent, .pop_hand_ess(x1, long$x, c2 = cw),
               tolerance = 1e-7)
  expect_equal(compare_populations(sub2)$ess_percent, res$ess_percent,
               tolerance = 1e-8)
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
  expect_equal(res$rows1, c(4, 4, 4))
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
  expect_error(compare_populations(network), "add_integration")

  constant <- suppressWarnings(combine_data(ipd = list(
    .pop_ipd("A", c(0.1, 0.5, -0.2), x2 = c(1, 1, 1), study = "S1"),
    .pop_ipd("B", c(0.4, 1.1, 0.8), x2 = c(1, 1, 1), study = "S2")
  )))
  expect_error(compare_populations(constant, method = "euclidean"),
               "'x2'")
  expect_silent(compare_populations(constant, method = "euclidean",
                                    covariates = "x"))

  expect_error(compare_populations(classic, method = "mahalanobis"))
  expect_error(compare_populations(list(ipd = 1)), "combine_data")
})

test_that("two covariates, one binary, are sliced from the integration grid", {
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
               .pop_hand_ess(cbind(x1, b1), cbind(pts$x, pts$x2)),
               tolerance = 1e-7)

  only_b <- compare_populations(dat, method = "euclidean", covariates = "x2")
  pooled <- sqrt((7 * var(b1) + 99 * var(pts$x2)) / 106)
  expect_equal(only_b$distance, abs(mean(b1) - mean(pts$x2)) / pooled,
               tolerance = 1e-12)
})

test_that("count rows are weighted by exposure and pooled by their row total", {
  x1 <- c(0.1, 0.5, -0.2, 0.3, 0.9, -0.4, 1.2, -0.7)
  ipd <- set_ipd(data.frame(trt = "A", y = c(0, 2, 1, 0, 3, 1, 0, 2), x = x1,
                            t = 1),
                 "trt", "y", "x", family = "poisson", exposure = "t")
  agd <- set_agd(data.frame(trt = "B", r = c(10, 30), E = c(20, 60),
                            x_mean = c(-0.2, 0.9), x_sd = 1),
                 "trt", family = "poisson", outcome_r = "r",
                 outcome_E = "E", cov_means = "x_mean", cov_sds = "x_sd")
  dat <- .pop_integrate(combine_data(ipd, agd))
  long <- unnest_integration(dat)
  cw <- ifelse(long$.agd_row == 1, 0.25, 0.75)

  res <- compare_populations(dat)
  expect_equal(res$rows2, 32)
  expect_equal(res$ess_percent, .pop_hand_ess(x1, long$x, c2 = cw),
               tolerance = 1e-7)

  # No sample size for count rows: the study is pooled with its row total.
  m <- sum(cw * long$x) / 32
  v <- sum(cw * (long$x - m)^2) / 31
  pooled <- sqrt((7 * var(x1) + 31 * v) / 38)
  expect_equal(compare_populations(dat, method = "euclidean")$distance,
               abs(mean(x1) - m) / pooled, tolerance = 1e-12)
})
