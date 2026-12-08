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

# Linear predictors of the same logistic regression, split by study.
.pop_hand_eta <- function(x1, x2, c1 = rep(1, NROW(x1)), c2 = rep(1, NROW(x2))) {
  x <- rbind(as.matrix(x1), as.matrix(x2))
  y <- rep(c(1, 0), c(NROW(x1), NROW(x2)))
  fit <- suppressWarnings(glm(y ~ x, family = quasibinomial(),
                              weights = c(c1, c2),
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
  res <- compare_populations(dat)
  expect_equal(res$ess_percent, 100, tolerance = 1e-8)
  # Every predictor of a row of S1 has its tie in S2: exactly one half.
  expect_identical(res$c_statistic, 0.5)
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
  m <- colSums(pts * cw) / 64
  v <- colSums(cw * sweep(pts, 2, m)^2) / 63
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
                                 "covariate", "smd", "rows1", "rows2"))
  expect_identical(nrow(res), 6L)
  expect_identical(res$covariate, rep(c("x", "x2"), 3))
  expect_identical(res$study1, rep(c("S1", "S1", "S2"), each = 2))
  expect_equal(res$rows2, rep(c(9, 10, 10), each = 2))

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
  cw <- ifelse(long$.agd_row == 1, 0.3, 0.7)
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

# An aggregate study by hand from its stored points: the points of each of
# its rows weighted by the row's share of the study's sample size, so they
# total n_int; mean, and covariance dividing by n_int - 1.
.pop_net_study <- function(dat, study) {
  agd <- dat$agd$data
  rows <- which(agd$.study == study)
  n_int <- dim(dat$integration_points)[2]
  x <- do.call(rbind, lapply(rows, function(r) dat$integration_points[r, , ]))
  w <- rep(agd$.n[rows] / sum(agd$.n[rows]), each = n_int)
  m <- colSums(x * w) / n_int
  dev <- sweep(x, 2, m)
  list(x = x, w = w, mean = m, cov = crossprod(dev * w, dev) / (n_int - 1))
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
  expect_equal(eu$rows1, c(30, 30, 30, 20, 20, 64))
  expect_equal(eu$rows2, c(20, 64, 64, 64, 64, 64))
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
               .pop_hand_ess(s3$x, s4$x, c1 = s3$w, c2 = s4$w),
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
    expect_equal(b$rows2, a$rows2, info = m)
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
  pts <- c(dat$integration_points[1, , "x"], dat$integration_points[2, , "x"])
  w <- rep(c(0.75, 0.25), each = 32)
  m <- sum(w * pts) / 32
  v <- sum(w * (pts - m)^2) / 31
  # Pooled with the studies table's 6 patients and 4 pseudo-patients.
  pooled <- sqrt((5 * var(ipd_df$x) + 3 * v) / 8)
  res <- compare_populations(dat, method = "euclidean")
  expect_equal(res$rows2, 32)
  expect_equal(res$distance, abs(mean(ipd_df$x) - m) / pooled,
               tolerance = 1e-12)
})
