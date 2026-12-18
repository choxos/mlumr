# The association of a nominal group with the other covariates in the
# patient-level data: the statistics, their null distributions, the Holm
# adjustment, and the warnings of add_integration() and check_integration().

test_that("a small source gives the exact statistic and p value by hand", {
  # Levels 0, 0, 1, 1, 2, 2 and a binary covariate 1, 1, 0, 0, 1, 0: k = (2,
  # 0, 1), b = (2, 2, 2), f = 1/2, so T = sum (k - 1)^2 / (2 / 4) = 4. The 20
  # arrangements of three 1s: the 12 with counts (2, 1, 0) in some order give
  # T = 4 and the 8 with (1, 1, 1) give 0, so p = 12 / 20. Cramer's V is
  # sqrt(4 / (6 * 1)).
  g <- c(0, 0, 1, 1, 2, 2)
  x <- c(1, 1, 0, 0, 1, 0)
  r <- mlumr:::.independence_pair(g, x, rep("s", 6), "discrete", 2026, 99)
  expect_equal(r$statistic, 4, tolerance = 1e-12)
  expect_identical(r$null, "exact")
  expect_equal(r$p_value, 12 / 20, tolerance = 1e-12)
  expect_equal(r$effect, sqrt(4 / 6), tolerance = 1e-12)
  expect_equal(unname(r$means), c(1, 0, 0.5))
})

test_that("the statistic does not depend on level labels or source order", {
  g <- c(0, 0, 1, 1, 2, 2, 0, 1, 2, 2, 1, 0)
  x <- c(1, 1, 0, 0, 1, 0, 1, 0, 0, 1, 1, 1)
  src <- rep(c("S1", "S2"), each = 6)
  base <- mlumr:::.independence_pair(g, x, src, "discrete", 2026, 99)
  expect_identical(base$null, "exact")
  relabeled <- mlumr:::.independence_pair(c(2, 0, 1)[g + 1], x, src,
                                          "discrete", 2026, 99)
  o <- c(7:12, 1:6)
  reordered <- mlumr:::.independence_pair(g[o], x[o], src[o], "discrete",
                                          2026, 99)
  for (r in list(relabeled, reordered)) {
    expect_equal(r$statistic, base$statistic, tolerance = 1e-12)
    expect_equal(r$p_value, base$p_value, tolerance = 1e-12)
  }
  # By permutation too: the draws do not depend on the labels, and the
  # sources are taken in the order of their labels.
  set.seed(1)
  gl <- sample(0:2, 300, TRUE)
  xl <- stats::rbinom(300, 1, 0.5)
  sl <- rep(c("A", "B"), each = 150)
  p1 <- mlumr:::.independence_pair(gl, xl, sl, "discrete", 7, 199)
  p2 <- mlumr:::.independence_pair(c(1, 2, 0)[gl + 1], xl, sl, "discrete", 7,
                                   199)
  p3 <- mlumr:::.independence_pair(gl[c(151:300, 1:150)], xl[c(151:300, 1:150)],
                                   sl[c(151:300, 1:150)], "discrete", 7, 199)
  expect_identical(p1$null, "permutation")
  expect_identical(p2$p_value, p1$p_value)
  expect_identical(p3$p_value, p1$p_value)
})

test_that("the covariate is permuted within each source", {
  # Within each source the covariate does not depend on the level; between
  # sources both differ, so pooled they look associated.
  g <- c(rep(0:1, 20), rep(1:2, 20))
  x <- c(rep(c(1, 1, 1, 1, 0), 8), rep(c(0, 0, 0, 0, 1), 8))
  src <- rep(c("S1", "S2"), each = 40)
  r <- mlumr:::.independence_pair(g, x, src, "discrete", 2026, 999)
  expect_identical(r$null, "permutation")
  expect_gt(r$p_value, 0.5)
  pooled <- mlumr:::.independence_pair(g, x, rep("all", 80), "discrete", 2026,
                                       999)
  expect_lt(pooled$p_value, 0.01)
})

test_that("the permutation p value carries the plus-one correction", {
  g <- rep(0:2, each = 100)
  x <- rep(c(0, 1, 1), each = 100)
  r <- mlumr:::.independence_pair(g, x, rep("s", 300), "discrete", 2026, 99)
  expect_identical(r$null, "permutation")
  expect_identical(r$p_value, 1 / 100)
})

test_that("a continuous covariate is read by the Kruskal and Wallis statistic", {
  set.seed(3)
  g <- rep(0:2, each = 30)
  x <- stats::rnorm(90) + 0.3 * g
  x[5] <- x[6]
  r <- mlumr:::.independence_pair(g, x, rep("s", 90), "continuous", 2026, 199)
  expect_equal(r$statistic,
               unname(stats::kruskal.test(x, factor(g))$statistic),
               tolerance = 1e-10)
  expect_equal(r$effect, r$statistic / 89, tolerance = 1e-12)
  expect_equal(unname(r$means), as.vector(tapply(x, g, mean)))
})

test_that("uninformative sources are left out and named", {
  g <- c(0, 1, 2, 0, 1, 2, 0, 0, 0)
  x <- c(1, 0, 1, 1, 1, 1, 0, 1, 0)
  src <- rep(c("S1", "S2", "S3"), each = 3)
  r <- mlumr:::.independence_pair(g, x, src, "discrete", 2026, 99)
  expect_identical(r$left_out, c("S2 (the covariate is constant)",
                                 "S3 (one level of the group)"))
  expect_identical(r$n, 3L)
  none <- mlumr:::.independence_pair(g[4:9], x[4:9], src[4:9], "discrete",
                                     2026, 99)
  expect_true(is.na(none$p_value))
})

test_that("the p values are adjusted by Holm's method over the pairs", {
  set.seed(5)
  n <- 240
  code <- sample(0:2, n, TRUE)
  ipd <- data.frame(x1 = stats::rbinom(n, 1, c(0.3, 0.5, 0.7)[code + 1]),
                    x2 = stats::rbinom(n, 1, 0.5),
                    x3 = stats::rbinom(n, 1, c(0.45, 0.5, 0.55)[code + 1]),
                    g2 = as.integer(code == 1), g3 = as.integer(code == 2))
  groups <- list(g = list(name = "g", indicators = c("g2", "g3"),
                          ordered = FALSE, reference = "first",
                          reference_label = "reference"))
  tab <- mlumr:::.nominal_association(
    ipd, groups, c("x1", "x2", "x3", "g2", "g3"),
    c(x1 = "discrete", x2 = "discrete", x3 = "discrete", g = "discrete"),
    2026, 999
  )
  p <- tab$p_value
  o <- order(p)
  holm <- numeric(3)
  holm[o] <- pmin(1, cummax(p[o] * (3:1)))
  expect_equal(tab$p_adjusted, holm, tolerance = 1e-15)
  expect_s3_class(tab, "mlumr_nominal_independence")
  expect_identical(tab$covariate, c("x1", "x2", "x3"))
})

test_that("the permutations leave the session's random numbers alone", {
  g <- rep(0:2, each = 50)
  x <- rep(c(0, 1), 75)
  set.seed(11)
  first <- stats::runif(1)
  set.seed(11)
  r1 <- mlumr:::.independence_pair(g, x, rep("s", 150), "discrete", 2026, 99)
  second <- stats::runif(1)
  expect_identical(first, second)
  r2 <- mlumr:::.independence_pair(g, x, rep("s", 150), "discrete", 2026, 99)
  expect_identical(r1$p_value, r2$p_value)
})

# Patients with an association of `x` with the nominal group (and `w`
# without one), and one aggregate row.
.ni_data <- function(shift = 0.8) {
  withr::local_seed(2026)
  n <- 400
  code <- sample(0:2, n, TRUE)
  ipd <- data.frame(trt = "A", y = stats::rbinom(n, 1, 0.4),
                    x = stats::rnorm(n) + shift * code,
                    w = stats::rnorm(n),
                    g2 = as.integer(code == 1), g3 = as.integer(code == 2))
  agd <- data.frame(trt = "B", n = 200, r = 80, x_mean = 0, x_sd = 1,
                    w_mean = 0, w_sd = 1, g2_mean = 0.3, g3_mean = 0.3)
  combine_data(set_ipd(ipd, "trt", "y", c("x", "w", "g2", "g3")),
               set_agd(agd, "trt", outcome_n = "n", outcome_r = "r",
                       cov_means = c("x_mean", "w_mean", "g2_mean", "g3_mean"),
                       cov_sds = c("x_sd", "w_sd", NA, NA)))
}

.ni_integrate <- function(dat, ...) {
  add_integration(dat, n_int = 128L, verbose = FALSE,
                  x = distr(qnorm, mean = x_mean, sd = x_sd),
                  w = distr(qnorm, mean = w_mean, sd = w_sd),
                  g = categorical(g2 = g2_mean, g3 = g3_mean, ordered = FALSE),
                  ...)
}

test_that("add_integration() warns on a clear association, never refuses", {
  expect_warning(dat <- .ni_integrate(.ni_data()),
                 paste0("`g` and `x`: epsilon squared .*; mean by level of `g`: ",
                        "reference"),
                 class = "mlumr_nominal_association")
  tab <- dat$integration_specs$independence
  expect_identical(tab$covariate, c("x", "w"))
  expect_lte(tab$p_adjusted[[1]], 0.01)
  expect_gt(tab$p_adjusted[[2]], 0.01)
  expect_identical(nominal_independence(dat)$p_value, tab$p_value)
  # Without an association: no warning, and the message gives the effect.
  msgs <- character()
  expect_no_warning(withCallingHandlers(
    add_integration(.ni_data(0), n_int = 128L,
                    x = distr(qnorm, mean = x_mean, sd = x_sd),
                    w = distr(qnorm, mean = w_mean, sd = w_sd),
                    g = categorical(g2 = g2_mean, g3 = g3_mean,
                                    ordered = FALSE)),
    message = function(m) {
      msgs <<- c(msgs, conditionMessage(m))
      invokeRestart("muffleMessage")
    }
  ), class = "mlumr_nominal_association")
  expect_true(any(grepl("set aside \\(strongest association in the patient-level data: `", msgs)))
  # An ordered group is not tested: it carries its association.
  ord <- suppressWarnings(add_integration(
    .ni_data(), n_int = 128L, verbose = FALSE,
    x = distr(qnorm, mean = x_mean, sd = x_sd),
    w = distr(qnorm, mean = w_mean, sd = w_sd),
    g = categorical(g2 = g2_mean, g3 = g3_mean)
  ))
  expect_null(ord$integration_specs$independence)
  expect_null(nominal_independence(ord))
})

test_that("check_integration() and compare_populations() read the table", {
  dat <- suppressWarnings(.ni_integrate(.ni_data()))
  expect_warning(
    ci <- check_integration(dat, x = distr(qnorm, mean = x_mean, sd = x_sd),
                            w = distr(qnorm, mean = w_mean, sd = w_sd),
                            g = categorical(g2 = g2_mean, g3 = g3_mean,
                                            ordered = FALSE),
                            verbose = FALSE),
    class = "mlumr_nominal_association"
  )
  expect_identical(ci$nominal_independence$p_value,
                   dat$integration_specs$independence$p_value)
  cp <- compare_populations(dat)
  expect_identical(attr(cp, "nominal_independence"),
                   dat$integration_specs$independence)
  expect_output(print(cp), "g ~ x: epsilon squared")
  expect_output(print(nominal_independence(dat)), "Holm")
})
