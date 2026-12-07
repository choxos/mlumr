# qgent() and qlogt(): quantile functions of the location-scale Student t and
# of its exponential, for distr() in add_integration().

p_grid <- c(0.001, 0.01, 0.1, 0.25, 0.5, 0.75, 0.9, 0.99, 0.999)

test_that("qgent() is a location and scale shift of qt()", {
  for (df in c(1, 3, 7.5, 30)) {
    expect_identical(qgent(p_grid, df), stats::qt(p_grid, df), info = df)
    expect_equal(qgent(p_grid, df, location = 60, scale = 8),
                 60 + 8 * stats::qt(p_grid, df), info = df)
    expect_equal(qgent(p_grid, df, 60, 8, lower.tail = FALSE),
                 60 + 8 * stats::qt(p_grid, df, lower.tail = FALSE), info = df)
    expect_equal(qgent(log(p_grid), df, 60, 8, log.p = TRUE),
                 qgent(p_grid, df, 60, 8), info = df)
  }
  # The normal limit.
  expect_equal(qgent(p_grid, Inf, 60, 8), stats::qnorm(p_grid, 60, 8))
  # The median is the location.
  expect_identical(qgent(0.5, 4, 60, 8), 60)
})

test_that("qlogt() is the exponential of qgent()", {
  for (df in c(1, 3, 30)) {
    expect_equal(qlogt(p_grid, df, location = log(25), scale = 0.2),
                 exp(log(25) + 0.2 * stats::qt(p_grid, df)), info = df)
    expect_equal(qlogt(p_grid, df, 1, 0.5), exp(qgent(p_grid, df, 1, 0.5)),
                 info = df)
    expect_equal(qlogt(p_grid, df, 1, 0.5, lower.tail = FALSE),
                 exp(qgent(p_grid, df, 1, 0.5, lower.tail = FALSE)),
                 info = df)
  }
  expect_equal(qlogt(0.5, 4, log(25), 0.2), 25)
  expect_true(all(qlogt(p_grid, 2, -3, 2) > 0))
})

test_that("both are increasing in p and reach the limits of the support", {
  p <- seq(0, 1, by = 0.01)
  expect_true(all(diff(qgent(p, 3, 60, 8)) > 0))
  expect_true(all(diff(qlogt(p, 3, 0, 1)) > 0))
  expect_identical(qgent(c(0, 1), 3, 60, 8), c(-Inf, Inf))
  expect_identical(qlogt(c(0, 1), 3, 0, 1), c(0, Inf))
  expect_identical(qgent(c(0, 1), 3, 60, 8, lower.tail = FALSE), c(Inf, -Inf))
  # Outside [0, 1] gives NaN with the warning qt() gives.
  expect_warning(out <- qgent(1.5, 3), "NaN")
  expect_true(is.nan(out))
})

test_that("parameters are vectorized as distr() passes them", {
  # One aggregate row: a vector of probabilities, one value per parameter.
  u <- (1:16 - 0.5) / 16
  expect_equal(qgent(u, 5, 60, 8), 60 + 8 * stats::qt(u, 5))
  # Parameters given per element recycle with p, as in stats.
  loc <- c(55, 60, 65)
  sc <- c(6, 8, 10)
  dfs <- c(3, 5, 9)
  expect_equal(qgent(c(0.1, 0.5, 0.9), dfs, loc, sc),
               loc + sc * stats::qt(c(0.1, 0.5, 0.9), dfs))
  expect_equal(qlogt(c(0.1, 0.5, 0.9), dfs, log(loc), 0.1),
               exp(log(loc) + 0.1 * stats::qt(c(0.1, 0.5, 0.9), dfs)))
  # Through distr(), row by row, with positional and named arguments.
  rows <- data.frame(m = c(55, 65), s = c(6, 10))
  d_pos <- distr(qgent, 5, m, s)
  d_named <- distr(qgent, df = 5, location = m, scale = s)
  d_log <- distr(qlogt, df = 5, location = log(m), scale = 0.1)
  for (j in 1:2) {
    row <- as.list(rows[j, ])
    expect_equal(mlumr:::eval_distr(d_pos, u, row),
                 rows$m[j] + rows$s[j] * stats::qt(u, 5), info = j)
    expect_equal(mlumr:::eval_distr(d_named, u, row),
                 mlumr:::eval_distr(d_pos, u, row), info = j)
    expect_equal(mlumr:::eval_distr(d_log, u, row),
                 exp(log(rows$m[j]) + 0.1 * stats::qt(u, 5)), info = j)
  }
})

test_that("qgent() also takes the mean and SD of the distribution", {
  df <- 6
  expect_equal(qgent(p_grid, df, mean = 60, sd = 8),
               qgent(p_grid, df, location = 60, scale = 8 * sqrt((df - 2) / df)))
  # The moments are those requested.
  x <- withr::with_seed(2026, qgent(stats::runif(4e5), df, mean = 60, sd = 8))
  expect_equal(mean(x), 60, tolerance = 0.005)
  expect_equal(stats::sd(x), 8, tolerance = 0.02)
  expect_error(qgent(0.5, df, mean = 60), "needs both")
  expect_error(qgent(0.5, df, sd = 8), "needs both")
  expect_error(qgent(0.5, 2, mean = 60, sd = 8), "`df` above 2")
  expect_error(qgent(0.5, df, mean = 60, sd = 0), "`sd` must be finite")
  expect_error(qgent(0.5, df, mean = NA, sd = 8), "`mean` must be finite")
  # Infinite degrees of freedom give the normal with that mean and SD, also
  # when only some elements of `df` are infinite.
  expect_equal(qgent(p_grid, Inf, mean = 60, sd = 8),
               stats::qnorm(p_grid, 60, 8))
  expect_equal(qgent(c(0.1, 0.9, 0.9), c(Inf, 6, Inf), mean = 60, sd = 8),
               c(stats::qnorm(0.1, 60, 8),
                 qgent(0.9, 6, 60, 8 * sqrt(4 / 6)),
                 stats::qnorm(0.9, 60, 8)))
  # Lengths are checked as given, before `sd` and `df` are combined.
  expect_error(qgent(0.9, c(3, 4, 5, 6), mean = 60, sd = c(8, 10)),
               "`mean`, `sd` and `df` must be the same length")
  expect_error(qgent(0.9, c(3, 4, 5, 6), mean = c(60, 62), sd = 8),
               "`mean`, `sd` and `df` must be the same length")
  dfs <- c(3, 5, 9)
  expect_equal(qgent(0.9, dfs, mean = c(55, 60, 65), sd = c(6, 8, 10)),
               qgent(0.9, dfs, c(55, 60, 65),
                     c(6, 8, 10) * sqrt((dfs - 2) / dfs)))
})

test_that("invalid parameters are refused by name", {
  expect_error(qgent(0.5), "`df` is required")
  expect_error(qlogt(0.5), "`df` is required")
  for (f in list(qgent, qlogt)) {
    expect_error(f(0.5, 0), "`df` must be")
    expect_error(f(0.5, -1), "`df` must be")
    expect_error(f(0.5, NA), "`df` must be")
    expect_error(f(0.5, "3"), "`df` must be")
    expect_error(f(0.5, 3, scale = 0), "`scale` must be")
    expect_error(f(0.5, 3, scale = -2), "`scale` must be")
    expect_error(f(0.5, 3, scale = NA), "`scale` must be")
    expect_error(f(0.5, 3, scale = Inf), "`scale` must be")
    expect_error(f(0.5, 3, location = Inf), "`location` must be")
    expect_error(f(0.5, 3, location = NA), "`location` must be")
    expect_error(f(0.5, 3, location = "a"), "`location` must be")
    expect_error(f(0.5, 3, location = c(1, 2), scale = c(1, 2, 3)),
                 "same length")
  }
  expect_error(qgent(0.5, 3, locaton = 1), "unused argument.*locaton")
  expect_error(qlogt(0.5, 3, locaton = 1), "unused argument")
})

test_that("add_integration() draws covariates from each", {
  withr::local_seed(2026)
  ipd <- set_ipd(data.frame(trt = "A", y = stats::rbinom(60, 1, 0.4),
                            age = stats::rnorm(60, 60, 8),
                            crp = stats::rlnorm(60, log(5), 0.5)),
                 "trt", "y", c("age", "crp"))
  agd <- set_agd(data.frame(trt = "B", n = 100, r = 40, age_mean = 62,
                            age_sd = 9, crp_mean = 6, crp_sd = 3),
                 "trt", outcome_n = "n", outcome_r = "r",
                 cov_means = c("age_mean", "crp_mean"),
                 cov_sds = c("age_sd", "crp_sd"))
  dat <- suppressWarnings(add_integration(
    combine_data(ipd, agd), n_int = 256, verbose = FALSE,
    age = distr(qgent, df = 5, mean = age_mean, sd = age_sd),
    crp = distr(qlogt, df = 5, location = log(crp_mean), scale = 0.5)
  ))
  age <- dat$integration_points[1, , "age"]
  crp <- dat$integration_points[1, , "crp"]
  expect_true(all(is.finite(age)) && all(is.finite(crp)))
  expect_true(all(crp > 0))
  # The points are quantiles of the declared margins at well-spread
  # probabilities.
  u_age <- stats::pt((age - 62) / (9 * sqrt(3 / 5)), 5)
  u_crp <- stats::pt((log(crp) - log(6)) / 0.5, 5)
  expect_equal(mean(u_age), 0.5, tolerance = 0.02)
  expect_equal(mean(u_crp), 0.5, tolerance = 0.02)
  expect_equal(mean(age), 62, tolerance = 0.01)
  expect_equal(stats::median(crp), 6, tolerance = 0.05)
  types <- mlumr:::get_distribution_type(
    age = distr(qgent, df = 5, mean = 62, sd = 9),
    crp = distr(qlogt, df = 5, location = 1, scale = 0.5)
  )
  expect_identical(unname(types), c("continuous", "continuous"))
})
