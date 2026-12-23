test_that("set_ipd validates inputs", {
  df <- data.frame(trt = "A", outcome = c(0, 1, 1, 0), x1 = rnorm(4))

  ipd <- set_ipd(df, treatment = "trt", outcome = "outcome",
                 covariates = "x1")
  expect_s3_class(ipd, "mlumr_ipd")
  expect_equal(ipd$n, 4)
  expect_equal(ipd$n_events, 2)
  expect_equal(ipd$family, "binomial")

  # Missing column
  expect_error(set_ipd(df, "trt", "outcome", "nonexistent"), "Missing columns")

  # Non-binary outcome
  df_bad <- data.frame(trt = "A", outcome = c(0, 1, 2, 3), x1 = rnorm(4))
  expect_error(set_ipd(df_bad, "trt", "outcome", "x1"), "binary")
})


test_that("set_ipd rejects unsafe binomial outcome encodings", {
  df_factor <- data.frame(trt = "A", outcome = factor(c(0, 1, 1, 0)),
                          x1 = rnorm(4))
  expect_error(
    set_ipd(df_factor, "trt", "outcome", "x1"),
    "numeric or logical"
  )

  df_logical <- data.frame(trt = "A", outcome = c(TRUE, FALSE),
                           x1 = c(0, 1))
  ipd <- set_ipd(df_logical, "trt", "outcome", "x1")
  expect_equal(ipd$data$.outcome, c(1L, 0L))
})


test_that("set_ipd requires covariate names that are text and unique", {
  df <- data.frame(trt = "A", outcome = c(0, 1), x1 = c(0, 1))

  expect_identical(set_ipd(df, "trt", "outcome")$covariates, character(0))
  expect_identical(set_ipd(df, "trt", "outcome"),
                   set_ipd(df, "trt", "outcome", character(0)))
  expect_error(set_ipd(df, "trt", "outcome", 3), "character vector")
  expect_error(
    set_ipd(df, "trt", "outcome", c("x1", "x1")),
    "Duplicate covariates"
  )
})


test_that("set_ipd refuses missing treatment rows rather than dropping them", {
  df <- data.frame(trt = c("A", NA, "A"), outcome = c(0, 1, 1),
                   x1 = c(0, 1, 1))
  expect_error(
    set_ipd(df, "trt", "outcome", "x1"),
    "column 'trt' has no label in row(s) 2.", fixed = TRUE
  )
})


test_that("set_ipd warns on zero-variation covariates after filtering", {
  df <- data.frame(trt = "A", outcome = c(0, 1, 0, 1), x1 = c(1, 1, 1, 1))

  expect_warning(
    ipd <- set_ipd(df, "trt", "outcome", "x1"),
    "zero empirical variation"
  )
  expect_s3_class(ipd, "mlumr_ipd")
})


test_that("set_ipd does not warn on varying covariates", {
  df <- data.frame(trt = "A", outcome = c(0, 1, 0, 1), x1 = c(0, 1, 0, 1))

  expect_warning(
    ipd <- set_ipd(df, "trt", "outcome", "x1"),
    NA
  )
  expect_s3_class(ipd, "mlumr_ipd")
})


test_that("set_ipd warns on highly collinear covariates", {
  x <- c(1, 2, 3, 4, 5, 6, 7, 8)
  df <- data.frame(trt = "A", outcome = c(0, 1, 0, 1, 0, 1, 0, 1),
                   x1 = x,
                   x2 = 2 * x + c(0.01, -0.01, 0.01, -0.01,
                                  0.01, -0.01, 0.01, -0.01))

  expect_warning(
    ipd <- set_ipd(df, "trt", "outcome", covariates = c("x1", "x2")),
    "collinear"
  )
  expect_s3_class(ipd, "mlumr_ipd")
})


test_that("set_ipd does not warn on moderately correlated covariates", {
  df <- data.frame(trt = "A", outcome = c(0, 1, 0, 1, 0, 1, 0, 1),
                   x1 = c(1, 2, 3, 4, 5, 6, 7, 8),
                   x2 = c(2, 1, 4, 3, 6, 5, 8, 7))

  expect_warning(
    set_ipd(df, "trt", "outcome", covariates = c("x1", "x2")),
    NA
  )
})


test_that("set_ipd errors when no complete rows remain", {
  df <- data.frame(trt = "A", outcome = c(NA_real_, NA_real_),
                   x1 = c(NA_real_, NA_real_))

  expect_error(
    suppressWarnings(set_ipd(df, "trt", "outcome", "x1", family = "normal")),
    "No complete IPD rows remain"
  )
})


test_that("set_agd validates inputs", {
  df <- data.frame(trt = "B", n_total = 200, n_events = 60, x1_mean = 0.3)

  agd <- set_agd(df, treatment = "trt", outcome_n = "n_total",
                 outcome_r = "n_events", cov_means = "x1_mean")
  expect_s3_class(agd, "mlumr_agd")
  expect_equal(agd$covariates, "x1")
  expect_equal(agd$family, "binomial")

  # Missing columns
  expect_error(
    set_agd(df, "trt", outcome_n = "n_total", outcome_r = "missing_col",
            cov_means = "x1_mean"),
    "Missing columns"
  )
})


test_that("set_agd rejects non-integer aggregate counts", {
  df_n <- data.frame(trt = "B", n_total = 200.5, n_events = 60,
                     x1_mean = 0.3)
  expect_error(
    set_agd(df_n, "trt", outcome_n = "n_total", outcome_r = "n_events",
            cov_means = "x1_mean"),
    "integer sample sizes"
  )

  df_r <- data.frame(trt = "B", n_total = 200, n_events = 60.5,
                     x1_mean = 0.3)
  expect_error(
    set_agd(df_r, "trt", outcome_n = "n_total", outcome_r = "n_events",
            cov_means = "x1_mean"),
    "integer counts"
  )

  df_p <- data.frame(trt = "B", n_events = 60.5, pyears = 100,
                     x1_mean = 0.3)
  expect_error(
    set_agd(df_p, "trt", family = "poisson", outcome_r = "n_events",
            outcome_E = "pyears", cov_means = "x1_mean"),
    "integer counts"
  )
})


test_that("set_agd takes no covariate summaries, or names of them", {
  df <- data.frame(trt = "B", n_total = 200, n_events = 60, x1_mean = 0.3)
  agd <- function(...) {
    set_agd(df, "trt", outcome_n = "n_total", outcome_r = "n_events", ...)
  }

  expect_identical(agd()$covariates, character(0))
  expect_identical(agd(), agd(cov_means = character(0)))
  expect_error(agd(cov_means = 4), "character vector")
  expect_error(agd(cov_sds = "x1_sd"), "same length as `cov_means`")
  expect_error(agd(subgroup = "x1_mean", subgroup_table = "x1_mean"),
               "`cov_means` names none")
})


test_that("combine_data validates and combines", {
  ipd_df <- data.frame(trt = "A", outcome = c(0, 1, 1, 0),
                       x1 = c(1, 0, 1, 0))
  agd_df <- data.frame(trt = "B", n_total = 200, n_events = 60,
                       x1_mean = 0.3)

  ipd <- set_ipd(ipd_df, "trt", "outcome", "x1")
  agd <- set_agd(agd_df, "trt", outcome_n = "n_total",
                 outcome_r = "n_events", cov_means = "x1_mean")

  dat <- combine_data(ipd, agd)
  expect_s3_class(dat, "mlumr_data")
  expect_equal(dat$n_covariates, 1)
  expect_equal(dat$index_treatment, "A")
  expect_equal(dat$comparator_treatment, "B")
  expect_equal(dat$family, "binomial")
  expect_false(dat$has_integration)

  # Wrong class
  expect_error(combine_data("not_ipd", agd), "set_ipd")
  expect_error(combine_data(ipd, "not_agd"), "set_agd")
})


test_that("set_agd handles multi-row AgD", {
  agd_df <- data.frame(
    trt = c("B", "B"),
    n_total = c(100, 200),
    n_events = c(40, 80),
    x1_mean = c(0.3, 0.5)
  )

  agd <- set_agd(agd_df, "trt", outcome_n = "n_total",
                 outcome_r = "n_events", cov_means = "x1_mean")
  expect_s3_class(agd, "mlumr_agd")
  expect_equal(nrow(agd$data), 2)
})


test_that("set_ipd with study column", {
  df <- data.frame(trt = "A", outcome = c(0, 1, 1, 0), x1 = rnorm(4),
                   study = c("S1", "S1", "S2", "S2"))

  ipd <- set_ipd(df, "trt", "outcome", "x1", study = "study")
  expect_s3_class(ipd, "mlumr_ipd")
  expect_true(".study" %in% names(ipd$data))
  expect_equal(unique(ipd$data$.study), c("S1", "S2"))
})


test_that("set_ipd warns about missing values", {
  df <- data.frame(trt = "A", outcome = c(0, 1, NA, 0), x1 = rnorm(4))
  expect_warning(set_ipd(df, "trt", "outcome", "x1"), "missing values")
})


test_that("set_ipd rejects non-finite covariates and outcomes", {
  # Infinite covariate
  df_inf <- data.frame(trt = "A", outcome = c(0, 1, 1, 0),
                       x1 = c(1, Inf, 0, 1))
  expect_error(set_ipd(df_inf, "trt", "outcome", "x1"), "non-finite")

  # -Inf covariate
  df_neginf <- data.frame(trt = "A", outcome = c(0, 1, 1, 0),
                          x1 = c(1, -Inf, 0, 1))
  expect_error(set_ipd(df_neginf, "trt", "outcome", "x1"), "non-finite")

  # Infinite Poisson exposure
  df_exp <- data.frame(trt = "A", events = c(1L, 0L, 2L, 1L),
                       pyears = c(1.5, Inf, 1.0, 3.0), x1 = rnorm(4))
  expect_error(
    set_ipd(df_exp, "trt", "events", "x1", family = "poisson",
            exposure = "pyears"),
    "non-finite"
  )
})


test_that("set_agd rejects NA and non-finite outcomes", {
  # NA in binomial outcome_r
  df_na <- data.frame(trt = "B", n_total = 200, n_events = NA, x1_mean = 0.3)
  expect_error(
    set_agd(df_na, "trt", outcome_n = "n_total", outcome_r = "n_events",
            cov_means = "x1_mean"),
    "must not contain NA"
  )

  # NA in normal outcome_se
  df_na_se <- data.frame(trt = "B", y_mean = 2.0, se = NA, x1_mean = 0.3)
  expect_error(
    set_agd(df_na_se, "trt", family = "normal", outcome_mean = "y_mean",
            outcome_se = "se", cov_means = "x1_mean"),
    "must not contain NA"
  )

  # NA in Poisson outcome_E
  df_na_E <- data.frame(trt = "B", n_events = 50, pyears = NA, x1_mean = 0.4)
  expect_error(
    set_agd(df_na_E, "trt", family = "poisson", outcome_r = "n_events",
            outcome_E = "pyears", cov_means = "x1_mean"),
    "must not contain NA"
  )

  # Infinite covariate mean
  df_inf <- data.frame(trt = "B", n_total = 200, n_events = 60, x1_mean = Inf)
  expect_error(
    set_agd(df_inf, "trt", outcome_n = "n_total", outcome_r = "n_events",
            cov_means = "x1_mean"),
    "non-finite"
  )

  # Negative covariate SD
  df_neg_sd <- data.frame(trt = "B", n_total = 200, n_events = 60,
                          x1_mean = 0.3, x1_sd = -2)
  expect_error(
    set_agd(df_neg_sd, "trt", outcome_n = "n_total", outcome_r = "n_events",
            cov_means = "x1_mean", cov_sds = "x1_sd"),
    "non-negative"
  )
})


test_that("set_agd validates binary covariate domains", {
  # Binary mean > 1
  df_hi <- data.frame(trt = "B", n_total = 200, n_events = 60, x1_mean = 1.2)
  expect_error(
    set_agd(df_hi, "trt", outcome_n = "n_total", outcome_r = "n_events",
            cov_means = "x1_mean", cov_types = "binary"),
    "Binary covariate.*must be in \\[0, 1\\]"
  )

  # Binary mean < 0
  df_lo <- data.frame(trt = "B", n_total = 200, n_events = 60, x1_mean = -0.1)
  expect_error(
    set_agd(df_lo, "trt", outcome_n = "n_total", outcome_r = "n_events",
            cov_means = "x1_mean", cov_types = "binary"),
    "Binary covariate.*must be in \\[0, 1\\]"
  )

  # Impossible binary SD: p=0.9 admits at most sqrt(200/199 * 0.09) ~ 0.301,
  # and 2 is nowhere near it. The bound is the finite-sample one, so an
  # ordinary sample SD is not caught by this; see test-agd-binary-sd.R.
  df_sd <- data.frame(trt = "B", n_total = 200, n_events = 60,
                      x1_mean = 0.9, x1_sd = 2)
  expect_error(
    set_agd(df_sd, "trt", outcome_n = "n_total", outcome_r = "n_events",
            cov_means = "x1_mean", cov_sds = "x1_sd", cov_types = "binary"),
    "SD exceeds the largest a binary sample can have"
  )

  # Invalid cov_types value
  df_ok <- data.frame(trt = "B", n_total = 200, n_events = 60, x1_mean = 0.5)
  expect_error(
    set_agd(df_ok, "trt", outcome_n = "n_total", outcome_r = "n_events",
            cov_means = "x1_mean", cov_types = "ordinal"),
    "Invalid cov_types"
  )

  # Valid binary mean without SD passes
  expect_no_error(
    set_agd(df_ok, "trt", outcome_n = "n_total", outcome_r = "n_events",
            cov_means = "x1_mean", cov_types = "binary")
  )
})


test_that("print.mlumr_data works", {
  ipd_df <- data.frame(trt = "A", outcome = c(0, 1, 1, 0), x1 = c(1, 0, 1, 0))
  agd_df <- data.frame(trt = "B", n_total = 200, n_events = 60, x1_mean = 0.3)
  ipd <- set_ipd(ipd_df, "trt", "outcome", "x1")
  agd <- set_agd(agd_df, "trt", outcome_n = "n_total",
                 outcome_r = "n_events", cov_means = "x1_mean")
  dat <- combine_data(ipd, agd)

  expect_output(print(dat), "Unanchored Comparison")
  expect_output(print(dat), "add_integration")
})


# ---- Normal family tests ----

test_that("set_ipd works with normal family", {
  df <- data.frame(trt = "A", score = c(2.1, 3.5, 1.8, 4.2), x1 = rnorm(4))

  ipd <- set_ipd(df, "trt", "score", "x1", family = "normal")
  expect_s3_class(ipd, "mlumr_ipd")
  expect_equal(ipd$family, "normal")
  expect_equal(ipd$n, 4)
  expect_equal(ipd$mean_outcome, mean(c(2.1, 3.5, 1.8, 4.2)))
  expect_true(!is.null(ipd$sd_outcome))
  expect_true(is.numeric(ipd$data$.outcome))

  # Non-numeric outcome should error
  df_bad <- data.frame(trt = "A", score = c("a", "b", "c", "d"), x1 = rnorm(4))
  expect_error(set_ipd(df_bad, "trt", "score", "x1", family = "normal"), "numeric")
})


test_that("set_agd works with normal family", {
  df <- data.frame(trt = "B", y_mean = 5.2, se = 0.3, n = 200, x1_mean = 0.5)

  agd <- set_agd(df, "trt", family = "normal",
                 outcome_mean = "y_mean", outcome_se = "se",
                 outcome_n = "n", cov_means = "x1_mean")
  expect_s3_class(agd, "mlumr_agd")
  expect_equal(agd$family, "normal")
  expect_equal(agd$data$.y, 5.2)
  expect_equal(agd$data$.se, 0.3)
  expect_equal(agd$data$.n, 200)

  # Missing required columns
  expect_error(
    set_agd(df, "trt", family = "normal", cov_means = "x1_mean"),
    "outcome_mean.*outcome_se.*required"
  )

  df_bad_n <- data.frame(trt = "B", y_mean = 5.2, se = 0.3, n = 200.5,
                         x1_mean = 0.5)
  expect_error(
    set_agd(df_bad_n, "trt", family = "normal",
            outcome_mean = "y_mean", outcome_se = "se",
            outcome_n = "n", cov_means = "x1_mean"),
    "integer sample sizes"
  )
})


test_that("combine_data with normal family", {
  ipd_df <- data.frame(trt = "A", score = rnorm(10), x1 = rnorm(10))
  agd_df <- data.frame(trt = "B", y_mean = 2.0, se = 0.5, x1_mean = 0.3)

  ipd <- set_ipd(ipd_df, "trt", "score", "x1", family = "normal")
  agd <- set_agd(agd_df, "trt", family = "normal",
                 outcome_mean = "y_mean", outcome_se = "se",
                 cov_means = "x1_mean")

  dat <- combine_data(ipd, agd)
  expect_equal(dat$family, "normal")
})


test_that("combine_data rejects family mismatch", {
  ipd_df <- data.frame(trt = "A", outcome = c(0, 1, 1, 0), x1 = rnorm(4))
  agd_df <- data.frame(trt = "B", y_mean = 2.0, se = 0.5, x1_mean = 0.3)

  ipd <- set_ipd(ipd_df, "trt", "outcome", "x1", family = "binomial")
  agd <- set_agd(agd_df, "trt", family = "normal",
                 outcome_mean = "y_mean", outcome_se = "se",
                 cov_means = "x1_mean")

  expect_error(combine_data(ipd, agd), "Family mismatch")
})


test_that("print.mlumr_data works for normal family", {
  ipd_df <- data.frame(trt = "A", score = rnorm(10), x1 = rnorm(10))
  agd_df <- data.frame(trt = "B", y_mean = 2.0, se = 0.5, x1_mean = 0.3)

  ipd <- set_ipd(ipd_df, "trt", "score", "x1", family = "normal")
  agd <- set_agd(agd_df, "trt", family = "normal",
                 outcome_mean = "y_mean", outcome_se = "se",
                 cov_means = "x1_mean")
  dat <- combine_data(ipd, agd)

  expect_output(print(dat), "Continuous")
  expect_output(print(dat), "Mean outcome")
})


# ---- Poisson family tests ----

test_that("set_ipd works with poisson family", {
  df <- data.frame(trt = "A", events = c(2L, 0L, 3L, 1L),
                   pyears = c(1.5, 2.0, 1.0, 3.0), x1 = rnorm(4))

  ipd <- set_ipd(df, "trt", "events", "x1", family = "poisson",
                 exposure = "pyears")
  expect_s3_class(ipd, "mlumr_ipd")
  expect_equal(ipd$family, "poisson")
  expect_equal(ipd$total_events, 6L)
  expect_equal(ipd$total_exposure, 7.5)
  expect_true(".exposure" %in% names(ipd$data))

  # Missing exposure
  expect_error(
    set_ipd(df, "trt", "events", "x1", family = "poisson"),
    "exposure.*required"
  )

  # Negative counts
  df_bad <- data.frame(trt = "A", events = c(-1L, 0L, 3L, 1L),
                       pyears = c(1.5, 2.0, 1.0, 3.0), x1 = rnorm(4))
  expect_error(
    set_ipd(df_bad, "trt", "events", "x1", family = "poisson",
            exposure = "pyears"),
    "non-negative"
  )
})


test_that("set_agd works with poisson family", {
  df <- data.frame(trt = "B", n_events = 50, pyears = 500, x1_mean = 0.4)

  agd <- set_agd(df, "trt", family = "poisson",
                 outcome_r = "n_events", outcome_E = "pyears",
                 cov_means = "x1_mean")
  expect_s3_class(agd, "mlumr_agd")
  expect_equal(agd$family, "poisson")
  expect_equal(agd$data$.r, 50)
  expect_equal(agd$data$.E, 500)

  # Missing required
  expect_error(
    set_agd(df, "trt", family = "poisson", cov_means = "x1_mean"),
    "outcome_r.*outcome_E.*required"
  )
})


test_that("combine_data with poisson family", {
  ipd_df <- data.frame(trt = "A", events = c(2L, 0L, 3L, 1L),
                       pyears = c(1.5, 2.0, 1.0, 3.0), x1 = rnorm(4))
  agd_df <- data.frame(trt = "B", n_events = 50, pyears = 500, x1_mean = 0.4)

  ipd <- set_ipd(ipd_df, "trt", "events", "x1", family = "poisson",
                 exposure = "pyears")
  agd <- set_agd(agd_df, "trt", family = "poisson",
                 outcome_r = "n_events", outcome_E = "pyears",
                 cov_means = "x1_mean")

  dat <- combine_data(ipd, agd)
  expect_equal(dat$family, "poisson")
})


test_that("print.mlumr_data works for poisson family", {
  ipd_df <- data.frame(trt = "A", events = c(2L, 0L, 3L, 1L),
                       pyears = c(1.5, 2.0, 1.0, 3.0), x1 = rnorm(4))
  agd_df <- data.frame(trt = "B", n_events = 50, pyears = 500, x1_mean = 0.4)

  ipd <- set_ipd(ipd_df, "trt", "events", "x1", family = "poisson",
                 exposure = "pyears")
  agd <- set_agd(agd_df, "trt", family = "poisson",
                 outcome_r = "n_events", outcome_E = "pyears",
                 cov_means = "x1_mean")
  dat <- combine_data(ipd, agd)

  expect_output(print(dat), "Count")
  expect_output(print(dat), "Total events")
})


test_that("set_ipd rejects covariate names that collide with internal columns", {
  df <- data.frame(trt = "A", outcome = c(0, 1, 1, 0),
                   .outcome = rnorm(4), .trt = rnorm(4),
                   .study = rnorm(4), .exposure = rnorm(4))

  for (bad in c(".outcome", ".trt", ".study", ".exposure")) {
    expect_error(
      set_ipd(df, "trt", "outcome", covariates = bad),
      "reserved internal columns"
    )
  }
})


test_that("set_agd rejects mean/SD column names that collide with internal columns", {
  df <- data.frame(trt = "B", n_total = 200, n_events = 60,
                   .r = 0.3, .n = 0.3, .y = 0.3, .se = 0.1,
                   .study = 0.1, .trt = 0.1)

  for (bad in c(".r", ".n", ".y", ".se", ".study", ".trt")) {
    expect_error(
      set_agd(df, "trt", outcome_n = "n_total", outcome_r = "n_events",
              cov_means = bad),
      "reserved internal columns"
    )
  }
})


test_that("set_agd rejects duplicate cov_names after suffix-stripping", {
  df <- data.frame(trt = "B", n_total = 200, n_events = 60,
                   age_mean = 55, age = 55)

  # "age_mean" strips to "age"; "age" stays "age" -> duplicate
  expect_error(
    set_agd(df, "trt", outcome_n = "n_total", outcome_r = "n_events",
            cov_means = c("age_mean", "age")),
    "collision after stripping"
  )
})

test_that("a summary suffix alone names no covariate", {
  for (bad in c("_mean", "_prop")) {
    df <- data.frame(trt = "B", n_total = 200, n_events = 60, x = 0.4)
    names(df)[4] <- bad
    expect_error(
      set_agd(df, "trt", outcome_n = "n_total", outcome_r = "n_events",
              cov_means = bad),
      "names no covariate"
    )
    sdf <- data.frame(trt = "B", time = c(1, 2), status = c(1, 0), x = 0.4)
    names(sdf)[4] <- bad
    expect_error(
      set_agd_surv(sdf, "trt", time = "time", status = "status",
                   cov_means = bad),
      "names no covariate"
    )
  }
})


test_that("set_ipd accepts ordinary covariate names (sanity check)", {
  df <- data.frame(trt = "A", outcome = c(0, 1, 1, 0),
                   age = c(50, 60, 55, 65), bmi = c(22, 25, 27, 30))
  expect_s3_class(
    set_ipd(df, "trt", "outcome", covariates = c("age", "bmi")),
    "mlumr_ipd"
  )
})

test_that("set_ipd() reads a treatment column named as an internal one", {
  # The treatment column is read into `.trt` and not kept by its own name.
  df <- data.frame(.trt = "A", y = c(0, 1, 1), x = c(1, 2, 3),
                   check.names = FALSE)
  out <- set_ipd(df, treatment = ".trt", outcome = "y", covariates = "x",
                 family = "binomial")
  expect_identical(out$data$.trt, rep("A", 3L))
})

test_that("combine_data() warns when IPD and AgD share an explicit study label", {
  ipd_df <- data.frame(trt = "A", y = c(0, 1, 1, 0), x = c(1, 2, 3, 4),
                       study = "S1")
  agd_df <- data.frame(trt = "B", n = 100, r = 40, x_mean = 0.5, x_sd = 1,
                       study = "S1")
  ipd <- set_ipd(ipd_df, treatment = "trt", outcome = "y", covariates = "x",
                 family = "binomial", study = "study")
  agd <- set_agd(agd_df, treatment = "trt", family = "binomial",
                 outcome_n = "n", outcome_r = "r", cov_means = "x_mean",
                 cov_sds = "x_sd", study = "study")
  expect_warning(combine_data(ipd, agd), "share study label")
})

test_that("a column name that two columns share is refused", {
  agd <- data.frame(trt = "B", n = 100, r = 5, r = 45, check.names = FALSE)
  expect_error(set_agd(agd, "trt", outcome_n = "n", outcome_r = "r"),
               "Several columns of `data` have the name `r`", fixed = TRUE)
  ipd <- data.frame(trt = "A", y = c(1, 0), x = 1:2, x = 3:4, z = 0, z = 1,
                    check.names = FALSE)
  expect_error(set_ipd(ipd, "trt", "y", "x"), "have the name `x`", fixed = TRUE)
  # A repeated name that is not read does not matter.
  expect_identical(set_ipd(ipd, "trt", "y")$n, 2L)
  km <- data.frame(trt = "B", time = 1:3, time = 4:6, status = 1,
                   check.names = FALSE)
  expect_error(set_agd_surv(km, "trt", time = "time", status = "status"),
               "have the name `time`", fixed = TRUE)
  expect_error(set_agd_surv(km, "trt", Surv = survival::Surv(7:9, rep(1, 3)),
                            entry_time = "time"),
               "have the name `time`", fixed = TRUE)
})

test_that("an outcome argument the family does not read is refused", {
  # Read, a missing value in the unused column would drop its patient.
  d <- data.frame(trt = "A", y = c(1, 0, 1, 0), E = c(1, NA, 2, 3), st = 1)
  expect_error(set_ipd(d, "trt", "y", exposure = "E"),
               "`exposure` is not read for binomial family", fixed = TRUE)
  expect_error(set_ipd(d, "trt", "y", family = "normal", time = "E",
                       status = "st"),
               "`time` and `status` are not read for normal family",
               fixed = TRUE)
  expect_error(set_ipd(d, "trt", "y", family = "poisson", exposure = "E",
                       entry_time = "E"),
               "`entry_time` is not read for poisson family", fixed = TRUE)
  expect_error(set_ipd(d, "trt", "y", family = "survival", time = "E",
                       status = "st"),
               "`outcome` is not read for survival family", fixed = TRUE)
  a <- data.frame(trt = "B", n = 50, r = 20, m = 1, se = 0.1, E = 9)
  agd <- function(...) set_agd(a, "trt", outcome_n = "n", ...)
  expect_error(agd(outcome_r = "r", outcome_E = "E"),
               "`outcome_E` is not read for binomial family", fixed = TRUE)
  expect_error(agd(family = "normal", outcome_mean = "m", outcome_se = "se",
                   outcome_r = "r"),
               "`outcome_r` is not read for normal family", fixed = TRUE)
  expect_error(agd(family = "poisson", outcome_r = "r", outcome_E = "E",
                   outcome_mean = "m"),
               "`outcome_mean` is not read for poisson family", fixed = TRUE)
  # The number of patients is read by every family.
  expect_no_error(agd(family = "poisson", outcome_r = "r", outcome_E = "E"))
})
