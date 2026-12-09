# Treatment and study labels: stored as character whatever the class of the
# column, so that a factor never prints its code, a number never becomes a
# continuous plot scale, and a factor's level order never decides a role.

.label_ipd <- function(trt, study = NULL) {
  d <- data.frame(y = c(0, 1, 1, 0, 1, 0), x = c(1, 2, 3, 4, 5, 7))
  d$trt <- trt
  if (!is.null(study)) d$st <- study
  set_ipd(d, "trt", "y", "x", study = if (!is.null(study)) "st")
}

.label_agd <- function(trt, study = NULL) {
  d <- data.frame(trt = trt, n = 80, r = 30, x_mean = 3, x_sd = 1)
  if (!is.null(study)) d$st <- study
  set_agd(d, "trt", outcome_n = "n", outcome_r = "r", cov_means = "x_mean",
          cov_sds = "x_sd", study = if (!is.null(study)) "st")
}

test_that("factor and numeric labels are stored as the text they print as", {
  cases <- list(
    list(factor("Active"), factor("Placebo"), c("Active", "Placebo")),
    list("Active", factor("Placebo"), c("Active", "Placebo")),
    list(factor("Active"), 2, c("Active", "2")),
    list(1, factor("Placebo"), c("1", "Placebo")),
    list(0, 1, c("0", "1"))
  )
  for (cs in cases) {
    dat <- combine_data(.label_ipd(cs[[1]]), .label_agd(cs[[2]]))
    info <- paste(cs[[3]], collapse = " vs ")
    expect_identical(dat$treatments, cs[[3]], info = info)
    expect_identical(dat$index_treatment, cs[[3]][[1]], info = info)
    expect_identical(dat$comparator_treatment, cs[[3]][[2]], info = info)
    expect_type(dat$ipd$data$.trt, "character")
    expect_type(dat$agd$data$.trt, "character")
    out <- capture.output(print(dat))
    expect_true(any(grepl(paste("Index treatment (IPD):", cs[[3]][[1]]), out,
                          fixed = TRUE)), info = info)
    expect_true(any(grepl(paste("Comparator treatment (AgD):", cs[[3]][[2]]),
                          out, fixed = TRUE)), info = info)
  }
  # Study labels too.
  ipd <- .label_ipd(factor("Trial A"), study = factor("S1"))
  expect_identical(ipd$data$.study, rep("S1", 6))
  agd <- .label_agd("B", study = 7)
  expect_identical(agd$data$.study, "7")
})

test_that("a factor's level order decides no role and no order", {
  # Levels the reverse of the rows: the patient-level treatment is still the
  # index and the aggregate one the comparator.
  ipd <- .label_ipd(factor("A", levels = c("B", "A")))
  agd <- .label_agd(factor("B", levels = c("B", "A")))
  dat <- combine_data(ipd, agd)
  expect_identical(dat$index_treatment, "A")
  expect_identical(dat$comparator_treatment, "B")
  # Several treatments are numbered in the order their rows first appear.
  d <- data.frame(trt = factor(c("Z", "Z", "Y", "Y", "Y", "Z"),
                               levels = c("Y", "Z")),
                  st = c("S1", "S1", "S2", "S2", "S2", "S1"),
                  y = c(0, 1, 1, 0, 1, 0), x = c(1, 2, 3, 4, 5, 7))
  net <- combine_data(set_ipd(d, "trt", "y", "x", study = "st"),
                      .label_agd("B"))
  expect_identical(net$treatments$treatment, c("Z", "Y", "B"))
  expect_identical(net$arms$treatment, c("Z", "Y", "B"))
})

test_that("a missing or empty study label is refused, naming the rows", {
  pattern <- function(col, rows) {
    sprintf(paste0("`study` must not contain missing values or empty ",
                   "labels: column '%s' has no label in row(s) %s."),
            col, rows)
  }
  # Aggregate rows: the label decides which integration specification a row
  # gets, so a row without one was silently left out of the replay.
  expect_error(.label_agd(c("B", "B"), study = c("Trial B", NA)),
               pattern("st", "2"), fixed = TRUE)
  expect_error(.label_agd(c("B", "B", "B"), study = c("", "Trial B", " ")),
               pattern("st", "1, 3"), fixed = TRUE)
  expect_error(.label_agd(c("B", "C"), study = factor(c("Trial B", NA))),
               pattern("st", "2"), fixed = TRUE)
  # Patient rows were dropped with the generic missing-value warning.
  study <- c("S1", NA, "S1", "S1", "", "S1")
  expect_error(.label_ipd("A", study = study), pattern("st", "2, 5"),
               fixed = TRUE)
  many <- data.frame(trt = "A", y = rep(0:1, 15), x = 1:30, st = NA)
  expect_error(set_ipd(many, "trt", "y", "x", study = "st"),
               pattern("st", "1, 2, 3, 4, 5, 6, 7, 8, 9, 10 and 20 more"),
               fixed = TRUE)
  # The survival functions.
  surv <- data.frame(trt = "A", st = c("S1", NA, "S1"), time = c(2, 5, 7),
                     status = c(1, 0, 1), x = c(1, 2, 4), x_mean = 2,
                     x_sd = 1)
  expect_error(set_ipd(surv, "trt", covariates = "x", family = "survival",
                       time = "time", status = "status", study = "st"),
               pattern("st", "2"), fixed = TRUE)
  expect_error(set_agd_surv(surv, "trt", time = "time", status = "status",
                            cov_means = "x_mean", cov_sds = "x_sd",
                            study = "st"),
               pattern("st", "2"), fixed = TRUE)
})

test_that("a missing or empty treatment label is refused, naming the rows", {
  pattern <- function(col, rows) {
    sprintf(paste0("`treatment` must not contain missing values or empty ",
                   "labels: column '%s' has no label in row(s) %s."),
            col, rows)
  }
  # Patient rows without a treatment were dropped with the generic warning.
  expect_error(.label_ipd(c("A", NA, "A", "A", " ", "A")),
               pattern("trt", "2, 5"), fixed = TRUE)
  expect_error(.label_ipd(factor(c("A", "A", NA, "A", "A", "A"))),
               pattern("trt", "3"), fixed = TRUE)
  expect_error(.label_agd(c("B", "")), pattern("trt", "2"), fixed = TRUE)
  surv <- data.frame(trt = c("A", NA, "A"), time = c(2, 5, 7),
                     status = c(1, 0, 1), x = c(1, 2, 4), x_mean = 2,
                     x_sd = 1)
  expect_error(set_ipd(surv, "trt", covariates = "x", family = "survival",
                       time = "time", status = "status"),
               pattern("trt", "2"), fixed = TRUE)
  expect_error(set_agd_surv(surv, "trt", time = "time", status = "status",
                            cov_means = "x_mean", cov_sds = "x_sd"),
               pattern("trt", "2"), fixed = TRUE)
  # Rows missing a covariate or an outcome are still dropped, with the same
  # warning as before.
  d <- data.frame(trt = "A", y = c(0, 1, NA, 0, 1, 0),
                  x = c(1, 2, 3, NA, 5, 7))
  expect_warning(ipd <- set_ipd(d, "trt", "y", "x"),
                 "^2 rows with missing values will be excluded$")
  expect_identical(ipd$n, 4L)
  surv$trt <- "A"
  surv$x[2] <- NA
  expect_warning(set_ipd(surv, "trt", covariates = "x", family = "survival",
                         time = "time", status = "status"),
                 "^1 rows with missing values will be excluded$")
})

test_that("survival data store their labels as character", {
  ipd_df <- data.frame(trt = factor("A"), st = 3, time = c(2, 5, 7, 9),
                       status = c(1, 0, 1, 0), x = c(1, 2, 4, 3))
  ipd <- set_ipd(ipd_df, "trt", covariates = "x", family = "survival",
                 time = "time", status = "status", study = "st")
  expect_identical(ipd$treatment, "A")
  expect_identical(ipd$data$.study, rep("3", 4))
  agd_df <- data.frame(trt = 0, time = c(3, 4, 6), status = c(1, 1, 0),
                       x_mean = 2, x_sd = 1)
  agd <- set_agd_surv(agd_df, "trt", time = "time", status = "status",
                      cov_means = "x_mean", cov_sds = "x_sd")
  expect_identical(agd$treatment, "0")
  expect_identical(agd$pseudo_ipd$.trt, rep("0", 3))
  expect_identical(agd$data$.trt, "0")
  dat <- combine_data(ipd, agd)
  expect_identical(dat$treatments, c("A", "0"))
})

test_that("prediction plots and KM curves group numeric labels as two arms", {
  curves <- data.frame(
    treatment = rep(c(0, 1), each = 3), population = "Comparator",
    time = rep(1:3, 2), mean = c(.9, .7, .5, .95, .8, .6), sd = 0.05,
    q2.5 = c(.8, .6, .4, .9, .7, .5), q50 = c(.9, .7, .5, .95, .8, .6),
    q97.5 = c(.95, .8, .6, .99, .9, .7)
  )
  surv <- mlumr:::.mlumr_result(curves, "mlumr_prediction", ptype = "survival")
  built <- ggplot2::ggplot_build(plot(surv))
  for (layer in built$data) {
    expect_length(unique(layer$group), 2L)
  }

  dat <- sim_survival_data(seed = 2026, n_ipd = 40, n_agd = 40, n_int = 8)
  dat$index_treatment <- 1
  dat$comparator_treatment <- 0
  km <- mlumr:::.km_observed(dat)
  expect_type(km$steps$treatment, "character")
  expect_setequal(unique(km$steps$treatment), c("0", "1"))
})

test_that("a fit of factor-labeled data prints and predicts the labels", {
  local_mocked_bindings(
    .mlumr_fit_backend = function(engine, model_name, stan_data, ...) {
      result <- .capture_backend_result(
        .program_variable_names(model_name, stan_data)
      )
      result$draws <- result$draws[c(1L, 1L, 1L), , drop = FALSE]
      result$draws[] <- rep(seq_along(result$draws[1, ]) / 100, each = 3) +
        c(0, 0.1, 0.3)
      result$chain_ids <- rep(1L, 3)
      result
    },
    .package = "mlumr"
  )
  dat <- combine_data(.label_ipd(factor("Active")), .label_agd(2))
  dat <- add_integration(dat, n_int = 32, verbose = FALSE,
                         x = distr(qnorm, mean = x_mean, sd = x_sd))
  fit <- suppressWarnings(mlumr(dat, engine = "rstan", chains = 1,
                                iter = 40, warmup = 20, seed = 2026,
                                refresh = 0, verbose = FALSE))
  out <- capture.output(print(fit))
  expect_true(any(grepl("Index (IPD): Active", out, fixed = TRUE)))
  expect_true(any(grepl("Comparator (AgD): 2", out, fixed = TRUE)))
  pr <- suppressMessages(predict(fit))
  expect_identical(unique(pr$treatment), c("Active", "2"))
})
