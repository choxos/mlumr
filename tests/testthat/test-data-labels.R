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

# A two-treatment fit as 0.2.2 stored it. 0.2.2 kept the treatment column as
# given: `.trt` of each source had the column's class, `treatment` was
# `unique(.trt)`, and combine_data() stored `index_treatment` and
# `comparator_treatment` as those values and `treatments` as their `c()`,
# which for a number and a factor, or two factors' codes, is no label at all.
# The data had no `integration_specs`, the priors no `beta_order` and the Stan
# data no layout fields; nothing else differs.
.saved_by_022 <- function(fit, ipd_trt, agd_trt) {
  d <- fit$data
  d$ipd$data$.trt <- rep(ipd_trt, nrow(d$ipd$data))
  d$agd$data$.trt <- rep(agd_trt, nrow(d$agd$data))
  d$ipd$treatment <- unique(d$ipd$data$.trt)
  d$agd$treatment <- unique(d$agd$data$.trt)
  d$treatments <- c(d$ipd$treatment, d$agd$treatment)
  d$index_treatment <- d$ipd$treatment
  d$comparator_treatment <- d$agd$treatment
  d$integration_specs <- NULL
  fit$data <- d
  fit$priors$beta_order <- NULL
  layout_fields <- c(
    "n_mu", "n_slope", "slope_of_mu", "mu_ipd", "mu_agd", "prior_slope_mean",
    "prior_slope_sd", "prior_slope_dist", "prior_slope_df", "n_pop",
    "pop_ipd", "pop_agd", "n_effect", "effect_mu", "effect_ref",
    "effect_pop", "n_delta", "delta_slope", "delta_ref", "n_slope_par",
    "slope_map", "hierarchical", "n_trt", "trt_of_mu", "prior_trt_mean",
    "prior_trt_sd", "prior_trt_dist", "prior_trt_df", "prior_het_location",
    "prior_het_scale", "prior_het_dist", "prior_het_df"
  )
  fit$stan_data[layout_fields] <- NULL
  path <- withr::local_tempfile(fileext = ".rds", .local_envir = parent.frame())
  saveRDS(fit, path)
  readRDS(path)
}

.label_backend <- function(engine, model_name, stan_data, ...) {
  result <- .capture_backend_result(
    .program_variable_names(model_name, stan_data)
  )
  result$draws <- result$draws[c(1L, 1L, 1L), , drop = FALSE]
  result$draws[] <- rep(seq_along(result$draws[1, ]) / 100, each = 3) +
    c(0, 0.1, 0.3)
  result$chain_ids <- rep(1L, 3)
  result$summary_df$sd <- 0.1
  result$summary_df[["2.5%"]] <- -0.1
  result$summary_df[["97.5%"]] <- 0.1
  result
}

.label_fit <- function(dat) {
  dat <- add_integration(dat, n_int = 32, verbose = FALSE,
                         x = distr(qnorm, mean = x_mean, sd = x_sd))
  suppressWarnings(mlumr(dat, engine = "rstan", chains = 1, iter = 40,
                         warmup = 20, seed = 2026, refresh = 0,
                         verbose = FALSE))
}

test_that("a fit saved by 0.2.2 prints, predicts and plots its labels", {
  local_mocked_bindings(.mlumr_fit_backend = .label_backend,
                        .package = "mlumr")
  cases <- list(
    list(factor("Drug"), factor("Placebo"), c("Drug", "Placebo")),
    list(1, factor("Placebo"), c("1", "Placebo")),
    list(factor("Drug"), "Placebo", c("Drug", "Placebo"))
  )
  for (cs in cases) {
    labels <- cs[[3]]
    info <- paste(labels, collapse = " vs ")
    fresh <- .label_fit(combine_data(.label_ipd(labels[[1]]),
                                     .label_agd(labels[[2]])))
    old <- .saved_by_022(fresh, cs[[1]], cs[[2]])
    expect_false(is.character(old$data$index_treatment) &&
                   is.character(old$data$comparator_treatment), info = info)

    out <- capture.output(print(old))
    expect_true(any(grepl(paste("Index (IPD):", labels[[1]]), out,
                          fixed = TRUE)), info = info)
    expect_true(any(grepl(paste("Comparator (AgD):", labels[[2]]), out,
                          fixed = TRUE)), info = info)
    out <- capture.output(summary(old))
    expect_true(any(grepl(sprintf("Treatments: %s (IPD) vs %s (AgD)",
                                  labels[[1]], labels[[2]]), out,
                          fixed = TRUE)), info = info)

    for (population in c("index", "comparator", "both")) {
      pr_old <- suppressMessages(predict(old, population = population))
      pr_new <- suppressMessages(predict(fresh, population = population))
      expect_identical(pr_old$treatment, pr_new$treatment, info = info)
      expect_identical(unique(pr_old$treatment), labels, info = info)
      expect_equal(pr_old$mean, pr_new$mean, info = info)
    }
    cp <- suppressMessages(conditional_predict(old, newdata = data.frame(x = 0)))
    expect_identical(cp$treatment, labels, info = info)

    # One row of the plot per arm, each under its label.
    built <- ggplot2::ggplot_build(plot(suppressMessages(predict(old))))
    expect_setequal(built$layout$panel_params[[1]]$y$get_labels(), labels)

    # A refit replays the stored data and keeps reading its labels.
    refit <- suppressWarnings(mlumr:::.refit(
      mlumr:::.refit_args(old, verbose = FALSE), list()
    ))
    out <- capture.output(print(refit))
    expect_true(any(grepl(paste("Comparator (AgD):", labels[[2]]), out,
                          fixed = TRUE)), info = info)
  }
})

test_that("benchmark results and data saved by 0.2.2 print their labels", {
  dat <- combine_data(.label_ipd("Drug"), .label_agd("Placebo"))
  old <- .saved_by_022(list(data = dat, priors = list(), stan_data = list()),
                       factor("Drug"), factor("Placebo"))$data
  out <- capture.output(print(old))
  expect_true(any(grepl("Index treatment (IPD): Drug", out, fixed = TRUE)))
  expect_true(any(grepl("Comparator treatment (AgD): Placebo", out,
                        fixed = TRUE)))
  nv <- naive(dat)
  nv$data <- old
  expect_true(any(grepl("Treatments: Drug vs Placebo",
                        capture.output(print(nv)), fixed = TRUE)))
  st <- suppressWarnings(stc(add_integration(
    dat, n_int = 32, verbose = FALSE,
    x = distr(qnorm, mean = x_mean, sd = x_sd)
  )))
  st$data <- old
  expect_true(any(grepl("Treatments: Drug vs Placebo",
                        capture.output(print(st)), fixed = TRUE)))
})

test_that("survival data saved by 0.2.2 draw their labels in geom_km()", {
  dat <- sim_survival_data(seed = 2026, n_ipd = 40, n_agd = 40, n_int = 8)
  dat$index_treatment <- factor("Drug")
  dat$comparator_treatment <- 2
  km <- mlumr:::.km_observed(dat)
  expect_setequal(unique(km$steps$treatment), c("Drug", "2"))
  layer <- geom_km(dat, treatments = "Drug")
  steps <- layer[[1]]$data
  expect_identical(unique(steps$treatment), "Drug")
  expect_identical(unique(steps$population), "Index")
})

test_that("a whole number that does not print in full is refused as a label", {
  # 1e15 and 1e15 + 1 both print as "1e+15"; each column alone is consistent,
  # so only the number itself shows that its text is another number's.
  expect_error(.label_agd(1e15 + 1), "does not print in full")
  expect_error(.label_ipd("A", study = 1e15 + 1), "does not print in full")
  expect_identical(.label_agd(1e15)$treatment, "1e+15")
  expect_identical(.label_agd(123456789012345)$treatment, "123456789012345")
  # A fraction with more digits than are printed is one label.
  expect_identical(.label_agd(0.1 * 3)$treatment, "0.3")
})

test_that("labels that differ only in white space are refused", {
  msg <- "differ only in the white space around them"
  # Between sources, where the two would be compared as two treatments.
  expect_error(combine_data(.label_ipd("Drug A"), .label_agd("Drug A ")), msg)
  expect_error(combine_data(.label_ipd("A", study = "S1"),
                            .label_agd("B", study = " S1")), msg)
  expect_error(combine_data(agd = list(.label_agd("A", study = "S1"),
                                       .label_agd("B", study = "S1 "))), msg)
  # Within a column.
  expect_error(.label_ipd(rep(c("A", "A "), 3), study = "S1"), msg)
  # A label is stored as given.
  expect_identical(.label_agd("Drug A ")$treatment, "Drug A ")
})
