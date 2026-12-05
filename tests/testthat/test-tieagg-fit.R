# Tie aggregation on the fit path (`optimization = "all"` or "tieagg", against
# "reuse" or "none"): what mlumr() sends to the sampler under each setting,
# what the fit keeps, and that the
# diagnostics of a fit with tied comparator rows aggregated are those of the
# same fit without. The helpers are tested in test-tieagg.R; the log density
# of the collapsed data against the frozen models is tested natively by
# tests/parity/reuse-parity-gate.R.

.captured_fit_data <- function(dat, ...) {
  local_mocked_bindings(
    .mlumr_fit_backend = function(engine, model_name, stan_data, ...) {
      stop(structure(class = c("captured_stan_data", "condition"),
                     list(message = "captured", call = NULL,
                          stan_data = stan_data)))
    },
    .package = "mlumr"
  )
  res <- tryCatch(
    suppressWarnings(mlumr(dat, ..., chains = 1, iter = 2, warmup = 1,
                           refresh = 0, verbose = FALSE, seed = 2026)),
    captured_stan_data = function(cond) cond
  )
  expect_s3_class(res, "captured_stan_data")
  res$stan_data
}

.row_fields <- c("agd_time", "agd_start_time", "agd_delay_time", "agd_status",
                 "agd_arm", "b_agd", "ib_agd", "ib_agd_start", "ib_agd_delay")

test_that("the sampler gets every row with unit counts, or the distinct rows", {
  dat <- sim_survival_data(n_ipd = 40, n_agd = 60, n_int = 8, round_agd = 1)
  for (distribution in c("weibull", "mspline")) {
    for (qr in c(FALSE, TRUE)) {
      info <- paste(distribution, qr)
      off <- .captured_fit_data(dat, distribution = distribution, qr = qr,
                                optimization = "reuse")
      on <- .captured_fit_data(dat, distribution = distribution, qr = qr)
      # Plain lists: cmdstanr's JSON writer refuses any other attribute.
      expect_named(attributes(off), "names", info = info)
      expect_named(attributes(on), "names", info = info)
      expect_identical(off$n_agd, 60L, info = info)
      expect_identical(off$agd_count, rep(1L, 60), info = info)
      expect_lt(on$n_agd, 60L)
      expect_identical(sum(on$agd_count), 60L, info = info)
      expect_identical(lengths(on[c("agd_time", "agd_status", "agd_arm",
                                    "agd_count")], use.names = FALSE),
                       rep(on$n_agd, 4L), info = info)
      # Centering, the QR design, the knots and the priors were all built on
      # the original rows: nothing but the per-row arrays differs.
      same <- setdiff(names(off), c(.row_fields, "n_agd", "agd_count"))
      expect_true(all(c("cov_center", "Xq_int", "X_int") %in% same))
      expect_identical(on[same], off[same], info = info)
      # The retained rows are original rows, each distinct.
      key <- function(sd) paste(sd$agd_arm, sd$agd_status, sd$agd_time)
      expect_false(anyDuplicated(key(on)) > 0L, info = info)
      expect_identical(as.integer(table(key(off))[key(on)]), on$agd_count,
                       info = info)
      # "tieagg" sends the same rows as "all", and "none" the same as
      # "reuse"; each pair differs in the reuse flag alone.
      alone <- .captured_fit_data(dat, distribution = distribution, qr = qr,
                                  optimization = "tieagg")
      none <- .captured_fit_data(dat, distribution = distribution, qr = qr,
                                 optimization = "none")
      expect_identical(alone$reuse_arm_eta, 0L, info = info)
      expect_identical(on$reuse_arm_eta, 1L, info = info)
      expect_identical(alone[names(alone) != "reuse_arm_eta"],
                       on[names(on) != "reuse_arm_eta"], info = info)
      expect_identical(none[names(none) != "reuse_arm_eta"],
                       off[names(off) != "reuse_arm_eta"], info = info)
    }
  }
})

test_that("interval-censored rows with one upper bound and different lower bounds stay apart", {
  # The intervals (1, 4] and (3, 4] share their upper bound, so a key or a
  # likelihood that dropped the lower bound of an interval-censored row would
  # merge them. Each appears twice, so each pair must merge with itself.
  base <- sim_survival_data(n_ipd = 40, n_agd = 20, n_int = 8)
  ipd_obj <- base$ipd
  cmp <- data.frame(trt = "B", lo = c(1, 1, 3, 3, 2, 5), hi = c(4, 4, 4, 4, 2, NA),
                    age_mean = 0.2, age_sd = 1, male_prop = 0.45)
  surv <- survival::Surv(cmp$lo, cmp$hi, type = "interval2")
  agd_obj <- set_agd_surv(cmp, "trt", Surv = surv,
                          cov_means = c("age_mean", "male_prop"),
                          cov_sds = c("age_sd", NA),
                          cov_types = c("continuous", "binary"))
  combined <- combine_data(ipd_obj, agd_obj)
  dat <- suppressWarnings(
    add_integration(combined, n_int = 8,
                    age = distr(qnorm, mean = age_mean, sd = age_sd),
                    male = distr(qbern, prob = male_mean), verbose = FALSE)
  )
  for (distribution in c("weibull", "mspline")) {
    off <- .captured_fit_data(dat, distribution = distribution,
                              optimization = "none")
    on <- .captured_fit_data(dat, distribution = distribution,
                             optimization = "tieagg")
    expect_identical(off$n_agd, 6L, info = distribution)
    expect_identical(on$n_agd, 4L, info = distribution)
    expect_identical(on$agd_count, c(2L, 2L, 1L, 1L), info = distribution)
    interval <- off$agd_status == off$agd_status[1]
    expect_identical(off$agd_start_time[interval], c(1, 1, 3, 3),
                     info = distribution)
    expect_identical(on$agd_start_time[on$agd_count == 2L], c(1, 3),
                     info = distribution)
    expect_identical(on$agd_time[on$agd_count == 2L], c(4, 4),
                     info = distribution)
  }
})

test_that("data without ties are sent unchanged apart from the counts", {
  dat <- sim_survival_data(n_ipd = 40, n_agd = 50, n_int = 8)
  off <- .captured_fit_data(dat, optimization = "reuse")
  on <- .captured_fit_data(dat)
  expect_identical(on, off)
  expect_identical(off$agd_count, rep(1L, 50))
})

# Every comparator row identical: one retained row.
.all_tied_data <- function() {
  withr::local_seed(2026)
  n <- 60L
  ipd <- data.frame(trt = "A", time = stats::rexp(n, 0.3),
                    status = stats::rbinom(n, 1, 0.7), age = stats::rnorm(n),
                    male = stats::rbinom(n, 1, 0.5))
  ipd_obj <- set_ipd(ipd, "trt", covariates = c("age", "male"),
                     family = "survival", time = "time", status = "status")
  agd <- data.frame(trt = "B", time = rep(2, 40), status = 1L, age_mean = 0.2,
                    age_sd = 1, male_prop = 0.45)
  agd_obj <- set_agd_surv(agd, "trt", time = "time", status = "status",
                          cov_means = c("age_mean", "male_prop"),
                          cov_sds = c("age_sd", NA),
                          cov_types = c("continuous", "binary"))
  suppressWarnings(add_integration(
    combine_data(ipd_obj, agd_obj), n_int = 8,
    age = distr(qnorm, mean = age_mean, sd = age_sd),
    male = distr(qbern, prob = male_mean), verbose = FALSE))
}

test_that("one retained row is sent as arrays of length one", {
  sd <- .captured_fit_data(.all_tied_data())
  expect_identical(sd$n_agd, 1L)
  expect_identical(as.vector(sd$agd_count), 40L)
  # rstan reads a bare length-one vector as a scalar and refuses it.
  for (f in c("agd_time", "agd_start_time", "agd_delay_time", "agd_status",
              "agd_arm", "agd_count")) {
    expect_identical(dim(sd[[f]]), 1L, info = f)
  }
})

test_that("other families get no counts", {
  ipd <- set_ipd(data.frame(trt = "A", y = c(0, 1, 1, 0, 1, 0),
                            x = c(-1, 0.2, 0.5, -0.3, 1.1, 0.4)),
                 "trt", "y", "x", family = "binomial")
  agd <- set_agd(data.frame(trt = "B", n = 100, r = 40, x_mean = 0.1,
                            x_sd = 0.8),
                 "trt", outcome_n = "n", outcome_r = "r",
                 cov_means = "x_mean", cov_sds = "x_sd", family = "binomial")
  dat <- suppressWarnings(add_integration(
    combine_data(ipd, agd), n_int = 8,
    x = distr(qnorm, mean = x_mean, sd = x_sd), verbose = FALSE))
  sd <- .captured_fit_data(dat)
  expect_false("agd_count" %in% names(sd))
})

# The package's own compiled models (the rstan path every CRAN user takes).
test_that("both settings give one log density through the package's models", {
  skip_on_cran()
  dat <- sim_survival_data(n_ipd = 60, n_agd = 80, n_int = 16, round_agd = 1)
  for (distribution in c("weibull", "mspline")) {
    for (model in c("spfa", "relaxed")) {
      info <- paste(distribution, model)
      fit_with <- function(optimization) {
        suppressWarnings(fit_survival_test(
          dat, model = model, distribution = distribution, chains = 1,
          iter = 40, warmup = 20, engine = "rstan", verbose = FALSE,
          optimization = optimization))
      }
      on <- fit_with("all")
      off <- fit_with("reuse")
      expect_identical(on$model_controls$optimization, "all", info = info)
      expect_null(on$model_controls$tieagg)
      expect_lt(on$stan_data$n_agd, off$stan_data$n_agd)
      np <- rstan::get_num_upars(on$stanfit)
      u <- withr::with_seed(2026, matrix(stats::rnorm(3 * np, sd = 0.3), 3))
      for (k in seq_len(nrow(u))) {
        expect_equal(rstan::log_prob(on$stanfit, u[k, ]),
                     rstan::log_prob(off$stanfit, u[k, ]),
                     tolerance = 1e-10, info = info)
        expect_equal(rstan::grad_log_prob(on$stanfit, u[k, ]),
                     rstan::grad_log_prob(off$stanfit, u[k, ]),
                     tolerance = 1e-8, info = info)
      }
    }
  }
})

test_that("diagnostics count every pseudo-individual of a tie-aggregated fit", {
  skip_on_cran()
  skip_if_not_installed("loo")
  withr::local_options(mlumr.quiet_survival_loo = TRUE)
  dat <- sim_survival_data(n_ipd = 60, n_agd = 80, n_int = 16, round_agd = 1)
  fit_with <- function(optimization) {
    suppressWarnings(fit_survival_test(dat, chains = 2, iter = 300,
                                       warmup = 150, engine = "rstan",
                                       verbose = FALSE,
                                       optimization = optimization))
  }
  full <- fit_with("reuse")
  tied <- fit_with("all")
  n_original <- 80L
  n_retained <- tied$stan_data$n_agd
  map <- attr(tied$stan_data, "tieagg_map")
  expect_lt(n_retained, n_original)
  expect_identical(tied$stan_data$agd_count, tabulate(map, n_retained))
  expect_identical(attr(tied$stan_data, "tieagg_original_arm"),
                   full$stan_data$agd_arm)
  # The fitted object holds one column per retained row ...
  expect_length(grep("^log_lik_agd\\[", names(tied$draws)), n_retained)
  # ... and every diagnostic sees one per pseudo-individual, tied ones equal.
  ll <- extract_log_lik(tied)
  expect_identical(ncol(ll), 60L + n_original)
  agd <- ll[, 60L + seq_len(n_original), drop = FALSE]
  first <- match(map, map)
  expect_identical(unname(agd), unname(agd[, first, drop = FALSE]))
  expect_true(any(duplicated(map)))
  for (unit in c("observation", "arm", "aggregate")) {
    expect_s3_class(suppressWarnings(calculate_loo(tied, survival_unit = unit)),
                    "psis_loo")
    expect_s3_class(suppressWarnings(calculate_waic(tied, survival_unit = unit)),
                    "waic")
  }
  expect_true(is.finite(calculate_dic(tied)$DIC))
  # The two fits are of the same data in the same row order, so they pair.
  expect_identical(.scoring_identity(tied), .scoring_identity(full))
  expect_no_error(suppressWarnings(utils::capture.output(
    compare_models(full, tied, criterion = "loo"))))

  # Exact agreement, free of Monte Carlo error: the plain fit computes tied
  # rows identically, so its columns at each first occurrence are what a
  # tie-aggregated fit of the same draws would hold.
  agd_cols <- paste0("log_lik_agd[", seq_len(n_original), "]")
  keep <- match(seq_len(n_retained), map)
  compact <- full
  compact$stan_data <- tied$stan_data
  compact$draws <- cbind(
    full$draws[, setdiff(names(full$draws), agd_cols), drop = FALSE],
    stats::setNames(full$draws[, agd_cols[keep], drop = FALSE],
                    paste0("log_lik_agd[", seq_len(n_retained), "]")))
  expect_identical(unname(extract_log_lik(compact)),
                   unname(extract_log_lik(full)))
  expect_equal(calculate_dic(compact)$DIC, calculate_dic(full)$DIC)
  for (unit in c("observation", "arm", "aggregate")) {
    expect_identical(unname(.survival_log_lik_by_unit(compact, unit)),
                     unname(.survival_log_lik_by_unit(full, unit)), info = unit)
    expect_equal(
      suppressWarnings(calculate_loo(compact, survival_unit = unit))$estimates,
      suppressWarnings(calculate_loo(full, survival_unit = unit))$estimates,
      info = unit)
  }

  # The row map travels with a saved fit; without it the fit is refused.
  path <- withr::local_tempfile(fileext = ".rds")
  saveRDS(tied, path)
  expect_identical(extract_log_lik(readRDS(path)), ll)
  bare <- tied
  attributes(bare$stan_data) <- attributes(bare$stan_data)["names"]
  expect_error(calculate_dic(bare), "collapsed tied aggregate rows")
  expect_error(calculate_loo(bare), "collapsed tied aggregate rows")
})

test_that("both engines fit data that collapse to one row", {
  skip_on_cran()
  dat <- .all_tied_data()
  engines <- c("rstan", if (cmdstan_is_usable()) "cmdstanr")
  for (engine in engines) {
    fit <- suppressWarnings(fit_survival_test(
      dat, chains = 1, iter = 60, warmup = 30, engine = engine,
      verbose = FALSE))
    expect_identical(fit$stan_data$n_agd, 1L, info = engine)
    expect_identical(fit$stan_data$agd_count, 40L, info = engine)
    ll <- extract_log_lik(fit)
    expect_identical(ncol(ll), 100L, info = engine)
    # Forty pseudo-individuals, one value.
    expect_identical(unname(ll[, 61:100]), unname(ll[, rep(61L, 40)]),
                     info = engine)
  }
})

test_that("CmdStan samples the collapsed data", {
  skip_on_cran()
  skip_if_not(cmdstan_is_usable(), "CmdStan is not usable")
  dat <- sim_survival_data(n_ipd = 60, n_agd = 80, n_int = 16, round_agd = 1)
  fits <- lapply(c("tieagg", "none"), function(optimization) {
    suppressWarnings(fit_survival_test(
      dat, chains = 1, iter = 200, warmup = 100, engine = "cmdstanr",
      verbose = FALSE, optimization = optimization))
  })
  expect_identical(ncol(extract_log_lik(fits[[1L]])), 140L)
  # The sampler itself saw the distinct rows: CmdStan wrote one `log_lik_agd`
  # column per retained row, and read the reuse flag off.
  native <- function(f) sum(startsWith(colnames(f$draws), "log_lik_agd["))
  expect_lt(fits[[1L]]$stan_data$n_agd, 80L)
  expect_identical(native(fits[[1L]]), fits[[1L]]$stan_data$n_agd)
  expect_identical(native(fits[[2L]]), 80L)
  expect_identical(vapply(fits, cmdstan_data_int, integer(1), name = "n_agd"),
                   c(fits[[1L]]$stan_data$n_agd, 80L))
  expect_identical(vapply(fits, cmdstan_data_int, integer(1),
                          name = "reuse_arm_eta"), c(0L, 0L))
  means <- vapply(fits, function(f) {
    f$summary$mean[f$summary$variable == "rmst_diff_comparator"]
  }, numeric(1))
  sds <- vapply(fits, function(f) {
    f$summary$sd[f$summary$variable == "rmst_diff_comparator"]
  }, numeric(1))
  expect_true(all(is.finite(means)))
  # One seed and one model: the draws may coincide, and at most drift apart.
  expect_lt(abs(diff(means)), 0.5 * max(sds))
})
