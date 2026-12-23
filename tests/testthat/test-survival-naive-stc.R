# Frequentist survival benchmark tests (naive Cox, STC via flexsurv).

test_that("naive survival gives a Cox log hazard ratio", {

  dat <- sim_survival_data(seed = 2026)
  res <- naive(dat)
  expect_s3_class(res, "mlumr_naive")
  expect_equal(res$family, "survival")
  expect_true(is.finite(res$estimate))
  expect_true(is.finite(res$se))

  # matches a direct coxph on the pooled data
  ipd <- dat$ipd$data
  pseudo <- dat$agd$pseudo_ipd
  pooled <- data.frame(
    time = c(ipd$.time, pseudo$.time),
    event = as.integer(c(ipd$.status, pseudo$.status) == 1L),
    arm = factor(c(rep("index", nrow(ipd)), rep("comparator", nrow(pseudo))),
                 levels = c("comparator", "index"))
  )
  cox <- survival::coxph(survival::Surv(time, event) ~ arm, data = pooled)
  expect_equal(res$estimate, unname(stats::coef(cox)[1]), tolerance = 1e-6)

  expect_output(print(res), "Hazard Ratio")
  expect_identical(.effect_measures_df(res)$Measure,
                   c("Log hazard ratio (Cox)", "Hazard ratio (Cox)"))
})

# Two arms of 100: 60 events known to lie in (4, 8], 40 censored at 8. With
# `exact`, the index arm's events are known to the day instead.
.interval_naive_data <- function(exact = FALSE) {
  arm <- function(trt, exact) {
    i <- seq_len(100)
    event <- i <= 60
    d <- data.frame(trt = trt, t1 = ifelse(event, 4, 8),
                    t2 = ifelse(event, 8, NA), x = sin(i))
    if (exact) d$t1[event] <- d$t2[event] <- 4 + i[event] / 15
    d
  }
  a <- arm("A", exact)
  b <- arm("B", FALSE)
  combine_data(
    set_ipd(a, "trt", covariates = "x", family = "survival",
            Surv = survival::Surv(a$t1, a$t2, type = "interval2")),
    set_agd_surv(cbind(b, x_mean = 0, x_sd = 1), "trt",
                 Surv = survival::Surv(b$t1, b$t2, type = "interval2"),
                 cov_means = "x_mean", cov_sds = "x_sd")
  )
}

test_that("an interval-censored naive() result is labeled by its model", {
  res <- naive(.interval_naive_data())
  expect_identical(res$method, "pexp")
  expect_identical(.effect_measures_df(res)$Measure,
                   c("Log hazard ratio (piecewise-exponential)",
                     "Hazard ratio (piecewise-exponential)"))
  txt <- utils::capture.output(print(res))
  expect_no_match(txt, "Cox")
  # survfit() puts the mass of (4, 8] at its midpoint, so both medians are
  # 6, and the data are compatible with any median in (4, 8].
  expect_identical(c(res$median_index, res$median_comparator), c(6, 6))
  expect_equal(unname(res$median_interval), cbind(c(4, 4), c(8, 8)))
  for (arm in c("index", "comparator")) {
    expect_match(txt, paste0("The ", arm, " median is the midpoint of the ",
                             "Turnbull interval \\(4, 8\\]"), all = FALSE)
  }
  # A median at an exact time is the median, with no note.
  exact <- naive(.interval_naive_data(exact = TRUE))
  expect_identical(exact$method, "pexp")
  expect_true(anyNA(exact$median_interval["index", ]))
  expect_false(anyNA(exact$median_interval["comparator", ]))
  txt <- utils::capture.output(print(exact))
  expect_no_match(txt, "The index median")
  expect_match(txt, "The comparator median", all = FALSE)
})

test_that("survival STC returns an RMST difference via flexsurv", {
  skip_on_cran()
  skip_if_not_installed("flexsurv")

  dat <- sim_survival_data(seed = 2026)
  res <- stc(dat, distribution = "weibull")
  expect_s3_class(res, "mlumr_stc")
  expect_equal(res$family, "survival")
  expect_true(is.finite(res$rmst_index))
  expect_true(is.finite(res$rmst_comparator))
  expect_true(is.finite(res$estimate))
  expect_output(print(res), "RMST Difference")
})

test_that("a result of the earlier Weibull stand-in still prints as one", {
  skip_on_cran()
  skip_if_not_installed("flexsurv")

  # stc() once fitted a Weibull where "mspline" or "pexp" was asked for and
  # recorded the substitution; a stored result keeps saying so.
  old <- stc(sim_survival_data(seed = 2026), distribution = "weibull",
             n_boot = 0)
  old$distribution <- "mspline"
  old$distribution_fit <- "weibull"
  old$approximated <- TRUE
  expect_output(print(old), "Weibull approximation of 'mspline'")
})

test_that("survival STC is reproducible with a seed and preserves the RNG stream", {
  skip_on_cran()
  skip_if_not_installed("flexsurv")

  dat <- sim_survival_data(seed = 2026)
  r1 <- stc(dat, distribution = "weibull", n_boot = 15, seed = 2026)
  r2 <- stc(dat, distribution = "weibull", n_boot = 15, seed = 2026)
  expect_equal(r1$se, r2$se)
  expect_equal(r1$ci_lower, r2$ci_lower)
  expect_equal(r1$n_boot, 15L)
  # the point estimate is independent of the bootstrap RNG
  expect_equal(r1$estimate, r2$estimate)

  # the internal bootstrap seed must not perturb the caller's global RNG stream
  set.seed(99)
  ref <- stats::runif(3)
  set.seed(99)
  invisible(stc(dat, distribution = "weibull", n_boot = 8, seed = 2026))
  expect_equal(stats::runif(3), ref)
})

test_that("survival STC n_boot = 0 gives a point estimate with no interval", {
  skip_on_cran()
  skip_if_not_installed("flexsurv")

  dat <- sim_survival_data(seed = 2026)
  res <- stc(dat, distribution = "weibull", n_boot = 0)
  expect_true(is.finite(res$estimate))
  expect_true(is.na(res$se))
  expect_true(is.na(res$ci_lower) && is.na(res$ci_upper))
  expect_equal(res$n_boot, 0L)
  expect_output(print(res), "point estimate only")
})

test_that("survival STC rejects an invalid n_boot", {
  dat <- sim_survival_data(seed = 2026)
  expect_error(stc(dat, distribution = "weibull", n_boot = -5), "n_boot")
})

test_that("stc() integrates RMST to the requested horizon", {
  skip_on_cran()
  skip_if_not_installed("flexsurv")
  # RMST is an integral to a restriction time, so an STC result is comparable
  # with an mlumr() fit only when both use the same one; the argument puts
  # them on one axis whatever their defaults.
  dat <- sim_survival_data(seed = 2026, n_int = 16)
  obs_max <- max(c(dat$ipd$data$.time, dat$agd$pseudo_ipd$.time))
  obs_min <- min(max(dat$ipd$data$.time), max(dat$agd$pseudo_ipd$.time))
  tau <- obs_max * 0.6

  d <- stc(dat, distribution = "weibull", n_boot = 0L, seed = 2026,
           rmst_horizon = tau)
  expect_equal(d$horizon, tau)

  # The default is the follow-up both arms observed.
  d0 <- stc(dat, distribution = "weibull", n_boot = 0L, seed = 2026)
  expect_equal(d0$horizon, obs_min)
  # A shorter horizon integrates less survival time, so the two differ.
  expect_false(isTRUE(all.equal(d$rmst_diff, d0$rmst_diff)))

  expect_error(stc(dat, distribution = "weibull", n_boot = 0L,
                   rmst_horizon = -1), "single positive finite time")
  expect_error(stc(dat, distribution = "weibull", n_boot = 0L,
                   rmst_horizon = c(1, 2)), "single positive finite time")
  expect_warning(stc(dat, distribution = "weibull", n_boot = 0L, seed = 2026,
                     rmst_horizon = obs_max * 1.5), "beyond the follow-up of")
})

# An index arm followed to 12 and a comparator arm followed to 24, unless
# other follow-ups are given. Both arms have patients censored at the end.
.uneven_followup_data <- function(index_end = 12, comparator_end = 24) {
  set.seed(2026)
  arm <- function(n, rate, followup, trt) {
    t <- stats::rexp(n, rate)
    data.frame(trt = trt, time = pmin(t, followup),
               status = as.integer(t <= followup), x = stats::rnorm(n))
  }
  a <- arm(150, 0.06, index_end, "A")
  b <- arm(150, 0.05, comparator_end, "B")
  ipd <- set_ipd(a, "trt", covariates = "x", family = "survival",
                 time = "time", status = "status")
  agd <- set_agd_surv(cbind(b[c("trt", "time", "status")], x_mean = 0,
                            x_sd = 1),
                      "trt", time = "time", status = "status",
                      cov_means = "x_mean", cov_sds = "x_sd")
  add_integration(combine_data(ipd, agd), n_int = 32, verbose = FALSE,
                  x = distr(qnorm, mean = x_mean, sd = x_sd))
}

# The warnings mlumr() raises before it reaches the sampler.
.warnings_before_sampling <- function(dat, ...) {
  local_mocked_bindings(
    .mlumr_fit_backend = function(...) stop("the sampler was reached"),
    .package = "mlumr"
  )
  seen <- character()
  withCallingHandlers(
    try(mlumr(dat, seed = 1, verbose = FALSE, ...), silent = TRUE),
    warning = function(w) {
      seen <<- c(seen, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  seen
}

# The RMST horizon a call resolves to and the warnings it raises on the way,
# from mlumr() before it samples or stc() before it fits.
.resolved_horizon <- function(fun, dat, ...) {
  horizon <- NULL
  local_mocked_bindings(
    .mlumr_fit_backend = function(engine, model_name, stan_data, ...) {
      horizon <<- max(stan_data$rmst_grid_times)
      stop("the sampler was reached")
    },
    .stc_survival_models = function(...) NULL,
    .stc_survival_point = function(ipd, pseudo, cov_names, comp_cov, dist_fs,
                                   horizon_used, models) {
      horizon <<- horizon_used
      stop("the fit was reached")
    },
    .package = "mlumr"
  )
  seen <- character()
  withCallingHandlers(
    try(if (identical(fun, "mlumr")) {
      mlumr(dat, seed = 1, verbose = FALSE, ...)
    } else {
      stc(dat, n_boot = 0, ...)
    }, silent = TRUE),
    warning = function(w) {
      seen <<- c(seen, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  list(horizon = horizon, warnings = grep("rmst_horizon", seen, value = TRUE))
}

test_that("the default RMST horizon is the shorter follow-up for every baseline", {
  skip_if_not_installed("flexsurv")
  followups <- list(index_first = c(12, 24), comparator_first = c(24, 12),
                    tie = c(18, 18))
  for (case in names(followups)) {
    ends <- followups[[case]]
    dat <- .uneven_followup_data(ends[1], ends[2])
    for (fun in c("mlumr", "stc")) {
      for (distribution in c("weibull", "pexp")) {
        for (aux_by in c(".study", "none")) {
          got <- .resolved_horizon(fun, dat, distribution = distribution,
                                   aux_by = aux_by)
          info <- paste(case, fun, distribution, aux_by)
          expect_identical(got$horizon, min(ends), info = info)
          expect_length(got$warnings, 0L)
        }
      }
    }
  }
})

test_that("a horizon past a follow-up warns once and names the arm", {
  skip_if_not_installed("flexsurv")
  followups <- list(index_first = c(12, 24), comparator_first = c(24, 12),
                    tie = c(18, 18))
  for (case in names(followups)) {
    ends <- stats::setNames(followups[[case]], c("index", "comparator"))
    dat <- .uneven_followup_data(ends[[1]], ends[[2]])
    short <- names(ends)[which.min(ends)]
    long <- setdiff(names(ends), short)
    for (fun in c("mlumr", "stc")) {
      for (distribution in c("weibull", "pexp")) {
        for (aux_by in c(".study", "none")) {
          check <- function(horizon) {
            got <- .resolved_horizon(fun, dat, distribution = distribution,
                                     aux_by = aux_by, rmst_horizon = horizon)
            info <- paste(case, fun, distribution, aux_by, horizon)
            expect_identical(got$horizon, horizon, info = info)
            got$warnings
          }
          # At the shorter follow-up no arm is extrapolated.
          expect_length(check(min(ends)), 0L)
          past_both <- check(max(ends) + 0.01)
          expect_length(past_both, 1L)
          both <- paste0("beyond the follow-up of both arms ",
                         "\\(index %g, comparator %g\\), so both curves ",
                         "extrapolate")
          expect_match(past_both, sprintf(both, ends[["index"]],
                                          ends[["comparator"]]))
          if (case == "tie") next
          one <- paste0("^`rmst_horizon` = %s is beyond the follow-up of the ",
                        "%s arm \\(%g\\), so the RMST extrapolates the %s ",
                        "curve past its data\\.")
          borrow <- sprintf(paste0("Through the shared baseline and the ",
                                   "fitted relationship between the arms, ",
                                   "the %s arm borrows its tail from the %s ",
                                   "arm"), short, long)
          # Just past the shorter follow-up and at the longer one, only the
          # shorter arm is extrapolated.
          for (horizon in c(min(ends) + 0.01, max(ends))) {
            seen <- check(horizon)
            expect_length(seen, 1L)
            expect_match(seen, sprintf(one, format(horizon), short, min(ends),
                                       short))
            if (aux_by == "none") {
              expect_match(seen, borrow, fixed = TRUE)
            } else {
              expect_no_match(seen, "borrows")
            }
          }
        }
      }
    }
  }
})

test_that("a flexible baseline warns once for a horizon that covers its prediction times", {
  dat <- .uneven_followup_data()
  extrapolation <- "beyond the follow-up of|beyond the largest time"
  # The default prediction times end at the longer follow-up, 24, so the
  # horizon warning already names the index arm they extrapolate.
  seen <- .warnings_before_sampling(dat, distribution = "pexp",
                                    rmst_horizon = 24)
  expect_length(grep(extrapolation, seen), 1L)
  expect_match(seen, "follow-up of the index arm \\(12\\)", all = FALSE)
  # Prediction times past the horizon are a cause of their own.
  past <- .warnings_before_sampling(dat, distribution = "pexp",
                                    rmst_horizon = 20, pred_times = c(6, 24))
  expect_length(grep(extrapolation, past), 2L)
  expect_length(grep("Reduce `pred_times`", past), 1L)
  # Without a horizon given, the prediction times are the only cause.
  none <- .warnings_before_sampling(dat, distribution = "pexp")
  expect_length(grep(extrapolation, none), 1L)
  expect_length(grep("Reduce `pred_times`", none), 1L)
})

test_that("the effect table sizes its label column to the longest label", {
  skip_if_not_installed("flexsurv")
  # The column where each row's estimate ends: one column for the table.
  estimate_ends <- function(res) {
    txt <- utils::capture.output(print(res))
    first <- grep("^All effect measures", txt) + 1L
    rows <- txt[seq(first, length.out = nrow(.effect_measures_df(res)))]
    at <- regexpr("-?[0-9]+\\.[0-9]{4}", rows)
    expect_true(all(at > 0))
    at + attr(at, "match.length")
  }
  cox <- naive(sim_survival_data(seed = 2026))
  pexp <- naive(.interval_naive_data())
  weibull <- stc(.uneven_followup_data(), distribution = "weibull",
                 n_boot = 0)
  for (res in list(cox, pexp, weibull)) {
    expect_length(unique(estimate_ends(res)), 1L)
  }
  # The longest label sets the width: no padding past it.
  longest <- max(nchar(.effect_measures_df(pexp)$Measure))
  expect_identical(unique(estimate_ends(pexp)), 2L + longest + 1L + 8L + 1L)
})

test_that("refits replay the stored horizon and warn once per call", {
  dat <- .uneven_followup_data()
  local_mocked_bindings(
    .mlumr_fit_backend = function(engine, model_name, stan_data, ...) {
      .capture_backend_result(.program_variable_names(model_name, stan_data))
    }
  )
  fit_with <- function(...) {
    suppressWarnings(mlumr(dat, distribution = "weibull", chains = 1,
                           iter = 40, warmup = 20, refresh = 0, seed = 1,
                           verbose = FALSE, ...))
  }
  horizon_warnings <- function(expr) {
    seen <- character()
    withCallingHandlers(
      expr,
      warning = function(w) {
        seen <<- c(seen, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    )
    grep("rmst_horizon", seen, value = TRUE)
  }
  replayed <- function(fit) .refit_args(fit, verbose = FALSE)$rmst_horizon
  # The default, the shorter follow-up, is replayed as a number.
  default <- fit_with()
  expect_identical(default$surv_controls$rmst_horizon, 12)
  expect_null(default$surv_controls$rmst_horizon_given)
  expect_identical(replayed(default), 12)
  expect_length(
    horizon_warnings(do.call(mlumr, .refit_args(default, FALSE))), 0L
  )
  # A fit saved under the old default holds the longer follow-up and keeps it.
  old <- default
  old$surv_controls$rmst_horizon <- 24
  expect_identical(replayed(old), 24)
  # A horizon past a follow-up warns once for the whole sensitivity call.
  given <- fit_with(rmst_horizon = 24)
  expect_identical(replayed(given), 24)
  seen <- horizon_warnings(prior_sensitivity(
    given, prior_beta_scales = c(0.5, 1, 2), verbose = FALSE
  ))
  expect_length(seen, 1L)
  expect_match(seen, "follow-up of the index arm \\(12\\)")
  # A follow-up that is not a round number survives the replay exactly.
  sim <- sim_survival_data(seed = 2026)
  shorter <- min(max(sim$ipd$data$.time), max(sim$agd$pseudo_ipd$.time))
  odd <- suppressWarnings(mlumr(sim, distribution = "weibull", chains = 1,
                                iter = 40, warmup = 20, refresh = 0,
                                seed = 1, verbose = FALSE))
  expect_identical(replayed(odd), shorter)
  expect_length(
    horizon_warnings(do.call(mlumr, .refit_args(odd, FALSE))), 0L
  )
})

test_that("every stc() bootstrap resample integrates to the observed horizon", {
  skip_if_not_installed("flexsurv")
  dat <- .uneven_followup_data()
  point <- .stc_survival_point
  horizons <- numeric()
  local_mocked_bindings(.stc_survival_point = function(...) {
    horizons <<- c(horizons, list(...)[[6L]])
    point(...)
  })
  stc(dat, distribution = "weibull", n_boot = 3, seed = 2026)
  expect_identical(horizons, rep(12, 4L))
})

test_that("stc() refuses the knots mlumr() refuses", {
  dat <- .uneven_followup_data()
  # The index arm is followed to 12, so its piece (16, 24] has no data.
  knots <- list(index = list(internal = c(4, 8, 16), boundary = c(0, 24)),
                comparator = list(internal = c(4, 8, 16), boundary = c(0, 24)))
  refusal <- paste0("The index study's M-spline basis has 1 column\\(s\\) ",
                    "with no support .*\\(columns 4\\).* Move or remove the ",
                    "knot that leaves the index study without data in a ",
                    "column's knot interval: \\(16, 24\\] for column 4\\.$")
  expect_error(stc(dat, distribution = "pexp", knots = knots, n_boot = 0),
               refusal)
  local_mocked_bindings(
    .mlumr_fit_backend = function(...) stop("the sampler was reached")
  )
  expect_error(mlumr(dat, distribution = "pexp", knots = knots, seed = 1,
                     verbose = FALSE), refusal)
  # A knot given for a shared baseline is named the same way.
  shared <- list(internal = c(4, 8, 16, 30), boundary = c(0, 40))
  expect_error(mlumr(dat, distribution = "pexp", knots = shared,
                     aux_by = "none", seed = 1, verbose = FALSE),
               "knot interval: \\(30, 40\\] for column 5\\.$")
  # Knots placed automatically are fixed by asking for fewer.
  spec <- .build_mspline_basis(list(internal = c(4, 8, 16),
                                    boundary = c(0, 24)), 0L)
  expect_error(.assert_basis_support(spec, 12, "index"),
               "\\(columns 4\\).*Reduce `n_knots`\\.$")
  knots$index <- list(internal = c(3, 6, 9), boundary = c(0, 12))
  expect_true(is.finite(stc(dat, distribution = "pexp", knots = knots,
                            n_boot = 0)$estimate))
})

test_that("survival STC reports each bootstrap quantity's own replicate count", {
  skip_on_cran()
  skip_if_not_installed("flexsurv")

  # Gompertz: flexsurv admits a negative shape, whereas mlumr()'s Bayesian model
  # does not. Stable log-survival calculations keep the cumulative-hazard ratio
  # finite in the same resamples as the RMST difference.
  dat <- sim_survival_data(seed = 2026, n_ipd = 80, n_agd = 90)
  res <- suppressWarnings(
    stc(dat, distribution = "gompertz", n_boot = 25, seed = 2026))

  # The two quantities are counted separately even when all resamples succeed.
  expect_equal(res$n_boot_ok, 25L)
  expect_equal(res$n_boot_ok_log_chr, res$n_boot_ok)
  expect_true(is.finite(res$log_chr_se))
  expect_gt(res$n_boot_out_of_family, 0L)
  expect_lte(res$n_boot_out_of_family, 25L)
  expect_equal(res$family_par_name, "shape")

  # The parameter-space mismatch remains visible, but there is no spurious
  # warning about failed cumulative-hazard calculations.
  msgs <- character(0)
  withCallingHandlers(
    invisible(stc(dat, distribution = "gompertz", n_boot = 25, seed = 2026)),
    warning = function(w) {
      msgs <<- c(msgs, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  expect_false(any(grepl("Bootstrap successes", msgs, fixed = TRUE)))
  expect_true(any(grepl("outside the parameter space", msgs, fixed = TRUE)))

  # The parameter-space qualification remains visible in the printout.
  expect_output(print(res), "outside mlumr\\(\\)'s 'gompertz' parameter space")

  # A distribution with no sign-constrained parameter reports NA, not zero: the
  # question was never asked, which is not the same as asked and answered no.
  res_w <- suppressWarnings(
    stc(dat, distribution = "weibull", n_boot = 25, seed = 2026))
  expect_true(is.na(res_w$n_boot_out_of_family))
  expect_null(res_w$family_par_name)
  expect_false(grepl("parameter space",
                     paste(utils::capture.output(print(res_w)), collapse = "\n")))
})

# Six index observations at two covariate values and a comparator at the
# second one: the log-link normal model's group means are 10 and 20, so the
# standardized index mean is 20 against a comparator mean of 10. Every
# quantity below is closed form: log mean ratio log(2) with variance
# 1/300 + 1/100 = 1/75 (dispersion 4 on four residual degrees of freedom),
# mean difference 10 with variance 4/3 + 1 = 7/3.
.normal_log_stc_data <- function(unit = 1) {
  ip <- set_ipd(data.frame(trt = "A", x = c(0, 0, 0, 1, 1, 1),
                           y = c(8, 10, 12, 18, 20, 22) * unit),
                treatment = "trt", outcome = "y", covariates = "x",
                family = "normal")
  ag <- set_agd(data.frame(trt = "B", y = 10 * unit, se = unit, n = 40,
                           x_mean = 1),
                treatment = "trt", family = "normal", outcome_mean = "y",
                outcome_se = "se", outcome_n = "n", cov_means = "x_mean",
                cov_types = "binary")
  add_integration(combine_data(ip, ag), n_int = 64, verbose = FALSE,
                  x = distr(qbern, prob = x_mean))
}

test_that("a log-link normal STC is reported on the scale of each field", {
  # Under a log link .stc_normal() puts the log mean ratio in `estimate` and
  # the mean difference in `md`. The printer and the table labeled `estimate`
  # a mean difference, so a difference of 10 was shown as 0.6931.
  z <- stats::qnorm(0.975)
  res <- stc(.normal_log_stc_data(), link = "log")
  expect_equal(res$estimate, log(2), tolerance = 1e-6)
  expect_equal(res$se, sqrt(1 / 75), tolerance = 1e-6)
  expect_equal(res$md, 10, tolerance = 1e-6)
  expect_equal(res$md_se, sqrt(7 / 3), tolerance = 1e-6)
  df <- mlumr:::.effect_measures_df(res)
  expect_identical(df$Measure, c("Log mean ratio", "Mean ratio", "Mean difference"))
  row <- function(m) {
    unlist(df[df$Measure == m, c("Estimate", "SE", "CI_lower", "CI_upper")],
           use.names = FALSE)
  }
  # Every displayed number is the field that defines its estimand.
  expect_equal(row("Log mean ratio"), c(res$estimate, res$se, res$ci_lower, res$ci_upper))
  expect_equal(row("Mean difference"), c(res$md, res$md_se, res$md_lower, res$md_upper))
  expect_equal(row("Mean ratio"), c(exp(res$estimate), NA, exp(res$ci_lower), exp(res$ci_upper)))
  expect_equal(row("Mean difference"), c(10, sqrt(7 / 3), 10 - z * sqrt(7 / 3), 10 + z * sqrt(7 / 3)),
               tolerance = 1e-6)
  for (method in list(print, summary)) {
    txt <- utils::capture.output(method(res))
    expect_match(txt, "^Log Mean Ratio: 0\\.6931 \\(SE: 0\\.1155\\)$", all = FALSE)
    expect_no_match(txt, "^Mean Difference:")
    expect_match(txt, "Mean difference\\s+10\\.0000 \\(SE 1\\.5275\\)", all = FALSE)
  }
  # Multiplying the outcome by 100 leaves the log mean ratio alone and scales
  # the mean difference: a unitless ratio and a quantity in outcome units.
  big <- stc(.normal_log_stc_data(unit = 100), link = "log")
  expect_equal(big$estimate, res$estimate, tolerance = 1e-8)
  dfb <- mlumr:::.effect_measures_df(big)
  expect_equal(dfb$Estimate[dfb$Measure == "Mean difference"], 1000, tolerance = 1e-6)
  expect_equal(dfb$SE[dfb$Measure == "Mean difference"], 100 * sqrt(7 / 3), tolerance = 1e-6)
})

test_that("a log-link normal STC starts from the mean when an outcome is zero", {
  # One zero among positive outcomes. The design is saturated, so the fitted
  # means are the group means, 22 / 3 and 20, and with every comparator
  # patient at x = 1 the log mean ratio is log(20 / 10).
  ag <- set_agd(data.frame(trt = "B", y = 10, se = 1, n = 40, x_mean = 1),
                treatment = "trt", family = "normal", outcome_mean = "y",
                outcome_se = "se", outcome_n = "n", cov_means = "x_mean",
                cov_types = "binary")
  data_with <- function(y) {
    ip <- set_ipd(data.frame(trt = "A", x = c(0, 0, 0, 1, 1, 1), y = y),
                  treatment = "trt", outcome = "y", covariates = "x",
                  family = "normal")
    add_integration(combine_data(ip, ag), n_int = 64, verbose = FALSE,
                    x = distr(qbern, prob = x_mean))
  }
  res <- stc(data_with(c(0, 10, 12, 18, 20, 22)), link = "log")
  expect_equal(unname(exp(coef(res$glm_fit))), c(22 / 3, 60 / 22),
               tolerance = 1e-6)
  expect_equal(res$estimate, log(2), tolerance = 1e-6)
  expect_equal(res$md, 10, tolerance = 1e-6)
  # A mean that is not positive has no logarithm to start from.
  expect_error(stc(data_with(c(0, -1, 0, 1, 0, 0)), link = "log"),
               "mean outcome of the index IPD is 0")
})

test_that("an identity-link STC and naive() keep the mean difference", {
  d <- .normal_log_stc_data()
  id <- stc(d, link = "identity")
  expect_equal(id$estimate, 10, tolerance = 1e-6)
  expect_equal(id$md, id$estimate)
  df <- mlumr:::.effect_measures_df(id)
  expect_identical(df$Measure, "Mean difference")
  expect_equal(df$Estimate, 10, tolerance = 1e-6)
  expect_match(utils::capture.output(print(id)), "^Mean Difference: 10\\.0000", all = FALSE)
  nv <- naive(d)
  expect_null(nv$md)
  dfn <- mlumr:::.effect_measures_df(nv)
  expect_identical(dfn$Measure, "Mean difference")
  expect_equal(dfn$Estimate, nv$estimate)
  expect_equal(nv$estimate, 5)
})

test_that("a v0.1.0 STC result keeps its mean difference under every link", {
  # v0.1.0's .stc_normal() returned y_hat_A - y_B in `estimate` under every
  # link and recorded no `md`, so an object of that shape is read as it was
  # written: a difference of 2 is a difference of 2, not exp(2) = 7.39.
  mk <- function(link) {
    structure(list(family = "normal", link = link, estimate = 2, se = 0.5,
                   ci_lower = 1, ci_upper = 3, conf_level = 0.95,
                   n_index = 10, n_comparator = 10),
              class = c("mlumr_stc", "list"))
  }
  for (lk in c("identity", "log")) {
    df <- mlumr:::.effect_measures_df(mk(lk))
    expect_equal(df$Measure, "Mean difference", info = lk)
    expect_equal(df$Estimate, 2, info = lk)
    expect_false(any(abs(unlist(df[, -1]) - exp(2)) < 1e-6, na.rm = TRUE),
                 info = lk)
    expect_match(utils::capture.output(print(mk(lk))), "^Mean Difference: 2\\.0000",
                 all = FALSE, info = lk)
  }
})

test_that("a boundary comparator arm still carries uncertainty", {
  # With the raw proportion, p(1 - p) = 0 for a zero-event arm, so the
  # comparator contributed no variance: p_comparator_se was 0, its interval
  # collapsed to [0, 0], and the risk-difference SE ignored the comparator
  # entirely, although 0/100 alone is consistent with p up to about 0.03.
  set.seed(2026)
  ip <- set_ipd(data.frame(trt = "A", x = stats::rnorm(100),
                           r = c(rep(1, 50), rep(0, 50))),
                "trt", outcome = "r", covariates = "x", family = "binomial")
  ag <- set_agd(data.frame(trt = "B", r = 0, n = 100, x_mean = 0, x_sd = 1),
                "trt", family = "binomial", outcome_r = "r", outcome_n = "n",
                cov_means = "x_mean", cov_sds = "x_sd",
                cov_types = "continuous")
  res <- suppressWarnings(suppressMessages(naive(combine_data(ip, ag))))

  expect_gt(res$p_comparator_se, 0)
  expect_gt(res$p_comparator_upper, res$p_comparator_lower)
  # The risk-difference SE must exceed the index-only SE, i.e. the comparator
  # actually contributes.
  expect_gt(res$rd_se, res$p_index_se)
})

test_that("the naive effect SE does not depend on how AgD rows are tabulated", {
  # bound_probability() shifts a boundary arm by min_count / (n + 2 min_count),
  # which depends on that row's n. Applied per row, splitting one aggregate arm
  # into two identical halves moved the standard error by a factor of 1.40 on
  # the same data while leaving the estimate unchanged.
  set.seed(2026)
  mk <- function(agd) {
    ip <- set_ipd(data.frame(trt = "A", x = stats::rnorm(100),
                             r = c(rep(1, 50), rep(0, 50))),
                  "trt", outcome = "r", covariates = "x", family = "binomial")
    ag <- set_agd(agd, "trt", family = "binomial", outcome_r = "r",
                  outcome_n = "n", cov_means = "x_mean", cov_sds = "x_sd",
                  cov_types = "continuous")
    suppressWarnings(suppressMessages(naive(combine_data(ip, ag))))
  }
  one <- mk(data.frame(trt = "B", r = 0, n = 100, x_mean = 0, x_sd = 1))
  two <- mk(data.frame(trt = "B", r = c(0, 0), n = c(50, 50),
                       x_mean = c(0, 0), x_sd = c(1, 1)))

  expect_equal(one$estimate, two$estimate)
  expect_equal(one$se, two$se)
  expect_equal(one$rd_se, two$rd_se)
})

test_that("heterogeneous comparator strata keep their row-level variance", {
  # The boundary correction must not become a pooled binomial. Two equal strata
  # at 0.1 and 0.9 have variance sum(w^2 p(1-p)/n) = 9e-4, while the pooled
  # form p_bar(1 - p_bar)/N gives 2.5e-3 and inflates every interval it feeds.
  set.seed(2026)
  ip <- set_ipd(data.frame(trt = "A", x = stats::rnorm(100),
                           r = c(rep(1, 50), rep(0, 50))),
                "trt", outcome = "r", covariates = "x", family = "binomial")
  ag <- set_agd(data.frame(trt = "B", r = c(5, 45), n = c(50, 50),
                           x_mean = c(0, 0), x_sd = c(1, 1)),
                "trt", family = "binomial", outcome_r = "r", outcome_n = "n",
                cov_means = "x_mean", cov_sds = "x_sd",
                cov_types = "continuous")
  res <- suppressWarnings(suppressMessages(naive(combine_data(ip, ag))))

  row_level <- sum(c(0.5, 0.5)^2 * c(0.1, 0.9) * c(0.9, 0.1) / 50)
  expect_equal(res$p_comparator_se^2, row_level, tolerance = 1e-8)
  expect_lt(res$p_comparator_se^2, 0.5 * 0.5 / 100)   # not the pooled form
})

test_that("a boundary index arm also keeps its uncertainty", {
  # p_index_se used the raw proportion, so an all-events IPD arm contributed
  # no variance and its interval collapsed to a point.
  set.seed(2026)
  ip <- set_ipd(data.frame(trt = "A", x = stats::rnorm(60), r = rep(1, 60)),
                "trt", outcome = "r", covariates = "x", family = "binomial")
  ag <- set_agd(data.frame(trt = "B", r = 20, n = 100, x_mean = 0, x_sd = 1),
                "trt", family = "binomial", outcome_r = "r", outcome_n = "n",
                cov_means = "x_mean", cov_sds = "x_sd",
                cov_types = "continuous")
  res <- suppressWarnings(suppressMessages(naive(combine_data(ip, ag))))

  expect_gt(res$p_index_se, 0)
  expect_gt(res$p_index_upper, res$p_index_lower)
})

test_that("survival STC accepts a covariate name that cannot be backtick-quoted", {
  # The formula was pasted together as text with each name wrapped in
  # backticks, so a name containing one produced a string that does not parse
  # and the fit failed on a column the setup layer had already accepted.
  set.seed(2026)
  n <- 120
  ipd <- data.frame(
    `a\`ge` = stats::rnorm(n),
    .time = stats::rexp(n, rate = exp(-1)),
    .status = stats::rbinom(n, 1, 0.85),
    check.names = FALSE
  )
  pseudo <- data.frame(.time = stats::rexp(80, rate = exp(-0.9)),
                       .status = stats::rbinom(80, 1, 0.85))
  comp <- data.frame(`a\`ge` = stats::rnorm(80), check.names = FALSE)

  res <- .stc_survival_point(ipd, pseudo, "a`ge", comp, "weibull",
                             horizon = 3)
  expect_true(is.finite(res$rmst_index))
  expect_true(is.finite(res$rmst_diff))
})

test_that("the naive Cox comparison refuses an event-free arm", {
  skip_if_not_installed("flexsurv")
  # coxph() warns and returns NA or a diverging coefficient when one arm has no
  # events; that was packaged as an ordinary hazard ratio with an interval.
  set.seed(2026)
  n <- 60
  ipd <- data.frame(trt = "A", time = stats::rexp(n, 0.2),
                    status = rep(0L, n), age = stats::rnorm(n))
  agd <- data.frame(trt = "B", time = stats::rexp(50, 0.3),
                    status = stats::rbinom(50, 1, 0.8))
  agd$age_mean <- 0.1
  agd$age_sd <- 1
  dat <- combine_data(
    set_ipd(ipd, "trt", covariates = "age", family = "survival",
            time = "time", status = "status"),
    set_agd_surv(agd, "trt", time = "time", status = "status",
                 cov_means = "age_mean", cov_sds = "age_sd",
                 cov_types = "continuous")
  )
  dat <- suppressWarnings(add_integration(
    dat, n_int = 8, verbose = FALSE,
    age = distr(qnorm, mean = age_mean, sd = age_sd)
  ))
  expect_error(suppressWarnings(suppressMessages(naive(dat))),
               "at least one event in each arm")
  # Same defect in the parametric benchmark: flexsurvreg() returns
  # optimizer-boundary parameters with a warning rather than failing, so the
  # RMST difference looked ordinary.
  expect_error(suppressWarnings(suppressMessages(stc(dat, n_boot = 0L))),
               "at least one event in each arm")
})

test_that("a non-converged flexsurv fit is a failed fit", {
  # flexsurvreg() warns rather than failing when the optimizer stops at a
  # boundary, so the estimates were summarized as an ordinary RMST and the
  # bootstrap counted such refits among its successes.
  fake <- list(opt = list(convergence = 1L),
               res = matrix(c(1, 2), ncol = 1, dimnames = list(NULL, "est")))
  expect_error(.validate_flexsurv_fit(fake, "index"), "did not converge")

  fake$opt$convergence <- 0L
  fake$res <- matrix(c(1, NA_real_), ncol = 1, dimnames = list(NULL, "est"))
  expect_error(.validate_flexsurv_fit(fake, "index"), "non-finite parameter")

  fake$res <- matrix(c(1, 2), ncol = 1, dimnames = list(NULL, "est"))
  fake$cov <- matrix(c(1, Inf, Inf, 1), 2, 2)
  expect_error(.validate_flexsurv_fit(fake, "comparator"), "non-finite")

  # Finite is not the same as usable: a converged optimizer at a saddle or
  # boundary point yields a finite but non-positive-definite covariance.
  fake$cov <- matrix(c(1, 2, 2, 1), 2, 2)   # eigenvalues 3 and -1
  expect_error(.validate_flexsurv_fit(fake, "index"), "not positive definite")
  fake$cov <- matrix(c(0, 0, 0, 1), 2, 2)   # a zero variance
  expect_error(.validate_flexsurv_fit(fake, "index"), "not positive definite")

  fake$cov <- diag(2)
  expect_true(.validate_flexsurv_fit(fake, "index"))
})

test_that("medians under delayed entry say what they are conditional on", {
  dat <- sim_survival_data(seed = 2026)
  expect_no_warning(naive(dat))
  before <- naive(dat)
  dat$ipd$data$.delay_time <- 1
  dat$ipd$data$.time <- dat$ipd$data$.time + 1
  expect_warning(res <- naive(dat),
                 "index arm (nobody at risk from 0 to 1)", fixed = TRUE)
  expect_equal(res$median_index, before$median_index + 1)
})
