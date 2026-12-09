# Compare every summarized quantity, not just the posterior mean: a transported
# implementation can reproduce the mean while returning a wrong SD or wrong
# quantiles, and a mean-only assertion passes anyway.
expect_summary_equal <- function(target, reference, info = NULL) {
  cols <- intersect(names(reference), names(target))
  cols <- cols[vapply(reference[cols], is.numeric, logical(1))]
  testthat::expect_gt(length(cols), 1L)
  for (cl in cols) {
    testthat::expect_equal(target[[cl]], reference[[cl]], tolerance = 1e-6,
                           info = paste(info, cl))
  }
}

# The comparator population of a fit is the integration points of its
# aggregate rows, read here on the original covariate scale. Stacking them is
# the same population only when the rows carry equal weight, as the single
# aggregate row of every fit below does.
comparator_points <- function(dat) {
  pts <- dat$integration_points
  covs <- dat$covariates
  do.call(rbind, lapply(seq_len(dim(pts)[1]), function(k) {
    as.data.frame(matrix(pts[k, , ], ncol = length(covs),
                         dimnames = list(NULL, covs)))
  }))
}

# The two routes list their rows in the same order once sorted by the keys a
# frame has, so a row cannot be compared with its neighbor.
route_order <- function(d) {
  keys <- intersect(c("effect", "treatment", "time"), names(d))
  d[do.call(order, unname(as.list(d[keys]))), , drop = FALSE]
}

# A fit's own population fed back as `newdata` must give that population's
# values. The built-in values are the Stan program's generated quantities and
# the `newdata` values are recomputed in R from the parameter draws, so a
# covariate centered twice or a coefficient taken from the wrong treatment
# shows up here as a disagreement.
#
# The built-in means are required to be finite first: `expect_equal()` passes
# on NA against NA, so two routes that both stopped producing numbers would
# otherwise agree.
expect_population_reproduced <- function(fit, newdata, population, types,
                                         label = "") {
  for (ty in types) {
    info <- paste(label, population, ty)
    built <- suppressMessages(predict(fit, population = population, type = ty))
    moved <- suppressMessages(predict(fit, newdata = newdata, type = ty))
    expect_true(all(is.finite(built$mean)), info = info)
    expect_equal(nrow(moved), nrow(built), info = info)
    expect_summary_equal(route_order(moved), route_order(built), info = info)
  }
  info <- paste(label, population, "effects")
  built <- suppressMessages(marginal_effects(fit, population = population))
  moved <- suppressMessages(marginal_effects(fit, newdata = newdata))
  expect_true(all(is.finite(built$mean)), info = info)
  expect_identical(sort(moved$effect), sort(built$effect), info = info)
  expect_summary_equal(route_order(moved), route_order(built), info = info)
}

surv_types <- c("survival", "cumhaz", "hazard", "loghr", "rmst", "median")

# Two covariates whose means sit away from zero, so the centering applied at
# fit time is far from a no-op, and one aggregate row.
population_data <- function(family) {
  set.seed(2026)
  n <- 200
  x <- data.frame(age = stats::rnorm(n, 1), bmi = stats::rnorm(n, -0.5))
  lp <- -0.3 + 0.5 * (x$age - 1) - 0.3 * (x$bmi + 0.5)
  ipd <- cbind(trt = "A", x)
  agd <- data.frame(trt = "B", age_mean = 1.4, age_sd = 1.2,
                    bmi_mean = -0.8, bmi_sd = 0.8, n = 300)
  covs <- c("age_mean", "bmi_mean")
  sds <- c("age_sd", "bmi_sd")
  if (family == "binomial") {
    ipd$y <- stats::rbinom(n, 1, stats::plogis(lp))
    agd$r <- 140
    i <- set_ipd(ipd, "trt", "y", c("age", "bmi"))
    a <- set_agd(agd, "trt", outcome_n = "n", outcome_r = "r",
                 cov_means = covs, cov_sds = sds)
  } else if (family == "normal") {
    ipd$y <- stats::rnorm(n, 2 + lp)
    agd$m <- 2.2
    agd$se <- 0.07
    i <- set_ipd(ipd, "trt", "y", c("age", "bmi"), family = "normal")
    a <- set_agd(agd, "trt", family = "normal", outcome_mean = "m",
                 outcome_se = "se", outcome_n = "n", cov_means = covs,
                 cov_sds = sds)
  } else {
    ipd$E <- stats::runif(n, 0.5, 2)
    ipd$y <- stats::rnbinom(n, size = 2, mu = ipd$E * exp(lp))
    agd$r <- 280
    agd$E <- 380
    i <- set_ipd(ipd, "trt", "y", c("age", "bmi"), family = family,
                 exposure = "E")
    a <- set_agd(agd, "trt", family = family, outcome_n = "n",
                 outcome_r = "r", outcome_E = "E", cov_means = covs,
                 cov_sds = sds)
  }
  # Fewer points than the package heuristic asks for: the two routes average
  # over the same points, so the accuracy of the integral does not matter.
  suppressWarnings(add_integration(
    combine_data(i, a), n_int = 32, verbose = FALSE,
    age = distr(qnorm, mean = age_mean, sd = age_sd),
    bmi = distr(qnorm, mean = bmi_mean, sd = bmi_sd)
  ))
}

# The two routes agree draw by draw, so the chain need not converge: one short
# chain is enough, and the checks on finite built-in values guard against a
# chain too short to give numbers. Short chains raise convergence warnings,
# and a relaxed fit to one aggregate row warns that its comparator slopes rest
# on the prior. Neither bears on whether the two routes agree for the draws
# there are, so only the fit is silenced; a warning from the prediction routes
# still shows.
short_fit <- function(fit_fun, ...) {
  suppressWarnings(suppressMessages(
    fit_fun(..., chains = 1, iter = 60, warmup = 40, seed = 2026)
  ))
}

fit_population_data <- function(dat, model, link) {
  short_fit(mlumr, dat, model = model, link = link, refresh = 0)
}

# Tests for ML-UMR paper-compliance features:
#  - arbitrary target-population transport via newdata (g-computation)
#  - subgroup-AgD identification of the relaxed model's beta_comparator
# Require Stan; skipped on CRAN.

test_that("transport to newdata = index covariates reproduces the index population", {
  skip_on_cran()

  set.seed(2026)
  n <- 200
  ipd <- data.frame(trt = "A", y = stats::rbinom(n, 1, 0.4),
                    age = stats::rnorm(n), bmi = stats::rnorm(n))
  agd <- data.frame(trt = "B", n_total = 300, n_events = 130,
                    age_mean = 0.3, age_sd = 1, bmi_mean = 0.2, bmi_sd = 1)
  dat <- combine_data(
    set_ipd(ipd, "trt", "y", c("age", "bmi")),
    set_agd(agd, "trt", outcome_n = "n_total", outcome_r = "n_events",
            cov_means = c("age_mean", "bmi_mean"), cov_sds = c("age_sd", "bmi_sd"))
  )
  dat <- add_integration(dat, n_int = 32, verbose = FALSE,
                         age = distr(qnorm, mean = age_mean, sd = age_sd),
                         bmi = distr(qnorm, mean = bmi_mean, sd = bmi_sd))
  fit <- mlumr(dat, chains = 2, iter = 600, warmup = 300, seed = 2026, refresh = 0)

  ipd_cov <- ipd[, c("age", "bmi")]
  me_idx <- marginal_effects(fit, population = "index")
  me_tgt <- suppressMessages(marginal_effects(fit, newdata = ipd_cov))
  # g-computation over the IPD covariates == the Stan index generated quantities.
  for (eff in c("LOR", "RD", "RR")) {
    tg <- me_tgt[me_tgt$effect == eff, , drop = FALSE]
    ix <- me_idx[me_idx$effect == eff, , drop = FALSE]
    expect_equal(nrow(tg), 1L, info = eff)
    expect_equal(nrow(ix), 1L, info = eff)
    expect_summary_equal(tg, ix, info = eff)
  }
  expect_true(all(me_tgt$population == "Target"))

  pr_idx <- predict(fit, population = "index")
  pr_tgt <- predict(fit, newdata = ipd_cov)
  expect_equal(nrow(pr_tgt), nrow(pr_idx))
  expect_equal(pr_tgt$treatment, pr_idx$treatment)
  expect_summary_equal(pr_tgt, pr_idx, info = "response")

  # A genuinely different target shifts the standardized effect. Require the
  # shifted value to be a single finite number first: `all.equal()` returns a
  # message rather than TRUE when either side is NA or NaN, so the inequality
  # alone is also satisfied by a `newdata` path that has stopped producing
  # numbers at all.
  shifted <- data.frame(age = ipd$age + 3, bmi = ipd$bmi)
  me_shift <- suppressMessages(marginal_effects(fit, newdata = shifted, effect = "rd"))
  expect_equal(nrow(me_shift), 1L)
  expect_true(is.finite(me_shift$mean))
  expect_true(is.finite(me_shift$sd))
  rd_idx <- me_idx$mean[me_idx$effect == "RD"]
  expect_false(isTRUE(all.equal(me_shift$mean, rd_idx)))
  # The risk difference is a probability contrast, so a standardized value
  # outside [-1, 1] would be a broken calculation rather than a shifted one.
  expect_gte(me_shift$mean, -1)
  expect_lte(me_shift$mean, 1)

  # Both populations, on both prediction scales, reusing the fit above.
  expect_population_reproduced(fit, ipd_cov, "index", c("response", "link"))
  expect_population_reproduced(fit, comparator_points(dat), "comparator",
                               c("response", "link"))
})

test_that("survival transport (RMST) to newdata = index covariates matches index", {
  skip_on_cran()

  dat <- sim_survival_data(seed = 2026, n_ipd = 120, n_agd = 120, n_int = 32)
  fit <- fit_survival_test(dat, distribution = "weibull")
  ipd_cov <- dat$ipd$data[, dat$covariates]

  ri <- predict(fit, population = "index", type = "rmst")
  rt <- predict(fit, newdata = ipd_cov, type = "rmst")
  # merge() inner-joins, so a transported row that went missing would be
  # dropped before the comparison and the survivors would still match. Assert
  # the keys and the cardinality first.
  expect_equal(nrow(rt), nrow(ri))
  expect_setequal(rt$treatment, ri$treatment)
  ord_t <- order(rt$treatment)
  ord_i <- order(ri$treatment)
  expect_summary_equal(rt[ord_t, , drop = FALSE], ri[ord_i, , drop = FALSE],
                       info = "rmst")

  # RMST differences and time-specific marginal HRs both standardize to the
  # target covariate distribution. The latter is population-specific because
  # hazard ratios are non-collapsible.
  rd_idx <- marginal_effects(fit, population = "index", effect = "rmstd")
  rd_tgt <- marginal_effects(fit, newdata = ipd_cov, effect = "rmstd")
  expect_equal(rd_tgt$mean[1], rd_idx$mean[1], tolerance = 1e-6)
  hr_idx <- suppressMessages(
    marginal_effects(fit, population = "index", effect = "hr")
  )
  hr_tgt <- suppressMessages(
    marginal_effects(fit, newdata = ipd_cov, effect = "hr")
  )
  expect_equal(hr_tgt$mean[1], hr_idx$mean[1], tolerance = 1e-6)
  expect_equal(hr_tgt$at_time[1], hr_idx$at_time[1])

  # Every prediction type and effect, in both populations, from the same fit.
  # Each study keeps its own baseline here, so the comparator population also
  # checks that each treatment carries its own study's shape.
  expect_population_reproduced(fit, ipd_cov, "index", surv_types)
  expect_population_reproduced(fit, comparator_points(dat), "comparator",
                               surv_types)
})

test_that("shared baseline shapes: the target HR is the same estimand as index", {
  skip_on_cran()

  # `aux_by = "none"` is essential here, not incidental. With the default
  # ".study" both routes evaluate the marginal hazard ratio at pred_times[1] and
  # agree whatever the target route does, so the same test written the obvious
  # way proves nothing. With shared shapes the baseline cancels and the built-in
  # scalar is the closed-form t -> 0 limit, which is the estimand the target
  # route has to reproduce when it standardizes to the IPD covariates.
  dat <- sim_survival_data(seed = 2026, n_ipd = 120, n_agd = 120, n_int = 32)
  fit <- fit_survival_test(dat, distribution = "weibull", aux_by = "none")
  ipd_cov <- dat$ipd$data[, dat$covariates]

  hr_idx <- suppressMessages(
    marginal_effects(fit, population = "index", effect = "hr")
  )
  hr_tgt <- suppressMessages(
    marginal_effects(fit, newdata = ipd_cov, effect = "hr")
  )
  expect_equal(hr_tgt$mean[1], hr_idx$mean[1], tolerance = 1e-6)
  expect_equal(hr_tgt$at_time[1], 0)
  expect_equal(hr_idx$at_time[1], 0)

  # The evaluation time is not a knob when the shapes are shared, on either
  # route: there is no grid point to snap to. Both routes accept the one time
  # that is true, 0, and reject any other, so the same call behaves the same
  # way whether or not `newdata` is supplied.
  expect_error(
    suppressMessages(marginal_effects(fit, newdata = ipd_cov, effect = "hr",
                                      at_time = 2)),
    "different baseline shapes"
  )
  expect_error(
    suppressMessages(marginal_effects(fit, population = "index",
                                      effect = "hr", at_time = 2)),
    "different baseline shapes"
  )
  expect_equal(
    suppressMessages(marginal_effects(fit, population = "index", effect = "hr",
                                      at_time = 0))$mean[1],
    hr_idx$mean[1]
  )
  expect_equal(
    suppressMessages(marginal_effects(fit, newdata = ipd_cov, effect = "hr",
                                      at_time = 0))$mean[1],
    hr_tgt$mean[1]
  )

  # `tr` is no longer an alias for `hr` on either route. This is a
  # proportional-hazards fit, so the hazard ratio is the scalar it has and the
  # error says so rather than quietly returning it under the other name.
  expect_error(
    suppressMessages(
      marginal_effects(fit, newdata = ipd_cov, effect = "tr")
    ),
    "proportional-hazards"
  )

  # With the shared baseline, every prediction type and effect in both
  # populations, from the same fit.
  expect_population_reproduced(fit, ipd_cov, "index", surv_types)
  expect_population_reproduced(fit, comparator_points(dat), "comparator",
                               surv_types)
})

test_that("newdata reproduces both populations: relaxed probit binomial", {
  skip_on_cran()

  dat <- population_data("binomial")
  fit <- fit_population_data(dat, "relaxed", "probit")
  ipd_cov <- dat$ipd$data[, dat$covariates]
  expect_population_reproduced(fit, ipd_cov, "index", c("response", "link"))
  expect_population_reproduced(fit, comparator_points(dat), "comparator",
                               c("response", "link"))
})

test_that("newdata reproduces both populations: normal, both links", {
  skip_on_cran()

  dat <- population_data("normal")
  ipd_cov <- dat$ipd$data[, dat$covariates]
  # The identity link under SPFA and the log link under the relaxed model.
  for (spec in list(c("spfa", "identity"), c("relaxed", "log"))) {
    fit <- fit_population_data(dat, spec[1], spec[2])
    label <- paste(spec, collapse = " ")
    expect_population_reproduced(fit, ipd_cov, "index",
                                 c("response", "link"), label)
    expect_population_reproduced(fit, comparator_points(dat), "comparator",
                                 c("response", "link"), label)
  }
})

test_that("newdata reproduces both populations: Poisson and negative binomial", {
  skip_on_cran()

  # The same overdispersed counts under both families (the seed is reset).
  for (spec in list(c("poisson", "spfa"), c("negbinomial", "relaxed"))) {
    dat <- population_data(spec[1])
    ipd_cov <- dat$ipd$data[, dat$covariates]
    fit <- fit_population_data(dat, spec[2], "log")
    label <- paste(spec, collapse = " ")
    expect_population_reproduced(fit, ipd_cov, "index",
                                 c("response", "link"), label)
    expect_population_reproduced(fit, comparator_points(dat), "comparator",
                                 c("response", "link"), label)
  }
})

test_that("newdata reproduces both populations: relaxed M-spline baseline", {
  skip_on_cran()

  # Smaller than the parametric data above: agreement between the routes does
  # not depend on the sample size, and the spline likelihood is the costly one.
  dat <- sim_survival_data(seed = 2026, n_ipd = 60, n_agd = 60, n_int = 16)
  ipd_cov <- dat$ipd$data[, dat$covariates]
  # A baseline per study. The shared baseline is covered by the Weibull
  # `aux_by = "none"` test above.
  fit <- short_fit(fit_survival_test, dat, model = "relaxed",
                   distribution = "mspline", aux_by = ".study")
  expect_population_reproduced(fit, ipd_cov, "index", surv_types, "mspline")
  expect_population_reproduced(fit, comparator_points(dat), "comparator",
                               surv_types, "mspline")
})

test_that("transported frames have the same shape as their built-in twins", {
  skip_on_cran()

  dat <- sim_survival_data(seed = 2026, n_ipd = 120, n_agd = 120, n_int = 32)
  fit <- fit_survival_test(dat, distribution = "weibull")
  ipd_cov <- dat$ipd$data[, dat$covariates]

  # Scalar predictions: long, with `population`, `value` and (for RMST) the
  # horizon as a column rather than an attribute.
  for (ty in c("rmst", "median")) {
    raw_idx <- suppressMessages(
      predict(fit, population = "index", type = ty, summary = FALSE)
    )
    raw_tgt <- suppressMessages(
      predict(fit, newdata = ipd_cov, type = ty, summary = FALSE)
    )
    expect_equal(names(raw_tgt), names(raw_idx), info = ty)
    expect_false(is.null(raw_tgt$value), info = ty)
    sum_idx <- suppressMessages(predict(fit, population = "index", type = ty))
    sum_tgt <- suppressMessages(predict(fit, newdata = ipd_cov, type = ty))
    expect_equal(names(sum_tgt), names(sum_idx), info = ty)
  }

  # Curves: the label columns come first on both routes, and the default
  # survival curve starts at the origin.
  for (ty in c("survival", "cumhaz", "hazard")) {
    raw_idx <- suppressMessages(
      predict(fit, population = "index", type = ty, summary = FALSE)
    )
    raw_tgt <- suppressMessages(
      predict(fit, newdata = ipd_cov, type = ty, summary = FALSE)
    )
    expect_equal(names(raw_tgt), names(raw_idx), info = ty)
  }
  expect_true("t_0" %in% names(suppressMessages(
    predict(fit, newdata = ipd_cov, type = "survival", summary = FALSE)
  )))

  # `times` is refused for scalar summaries on both routes, not ignored.
  expect_error(
    suppressMessages(predict(fit, newdata = ipd_cov, type = "rmst",
                             times = c(1, 2))),
    "scalar summary"
  )

  # Raw effect draws carry the same column names, `_target` in place of
  # `_index`, so a caller can reach the same quantity by the same name.
  eff_tgt <- suppressMessages(
    marginal_effects(fit, newdata = ipd_cov, effect = "rmstd", summary = FALSE)
  )
  expect_equal(names(eff_tgt), "rmst_diff_target")
  eff_sum <- suppressMessages(
    marginal_effects(fit, newdata = ipd_cov, effect = "rmstd")
  )
  eff_idx <- marginal_effects(fit, population = "index", effect = "rmstd")
  expect_equal(names(eff_sum), names(eff_idx))

  # Asking for a few times must give the same answers as asking for all of
  # them. The transported hazard and log-HR routes evaluate only the requested
  # times, and the basis matrices carry one row per fitted time, so the row and
  # the time have to be selected together; getting that wrong would silently
  # evaluate the wrong times. Reuses the fit above rather than sampling again:
  # every extra fit in this file is another chance to hit the CmdStan CSV race.
  want <- fit$pred_times[c(2L, 5L)]
  for (ty in c("hazard", "loghr")) {
    full <- suppressMessages(predict(fit, newdata = ipd_cov, type = ty))
    part <- suppressMessages(predict(fit, newdata = ipd_cov, type = ty,
                                     times = want))
    expect_equal(sort(unique(part$time)), sort(want), info = ty)
    keep <- full[full$time %in% want, , drop = FALSE]
    expect_equal(part$mean, keep$mean, tolerance = 1e-10, info = ty)
  }
})

test_that("relaxed model: joint subgroup AgD identifies beta_comparator from data", {
  skip_on_cran()

  # Comparator population split into 3 joint subgroups with a strong covariate
  # gradient in the event rate (logit increasing in age): this identifies
  # beta_comparator[age] from the subgroup variation (L_AgD = prod_s L_{AgD,s}).
  set.seed(2026)
  n <- 200
  ipd <- data.frame(trt = "A", y = stats::rbinom(n, 1, 0.4), age = stats::rnorm(n))
  sub <- data.frame(
    trt = "B",
    n_total = c(100, 100, 100),
    n_events = c(20, 40, 65),                # rising event rate across subgroups
    age_mean = c(-1.0, 0.0, 1.0),            # rising covariate mean
    age_sd = c(0.5, 0.5, 0.5)
  )
  dat <- combine_data(
    set_ipd(ipd, "trt", "y", "age"),
    set_agd(sub, "trt", outcome_n = "n_total", outcome_r = "n_events",
            cov_means = "age_mean", cov_sds = "age_sd")
  )
  dat <- add_integration(dat, n_int = 32, verbose = FALSE,
                         age = distr(qnorm, mean = age_mean, sd = age_sd))

  fit <- mlumr(dat, model = "relaxed", chains = 2, iter = 800, warmup = 400,
               seed = 2026, refresh = 0)
  bc <- fit$draws[["beta_comparator[1]"]]
  expect_false(is.null(bc))
  # Data (subgroups) inform beta_comparator: posterior is tighter than the
  # default prior (sd 2.5) and recovers the positive age gradient.
  expect_lt(stats::sd(bc), 2.5)
  expect_gt(mean(bc), 0)
})

test_that("a numeric treatment label survives the synthetic origin row", {
  # The origin row overwrote every numeric column with the origin value, so a
  # numerically-labelled treatment became "1" on its own t = 0 row.
  values <- list(matrix(c(0.9, 0.8), nrow = 1), matrix(c(0.7, 0.6), nrow = 1))
  cells <- data.frame(treatment = c(10, 20), population = "Index")
  out <- mlumr:::.surv_result_frame(
    values, cells, type = "survival", summary = TRUE,
    probs = c(0.025, 0.975), times_out = c(1, 2), origin = 1
  )
  origin_rows <- out[out$time == 0, , drop = FALSE]
  expect_setequal(origin_rows$treatment, c(10, 20))
  expect_true(all(origin_rows$mean == 1))
})

test_that("survival predictions survive a numeric treatment label", {
  skip_on_cran()
  # set_ipd()/set_agd() store labels as character, but a data object built
  # elsewhere may carry numeric ones. The shared-frame refactor built the
  # label column with vapply(character(1)), which rejects those before any
  # prediction is assembled.
  dat <- sim_survival_data(seed = 2026, n_ipd = 120, n_agd = 120, n_int = 32)
  dat$index_treatment <- 1
  dat$comparator_treatment <- 0
  fit <- fit_survival_test(dat, distribution = "weibull")

  pr <- suppressMessages(predict(fit, population = "index", type = "survival"))
  expect_setequal(unique(pr$treatment), c(0, 1))
  expect_true(all(is.finite(pr$mean)))
  # The synthetic origin row must not take the origin value as its label.
  origin <- pr[pr$time == 0, , drop = FALSE]
  expect_setequal(origin$treatment, c(0, 1))
  expect_true(all(origin$mean == 1))
})
