# Plot methods return ggplot objects, and the classed result objects remain
# data.frame subclasses (backward compatible). Structural tests on small
# hand-built classed objects -> no Stan fit needed, CRAN-fast.

test_that("classed result objects are still data.frames", {
  me <- mlumr:::.mlumr_result(
    data.frame(variable = "lor_index", effect = "LOR", population = "Index",
               mean = 0.2, sd = 0.1, q2.5 = 0, q50 = 0.2, q97.5 = 0.4),
    "mlumr_marginal_effects", family = "binomial")
  expect_s3_class(me, "mlumr_marginal_effects")
  expect_s3_class(me, "data.frame")
  expect_equal(me$mean, 0.2)
  expect_identical(attr(me, "family"), "binomial")
})

test_that("plot.mlumr_marginal_effects returns a ggplot", {
  me <- mlumr:::.mlumr_result(
    data.frame(variable = c("lor_index", "lor_comparator", "rr_index", "rr_comparator"),
               effect = c("LOR", "LOR", "RR", "RR"),
               population = rep(c("Index", "Comparator"), 2),
               mean = c(0.2, 0.3, 1.2, 1.3), sd = 0.1,
               q2.5 = c(0, 0.1, 0.9, 1.0), q50 = c(0.2, 0.3, 1.2, 1.3),
               q97.5 = c(0.4, 0.5, 1.6, 1.7)),
    "mlumr_marginal_effects", family = "binomial")
  p <- plot(me)
  expect_s3_class(p, "ggplot")
  expect_no_error(ggplot2::ggplot_build(p))
})

test_that("plot.mlumr_prediction handles curve and scalar types", {
  surv <- mlumr:::.mlumr_result(
    data.frame(treatment = rep(c("A", "B"), each = 3), population = "Comparator",
               time = rep(1:3, 2), mean = c(.9, .7, .5, .95, .8, .6), sd = 0.05,
               q2.5 = c(.8, .6, .4, .9, .7, .5), q50 = c(.9, .7, .5, .95, .8, .6),
               q97.5 = c(.95, .8, .6, .99, .9, .7)),
    "mlumr_prediction", ptype = "survival")
  expect_s3_class(plot(surv), "ggplot")
  expect_no_error(ggplot2::ggplot_build(plot(surv)))

  lhr <- mlumr:::.mlumr_result(
    data.frame(population = "Comparator", time = 1:3, mean = c(.1, .2, .3),
               sd = .05, q2.5 = c(0, .1, .2), q50 = c(.1, .2, .3), q97.5 = c(.2, .3, .4)),
    "mlumr_prediction", ptype = "loghr")
  expect_s3_class(plot(lhr), "ggplot")
  expect_no_error(ggplot2::ggplot_build(plot(lhr)))

  rmst <- mlumr:::.mlumr_result(
    data.frame(treatment = c("A", "B"), population = "Comparator",
               mean = c(20, 24), sd = 2, q2.5 = c(16, 20), q50 = c(20, 24),
               q97.5 = c(24, 28)),
    "mlumr_prediction", ptype = "rmst")
  expect_s3_class(plot(rmst), "ggplot")
  expect_no_error(ggplot2::ggplot_build(plot(rmst)))
})

test_that("plot.mlumr_conditional_effects renders, not just constructs", {
  ce <- mlumr:::.mlumr_result(
    data.frame(profile = 1:3, effect = "HR", mean = c(.2, .4, .3), sd = .1,
               q2.5 = c(0, .2, .1), q50 = c(.2, .4, .3), q97.5 = c(.4, .6, .5)),
    "mlumr_conditional_effects", family = "survival")
  p <- plot(ce)
  expect_s3_class(p, "ggplot")
  # Regression guard: the credible-interval layer must map to columns that are
  # in the plot data. Building the plot exercises the aesthetics; a stale `.lo`
  # / `.hi` reference (assigned after ggplot() captured the data) errored here.
  expect_no_error(ggplot2::ggplot_build(p))
})

test_that("plot_prior_posterior is exported and validates its input", {
  expect_error(plot_prior_posterior(list()), regexp = "mlumr_fit|combine_data|fit")
})

test_that("geom_km() rejects left/interval-censored data (right-censored only)", {
  dat <- sim_survival_data(seed = 2026, n_ipd = 40, n_agd = 40, n_int = 8)
  expect_s3_class(geom_km(dat)[[1]], "ggproto")
  dat_left <- dat
  dat_left$ipd$data$.status[1] <- 2L
  expect_error(geom_km(dat_left), "left- or interval-censored")
  dat_interval <- dat
  dat_interval$ipd$data$.status[1] <- 3L
  expect_error(geom_km(dat_interval), "left- or interval-censored")
})

# Four index individuals and a comparator of four, through the public route.
# `kind` sets the second index observation: an exact event at 2, an interval
# event in (2, 2.5], or a left-censored one at 2. The comparator is always
# right-censored or exact, with the closed-form KM 3/4, 1/2, 1/2, 0.
.km_mixed_data <- function(kind = c("right", "interval", "left")) {
  kind <- match.arg(kind)
  lo <- c(1, 2, 3, 4)
  hi <- c(1, 2, Inf, 4)
  if (kind == "interval") hi[2] <- 2.5
  if (kind == "left") lo[2] <- NA_real_
  ip <- set_ipd(data.frame(trt = "A", x = c(0, 0, 1, 1)),
                treatment = "trt", covariates = "x", family = "survival",
                Surv = survival::Surv(lo, hi, type = "interval2"))
  ag <- set_agd_surv(
    data.frame(trt = "B", time = c(2, 4, 6, 8), status = c(1L, 1L, 0L, 1L),
               x_mean = 0.5),
    treatment = "trt", time = "time", status = "status",
    cov_means = "x_mean", cov_types = "binary"
  )
  combine_data(ip, ag)
}

test_that("geom_km() examines only the cohorts it is asked to draw", {
  # The censoring check ran on both cohorts before the selection was applied,
  # so an interval-censored index refused a comparator-only overlay although
  # the comparator was entirely eligible.
  ordinary <- .km_mixed_data("right")
  expect_identical(as.integer(ordinary$ipd$data$.status), c(1L, 1L, 0L, 1L))
  interval <- .km_mixed_data("interval")
  expect_identical(as.integer(interval$ipd$data$.status), c(1L, 3L, 0L, 1L))
  left <- .km_mixed_data("left")
  expect_identical(as.integer(left$ipd$data$.status), c(1L, 2L, 0L, 1L))
  comparator_km <- function(layers) {
    step <- layers[[1L]]$data
    expect_setequal(unique(as.character(step$population)), "Comparator")
    expect_true(all(step$treatment == "B"))
    at <- function(t) step$surv[step$time == t]
    expect_equal(c(at(0), at(2), at(4), at(6), at(8)), c(1, 3 / 4, 1 / 2, 1 / 2, 0))
    # The censoring mark is the one comparator censoring, at 6.
    expect_equal(layers[[2L]]$data$time, 6)
    expect_no_error(ggplot2::ggplot_build(ggplot2::ggplot() + layers))
  }
  for (d in list(ordinary, interval, left)) {
    comparator_km(geom_km(d, population = "Comparator"))
    comparator_km(geom_km(d, treatments = "B"))
  }
  # A selected cohort with such observations is still refused, and named.
  expect_error(geom_km(interval, population = "Index"), "left- or interval-censored")
  expect_error(geom_km(interval, population = "Index"), "which the Index cohort has")
  expect_error(geom_km(interval), "left- or interval-censored")
  expect_error(geom_km(left, treatments = "A"), "which the Index cohort has")
  # Ordinary data draws either cohort or both, each against its own direct fit.
  both <- geom_km(ordinary)[[1L]]$data
  expect_setequal(unique(as.character(both$population)), c("Index", "Comparator"))
  index_only <- geom_km(ordinary, population = "Index")[[1L]]$data
  expect_setequal(unique(as.character(index_only$population)), "Index")
  ref <- survival::survfit(survival::Surv(c(1, 2, 3, 4), c(1, 1, 0, 1)) ~ 1)
  expect_equal(index_only$surv[match(ref$time, index_only$time)], ref$surv)
  expect_equal(both$surv[both$population == "Index"][match(ref$time, both$time[both$population == "Index"])],
               ref$surv)
  # A label that names no observed arm drew nothing and looked like success;
  # two selectors that agree on no arm are refused too.
  expect_error(geom_km(ordinary, treatments = "C"), "names an arm that was not observed: 'C'")
  expect_error(geom_km(ordinary, population = "Index", treatments = "B"),
               "select no arm in common")
})

test_that("a single selected cohort with a shared label keeps its own curve", {
  # A single cohort is a single survfit curve, which carries no `strata`; the
  # labels have to come from the cohort itself. With the labels edited to
  # coincide, the index's interval event must still not stop the comparator.
  same <- .km_mixed_data("interval")
  same$comparator_treatment <- same$index_treatment
  only_cmp <- geom_km(same, population = "Comparator")
  step <- only_cmp[[1L]]$data
  expect_setequal(unique(as.character(step$population)), "Comparator")
  expect_true(all(step$treatment == "A"))
  expect_equal(step$surv[match(c(2, 4, 6, 8), step$time)], c(3 / 4, 1 / 2, 1 / 2, 0))
  expect_error(geom_km(same), "which the Index cohort has")
  ordinary <- .km_mixed_data("right")
  ordinary$comparator_treatment <- ordinary$index_treatment
  both <- geom_km(ordinary)[[1L]]$data
  expect_setequal(unique(as.character(both$population)), c("Index", "Comparator"))
  expect_true(all(both$treatment == "A"))
  expect_no_error(ggplot2::ggplot_build(ggplot2::ggplot() + geom_km(ordinary)))
})

test_that("mlumr_forest() returns a ggplot and validates its columns", {
  forest_df <- data.frame(
    label = c("Naive", "STC", "ML-UMR"),
    est = c(0.20, 0.30, 0.25),
    lo = c(-0.10, 0.00, 0.05),
    hi = c(0.50, 0.60, 0.45)
  )
  expect_s3_class(mlumr_forest(forest_df, ref_line = 0, x = "Log odds ratio"),
                  "ggplot")
  alt <- forest_df
  names(alt)[1] <- "method"
  expect_s3_class(mlumr_forest(alt), "ggplot")
  expect_error(mlumr_forest(data.frame(label = "x")), "column")
})

test_that("RMST prediction plots name the restriction time", {
  # RMST(tau) = integral of S(t) over [0, tau]. A figure that omits tau reads as
  # though the quantity were horizon-independent, and two forests drawn to
  # different horizons look comparable when they are different estimands.
  df <- data.frame(treatment = c("A", "B"), population = c("Index", "Index"),
                   horizon = c(64.8, 64.8), mean = c(30, 27),
                   q2.5 = c(28, 25), q97.5 = c(32, 29))
  pred <- structure(df, ptype = "rmst",
                    class = c("mlumr_prediction", "data.frame"))

  expect_equal(mlumr:::.prediction_rmst_horizon(pred, df), 64.8)
  p <- plot(pred)
  expect_s3_class(p, "gg")
  expect_match(p$labels$caption, "tau = 64.8")
  expect_match(p$labels$x, "tau = 64.8")

  # Two horizons on one axis is a category error, not a formatting choice.
  df2 <- df
  df2$horizon <- c(64.8, 70)
  pred2 <- structure(df2, ptype = "rmst",
                     class = c("mlumr_prediction", "data.frame"))
  expect_error(mlumr:::.prediction_rmst_horizon(pred2, df2),
               "different horizons")
  expect_error(plot(pred2), "different estimands")

  # A prediction that carries no horizon (any non-RMST type) is unaffected.
  df3 <- data.frame(treatment = c("A", "B"), mean = c(0.4, 0.5),
                    q2.5 = c(0.3, 0.4), q97.5 = c(0.5, 0.6))
  pred3 <- structure(df3, ptype = "response",
                     class = c("mlumr_prediction", "data.frame"))
  expect_s3_class(plot(pred3), "gg")
})


test_that("the conditional-effects forest reads its null line from the effect", {
  mk <- function(effect) {
    mlumr:::.mlumr_result(
      data.frame(profile = 1:2, effect = effect, mean = c(1.2, 1.1),
                 sd = c(.1, .1), q2.5 = c(.9, .8), q97.5 = c(1.6, 1.5)),
      "mlumr_conditional_effects", family = "poisson")
  }
  # The defect: ref_line defaulted to 0 for every effect, so a rate-ratio panel
  # drew its null off the plotted scale. Read the reference from the layer's own
  # data rather than from the built plot: an all-ratio panel is drawn on a log
  # axis, where the built coordinate of the null at 1 is log10(1) = 0, which
  # says nothing about whether the right null was chosen.
  vline_x <- function(p) {
    p$layers[[1]]$data$ref
  }
  expect_equal(unique(vline_x(plot(mk("RR")))), 1)
  expect_equal(unique(vline_x(plot(mk("HR")))), 1)
  expect_equal(unique(vline_x(plot(mk("EXP_ETA_CONTRAST")))), 1)
  expect_equal(unique(vline_x(plot(mk("RD")))), 0)
  expect_equal(unique(vline_x(plot(mk("MD")))), 0)
  # An explicit override still wins.
  expect_equal(unique(vline_x(plot(mk("RR"), ref_line = 2))), 2)
})

test_that("the marginal forest puts EXP_DELTA_ETA on a ratio axis", {
  me <- mlumr:::.mlumr_result(
    data.frame(variable = c("tr_index", "rmst_diff_index"),
               effect = c("EXP_DELTA_ETA", "RMSTD"),
               population = c("Index", "Index"),
               mean = c(1.3, 2.0), sd = c(.1, .3),
               q2.5 = c(1.0, 1.2), q97.5 = c(1.7, 2.8)),
    "mlumr_marginal_effects", family = "survival")
  d <- ggplot2::ggplot_build(plot(me))$data[[1]]
  expect_setequal(d$xintercept, c(1, 0))
})

test_that("the interval label reports the coverage actually plotted", {
  me <- function(lo, hi) {
    d <- data.frame(variable = "lor_index", effect = "LOR", population = "Index",
                    mean = 0.3, sd = 0.1)
    d[[paste0("q", lo)]] <- 0.1
    d[[paste0("q", hi)]] <- 0.5
    mlumr:::.mlumr_result(d, "mlumr_marginal_effects", family = "binomial")
  }
  expect_match(plot(me(2.5, 97.5))$labels$x, "95% credible interval", fixed = TRUE)
  # The label was hard-coded, so an 80% interval was announced as 95%.
  expect_match(plot(me(10, 90))$labels$x, "80% credible interval", fixed = TRUE)
})

test_that("an all-ratio forest is drawn on a log axis", {
  mk <- function(effects) {
    mlumr:::.mlumr_result(
      data.frame(variable = paste0("v", seq_along(effects)), effect = effects,
                 population = "Index", mean = rep(1.2, length(effects)),
                 sd = 0.1, q2.5 = 0.9, q97.5 = 1.6),
      "mlumr_marginal_effects", family = "survival")
  }
  is_log <- function(p) {
    any(vapply(p$scales$scales, function(s) identical(s$trans$name, "log-10"),
               logical(1)))
  }
  # 0.5 and 2 are the same effect in opposite directions and must sit at equal
  # distances from the null, which an identity axis does not do.
  expect_true(is_log(plot(mk(c("HR", "RMSTR")))))
  # A mixed panel set cannot: an additive measure has no log axis.
  expect_false(is_log(plot(mk(c("HR", "RMSTD")))))
})

test_that("a time-specific hazard ratio carries its evaluation time", {
  mk <- function(at) {
    mlumr:::.mlumr_result(
      data.frame(variable = "hr_index", effect = "HR", population = "Index",
                 at_time = at, mean = 0.8, sd = 0.1, q2.5 = 0.6, q97.5 = 1.1),
      "mlumr_marginal_effects", family = "survival")
  }
  lv <- levels(ggplot2::ggplot_build(plot(mk(12)))$plot$data$.facet)
  expect_true(any(grepl("t = 12", lv)))
  # Forests at two evaluation times were labelled identically although they are
  # different estimands.
  expect_false(identical(
    levels(ggplot2::ggplot_build(plot(mk(36)))$plot$data$.facet), lv
  ))
  mixed <- mlumr:::.mlumr_result(
    data.frame(variable = c("hr_index", "hr_comparator"), effect = "HR",
               population = c("Index", "Comparator"), at_time = c(12, 36),
               mean = 0.8, sd = 0.1, q2.5 = 0.6, q97.5 = 1.1),
    "mlumr_marginal_effects", family = "survival")
  # Two evaluation times are two estimands: each has its own panel, named by
  # its time, and no panel mixes them.
  facets <- ggplot2::ggplot_build(plot(mixed))$plot$data$.facet
  expect_identical(levels(facets), c("HR at t = 12", "HR at t = 36"))
})

test_that("mlumr_forest keeps its null line on a log axis and in view", {
  d <- data.frame(label = c("A", "B"), est = c(0.5, 2),
                  lo = c(0.25, 1), hi = c(1, 4))
  # ref_line defaulted to 0, which log10() sends to -Inf, so no null was drawn.
  # Built coordinates are on the transformed scale, so the null at 1 lands on
  # log10(1) = 0; what matters is that it is finite and therefore drawn.
  vl <- ggplot2::ggplot_build(mlumr_forest(d, log_x = TRUE))$data[[1]]$xintercept
  expect_true(all(is.finite(vl)))
  expect_equal(unique(vl), 0)
  expect_error(mlumr_forest(d, log_x = TRUE, ref_line = 0), "must be positive")

  # Clipping is about one wide interval, not about hiding the null.
  far <- data.frame(label = c("A", "B", "C"), est = c(10, 11, 12),
                    lo = c(9, 10, -100), hi = c(11, 12, 100))
  p <- mlumr_forest(far, ref_line = 0)
  xr <- ggplot2::ggplot_build(p)$layout$panel_params[[1]]$x.range
  expect_lte(xr[1], 0)
})

test_that("mlumr_forest refuses to put two effect scales on one axis", {
  d <- data.frame(label = c("A", "B"), effect = c("LOG_HR", "HR"),
                  est = c(log(2), 2), lo = c(log(1.2), 1.2),
                  hi = c(log(3), 3))
  expect_error(mlumr_forest(d), "same effect scale")
})

test_that("plot_prior_posterior uses each parameter's own prior", {
  fit <- structure(
    list(
      family = "normal", model = "spfa", link = "identity",
      data = list(covariates = "age"),
      draws = data.frame(mu_index = stats::rnorm(200),
                         sigma = abs(stats::rnorm(200)) + 0.2),
      priors = list(intercept = prior_normal(0, 10),
                    sigma = prior_exponential(1))
    ),
    class = "mlumr_fit"
  )
  p <- plot_prior_posterior(fit, pars = c("mu_index", "sigma"))
  pd <- p$layers[[2]]$data
  # sigma is declared <lower=0>; the intercept prior put mass below zero there.
  expect_true(all(pd$density[pd$parameter == "sigma" & pd$value < 0] == 0) ||
                all(pd$value[pd$parameter == "sigma"] >= 0))
  expect_gt(max(pd$density[pd$parameter == "sigma"]),
            max(pd$density[pd$parameter == "mu_index"]))
  # A parameter with no recorded prior is refused rather than given someone
  # else's.
  fit$draws$nuisance <- stats::rnorm(200)
  expect_error(plot_prior_posterior(fit, pars = "nuisance"), "No prior is recorded")
})

test_that("the observed KM curves stay in the population they were measured in", {
  dat <- sim_survival_data(seed = 2026, n_ipd = 60, n_agd = 60, n_int = 8)
  layers <- geom_km(dat)
  km <- layers[[1]]$data
  # plot() facets by population, and a layer with no `population` column is
  # drawn into EVERY facet, so both observed curves appeared in both panels.
  expect_true("population" %in% names(km))
  expect_setequal(unique(km$population), c("Index", "Comparator"))
  idx_trt <- dat$index_treatment
  expect_true(all(km$population[km$treatment == idx_trt] == "Index"))
  expect_true(all(km$population[km$treatment != idx_trt] == "Comparator"))
})

test_that("beta_comparator falls back to the beta prior when the fit shares it", {
  # The relaxed models apply the resolved `beta` prior to both coefficient
  # vectors unless the fit records a comparator-specific one, so refusing to
  # draw `beta_comparator[1]` would withhold a prior that is in fact known.
  fit <- structure(
    list(
      family = "binomial", model = "relaxed", link = "logit",
      data = list(covariates = "age"),
      draws = data.frame(`beta_comparator[1]` = stats::rnorm(200),
                         check.names = FALSE),
      priors = list(
        beta = prior_normal(0, 2.5),
        beta_resolved = list(covariate_names = "age", mean = 0, sd = 2.5,
                             dist = 0L, df = NA_real_, autoscale = FALSE,
                             sd_x = 1)
      )
    ),
    class = "mlumr_fit"
  )
  p <- plot_prior_posterior(fit, pars = "beta_comparator[1]")
  expect_s3_class(p, "ggplot")
  expect_gt(nrow(p$layers[[2]]$data), 0)
})

test_that("an all-ratio conditional forest is drawn on a log axis too", {
  mk <- function(effect) {
    mlumr:::.mlumr_result(
      data.frame(profile = 1:2, effect = effect, mean = c(1.2, 1.1),
                 sd = c(.1, .1), q2.5 = c(.9, .8), q97.5 = c(1.6, 1.5)),
      "mlumr_conditional_effects", family = "poisson")
  }
  is_log <- function(p) {
    any(vapply(p$scales$scales, function(s) identical(s$trans$name, "log-10"),
               logical(1)))
  }
  expect_true(is_log(plot(mk("RR"))))
  expect_false(is_log(plot(mk("RD"))))
})

test_that("each observed KM curve starts at the origin", {
  dat <- sim_survival_data(seed = 2026, n_ipd = 60, n_agd = 60, n_int = 8)
  km <- geom_km(dat)[[1]]$data
  # S(0) = 1 exactly, per arm. Previously supplied by survival::survfit0(),
  # which older releases the package declares do not export.
  for (trt in unique(km$treatment)) {
    arm <- km[km$treatment == trt, , drop = FALSE]
    expect_equal(min(arm$time), 0, info = trt)
    expect_equal(arm$surv[which.min(arm$time)], 1, info = trt)
  }
  # The censoring marks are fitted observations, not the synthetic origin.
  cens <- geom_km(dat)[[2]]$data
  if (nrow(cens)) expect_true(all(cens$time > 0))
})

test_that("shared treatment labels still give two observed curves", {
  # combine_data() permits the IPD and AgD arms to carry the same treatment
  # name. Stratifying the KM on that label merged the two cohorts into one
  # curve and left a facet empty; the population is what identifies them.
  dat <- sim_survival_data(seed = 2026, n_ipd = 60, n_agd = 60, n_int = 8)
  dat$comparator_treatment <- dat$index_treatment

  km <- geom_km(dat)[[1]]$data
  expect_setequal(unique(km$population), c("Index", "Comparator"))
  expect_gt(nrow(km[km$population == "Index", , drop = FALSE]), 1)
  expect_gt(nrow(km[km$population == "Comparator", , drop = FALSE]), 1)
})

test_that("plot_prior_posterior refuses a parameter it cannot find", {
  fit <- structure(
    list(
      family = "binomial", model = "spfa", link = "logit",
      data = list(covariates = "age"),
      draws = data.frame(mu_index = stats::rnorm(100)),
      priors = list(intercept = prior_normal(0, 10))
    ),
    class = "mlumr_fit"
  )
  # One real name and one absent name silently produced a plot of just the
  # real one, so a misspelling looked like success.
  expect_error(plot_prior_posterior(fit, pars = c("mu_index", "sigma")),
               "Not in the fit's posterior draws")
  expect_s3_class(plot_prior_posterior(fit, pars = "mu_index"), "ggplot")
})

test_that("population selects the cohort when the labels cannot", {
  dat <- sim_survival_data(seed = 2026, n_ipd = 60, n_agd = 60, n_int = 8)
  dat$comparator_treatment <- dat$index_treatment

  only_cmp <- geom_km(dat, population = "Comparator")[[1]]$data
  expect_setequal(unique(only_cmp$population), "Comparator")
  # The documented comparator-only overlay used the treatment label, which
  # selects both cohorts when the two labels coincide.
  expect_warning(
    both <- geom_km(dat, treatments = dat$comparator_treatment)[[1]]$data,
    "cannot tell them apart"
  )
  expect_setequal(unique(both$population), c("Index", "Comparator"))
  expect_error(geom_km(dat, population = "Target"), "must be")
})

test_that("a prediction whose two series share a label is refused", {
  # Colour and fill key on `treatment`, so identical labels put both arms of a
  # population in one ggplot2 group and the line connects alternating rows of
  # two different predictions.
  pred <- mlumr:::.mlumr_result(
    data.frame(treatment = rep("A", 4), population = rep("Index", 4),
               time = c(1, 1, 2, 2), mean = c(.9, .8, .7, .6), sd = .05,
               q2.5 = c(.85, .75, .65, .55), q97.5 = c(.95, .85, .75, .65)),
    "mlumr_prediction", ptype = "survival", family = "survival")
  expect_error(plot(pred), "cannot be drawn as separate curves")
})

test_that("the prior/posterior window shows the prior, not just the posterior", {
  # A posterior far narrower than its prior defined a window that omitted
  # almost all the prior mass, drawing it as an almost flat line.
  fit <- structure(
    list(
      family = "binomial", model = "spfa", link = "logit",
      data = list(covariates = "age"),
      draws = data.frame(mu_index = stats::rnorm(400, 0, 0.02)),
      priors = list(intercept = prior_normal(0, 10))
    ),
    class = "mlumr_fit"
  )
  pd <- plot_prior_posterior(fit, pars = "mu_index")$layers[[2]]$data
  expect_gt(max(pd$value), 5)
  expect_lt(min(pd$value), -5)
})

test_that("a single-quantile summary plots as points", {
  # marginal_effects(probs = 0.5) is a valid summary with no interval. The
  # other plot methods already degraded to points; this one errored.
  me <- mlumr:::.mlumr_result(
    data.frame(variable = "lor_index", effect = "LOR", population = "Index",
               mean = 0.3, sd = 0.1, q50 = 0.29),
    "mlumr_marginal_effects", family = "binomial")
  p <- plot(me)
  expect_s3_class(p, "ggplot")
  expect_no_error(ggplot2::ggplot_build(p))
  expect_match(p$labels$x, "point estimate", fixed = TRUE)
})

test_that("a constrained prior below its bound still widens the window", {
  # Clamping the unconditional quantiles reversed the range when both fell
  # below the bound, so the grid never widened to show the prior.
  r <- mlumr:::.prior_quantile_range(prior_normal(-5, 1), lower = 0)
  expect_lte(r[1], r[2])
  expect_gte(r[1], 0)
  expect_true(all(is.finite(r)))
  # Unconstrained priors are unchanged.
  r2 <- mlumr:::.prior_quantile_range(prior_normal(0, 10), lower = -Inf)
  expect_lt(r2[1], 0)
  expect_gt(r2[2], 0)
})

test_that("the KM layer stays two curves without a population facet", {
  dat <- sim_survival_data(seed = 2026, n_ipd = 60, n_agd = 60, n_int = 8)
  dat$comparator_treatment <- dat$index_treatment
  # Colour is the treatment label, so with one label both fitted curves fell
  # into a single ggplot2 group and geom_step() joined their interleaved
  # points. Faceting by population hid it; a bare plot did not.
  p <- ggplot2::ggplot() + geom_km(dat)
  built <- ggplot2::ggplot_build(p)$data[[1]]
  expect_equal(length(unique(built$group)), 2L)
})

test_that("a time asked for twice is not an ambiguous pair of series", {
  # A survival `times` keeps the caller's order and multiplicity, so
  # `times = c(2, 2)` is two rows and two times that snap to one fitted
  # neighbor are two rows as well. The ambiguity guard keyed on
  # (treatment, population, time) and read either as two arms sharing a label,
  # so plot(predict(fit, type = "survival", times = c(2, 2))) was refused with
  # a message about naming the arms, which were already distinct.
  row <- function(trt, req, tm, est) {
    data.frame(treatment = trt, population = "index", requested_time = req,
               time = tm, estimate = est, stringsAsFactors = FALSE)
  }
  accepts <- function(df) {
    tryCatch({
      .reject_ambiguous_series(df)
      TRUE
    }, error = function(e) FALSE)
  }

  # One point asked for twice, under two distinct labels.
  expect_true(accepts(rbind(row("A", 2, 2, 0.8), row("A", 2, 2, 0.8),
                            row("B", 2, 2, 0.7), row("B", 2, 2, 0.7))))
  # Two different requests that snap to the same fitted time. These differ in
  # `requested_time`, which is what was asked for rather than what is drawn.
  expect_true(accepts(rbind(row("A", 2, 2, 0.8), row("A", 2.0001, 2, 0.8),
                            row("B", 2, 2, 0.7), row("B", 2.0001, 2, 0.7))))
  # The ordinary case stays accepted.
  expect_true(accepts(rbind(row("A", 2, 2, 0.8), row("A", 5, 5, 0.6),
                            row("B", 2, 2, 0.7), row("B", 5, 5, 0.5))))
  # And the case the guard exists for is still refused: one label, two values.
  expect_false(accepts(rbind(row("A", 2, 2, 0.8), row("A", 2, 2, 0.7))))

  # The message has to name the arm that clashes, not whichever arm happens to
  # be first. Renaming a well-named front row would not fix anything.
  msg <- tryCatch(
    .reject_ambiguous_series(rbind(row("A", 2, 2, 0.9), row("B", 2, 2, 0.8),
                                   row("C", 2, 2, 0.7), row("C", 2, 2, 0.6))),
    error = function(e) conditionMessage(e)
  )
  expect_match(msg, "label 'C'", fixed = TRUE)
  expect_false(grepl("label 'A'", msg, fixed = TRUE))
})

test_that("the arms of one treatment in one population are separate curves", {
  # A fit of several treatments read by study has one curve per arm, and a
  # treatment given in two studies has two arms in one population. Color and
  # fill are the treatment, so with no group on the study the line and the
  # band of that treatment ran through both arms as one path.
  arm <- function(study, trt, shift) {
    m <- 0.9 - 0.1 * (1:3) - shift
    data.frame(study = study, treatment = trt, population = "S1", time = 1:3,
               mean = m, sd = 0.02, q2.5 = m - 0.05, q97.5 = m + 0.05)
  }
  rows <- rbind(arm("S1", "A", 0), arm("S2", "B", 0.05), arm("S3", "B", 0.1))
  pred <- mlumr:::.mlumr_result(rows, "mlumr_prediction", ptype = "survival",
                                family = "survival")
  p <- plot(pred)
  built <- ggplot2::ggplot_build(p)$data
  # The band, then the line: one curve per arm in each.
  expect_length(unique(built[[1]]$group), 3L)
  expect_length(unique(built[[2]]$group), 3L)
  # Color stays the treatment; the two arms of B differ in line type, which
  # only the line layer maps, with a legend of the studies.
  line <- unique(built[[2]][c("group", "colour", "linetype")])
  expect_length(unique(line$colour), 2L)
  expect_length(unique(line$linetype), 3L)
  expect_true("linetype" %in% names(p$layers[[2]]$mapping))
  expect_false("linetype" %in% names(p$layers[[1]]$mapping))
  expect_identical(p$labels$linetype, "Study")
  # The legends of the studies and of the treatments share one figure width.
  expect_identical(p$theme$legend.box, "vertical")
})

test_that("a prediction with one arm per treatment looks as before", {
  # One arm per treatment and population: one curve per treatment, colored
  # by it, with no line type mapped and no study legend.
  arm <- function(study, trt, pop, shift) {
    m <- 0.9 - 0.1 * (1:3) - shift
    data.frame(study = study, treatment = trt, population = pop, time = 1:3,
               mean = m, sd = 0.02, q2.5 = m - 0.05, q97.5 = m + 0.05)
  }
  rows <- rbind(arm("S1", "A", "S1", 0), arm("S2", "B", "S1", 0.05),
                arm("S1", "A", "S2", 0.02), arm("S2", "B", "S2", 0.07))
  pred <- mlumr:::.mlumr_result(rows, "mlumr_prediction", ptype = "survival",
                                family = "survival")
  p <- plot(pred)
  built <- ggplot2::ggplot_build(p)$data
  per_panel <- tapply(built[[2]]$group, built[[2]]$PANEL,
                      function(g) length(unique(g)))
  expect_equal(as.vector(per_panel), c(2, 2))
  expect_length(unique(built[[2]]$linetype), 1L)
  expect_false("linetype" %in% names(p$layers[[2]]$mapping))
  expect_null(p$labels$linetype)
})

test_that("predict() of a treatment in two studies plots one curve per arm", {
  # Layout "two_arm": B is given in S2 and in S3, beside C in S3, so every
  # population holds four arms of three treatments.
  dat <- .sim_survival_several("two_arm")
  fit <- .estimand_draws(.surv_several_fit(dat, distribution = "weibull"), 6L)
  pred <- suppressMessages(predict(fit, population = "S1"))
  built <- ggplot2::ggplot_build(plot(pred))$data
  expect_length(unique(built[[2]]$group), 4L)
  # Three colors, and four curves told apart by color and line type.
  line <- unique(built[[2]][c("colour", "linetype")])
  expect_length(unique(line$colour), 3L)
  expect_identical(nrow(line), 4L)
})

test_that("every study's curve is drawn whatever the number of studies", {
  # ggplot2's line type palette has 13 values; a 14th study had no line type
  # and its curve was dropped, although its band stayed.
  arms <- function(k) {
    do.call(rbind, lapply(seq_len(k), function(i) {
      m <- 0.9 - 0.1 * (1:3) - i / 100
      data.frame(study = sprintf("S%02d", i),
                 treatment = c("A", "B")[1 + i %% 2], population = "P",
                 time = 1:3, mean = m, sd = 0.02, q2.5 = m - 0.05,
                 q97.5 = m + 0.05)
    }))
  }
  for (k in c(7L, 13L, 30L)) {
    pred <- mlumr:::.mlumr_result(arms(k), "mlumr_prediction",
                                  ptype = "survival", family = "survival")
    p <- plot(pred)
    line <- ggplot2::ggplot_build(p)$data[[2]]
    drawn <- unique(line[!is.na(line$linetype), c("group", "linetype")])
    expect_identical(nrow(drawn), k, info = paste(k, "studies"))
    # Each curve its own line type.
    expect_length(unique(drawn$linetype), k)
    # Past a readable legend the caption says how the arms are told apart,
    # and carries what the legend carried: the order of the studies.
    expect_identical(is.null(p$labels$caption), k <= 12L,
                     info = paste(k, "studies"))
    if (k > 12L) {
      expect_match(gsub("\n", " ", p$labels$caption),
                   paste(sprintf("S%02d", seq_len(k)), collapse = ", "),
                   fixed = TRUE)
    }
  }
})

test_that("geom_km() draws one curve per arm whatever the labels hold", {
  # Joined by a dot, "S.X" with "B" and "S" with "X.B" are one text.
  arm <- function(study, trt, times) {
    set_ipd(data.frame(trt = trt, study = study, t = times, st = 1), "trt",
            family = "survival", time = "t", status = "st", study = "study")
  }
  net <- combine_data(list(arm("S.X", "B", 1:4), arm("S", "X.B", 11:14)))
  km <- geom_km(net)[[1]]$data
  expect_identical(length(unique(paste(km$study, km$treatment))), 2L)
})

test_that("an interval is read from quantile columns in scientific notation", {
  # The column of the 1e-7 quantile.
  d <- data.frame(effect = "LOR", population = "Index", mean = 0,
                  "q1e-05" = -5, q2.5 = -2, q97.5 = 2, quantity = "rank",
                  check.names = FALSE)
  expect_identical(.ci_cols(d), list(lo = "q1e-05", hi = "q97.5"))
  d$treatment <- "A"
  b <- ggplot2::ggplot_build(plot.mlumr_ranks(d))
  expect_equal(b$data[[1]]$xmin, -5)
})

test_that("mlumr_forest() gives every row its own position", {
  d <- data.frame(label = c("A", "A", "B"), est = 1:3, lo = 0:2, hi = 2:4)
  b <- ggplot2::ggplot_build(mlumr_forest(d))
  points <- b$data[[length(b$data)]]
  expect_identical(as.numeric(points$y[order(points$x)]), c(3, 2, 1))
  expect_identical(as.character(b$layout$panel_params[[1]]$y$get_labels()),
                   c("B", "A", "A"))
})

test_that("an observed curve starts where patients are first at risk", {
  two <- .sim_survival_several("two")
  two$agd$pseudo_ipd$.delay_time <- 1
  two$agd$pseudo_ipd$.time <- two$agd$pseudo_ipd$.time + 1
  for (dat in list(two, .surv_two_network(two))) {
    expect_message(layers <- geom_km(dat), "first at risk at 1", fixed = TRUE)
    steps <- layers[[1L]]$data
    start <- steps[!duplicated(steps$treatment), ]
    expect_equal(start$time[match(c("A", "B"), start$treatment)], c(0, 1))
    expect_equal(start$surv, c(1, 1))
  }
})
