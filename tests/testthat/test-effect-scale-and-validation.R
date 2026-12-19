# Regression tests for the effect-scale API, the native logit-normal
# parameterization, the second generalized-gamma auxiliary prior, and the
# prediction-time grid snapping. All pure R: none of these fit a model.

# ---- the survival scalar effect selector is literal ------------------------

test_that("each survival fit has exactly one legitimate scalar effect name", {
  expect_equal(mlumr:::.surv_scalar_effect_name("HR"), "hr")
  expect_equal(mlumr:::.surv_scalar_effect_name("TR"), "tr")
  expect_equal(mlumr:::.surv_scalar_effect_name("EXP_DELTA_ETA"), "exp_delta_eta")
  # A label the mapping does not know must not fall through to a default: that
  # would silently name one estimand with another's selector, which is the whole
  # failure mode this mapping exists to prevent.
  expect_error(mlumr:::.surv_scalar_effect_name("LOG_HR"), "Unrecognized")
})

test_that("asking for the wrong survival scale names the one the fit has", {
  err <- mlumr:::.surv_effect_scale_error
  # PH fit asked for a time ratio.
  msg <- err("tr", "HR", "hr", stratified = FALSE,
             valid_effects = c("all", "hr", "rmstd", "rmstr"))
  expect_match(msg, "proportional-hazards")
  expect_match(msg, 'effect = "hr"', fixed = TRUE)

  # Shared-shape AFT fit asked for a hazard ratio. This is the case that used to
  # succeed and hand back a time ratio labeled TR.
  msg <- err("hr", "TR", "tr", stratified = FALSE,
             valid_effects = c("all", "tr", "rmstd", "rmstr"))
  expect_match(msg, "time ratio")
  expect_match(msg, 'effect = "tr"', fixed = TRUE)

  # Stratified and relaxed AFT keep their distinct explanations.
  expect_match(err("hr", "EXP_DELTA_ETA", "exp_delta_eta", TRUE, character(0)),
               "own AFT shape")
  expect_match(err("tr", "EXP_DELTA_ETA", "exp_delta_eta", FALSE, character(0)),
               "relaxed fit")

  # And the mirror image: the location contrast is not the right name for a fit
  # that has a real hazard ratio or time ratio.
  msg <- err("exp_delta_eta", "TR", "tr", stratified = FALSE,
             valid_effects = c("all", "tr", "rmstd", "rmstr"))
  expect_match(msg, "shapes differ by study")
  expect_match(msg, "relaxed AFT")

  # A name that is not a scalar effect at all falls back to the plain list.
  expect_match(err("nonsense", "HR", "hr", FALSE, c("all", "hr", "rmstd")),
               "must be one of")
})

# ---- native logit-normal parameters are validated --------------------------

test_that("the native logit-normal parameterization rejects unusable sigma", {
  # One invalid `sigma` used to give three different answers: dlogitnorm()
  # returned Inf at sigma = 0, plogitnorm() returned 1, qlogitnorm() returned
  # 0.5, and all three were finite and unflagged.
  for (f in list(dlogitnorm, plogitnorm, qlogitnorm)) {
    expect_error(f(0.5, mu = 0, sigma = 0), "strictly positive")
    expect_error(f(0.5, mu = 0, sigma = -1), "strictly positive")
    expect_error(f(0.5, mu = 0, sigma = Inf), "finite")
    expect_error(f(0.5, mu = Inf, sigma = 1), "finite")
    expect_error(f(0.5, mu = 0, sigma = NA), "must not be missing")
    expect_error(f(0.5, mu = 0, sigma = "1"), "numeric")
  }
  # Partial recycling paired each value with the wrong parameter.
  expect_error(dlogitnorm(0.5, mu = c(0, 1), sigma = c(1, 1, 1)), "same length")
  expect_error(plogitnorm(0.5, mu = c(0, 1), sigma = c(1, 1, 1)), "same length")

  # The valid paths are untouched, including scalar-against-vector recycling.
  expect_equal(qlogitnorm(0.5, mu = 0, sigma = 1), 0.5)
  expect_equal(plogitnorm(0.5, mu = 0, sigma = 1), 0.5)
  expect_equal(dlogitnorm(0.5, mu = 0, sigma = c(1, 2)),
               stats::dnorm(0, 0, c(1, 2)) / 0.25)
  expect_equal(dlogitnorm(numeric(0), mu = 0, sigma = 1), numeric(0))
})

# ---- the second generalized-gamma auxiliary prior ---------------------------

test_that("prior_aux2 reaches Stan and defaults to prior_aux", {
  dat <- sim_survival_data(n_ipd = 40, n_agd = 50, n_int = 8)
  info <- mlumr:::.survival_distribution_info("gengamma")
  horizon <- min(max(dat$ipd$data$.time), max(dat$agd$pseudo_ipd$.time))

  build_surv <- mlumr:::.build_stan_data_survival
  build <- function(...) {
    build_surv(list(), dat, info, pred_times = horizon, n_knots = 7,
               knots = NULL, rmst_horizon = horizon,
               prior_smooth = default_prior_smooth(), n_strata = 1L, ...)
  }

  # Unspecified: the two auxiliaries share one specification, which is what the
  # package did before `prior_aux2` existed.
  sd_only <- build(prior_aux = prior_normal(0, 2))
  expect_equal(sd_only$prior_aux2_location, sd_only$prior_aux_location)
  expect_equal(sd_only$prior_aux2_scale, sd_only$prior_aux_scale)

  # Specified: Stan has always read the aux2 slots separately; they were simply
  # being fed the same numbers.
  both <- build(prior_aux = prior_normal(0, 2),
                prior_aux2 = prior_normal(0, 0.5))
  expect_equal(both$prior_aux_scale, 2)
  expect_equal(both$prior_aux2_scale, 0.5)
  expect_false(isTRUE(all.equal(both$prior_aux_scale, both$prior_aux2_scale)))

  # A different family, not only a different scale, must survive the trip.
  fam <- build(prior_aux = prior_normal(0, 2),
               prior_aux2 = prior_exponential(1))
  expect_false(identical(fam$prior_aux_dist, fam$prior_aux2_dist))
})

# ---- snapped prediction times are announced --------------------------------

test_that("prediction times moved onto the fitted grid are reported", {
  grid <- c(1, 2, 3, 4, 5)
  sel <- mlumr:::.surv_time_selection

  # An exact hit is not an approximation and must stay quiet.
  expect_silent(idx <- sel(c(2, 4), grid))
  expect_equal(as.integer(idx), c(2L, 4L))
  # The requested times travel with the selection so the frame can report the
  # mapping instead of leaving the caller to parse a message.
  expect_equal(attr(idx, "requested"), c(2, 4))

  # Request ORDER is preserved: the selection used to be sorted, so asking for
  # a later time first came back the other way round.
  expect_equal(as.integer(sel(c(4, 2), grid)), c(4L, 2L))
  # And MULTIPLICITY: a time asked for twice is answered twice.
  expect_silent(dup <- sel(c(2, 2), grid))
  expect_equal(as.integer(dup), c(2L, 2L))

  # A moved time says what was asked for and what was used.
  expect_message(sel(c(2.4, 4.9), grid), "2.4 -> 2")
  expect_message(sel(c(2.4, 4.9), grid), "4.9 -> 5")

  # Two requested times collapsing to one grid point silently produced a result
  # with fewer rows than the request had times.
  expect_message(sel(c(2.1, 2.2), grid), "share a grid point")
  # Both requests are still answered, by the same fitted time.
  expect_equal(as.integer(suppressMessages(sel(c(2.1, 2.2), grid))), c(2L, 2L))

  # The whole-grid default is not a request and is not reported on.
  expect_silent(sel(NULL, grid))

  # A time asked for twice is a duplicate request, not a grid approximation.
  # It no longer changes the row count either, so there is nothing to report.
  msg_of <- function(times) testthat::capture_messages(sel(times, grid))
  expect_length(msg_of(c(2, 2)), 0L)
  # Two DISTINCT times landing on one point does lose information, so that case
  # keeps the refit advice.
  expect_true(any(grepl("Refit with", msg_of(c(2.1, 2.2)))))
})

test_that("a time outside the fitted prediction times warns, once", {
  grid <- c(1, 2, 3, 4, 5)
  sel <- mlumr:::.surv_time_selection
  # A time after the last fitted time is answered with the value at that
  # last time: not a rounding to the grid, as nothing is evaluated there.
  # It was a message saying "7 -> 5", as for a move inside the grid.
  expect_warning(idx <- sel(7, grid), class = "mlumr_time_outside_fit")
  expect_equal(as.integer(idx), 5L)
  w <- testthat::capture_warnings({
    msgs <- testthat::capture_messages(sel(c(2.4, 7, 9), grid))
  })
  expect_length(w, 1L)
  expect_match(w, "requested times 7, 9 lie after the last fitted prediction time, 5",
               fixed = TRUE)
  expect_match(w, "not an extrapolation", fixed = TRUE)
  expect_match(w, "Refit with `pred_times` covering", fixed = TRUE)
  # The move inside the grid stays a message, without the outside times.
  expect_length(msgs, 1L)
  expect_match(msgs, "2.4 -> 2", fixed = TRUE)
  expect_no_match(msgs, "7 -> 5", fixed = TRUE)
  # Before the first fitted time, symmetrically.
  expect_warning(sel(0.5, grid), "before the first fitted prediction time, 1",
                 fixed = TRUE)
  # The fitted end times, with rounding error, are inside.
  expect_silent(sel(c(1 - 1e-12, 5 + 1e-12), grid))
})

test_that("predict() reads a time past the fitted times with a warning", {
  draws <- data.frame(
    "surv_index_comparator[1]" = c(0.92, 0.90),
    "surv_index_comparator[2]" = c(0.62, 0.60),
    "surv_index_comparator[3]" = c(0.42, 0.40),
    "surv_comparator_comparator[1]" = c(0.89, 0.87),
    "surv_comparator_comparator[2]" = c(0.52, 0.50),
    "surv_comparator_comparator[3]" = c(0.32, 0.30),
    check.names = FALSE
  )
  fit <- structure(list(family = "survival", draws = draws,
                        pred_times = c(10, 40, 70),
                        data = list(index_treatment = "A",
                                    comparator_treatment = "B")),
                   class = "mlumr_fit")
  w <- testthat::capture_warnings(
    out <- predict(fit, population = "comparator", times = c(120, 150))
  )
  # One warning for the call, naming both times and the time used.
  expect_length(w, 1L)
  expect_match(w, "120, 150 lie after the last fitted prediction time, 70",
               fixed = TRUE)
  expect_equal(out$time, c(70, 70, 70, 70))
  expect_equal(out$mean[out$treatment == "A"], c(0.41, 0.41))
})

test_that("an at_time past the fitted times warns instead of moving quietly", {
  n <- 4L
  fields <- list(surv_info = mlumr:::.survival_distribution_info("weibull"),
                 stan_data = list(n_strata = 2L), family = "survival",
                 model = "spfa", pred_times = c(10, 40, 70))
  fit <- structure(fields, class = "mlumr_fit")
  fit$draws <- as.data.frame(stats::setNames(
    lapply(1:6, function(i) rep(i / 10, n)),
    sprintf("loghr_%s[%d]", rep(c("index", "comparator"), each = 3), 1:3)
  ), check.names = FALSE)
  me <- function(at) {
    mlumr:::.marginal_effects_survival(fit, "both", "hr", TRUE,
                                       c(0.025, 0.975), at_time = at)
  }
  withr::local_options(mlumr.marginal_hr_note = TRUE)
  w <- testthat::capture_warnings({
    msgs <- testthat::capture_messages(out <- me(120))
  })
  expect_length(w, 1L)
  expect_match(w, "`at_time = 120` lies after the last fitted prediction time, 70",
               fixed = TRUE)
  expect_length(msgs, 0L)
  expect_equal(out$at_time, c(70, 70))
  expect_equal(out$mean, exp(c(0.3, 0.6)))
  # A move inside the fitted times is still a message.
  expect_message(me(45), "using the nearest one, t = 40", fixed = TRUE)
})

# ---- the mlumr() signature does not rebind positional arguments -------------

test_that("new formals are appended, so positional calls keep their meaning", {
  # A formal inserted in the middle silently rebinds every argument after it:
  # `prior_aux2` first landed next to `prior_aux`, which moved `prior_smooth`,
  # `n_knots` and everything downstream by one position. Pin the prefix so the
  # next insertion fails here rather than in a user's script.
  f <- names(formals(mlumr))
  # This prefix is the released signature, read off the base branch, not a
  # transcription of whatever the current file happens to say.
  released <- paste0(
                     "data model link prior_intercept prior_beta prior_sigma ",
                     "distribution prior_aux prior_smooth n_knots knots ",
                     "mspline_degree aux_by pred_times rmst_horizon n_rmst_grid ",
                     "center qr chains iter")
  released_prefix <- strsplit(released, " ")[[1]]
  expect_identical(f[seq_along(released_prefix)], released_prefix)
  # Arguments added after 0.1.0 live at the end, ahead of `...` only.
  expect_identical(tail(f, 15), c("prior_beta_comparator", "prior_aux2",
                                  "optimization", "intercepts", "relax",
                                  "slope_class", "prior_trt", "prior_het",
                                  "agd_likelihood", "aux_regression",
                                  "prior_aux_reg", "prior_aux_reg_smooth",
                                  "cutpoints", "allow_unidentified", "..."))
})

# ---- prior_sensitivity() quantile column names ------------------------------

test_that("quantile columns are named by percentage and cannot collide", {
  # `round(100 * probs)` labelled the defaults `q2` / `q98` and mapped 0.024 and
  # 0.025 both to `q2`, where the second silently overwrote the first.
  draws <- data.frame(lor_index = stats::qnorm(seq(0.001, 0.999, length.out = 400)),
                      lor_comparator = stats::qnorm(seq(0.001, 0.999,
                                                        length.out = 400)))
  fit <- structure(list(draws = draws, family = "binomial", model = "spfa"),
                   class = "mlumr_fit")
  out <- mlumr:::.summarize_sensitivity(fit, scale = 1, probs = c(0.025, 0.5, 0.975))
  expect_true(all(c("q2.5", "q50", "q97.5") %in% names(out)))
  expect_false(any(c("q2", "q98") %in% names(out)))

  # Nearby probabilities must stay distinct rather than overwriting each other.
  out2 <- mlumr:::.summarize_sensitivity(fit, scale = 1, probs = c(0.024, 0.025))
  expect_true(all(c("q2.4", "q2.5") %in% names(out2)))
  expect_false(isTRUE(all.equal(out2$q2.4[1], out2$q2.5[1])))
})

test_that("prior_aux2 warns when the distribution has no second auxiliary", {
  skip_on_cran()
  # Every survival fit defaulted and validated `prior_aux2`, but only the
  # generalized gamma has a parameter for it to reach. A Weibull fit accepted a
  # supplied value, applied it to nothing, and left no trace in prior_summary().
  set.seed(2026)
  d <- sim_survival_data(n_ipd = 40, n_agd = 50, n_int = 8)
  # A short fit emits several sampling warnings, so capture by message rather
  # than asserting on "the" warning.
  w <- NULL
  run <- function() {
    mlumr(d, distribution = "weibull", prior_aux2 = prior_normal(0, 1),
          chains = 1, iter = 10, warmup = 5, refresh = 0, seed = 2026,
          verbose = FALSE)
  }
  capture <- function(x) {
    if (grepl("prior_aux2", conditionMessage(x))) w <<- conditionMessage(x)
    invokeRestart("muffleWarning")
  }
  withCallingHandlers(try(suppressMessages(run()), silent = TRUE),
                      warning = capture)
  expect_false(is.null(w))
  expect_match(w, "gengamma")
  expect_match(w, "ignored")
})

test_that("an ignored prior_aux2 is not validated", {
  skip_on_cran()
  # An argument documented as ignored has to be ignored. A well-formed value in
  # a position it does not apply to was dropped quietly while a MALFORMED one in
  # the same position aborted the fit, so the same argument carried two
  # contracts depending on a distribution it never reaches. A Weibull fit has
  # one auxiliary parameter, so `prior_aux2` applies to nothing here and the
  # garbage below must not decide whether the fit runs.
  set.seed(2026)
  d <- sim_survival_data(n_ipd = 40, n_agd = 50, n_int = 8)
  run <- function() {
    mlumr(d, distribution = "weibull", prior_aux2 = "not a prior at all",
          chains = 1, iter = 10, warmup = 5, refresh = 0, seed = 2026,
          verbose = FALSE)
  }
  # Unconditional, so the assertion runs whether or not a short fit errors for
  # some unrelated reason. A conditional version registered no expectation at
  # all when the fit succeeded, and testthat reported the test as skipped.
  blamed_prior_aux2 <- FALSE
  warned <- FALSE
  withCallingHandlers(
    suppressMessages(tryCatch(run(), error = function(e) {
      blamed_prior_aux2 <<- grepl("prior_aux2", conditionMessage(e),
                                  fixed = TRUE)
    })),
    warning = function(w) {
      if (grepl("prior_aux2", conditionMessage(w), fixed = TRUE)) warned <<- TRUE
      invokeRestart("muffleWarning")
    }
  )
  # The value really was in the ignored position ...
  expect_true(warned)
  # ... and its contents did not decide whether the fit ran.
  expect_false(blamed_prior_aux2)
})

# ---- the tie-aggregation precondition rejects an unrecognized shape ---------

test_that("the agd_count guard only passes a genuinely expanded likelihood", {
  g <- mlumr:::.assert_agd_loglik_per_observation
  mk <- function(cnt, n_cols) {
    draws <- as.data.frame(matrix(0, nrow = 2, ncol = n_cols))
    names(draws) <- paste0("log_lik_agd[", seq_len(n_cols), "]")
    structure(list(stan_data = list(agd_count = cnt), draws = draws),
              class = "mlumr_fit")
  }
  cnt <- c(2L, 1L, 4L)                     # 3 retained rows, 7 observations
  # Collapsed: one column per retained row. Fail closed.
  expect_error(g(mk(cnt, 3L)), "collapsed tied aggregate rows")
  # Expanded: one column per observation. Pass.
  expect_true(g(mk(cnt, 7L)))
  # Anything else is an unrecognized state. It used to be waved through as
  # "already expanded" purely because the count differed from the row count.
  expect_error(g(mk(cnt, 5L)), "neither one per")
  # No multiplicities at all is the ordinary case and stays silent.
  expect_true(g(mk(rep(1L, 3), 3L)))

  # A multiplicity is a count of observations. A fractional one passed the
  # expanded-shape test through `sum(cnt)` while `.agd_center_weights()`
  # truncated it with `as.integer()`, so the likelihood columns and the arm map
  # disagreed; `all(cnt <= 1)` also returned early on fractional and zero counts.
  expect_error(g(mk(c(1.5, 1.5), 3L)), "whole-number")
  expect_error(g(mk(c(0.5, 0.5), 1L)), "whole-number")
  expect_error(g(mk(c(0, 2), 2L)), "whole-number")
  expect_error(g(mk(c(2, NA), 2L)), "whole-number")
  expect_error(g(mk(c(2, Inf), 2L)), "whole-number")
})

test_that("prior_aux2 reaches Stan through the public mlumr() call", {
  skip_on_cran()
  # The builder test above calls `.build_stan_data_survival()` directly, which
  # cannot catch a break in the threading between mlumr(), the stan-data
  # assembler and the survival branch. This exercises the public path, which is
  # also what the signature move had to leave working.
  set.seed(2026)
  d <- sim_survival_data(n_ipd = 40, n_agd = 50, n_int = 8)
  fit_gg <- function(...) {
    suppressWarnings(suppressMessages(
      mlumr(d, distribution = "gengamma", chains = 1, iter = 10, warmup = 5,
            refresh = 0, seed = 2026, verbose = FALSE, ...)
    ))
  }

  a <- fit_gg(prior_aux = prior_normal(0, 2))
  expect_equal(a$stan_data$prior_aux_scale, 2)
  expect_equal(a$stan_data$prior_aux2_scale, 2)   # unspecified reuses prior_aux

  b <- fit_gg(prior_aux = prior_normal(0, 2), prior_aux2 = prior_normal(0, 0.5))
  expect_equal(b$stan_data$prior_aux_scale, 2)
  expect_equal(b$stan_data$prior_aux2_scale, 0.5)

  # And prior_summary() names what each auxiliary is, since "auxiliary 2" alone
  # does not tell a reader what scale to calibrate the prior on.
  txt <- capture.output(prior_summary(b))
  expect_true(any(grepl("gengamma sigma", txt, fixed = TRUE)))
  expect_true(any(grepl("k = 1 / Q^2", txt, fixed = TRUE)))
})

test_that("exponential-aft keeps `tr` under aux_by = '.study'", {
  # `aux_by = ".study"` only stratifies a baseline that HAS a shape. The
  # exponential AFT has none, so an SPFA fit keeps a genuine time ratio and the
  # `tr` selector, where every shape-bearing AFT would move to
  # `exp_delta_eta`. The documentation used to send these users to a selector
  # that then errors.
  mk <- function(dist, model = "spfa") {
    structure(list(surv_info = mlumr:::.survival_distribution_info(dist),
                   stan_data = list(n_strata = 2L), model = model,
                   pred_times = c(1, 2, 3)), class = "mlumr_fit")
  }
  name_of <- function(fit) {
    mlumr:::.surv_scalar_effect_name(mlumr:::.surv_scalar_label(fit)$label)
  }
  expect_equal(mk("exponential-aft")$surv_info$n_aux, 0L)
  expect_equal(name_of(mk("exponential-aft")), "tr")
  # The shape-bearing AFTs do move, which is what makes the exception one.
  expect_equal(name_of(mk("weibull-aft")), "exp_delta_eta")
  expect_equal(name_of(mk("lognormal")), "exp_delta_eta")
  # And a relaxed exponential-aft still loses the time ratio, because there the
  # covariate term fails to cancel for a reason unrelated to the shape.
  expect_equal(name_of(mk("exponential-aft", model = "relaxed")),
               "exp_delta_eta")
})

test_that("the raw-draw layout carries the requested-time mapping", {
  # The summary layout reports the mapping as a `requested_time` COLUMN. The
  # raw layout is one column per requested time, so it cannot, and without an
  # attribute two requests snapping to the same grid point came back as `t_2`
  # and `t_2_dup1` with nothing saying which request produced which.
  vals <- list(matrix(rnorm(6), nrow = 3, ncol = 2))
  cells <- data.frame(population = "Index", stringsAsFactors = FALSE)
  out <- mlumr:::.surv_result_frame(
    vals, cells, "survival", summary = FALSE,
    probs = c(0.025, 0.5, 0.975),
    times_out = c(2, 2), requested_times = c(2.1, 2.2)
  )

  time_cols <- setdiff(names(out), "population")
  expect_length(time_cols, 2L)
  expect_equal(unname(attr(out, "requested_time")[time_cols]), c(2.1, 2.2))
  expect_equal(unname(attr(out, "used_time")[time_cols]), c(2, 2))
  # Named by column, so the mapping survives reordering or subsetting by name.
  expect_equal(names(attr(out, "requested_time")), time_cols)
})

test_that("the raw layout carries no mapping when times were not requested", {
  vals <- list(matrix(rnorm(6), nrow = 3, ncol = 2))
  cells <- data.frame(population = "Index", stringsAsFactors = FALSE)
  out <- mlumr:::.surv_result_frame(
    vals, cells, "survival", summary = FALSE,
    probs = c(0.025, 0.5, 0.975), times_out = c(1, 2)
  )
  expect_null(attr(out, "requested_time"))
})

test_that("the origin row does not claim a requested time", {
  # A survival curve gets an S(0) = 1 row prepended. That row answers no
  # request, so `requested_time` is set to NA for it. It was then swept up by
  # the numeric-column assignment that gives the origin value to the summarized
  # quantities, so the row came back saying `requested_time = 1`: a claim that
  # someone had asked for time 1, in the very column added to make the mapping
  # machine-readable.
  vals <- list(matrix(rnorm(6), nrow = 3, ncol = 2))
  cells <- data.frame(treatment = "A", population = "Index",
                      stringsAsFactors = FALSE)
  out <- mlumr:::.surv_result_frame(
    vals, cells, "survival", summary = TRUE,
    probs = c(0.025, 0.5, 0.975),
    times_out = c(2, 5), origin = 1, requested_times = c(2.1, 5)
  )

  expect_equal(out$time, c(0, 2, 5))
  expect_true(is.na(out$requested_time[1]))
  expect_equal(out$requested_time[-1], c(2.1, 5))
  # The origin row still carries the origin in the quantities it belongs to,
  # which is what the assignment is for.
  expect_equal(out$mean[1], 1)
  expect_equal(out$sd[1], 0)
  # And the labels are untouched, the other half of the same assignment.
  expect_equal(out$treatment[1], "A")
})

# ---- a Stan run that produced nothing says so ------------------------------

test_that("a chain that wrote no CSV is reported, not asserted about", {
  g <- mlumr:::.assert_cmdstan_output
  real <- tempfile(fileext = ".csv")
  writeLines("x", real)
  on.exit(unlink(real), add = TRUE)
  # The ordinary case: every claimed file is there.
  expect_true(g(real, 1L))
  expect_true(g(c(real, real), 2L))
  # `cmdstanr` counts a QUEUED chain, whose process never started, among the
  # chains worth reading, so it hands back a path to a file that was never
  # written. Reading it aborted inside `checkmate` with nothing but a
  # tempdir path to go on.
  gone <- file.path(tempdir(), "mlumr_survival-000000000000-01-000000.csv")
  expect_error(g(c(real, gone), 2L), "1 of 2 chain\\(s\\) reported output")
  expect_error(g(gone, 1L), "not on disk")
  # An absent file says a chain left nothing behind, not why.
  expect_error(g(gone, 1L), "left no draws to read")
  msg <- tryCatch(g(gone, 1L), error = conditionMessage)
  expect_false(grepl("rather than of the model", msg, fixed = TRUE))
  expect_match(msg, "Nothing further was reported about it")
  # The evidence that DOES bear on the cause is carried instead of dropped.
  # Asking cmdstanr for the paths can itself fail, and that message used to
  # be flattened to an empty vector before the generic report went out.
  with_err <- tryCatch(
    g(character(0), 2L, retrieval_error = "boom while listing outputs"),
    error = conditionMessage
  )
  expect_match(with_err, "boom while listing outputs")
  expect_match(with_err, "asking cmdstanr for the output paths failed")
  with_codes <- tryCatch(g(character(0), 2L, return_codes = c(0L, 70L)),
                         error = conditionMessage)
  expect_match(with_codes, "CmdStan return code\\(s\\) 0, 70")
  both <- tryCatch(g(gone, 1L, retrieval_error = "boom",
                     return_codes = 70L), error = conditionMessage)
  expect_match(both, "boom; CmdStan return code\\(s\\) 70")
  # An installed cmdstanr that does not report codes leaves the message
  # without them rather than without a message.
  expect_match(tryCatch(g(gone, 1L, return_codes = NULL),
                        error = conditionMessage),
               "Nothing further was reported")
  # A chain that ran and FAILED is dropped by cmdstanr and the run continues
  # on what finished, so a shorter list of real files is not an error.
  expect_true(g(real, 2L))
  # Nothing at all is its own message.
  expect_error(g(character(0), 2L), "none of the 2 chain\\(s\\)")
})
