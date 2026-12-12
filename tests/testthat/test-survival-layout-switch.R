# Two-treatment survival fits are made by the layout programs
# (mlumr_survival.stan, mlumr_survival_mspline.stan). Each case is fitted
# twice through mlumr() with the same seed: as a default fit, and with the
# sampler sent to the two-treatment program that fitted the model before
# (mlumr_survival_spfa.stan and its three companions) on the same data. The
# draws, and everything a user reads from the fit, must be identical: the
# printed fit and summary, the priors, the diagnostics, every prediction and
# effect, and the data of every plot. The layout programs declare the same
# unconstrained parameters in the same order and add the same terms to the
# target in the same order, so the sampler takes the same path.

skip_on_cran()

# Value, warnings and messages of an expression; an error is a value too.
.switch_grab <- function(expr) {
  notes <- character()
  value <- withCallingHandlers(
    tryCatch(expr, error = function(e) {
      structure(conditionMessage(e), class = "switch_error")
    }),
    warning = function(w) {
      notes <<- c(notes, conditionMessage(w))
      invokeRestart("muffleWarning")
    },
    message = function(m) {
      notes <<- c(notes, conditionMessage(m))
      invokeRestart("muffleMessage")
    }
  )
  list(value = value, notes = notes)
}

.switch_printed <- function(x) .switch_grab(utils::capture.output(print(x)))

# The layers, labels and scales of a plot, without its environments.
.switch_plot <- function(expr) {
  g <- .switch_grab(expr)
  if (inherits(g$value, "ggplot")) {
    built <- ggplot2::ggplot_build(g$value)
    g$value <- list(data = built$data, labels = g$value$labels)
  }
  g
}

# One fit through mlumr(), with the sampler sent to `program` (or to the
# program mlumr() asks for when NULL), and the program mlumr() asked for.
.switch_fit <- function(data, args, program = NULL) {
  backend <- .mlumr_fit_backend
  asked <- new.env(parent = emptyenv())
  local_mocked_bindings(
    .mlumr_fit_backend = function(engine, model_name, stan_data, ...) {
      asked$program <- model_name
      backend(engine, program %||% model_name, stan_data, ...)
    },
    .package = "mlumr"
  )
  fitted <- .switch_grab(do.call(mlumr, c(
    list(data), args,
    list(engine = "rstan", chains = 1, iter = 200, warmup = 100, seed = 2026,
         refresh = 0, verbose = FALSE)
  )))
  list(fit = fitted$value, notes = fitted$notes, asked = asked$program)
}

# What a user reads from a survival fit.
.switch_outputs <- function(fit) {
  # Some notes are shown once per session. Clear their flags here and again
  # on return, so that the outputs of each fit carry the same notes whichever
  # fit is read first.
  shown <- options(mlumr.survival_loo_warned = NULL,
                   mlumr.marginal_hr_note = NULL,
                   mlumr.transport_baseline_note = NULL)
  on.exit(options(shown), add = TRUE)
  newdata <- fit$data$ipd$data[1:4, ]
  out <- list(
    fit = fit[setdiff(names(fit), "stanfit")],
    print = .switch_printed(fit),
    # summary() returns the fit, with the native fit of the program that
    # made it; only what it holds besides that is compared.
    summary = .switch_grab(summary(fit)[setdiff(names(fit), "stanfit")]),
    print_summary = .switch_printed(summary(fit)),
    prior_summary = .switch_printed(prior_summary(fit)),
    check_diagnostics = .switch_grab(
      utils::capture.output(check_diagnostics(fit))
    ),
    dic = .switch_grab(unclass(calculate_dic(fit))),
    marginal = .switch_grab(marginal_effects(fit)),
    marginal_draws = .switch_grab(marginal_effects(fit, summary = FALSE)),
    marginal_print = .switch_printed(marginal_effects(fit)),
    marginal_at_time = .switch_grab(marginal_effects(fit, at_time = 2)),
    marginal_newdata = .switch_grab(marginal_effects(fit, newdata = newdata)),
    conditional = .switch_grab(conditional_effects(fit)),
    conditional_predict = .switch_grab(conditional_predict(fit)),
    plot_marginal = .switch_plot(plot(marginal_effects(fit))),
    plot_conditional = .switch_plot(plot(conditional_effects(fit))),
    plot_prior_posterior = .switch_plot(plot_prior_posterior(fit)),
    plot_prior_posterior_shapes = .switch_plot(
      plot_prior_posterior(fit, pars = c("aux_val", "aux_val_cmp"))
    )
  )
  if (requireNamespace("loo", quietly = TRUE)) {
    out$loo <- .switch_grab(calculate_loo(fit)$estimates)
    out$waic <- .switch_grab(calculate_waic(fit)$estimates)
  }
  out$predict_times <- .switch_grab(predict(fit, type = "survival",
                                            times = c(0.5, 3)))
  out$ranks <- .switch_grab(posterior_ranks(fit, lower_better = FALSE,
                                            type = "rmst"))
  out$ranks_time <- .switch_grab(posterior_ranks(fit, lower_better = FALSE,
                                                 times = 2))
  for (effect in c("hr", "rmstd", "rmstr")) {
    out[[effect]] <- .switch_grab(marginal_effects(fit, effect = effect))
    out[[paste0(effect, "_forest")]] <- .switch_plot(mlumr_forest(
      marginal_effects(fit, effect = effect)
    ))
  }
  for (type in c("survival", "hazard", "cumhaz", "rmst", "median", "loghr")) {
    out[[type]] <- .switch_grab(predict(fit, type = type))
    out[[paste0(type, "_draws")]] <- .switch_grab(
      predict(fit, type = type, summary = FALSE)
    )
    out[[paste0(type, "_newdata")]] <- .switch_grab(
      predict(fit, type = type, newdata = newdata)
    )
    out[[paste0(type, "_plot")]] <- .switch_plot(plot(predict(fit,
                                                              type = type)))
  }
  out
}

test_that("a survival fit is the two-treatment program's fit, output by output", {
  right <- .capture_survival_data("right")$integrated
  interval <- .capture_survival_data("interval")$integrated
  cases <- list(
    weibull_spfa = list(right, list(distribution = "weibull", model = "spfa")),
    weibull_spfa_none = list(right, list(distribution = "weibull",
                                         model = "spfa", aux_by = "none")),
    exponential_relaxed = list(right, list(distribution = "exponential",
                                           model = "relaxed")),
    lognormal_relaxed = list(right, list(distribution = "lognormal",
                                         model = "relaxed")),
    lognormal_spfa = list(right, list(distribution = "lognormal",
                                      model = "spfa")),
    gengamma_relaxed = list(right, list(distribution = "gengamma",
                                        model = "relaxed")),
    weibull_spfa_censoring = list(interval, list(distribution = "weibull",
                                                 model = "spfa")),
    mspline_spfa = list(right, list(distribution = "mspline", model = "spfa")),
    pexp_relaxed_censoring = list(interval, list(distribution = "pexp",
                                                 model = "relaxed"))
  )
  for (id in names(cases)) {
    data <- cases[[id]][[1L]]
    args <- cases[[id]][[2L]]
    info <- .survival_distribution_info(args$distribution)
    frozen_program <- paste0(info$stan_prefix, "_", args$model)
    layout <- .switch_fit(data, args)
    frozen <- .switch_fit(data, args, program = frozen_program)
    expect_identical(layout$asked, info$stan_prefix, label = id)
    expect_identical(frozen$asked, info$stan_prefix, label = id)
    expect_s3_class(layout$fit, "mlumr_fit")
    expect_identical(layout$fit$model_name, frozen_program, label = id)
    expect_identical(layout$notes, frozen$notes, label = paste(id, "notes"))
    now <- .switch_outputs(layout$fit)
    was <- .switch_outputs(frozen$fit)
    expect_identical(names(now), names(was))
    # identical() rather than expect_identical(): the comparison report of
    # two differing plot or table objects can itself fail.
    for (output in names(was)) {
      expect_true(identical(now[[output]], was[[output]]),
                  label = paste(id, output, "identical"))
    }
  }
})
