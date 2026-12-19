# The outputs of the functions every family shares with the ordered family:
# mlumr() and what it stores, the print and summary methods, the prediction,
# effect and rank readers, the plots built from their results, the refit
# replay and the resolution rebuild, the scores, the one-line refusals and
# the benchmark tables. One mocked fit per family and shape; each output is
# kept whole (data frames with their attributes, printed text, messages,
# warnings and errors, and the labels, panels and layer data of each built
# plot). The stored copy was captured on the release tip before the ordered
# fits and readers; test-shared-readers-unchanged.R requires identity.

.shared_root <- function() {
  normalizePath(testthat::test_path("..", ".."), mustWork = TRUE)
}

# The tests' helpers (mocked backend, simulated data) in an environment of
# their own.
.shared_helpers <- function(root = .shared_root()) {
  env <- new.env(parent = asNamespace("mlumr"))
  for (f in list.files(file.path(root, "tests", "testthat"),
                       "^helper-.*[.]R$", full.names = TRUE)) {
    sys.source(f, envir = env)
  }
  env
}

# Run `expr` and keep its value without environments, with the messages and
# warnings it gave, or the error it stopped with.
.shared_run <- function(expr) {
  messages <- character(0)
  warnings <- character(0)
  value <- withCallingHandlers(
    tryCatch(expr, error = function(e) {
      structure(list(error = conditionMessage(e)), class = "shared_error")
    }),
    message = function(m) {
      messages <<- c(messages, conditionMessage(m))
      invokeRestart("muffleMessage")
    },
    warning = function(w) {
      warnings <<- c(warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  list(value = .shared_strip(value), messages = messages,
       warnings = warnings)
}

# A value as it can be compared across sessions: functions and environments
# dropped, a ggplot reduced to its labels, panels and built layer data.
.shared_strip <- function(x) {
  if (inherits(x, "ggplot")) {
    b <- ggplot2::ggplot_build(x)
    labels <- stats::setNames(lapply(names(x$labels),
                                     function(n) x$labels[[n]]),
                              names(x$labels))
    return(list(labels = labels, panels = b$layout$layout,
                data = lapply(b$data, as.data.frame),
                facet = class(x$facet)))
  }
  if (is.environment(x) || is.function(x)) return(NULL)
  if (is.list(x) && !is.data.frame(x)) {
    a <- attributes(x)
    out <- lapply(x, .shared_strip)
    attributes(out) <- a
    return(out)
  }
  a <- attributes(x)
  if (!is.null(a)) {
    keep <- setdiff(names(a), c(".Environment", "srcref"))
    attributes(x) <- lapply(a[keep], .shared_strip)
  }
  x
}

# Printed text, with the messages a print gives.
.shared_print <- function(fun, ...) {
  .shared_run(utils::capture.output(fun(...)))
}

# Draws for the scores: twenty log likelihood draws, the same every time.
.shared_scored <- function(fit) {
  ll <- grep("^log_lik", names(fit$draws), value = TRUE)
  if (!length(ll)) return(fit)
  withr::with_seed(2026, {
    d <- as.data.frame(matrix(-stats::rexp(20L * length(ll)), 20L,
                              dimnames = list(NULL, ll)), optional = TRUE)
  })
  fit$draws <- d
  fit$chain_ids <- rep(1:2, each = 10L)
  fit
}

# The outputs of one fit of the second shape.
.shared_network <- function(h, fit, pop, newdata, pooled) {
  me_args <- if (pooled) list(pool = "treatment", weights = "n") else list()
  rk_args <- if (pooled) list(weights = "n", effect = fit$family_effect)
  out <- list(
    stan_data = fit$stan_data_sent,
    fit = .shared_strip(fit[setdiff(names(fit), c("stanfit", "stan_data_sent",
                                                  "family_effect"))]),
    print = .shared_print(print, fit),
    summary = .shared_print(summary, fit),
    data_print = .shared_print(print, fit$data),
    predict = .shared_run(predict(fit, population = pop)),
    predict_link = .shared_run(predict(fit, population = pop, type = "link")),
    predict_draws = .shared_run(predict(fit, population = pop,
                                        summary = FALSE)),
    predict_newdata = .shared_run(predict(fit, newdata = newdata)),
    effects = .shared_run(do.call(marginal_effects,
                                  c(list(fit, population = pop), me_args))),
    effects_draws = .shared_run(do.call(
      marginal_effects, c(list(fit, population = pop, summary = FALSE),
                          me_args)
    )),
    conditional = .shared_run(do.call(
      conditional_effects, c(list(fit, newdata = newdata[1L, , drop = FALSE]),
                             me_args)
    )),
    conditional_predict = .shared_run(conditional_predict(
      fit, newdata = newdata[1L, , drop = FALSE]
    )),
    ranks = .shared_run(do.call(posterior_ranks,
                                c(list(fit, lower_better = TRUE,
                                       population = pop), rk_args))),
    rank_probs = .shared_run(do.call(posterior_rank_probs,
                                     c(list(fit, lower_better = TRUE,
                                            population = pop), rk_args))),
    refit_args = .shared_run(.refit_args(fit, verbose = FALSE)),
    resolution_data = .shared_run(.resolution_stan_data(fit, fit$data)),
    prior_summary = .shared_print(prior_summary, fit),
    dic = .shared_run(calculate_dic(fit)),
    bayes_r2 = .shared_run(bayes_R2(fit)),
    loo_r2 = .shared_run(loo_R2(fit)),
    plot_prior = .shared_run(plot_prior_posterior(fit)),
    fitted_rate = .shared_run(fitted_rate(fit)),
    check_binomial2 = .shared_run(check_binomial2(fit)),
    naive = .shared_run(naive(fit$data)),
    stc = .shared_run(stc(fit$data, n_boot = 20L, seed = 2026))
  )
  scored <- .shared_scored(fit)
  out$loo <- .shared_run(calculate_loo(scored))
  out$loo_arm <- .shared_run(calculate_loo(scored, unit = "arm"))
  out$waic <- .shared_run(calculate_waic(scored))
  for (nm in c("predict", "predict_link", "effects", "conditional", "ranks",
               "rank_probs")) {
    res <- tryCatch(switch(nm,
      predict = predict(fit, population = pop),
      predict_link = predict(fit, population = pop, type = "link"),
      effects = suppressMessages(do.call(
        marginal_effects, c(list(fit, population = pop), me_args)
      )),
      conditional = suppressMessages(do.call(
        conditional_effects, c(list(fit, newdata = newdata[1L, , drop = FALSE]),
                               me_args)
      )),
      ranks = suppressMessages(do.call(
        posterior_ranks, c(list(fit, lower_better = TRUE, population = pop),
                           rk_args)
      )),
      rank_probs = suppressMessages(do.call(
        posterior_rank_probs, c(list(fit, lower_better = TRUE,
                                     population = pop), rk_args)
      ))
    ), error = function(e) NULL)
    if (is.null(res)) next
    out[[paste0("plot_", nm)]] <- .shared_run(plot(res))
    out[[paste0("print_", nm)]] <- .shared_print(print, res)
  }
  out
}

# A mocked fit of the second shape, keeping the Stan data it sent.
.shared_network_fit <- function(h, data, ...) {
  env <- new.env()
  testthat::local_mocked_bindings(.mlumr_fit_backend = h$.several_backend(env),
                                  .package = "mlumr")
  fit <- suppressMessages(suppressWarnings(h$.several_fit(data, ...)))
  fit$stan_data_sent <- env$stan_data
  fit
}

#' Every capture, by family and shape
#' @noRd
.shared_capture <- function() {
  # Notes and warnings given once per session are given here as in a fresh
  # session, whatever ran before.
  set <- grep("^mlumr\\.", names(options()), value = TRUE)
  withr::local_options(stats::setNames(rep(list(NULL), length(set)), set))
  h <- .shared_helpers()
  out <- list()
  effect_of <- c(binomial = "lor", normal = "md", poisson = "rr",
                 negbinomial = "rr")
  for (family in c("binomial", "normal", "poisson", "negbinomial")) {
    sim <- h$.sim_several(family, "treatment")
    fit <- .shared_network_fit(h, sim$data, model = "spfa",
                               intercepts = "treatment")
    out[[paste0(family, "_treatment")]] <- .shared_network(
      h, fit, c("S1", "S2"), data.frame(x1 = c(0, 1), x2 = c(0.2, 0.5)),
      pooled = FALSE
    )
    sim <- h$.sim_several(family, "study")
    fit <- .shared_network_fit(h, sim$data, model = "spfa")
    fit$family_effect <- effect_of[[family]]
    out[[paste0(family, "_study")]] <- .shared_network(
      h, fit, "S1", data.frame(x1 = c(0, 1), x2 = c(0.2, 0.5)),
      pooled = TRUE
    )
  }
  sim <- h$.sim_several("binomial", "hierarchical")
  fit <- .shared_network_fit(h, sim$data, model = "spfa",
                             intercepts = "hierarchical",
                             prior_het = prior_normal(0, 0.5))
  out$binomial_hierarchical <- .shared_network(
    h, fit, "S1", data.frame(x1 = c(0, 1), x2 = c(0.2, 0.5)), pooled = FALSE
  )
  surv <- h$.sim_survival_several("three")
  fit <- .shared_network_fit(h, surv, model = "spfa",
                             distribution = "weibull")
  out$survival_three <- .shared_network(
    h, fit, "S1", data.frame(x1 = c(0, 1), x2 = c(0, 1)), pooled = FALSE
  )
  for (family in c("binomial", "normal", "poisson")) {
    data <- h$.capture_glm_data(family, 1L)$integrated
    fit <- h$.two_treatment_capture_fit(data, list(model = "spfa"))
    nd <- data.frame(x1 = c(0, 1), x2 = c(0, 1))
    out[[paste0(family, "_two_treatment")]] <- list(
      fit = .shared_strip(fit[setdiff(names(fit), "stanfit")]),
      print = .shared_print(print, fit),
      summary = .shared_print(summary, fit),
      predict = .shared_run(predict(fit)),
      predict_link = .shared_run(predict(fit, type = "link")),
      predict_newdata = .shared_run(predict(fit, newdata = nd)),
      effects = .shared_run(marginal_effects(fit)),
      conditional = .shared_run(conditional_effects(fit, newdata = nd)),
      conditional_predict = .shared_run(conditional_predict(fit,
                                                            newdata = nd)),
      ranks = .shared_run(posterior_ranks(fit, lower_better = TRUE)),
      refit_args = .shared_run(.refit_args(fit, verbose = FALSE)),
      plot_predict = .shared_run(plot(predict(fit))),
      plot_predict_link = .shared_run(plot(predict(fit, type = "link"))),
      plot_effects = .shared_run(plot(marginal_effects(fit))),
      plot_conditional = .shared_run(plot(conditional_effects(fit,
                                                              newdata = nd))),
      naive = .shared_run(naive(data))
    )
  }
  out
}
