# A refit replays the layout of a fit to data with more than two treatments or
# studies, and the priors of its hierarchical intercepts, so the replayed call
# sends the Stan data of the original fit. prior_sensitivity() and
# integration_sensitivity() refuse such fits for now
# (test-several-treatments-consumers.R); the replay they will use is checked
# here directly.

.layout_args <- c("intercepts", "relax", "slope_class", "prior_trt",
                  "prior_het")

test_that("a refit replays intercepts, relax, slope_class, prior_trt and prior_het", {
  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  sim <- .sim_several("normal", "hierarchical")
  cases <- list(
    list(model = "spfa"),
    list(model = "relaxed", relax = "x1", intercepts = "treatment"),
    list(model = "relaxed", relax = "x1",
         slope_class = c(A = "k1", B = "k2", C = "k2"),
         intercepts = "hierarchical",
         prior_trt = prior_student_t(5, 0.2, 1.5),
         prior_het = prior_exponential(2)),
    # The default treatment difference prior, rescaled by sd(y) again.
    list(model = "spfa", intercepts = "hierarchical",
         prior_het = prior_normal(0, 0.5))
  )
  for (case in cases) {
    fit <- suppressWarnings(do.call(.several_fit, c(list(sim$data), case)))
    sent <- env$stan_data
    args <- .refit_args(fit, verbose = FALSE)
    given <- case[intersect(names(case), .layout_args)]
    if (is.null(given$intercepts)) given$intercepts <- "study"
    if (identical(given$intercepts, "hierarchical") &&
          is.null(given$prior_trt)) {
      given$prior_trt <- default_prior_trt()
    }
    expect_identical(args[names(given)], given)
    expect_false(any(setdiff(.layout_args, names(given)) %in% names(args)))
    suppressWarnings(.refit(args, list()))
    expect_identical(env$stan_data, sent)
  }
})

test_that("the replay of a two-treatment fit is unchanged", {
  d <- .net_distr()
  dat <- .net_integrate(.net_classic(), x1 = d$x1, x2 = d$x2)
  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  fit <- .several_fit(dat, model = "spfa")
  args <- .refit_args(fit, verbose = FALSE)
  expect_false(any(.layout_args %in% names(args)))
})

test_that("a refit's `...` cannot override the layout or its priors", {
  for (nm in .layout_args) {
    dots <- stats::setNames(list(NULL), nm)
    expect_error(.refit_dots(dots, "prior_sensitivity"),
                 paste0("cannot override the scenario-defining argument\\(s\\): ",
                        nm))
  }
})
