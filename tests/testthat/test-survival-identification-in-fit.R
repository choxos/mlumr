# mlumr() builds the identification of survival fits, stops on what the data
# do not identify, warns on what they do not establish, and stores the table
# that print(), summary() and check_identification() report.

sim_arm <- function(trt, study, x1_mean = 0, x1_sd = 1, x2_mean = 0,
                    x2_sd = 1) {
  data.frame(trt = trt, study = study, x1_mean = x1_mean, x1_sd = x1_sd,
             x2_mean = x2_mean, x2_sd = x2_sd)
}

# The warnings an expression gives, and its value.
warnings_of <- function(expr) {
  said <- character(0)
  value <- withCallingHandlers(expr, warning = function(w) {
    said <<- c(said, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
  list(value = value, warnings = said)
}

mocked_fit <- function(data, ...) {
  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  .several_fit(data, ...)
}

test_that("a relaxed survival fit stores its table and warns", {
  dat <- .sim_survival_several("three")
  expect_warning(
    fit <- suppressMessages(mocked_fit(dat, model = "relaxed", relax = "x1",
                                       distribution = "weibull")),
    "Their locations cannot separate the `x1` slope for group B"
  )
  tab <- fit$layout$identification
  expect_false(is.null(tab))
  expect_true(anyNA(tab$identified))
  # One implementation: the check of the fit reads the same table.
  chk <- check_identification(fit, verbose = FALSE)$parameters
  expect_identical(chk$identified, tab$identified)
  expect_identical(chk$reason, tab$reason)
  out <- capture.output(suppressMessages(summary(fit)))
  expect_false(any(grepl("not assessed", out)))
  expect_true(any(grepl("mlumr\\(\\) fitted it with a warning", out)))
  old <- fit
  old$layout$identification <- NULL
  expect_true(any(grepl("not stored with this fit",
                        capture.output(suppressMessages(summary(old))))))
})

test_that("a survival slope the arms' locations leave aliased stops the fit", {
  dat <- .ssi_data(sim_arm("A", "S1"),
                   rbind(sim_arm("B", "S2", 0.3, 0, 0.1, 0),
                         sim_arm("C", "S3", -0.2, 1)))
  expect_error(
    suppressWarnings(suppressMessages(
      mocked_fit(dat, model = "relaxed", relax = "x1",
                 distribution = "weibull")
    )),
    "The data do not identify these slopes. Group 'B', covariate x1"
  )
  expect_output(check_identification(dat, model = "relaxed", relax = "x1"),
                "mlumr\\(\\) refuses this layout")
})

test_that("mlumr() fits a shape regression the arms of a group identify", {
  # Patients constant within each arm and differing between the arms of
  # one study identify the coefficient, which the check of patients within
  # an arm refused.
  dat <- .ssi_data(rbind(sim_arm("A", "S1", 0.2, 0),
                         sim_arm("B", "S1", -0.6, 0)),
                   sim_arm("C", "S2", 0.3, 1))
  fit <- suppressWarnings(suppressMessages(
    mocked_fit(dat, model = "spfa", distribution = "weibull",
               aux_regression = ~ x1)
  ))
  sr <- fit$shape_identification
  expect_true(sr$identified)
  expect_identical(sr$basis, "patient-level")
  expect_identical(check_identification(fit, verbose = FALSE)$shape_regression,
                   sr)
  expect_output(check_identification(fit), "Shape regression:")
})

test_that("mlumr() warns on a shape coefficient only arm points inform", {
  dat <- .ssi_data(sim_arm("A", "S1", 0.5, 0),
                   rbind(sim_arm("B", "S2", 0.3, 1),
                         sim_arm("C", "S3", -0.2, 0.8)))
  got <- warnings_of(suppressMessages(mocked_fit(
    dat, model = "spfa", distribution = "weibull", aux_regression = ~ x1
  )))
  expect_true(any(grepl(
    "only over the integration points of reconstructed arms (S2, B; S3, C)",
    got$warnings, fixed = TRUE
  )))
  expect_true(is.na(got$value$shape_identification$identified))
})

test_that("mlumr() refuses a shape coefficient nothing informs", {
  # Two-treatment data, which have no slope table to stop first.
  dat <- .ssi_data(sim_arm("A", "S1", 0.3, 0), sim_arm("B", "S2", 0.3, 0))
  expect_false(mlumr:::.is_network_data(dat))
  expect_error(
    suppressWarnings(suppressMessages(
      mocked_fit(dat, model = "spfa", distribution = "weibull",
                 aux_regression = ~ x1)
    )),
    "do not identify the shape regression coefficients of `x1`"
  )
})

test_that("the two-treatment relaxed survival warning counts the profiles", {
  dat <- .sim_survival_several("two")
  expect_warning(
    suppressMessages(mocked_fit(dat, model = "relaxed",
                                distribution = "weibull")),
    "one location profile for its K \\+ 1 parameters"
  )
})

test_that("a survival slope is refused only on an exact alias", {
  # Group B's one arm has points that differ only at 1e-17: numerically
  # aliased, not exactly, so not established and fitted with a warning.
  near <- .ssi_data(sim_arm("A", "S1"),
                    rbind(sim_arm("B", "S2", 0, 1e-17, 0.1, 0),
                          sim_arm("C", "S3", -0.2, 1)))
  layout <- mlumr:::.layout_skeleton(near, model = "relaxed", relax = "x1")
  tab <- mlumr:::.identification_table(near, layout, NULL, aux_by = ".study",
                                       baseline = "parametric")
  b <- tab[tab$label %in% "B" & tab$covariate == "x1", ]
  expect_true(is.na(b$identified))
  expect_match(b$reason, "close to an alias, which the stored values do not")
  # Centering would merge those points, so the fit keeps the origin. The
  # normal covariate of B and C also has a mirror image.
  got <- warnings_of(suppressMessages(mocked_fit(
    near, model = "relaxed", relax = "x1", distribution = "weibull",
    center = FALSE, allow_unidentified = "mirror"
  )))
  expect_true(any(grepl("close to an alias", got$warnings)))
})

test_that("mlumr() fits a large offset against small variation", {
  dat <- .ssi_data(sim_arm("A", "S1"), sim_arm("B", "S2", 1e6, 1), n = 100L)
  dat$ipd$data$x1 <- 1e6 + rep(c(-1, 1), 50)
  fit <- suppressWarnings(suppressMessages(
    mocked_fit(dat, model = "spfa", distribution = "weibull",
               aux_regression = ~ x1)
  ))
  expect_true(fit$shape_identification$identified)
})

# Every combination mlumr() fits with aux_regression reports the shape
# verdicts through check_identification(), print() and summary().
test_that("every fit with a shape regression reports its verdicts", {
  skip_on_cran()
  grid <- rbind(
    expand.grid(shape = "two", model = c("spfa", "relaxed"),
                intercepts = NA_character_,
                distribution = c("weibull", "mspline"),
                aux_by = c(".study", ".trt", "none"),
                stringsAsFactors = FALSE),
    expand.grid(shape = "replicated", model = c("spfa", "relaxed"),
                intercepts = c("study", "treatment", "hierarchical"),
                distribution = c("weibull", "mspline"),
                aux_by = c(".study", ".trt", "none"),
                stringsAsFactors = FALSE)
  )
  data <- list(two = .sim_survival_several("two"),
               replicated = .sim_survival_several("replicated"))
  fitted <- 0L
  for (i in seq_len(nrow(grid))) {
    g <- grid[i, ]
    info <- paste(g, collapse = " ")
    args <- list(data[[g$shape]], model = g$model,
                 distribution = g$distribution, aux_by = g$aux_by,
                 aux_regression = ~ x1, n_knots = 3)
    if (!is.na(g$intercepts)) args$intercepts <- g$intercepts
    if (identical(g$intercepts, "hierarchical")) {
      args$prior_het <- prior_normal(0, 0.5)
    }
    fit <- tryCatch(suppressWarnings(suppressMessages(
      do.call(mocked_fit, args)
    )), error = function(e) e)
    # Combinations mlumr() refuses (treatment intercepts with a shape per
    # study) have no fit to report.
    if (inherits(fit, "error")) {
      expect_match(conditionMessage(fit), "pools a treatment's studies",
                   info = info)
      next
    }
    fitted <- fitted + 1L
    # The mocked summary has no quantiles, which the printed tables read.
    for (col in c("mean", "sd", "2.5%", "50%", "97.5%", "Rhat", "ess_bulk")) {
      if (is.null(fit$summary[[col]])) fit$summary[[col]] <- 0
    }
    sr <- fit$shape_identification
    expect_false(is.null(sr), info = info)
    chk <- suppressWarnings(check_identification(fit, verbose = FALSE))
    expect_identical(chk$shape_regression, sr, info = info)
    shown <- c(capture.output(suppressMessages(print(fit))),
               capture.output(suppressMessages(summary(fit))))
    expect_identical(
      sum(grepl("Identification of the shape coefficients", shown)), 2L,
      info = info
    )
    expect_true(any(grepl("Shape regression", capture.output(
      suppressWarnings(check_identification(fit))
    ))), info = info)
  }
  expect_identical(fitted, 44L)
})

test_that("imputations whose shape verdicts differ are named", {
  dat <- .ssi_imputed_reach()
  fit <- suppressWarnings(suppressMessages(mocked_fit(
    dat, model = "spfa", distribution = "mspline", n_knots = 3,
    aux_regression = ~ x1
  )))
  expect_s3_class(fit, "mlumr_mi_fit")
  sr <- lapply(fit$fits, `[[`, "shape_identification")
  # The later spline coefficients of the second are not established, and
  # their weight moves against the slope through the simplex.
  expect_true(sr[[1L]]$identified)
  expect_true(is.na(sr[[2L]]$identified))
  got <- warnings_of(check_identification(fit, verbose = FALSE))
  expect_identical(got$value$imputations_differing, 2L)
  expect_true(all(c("shape_regression", "stored", "parameters") %in%
                    got$value$imputations_differ_in))
  expect_match(got$warnings, paste("imputation 2 differs from the first in",
                                   "the slope verdicts, the shape regression",
                                   "verdicts"),
               all = FALSE)
  expect_output(suppressWarnings(check_identification(fit)),
                "imputation 2 differs from the first")
})

test_that("every field of the verdict is compared across imputations", {
  dat <- .ssi_imputed_reach(ks = c(1L, 1L))
  fit <- suppressWarnings(suppressMessages(mocked_fit(
    dat, model = "relaxed", relax = "x1", distribution = "weibull",
    aux_regression = ~ x1
  )))
  verdicts <- lapply(fit$fits, function(f) {
    mlumr:::.slope_sources(f$data, f$layout, f$link, ".study", "parametric",
                           mlumr:::.fit_shape_regression(f))
  })
  none <- mlumr:::.imputations_differ(verdicts, fit$fits)
  expect_identical(none$imputations, integer(0))
  # Each field, changed in imputation 2 alone, is named.
  for (field in names(verdicts[[1L]])) {
    changed <- verdicts
    changed[[2L]][[field]] <- list(changed = TRUE)
    d <- mlumr:::.imputations_differ(changed, fit$fits)
    expect_identical(d$imputations, 2L, info = field)
    expect_identical(d$fields, field, info = field)
    expect_match(mlumr:::.imputations_differ_text(d), "imputation 2 differs",
                 info = field)
  }
  for (stored in c("identification", "shape_identification")) {
    fits <- fit$fits
    if (stored == "identification") {
      fits[[2L]]$layout$identification$identified[[1L]] <- NA
    } else {
      fits[[2L]]$shape_identification$identified <- NA
    }
    d <- mlumr:::.imputations_differ(verdicts, fits)
    expect_identical(d$fields, "stored", info = stored)
  }
  # A field one imputation has and another lacks is a difference too.
  added <- verdicts
  added[[2L]]$new_field <- 1
  expect_identical(mlumr:::.imputations_differ(added, fit$fits)$fields,
                   "new_field")
  expect_match(mlumr:::.imputations_differ_text(
    mlumr:::.imputations_differ(added, fit$fits)
  ), "in `new_field`")
})

test_that("a stop in one imputation refuses the whole imputed fit", {
  # Imputation 2 makes x1 constant over every shape group's stored values.
  dat <- .ssi_imputed_reach()
  flat <- dat$imputations[[2L]]
  flat$ipd$data$x1 <- 0
  flat$integration_points[, , 1L] <- 0
  dat$imputations[[2L]] <- flat
  expect_error(
    suppressWarnings(suppressMessages(mocked_fit(
      dat, model = "spfa", distribution = "weibull", aux_regression = ~ x1
    ))),
    "The fit to imputation 2 of 2 failed, so no result is returned"
  )
})
