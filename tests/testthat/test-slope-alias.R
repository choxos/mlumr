# A slope the aggregate row means do not separate from its intercepts is
# refused only for an alias the likelihood demonstrably has. A negative
# binomial row also matches its variance, and under a nonlinear link rows
# with equal declared means on different integration points may separate the
# slope, so those are reported as not established and fitted with a warning.

test_that("a negative binomial row's size moves with the slope", {
  # The aggregate total of `nb2_arm_total_lpmf()`: mean n * (mean rate),
  # size n * phi * (mean rate)^2 / mean(rate^2), over an equal-weight grid
  # x = (-1, 1). The intercept is set at each slope so the mean rate is one.
  x <- c(-1, 1)
  row <- function(beta, phi) {
    alpha <- -log(mean(exp(beta * x)))
    rate <- exp(alpha + beta * x)
    size <- 34 * phi * mean(rate)^2 / mean(rate^2)
    c(mean = mean(rate), size = size,
      ll = stats::dnbinom(50, mu = 34 * mean(rate), size = size, log = TRUE))
  }
  flat <- row(0, 2)
  up <- row(log(2), 2)
  down <- row(-log(2), 2)
  expect_equal(c(flat[["mean"]], up[["mean"]], down[["mean"]]), c(1, 1, 1),
               tolerance = 1e-12)
  expect_equal(c(flat[["size"]], up[["size"]]), c(68, 50), tolerance = 1e-12)
  expect_equal(flat[["ll"]], -5.241855, tolerance = 1e-6)
  expect_equal(up[["ll"]], -5.071809, tolerance = 1e-6)
  # With phi held, the slope moves the likelihood at a fixed mean.
  expect_gt(abs(up[["ll"]] - flat[["ll"]]), 0.1)
  # A symmetric grid gives the slope's magnitude, not its sign.
  expect_equal(up[["ll"]], down[["ll"]], tolerance = 1e-12)
  # With phi free, one grid gives only phi times the size factor.
  freed <- row(log(2), 2.72)
  expect_equal(freed[["size"]], 68, tolerance = 1e-12)
  expect_equal(freed[["ll"]], flat[["ll"]], tolerance = 1e-12)
})

# Three treatments with one covariate x: A and B with patients, C with the
# aggregate rows of one study. `points` sets C's integration points:
# "constant" puts every point at x = 0.2; "merged" gives the second row the
# first row's points.
.alias_data <- function(family, means = 0.2, sds = 1,
                        points = c("integrated", "constant", "merged",
                                   "merged constant")) {
  points <- match.arg(points)
  patients <- function(trt, shift) {
    i <- seq_len(60)
    y <- if (family == "binomial") {
      as.integer((i * 7L) %% 10L < 4L)
    } else {
      (i * 7L) %% 5L
    }
    df <- data.frame(study = paste("Trial", trt), trt = trt,
                     x = shift + ((i %% 11L) - 5) / 5, y = y, E = 1)
    set_ipd(df, "trt", "y", "x", family = family, study = "study",
            exposure = if (family != "binomial") "E")
  }
  agd <- data.frame(study = "Trial C", trt = "C", n = 100,
                    r = 40 + 5 * seq_along(means), E = 100, x_mean = means,
                    x_sd = sds)
  args <- list(agd, "trt", family = family, cov_means = "x_mean",
               cov_sds = "x_sd", study = "study")
  args <- c(args, switch(
    family,
    binomial = list(outcome_n = "n", outcome_r = "r"),
    poisson = list(outcome_r = "r", outcome_E = "E",
                   rate_row_weights = "exposure"),
    negbinomial = list(outcome_n = "n", outcome_r = "r", outcome_E = "E")
  ))
  dat <- add_integration(
    combine_data(list(patients("A", 0), patients("B", 0.5)),
                 do.call(set_agd, args)),
    n_int = 64L, verbose = FALSE,
    x = distr(stats::qnorm, mean = x_mean, sd = x_sd)
  )
  pts <- dat$integration_points
  if (points %in% c("merged", "merged constant")) pts[2L, , ] <- pts[1L, , ]
  if (points %in% c("constant", "merged constant")) pts[, , "x"] <- 0.2
  dat$integration_points <- pts
  dat
}

.c_slope <- function(tab) tab[tab$label %in% "C", ]

# The table, and what mlumr() does with the layout through the mocked
# backend: the error, or the warnings and whether the backend was reached.
# A normal covariate has a mirror image where the rows inform its slope
# beyond their means, which `allow` lets mlumr() fit.
.alias_verdict <- function(dat, allow = "mirror") {
  tab <- check_identification(dat, model = "relaxed",
                              verbose = FALSE)$parameters
  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  seen <- character()
  err <- tryCatch(
    withCallingHandlers(
      .several_fit(dat, model = "relaxed", allow_unidentified = allow),
      warning = function(w) {
        seen <<- c(seen, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    ),
    error = conditionMessage
  )
  list(row = .c_slope(tab), error = if (is.character(err)) err,
       warnings = seen, reached = identical(env$calls, 1L))
}

.variance_reason <- paste(
  "The aggregate means cannot separate the `x` slope for group C from its",
  "intercept. The moment-matched variances of its rows may constrain the",
  "slope, so check how the slope and the transported treatment effect",
  "change under other priors or a shared slope."
)

test_that("negative binomial rows on a varying grid are not established", {
  dat <- .alias_data("negbinomial")
  expect_match(.alias_verdict(dat, allow = character())$error,
               "exact mirror image: group C", fixed = TRUE)
  v <- .alias_verdict(dat)
  expect_true(is.na(v$row$identified))
  expect_identical(v$row$reason, .variance_reason)
  expect_null(v$error)
  expect_true(v$reached)
  expect_true(.variance_reason %in% v$warnings)

  # Rows merged by integration: the same, with the merged rows named.
  v <- .alias_verdict(.alias_data("negbinomial", c(0.2, 0.25),
                                  points = "merged"))
  expect_true(is.na(v$row$identified))
  merged <- paste(.variance_reason,
                  "Integration merged aggregate rows 1 and 2")
  expect_true(startsWith(v$row$reason, merged) &&
                grepl("use more integration points", v$row$reason,
                      fixed = TRUE))
  expect_true(v$reached)
  expect_true(v$row$reason %in% v$warnings)
})

test_that("a covariate constant over every grid is still an alias", {
  v <- .alias_verdict(.alias_data("negbinomial", points = "constant"))
  expect_false(v$row$identified)
  expect_identical(v$row$reason, paste(
    "each intercept of the group holds a single row, which the intercept",
    "absorbs"
  ))
  expect_match(v$error, "group 'C', covariate x (each intercept", fixed = TRUE)
  expect_false(v$reached)

  v <- .alias_verdict(.alias_data("negbinomial", c(0.2, 0.25),
                                  points = "merged constant"))
  expect_false(v$row$identified)
  expect_match(v$error, "group 'C', covariate x (integration merged",
               fixed = TRUE)
  expect_false(v$reached)
})

test_that("rows read through their mean alone still stop on one grid", {
  for (family in c("poisson", "binomial")) {
    v <- .alias_verdict(.alias_data(family))
    expect_false(v$row$identified, label = family)
    expect_match(v$error, paste(
      "group 'C', covariate x (each intercept of the group holds a single",
      "row, which the intercept absorbs)"
    ), fixed = TRUE)
    v <- .alias_verdict(.alias_data(family, c(0.2, 0.25), points = "merged"))
    expect_false(v$row$identified, label = family)
    expect_match(v$error, "group 'C', covariate x (integration merged",
                 fixed = TRUE)
  }
})

test_that("equal declared means on different grids are not established", {
  reason <- paste(
    "The declared means cannot separate the `x` slope for group C from its",
    "intercept. The means the likelihood integrates over the rows' differing",
    "integration points may separate it, weakly, so check how the slope and",
    "the transported treatment effect change under other priors or a shared",
    "slope."
  )
  for (family in c("poisson", "binomial")) {
    dat <- .alias_data(family, c(0.2, 0.2), c(0.5, 1.5))
    expect_match(.alias_verdict(dat, allow = character())$error,
                 "exact mirror image: group C", fixed = TRUE)
    v <- .alias_verdict(dat)
    expect_true(is.na(v$row$identified), label = family)
    expect_identical(v$row$reason, reason)
    expect_null(v$error)
    expect_true(v$reached)
    expect_true(reason %in% v$warnings)
  }
})

test_that("print and summary tell the three verdicts apart", {
  dat <- .alias_data("negbinomial")
  printed <- utils::capture.output(check_identification(dat,
                                                        model = "relaxed"))
  expect_true(any(grepl("NOT ESTABLISHED: The aggregate means", printed,
                        fixed = TRUE)))
  expect_false(any(grepl("NOT IDENTIFIED", printed, fixed = TRUE)))

  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  fit <- suppressWarnings(.several_fit(dat, model = "relaxed",
                                       allow_unidentified = "mirror"))
  expect_true(is.na(.c_slope(fit$layout$identification)$identified))
  shown <- utils::capture.output(summary(fit))
  expect_true(any(grepl("identified NA: the row means do not establish",
                        shown, fixed = TRUE)))
})
