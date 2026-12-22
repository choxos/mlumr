# Tests for prior_summary.mlumr_fit()
#
# Pure-R tests: no Stan, no sampling. The method inspects a stored
# `priors` list on the fit object, so we construct minimal fit stubs
# that exercise the three branches the method cares about:
#
#   1. Broadcast homogeneous prior (all coefficients share mean/sd,
#      no autoscaling).
#   2. Per-coefficient prior table (heterogeneous scales OR autoscaled).
#   3. Default-prior tag footer (written when $default = TRUE).

make_fit_stub <- function(priors) {
  structure(list(priors = priors), class = "mlumr_fit")
}

resolved_beta <- function(mean, sd, dist = 0L, df = 3,
                          autoscale = rep(FALSE, length(mean)),
                          sd_x = rep(1, length(mean)),
                          covariate_names = paste0("x", seq_along(mean))) {
  list(
    mean = as.numeric(mean),
    sd   = as.numeric(sd),
    dist = as.integer(dist),
    df   = df,
    autoscale = as.logical(autoscale),
    sd_x = as.numeric(sd_x),
    covariate_names = covariate_names
  )
}

tag_default <- function(prior) {
  prior$default <- TRUE
  prior$version <- "0.1.0"
  prior
}


test_that("broadcast summary is used when priors are homogeneous", {
  priors <- list(
    intercept = prior_normal(0, 10),
    beta = prior_normal(0, 2.5),
    beta_resolved = resolved_beta(mean = rep(0, 3), sd = rep(2.5, 3))
  )
  fit <- make_fit_stub(priors)

  out <- capture.output(prior_summary(fit))

  # Broadcast line names the prior and the covariate count
  expect_true(any(grepl("normal\\(0, 2\\.5\\) applied to all 3 covariate", out)))
  # Per-coefficient table should NOT be printed in the broadcast branch
  expect_false(any(grepl("coefficient\\s+mean\\s+scale", out)))
})


test_that("per-coefficient table is used when resolved scales differ", {
  priors <- list(
    intercept = prior_normal(0, 10),
    beta = list(prior_normal(0, 2.5), prior_normal(0, 1)),
    beta_resolved = resolved_beta(mean = c(0, 0), sd = c(2.5, 1),
                                  covariate_names = c("age", "sex"))
  )
  fit <- make_fit_stub(priors)

  out <- capture.output(prior_summary(fit))

  # Header identifies the family
  expect_true(any(grepl("Family: normal", out)))
  # Table header and at least one coefficient row
  expect_true(any(grepl("coefficient", out)))
  expect_true(any(grepl("\\bage\\b", out)))
  expect_true(any(grepl("\\bsex\\b", out)))
})


test_that("autoscaled coefficients are flagged and the footnote is printed", {
  # Coefficient 2 autoscaled from 2.5 by sd_x = 2 -> scale 1.25.
  priors <- list(
    intercept = prior_normal(0, 10),
    beta = list(prior_normal(0, 2.5), prior_normal(0, 2.5, autoscale = TRUE)),
    beta_resolved = resolved_beta(
      mean = c(0, 0),
      sd   = c(2.5, 1.25),
      autoscale = c(FALSE, TRUE),
      sd_x = c(1, 2),
      covariate_names = c("age", "bmi")
    )
  )
  fit <- make_fit_stub(priors)

  out <- capture.output(prior_summary(fit))

  # The autoscaled row is flagged with its mode; a fit that records no mode
  # autoscaled as "standardized", the meaning of TRUE.
  expect_true(any(grepl("^\\s+bmi\\s.*standardized", out)))
  # The footnote explains the convention
  note <- paste("standardized rows: mean = user_mean / sd_x and",
                "scale = user_scale / sd_x")
  expect_true(any(grepl(note, out, fixed = TRUE)))
})


test_that("default priors are tagged with (package default, mlumr <version>)", {
  priors <- list(
    intercept = tag_default(prior_normal(0, 10)),
    beta = tag_default(prior_normal(0, 2.5)),
    beta_resolved = resolved_beta(mean = rep(0, 2), sd = rep(2.5, 2))
  )
  fit <- make_fit_stub(priors)

  out <- capture.output(prior_summary(fit))

  # Both the intercept and beta blocks carry the default tag
  default_lines <- grep("package default, mlumr", out, value = TRUE)
  expect_gte(length(default_lines), 2L)
  expect_true(all(grepl("0\\.1\\.0", default_lines)))
})


test_that("sigma prior block is printed only when sigma is present", {
  priors_no_sigma <- list(
    intercept = prior_normal(0, 10),
    beta = prior_normal(0, 2.5),
    beta_resolved = resolved_beta(mean = 0, sd = 2.5)
  )
  out_no <- capture.output(prior_summary(make_fit_stub(priors_no_sigma)))
  expect_false(any(grepl("Residual SD", out_no)))

  priors_sigma <- priors_no_sigma
  priors_sigma$sigma <- prior_exponential(rate = 1)
  out_yes <- capture.output(prior_summary(make_fit_stub(priors_sigma)))
  expect_true(any(grepl("Residual SD", out_yes)))
  # Exponential priors are rendered by rate, not (mean, sd)
  expect_true(any(grepl("exponential\\(rate = 1\\)", out_yes)))
})


test_that("prior_summary errors on fits missing the priors slot", {
  fit <- structure(list(), class = "mlumr_fit")
  expect_error(prior_summary(fit), "No prior information stored")
})


test_that("prior_summary validates digits", {
  priors <- list(
    intercept = prior_normal(0, 10),
    beta = prior_normal(0, 2.5),
    beta_resolved = resolved_beta(mean = 0, sd = 2.5)
  )
  fit <- make_fit_stub(priors)

  expect_error(prior_summary(fit, digits = 0), "`digits`")
  expect_error(prior_summary(fit, digits = c(2, 3)), "`digits`")
  expect_error(prior_summary(fit, digits = NA_real_), "`digits`")
})


test_that("prior_summary rejects malformed resolved beta metadata", {
  priors <- list(
    intercept = prior_normal(0, 10),
    beta = prior_normal(0, 2.5),
    beta_resolved = list(mean = 0, sd = 2.5)
  )
  fit <- make_fit_stub(priors)

  expect_error(prior_summary(fit), "Resolved beta prior metadata")
})


test_that("prior_summary prints beta prior lists for older fit metadata", {
  priors <- list(
    intercept = prior_normal(0, 10),
    beta = list(prior_normal(0, 2.5), prior_normal(0, 1))
  )
  fit <- make_fit_stub(priors)

  out <- capture.output(prior_summary(fit))

  expect_true(any(grepl("beta\\[1\\]: normal\\(0, 2\\.5\\)", out)))
  expect_true(any(grepl("beta\\[2\\]: normal\\(0, 1\\)", out)))
})


test_that("prior_summary default method rejects unsupported classes", {
  expect_error(prior_summary(list()), "no method for class")
})


test_that("Student-t priors render their df", {
  priors <- list(
    intercept = prior_student_t(df = 7, 0, 10),
    beta = prior_student_t(df = 5, 0, 2.5),
    beta_resolved = resolved_beta(
      mean = rep(0, 2), sd = rep(2.5, 2), dist = 1L, df = 5
    )
  )
  out <- capture.output(prior_summary(make_fit_stub(priors)))
  expect_true(any(grepl("student_t\\(df = 7", out)))
  expect_true(any(grepl("normal|student_t", out)))  # broadcast line
})

# A flexible survival baseline whose shape is regressed on age: its only
# auxiliary priors are `smooth` and `aux_reg_smooth`.
.shape_reg_stub <- function(prior) {
  structure(list(
    family = "survival", model = "spfa", distribution = "mspline",
    priors = list(
      intercept = prior_normal(0, 10), beta = prior_normal(0, 2.5),
      beta_resolved = resolved_beta(0, 2.5), smooth = prior_normal(0, 1),
      aux_reg_smooth = prior
    ),
    data = list(covariates = "age", ipd = list()),
    surv_controls = list(aux_regression = ~age),
    stan_data = list(n_aux_cov = 1L, aux_cov = 1L, aux_cov_sd = 10,
                     X_ipd = matrix(c(50, 70)))
  ), class = "mlumr_fit")
}

test_that("a flexible baseline's shape regression prior is not its shape prior", {
  fit <- .shape_reg_stub(prior_lognormal(0, 0.5))
  out <- capture.output(prior_summary(fit))
  expect_false(any(grepl("Survival auxiliary", out)))
  # Nor is it replayed as one.
  args <- .refit_args(fit, verbose = FALSE)
  expect_null(args[["prior_aux"]])
  expect_null(args[["prior_aux_reg"]])
  expect_identical(args[["prior_aux_reg_smooth"]], prior_lognormal(0, 0.5))
})

test_that("a shape regression prior per covariate unit is stated by family", {
  line <- function(prior) {
    grep("per unit", capture.output(prior_summary(.shape_reg_stub(prior))),
         value = TRUE)
  }
  # A width in units of the SD is divided by it.
  expect_match(line(prior_normal(0, 1)), "per unit normal(0, 0.1)",
               fixed = TRUE)
  # On the log scale, dividing by the SD moves the location alone.
  expect_match(line(prior_lognormal(0, 0.5)),
               "per unit lognormal(meanlog = -2.3, sdlog = 0.5)", fixed = TRUE)
  expect_match(line(prior_log_student_t(3, 0, 0.5)),
               "meanlog = -2.3, sdlog = 0.5)", fixed = TRUE)
  # The mean of an exponential is the inverse of its rate.
  expect_match(line(prior_exponential(2)), "per unit exponential(rate = 20)",
               fixed = TRUE)
})

test_that("small coefficient scales are shown and told apart", {
  shown <- function(sd) {
    priors <- list(
      intercept = prior_normal(0, 10), beta = lapply(sd, prior_normal, mean = 0),
      beta_resolved = resolved_beta(mean = c(0, 0), sd = sd,
                                    covariate_names = c("age", "sex"))
    )
    capture.output(prior_summary(make_fit_stub(priors)))
  }
  out <- shown(c(1e-04, 2))
  expect_match(grep("age", out, value = TRUE), "1e-04")
  expect_false(any(grepl("applied to all", shown(c(1e-13, 3e-13)))))
})
