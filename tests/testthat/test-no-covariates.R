# Data and fits with no covariates: an unadjusted comparison. The helper
# `.nocov_data()` gives two treatments with patients on one, several
# treatments with patients, and aggregate rows alone.

.nocov_intercepts <- function(shape) {
  if (shape == "two") "treatment" else c("study", "treatment", "hierarchical")
}

# The arguments a shape's intercepts and a survival baseline need.
.nocov_args <- function(family, shape, intercepts) {
  c(
    if (shape != "two" || family == "ordered") list(intercepts = intercepts),
    if (intercepts == "hierarchical") {
      list(prior_het = prior_normal(0, 1))
    },
    if (family == "survival" && shape != "two" &&
          intercepts == "treatment") list(aux_by = ".trt")
  )
}

test_that("data without covariates need no integration points", {
  for (family in .nocov_families) {
    for (shape in c("two", "patients", "rows")) {
      dat <- .nocov_data(family, shape)
      what <- paste(family, shape)
      expect_identical(dat$covariates, character(0), label = what)
      expect_identical(dat$n_covariates, 0L, label = what)
      expect_true(dat$has_integration, label = what)
      expect_identical(dim(dat$integration_points),
                       c(nrow(dat$agd$data), 1L, 0L), label = what)
      expect_output(print(dat), "Covariates: none (an unadjusted comparison)",
                    fixed = TRUE)
      expect_message(same <- add_integration(dat), "nothing to integrate over")
      expect_identical(same, dat, label = what)
    }
  }
  dat <- .nocov_data("binomial", "two")
  expect_error(add_integration(dat, x = distr(qbern, prob = 0.5)),
               "these data have no covariates")
  # One side with covariates and one without is still a mismatch.
  ipd <- set_ipd(data.frame(trt = "A", y = c(0, 1, 1), x = c(0, 1, 2)), "trt",
                 "y", "x")
  agd <- set_agd(data.frame(trt = "B", n = 10, r = 4), "trt", outcome_n = "n",
                 outcome_r = "r")
  expect_error(combine_data(ipd, agd), "Covariates must match")
})

test_that("the design of a fit without covariates is its intercepts", {
  for (family in .nocov_families) {
    for (shape in c("two", "patients", "rows")) {
      dat <- .nocov_data(family, shape)
      for (intercepts in .nocov_intercepts(shape)) {
        for (qr in c(FALSE, TRUE)) {
          what <- paste(family, shape, intercepts, qr)
          env <- new.env()
          local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                                .package = "mlumr")
          fit <- suppressWarnings(do.call(.nocov_fit, c(
            list(dat, qr = qr), .nocov_args(family, shape, intercepts)
          )))
          sd <- env$stan_data
          n_mu <- fit$layout$n_mu %||% 2L
          expect_identical(fit$model, "spfa", label = what)
          expect_identical(c(sd$n_cov, sd$n_slope_par, sd$nB), c(0L, 0L, n_mu),
                           label = what)
          expect_identical(dim(sd$X_ipd), c(as.integer(sd$n_ipd), 0L),
                           label = what)
          expect_identical(dim(sd$slope_map), c(1L, 0L), label = what)
          expect_identical(dim(sd$prior_slope_mean), c(1L, 0L), label = what)
          expect_null(fit$layout$identification, label = what)
          expect_false(any(grepl("^beta\\[", names(fit$draws))), label = what)
          # Each row of the design, mapped back, selects its intercept.
          design <- rbind(sd$Xq_ipd, matrix(sd$Xq_int, ncol = n_mu)) %*%
            solve(sd$R_inv)
          rows <- c(sd$mu_ipd, sd$mu_agd)
          expect_equal(unname(design), diag(n_mu)[rows, , drop = FALSE],
                       tolerance = 1e-10, label = what)
        }
      }
    }
  }
})

test_that("arguments about slopes are refused or ignored by name", {
  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  two <- .nocov_data("binomial", "two")
  rows <- .nocov_data("binomial", "rows")
  expect_error(.nocov_fit(two, model = "relaxed"), "there are none to relax")
  expect_error(.nocov_fit(rows, model = "relaxed"), "there are none to relax")
  expect_error(.nocov_fit(rows, relax = "x"), "`relax` names covariates")
  expect_error(.nocov_fit(two, center = 1), "these data have none")
  expect_warning(.nocov_fit(two, prior_beta = prior_normal(0, 1)),
                 "`prior_beta` is the prior of the covariate slopes")
  expect_warning(.nocov_fit(two), NA)
  expect_message(
    mlumr(two, chains = 1, iter = 2, warmup = 1, seed = 2026, refresh = 0),
    "No covariates: an unadjusted comparison"
  )
  surv <- .nocov_data("survival", "two")
  expect_error(.nocov_fit(surv, aux_regression = ~ x), "these data have none")
})

test_that("functions that read covariates refuse data without them by name", {
  dat <- .nocov_data("binomial", "patients")
  local_mocked_bindings(.mlumr_fit_backend = .agd_only_backend(new.env()),
                        .package = "mlumr")
  fit <- .nocov_fit(dat, intercepts = "treatment")
  none <- "these data have no covariates"
  expect_error(check_identification(dat), none)
  expect_error(check_identification(fit), none)
  expect_error(check_integration(dat), none)
  expect_error(compare_populations(dat), none)
  expect_error(stc(dat), "Use naive()", fixed = TRUE)
  expect_error(check_resolution(fit), none)
  expect_error(integration_sensitivity(fit), none)
  expect_error(conditional_effects(fit), none)
  expect_error(conditional_predict(fit), none)
  agd <- set_agd(data.frame(trt = "B", n = 10, r = 4), "trt", outcome_n = "n",
                 outcome_r = "r")
  expect_error(set_strata(agd, data.frame(row = 1, count = 10)),
               "have no covariates")
})

test_that("predictions and effects without covariates are those of the intercepts", {
  local_mocked_bindings(.mlumr_fit_backend = .agd_only_backend(new.env()),
                        .package = "mlumr")
  inverse <- list(binomial = stats::plogis, normal = identity, poisson = exp,
                  negbinomial = exp)
  num <- function(x) unname(as.matrix(as.data.frame(x)))
  target <- data.frame(any = 1)
  for (shape in c("two", "patients", "rows")) {
    for (family in names(inverse)) {
      what <- paste(family, shape)
      fit <- suppressWarnings(.nocov_fit(.nocov_data(family, shape)))
      mu <- num(fit$draws[if (shape == "two") {
        c("mu_index", "mu_comparator")
      } else {
        sprintf("mu[%d]", 1:4)
      }])
      expect_equal(num(predict(fit, newdata = target, summary = FALSE)),
                   inverse[[family]](mu), tolerance = 1e-10, label = what)
      effect <- c(binomial = "lor", normal = "md", poisson = "rr",
                  negbinomial = "rr")[[family]]
      a <- if (shape == "two") 1L else c(1, 1, 1, 2, 3)
      b <- if (shape == "two") 2L else c(2, 3, 4, 4, 4)
      d <- mu[, a, drop = FALSE] - mu[, b, drop = FALSE]
      if (effect == "rr") d <- exp(d)
      expect_equal(num(marginal_effects(fit, newdata = target, effect = effect,
                                        summary = FALSE)),
                   d, tolerance = 1e-10, label = what)
      if (shape != "two") {
        # A study population keeps its rows, which have no columns.
        for (pop in 1:4) {
          rows <- .target_rows(fit, pop)
          expect_identical(dim(rows$x), c(length(rows$w), 0L), label = what)
          expect_equal(sum(rows$w), 1, label = what)
        }
      }
    }
    fit <- suppressWarnings(suppressMessages(
      .nocov_fit(.nocov_data("survival", shape))
    ))
    cols <- if (shape == "two") {
      list(c("mu_index", "mu_comparator"), c("aux_val", "aux_val_cmp"))
    } else {
      list(sprintf("mu[%d]", 1:4), sprintf("aux_raw[1,%d]", 1:4))
    }
    mu <- num(fit$draws[cols[[1L]]])
    k <- num(fit$draws[cols[[2L]]])
    t1 <- fit$stan_data$pred_times[[2L]]
    s <- suppressMessages(predict(fit, type = "survival", times = t1,
                                  newdata = target, summary = FALSE))
    expect_equal(s[[ncol(s)]], as.vector(exp(-exp(mu) * t1^k)), tolerance = 1e-10,
                 label = paste("survival", shape))
  }
})

test_that("readers of the design's rows keep them when there are no columns", {
  local_mocked_bindings(.mlumr_fit_backend = .agd_only_backend(new.env()),
                        .package = "mlumr")
  num <- function(x) unname(as.matrix(as.data.frame(x)))
  for (shape in c("two", "patients")) {
    two <- shape == "two"
    mu <- if (two) c("mu_index", "mu_comparator") else sprintf("mu[%d]", 1:4)
    fit <- suppressWarnings(.nocov_fit(.nocov_data("poisson", shape)))
    expect_equal(num(fitted_rate(fit, summary = FALSE)),
                 exp(num(fit$draws[mu])), tolerance = 1e-10, label = shape)
    # No covariate varies, so the outcome SD of a population is sigma.
    fit <- suppressWarnings(.nocov_fit(.nocov_data("normal", shape)))
    effect <- function(e) {
      num(marginal_effects(fit, population = if (two) "both" else ".all",
                           effect = e, summary = FALSE))
    }
    expect_equal(effect("smd"), effect("md") / fit$draws[["sigma"]] %||%
                   fit$draws[["sigma[1]"]], tolerance = 1e-10, label = shape)
  }
  # The fit's own two populations are any target.
  fit <- .nocov_fit(.nocov_data("survival", "two"))
  own <- as.data.frame(suppressMessages(suppressWarnings(
    marginal_effects(fit, effect = "chr", summary = FALSE)
  )))
  target <- as.data.frame(suppressMessages(suppressWarnings(
    marginal_effects(fit, effect = "chr", newdata = data.frame(any = 1),
                     summary = FALSE)
  )))
  expect_equal(own$chr_index, target$chr_target, tolerance = 1e-10)
  expect_equal(own$chr_comparator, target$chr_target, tolerance = 1e-10)
  # The check of the RMST grid judges such a fit too.
  fit$draws$mu_index <- log(1e6)
  fit$draws$aux_val <- 1
  expect_warning(.warn_coarse_rmst_grid_builtin(fit),
                 "inside a single interval of the RMST grid")
})

test_that("the category counts of rows without covariates are those of the intercepts", {
  local_mocked_bindings(.mlumr_fit_backend = .agd_only_backend(new.env()),
                        .package = "mlumr")
  fit <- suppressWarnings(.nocov_fit(.nocov_data("ordered", "patients")))
  gap <- abs(fit$draws[["cut_gap[1,1]"]]) + 0.5
  fit$draws[["cut_gap[1,1]"]] <- gap
  check <- check_row_fit(fit)
  expect_identical(check$status, "checked")
  n <- rowSums(fit$stan_data$r_agd)
  fitted <- lapply(seq_along(n), function(k) {
    mu <- fit$draws[[sprintf("mu[%d]", fit$stan_data$mu_agd[[k]])]]
    above <- cbind(1, stats::plogis(mu), stats::plogis(mu - gap), 0)
    n[[k]] * colMeans(above[, 1:3] - above[, 2:4])
  })
  expect_equal(check$groups$fitted, unlist(fitted), tolerance = 1e-10)
})

test_that("summaries of a fit without covariates have no slopes", {
  local_mocked_bindings(.mlumr_fit_backend = .agd_only_backend(new.env()),
                        .package = "mlumr")
  shapes <- c("two", "patients", "rows")
  for (shape in shapes) {
    fit <- .nocov_fit(.nocov_data("normal", shape))
    fit$summary[c("sd", "2.5%", "97.5%")] <- 0
    out <- capture.output(summary(fit))
    expect_true(any(grepl("No covariates: an unadjusted comparison", out)))
    expect_false(any(grepl("Slopes|Regression Coefficients|Identification",
                           out)))
    expect_false(any(grepl("slopes\\.$|slope\\.$",
                           capture.output(print(fit)))))
    out <- capture.output(prior_summary(fit))
    expect_false(any(grepl("coefficients", out)))
    # One point of no coordinates has no resolution to check.
    expect_null(.resolution_status_line(fit))
    expect_error(prior_sensitivity(fit), "these data have no covariates")
    if (shape != "rows") {
      r2 <- suppressMessages(bayes_R2(fit, summary = FALSE))
      # Every patient of the one arm has the same mean.
      expect_equal(unname(unlist(r2)), rep(0, nrow(fit$draws)),
                   tolerance = 1e-12)
    }
  }
  # The priors of hierarchical intercepts can be varied.
  fit <- suppressWarnings(.nocov_fit(.nocov_data("normal", "rows"),
                                     intercepts = "hierarchical",
                                     prior_het = prior_normal(0, 1)))
  res <- suppressWarnings(
    prior_sensitivity(fit, prior_het_scales = c(0.5, 1),
                      estimand = list(population = "S1"), verbose = FALSE)
  )
  expect_identical(unique(res$prior), "het")
  expect_identical(unique(res$scale), c(0.5, 1))
})

test_that("the scores of a fit without covariates keep their units", {
  local_mocked_bindings(.mlumr_fit_backend = .agd_only_backend(new.env()),
                        .package = "mlumr")
  units <- function(fit, unit) {
    suppressWarnings(suppressMessages(
      nrow(calculate_waic(fit, unit = unit)$pointwise)
    ))
  }
  for (family in .nocov_families) {
    fit <- suppressWarnings(.nocov_fit(.nocov_data(family, "patients")))
    n_obs <- if (family == "survival") 780L else 203L
    expect_identical(units(fit, "observation"), n_obs, label = family)
    # The arms, the patients of the one patient-level arm apart.
    expect_identical(units(fit, "arm"), 203L, label = family)
  }
})
