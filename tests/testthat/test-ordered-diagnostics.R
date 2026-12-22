# Diagnostics, priors and data options of ordered fits. The backend is
# mocked; draws, where a function reads them, are the program's own at
# chosen points of its unconstrained space (helper-ordered-mlumr.R), so
# nothing is sampled.

test_that("the ordered data without a unit remove exactly its terms", {
  skip_if_not_installed("rstan")
  specs <- list(
    shared = list(.om_data(), model = "spfa", intercepts = "treatment"),
    per_treatment = list(.om_data(), model = "spfa", link = "probit",
                         cutpoints = "treatment", qr = TRUE),
    hierarchical = list(.om_data(), model = "spfa", link = "cloglog",
                        intercepts = "hierarchical",
                        prior_het = prior_normal(0, 0.5))
  )
  for (nm in names(specs)) {
    fit <- do.call(.om_fit, specs[[nm]])$fit
    model <- .loo_mm_model(fit)
    u <- .mm_points(model)
    ll <- .loo_mm_log_lik(model, fit, u)
    for (unit in c("observation", "arm", "aggregate", "study")) {
      groups <- tryCatch(.log_lik_units(fit, unit)$groups,
                         error = function(e) NULL)
      if (is.null(groups)) next
      for (i in unique(c(1L, length(groups)))) {
        g <- groups[[i]]
        term <- rowSums(ll[, g, drop = FALSE])
        cut <- .loo_refit_model(fit, .loo_refit_cut(fit, g))
        expect_lt(.loo_refit_identity(model, cut, u, term), 1e-10,
                  label = paste(nm, unit, i))
      }
    }
  }
})

test_that("the study unit integrates each study's ordered terms", {
  skip_if_not_installed("rstan")
  # S2 reports four groups; S6 a dichotomy; S1 and S4 patients.
  counts <- matrix(c(20, 15, 11, 90, 25, NA, 14, NA, 15, 30, 9, 40,
                     10, 12, 7, NA), 4L)
  fit <- .om_gq_fit(.om_data(agd = counts), model = "spfa",
                    intercepts = "hierarchical",
                    prior_het = prior_normal(0, 0.5), S = 3L)
  model <- .loo_mm_model(fit)
  got <- .study_integrated(model, fit, fit$points)
  sd <- fit$stan_data
  d <- fit$draws
  units <- .log_lik_units(fit, "study")
  studies <- vapply(units$groups, function(g) {
    a <- unique(c(sd$mu_ipd, sd$mu_agd)[g])
    fit$layout$mu$study[a]
  }, "")
  z <- seq(-12, 12, by = 0.01)
  counts <- ifelse(sd$reported == 1L, sd$r_agd, NA)
  for (s in seq_len(nrow(d))) {
    gap <- unlist(d[s, sprintf("cut_gap[1,%d]", 1:2)])
    b <- d[[s, "beta[1,1]"]]
    for (st in studies) {
      a <- match(st, fit$layout$mu$study)
      t <- sd$trt_of_mu[a]
      mean_a <- d[[s, "mu_0[1]"]] + if (t > 1L) {
        d[[s, sprintf("d_trt[%d]", t - 1L)]]
      } else {
        0
      }
      i <- which(sd$mu_ipd == a)
      k <- which(sd$mu_agd == a)
      h <- vapply(mean_a + d[[s, "tau[1]"]] * z, function(m) {
        sum(vapply(i, function(p) {
          .ordered_patient_loglik(sd$y_ipd[p], m + sd$X_ipd[p, 1L] * b, gap,
                                  "logit")
        }, 0)) +
          sum(vapply(k, function(r) {
            .ordered_row_loglik(counts[r, ], m + sd$X_int[r, , 1L] * b, gap,
                                "logit")
          }, 0))
      }, 0) + stats::dnorm(z, log = TRUE)
      expect_equal(got[s, match(st, studies)],
                   max(h) + log(sum(exp(h - max(h))) * 0.01),
                   tolerance = 1e-6, label = paste(st, s))
    }
  }
  # Only the arm of one dichotomy, and arms of patients, are known unimodal.
  arm_of_col <- c(sd$mu_ipd, sd$mu_agd)
  one_mode <- .study_unit_unimodal_arms(fit, arm_of_col, sd$n_ipd)
  expect_identical(fit$layout$mu$study[one_mode], c("S1", "S4", "S6"))
})

test_that("a unit that alone reads a cut point is its sole informer", {
  skip_if_not_installed("rstan")
  dat <- .om_data()
  fit <- .om_fit(dat, model = "spfa", cutpoints = "treatment")$fit
  groups <- .log_lik_units(fit, "aggregate")$groups
  labels <- .loo_sole_informers(fit, groups)
  last <- labels[[length(labels)]]
  # C has aggregate rows only, so its cut points rest on the held-out rows.
  expect_true(all(c("the cut point between `mild` and `moderate` of C",
                    "the cut point between `moderate` and `severe` of C")
                  %in% last))
  expect_false(any(grepl(" of A$| of B$", last)))
  shared <- .om_fit(dat, model = "spfa")$fit
  expect_false(any(grepl("cut point", unlist(
    .loo_sole_informers(shared, .log_lik_units(shared, "aggregate")$groups)
  ))))
  # Every gap of the program belongs to one block, which a merged category
  # (S3 merges `mild` into `none`) or an empty group does not read.
  blocks <- .ordered_cut_blocks(shared, shared$stan_data)
  expect_identical(vapply(blocks, `[[`, "", "pars"),
                   c("cut_gap.1.1", "cut_gap.1.2"))
  sd <- shared$stan_data
  expect_identical(.ordered_rows_read_cut(sd, 1L), sd$reported[, 2L] == 1L)
  sd$r_agd[1L, 2:3] <- 0L
  expect_identical(.ordered_rows_read_cut(sd, 2L), c(FALSE, TRUE, TRUE, TRUE))
})

test_that("DIC of an ordered fit reads its deviance draws", {
  skip_if_not_installed("rstan")
  fit <- .om_gq_fit(.om_data(), model = "spfa")
  dev <- -2 * rowSums(extract_log_lik(fit))
  dic <- calculate_dic(fit)
  expect_equal(dic$DIC, mean(dev) + stats::var(dev) / 2, tolerance = 1e-12)
  expect_identical(dic$n_obs, ncol(extract_log_lik(fit)))
  other <- .om_gq_fit(.om_data(), model = "spfa", cutpoints = "treatment")
  expect_output(suppressMessages(suppressWarnings(
    compare_models(shared = fit, treatment = other)
  )), "treatment")
})

test_that("functions without an ordered meaning refuse with the reason", {
  skip_if_not_installed("rstan")
  fit <- .om_fit(.om_data(), model = "spfa")$fit
  expect_error(bayes_R2(fit), "^bayes_R2\\(\\) is not defined for fits of ordered.*no numeric values")
  expect_error(loo_R2(fit), "^loo_R2\\(\\) is not defined for fits of ordered.*no numeric values")
  expect_error(loo::loo_predictive_metric(fit),
               "^loo_predictive_metric\\(\\) is not defined for fits of ordered")
  expect_error(fitted_rate(fit), "ordered categories have probabilities")
  expect_identical(check_binomial2(fit)$status, "not applicable")
  expect_error(check_integration(fit$data), "check_integration")
})

test_that("the integration correlation of an ordered fit can be varied", {
  skip_if_not_installed("rstan")
  fr <- .om_group_frames()
  ipd <- set_ipd(fr$ipd, "trt", "y", c("x", "g2"), family = "ordered",
                 study = "study", categories = .om_cats)
  agd <- set_agd(fr$agd, "trt", family = "ordered",
                 outcome_r = paste0("c", 1:4), categories = .om_cats,
                 cov_means = c("x_mean", "g2_mean"), cov_sds = c("x_sd", NA),
                 study = "study")
  dat <- suppressMessages(suppressWarnings(add_integration(
    combine_data(ipd, agd), n_int = 64, verbose = FALSE,
    x = distr(stats::qnorm, mean = x_mean, sd = x_sd),
    g2 = distr(stats::qbinom, size = 1, prob = g2_mean),
    cor = matrix(c(1, 0.3, 0.3, 1), 2), cor_adjust = "none"
  )))
  fit <- .om_gq_fit(dat, model = "spfa")
  sent <- list()
  local_mocked_bindings(.refit = function(args, ...) {
    sent[[length(sent) + 1L]] <<- args
    fit
  }, .package = "mlumr")
  out <- integration_sensitivity(fit, cor_scale = 0, verbose = FALSE,
                                 estimand = list(population = "S1"))
  expect_identical(unique(out$scenario), c("original", "cor_scale 0"))
  expect_true(all(c("LOR", "RD_CATEGORY") %in% out$effect))
  expect_false(identical(sent[[1L]]$data$integration_points,
                         sent[[2L]]$data$integration_points))
})

test_that("prior_summary() describes the gap prior and the anchored intercept", {
  skip_if_not_installed("rstan")
  dat <- .om_data()
  shown <- function(...) {
    fit <- .om_fit(dat, model = "spfa", ...)$fit
    paste(capture.output(prior_summary(fit)), collapse = "\n")
  }
  default <- shown()
  expect_match(default, "`none` has probability 1/4", fixed = TRUE)
  expect_match(default, "cut_gap, one set for every treatment")
  expect_match(default, "anchored Dirichlet.*linear predictor 1\\.1.*0\\.75")
  expect_no_match(default, "Survival")
  own <- shown(prior_aux = prior_normal(0, 2), cutpoints = "treatment",
               prior_intercept = prior_normal(0, 3))
  expect_no_match(own, "1/4", fixed = TRUE)
  expect_match(own, "one set per treatment\\):\n  normal\\(0, 2\\), half-normal")
  expect_no_match(own, "Survival")
  two <- .om_fit(.om_two_category_pair()$ordered, model = "spfa")$fit
  expect_no_match(paste(capture.output(prior_summary(two)), collapse = "\n"),
                  "cut_gap|1/2")
})

test_that("a refit of an ordered fit sends the data of the fit", {
  skip_if_not_installed("rstan")
  specs <- list(
    default = list(model = "spfa"),
    own = list(model = "spfa", link = "probit", cutpoints = "treatment",
               prior_aux = prior_exponential(2),
               prior_intercept = prior_student_t(4, 0.3, 2)),
    generic = list(model = "spfa", prior_intercept = prior_normal(0, 10)),
    hierarchical = list(model = "spfa", link = "cloglog", qr = TRUE,
                        center = FALSE, intercepts = "hierarchical",
                        prior_trt = prior_normal(0, 2),
                        prior_het = prior_exponential(3)),
    classes = list(model = "relaxed", intercepts = "treatment",
                   prior_beta = prior_normal(0, 1, autoscale = "scale"))
  )
  for (nm in names(specs)) {
    first <- do.call(.om_fit, c(list(.om_data()), specs[[nm]]))
    env <- new.env()
    local({
      local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                            .package = "mlumr")
      suppressMessages(suppressWarnings(
        do.call(mlumr, .refit_args(first$fit, verbose = FALSE))
      ))
    })
    expect_identical(env$stan_data, first$stan_data, label = nm)
  }
})

test_that("prior_sensitivity() sweeps the gap prior of an ordered fit", {
  skip_if_not_installed("rstan")
  sweep <- function(fit, ...) {
    sent <- list()
    local_mocked_bindings(.refit = function(args, ...) {
      sent <<- c(sent, list(args[["prior_aux"]]))
      fit
    }, .package = "mlumr")
    text <- capture.output(out <- suppressMessages(
      prior_sensitivity(fit, estimand = list(population = "S1"), ...)
    ))
    list(out = out, sent = sent, text = paste(text, collapse = "\n"))
  }
  dirichlet <- .om_gq_fit(.om_data(), model = "spfa")
  got <- sweep(dirichlet, prior_beta_scales = 1, prior_aux_scales = c(0.5, 2))
  expect_identical(unique(got$out[c("prior", "scale")])$prior,
                   c("beta", "aux", "aux"))
  expect_identical(unique(got$out$scale), c(1, 0.5, 2))
  expect_null(got$sent[[1L]])
  expect_identical(got$sent[-1L], list(prior_normal(0, 0.5), prior_normal(0, 2)))
  expect_match(got$text, "has no scale")
  # An independent prior keeps its family.
  own <- .om_gq_fit(.om_data(), model = "spfa", prior_aux = prior_exponential(2))
  got <- sweep(own, prior_beta_scales = NULL, prior_aux_scales = 4)
  expect_identical(got$sent[[1L]]$distribution, "exponential")
  expect_identical(got$sent[[1L]]$rate, 0.25)
  expect_no_match(got$text, "has no scale")
  expect_error(prior_sensitivity(dirichlet, prior_aux_scales = -1),
               "`prior_aux_scales` must be one or more positive")
  two <- .om_fit(.om_two_category_pair()$binary, model = "spfa")$fit
  expect_error(prior_sensitivity(two, prior_aux_scales = 1), "ordered fit")
})

# An arm of B in S2 with an overall row and two tables, `x` cut at 0 and `z`.
.om_table_frame <- function() {
  data.frame(
    trt = "B", study = "S2",
    sub = c(NA, "x < 0", "x >= 0", "z == 0", "z == 1"),
    c1 = c(40, 26, 14, 22, 18), c2 = c(30, 14, 16, 15, 15),
    c3 = c(20, 7, 13, 9, 11), c4 = c(10, 3, 7, 4, 6),
    x_mean = 0, x_sd = 1, z_mean = 0.5
  )
}

.om_table_agd <- function(rows, ...) {
  set_agd(rows, "trt", family = "ordered", outcome_r = paste0("c", 1:4),
          categories = .om_cats, cov_means = c("x_mean", "z_mean"),
          cov_sds = c("x_sd", NA), study = "study", subgroup = "sub", ...)
}

.om_xz_patients <- function() {
  withr::with_seed(2026, set_ipd(
    data.frame(trt = "A", study = "S1", x = stats::rnorm(60),
               z = rep(0:1, 30), y = sample(.om_cats, 60, TRUE)),
    "trt", "y", c("x", "z"), family = "ordered", study = "study",
    categories = .om_cats
  ))
}

test_that("a primary subgroup table of ordered rows is fitted, the rest kept", {
  skip_if_not_installed("rstan")
  agd <- .om_table_agd(.om_table_frame(), subgroup_primary = "x")
  expect_identical(agd$data$.cat_2, c(14L, 16L))
  expect_identical(agd$subgroups$.cat_4, c(10L, 3L, 7L, 4L, 6L))
  expect_identical(agd$subgroups$.fitted, c(FALSE, TRUE, TRUE, FALSE, FALSE))
  dat <- suppressWarnings(suppressMessages(add_integration(
    combine_data(.om_xz_patients(), agd), n_int = 32, verbose = FALSE,
    x = distr(stats::qnorm, mean = x_mean, sd = x_sd),
    z = distr(stats::qbinom, size = 1, prob = z_mean), cor = diag(2)
  )))
  # The checks at add_integration() read the category counts of the tables.
  expect_named(
    .subgroup_slot_counts(dat$agd$subgroups, dat$agd, "ordered"),
    c("patients", paste0("patients in `", .om_cats, "`"))
  )
  fit <- .om_gq_fit(dat, model = "spfa")
  sd <- fit$stan_data
  expect_equal(unname(sd$r_agd), rbind(c(26, 14, 7, 3), c(14, 16, 13, 7)))
  x <- sd$X_int[, , 1L] + sd$cov_center[[1L]]
  expect_true(all(x[1L, ] < 0) && all(x[2L, ] >= 0))
  got <- check_row_fit(fit)
  expect_identical(got$rows$row, 2:3)
  expect_identical(got$rows$n, c(50L, 50L))
})

test_that("ordered tables are checked on the groups every row reports", {
  rows <- .om_table_frame()
  agree <- function(rows, ...) .om_table_agd(rows, subgroup_primary = "x", ...)
  # One patient moved between categories of one table: the size agrees.
  moved <- rows
  moved[4L, c("c2", "c3")] <- c(14, 10)
  expect_error(agree(moved), "counts 29 patients in `mild`.*patients and categories")
  expect_no_error(agree(moved, subgroup_tolerance = 1))
  # The other table merges `mild` and `moderate`: the same move is not seen,
  # a move out of the merged group is.
  merged <- moved
  merged[4L, c("c2", "c3")] <- c(24, NA)
  merged[5L, c("c2", "c3")] <- c(26, NA)
  expect_no_error(agree(merged))
  merged[4L, c("c1", "c2")] <- c(23, 23)
  expect_error(agree(merged), "patients in `none`")
  expect_error(.om_table_agd(rows, subgroup_method = "joint"),
               "family = \"ordered\"` is refused")
  # Two tables of one covariate nest in every group.
  nest <- rbind(rows[1:3, ], rows[2:3, ])
  nest$sub[4:5] <- c("x < 1", "x >= 1")
  nest$tab <- c(NA, "a", "a", "b", "b")
  nest[4L, paste0("c", 1:4)] <- c(30, 13, 11, 6)
  nest[5L, paste0("c", 1:4)] <- c(10, 17, 9, 4)
  expect_error(.om_table_agd(nest, subgroup_table = "tab",
                             subgroup_primary = "a"),
               "do not nest: a counts 14 patients in `mild`")
})

test_that("ordered rows by the levels of a categorical group are fitted", {
  skip_if_not_installed("rstan")
  fr <- .om_group_frames()
  covs <- c("x", "g2", "g3")
  rows <- data.frame(trt = "B", study = "S2",
                     sub = c(NA, 'g == "reference"', 'g == "g2"', 'g == "g3"'),
                     c1 = c(20, 10, 6, 4), c2 = c(15, 7, 5, 3),
                     c3 = c(11, 6, 3, 2), c4 = c(9, 5, 3, 1),
                     x_mean = 0.2, x_sd = 1, g2_mean = 0.3, g3_mean = 0.2)
  set <- function(rows) {
    set_agd(rows, "trt", family = "ordered", outcome_r = paste0("c", 1:4),
            categories = .om_cats, cov_means = paste0(covs, "_mean"),
            cov_sds = c("x_sd", NA, NA), study = "study", subgroup = "sub",
            subgroup_categorical = "g")
  }
  ipd <- set_ipd(fr$ipd, "trt", "y", covs, family = "ordered",
                 study = "study", categories = .om_cats)
  dat <- suppressMessages(suppressWarnings(add_integration(
    combine_data(ipd, set(rows)), n_int = 32, verbose = FALSE,
    x = distr(stats::qnorm, mean = x_mean, sd = x_sd),
    g = categorical(g2 = g2_mean, g3 = g3_mean, ordered = TRUE)
  )))
  got <- .om_fit(dat, model = "spfa")$stan_data
  expect_equal(unname(got$r_agd), unname(as.matrix(rows[-1L, paste0("c", 1:4)])),
               ignore_attr = TRUE)
  rows$c2[[2L]] <- 6
  rows$c3[[2L]] <- 7
  expect_error(set(rows), "patients in `mild`")
})

test_that("ordered rows given as strata are read at their counts", {
  skip_if_not_installed("rstan")
  rows <- data.frame(trt = c("B", "C"), study = c("S2", "S3"),
                     c1 = c(20, 15), c2 = c(25, NA), c3 = c(15, 30),
                     c4 = c(10, 12), z_mean = c(0.3, 0.5))
  ipd <- withr::with_seed(2026, set_ipd(
    data.frame(trt = "A", study = "S1", z = rep(0:1, 30),
               y = sample(.om_cats, 60, TRUE)),
    "trt", "y", "z", family = "ordered", study = "study",
    categories = .om_cats
  ))
  agd <- set_strata(
    set_agd(rows, "trt", family = "ordered", outcome_r = paste0("c", 1:4),
            categories = .om_cats, cov_means = "z_mean", study = "study"),
    data.frame(row = 1, z = 0:1, count = c(49, 21))
  )
  dat <- suppressWarnings(add_integration(
    combine_data(ipd, agd), n_int = 32, verbose = FALSE,
    z = distr(stats::qbinom, size = 1, prob = z_mean)
  ))
  fit <- .om_gq_fit(dat, model = "spfa")
  got <- check_row_fit(fit)
  # The program's own standardized probabilities in the row's population.
  d <- fit$draws
  a <- match("S2", fit$layout$mu$study)
  p <- fit$layout$pop_agd[[1L]]
  mass <- vapply(1:4, function(j) {
    mean(exp(d[[sprintf("log_mass_pop[%d,%d,%d]", a, p, j)]]))
  }, 0)
  expect_equal(got$groups$fitted[1:4], 70 * mass, tolerance = 1e-10)
  # The variance ratio, by hand at the first boundary.
  mu <- d[[sprintf("mu[%d]", a)]]
  center <- fit$stan_data$cov_center[[1L]]
  q <- vapply(0:1, function(z) mean(plogis(mu + (z - center) * d[["beta[1,1]"]])),
              0)
  m <- 0.7 * q[[1L]] + 0.3 * q[[2L]]
  expect_equal(got$boundaries$variance_ratio[[1L]],
               (0.7 * q[[1L]] * (1 - q[[1L]]) + 0.3 * q[[2L]] * (1 - q[[2L]])) /
                 (m * (1 - m)), tolerance = 1e-10)
  expect_equal(got$boundaries$variance_ratio[4:6], rep(NA_real_, 3L))
  # The pointwise term reads the strata as the program does.
  expect_equal(.loo_mm_log_lik(.loo_mm_model(fit), fit, fit$points)[, 61L],
               d[["log_lik[61]"]] %||% d[["log_lik_agd[1]"]], tolerance = 1e-10)
})

# Draws near the maximum likelihood estimate of two rows with one set of cut
# points, and the second row's group probabilities.
.om_two_row_probs <- function(second, S = 800L) {
  f <- .fit_ordered_ml(rbind(c(100, 80, 70, 50), second),
                       intercept = c("a", "b"))
  z <- withr::with_seed(2026, matrix(stats::rnorm(S * 4L), S))
  th <- sweep(z %*% chol(f$vcov), 2L, f$coefficients, "+")
  cut <- cbind(0, exp(th[, 3L]), exp(th[, 3L]) + exp(th[, 4L]))
  above <- stats::plogis(th[, 2L] - cut)
  p <- cbind(1, above) - cbind(above, 0)
  lapply(1:4, function(j) p[, j, drop = FALSE])
}

test_that("the row statistic flags a pattern the shared cut points refuse", {
  stat <- function(r) {
    withr::with_seed(2026, .row_fit_statistics(.om_two_row_probs(r), 1,
                                               sum(r), r, sole = 1L))
  }
  # The second row has the first one's spacing at a lower level.
  same <- stat(c(153, 74, 47, 26))$row
  expect_identical(same$df, 2L)
  expect_gt(same$p_value, 0.5)
  expect_false(same$flag)
  # The middle boundary moved, the outer ones kept.
  moved <- stat(c(153, 104, 17, 26))
  expect_true(moved$row$flag)
  expect_lt(moved$row$p_predictive, 0.05)
  # With its own cut points a row agrees with itself: nothing to assess.
  f <- .fit_ordered_ml(rbind(c(153, 104, 17, 26)))
  z <- withr::with_seed(2026, matrix(stats::rnorm(2400), 800))
  th <- sweep(z %*% chol(f$vcov), 2L, f$coefficients, "+")
  above <- stats::plogis(th[, 1L] - cbind(0, exp(th[, 2L]),
                                          exp(th[, 2L]) + exp(th[, 3L])))
  p <- cbind(1, above) - cbind(above, 0)
  own <- .row_fit_statistics(lapply(1:4, function(j) p[, j, drop = FALSE]), 1,
                             300, c(153, 104, 17, 26), sole = 3L)
  expect_identical(own$row$df, 0L)
  expect_identical(own$row$flag, NA)
})

test_that("check_row_fit() reports every row and leaves the session's stream", {
  skip_if_not_installed("rstan")
  fit <- .om_gq_fit(.om_data(), model = "spfa")
  set.seed(1)
  before <- .Random.seed
  got <- check_row_fit(fit)
  expect_identical(.Random.seed, before)
  expect_identical(check_row_fit(fit), got)
  expect_identical(got$rows$study, c("S2", "S3", "S5", "S6"))
  expect_identical(got$rows$treatment, c("B", "C", "C", "A"))
  expect_identical(got$rows$groups, c(4L, 3L, 4L, 4L))
  # S3 merges `mild` into `none`: that boundary is extrapolated.
  s3 <- got$boundaries[got$boundaries$row == 2L, ]
  expect_identical(s3$reported, c(FALSE, TRUE, TRUE))
  expect_identical(is.na(s3$observed), c(TRUE, FALSE, FALSE))
  expect_false(anyNA(s3$fitted))
  expect_null(got$boundaries$variance_ratio)
  expect_identical(got$groups$categories[5L], "none, mild")
  d <- fit$draws
  a <- match("S3", fit$layout$mu$study)
  p <- fit$layout$pop_agd[[2L]]
  expect_equal(
    got$groups$fitted[5L],
    57 * mean(exp(d[[sprintf("log_below_pop[%d,%d,2]", a, p)]])),
    tolerance = 1e-10
  )
  expect_output(print(got), "Some rows merge categories")
  expect_error(check_row_fit(fit, probs = 0.5), "two increasing")
  lost <- fit
  lost$draws[["cut_gap[1,1]"]] <- NULL
  expect_identical(check_row_fit(lost)$status, "unavailable")
  binary <- .om_fit(.om_two_category_pair()$binary, model = "spfa")$fit
  expect_identical(check_row_fit(binary)$status, "not applicable")
  # Each row alone informs its intercept; with cut points per treatment the
  # only row of C alone informs C's two free cut points as well.
  own <- .om_fit(.om_data(agd = rbind(c(20, 25, 15, 10), c(15, 14, 30, 12))),
                 model = "spfa", cutpoints = "treatment")$fit
  expect_equal(.row_sole_parameters(own, own$stan_data), c(1, 3))
  # Imputations are averaged, and a row needs more than half of the flags.
  mi <- structure(list(fits = list(fit, fit, fit)), class = "mlumr_mi_fit")
  expect_equal(check_row_fit(mi)$rows, got$rows)
})

test_that("check_diagnostics() names the ordered rows that are flagged", {
  skip_if_not_installed("rstan")
  fit <- .om_gq_fit(.om_data(), model = "spfa")
  warned <- function(flag, ...) {
    check <- check_row_fit(fit)
    check$rows$flag <- flag
    local_mocked_bindings(check_row_fit = function(fit, ...) check,
                          .package = "mlumr")
    capture_warnings(suppressMessages(check_diagnostics(fit)))
  }
  hit <- warned(c(FALSE, TRUE, NA, FALSE))
  expect_match(hit, "aggregate row 2 \\(study S3, C\\) are not reproduced",
               all = FALSE)
  expect_false(any(grepl("check_row_fit", warned(c(FALSE, NA, NA, FALSE)))))
})

test_that("the fit report judges no first cut point and counts the patients", {
  skip_if_not_installed("rstan")
  fit <- .om_gq_fit(.om_data(), model = "spfa", cutpoints = "treatment")
  fit$summary <- data.frame(variable = names(fit$draws))
  constant <- names(Filter(function(x) all(x == x[[1L]]), fit$draws))
  expect_setequal(.fixed_by_construction(fit), sprintf("cut[%d,1]", 1:3))
  expect_setequal(constant, .fixed_by_construction(fit))
  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  said <- capture_messages(suppressWarnings(
    mlumr(.om_data(), model = "spfa", verbose = TRUE)
  ))
  expect_match(said, "AgD: 4 rows, total n = 200", all = FALSE)
})
