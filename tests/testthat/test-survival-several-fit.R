# Sampled survival fits of three treatments, one per program. Require Stan;
# slow. The generated quantities of the fit are checked against the R
# mirrors that predict() and marginal_effects() use where the program has no
# output, draw by draw, and the population of two arms against the
# patient-weighted mixture of its arms.

.several_fit_check <- function(distribution, aux_by) {
  # S3 holds arms of B (40 patients) and C (20).
  dat <- .sim_survival_several("two_arm")
  fit <- suppressMessages(mlumr(
    dat, model = "spfa", distribution = distribution, aux_by = aux_by,
    chains = 2, iter = 400, warmup = 200, seed = 2026, refresh = 0,
    verbose = FALSE
  ))
  expect_s3_class(fit, "mlumr_fit")
  expect_true(all(fit$summary$Rhat < 1.1, na.rm = TRUE),
              info = sprintf("max Rhat = %.3f",
                             max(fit$summary$Rhat, na.rm = TRUE)))
  sd <- fit$stan_data
  units <- mlumr:::.network_units(fit)
  withr::local_options(mlumr.transport_baseline_note = TRUE)
  for (pop in seq_len(sd$n_pop)) {
    rows <- mlumr:::.target_rows(fit, pop)
    for (j in seq_len(nrow(units))) {
      a <- mlumr:::.unit_intercept(fit, units[j, ])
      beta <- mlumr:::.group_slopes(fit, units$group[j])
      g <- mlumr:::.surv_unit_group(fit, units[j, ])
      r <- mlumr:::.surv_rows_estimands(fit, a, beta, g, rows)
      p <- mlumr:::.surv_program_estimands(fit, units$mu[j], pop)
      info <- sprintf("%s unit %d pop %d", distribution, j, pop)
      expect_equal(exp(r$log_s), p$s, tolerance = 1e-8, info = info,
                   ignore_attr = TRUE)
      expect_equal(r$log_h, p$log_h, tolerance = 1e-8, info = info,
                   ignore_attr = TRUE)
      expect_equal(r$rmst, p$rmst, tolerance = 1e-8, info = info)
    }
  }
  # The population of two arms weighs them by their patients.
  pop <- match("S3", fit$layout$populations$label)
  arm_rows <- which(fit$layout$pop_agd == pop)
  for (j in seq_len(nrow(units))) {
    a <- mlumr:::.unit_intercept(fit, units[j, ])
    beta <- mlumr:::.group_slopes(fit, units$group[j])
    g <- mlumr:::.surv_unit_group(fit, units[j, ])
    s_arm <- lapply(arm_rows, function(k) {
      x <- matrix(sd$X_int[k, , ], ncol = sd$n_cov)
      exp(mlumr:::.surv_rows_estimands(
        fit, a, beta, g, list(x = x, w = rep(1 / nrow(x), nrow(x)))
      )$log_s)
    })
    expect_equal(mlumr:::.surv_program_estimands(fit, units$mu[j], pop)$s,
                 (40 * s_arm[[1]] + 20 * s_arm[[2]]) / 60, tolerance = 1e-8,
                 ignore_attr = TRUE)
  }
  # predict() and marginal_effects() report those quantities.
  rmst <- predict(fit, population = "S3", type = "rmst", summary = FALSE)
  gq <- function(j) fit$draws[[sprintf("rmst_pop[%d,%d]", units$mu[j], pop)]]
  expect_equal(rmst$value[rmst$study == "S1"], gq(1))
  me <- marginal_effects(fit, population = "S3", effect = "rmstd",
                         summary = FALSE)
  expect_equal(me[["rmstd[S1 (A) vs S2 (B), S3]"]], gq(1) - gq(2))
  # A newdata target is the mirror over its rows.
  new <- data.frame(x1 = c(-0.5, 0.5), x2 = c(0, 1))
  nd <- predict(fit, newdata = new, type = "rmst", summary = FALSE)
  rows <- mlumr:::.target_rows(fit, NA_integer_, new)
  ref <- mlumr:::.surv_rows_estimands(
    fit, mlumr:::.unit_intercept(fit, units[1, ]),
    mlumr:::.group_slopes(fit, units$group[1]),
    mlumr:::.surv_unit_group(fit, units[1, ]), rows
  )$rmst
  expect_equal(nd$value[nd$study == "S1"], ref)
  fit
}

test_that("mlumr_survival fits three treatments and its readers agree", {
  skip_on_cran()
  .several_fit_check("weibull", ".study")
})

test_that("mlumr_survival_mspline fits three treatments and its readers agree", {
  skip_on_cran()
  .several_fit_check("mspline", ".trt")
})
