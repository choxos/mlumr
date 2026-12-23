# Integration points for data of the second shape: one set per aggregate
# study, each from its own specification, stored in `integration_specs`.

.net_pooled_cor <- function(dat) {
  ipd <- dat$ipd$data
  by_study <- lapply(c("S1", "S2"), function(s) {
    stats::cor(ipd[ipd$.study == s, c("x1", "x2")], method = "spearman")
  })
  (30 * by_study[[1]] + 20 * by_study[[2]]) / 50
}

test_that("one specification for every study gives one set per study", {
  dat <- .net_integrate(.net_data(), x1 = distr(qnorm, mean = x1_mean, sd = x1_sd),
                        x2 = distr(qbern, prob = x2_mean))
  expect_true(dat$has_integration)
  expect_identical(dim(dat$integration_points), c(4L, 64L, 2L))
  specs <- dat$integration_specs
  expect_named(specs, c("format", "n_int", "construction", "studies"))
  expect_identical(specs$n_int, 64L)
  expect_identical(specs$construction$method, "ranked")
  expect_named(specs$studies, c("S3", "S4"))
  s3 <- specs$studies$S3
  expect_named(s3, c("study", "rows", "ds", "cor_source", "cor_adjust", "cor",
                     "copula_cor", "cor_mapping", "copula_cor_unrepaired",
                     "repairs", "cor_repair", "source"))
  expect_identical(s3$cor_adjust, "spearman")
  expect_identical(s3$rows, 1:3)
  expect_identical(specs$studies$S4$rows, 4L)
  expect_identical(s3$cor_source, "ipd_within_study")
  expect_equal(s3$cor, .net_pooled_cor(dat), tolerance = 1e-12,
               ignore_attr = TRUE)
  expect_s3_class(s3$ds$x1, "mlumr_distr")
  # Each row's points are its own specification at the study's correlation.
  u <- mlumr:::.generate_copula_uniforms(64L, 2L, s3$copula_cor,
                                         c("x1", "x2"), "ranked")
  row2 <- as.list(dat$agd$data[2, , drop = FALSE])
  expect_identical(dat$integration_points[2, , "x1"],
                   mlumr:::eval_distr(s3$ds$x1, u[, 1], row2))
  # With several studies the correlations are per study only.
  expect_null(dat$int_cor)
  expect_null(dat$int_copula_cor)
  expect_null(dat$int_cor_adjust)
})

test_that("a study can have its own correlation and its own margins", {
  user_cor <- matrix(c(1, 0.3, 0.3, 1), 2, dimnames = list(c("x1", "x2"),
                                                           c("x1", "x2")))
  # The gamma margin ignores the declared mean of S4, and the moment check
  # sees each study's rows.
  expect_warning(
    dat <- .net_integrate(
      .net_data(), x1 = distr(qnorm, mean = x1_mean, sd = x1_sd),
      x2 = distr(qbern, prob = x2_mean),
      cor = list(S4 = user_cor), cor_adjust = "spearman",
      cor_margins = list(x2 = distr(qbern, prob = 0.5)),
      by_study = list(S4 = list(x1 = distr(qgamma, shape = 4, rate = 4)))
    ),
    "x1 \\(AgD row 4\\)"
  )
  s4 <- dat$integration_specs$studies$S4
  expect_identical(s4$cor_source, "user")
  expect_identical(s4$cor, user_cor)
  expect_identical(s4$cor_adjust, "spearman")
  expect_identical(s4$ds$x1$qfun_name, "qgamma")
  expect_identical(s4$ds$x2$qfun_name, "qbern")
  expect_true(all(dat$integration_points[4, , "x1"] > 0))
  expect_identical(dat$integration_specs$studies$S3$cor_source,
                   "ipd_within_study")
})

test_that("aggregate data alone use the identity correlation and say so", {
  dat <- combine_data(agd = list(.net_agd(.net_c_rows(3L)),
                                 .net_agd(.net_agd_frame("B", "S4", 0.1, 0.5))))
  suppressMessages(expect_message(
    out <- add_integration(dat, n_int = 64L,
                           x1 = distr(qnorm, mean = x1_mean, sd = x1_sd),
                           x2 = distr(qbern, prob = x2_mean)),
    "no patient-level data.*independent"
  ))
  expect_identical(out$integration_specs$studies$S3$cor_source, "identity")
  expect_identical(unname(out$integration_specs$studies$S3$cor), diag(2))
})

test_that("specifications are checked against the studies and covariates", {
  dat <- .net_data()
  d <- .net_distr()
  expect_error(
    add_integration(dat, n_int = 64L, x1 = d$x1, x2 = d$x2,
                    by_study = list(S9 = list(x1 = d$x1)), verbose = FALSE),
    "S9"
  )
  expect_error(
    add_integration(dat, n_int = 64L, x1 = d$x1, x2 = d$x2,
                    cor = list(S1 = diag(2)), verbose = FALSE),
    "S1"
  )
  expect_error(
    add_integration(dat, n_int = 64L, x1 = d$x1, verbose = FALSE,
                    by_study = list(S3 = list(x2 = d$x2))),
    "S4.*x2"
  )
  expect_error(
    add_integration(.net_classic(), n_int = 64L, x1 = d$x1, x2 = d$x2,
                    by_study = list(S4 = list(x1 = d$x1)), verbose = FALSE),
    "`by_study`"
  )
})

test_that("two-treatment integration is unchanged and stores its specification", {
  d <- .net_distr()
  dat <- .net_integrate(.net_classic(), x1 = d$x1, x2 = d$x2)
  # Every field there was before, in its place, and the specification after.
  expect_named(dat, c("ipd", "agd", "family", "covariates", "n_covariates",
                      "treatments", "index_treatment", "comparator_treatment",
                      "has_integration", "integration_points", "n_int",
                      "int_cor", "int_copula_cor", "int_cor_adjust",
                      "integration_specs"))
  # The points the two-treatment path draws: the IPD Spearman correlation
  # inverted at the observed margins (the binary x2 at its observed
  # frequencies), then each margin's quantile function. An oracle that does
  # not use the engine checks the inversion in
  # test-copula-integration-exact.R.
  ipd <- dat$ipd$data[, c("x1", "x2")]
  expect_identical(dat$int_cor, stats::cor(ipd, method = "spearman"))
  expect_identical(dat$int_cor_adjust, "spearman")
  freq <- as.numeric(table(ipd$x2)) / nrow(ipd)
  rho <- mlumr:::.copula_cor_inverse(
    dat$int_cor[1, 2], mlumr:::.copula_margin(continuous = TRUE, gaussian = TRUE),
    mlumr:::.copula_margin(c(0, 1), freq), "spearman"
  )$rho
  expect_identical(unname(dat$int_copula_cor), matrix(c(1, rho, rho, 1), 2))
  # The ranked construction: the centered block (x1 and x2 are already in
  # the canonical order), correlated, each column at its midpoint ranks.
  z <- stats::qnorm(mlumr:::.sobol_block(64L, c("x1", "x2"), "ranked")) %*%
    chol(dat$int_copula_cor)
  u <- apply(z, 2L, function(v) (rank(v, ties.method = "first") - 0.5) / 64)
  agd <- dat$agd$data
  expect_identical(dat$integration_points,
                   array(c(stats::qnorm(u[, 1], agd$x1_mean, agd$x1_sd),
                           stats::qbinom(u[, 2], 1, agd$x2_mean)),
                         c(1L, 64L, 2L), list(NULL, NULL, c("x1", "x2"))))
  # The specification, in the structure of the second shape, is the one
  # the points were drawn from and is enough to draw them again.
  specs <- dat$integration_specs
  expect_identical(specs$n_int, 64L)
  expect_named(specs$studies, "S4")
  s4 <- specs$studies$S4
  expect_named(s4, c("study", "rows", "ds", "cor_source", "cor_adjust", "cor",
                     "copula_cor", "cor_mapping", "copula_cor_unrepaired",
                     "repairs", "cor_repair", "source"))
  expect_identical(s4$rows, 1L)
  # Stored with values in place of the environment they were written in.
  expect_identical(s4$ds, mlumr:::.store_distrs(d, names(dat$agd$data)))
  expect_identical(s4$cor_source, "ipd")
  expect_identical(s4$cor_adjust, dat$int_cor_adjust)
  expect_identical(s4$cor, dat$int_cor)
  expect_identical(s4$copula_cor, dat$int_copula_cor)
  wiped <- dat
  wiped$integration_points[] <- NA_real_
  expect_identical(mlumr:::.regenerate_integration(wiped)$data, dat)
})

test_that("networks with integration points are fitted, not yet checked", {
  d <- .net_distr()
  dat <- .net_integrate(.net_data(), x1 = d$x1, x2 = d$x2)
  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  fit <- .several_fit(dat, model = "spfa")
  expect_s3_class(fit, "mlumr_fit")
  expect_identical(env$stan_data$n_mu, 4L)
  # check_integration() judges each aggregate row under its own study's
  # specification.
  ck <- suppressWarnings(check_integration(dat, verbose = FALSE))
  expect_identical(ck$rows$study, c("S3", "S3", "S3", "S4"))
})

test_that("an argument that reads a column through a call is read by row", {
  dat <- combine_data(
    set_ipd(data.frame(trt = "A", y = rep(0:1, 10), x = seq(-1, 1, length = 20)),
            "trt", "y", "x"),
    set_agd(data.frame(trt = "B", r = c(10, 20), n = 40, x_mean = c(0, 10),
                       x_sd = 1),
            "trt", outcome_n = "n", outcome_r = "r", cov_means = "x_mean",
            cov_sds = "x_sd")
  )
  row_means <- function(d) {
    points <- suppressWarnings(add_integration(dat, n_int = 16L, x = d,
                                               verbose = FALSE))
    rowMeans(points$integration_points[, , "x"])
  }
  # With and without a value of the same name where distr() is called.
  expect_equal(row_means(distr(stats::qnorm, mean = get("x_mean"), sd = 1)),
               c(0, 10))
  x_mean <- 5
  expect_equal(row_means(distr(stats::qnorm, mean = get("x_mean"), sd = 1)),
               c(0, 10))
  # A call that reads no column is a constant, also where the function has
  # the name of one.
  center <- 3
  x_sd <- function(v) v + 1
  expect_equal(row_means(distr(stats::qnorm, mean = get("center"),
                               sd = x_sd(0))), c(3, 3))
})
