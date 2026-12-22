# The layout builder: intercepts, slope groups, the slope map, the row maps
# and the populations, for two-treatment data (exactly the fields mlumr()
# sends today) and for data of the second shape.

test_that("two-treatment data give the layout mlumr() sends today", {
  dat <- .net_classic()
  for (model in c("spfa", "relaxed")) {
    relaxed <- model == "relaxed"
    lay <- mlumr:::.build_layout(dat, model = model)
    expect_s3_class(lay, "mlumr_layout")
    expect_identical(lay$shape, "classic")
    expect_identical(lay$intercepts, "treatment")
    fields <- mlumr:::.layout_stan_fields(lay)
    expect_identical(fields, list(
      n_mu = 2L,
      n_slope = if (relaxed) 2L else 1L,
      slope_of_mu = if (relaxed) 1:2 else c(1L, 1L),
      mu_ipd = as.array(rep(1L, 30L)),
      mu_agd = as.array(2L),
      n_pop = 2L,
      pop_ipd = as.array(rep(1L, 30L)),
      pop_agd = as.array(2L),
      n_effect = 2L,
      effect_mu = c(1L, 1L),
      effect_ref = c(2L, 2L),
      effect_pop = 1:2,
      n_delta = as.integer(relaxed),
      delta_slope = as.array(if (relaxed) 1L else integer(0)),
      delta_ref = as.array(if (relaxed) 2L else integer(0)),
      n_slope_par = if (relaxed) 4L else 2L,
      slope_map = matrix(seq_len(if (relaxed) 4L else 2L),
                         nrow = if (relaxed) 2L else 1L, byrow = TRUE),
      hierarchical = 0L,
      n_trt = 2L,
      trt_of_mu = as.array(1:2)
    ))
    expect_identical(lay$slope_map, matrix(
      seq_len(if (relaxed) 4L else 2L), nrow = if (relaxed) 2L else 1L,
      byrow = TRUE, dimnames = list(if (relaxed) c("A", "B") else "shared",
                                    c("x1", "x2"))
    ))
  }
})

test_that("two-treatment data refuse the options of the second shape", {
  dat <- .net_classic()
  expect_error(mlumr:::.build_layout(dat, model = "spfa", intercepts = "study"),
               "one intercept per treatment")
  expect_error(mlumr:::.build_layout(dat, model = "relaxed", relax = "x1"),
               "`relax`")
  expect_error(mlumr:::.build_layout(dat, model = "relaxed",
                                     slope_class = c(A = "a", B = "b")),
               "`slope_class`")
})

test_that("the design of two-treatment data is the one the QR step builds", {
  dat <- .net_integrate(.net_classic(), x1 = distr(qnorm, mean = x1_mean, sd = x1_sd),
                        x2 = distr(qbern, prob = x2_mean))
  X_ipd <- as.matrix(dat$ipd$data[, dat$covariates])
  sd0 <- list(X_ipd = X_ipd, X_int = dat$integration_points)
  for (model in c("spfa", "relaxed")) {
    lay <- mlumr:::.build_layout(dat, model = model)
    design <- mlumr:::.layout_design(lay, X_ipd, dat$integration_points)
    built <- mlumr:::.mlumr_qr_design(sd0, lay, qr = FALSE)
    # The QR step's matrix carries the covariate names of `cbind()`; the
    # values and the layout of the columns are the same.
    expect_identical(design$ipd, unname(built$Xq_ipd))
    expect_identical(design$int, built$Xq_int)
  }
})

test_that("a network needs a model and has one intercept per arm by default", {
  dat <- .net_data()
  expect_error(mlumr:::.build_layout(dat), "`model`")
  lay <- mlumr:::.build_layout(dat, model = "spfa")
  expect_identical(lay$shape, "network")
  expect_identical(lay$intercepts, "study")
  expect_false(lay$hierarchical)
  expect_identical(lay$mu, data.frame(
    mu = 1:4,
    treatment = c("A", "B", "C", "B"),
    trt = c(1L, 2L, 3L, 2L),
    study = c("S1", "S2", "S3", "S4"),
    arm = 1:4,
    group = rep(1L, 4L),
    n = c(30, 20, 120, 80),
    stringsAsFactors = FALSE
  ))
  expect_identical(lay$mu_ipd, rep(1:2, c(30L, 20L)))
  expect_identical(lay$mu_agd, c(3L, 3L, 3L, 4L))
  expect_identical(lay$arm_ipd, dat$ipd$data$.arm)
  expect_identical(lay$arm_agd, dat$agd$data$.arm)
  expect_identical(lay$populations$label, c("S1", "S2", "S3", "S4"))
  expect_identical(lay$pop_ipd, rep(1:2, c(30L, 20L)))
  expect_identical(lay$pop_agd, c(3L, 3L, 3L, 4L))
  expect_identical(lay$n_effect, 0L)
  expect_identical(lay$n_delta, 0L)
  expect_identical(lay$slope_map,
                   matrix(1:2, 1L, dimnames = list("shared", c("x1", "x2"))))
})

test_that("treatment intercepts pool the studies of a treatment", {
  lay <- mlumr:::.build_layout(.net_data(), model = "spfa",
                               intercepts = "treatment")
  expect_identical(lay$n_mu, 3L)
  expect_identical(lay$mu$treatment, c("A", "B", "C"))
  expect_identical(lay$mu$study, rep(NA_character_, 3L))
  expect_identical(lay$mu$n, c(30, 100, 120))
  expect_identical(lay$mu_ipd, rep(1:2, c(30L, 20L)))
  expect_identical(lay$mu_agd, c(3L, 3L, 3L, 2L))
  # Populations stay one per study.
  expect_identical(lay$pop_agd, c(3L, 3L, 3L, 4L))
})

test_that("hierarchical intercepts are per arm and need a replicated treatment", {
  # The warning about few studies is not the builder's: a fit raises it once.
  expect_no_warning(
    lay <- mlumr:::.build_layout(.net_data(), model = "spfa",
                                 intercepts = "hierarchical")
  )
  rows <- mlumr:::.layout_rows(.net_data())
  expect_warning(mlumr:::.warn_few_studies(rows$arms, rows$treatments$treatment),
                 "beyond the first of each treatment, here 1 in all")
  # The SD is common, so a treatment with two studies is no reason to warn
  # where the others have enough.
  arms <- data.frame(study = c(1:5, 1:2), treatment = rep(c("A", "B"), c(5, 2)))
  expect_no_warning(mlumr:::.warn_few_studies(arms, c("A", "B")))
  # Every treatment in one study: nothing informs the between-study SD.
  single <- combine_data(
    ipd = list(.net_ipd("A", "S1", 30), .net_ipd("B", "S2", 20)),
    agd = list(.net_agd(.net_c_rows(3L)))
  )
  expect_error(mlumr:::.build_layout(single, model = "spfa",
                                     intercepts = "hierarchical"),
               "a treatment with two or more studies")
  expect_true(lay$hierarchical)
  expect_identical(lay$intercepts, "hierarchical")
  expect_identical(lay$mu_agd, c(3L, 3L, 3L, 4L))
  expect_error(mlumr:::.build_layout(.net_data(), model = "spfa",
                                     intercepts = "pooled"),
               "`intercepts`")
})

test_that("relaxed slopes give one group per treatment", {
  lay <- mlumr:::.build_layout(.net_data(), model = "relaxed")
  expect_identical(lay$groups, data.frame(
    group = 1:3, label = c("A", "B", "C"), treatments = c("A", "B", "C"),
    n_mu = c(1L, 2L, 1L), stringsAsFactors = FALSE
  ))
  expect_identical(lay$slope_of_mu, c(1L, 2L, 3L, 2L))
  expect_identical(unname(lay$slope_map), matrix(1:6, 3L, byrow = TRUE))
  expect_identical(lay$relax, c("x1", "x2"))
  expect_identical(lay$n_slope_par, 6L)
})

test_that("one covariate relaxed and one shared give a slope map matrix", {
  lay <- mlumr:::.build_layout(.net_data(), model = "relaxed", relax = "x1")
  expect_identical(lay$relax, "x1")
  expect_identical(lay$slope_map, matrix(
    c(1L, 2L, 3L, 2L, 4L, 2L), 3L, byrow = TRUE,
    dimnames = list(c("A", "B", "C"), c("x1", "x2"))
  ))
  expect_identical(lay$n_slope_par, 4L)
  # The Stan programs read the slopes through the map.
  fields <- mlumr:::.layout_stan_fields(lay)
  expect_identical(fields$n_slope_par, 4L)
  expect_identical(fields$slope_map, unname(lay$slope_map))
})

test_that("groups that share a slope must share its prior", {
  lay <- mlumr:::.build_layout(.net_data(), model = "relaxed", relax = "x1")
  same <- list(prior_slope_mean = matrix(c(0, 0.1, 0.2, 0.1, 0.3, 0.1), 3L,
                                         byrow = TRUE),
               prior_slope_sd = matrix(2, 3L, 2L),
               prior_slope_dist = c(0L, 0L, 0L), prior_slope_df = c(3, 5, 7))
  # Different degrees of freedom are not read by a normal prior.
  expect_invisible(mlumr:::.check_shared_slope_priors(lay, same))
  apart <- same
  apart$prior_slope_mean[3L, 2L] <- 0.5
  expect_error(mlumr:::.check_shared_slope_priors(lay, apart),
               "The slope groups A, B, C share the slope of `x2`")
  t_prior <- same
  t_prior$prior_slope_dist[2L] <- 1L
  expect_error(mlumr:::.check_shared_slope_priors(lay, t_prior), "`x2`")
  # The relaxed covariate's priors may differ between groups.
  free <- same
  free$prior_slope_mean[, 1L] <- c(-1, 0, 1)
  expect_invisible(mlumr:::.check_shared_slope_priors(lay, free))
})

test_that("the design and the indexes describe the same linear predictor", {
  dat <- .net_integrate(.net_data(), x1 = distr(qnorm, mean = x1_mean, sd = x1_sd),
                        x2 = distr(qbern, prob = x2_mean))
  X_ipd <- as.matrix(dat$ipd$data[, dat$covariates])
  lay <- mlumr:::.build_layout(dat, model = "relaxed", relax = "x1",
                               slope_class = c(A = "ab", B = "ab", C = "c"))
  design <- mlumr:::.layout_design(lay, X_ipd, dat$integration_points)
  coef <- seq(-1, 1, length.out = lay$n_mu + lay$n_slope_par)
  slopes <- function(mu) {
    coef[lay$n_mu + lay$slope_map[lay$slope_of_mu[mu], ]]
  }
  eta_ipd <- vapply(seq_len(nrow(X_ipd)), function(i) {
    coef[lay$mu_ipd[i]] + sum(X_ipd[i, ] * slopes(lay$mu_ipd[i]))
  }, numeric(1))
  expect_equal(drop(design$ipd %*% coef), eta_ipd, tolerance = 1e-14)
  k <- 2L
  eta_int <- coef[lay$mu_agd[k]] +
    drop(dat$integration_points[k, , ] %*% slopes(lay$mu_agd[k]))
  expect_equal(drop(design$int[k, , ] %*% coef), eta_int, tolerance = 1e-14)
})

test_that("slope classes share one group", {
  lay <- mlumr:::.build_layout(.net_data(), model = "relaxed",
                               slope_class = c(B = "late", A = "early", C = "late"))
  expect_identical(lay$groups$label, c("early", "late"))
  expect_identical(lay$groups$treatments, c("A", "B, C"))
  expect_identical(lay$slope_of_mu, c(1L, 2L, 2L, 2L))
  expect_error(mlumr:::.build_layout(.net_data(), model = "spfa",
                                     slope_class = c(A = "a")),
               "`slope_class`.*relaxed")
  expect_error(mlumr:::.build_layout(.net_data(), model = "relaxed",
                                     slope_class = c(A = "a", B = "b")),
               "C")
  expect_error(mlumr:::.build_layout(.net_data(), model = "relaxed",
                                     relax = "x9"),
               "x9")
})

test_that("an unidentified slope group is an error naming group and covariate", {
  # One aggregate row for C: under study intercepts it holds no information
  # about C's own slopes.
  dat <- .net_data(c_rows = 1L)
  expect_error(
    mlumr:::.build_layout(dat, model = "relaxed"),
    "group 'C'.*x1.*single row"
  )
  # With the slope of x2 shared, C needs its own slope for x1 only, and two
  # rows that differ in x1 give it. With both its own, two rows of one
  # intercept cannot determine two slopes: refused as a set, and fitted
  # with a warning when allowed.
  dat2 <- .net_data(c_rows = 2L)
  expect_error(mlumr:::.build_layout(dat2, model = "relaxed"),
               "not identified as a set: group C")
  expect_warning(mlumr:::.build_layout(dat2, model = "relaxed",
                                       allow_unidentified = "set"),
                 "allow_unidentified includes \"set\"")
  lay <- mlumr:::.build_layout(dat2, model = "relaxed", relax = "x1")
  expect_true(all(lay$identification$identified))
})

test_that("hierarchical layouts send the treatment of each intercept", {
  lay <- mlumr:::.build_layout(.net_data(), model = "spfa",
                               intercepts = "hierarchical")
  fields <- mlumr:::.layout_stan_fields(lay)
  expect_identical(fields$hierarchical, 1L)
  expect_identical(fields$n_trt, 3L)
  expect_identical(fields$trt_of_mu, as.array(c(1L, 2L, 3L, 2L)))
})

test_that("hierarchical priors are required with hierarchical intercepts only", {
  lay <- mlumr:::.build_layout(.net_data(), model = "spfa",
                               intercepts = "hierarchical")
  expect_error(mlumr:::.hierarchical_prior_fields(lay, prior_normal(0, 2)),
               "`prior_het`")
  fields <- mlumr:::.hierarchical_prior_fields(
    lay, prior_student_t(4, 0.5, 2), prior_exponential(2)
  )
  expect_identical(fields, list(
    prior_trt_mean = 0.5, prior_trt_sd = 2, prior_trt_dist = 1L,
    prior_trt_df = 4, prior_het_location = 0, prior_het_scale = 0.5,
    prior_het_dist = 2L, prior_het_df = 3
  ))
  expect_error(mlumr:::.hierarchical_prior_fields(lay, prior_exponential(1),
                                                  prior_normal(0, 1)),
               "normal, Student t or flat prior")
  # Without hierarchical intercepts the fields are placeholders.
  plain <- mlumr:::.build_layout(.net_data(), model = "spfa")
  expect_identical(mlumr:::.hierarchical_prior_fields(plain)$prior_het_dist, 0L)
})

test_that("every likelihood row has an arm, for survival data too", {
  ipd_df <- data.frame(trt = "Zeta", time = c(2, 3, 5, 7, 8, 11),
                       status = c(1, 0, 1, 1, 0, 1),
                       x = c(0.1, 0.5, -0.2, 0.3, 0.9, -0.4), study = "S9")
  agd_df <- data.frame(trt = c("Mid", "Mid", "Mid", "Alpha", "Alpha"),
                       time = c(3, 6, 8, 4, 9), status = c(1, 0, 1, 1, 1),
                       x_mean = c(0.2, 0.2, 0.2, 0.1, 0.1), x_sd = 1,
                       study = c("S2", "S2", "S2", "S1", "S1"))
  surv_ipd <- function(df) {
    set_ipd(df, "trt", covariates = "x", family = "survival", time = "time",
            status = "status", study = "study")
  }
  surv_agd <- function(df) {
    set_agd_surv(df, "trt", time = "time", status = "status",
                 cov_means = "x_mean", cov_sds = "x_sd", study = "study")
  }
  net <- combine_data(surv_ipd(ipd_df), surv_agd(agd_df))
  lay <- mlumr:::.build_layout(net, model = "spfa")
  # One aggregate row per arm carries the covariate summaries; the
  # likelihood has one row per pseudo-individual.
  expect_identical(lay$mu_agd, 2:3)
  expect_identical(lay$arm_agd_lik, c(2L, 2L, 2L, 3L, 3L))
  expect_identical(lay$arm_agd_lik, net$agd$pseudo_ipd$.arm)
  # Reconstructed curves are not rows whose means identify slopes, so
  # survival data have no identification table.
  expect_null(lay$identification)

  classic <- combine_data(surv_ipd(ipd_df), surv_agd(agd_df[1:3, ]))
  lay2 <- mlumr:::.build_layout(classic, model = "relaxed")
  expect_identical(lay2$mu_agd, 2L)
  expect_identical(lay2$arm_agd_lik, rep(2L, 3L))
  expect_identical(lay2$arm_ipd, rep(1L, 6L))
})

test_that("a network of aggregate rows alone or of patients alone has a layout", {
  agd_only <- combine_data(agd = list(
    .net_agd(.net_c_rows(3L)),
    .net_agd(.net_agd_frame("B", "S4", c(0.1, 0.6), c(0.5, 0.2)))
  ))
  lay <- mlumr:::.build_layout(agd_only, model = "spfa")
  expect_identical(lay$mu_ipd, integer(0))
  expect_identical(lay$mu_agd, c(1L, 1L, 1L, 2L, 2L))
  expect_identical(lay$identification$n_ipd, c(0L, 0L))
  design <- mlumr:::.layout_design(lay, matrix(0, 0, 2),
                                   array(0.5, c(5L, 4L, 2L)))
  expect_identical(dim(design$ipd), c(0L, 4L))
  expect_identical(dim(design$int), c(5L, 4L, 4L))

  ipd_only <- combine_data(ipd = list(.net_ipd("A", "S1", 30),
                                      .net_ipd("B", "S2", 20),
                                      .net_ipd("C", "S3", 25)))
  lay <- mlumr:::.build_layout(ipd_only, model = "relaxed")
  expect_identical(lay$mu_agd, integer(0))
  expect_identical(lay$arm_agd_lik, integer(0))
  expect_true(all(lay$identification$identified))
  expect_identical(lay$populations$type, rep("ipd", 3L))
})

test_that("a patient-level source with several studies keeps today's layout", {
  # Two study labels in the one patient-level source: still the two-treatment
  # shape, with one intercept per treatment.
  ipd <- rbind(.net_ipd("A", "S1", 30)$data, .net_ipd("A", "S2", 20)$data)
  dat <- combine_data(
    set_ipd(data.frame(trt = ipd$.trt, study = ipd$.study, y = ipd$.outcome,
                       x1 = ipd$x1, x2 = ipd$x2),
            "trt", "y", c("x1", "x2"), study = "study"),
    .net_agd(.net_agd_frame("B", "S4", 0.1, 0.5, n = 80, r = 30))
  )
  expect_false(mlumr:::.is_network_data(dat))
  lay <- mlumr:::.build_layout(dat, model = "relaxed")
  expect_identical(lay$arm_ipd, rep(1:2, c(30L, 20L)))
  expect_identical(lay$arm_agd, 3L)
  fields <- mlumr:::.layout_stan_fields(lay)
  expect_identical(fields$mu_ipd, as.array(rep(1L, 50L)))
  expect_identical(fields$mu_agd, as.array(2L))
  expect_identical(fields$pop_ipd, as.array(rep(1L, 50L)))
  expect_identical(fields$slope_of_mu, 1:2)
})
