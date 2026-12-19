# integration_sensitivity(): the integration points rebuilt from the stored
# specification under other correlations, and the refits. The refits run
# against a replaced backend, except one marked skip_on_cran(). The data come
# from helper-network-fixtures.R.

.sens_cor <- function(r) {
  matrix(c(1, r, r, 1), 2, dimnames = list(c("x1", "x2"), c("x1", "x2")))
}

# The source margin of the binary x2 for a supplied correlation.
.sens_margins <- list(x2 = distr(qbern, prob = 0.5))

# The copula correlation the exact maps give a Spearman correlation `r` of
# x1 and x2 at the observed margins of the patient-level studies `studies`
# of `dat`: the inversion at each study's observed frequencies of x2,
# averaged with the studies' sizes as weights (one study: used as it is).
.sens_latent <- function(dat, r, studies = NULL) {
  ipd <- dat$ipd$data
  groups <- if (is.null(studies)) list(ipd) else split(ipd, ipd$.study)[studies]
  gauss <- mlumr:::.copula_margin(continuous = TRUE, gaussian = TRUE)
  rho <- vapply(groups, function(g) {
    freq <- as.numeric(table(factor(g$x2, 0:1))) / nrow(g)
    mlumr:::.copula_cor_inverse(r, gauss, mlumr:::.copula_margin(c(0, 1), freq),
                                "spearman")$rho
  }, numeric(1))
  if (is.null(studies)) return(rho)
  w <- vapply(groups, nrow, integer(1))
  Reduce(`+`, rho * w) / sum(w)
}

# Two-treatment data integrated quietly; `...` goes to add_integration().
.sens_classic <- function(...) {
  d <- .net_distr()
  .net_integrate(.net_classic(), x1 = d$x1, x2 = d$x2, ...)
}

# Replace the backend for the calling test. Every call is recorded; the draws
# depend on the points sent, so each row of a table can be traced to them.
.sens_mock <- function(env = parent.frame()) {
  sent <- new.env(parent = emptyenv())
  sent$calls <- list()
  local_mocked_bindings(
    .mlumr_fit_backend = function(engine, model_name, stan_data, ...) {
      sent$calls[[length(sent$calls) + 1L]] <- c(
        list(engine = engine, stan_data = stan_data), list(...)
      )
      result <- .capture_backend_result(
        .program_variable_names(model_name, stan_data)
      )
      result$draws[] <- sum(stan_data$X_int)
      result$draws <- result$draws[c(1L, 1L, 1L), , drop = FALSE] +
        c(0, 0.1, 0.3)
      result
    },
    .package = "mlumr", .env = env
  )
  sent
}

.sens_fit <- function(dat, ...) {
  suppressWarnings(mlumr(dat, engine = "rstan", chains = 2, iter = 40,
                         warmup = 20, seed = 77, refresh = 0,
                         verbose = FALSE, ...))
}

.sampler_settings <- c("chains", "iter", "warmup", "seed", "adapt_delta",
                       "max_treedepth")

test_that("the stored correlations rebuild the stored points in both shapes", {
  d <- .net_distr()
  shapes <- list(
    ipd = .sens_classic(),
    user = .sens_classic(cor = .sens_cor(0.6), cor_margins = .sens_margins),
    network = .net_integrate(.net_data(), x1 = d$x1, x2 = d$x2),
    network_own = suppressWarnings(.net_integrate(
      .net_data(), x1 = d$x1, x2 = d$x2, cor = list(S4 = .sens_cor(0.3)),
      cor_adjust = "spearman", cor_margins = .sens_margins,
      by_study = list(S4 = list(x1 = distr(qgamma, shape = 4, rate = 4)))
    ))
  )
  for (nm in names(shapes)) {
    dat <- shapes[[nm]]
    expect_identical(mlumr:::.regenerate_integration(dat)$data, dat, info = nm)
    # From the specification alone: the stored points play no part.
    wiped <- dat
    wiped$integration_points[] <- NA_real_
    expect_identical(
      mlumr:::.regenerate_integration(wiped)$data$integration_points,
      dat$integration_points, info = nm
    )
  }
})

test_that("a correlation for one study changes its points and no others", {
  d <- .net_distr()
  net <- .net_integrate(.net_data(), x1 = d$x1, x2 = d$x2)
  new <- mlumr:::.regenerate_integration(net, list(S4 = .sens_cor(0.6)))$data
  old_pts <- net$integration_points
  new_pts <- new$integration_points
  expect_identical(new_pts[1:3, , ], old_pts[1:3, , ])
  expect_false(identical(new_pts[4, , ], old_pts[4, , ]))
  # The points add_integration() draws from the copula correlation the
  # scenario has at the study's stored source margins: those of the two
  # patient-level studies, under its own Spearman reading.
  latent <- .sens_latent(net, 0.6, c("S1", "S2"))
  expect_identical(new$integration_specs$studies$S4$copula_cor[1, 2], latent)
  # `cor_adjust = "none"` reads every study's matrix as latent, so S3 is
  # given its own.
  direct <- .net_integrate(.net_data(), x1 = d$x1, x2 = d$x2,
                           cor = list(S3 = net$integration_specs$studies$S3$copula_cor,
                                      S4 = .sens_cor(latent)),
                           cor_adjust = "none")
  expect_identical(new_pts, direct$integration_points)
  expect_identical(new$integration_specs$studies$S4$cor, .sens_cor(0.6))
  expect_identical(new$integration_specs$studies$S3,
                   net$integration_specs$studies$S3)
  # The margins are unchanged: the first copula coordinate does not depend on
  # the correlation, and the binary covariate keeps its prevalence.
  expect_identical(new_pts[4, , "x1"], old_pts[4, , "x1"])
  expect_true(all(new_pts[4, , "x2"] %in% c(0, 1)))
  expect_lt(abs(mean(new_pts[4, , "x2"]) - mean(old_pts[4, , "x2"])), 0.05)
  expect_lt(abs(stats::sd(new_pts[4, , "x2"]) - stats::sd(old_pts[4, , "x2"])),
            0.05)
  # The association moved toward the new target.
  rho <- function(p) stats::cor(p[4, , "x1"], p[4, , "x2"], method = "spearman")
  expect_lt(rho(old_pts), 0.2)
  expect_gt(rho(new_pts), 0.4)

  # Two-treatment data: the one specification, also at the top level.
  dat <- .sens_classic()
  one <- mlumr:::.regenerate_integration(dat, .sens_cor(0.6))$data
  direct <- .sens_classic(cor = .sens_cor(.sens_latent(dat, 0.6)),
                          cor_adjust = "none")
  expect_identical(one$integration_points, direct$integration_points)
  expect_identical(one$int_cor, .sens_cor(0.6))
  expect_identical(one$int_copula_cor, direct$int_copula_cor)
  expect_identical(one$int_cor_adjust, "spearman")
})

test_that("cor_scale 1 is the fit's correlation and 0 is independence", {
  dat <- .sens_classic()
  specs <- dat$integration_specs
  scen <- mlumr:::.integration_scenarios(specs, NULL, c(1, 0))
  expect_named(scen, c("original", "cor_scale 1", "cor_scale 0"))
  at <- function(nm) {
    mlumr:::.regenerate_integration(dat, scen[[nm]]$cor)$data$integration_points
  }
  expect_identical(at("cor_scale 1"), dat$integration_points)
  zero <- at("cor_scale 0")
  expect_identical(
    zero, .sens_classic(cor = diag(2), cor_adjust = "spearman")$integration_points
  )
  # Independence: each margin's quantile function at the midpoint ranks of
  # its own column of the centered Sobol block (the ranked construction,
  # whose latent scores under independence are those columns' scores).
  u <- apply(.sobol_block(64L, c("x1", "x2"), "ranked"), 2L,
             function(v) (rank(v) - 0.5) / 64)
  agd <- dat$agd$data
  expect_equal(zero[1, , "x1"], stats::qnorm(u[, 1], agd$x1_mean, agd$x1_sd),
               tolerance = 1e-12)
  expect_identical(zero[1, , "x2"], stats::qbinom(u[, 2], 1, agd$x2_mean))
})

test_that("a multiplier that leaves a matrix not positive definite is refused", {
  sent <- .sens_mock()
  fit <- .sens_fit(.sens_classic(cor = .sens_cor(0.6), cor_adjust = "spearman",
                                 cor_margins = .sens_margins))
  expect_length(sent$calls, 1L)
  expect_error(
    integration_sensitivity(fit, cor_scale = c(0.5, 2), verbose = FALSE),
    "Scenario `cor_scale 2`, study S4: `cor` must be a valid correlation",
    fixed = TRUE
  )
  expect_length(sent$calls, 1L)
})

test_that("a copula matrix the binary map breaks is repaired and reported", {
  # A valid covariate-scale matrix whose binary pairs the legacy Spearman map
  # raises to 0.999 while the continuous pair stays at 0.67: not positive
  # definite on the copula scale, which add_integration() repairs with
  # nearPD under the legacy maps.
  i <- seq_len(40)
  ipd <- data.frame(trt = "A", y = rep(0:1, 20), b = rep(0:1, 20), x = sin(i),
                    z = cos(i))
  agd <- data.frame(trt = "B", n = 80, r = 30, b_mean = 0.4, x_mean = 0.1,
                    x_sd = 1, z_mean = 0, z_sd = 1)
  covs <- c("b", "x", "z")
  margins <- list(b = distr(qbern, b_mean), x = distr(qnorm, x_mean, x_sd),
                  z = distr(qnorm, z_mean, z_sd))
  combined <- combine_data(
    set_ipd(ipd, "trt", "y", covs),
    set_agd(agd, "trt", outcome_n = "n", outcome_r = "r",
            cov_means = paste0(covs, "_mean"), cov_sds = c(NA, "x_sd", "z_sd"))
  )
  integrate <- function(...) {
    do.call(add_integration, c(list(combined, n_int = 128L, verbose = FALSE,
                                    cor_mapping = "legacy"),
                               margins, list(...)))
  }
  dat <- integrate()
  bent <- matrix(c(1, 0.9, 0.9, 0.9, 1, 0.65, 0.9, 0.65, 1), 3,
                 dimnames = list(covs, covs))
  expect_true(all(eigen(bent)$values > 0))

  sent <- .sens_mock()
  fit <- .sens_fit(dat)
  expect_warning(
    out <- integration_sensitivity(fit, cor = list(bent = bent),
                                   cor_scale = NULL, verbose = FALSE),
    "repaired with nearPD, as add_integration() does, in scenario `bent` (study AgD_Study)",
    fixed = TRUE
  )
  expect_identical(out$copula_repaired, c(FALSE, FALSE, TRUE, TRUE))
  expect_warning(direct <- integrate(cor = bent, cor_adjust = "spearman"),
                 "nearPD")
  expect_identical(sent$calls[[3L]]$stan_data$X_int,
                   .sens_fit(direct)$stan_data$X_int)

  # Under the exact maps the same scenario asks a Spearman correlation of
  # 0.9 between the balanced binary b and the continuous x, beyond the
  # sqrt(3) / 2 that their margins allow: no copula gives it, and the
  # scenario is named.
  exact <- suppressWarnings(do.call(add_integration, c(
    list(combined, n_int = 128L, verbose = FALSE), margins
  )))
  calls <- length(sent$calls)
  fit_exact <- .sens_fit(exact)
  expect_error(
    integration_sensitivity(fit_exact, cor = list(bent = bent), cor_scale = NULL,
                            verbose = FALSE),
    paste0("Scenario `bent`, study AgD_Study: The correlation of `b` and `x` ",
           "at the margins of the patient-level data, 0.9, lies outside the ",
           "interval \\[-0.866, 0.866\\]")
  )
  expect_length(sent$calls, calls + 1L)
})

test_that("a scenario is repaired only when the fit asked for repairs", {
  # Four balanced binaries: a scenario with every phi -0.30 has the latent
  # value sin(-0.3 pi / 2) = -0.454 in every pair, a matrix with least
  # eigenvalue 1 - 3 * 0.454 = -0.362.
  covs <- paste0("b", 1:4)
  ipd <- data.frame(trt = "A", y = rep(0:1, 20), b1 = rep(0:1, 20),
                    b2 = rep(c(0, 0, 1, 1), 10), b3 = rep(c(0, 1, 1, 0), 10),
                    b4 = rep(c(0, 0, 0, 0, 1, 1, 1, 1), 5))
  agd <- data.frame(trt = "B", n = 80, r = 30, b1_mean = 0.5, b2_mean = 0.5,
                    b3_mean = 0.5, b4_mean = 0.5)
  combined <- combine_data(set_ipd(ipd, "trt", "y", covs),
                           set_agd(agd, "trt", outcome_n = "n", outcome_r = "r",
                                   cov_means = paste0(covs, "_mean")))
  ds <- list(b1 = distr(qbern, prob = b1_mean), b2 = distr(qbern, prob = b2_mean),
             b3 = distr(qbern, prob = b3_mean), b4 = distr(qbern, prob = b4_mean))
  scenario <- matrix(-0.3, 4, 4, dimnames = list(covs, covs))
  diag(scenario) <- 1
  sent <- .sens_mock()
  for (repair in c("none", "regularize")) {
    dat <- suppressWarnings(do.call(add_integration, c(
      list(combined, n_int = 64L, verbose = FALSE, cor_repair = repair), ds
    )))
    fit <- .sens_fit(dat)
    if (repair == "none") {
      expect_error(
        integration_sensitivity(fit, cor = list(negative = scenario),
                                cor_scale = NULL, verbose = FALSE),
        "Scenario `negative`, study AgD_Study: .*least eigenvalue -0.362"
      )
    } else {
      expect_warning(
        out <- integration_sensitivity(fit, cor = list(negative = scenario),
                                       cor_scale = NULL, verbose = FALSE),
        "repaired with nearPD, as add_integration() does, in scenario `negative`",
        fixed = TRUE
      )
      expect_identical(unique(out$copula_repaired[out$scenario == "negative"]), TRUE)
      expect_false(any(out$copula_repaired[out$scenario == "original"]))
    }
  }
})

test_that("a repair is read from the record, also for data stored earlier", {
  # The binary pair of `bent` maps to a copula matrix that is not positive
  # definite; the repair is a classed warning and a record in the study's
  # specification, and the rebuild reads it from there.
  i <- seq_len(40)
  ipd <- data.frame(trt = "A", y = rep(0:1, 20), b = rep(0:1, 20), x = sin(i),
                    z = cos(i))
  agd <- data.frame(trt = "B", n = 80, r = 30, b_mean = 0.4, x_mean = 0.1,
                    x_sd = 1, z_mean = 0, z_sd = 1)
  covs <- c("b", "x", "z")
  combined <- combine_data(
    set_ipd(ipd, "trt", "y", covs),
    set_agd(agd, "trt", outcome_n = "n", outcome_r = "r",
            cov_means = paste0(covs, "_mean"), cov_sds = c(NA, "x_sd", "z_sd"))
  )
  bent <- matrix(c(1, 0.9, 0.9, 0.9, 1, 0.65, 0.9, 0.65, 1), 3,
                 dimnames = list(covs, covs))
  expect_warning(
    dat <- add_integration(combined, n_int = 128L, verbose = FALSE, cor = bent,
                           cor_adjust = "spearman", cor_mapping = "legacy",
                           b = distr(qbern, b_mean), x = distr(qnorm, x_mean, x_sd),
                           z = distr(qnorm, z_mean, z_sd)),
    class = "mlumr_copula_repair"
  )
  st <- dat$integration_specs$studies$AgD_Study
  expect_identical(st$cor_mapping, "legacy")
  expect_length(st$repairs, 1L)
  expect_identical(st$repairs[[1L]]$type, "nearest_pd")
  expect_lt(st$repairs[[1L]]$least_eigenvalue_before, 0)
  expect_gt(st$repairs[[1L]]$least_eigenvalue_after, 0)
  expect_equal(st$repairs[[1L]]$largest_change,
               max(abs(st$copula_cor - st$copula_cor_unrepaired)))
  rebuilt <- mlumr:::.regenerate_integration(dat)
  expect_identical(rebuilt$repaired, "AgD_Study")
  expect_identical(rebuilt$data, dat)
  # Stored by an earlier version: no record, so the stored correlation is
  # mapped again to read the repair; the points come from the stored matrix.
  old <- dat
  old$integration_specs$studies$AgD_Study[
    c("cor_mapping", "copula_cor_unrepaired", "repairs")
  ] <- NULL
  rebuilt_old <- mlumr:::.regenerate_integration(old)
  expect_identical(rebuilt_old$repaired, "AgD_Study")
  expect_identical(rebuilt_old$data$integration_points, dat$integration_points)
})

test_that("each refit replays the original fit with the scenario's points", {
  sent <- .sens_mock()
  priors <- list(prior_intercept = prior_normal(0.3, 4),
                 prior_beta = prior_student_t(df = 5, mean = 0.1, sd = 1.5),
                 prior_beta_comparator = prior_normal(0.2, 0.7))
  fit <- do.call(.sens_fit, c(list(.sens_classic(), model = "relaxed",
                                   adapt_delta = 0.9, max_treedepth = 11),
                              priors))
  original <- sent$calls[[1L]]
  # The points reach the program as the design of the integration points
  # and its copy under the general layout.
  points_fields <- c("X_int", "Xq_int")
  without_points <- function(call) {
    call$stan_data[points_fields] <- NULL
    call
  }

  out <- suppressWarnings(integration_sensitivity(
    fit, cor = list(strong = .sens_cor(0.6)), cor_scale = 0, verbose = FALSE
  ))
  expect_length(sent$calls, 4L)
  refits <- sent$calls[2:4]
  # The original scenario sends exactly what the original fit sent; the
  # others differ in the points only.
  expect_identical(refits[[1L]], original)
  for (call in refits[2:3]) {
    expect_identical(without_points(call), without_points(original))
    expect_false(identical(call$stan_data$X_int, original$stan_data$X_int))
    expect_true(all(points_fields %in% names(call$stan_data)))
  }
  # The strong scenario sends the points of data integrated at the copula
  # correlation it has at the stored source margins, under the same priors
  # and settings.
  direct <- do.call(.sens_fit, c(list(
    .sens_classic(cor = .sens_cor(.sens_latent(fit$data, 0.6)),
                  cor_adjust = "none"),
    model = "relaxed", adapt_delta = 0.9, max_treedepth = 11
  ), priors))
  expect_identical(refits[[2L]], sent$calls[[5L]])

  expect_identical(unique(out$scenario), c("original", "strong", "cor_scale 0"))
  expect_named(out, c("scenario", "description", "copula_repaired",
                      "parameter", "effect", "mean", "sd", "q2.5", "q50",
                      "q97.5"))
  expect_false(any(out$copula_repaired))
  row <- out$scenario == "original" & out$parameter == "lor_index"
  expect_identical(out$mean[row], mean(fit$draws$lor_index))
  expect_identical(out$sd[row], stats::sd(fit$draws$lor_index))
  row <- out$scenario == "strong" & out$parameter == "lor_comparator"
  expect_identical(out$mean[row], mean(direct$draws$lor_comparator))

  # `...` changes the sampler control it names and nothing else.
  n <- length(sent$calls)
  suppressWarnings(integration_sensitivity(fit, cor_scale = 0, verbose = FALSE,
                                           chains = 1))
  fewer <- sent$calls[[n + 1L]]
  expect_identical(fewer$chains, 1)
  fewer$chains <- original$chains
  expect_identical(fewer, original)

  expect_output(
    suppressMessages(suppressWarnings(integration_sensitivity(fit,
                                                              cor_scale = 0))),
    "Integration sensitivity: posterior of marginal treatment effects"
  )
})

test_that("prior_sensitivity() replays the original fit through the same helper", {
  sent <- .sens_mock()
  fit <- .sens_fit(.sens_classic(), model = "relaxed",
                   prior_intercept = prior_normal(0.3, 4),
                   prior_beta = prior_student_t(df = 5, mean = 0.1, sd = 1.5),
                   prior_beta_comparator = prior_normal(0.2, 0.7),
                   adapt_delta = 0.9, max_treedepth = 11)
  original <- sent$calls[[1L]]
  # At the fit's own scales the refit sends what the fit sent.
  suppressWarnings(prior_sensitivity(fit, prior_beta_scales = 1.5,
                                     prior_beta_comparator_scales = 0.7,
                                     verbose = FALSE))
  expect_identical(sent$calls[[2L]], original)
  suppressWarnings(prior_sensitivity(fit, prior_beta_scales = 3,
                                     prior_beta_comparator_scales = 0.7,
                                     verbose = FALSE))
  rescaled <- sent$calls[[3L]]
  expect_identical(rescaled[.sampler_settings], original[.sampler_settings])
  expect_identical(as.vector(rescaled$stan_data$prior_beta_sd), c(3, 3))
  expect_identical(rescaled$stan_data$prior_intercept_sd,
                   original$stan_data$prior_intercept_sd)
  expect_identical(rescaled$stan_data$X_int, original$stan_data$X_int)
})

test_that("integration_sensitivity() refuses what it cannot rebuild or read", {
  sent <- .sens_mock()
  fit <- .sens_fit(.sens_classic())
  calls <- length(sent$calls)
  refuse <- function(pattern, ..., fixed = TRUE, x = fit) {
    expect_error(integration_sensitivity(x, ..., verbose = FALSE), pattern,
                 fixed = fixed)
  }

  old <- fit
  old$data$integration_specs <- NULL
  refuse("Rerun add_integration() on the data and mlumr() on the result",
         x = old)
  refuse("`fit` must be an mlumr_fit object", x = list())
  stale <- fit
  stale$data$integration_points[1L, 1L, 1L] <- 0
  refuse("no longer reproduces this fit's integration points", x = stale)
  one_cov <- structure(list(data = list(integration_specs = list(),
                                        covariates = "x1")),
                       class = c("mlumr_fit", "list"))
  refuse("one covariate", x = one_cov)

  refuse("Scenario `cor[[1]]`, study S4: Correlation matrix dimensions",
         cor = list(diag(3)), cor_scale = NULL)
  refuse("Scenario `skew`, study S4: `cor` must be a valid correlation matrix",
         cor = list(skew = matrix(c(1, 0.2, 0.5, 1), 2)), cor_scale = NULL)
  refuse("Scenario `diag`, study S4: `cor` must be a valid correlation matrix",
         cor = list(diag = matrix(c(2, 0.2, 0.2, 1), 2)), cor_scale = NULL)
  renamed <- .sens_cor(0.3)
  dimnames(renamed) <- list(c("a", "x2"), c("a", "x2"))
  refuse("Scenario `cor[[1]]`, study S4: `cor` dimnames must match covariate",
         cor = list(renamed), cor_scale = NULL)
  refuse(paste0("Scenario `bad`: `cor` names studies that are not aggregate ",
                "studies of these data: S9."),
         cor = list(bad = list(S9 = .sens_cor(0.3))), cor_scale = NULL)
  refuse("`cor_scale` must be one or more finite numbers", cor_scale = "0.5")
  refuse("`cor_scale` must be one or more finite numbers", cor_scale = NA_real_)
  refuse("`cor` must be a list of correlation scenarios", cor = "high")
  refuse("at least one scenario", cor_scale = NULL)
  refuse("Scenario labels must be unique", cor = list(original = diag(2)))
  refuse("scenario-defining argument(s): prior_beta", cor_scale = 0,
         prior_beta = prior_normal(0, 1))
  expect_identical(length(sent$calls), calls)
})

test_that("the rebuild covers every aggregate row exactly once", {
  # A row outside every specification kept its old points, and each scenario
  # was refitted with that row still at the original correlation.
  d <- .net_distr()
  net <- .net_integrate(.net_data(), x1 = d$x1, x2 = d$x2)
  gap <- net
  gap$integration_specs$studies$S3$rows <- c(1L, 3L)
  expect_error(mlumr:::.regenerate_integration(gap, diag(2)),
               "rows not covered: 2", fixed = TRUE)
  twice <- net
  twice$integration_specs$studies$S4$rows <- c(3L, 4L)
  expect_error(mlumr:::.regenerate_integration(twice),
               "covered twice", fixed = TRUE)

  sent <- .sens_mock()
  fit <- .sens_fit(.sens_classic())
  calls <- length(sent$calls)
  fit$data$integration_specs$studies[[1L]]$rows <- integer(0)
  expect_error(integration_sensitivity(fit, verbose = FALSE),
               "rows not covered: 1", fixed = TRUE)
  expect_identical(length(sent$calls), calls)
})

test_that("a refit with the original correlation reproduces the fit", {
  skip_on_cran()
  dat <- .sens_classic(cor = .sens_cor(0.6), cor_adjust = "spearman",
                       cor_margins = .sens_margins)
  fit <- suppressWarnings(mlumr(dat, engine = "rstan", chains = 1, iter = 300,
                                warmup = 150, seed = 2026, refresh = 0,
                                verbose = FALSE))
  out <- suppressWarnings(integration_sensitivity(fit, cor_scale = 1,
                                                  verbose = FALSE))
  for (scenario in c("original", "cor_scale 1")) {
    for (p in c("lor_index", "lor_comparator")) {
      row <- out[out$scenario == scenario & out$parameter == p, ]
      x <- fit$draws[[p]]
      expect_identical(row$mean, mean(x), info = paste(scenario, p))
      expect_identical(row$sd, stats::sd(x), info = paste(scenario, p))
      expect_identical(unname(unlist(row[c("q2.5", "q50", "q97.5")])),
                       stats::quantile(x, c(0.025, 0.5, 0.975), names = FALSE),
                       info = paste(scenario, p))
    }
  }
})

test_that("each scenario reports the correlation it realizes by row", {
  sent <- .sens_mock()
  dat <- .sens_classic()
  fit <- .sens_fit(dat)
  out <- integration_sensitivity(fit, cor_scale = c(0, 0.5), verbose = FALSE)
  cors <- attr(out, "correlations")
  expect_s3_class(cors, "data.frame")
  expect_identical(unique(cors$scenario),
                   c("original", "cor_scale 0", "cor_scale 0.5"))
  expect_true(all(c("agd_row", "pair", "cor_method", "cor_target",
                    "cor_latent", "cor_implied", "cor_realized") %in%
                    names(cors)))
  # The original scenario's columns are those of check_integration() on the
  # fit's own points.
  orig <- cors[cors$scenario == "original", ]
  ref <- .row_correlations(dat$integration_points, dat$agd$data,
                           dat$integration_specs)
  expect_equal(orig$cor_realized, ref$cor_realized)
  expect_equal(orig$cor_implied, ref$cor_implied)
  # Independence: latent zero, implied zero, realized near zero.
  ind <- cors[cors$scenario == "cor_scale 0", ]
  expect_true(all(ind$cor_latent == 0))
  expect_true(all(abs(ind$cor_realized) <= 0.02))
  half <- cors[cors$scenario == "cor_scale 0.5", ]
  expect_true(all(abs(half$cor_latent) < abs(orig$cor_latent)))
  expect_true(all(abs(half$cor_implied) < abs(orig$cor_implied)))
  # The realized value is the correlation of the scenario's own points.
  pts <- .regenerate_integration(
    dat, .integration_scenarios(dat$integration_specs, NULL,
                                0.5)[["cor_scale 0.5"]]$cor
  )$data$integration_points
  expect_equal(half$cor_realized[[1L]],
               round(stats::cor(pts[1L, , ], method = half$cor_method[[1L]])[1, 2],
                     4))
})

test_that("a scenario that rebuilds an earlier scenario's points is named", {
  sent <- .sens_mock()
  notes <- function(n_int) {
    fit <- .sens_fit(suppressWarnings(.sens_classic(n_int = n_int)))
    got <- character()
    withCallingHandlers(
      integration_sensitivity(fit, cor_scale = c(0, 0.5), verbose = FALSE),
      mlumr_scenario_points_unchanged = function(m) {
        got <<- c(got, conditionMessage(m))
        invokeRestart("muffleMessage")
      }
    )
    got
  }
  # Eight points: no change of correlation moves a point, so both scenarios
  # repeat the original.
  few <- notes(8L)
  expect_length(few, 1L)
  expect_match(few, "At n_int = 8", fixed = TRUE)
  expect_match(few, "`cor_scale 0` (those of `original`)", fixed = TRUE)
  expect_match(few, "`cor_scale 0.5` (those of `original`)", fixed = TRUE)
  # 64 points: independence moves the points, half the correlation does not.
  more <- notes(64L)
  expect_length(more, 1L)
  expect_match(more, "`cor_scale 0.5` (those of `original`)", fixed = TRUE)
  expect_no_match(more, "`cor_scale 0`", fixed = TRUE)
  # The note reads the points: scenarios that move them raise none.
  d <- suppressWarnings(.sens_classic(n_int = 64L))
  sc <- .integration_scenarios(d$integration_specs, NULL, 0)
  rebuilt <- lapply(names(sc), function(nm) .regenerate_integration(d, sc[[nm]]$cor))
  names(rebuilt) <- names(sc)
  expect_silent(.note_unchanged_scenarios(rebuilt, 64L))
})

test_that("a joint arm's cell probabilities count as the scenario's data", {
  # Two binary covariates: the cells are four fixed profiles, and at 64
  # points a small change of correlation moves no point, but the cell
  # probabilities move and reach the likelihood.
  withr::local_seed(2026)
  n <- 200
  x1 <- stats::rbinom(n, 1, 0.5)
  x2 <- stats::rbinom(n, 1, stats::plogis(-0.4 + 1.2 * x1))
  ipd <- set_ipd(data.frame(trt = "A", y = stats::rbinom(n, 1, 0.4), x1 = x1,
                            x2 = x2), "trt", "y", c("x1", "x2"))
  rows <- data.frame(trt = "B",
                     sub = c(NA, "x1 == 0", "x1 == 1", "x2 == 0", "x2 == 1"),
                     n = c(200, 110, 90, 120, 80), r = c(60, 30, 30, 35, 25),
                     x1_mean = c(0.45, NA, NA, NA, NA),
                     x2_mean = c(0.4, NA, NA, NA, NA))
  agd <- set_agd(rows, "trt", outcome_n = "n", outcome_r = "r",
                 cov_means = c("x1_mean", "x2_mean"),
                 cov_types = c("binary", "binary"), subgroup = "sub",
                 subgroup_method = "joint")
  lat <- function(r) {
    matrix(c(1, r, r, 1), 2, dimnames = rep(list(c("x1", "x2")), 2))
  }
  dat <- suppressWarnings(add_integration(
    combine_data(ipd, agd), n_int = 64L, verbose = FALSE, cor = lat(0.3),
    cor_adjust = "none", x1 = distr(qbern, prob = x1_mean),
    x2 = distr(qbern, prob = x2_mean)
  ))
  sc <- .integration_scenarios(dat$integration_specs,
                               list(nudge = lat(0.32)), NULL)
  rebuilt <- lapply(names(sc), function(nm) {
    .regenerate_integration(dat, sc[[nm]]$cor)
  })
  names(rebuilt) <- names(sc)
  # The points and the cell profiles are the original's ...
  expect_identical(rebuilt$nudge$data$integration_points,
                   rebuilt$original$data$integration_points)
  expect_identical(rebuilt$nudge$data$joint_cells[[1L]]$X,
                   rebuilt$original$data$joint_cells[[1L]]$X)
  # ... the cell probabilities are not, so the scenario is not named.
  expect_false(isTRUE(all.equal(rebuilt$nudge$data$joint_cells[[1L]]$log_pi,
                                rebuilt$original$data$joint_cells[[1L]]$log_pi)))
  expect_silent(.note_unchanged_scenarios(rebuilt, 64L))
  # The same correlation again is a repeat, labels aside.
  again <- c(rebuilt, list(same = rebuilt$nudge))
  expect_message(.note_unchanged_scenarios(again, 64L),
                 "`same` (those of `nudge`)", fixed = TRUE,
                 class = "mlumr_scenario_points_unchanged")
})
