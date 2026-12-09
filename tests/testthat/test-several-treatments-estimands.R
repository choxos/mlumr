# Estimands of fits of the second shape: target populations, the R mirror of
# the program's standardized means, predict() and marginal_effects().

test_that("the R mirror reproduces the program's standardized means", {
  cases <- list(
    list("binomial", "study"), list("binomial", "hierarchical"),
    list("normal", "study"), list("normal", "treatment", link = "log"),
    list("poisson", "study"), list("negbinomial", "hierarchical")
  )
  for (case in cases) {
    fit <- do.call(.estimand_fit, case)
    units <- .network_units(fit, if (case[[2]] == "hierarchical") "observed")
    for (p in fit$layout$populations$pop) {
      rows <- .target_rows(fit, p)
      for (j in seq_len(nrow(units))) {
        mirror <- .standardize_rows(fit, .unit_intercept(fit, units[j, ]),
                                    .group_slopes(fit, units$group[j]), rows)
        program <- .program_means(fit, units$mu[j], p)
        expect_identical(names(mirror), names(program))
        for (f in names(program)) {
          expect_equal(mirror[[f]], program[[f]], tolerance = 1e-12,
                       label = paste(case[[1]], case[[2]], p, j, f))
        }
      }
    }
  }
})

test_that("population selectors and study labels name the targets", {
  fit <- .estimand_fit("binomial", "study")
  pops <- fit$layout$populations
  targets <- function(p) .network_targets(fit, p, TRUE, NULL)$label
  expect_identical(targets("S4"), "S4")
  expect_identical(targets(c("S5", "S1")), c("S5", "S1"))
  expect_identical(targets(".ipd"), pops$label[pops$type == "ipd"])
  expect_identical(targets(".agd"), pops$label[pops$type == "agd"])
  expect_identical(targets(".all"), pops$label)
  expect_identical(targets(c(".ipd", "S1", "S2")), c("S1", "S3", "S2"))
  expect_identical(.network_targets(fit, "S1", TRUE, data.frame(x1 = 0)),
                   data.frame(label = "Target", pop = NA_integer_))
  expect_error(targets("S0"),
               "names no population of this fit: \"S0\". Name the target")
  expect_error(targets(1), "must be a character vector")
})

test_that("several populations and none named is refused with the choices", {
  fit <- .estimand_fit("binomial", "study")
  expect_error(
    .network_targets(fit, NULL, FALSE, NULL),
    paste0("several study populations and none is the target by default. ",
           "Name the target with `population`: a study population \\(S1, ",
           "S3, S2, S4, S5, S6\\), \"\\.ipd\""),
  )
  # One population needs no name.
  one <- list(layout = list(populations = data.frame(
    pop = 1L, label = "S1", study = "S1", type = "ipd", n = 10
  )))
  expect_identical(.network_targets(one, NULL, FALSE, NULL),
                   data.frame(label = "S1", pop = 1L))
  # A study labeled like a selector is refused only when that name is used.
  one$layout$populations$label <- ".all"
  expect_error(.network_targets(one, ".all", TRUE, NULL),
               "also a selector of `population`")
})

test_that("an aggregate target weights its rows as the program does", {
  fit <- .estimand_fit("poisson", "study")
  sd <- fit$stan_data
  p <- fit$layout$populations$pop[fit$layout$populations$label == "S2"]
  rows <- .target_rows(fit, p)
  k <- which(fit$layout$pop_agd == p)
  expect_identical(nrow(rows$x), length(k) * sd$n_int)
  expect_equal(sum(rows$w), 1)
  expect_equal(rows$x, matrix(sd$X_int[k, , ], ncol = sd$n_cov))
  # newdata rows are centered as the fit centered the covariates.
  nd <- data.frame(x1 = c(0, 1), x2 = c(1, 2))
  rows <- .target_rows(fit, NA, nd)
  expect_equal(rows$x, sweep(as.matrix(nd), 2, sd$cov_center))
  expect_equal(rows$w, c(0.5, 0.5))
})

# The centered covariates of a study population, computed from the data.
.pop_covariates <- function(fit, study) {
  covs <- fit$data$covariates
  ipd <- fit$data$ipd$data
  x <- as.matrix(ipd[ipd$.study == study, covs, drop = FALSE])
  sweep(x, 2, fit$stan_data$cov_center)
}

# beta[g, ] of a fit's draws, draws by covariates.
.slopes_of <- function(fit, g) {
  as.matrix(fit$draws[sprintf("beta[%d,%d]", g,
                              seq_along(fit$data$covariates))])
}

test_that("predict() gives each arm's program mean in each named population", {
  fit <- .estimand_fit("binomial", "study")
  pops <- fit$layout$populations
  mu <- fit$layout$mu
  out <- predict(fit, population = c("S2", "S4"))
  expect_s3_class(out, "mlumr_prediction")
  expect_identical(nrow(out), 2L * nrow(mu))
  expect_identical(out$study, rep(mu$study, 2))
  expect_identical(out$treatment, rep(mu$treatment, 2))
  expect_identical(out$population, rep(c("S2", "S4"), each = nrow(mu)))
  draws <- predict(fit, population = c("S2", "S4"), summary = FALSE)
  expect_identical(names(draws), out$variable)
  for (i in seq_len(nrow(out))) {
    a <- mu$mu[match(out$study[i], mu$study)]
    p <- pops$pop[match(out$population[i], pops$label)]
    expect_identical(draws[[i]], fit$draws[[sprintf("p_pop[%d,%d]", a, p)]])
    expect_equal(out$mean[i], mean(draws[[i]]))
  }
  expect_identical(out$variable[1], "p[S1 (A), S2]")
  link <- predict(fit, population = "S2", type = "link", summary = FALSE)
  expect_equal(unname(as.matrix(link)),
               unname(stats::qlogis(as.matrix(draws[seq_len(nrow(mu))]))),
               tolerance = 1e-10)
  # Selectors: every patient-level study, every study.
  ipd <- predict(fit, population = ".ipd")
  expect_identical(unique(ipd$population), pops$label[pops$type == "ipd"])
  expect_identical(nrow(predict(fit, population = ".all")),
                   nrow(mu) * nrow(pops))
})

test_that("predict() requires a named target when the fit has several", {
  fit <- .estimand_fit("poisson", "study")
  expect_error(predict(fit), "none is the target by default")
  expect_error(predict(fit, population = "both"),
               "names no population of this fit: \"both\"")
  expect_error(predict(fit, population = "S1", study_effect = "mean"),
               "applies to hierarchical intercepts; this fit has intercepts")
  expect_error(predict(fit, population = "S1", seed = 1),
               "`seed` sets the residuals of a new study")
  # newdata needs no population.
  expect_identical(unique(predict(fit, newdata = data.frame(x1 = 0, x2 = 0))
                          $population), "Target")
})

test_that("predict() standardizes intercepts to newdata as a hand computation", {
  for (family in c("binomial", "normal", "negbinomial")) {
    fit <- .estimand_fit(family, "treatment")
    nd <- data.frame(x1 = c(-1, 0.2, 1.5), x2 = c(0.3, -0.4, 0))
    x <- sweep(as.matrix(nd), 2, fit$stan_data$cov_center)
    draws <- predict(fit, newdata = nd, summary = FALSE)
    mu <- fit$layout$mu
    expect_identical(names(draws), sprintf(
      "%s[%s, Target]", get_family_config(family)$predict_prefix, mu$treatment
    ))
    inv <- switch(family, binomial = stats::plogis, normal = identity, exp)
    for (a in mu$mu) {
      eta <- fit$draws[[sprintf("mu[%d]", a)]] +
        .slopes_of(fit, mu$group[a]) %*% t(x)
      expect_equal(draws[[a]], rowMeans(inv(eta)), tolerance = 1e-12)
    }
  }
})

test_that("hierarchical predictions: typical study, observed arms, a new study", {
  fit <- .estimand_fit("binomial", "hierarchical")
  trt <- fit$data$treatments
  x <- .pop_covariates(fit, "S1")
  typical <- predict(fit, population = "S1", summary = FALSE)
  expect_identical(names(typical), sprintf("p[%s, S1]", trt$treatment))
  d <- fit$draws
  a <- d[["mu_0[1]"]] + cbind(0, d[["d_trt[1]"]], d[["d_trt[2]"]])
  for (k in trt$trt) {
    eta <- a[, k] + .slopes_of(fit, 1L) %*% t(x)
    expect_equal(typical[[k]], rowMeans(stats::plogis(eta)), tolerance = 1e-12)
  }
  summ <- predict(fit, population = "S1")
  expect_identical(summ$study_effect, rep("typical", 3))
  expect_true(all(is.na(summ$study)))

  observed <- predict(fit, population = "S1", study_effect = "observed",
                      summary = FALSE)
  expect_identical(ncol(observed), nrow(fit$layout$mu))
  expect_identical(observed[[2]], d[["p_pop[2,1]"]])

  # A new study: mu_0 + d_k + tau * u, with u drawn under the seed and the
  # session's stream left alone.
  set.seed(1)
  before <- .Random.seed
  new <- predict(fit, population = "S1", study_effect = "new", seed = 7,
                 summary = FALSE)
  expect_identical(.Random.seed, before)
  u <- withr::with_seed(7, matrix(stats::rnorm(nrow(d) * 3), nrow(d)))
  shared <- predict(fit, population = "S1", study_effect = "new_shared",
                    seed = 7, summary = FALSE)
  for (k in trt$trt) {
    eta <- a[, k] + d[["tau[1]"]] * u[, k] + .slopes_of(fit, 1L) %*% t(x)
    expect_equal(new[[k]], rowMeans(stats::plogis(eta)), tolerance = 1e-12)
    eta <- a[, k] + d[["tau[1]"]] * u[, 1] + .slopes_of(fit, 1L) %*% t(x)
    expect_equal(shared[[k]], rowMeans(stats::plogis(eta)), tolerance = 1e-12)
  }
  expect_identical(predict(fit, population = "S1", study_effect = "new"),
                   predict(fit, population = "S1", study_effect = "new",
                           seed = 2026))
})

test_that("the mean over studies matches closed forms", {
  # Identity link: the mean over studies is the typical study.
  fit <- .estimand_fit("normal", "hierarchical")
  expect_equal(
    predict(fit, population = c("S1", "S2"), study_effect = "mean",
            summary = FALSE),
    predict(fit, population = c("S1", "S2"), summary = FALSE),
    tolerance = 1e-12, ignore_attr = TRUE
  )
  # Log link: the typical mean times exp(tau^2 / 2).
  fit <- .estimand_fit("poisson", "hierarchical")
  ratio <- predict(fit, population = "S2", study_effect = "mean",
                   summary = FALSE) /
    predict(fit, population = "S2", summary = FALSE)
  for (k in seq_along(ratio)) {
    expect_equal(ratio[[k]], exp(fit$draws[["tau[1]"]]^2 / 2),
                 tolerance = 1e-10)
  }
  # Probit link: E_u[pnorm(e + tau u)] = pnorm(e / sqrt(1 + tau^2)) per row.
  fit <- .estimand_fit("binomial", "hierarchical", link = "probit")
  x <- .pop_covariates(fit, "S3")
  d <- fit$draws
  a <- d[["mu_0[1]"]] + cbind(0, d[["d_trt[1]"]], d[["d_trt[2]"]])
  mean_over <- predict(fit, population = "S3", study_effect = "mean",
                       summary = FALSE)
  for (k in 1:3) {
    eta <- a[, k] + .slopes_of(fit, 1L) %*% t(x)
    expect_equal(mean_over[[k]],
                 rowMeans(stats::pnorm(eta / sqrt(1 + d[["tau[1]"]]^2))),
                 tolerance = 1e-10)
  }
})
