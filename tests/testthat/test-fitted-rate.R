# fitted_rate(): the events a count fit expects in each observed arm over
# the arm's own person-time. Fits come from the mocked backend, with
# parameter draws at random and the program's generated quantities computed
# from them by rstan::gqs() (helper-several-estimands.R), so the reader is
# checked draw by draw against the program where it reports the same
# quantity, and against a computation written out here where it does not.

# The reference: expected events of the rows of one arm (found by their study
# and treatment labels in the data, not through the layout), over their
# person-time, from the stored draws, the Stan data and the integration
# points. `mu(a)` and `beta(g)` read a fit's intercepts and slopes.
.fr_reference <- function(fit, study, trt, mu, beta) {
  sd <- fit$stan_data
  n_cov <- sd$n_cov
  expected <- 0
  pt <- 0
  ipd <- fit$data$ipd$data
  if (!is.null(ipd)) {
    i <- which(ipd$.study == study & ipd$.trt == trt)
    x <- matrix(as.numeric(sd$X_ipd), ncol = n_cov)
    timed <- length(sd$follow_up_ipd) > 0L
    for (ii in i) {
      a <- sd$mu_ipd[[ii]]
      eta <- mu(a) + as.vector(beta(sd$slope_of_mu[[a]]) %*% x[ii, ])
      if (timed) {
        t <- sd$follow_up_ipd[[ii]]
        expected <- expected + (1 - exp(-t * exp(eta)))
        pt <- pt + t
      } else {
        expected <- expected + sd$E_ipd[[ii]] * exp(eta)
        pt <- pt + sd$E_ipd[[ii]]
      }
    }
  }
  agd <- fit$data$agd$data
  if (!is.null(agd)) {
    counts <- as.integer(sd$agd_family) %in% 3:4
    for (k in which(agd$.study == study & agd$.trt == trt)) {
      a <- sd$mu_agd[[k]]
      x <- matrix(sd$X_int[k, , ], ncol = n_cov)
      w <- if (isTRUE(sd$weighted == 1L) && sd$stratified[[k]] == 1L) {
        sd$c_int[k, ] / sum(sd$c_int[k, ])
      } else {
        rep(1 / sd$n_int, sd$n_int)
      }
      eta <- mu(a) + beta(sd$slope_of_mu[[a]]) %*% t(x)
      if (counts) {
        expected <- expected + sd$E_agd[[k]] * as.vector(exp(eta) %*% w)
        pt <- pt + sd$E_agd[[k]]
      } else {
        n <- sd$n_agd[[k]]
        t <- sd$follow_up_agd[[k]]
        expected <- expected + n * as.vector((1 - exp(-t * exp(eta))) %*% w)
        pt <- pt + n * t
      }
    }
  }
  expected / pt
}

# Readers of the draws of a fit of the second shape.
.fr_network_coef <- function(fit) {
  list(mu = function(a) fit$draws[[sprintf("mu[%d]", a)]],
       beta = function(g) {
         as.matrix(fit$draws[sprintf("beta[%d,%d]", g,
                                     seq_len(fit$stan_data$n_cov))])
       })
}

# A two-treatment fit whose draws hang together: the draws of
# .estimand_draws() under the names two-treatment fits store (`mu_index`,
# `mu_comparator`, `beta` or `beta_index` and `beta_comparator`). The
# program's `rate_pop[a,p]` columns are kept under that name.
.fr_classic_fit <- function(dat, model = "spfa", ...) {
  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  fit <- suppressWarnings(suppressMessages(
    .several_fit(dat, model = model, ...)
  ))
  fit <- .estimand_draws(fit)
  d <- fit$draws
  n_cov <- fit$stan_data$n_cov
  d$mu_index <- d[["mu[1]"]]
  d$mu_comparator <- d[["mu[2]"]]
  for (c in seq_len(n_cov)) {
    if (model == "relaxed") {
      d[[sprintf("beta_index[%d]", c)]] <- d[[sprintf("beta[1,%d]", c)]]
      d[[sprintf("beta_comparator[%d]", c)]] <- d[[sprintf("beta[2,%d]", c)]]
    } else {
      d[[sprintf("beta[%d]", c)]] <- d[[sprintf("beta[1,%d]", c)]]
    }
  }
  drop <- grepl("^mu\\[|^beta\\[[0-9]+,", names(d))
  fit$draws <- d[!drop]
  fit
}

.fr_classic_coef <- function(fit) {
  list(mu = function(a) fit$draws[[c("mu_index", "mu_comparator")[[a]]]],
       beta = function(g) {
         n_cov <- fit$stan_data$n_cov
         cols <- if (identical(fit$model, "relaxed")) {
           sprintf("beta_%s[%d]", c("index", "comparator")[[g]],
                   seq_len(n_cov))
         } else {
           sprintf("beta[%d]", seq_len(n_cov))
         }
         as.matrix(fit$draws[cols])
       })
}

# Binary patients with follow-up (S1 of A, S3 of C) beside Poisson rows: S2
# holds two rows of B, 100 patients each, exposures 50 and 400; S4 one row
# of C.
.fr_binary_poisson_network <- function(...) {
  withr::local_seed(2026)
  ipd <- lapply(list(c("A", "S1", 0), c("C", "S3", 0.2)), function(s) {
    x1 <- round(stats::rnorm(80, as.numeric(s[[3L]])), 2)
    fu <- round(stats::runif(80, 1, 3), 2)
    y <- stats::rbinom(80, 1, 1 - exp(-fu * exp(-1 + 0.4 * x1)))
    set_ipd(data.frame(trt = s[[1L]], study = s[[2L]], y = y, x1 = x1,
                       fu = fu),
            "trt", "y", "x1", family = "binomial", follow_up = "fu",
            study = "study")
  })
  agd <- set_agd(data.frame(trt = c("B", "B", "C"),
                            study = c("S2", "S2", "S4"),
                            n = c(100, 100, 150), r = c(9, 60, 40),
                            E = c(50, 400, 300),
                            x1_mean = c(-0.2, 0.3, 0.1), x1_sd = 1),
                 "trt", family = "poisson", outcome_r = "r", outcome_E = "E",
                 outcome_n = "n", cov_means = "x1_mean", cov_sds = "x1_sd",
                 study = "study", ...)
  add_integration(combine_data(ipd, agd), n_int = 32L, verbose = FALSE,
                  x1 = distr(stats::qnorm, mean = x1_mean, sd = x1_sd))
}

.fr_col <- function(study, trt) sprintf("fitted_rate[%s (%s)]", study, trt)

# ---- against the program ----------------------------------------------------

test_that("an aggregate arm that is its study is the program's rate", {
  for (intercepts in c("study", "treatment", "hierarchical")) {
    for (family in c("poisson", "negbinomial")) {
      info <- paste(intercepts, family)
      fit <- .estimand_fit(family, intercepts)
      d <- fitted_rate(fit, summary = FALSE)
      lay <- fit$layout
      coef <- .fr_network_coef(fit)
      arms <- fit$data$arms
      expect_identical(names(d), .fr_col(arms$study, arms$treatment),
                       info = info)
      for (j in seq_len(nrow(arms))) {
        s <- arms$study[[j]]
        trt <- arms$treatment[[j]]
        col <- .fr_col(s, trt)
        expect_equal(d[[col]], .fr_reference(fit, s, trt, coef$mu, coef$beta),
                     tolerance = 1e-12, info = paste(info, s))
        if (arms$type[[j]] != "agd") next
        # One row, its own population: the program's rate of the arm's own
        # intercept, which under hierarchical intercepts is its own study
        # effect, in the arm's own population.
        pop <- lay$populations$pop[lay$populations$label == s]
        a <- lay$mu_agd[fit$data$agd$data$.study == s][[1L]]
        expect_equal(d[[col]], fit$draws[[sprintf("rate_pop[%d,%d]", a, pop)]],
                     tolerance = 1e-12, info = paste(info, s))
      }
    }
  }
})

test_that("the hierarchical reader takes the arm's own study effect", {
  fit <- .estimand_fit("poisson", "hierarchical")
  d <- fitted_rate(fit, summary = FALSE)
  lay <- fit$layout
  s <- "S2"
  pop <- lay$populations$pop[lay$populations$label == s]
  a <- lay$mu_agd[fit$data$agd$data$.study == s][[1L]]
  own <- fit$draws[[sprintf("rate_pop[%d,%d]", a, pop)]]
  expect_equal(d[[.fr_col(s, "A")]], own, tolerance = 1e-12)
  # Not the typical study of its treatment, mu_0 for A.
  typical <- fit
  typical$draws[[sprintf("mu[%d]", a)]] <- fit$draws[["mu_0[1]"]]
  expect_false(isTRUE(all.equal(
    fitted_rate(typical, summary = FALSE)[[.fr_col(s, "A")]], own
  )))
})

test_that("a patient arm weighs its patients by their exposures", {
  fit <- .estimand_fit("poisson", "study")
  d <- fitted_rate(fit, summary = FALSE)
  sd <- fit$stan_data
  i <- which(fit$data$ipd$data$.study == "S1")
  a <- sd$mu_ipd[[i[[1L]]]]
  x <- matrix(as.numeric(sd$X_ipd), ncol = sd$n_cov)[i, , drop = FALSE]
  coef <- .fr_network_coef(fit)
  rate_i <- exp(coef$mu(a) + coef$beta(1L) %*% t(x))
  E <- as.numeric(sd$E_ipd[i])
  expect_equal(d[[.fr_col("S1", "A")]], as.vector(rate_i %*% E) / sum(E),
               tolerance = 1e-12)
  # The exposures differ, so the program's population rate, the mean over
  # the patients, is another number.
  expect_gt(stats::sd(E), 0.1)
  pop <- fit$layout$pop_ipd[[i[[1L]]]]
  expect_false(isTRUE(all.equal(d[[.fr_col("S1", "A")]],
                                fit$draws[[sprintf("rate_pop[%d,%d]", a,
                                                   pop)]])))
})

test_that("the fitted rate does not move with rate_row_weights", {
  fits <- lapply(c(patients = "patients", exposure = "exposure"), function(w) {
    .estimand_fit("poisson", "study",
                  sim = .sim_strata("poisson", outcome_n = TRUE,
                                    weights = w))
  })
  expect_false(identical(fits$patients$stan_data$agd_target_weight,
                         fits$exposure$stan_data$agd_target_weight))
  # The same parameter draws under both declarations.
  expect_identical(fits$patients$draws[["mu[3]"]],
                   fits$exposure$draws[["mu[3]"]])
  got <- lapply(fits, fitted_rate, summary = FALSE)
  expect_identical(got$patients, got$exposure)
  expect_identical(fitted_rate(fits$patients), fitted_rate(fits$exposure))
  # S2 holds the two rows of one arm of A (60 and 180 patients, exposures
  # 50 and 260): the program's rate of the population is the fitted rate
  # under "exposure", and another number under "patients".
  for (w in names(fits)) {
    fit <- fits[[w]]
    lay <- fit$layout
    pop <- lay$populations$pop[lay$populations$label == "S2"]
    a <- unique(lay$mu_agd[lay$pop_agd == pop])
    program <- fit$draws[[sprintf("rate_pop[%d,%d]", a, pop)]]
    same <- isTRUE(all.equal(got[[w]][[.fr_col("S2", "A")]], program,
                             tolerance = 1e-12))
    expect_identical(same, w == "exposure", info = w)
  }
})

test_that("arms are read one by one, not by population", {
  fit <- .estimand_fit("poisson", "study",
                       sim = .sim_strata("poisson", outcome_n = TRUE))
  d <- fitted_rate(fit, summary = FALSE)
  coef <- .fr_network_coef(fit)
  # S5 is one population of an arm of B and an arm of C; S6 two rows of C.
  for (arm in list(c("S5", "B"), c("S5", "C"), c("S6", "C"), c("S2", "A"))) {
    expect_equal(d[[.fr_col(arm[[1L]], arm[[2L]])]],
                 .fr_reference(fit, arm[[1L]], arm[[2L]], coef$mu, coef$beta),
                 tolerance = 1e-12, info = paste(arm, collapse = " "))
  }
  expect_false(isTRUE(all.equal(d[[.fr_col("S5", "B")]],
                                d[[.fr_col("S5", "C")]])))
})

test_that("a row given as strata weighs its points by their counts", {
  fit <- .estimand_fit("poisson", "study",
                       sim = .sim_strata("poisson", strata = TRUE,
                                         weights = "exposure"))
  expect_identical(as.integer(fit$stan_data$weighted), 1L)
  d <- fitted_rate(fit, summary = FALSE)
  coef <- .fr_network_coef(fit)
  for (arm in list(c("S2", "A"), c("S6", "C"))) {
    expect_equal(d[[.fr_col(arm[[1L]], arm[[2L]])]],
                 .fr_reference(fit, arm[[1L]], arm[[2L]], coef$mu, coef$beta),
                 tolerance = 1e-12, info = arm[[1L]])
  }
  # S2 is one arm weighted by exposure: the program's rate, whose rows read
  # their strata.
  lay <- fit$layout
  pop <- lay$populations$pop[lay$populations$label == "S2"]
  a <- unique(lay$mu_agd[lay$pop_agd == pop])
  expect_equal(d[[.fr_col("S2", "A")]],
               fit$draws[[sprintf("rate_pop[%d,%d]", a, pop)]],
               tolerance = 1e-12)
})

test_that("two-treatment count fits are read under their own names", {
  frames <- .sim_exponential(n_ipd = 40L, n_agd = 60L)
  for (model in c("spfa", "relaxed")) {
    for (family in c("poisson", "negbinomial")) {
      info <- paste(model, family)
      fit <- .fr_classic_fit(.mixed_data(family, family, frames), model)
      expect_false(.is_network_data(fit$data))
      d <- fitted_rate(fit, summary = FALSE)
      coef <- .fr_classic_coef(fit)
      arms <- mlumr:::.layout_rows(fit$data)$arms
      expect_identical(names(d), .fr_col(arms$study, arms$treatment),
                       info = info)
      for (j in seq_len(nrow(arms))) {
        expect_equal(d[[j]], .fr_reference(fit, arms$study[[j]],
                                           arms$treatment[[j]], coef$mu,
                                           coef$beta),
                     tolerance = 1e-12, info = paste(info, j))
      }
      # Every patient here has the same exposure, and the comparator is one
      # row: each arm is the program's rate of its own population.
      expect_equal(d[[1L]], fit$draws[["rate_pop[1,1]"]], tolerance = 1e-12,
                   info = info)
      expect_equal(d[[2L]], fit$draws[["rate_pop[2,2]"]], tolerance = 1e-12,
                   info = info)
    }
  }
})

test_that("binary rows with follow-up beside counts expect their events", {
  frames <- .sim_exponential(n_ipd = 40L, n_agd = 60L)
  fit <- .fr_classic_fit(.mixed_data("poisson", "binomial", frames))
  sd <- fit$stan_data
  expect_true(as.integer(sd$agd_family) %in% c(1L, 2L, 5L, 6L))
  d <- fitted_rate(fit, summary = FALSE)
  coef <- .fr_classic_coef(fit)
  # The row's patients with the event, n mean(1 - exp(-t rate)), over its
  # planned person-time n t.
  eta <- coef$mu(2L) + coef$beta(1L) %*% t(matrix(sd$X_int[1L, , ],
                                                  ncol = sd$n_cov))
  t <- sd$follow_up_agd[[1L]]
  expect_equal(d[[2L]], rowMeans(1 - exp(-t * exp(eta))) / t,
               tolerance = 1e-12)
  # Not the mean rate, which the program's population estimand reports.
  expect_false(isTRUE(all.equal(d[[2L]], fit$draws[["rate_pop[2,2]"]])))
  tab <- fitted_rate(fit)
  expect_identical(tab$events[[2L]], as.numeric(frames$agd$r))
  expect_identical(tab$person_time[[2L]], as.numeric(frames$agd$n *
                                                       frames$agd$fu))
})

test_that("binary patients with follow-up beside counts expect their events", {
  for (weights in c("patients", "exposure")) {
    dat <- .fr_binary_poisson_network(rate_row_weights = weights)
    fit <- .estimand_fit(intercepts = "hierarchical", sim = list(data = dat))
    expect_match(fit$model_name, "^mlumr_binary")
    d <- fitted_rate(fit, summary = FALSE)
    coef <- .fr_network_coef(fit)
    for (arm in list(c("S1", "A"), c("S3", "C"), c("S2", "B"), c("S4", "C"))) {
      expect_equal(d[[.fr_col(arm[[1L]], arm[[2L]])]],
                   .fr_reference(fit, arm[[1L]], arm[[2L]], coef$mu,
                                 coef$beta),
                   tolerance = 1e-12, info = paste(weights, arm[[1L]]))
    }
    # The Poisson row of S4 is its study: the binary program's rate.
    lay <- fit$layout
    pop <- lay$populations$pop[lay$populations$label == "S4"]
    a <- lay$mu_agd[fit$data$agd$data$.study == "S4"]
    expect_equal(d[[.fr_col("S4", "C")]],
                 fit$draws[[sprintf("rate_pop[%d,%d]", a, pop)]],
                 tolerance = 1e-12, info = weights)
    tab <- fitted_rate(fit)
    s1 <- fit$data$ipd$data$.study == "S1"
    expect_identical(tab$person_time[[1L]],
                     sum(as.numeric(fit$stan_data$follow_up_ipd[s1])))
    if (weights == "patients") first <- d else expect_identical(d, first)
  }
})

test_that("an arm with a subgroup table is read through its fitted rows", {
  withr::local_seed(2026)
  ipd <- set_ipd(data.frame(trt = "A", y = stats::rpois(60, 1),
                            x1 = stats::rnorm(60),
                            E = stats::runif(60, 0.5, 2)),
                 "trt", "y", "x1", family = "poisson", exposure = "E")
  rows <- data.frame(trt = "B", sub = c(NA, "x1 < 0", "x1 >= 0"),
                     n = c(200, 90, 110), r = c(150, 50, 100),
                     E = c(300, 140, 160), x1_mean = c(0.1, NA, NA),
                     x1_sd = c(1, NA, NA))
  agd <- set_agd(rows, "trt", family = "poisson", outcome_n = "n",
                 outcome_r = "r", outcome_E = "E", cov_means = "x1_mean",
                 cov_sds = "x1_sd", subgroup = "sub")
  dat <- add_integration(combine_data(ipd, agd), n_int = 32, verbose = FALSE,
                         x1 = distr(stats::qnorm, mean = x1_mean, sd = x1_sd))
  fit <- .fr_classic_fit(dat)
  # The two rows of the table are fitted; the overall row is not.
  expect_identical(as.integer(fit$stan_data$n_agd_rows), 2L)
  tab <- fitted_rate(fit)
  expect_identical(tab$events[[2L]], 150)
  expect_identical(tab$person_time[[2L]], 300)
  coef <- .fr_classic_coef(fit)
  expect_equal(fitted_rate(fit, summary = FALSE)[[2L]],
               .fr_reference(fit, fit$data$agd$data$.study[[1L]], "B",
                             coef$mu, coef$beta),
               tolerance = 1e-12)
})

# ---- the table ---------------------------------------------------------------

test_that("the table holds the observed arm beside its fitted rate", {
  fit <- .estimand_fit("poisson", "study",
                       sim = .sim_strata("poisson", outcome_n = TRUE))
  tab <- fitted_rate(fit, probs = c(0.1, 0.9))
  d <- fitted_rate(fit, summary = FALSE)
  expect_s3_class(tab, "mlumr_fitted_rate")
  expect_identical(names(tab), c("variable", "study", "treatment", "type",
                                 "events", "person_time", "crude_rate",
                                 "mean", "sd", "q10", "q90", "ratio"))
  expect_identical(tab$variable, names(d))
  agd <- fit$data$agd$data
  ipd <- fit$data$ipd$data
  for (j in seq_len(nrow(tab))) {
    s <- tab$study[[j]]
    trt <- tab$treatment[[j]]
    k <- agd$.study == s & agd$.trt == trt
    i <- ipd$.study == s & ipd$.trt == trt
    events <- sum(agd$.r[k]) + sum(ipd$.outcome[i])
    pt <- sum(agd$.E[k]) + sum(ipd$.exposure[i])
    expect_equal(tab$events[[j]], events, info = s)
    expect_equal(tab$person_time[[j]], pt, tolerance = 1e-14, info = s)
    expect_equal(tab$crude_rate[[j]], events / pt, tolerance = 1e-14,
                 info = s)
  }
  expect_equal(tab$mean, unname(colMeans(d)), tolerance = 1e-14)
  expect_equal(tab$q90, unname(apply(d, 2L, stats::quantile, 0.9)),
               tolerance = 1e-14)
  expect_equal(tab$ratio, tab$mean / tab$crude_rate, tolerance = 1e-14)
  # Person-time is the likelihood's, whatever the rows' target weights.
  rows <- agd$.study == "S2"
  expect_identical(mlumr:::.rate_row_exposure(agd[rows, ]),
                   as.numeric(fit$stan_data$E_agd[rows]))
  # An arm without an event has no ratio.
  none <- fit
  none$stan_data$r_agd[agd$.study == "S4"] <- 0L
  got <- fitted_rate(none)
  expect_identical(got$ratio[got$study == "S4"], NA_real_)
  expect_identical(got$crude_rate[got$study == "S4"], 0)
  expect_output(print(tab), "Not a population estimand", fixed = TRUE)
})

test_that("an imputed fit mixes the draws of its imputations", {
  fits <- lapply(1:2, function(k) {
    fit <- .estimand_fit("poisson", "study")
    .estimand_draws(fit, seed = 2026 + k)
  })
  mi <- structure(list(fits = fits), class = "mlumr_mi_fit")
  d <- fitted_rate(mi, summary = FALSE)
  each <- lapply(fits, fitted_rate, summary = FALSE)
  expect_equal(as.data.frame(d), rbind(each[[1L]], each[[2L]]),
               ignore_attr = TRUE)
  expect_identical(attr(d, "imputation"), rep(1:2, each = 20L))
  tab <- fitted_rate(mi)
  expect_equal(tab$mean, unname(colMeans(d)), tolerance = 1e-14)
  expect_true(all(c("between_var", "between_share") %in% names(tab)))
  expect_equal(tab$ratio, tab$mean / tab$crude_rate, tolerance = 1e-14)
  # Imputations that disagree on the observed arms are not mixed.
  fits[[2L]]$stan_data$r_agd[1L] <- fits[[2L]]$stan_data$r_agd[1L] + 1L
  mi$fits <- fits
  expect_error(fitted_rate(mi), "different events or person-time",
               fixed = TRUE)
})

# ---- refusals ----------------------------------------------------------------

test_that("fits without a rate over person-time are refused by name", {
  lead <- paste0("fitted_rate() reads fits of counts over person-time ",
                 "(family = \"poisson\" or \"negbinomial\", or binary data ",
                 "with `follow_up` fitted beside counts). ")
  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  normal <- suppressWarnings(.several_fit(.sim_several("normal")$data,
                                          model = "spfa"))
  expect_error(fitted_rate(normal),
               paste0(lead, "This fit is family = \"normal\": a continuous ",
                      "outcome has a mean, not events over person-time."),
               fixed = TRUE)
  binary <- suppressWarnings(.several_fit(.sim_several("binomial")$data,
                                          model = "spfa"))
  expect_error(fitted_rate(binary),
               paste0(lead, "This fit is family = \"binomial\": binary ",
                      "outcomes without follow-up times have probabilities, ",
                      "not rates"), fixed = TRUE)
  survival <- structure(list(family = "survival"), class = "mlumr_fit")
  expect_error(fitted_rate(survival),
               paste0(lead, "This fit is family = \"survival\": a ",
                      "time-to-event fit has a hazard that changes over ",
                      "time"), fixed = TRUE)
  expect_error(fitted_rate(list()), "`object` must be an mlumr_fit object.",
               fixed = TRUE)
  fit <- .estimand_fit("poisson", "study")
  expect_error(fitted_rate(fit, population = "S2"),
               "Unused argument of fitted_rate(): `population`.",
               fixed = TRUE)
})
