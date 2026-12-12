# DIC, LOO, WAIC, compare_models() and R squared on fits of data with more
# than two treatments or studies. The fits come from the mocked backend with
# draws whose generated quantities are the programs' own (rstan::gqs() in
# helper-several-estimands.R), so the stored pointwise log likelihood is the
# one the program computes from the drawn intercepts and slopes.

# Slope classes that every relaxed fit of `.sim_several()` identifies: C has
# no patient-level study, so it takes the slopes of B.
.criteria_classes <- c(A = "k1", B = "k2", C = "k2")

# A fit of `.sim_strata()`, whose layout has a treatment with three studies
# (B in S3, S4 and S5), a study with arms of two treatments (S5: B and C) and
# arms of two rows (S2 and S6).
.criteria_strata_fit <- function(intercepts = "treatment", family = "binomial",
                                 n_draws = 40L) {
  .estimand_fit(family, intercepts, sim = .sim_strata(family),
                n_draws = n_draws)
}

# The density of each patient's outcome and each aggregate row, computed in
# R from the drawn `mu[a]` and `beta[g,c]` without the generated quantities.
.criteria_hand_log_lik <- function(fit) {
  sd <- fit$stan_data
  dr <- fit$draws
  x <- as.matrix(sd$X_ipd)
  group_of <- function(a) sd$slope_of_mu[a]
  slopes <- function(a, d) {
    vapply(seq_len(ncol(x)), function(c) {
      dr[[sprintf("beta[%d,%d]", group_of(a), c)]][d]
    }, numeric(1))
  }
  n_draws <- nrow(dr)
  aux <- switch(fit$family, normal = dr$sigma,
                negbinomial = 1 / dr[["inv_sqrt_phi[1]"]]^2)
  ipd <- t(vapply(seq_len(n_draws), function(d) {
    a <- sd$mu_ipd
    eta <- vapply(seq_along(a), function(i) {
      dr[[sprintf("mu[%d]", a[i])]][d] + sum(x[i, ] * slopes(a[i], d))
    }, numeric(1))
    switch(fit$family,
           binomial = stats::dbinom(sd$y_ipd, 1, stats::plogis(eta), log = TRUE),
           normal = stats::dnorm(sd$y_ipd, eta, aux[d], log = TRUE),
           poisson = stats::dpois(sd$y_ipd, sd$E_ipd * exp(eta), log = TRUE),
           negbinomial = stats::dnbinom(sd$y_ipd, size = aux[d],
                                        mu = sd$E_ipd * exp(eta), log = TRUE))
  }, numeric(length(sd$y_ipd))))
  agd <- t(vapply(seq_len(n_draws), function(d) {
    vapply(seq_along(sd$mu_agd), function(k) {
      a <- sd$mu_agd[k]
      eta <- dr[[sprintf("mu[%d]", a)]][d] +
        as.vector(sd$X_int[k, , ] %*% slopes(a, d))
      switch(fit$family,
             binomial = stats::dbinom(sd$r_agd[k], sd$n_agd[k],
                                      mean(stats::plogis(eta)), log = TRUE),
             normal = stats::dnorm(sd$y_agd[k], mean(eta), sd$se_agd[k],
                                   log = TRUE),
             poisson = stats::dpois(sd$r_agd[k], sd$E_agd[k] * mean(exp(eta)),
                                    log = TRUE),
             negbinomial = stats::dnbinom(
               sd$r_agd[k],
               size = sd$n_agd_patients[k] * aux[d] *
                 mean(exp(eta))^2 / mean(exp(2 * eta)),
               mu = sd$E_agd[k] * mean(exp(eta)), log = TRUE
             ))
    }, numeric(1))
  }, numeric(length(sd$mu_agd))))
  cbind(ipd, agd)
}

test_that("every unit keeps the total log likelihood of each draw", {
  for (intercepts in c("study", "treatment", "hierarchical")) {
    fit <- .estimand_fit("binomial", intercepts)
    total <- rowSums(extract_log_lik(fit))
    units <- c("observation", "arm", "aggregate",
               if (intercepts == "treatment") "study")
    for (unit in units) {
      u <- .log_lik_units(fit, unit)
      info <- paste(intercepts, unit)
      expect_identical(sort(unlist(u$groups)), seq_len(ncol(u$log_lik)),
                       info = info)
      expect_equal(rowSums(.log_lik_by_unit(fit, unit)), total, info = info)
    }
  }
})

test_that("arm and study units follow the arms and studies of the data", {
  fit <- .criteria_strata_fit("treatment")
  ipd <- fit$data$ipd$data
  agd <- fit$data$agd$data
  n_ipd <- nrow(ipd)
  # Arms from the data's own study and treatment labels.
  arm_key <- paste(agd$.study, agd$.trt)
  expected_arm <- c(as.list(seq_len(n_ipd)),
                    lapply(unique(arm_key), function(k) {
                      n_ipd + which(arm_key == k)
                    }))
  for (intercepts in c("study", "treatment", "hierarchical")) {
    f <- if (intercepts == "treatment") fit else
      .criteria_strata_fit(intercepts)
    expect_identical(.log_lik_units(f, "arm")$groups, expected_arm,
                     info = intercepts)
  }
  # Under treatment intercepts the rows of B in S4 and in S5 share an
  # intercept, but are two arms.
  b_rows <- which(agd$.trt == "B")
  expect_length(unique(fit$stan_data$mu_agd[b_rows]), 1L)
  expect_length(.log_lik_units(fit, "arm")$groups, n_ipd + 5L)
  # Studies, in the order of the studies table, patients included.
  study_of_col <- c(ipd$.study, agd$.study)
  expected_study <- lapply(fit$data$studies$study, function(s) {
    which(study_of_col == s)
  })
  study <- .log_lik_units(fit, "study")$groups
  expect_identical(study, expected_study)
  # S5 holds an arm of B and one of C; S2 and S6 two rows each.
  s5 <- study[[match("S5", fit$data$studies$study)]]
  expect_identical(sort(agd$.trt[s5 - n_ipd]), c("B", "C"))
  expect_length(study[[match("S6", fit$data$studies$study)]], 2L)
  aggregate <- .log_lik_units(fit, "aggregate")$groups
  expect_identical(aggregate[[n_ipd + 1L]], n_ipd + seq_len(nrow(agd)))
})

test_that("calculate_loo and calculate_waic score the grouped matrix", {
  skip_if_not_installed("loo")
  fit <- .criteria_strata_fit("treatment", n_draws = 200L)
  for (unit in c("observation", "arm", "aggregate", "study")) {
    ll <- .log_lik_by_unit(fit, unit)
    expected <- suppressWarnings(
      loo::loo(ll, r_eff = .relative_eff_from_log_lik(ll, .chain_id(fit)))
    )
    expect_identical(suppressWarnings(calculate_loo(fit, unit = unit)),
                     expected, info = unit)
    expect_identical(suppressWarnings(calculate_waic(fit, unit = unit)),
                     suppressWarnings(loo::waic(ll)), info = unit)
  }
  by_study <- suppressWarnings(calculate_loo(fit, unit = "study"))
  expect_identical(nrow(by_study$pointwise), nrow(fit$data$studies))
})

test_that("unit = \"study\" is refused where it predicts from a prior", {
  expect_error(.log_lik_units(.criteria_strata_fit("study"), "study"),
               "intercepts = \"study\" each study's intercepts are informed",
               fixed = TRUE)
  expect_error(calculate_loo(.criteria_strata_fit("hierarchical"),
                             unit = "study"),
               "does not reliably move them back to the between-study",
               fixed = TRUE)
  # A has one study (S1), B three, C two.
  dat <- suppressMessages(combine_data(
    ipd = list(.net_ipd("A", "S1", 30), .net_ipd("B", "S3", 20)),
    agd = list(.net_agd(rbind(.net_agd_frame("B", "S4", 0.1, 0.5),
                              .net_agd_frame("C", "S5", 0.2, 0.4),
                              .net_agd_frame("C", "S6", -0.1, 0.3),
                              .net_agd_frame("B", "S6", 0.3, 0.6))))
  ))
  dat <- do.call(.net_integrate, c(list(dat), .net_distr()))
  single <- .estimand_fit("binomial", "treatment", sim = list(data = dat))
  expect_error(calculate_waic(single, unit = "study"),
               "A has only one study", fixed = TRUE)
})

test_that("a two-treatment fit keeps its units and has no study unit", {
  skip_if_not_installed("loo")
  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  dat <- do.call(.net_integrate, c(list(.net_classic()), .net_distr()))
  fit <- .estimand_draws(suppressWarnings(.several_fit(dat)), 200L)
  expect_false(.is_network_data(fit$data))
  ll <- extract_log_lik(fit)
  expect_identical(.log_lik_by_unit(fit, "observation"), ll)
  r_eff <- .relative_eff_from_log_lik(ll, .chain_id(fit))
  expect_identical(suppressWarnings(calculate_loo(fit)),
                   suppressWarnings(loo::loo(ll, r_eff = r_eff)))
  n_ipd <- length(fit$stan_data$y_ipd)
  expect_identical(.log_lik_units(fit, "arm")$groups,
                   c(as.list(seq_len(n_ipd)),
                     list(n_ipd + seq_along(fit$stan_data$mu_agd))))
  expect_error(calculate_loo(fit, unit = "study"),
               "give each study to combine_data() as its own source",
               fixed = TRUE)
})

test_that("DIC is the mean deviance plus half its variance, per family", {
  for (family in c("binomial", "normal", "poisson", "negbinomial")) {
    modes <- if (family == "binomial") {
      c("study", "treatment", "hierarchical")
    } else {
      "study"
    }
    for (intercepts in modes) {
      fit <- .estimand_fit(family, intercepts, n_draws = 30L)
      hand <- .criteria_hand_log_lik(fit)
      info <- paste(family, intercepts)
      # The oracle reproduces the program's own pointwise terms.
      expect_equal(unname(hand), unname(extract_log_lik(fit)),
                   tolerance = 1e-8, info = info)
      dev <- -2 * rowSums(hand)
      dic <- calculate_dic(fit)
      expect_equal(dic$D_bar, mean(dev), tolerance = 1e-10, info = info)
      expect_equal(dic$pD, stats::var(dev) / 2, tolerance = 1e-8, info = info)
      expect_equal(dic$DIC, mean(dev) + stats::var(dev) / 2,
                   tolerance = 1e-10, info = info)
      expect_identical(dic$n_obs, ncol(hand), info = info)
    }
  }
})

test_that("compare_models ranks fits of one data set of the second shape", {
  skip_if_not_installed("loo")
  sim <- .sim_several("binomial", "treatment")
  spfa <- .estimand_fit("binomial", "treatment", sim = sim, n_draws = 200L)
  relaxed <- .estimand_fit("binomial", "treatment", model = "relaxed",
                           relax = "x1", slope_class = .criteria_classes,
                           sim = sim, n_draws = 200L)
  study <- .estimand_fit("binomial", "study", sim = sim, n_draws = 200L)
  out <- utils::capture.output(
    dic <- compare_models(spfa = spfa, relaxed = relaxed, study = study)
  )
  expect_setequal(dic$Model, c("spfa", "relaxed", "study"))
  for (unit in c("observation", "arm", "aggregate")) {
    utils::capture.output(cmp <- suppressMessages(suppressWarnings(compare_models(
      spfa = spfa, study = study, criterion = "loo", unit = unit
    ))))
    expect_identical(nrow(cmp), 2L, info = unit)
  }
  utils::capture.output(cmp <- suppressMessages(suppressWarnings(compare_models(
    spfa = spfa, relaxed = relaxed, criterion = "waic", unit = "study"
  ))))
  expect_identical(nrow(cmp), 2L)
  # A fit without the study unit is named.
  expect_error(compare_models(spfa = spfa, study = study, criterion = "loo",
                              unit = "study"),
               "cannot use `unit = \"study\"` for study: under intercepts",
               fixed = TRUE)
})

test_that("LOO and WAIC across intercept modes carry a note", {
  skip_if_not_installed("loo")
  sim <- .sim_several("binomial", "treatment")
  trt <- .estimand_fit("binomial", "treatment", sim = sim, n_draws = 100L)
  study <- .estimand_fit("binomial", "study", sim = sim, n_draws = 100L)
  relaxed <- .estimand_fit("binomial", "treatment", model = "relaxed",
                           relax = "x1", slope_class = .criteria_classes,
                           sim = sim, n_draws = 100L)
  note <- "compares different predictions"
  messages_of <- function(...) {
    out <- character(0)
    withCallingHandlers(
      utils::capture.output(suppressWarnings(compare_models(...))),
      message = function(m) {
        out <<- c(out, conditionMessage(m))
        invokeRestart("muffleMessage")
      }
    )
    out
  }
  for (criterion in c("loo", "waic")) {
    got <- messages_of(trt = trt, study = study, criterion = criterion)
    expect_true(any(grepl(note, got, fixed = TRUE)), info = criterion)
    # What is left of a held-out arm's intercept depends on the unit.
    for (unit in c("observation", "arm", "aggregate")) {
      said <- messages_of(trt = trt, study = study, criterion = criterion,
                          unit = unit)
      expect_true(any(grepl(sprintf("Under unit = \"%s\"", unit), said,
                            fixed = TRUE)), info = paste(criterion, unit))
    }
    expect_true(any(grepl("(study, treatment)", got, fixed = TRUE)),
                info = criterion)
    same <- messages_of(trt = trt, relaxed = relaxed, criterion = criterion)
    expect_false(any(grepl(note, same, fixed = TRUE)), info = criterion)
  }
  dic <- messages_of(trt = trt, study = study)
  expect_false(any(grepl(note, dic, fixed = TRUE)))
})

test_that("compare_models keeps the rules of the aggregate likelihoods", {
  sim <- .sim_several("binomial", "treatment")
  plain <- .estimand_fit("binomial", "treatment", sim = sim)
  approx <- .estimand_fit("binomial", "treatment", sim = sim,
                          agd_likelihood = "binomial2")
  moments <- .estimand_fit("binomial", "study", sim = sim,
                           agd_likelihood = "binomial_moments")
  withr::local_options(mlumr.binomial2_scores_noted = TRUE)
  expect_error(compare_models(plain = plain, approx = approx),
               "cannot compare approx, whose aggregate rows are scored",
               fixed = TRUE)
  expect_message(
    utils::capture.output(compare_models(plain = plain, moments = moments)),
    "different observation models (binomial, binomial_moments)",
    fixed = TRUE
  )
})

test_that("compare_models refuses a two-treatment fit beside the second shape", {
  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  dat <- do.call(.net_integrate, c(list(.net_classic()), .net_distr()))
  two <- .estimand_draws(suppressWarnings(.several_fit(dat)), 20L)
  several <- .estimand_fit("binomial", "treatment")
  for (criterion in c("dic", "loo", "waic")) {
    expect_error(
      compare_models(two = two, several = several, criterion = criterion),
      paste0("cannot compare two, fitted to two-treatment data, with ",
             "several, fitted to data with more than two treatments"),
      fixed = TRUE, info = criterion
    )
  }
})

test_that("R squared reads each patient's intercept and slope group", {
  skip_if_not_installed("loo")
  for (family in c("binomial", "normal", "poisson", "negbinomial")) {
    fit <- .estimand_fit(family, "hierarchical", model = "relaxed",
                         relax = "x1", slope_class = .criteria_classes,
                         n_draws = 200L)
    phi <- NULL
    if (family == "negbinomial") {
      phi <- 1 / fit$draws[["inv_sqrt_phi[1]"]]^2
      fit$draws[["phi[1]"]] <- phi
    }
    sd <- fit$stan_data
    x <- as.matrix(sd$X_ipd)
    group <- sd$slope_of_mu[sd$mu_ipd]
    eta <- vapply(seq_along(sd$y_ipd), function(i) {
      b <- as.matrix(fit$draws[, sprintf("beta[%d,%d]", group[i],
                                         seq_len(ncol(x)))])
      fit$draws[[sprintf("mu[%d]", sd$mu_ipd[i])]] + as.vector(b %*% x[i, ])
    }, numeric(nrow(fit$draws)))
    mu <- switch(family, binomial = stats::plogis(eta), normal = eta,
                 sweep(exp(eta), 2L, sd$E_ipd, "*"))
    # The means reproduce the program's own pointwise terms.
    stored <- as.matrix(fit$draws[, .ordered_log_lik_columns(fit$draws,
                                                             "ipd")])
    y <- matrix(sd$y_ipd, nrow(mu), ncol(mu), byrow = TRUE)
    dens <- switch(family,
                   binomial = stats::dbinom(y, 1, mu, log = TRUE),
                   normal = stats::dnorm(y, mu, fit$draws$sigma, log = TRUE),
                   poisson = stats::dpois(y, mu, log = TRUE),
                   negbinomial = stats::dnbinom(y, size = phi, mu = mu,
                                                log = TRUE))
    expect_equal(unname(dens), unname(stored), tolerance = 1e-8, info = family)
    var_res <- switch(family,
                      binomial = rowMeans(mu * (1 - mu)),
                      normal = fit$draws$sigma^2,
                      poisson = rowMeans(mu),
                      negbinomial = rowMeans(mu + mu^2 / phi))
    var_mu <- apply(mu, 1L, stats::var)
    r2 <- suppressMessages(bayes_R2(fit, summary = FALSE))
    expect_equal(r2, var_mu / (var_mu + var_res), tolerance = 1e-10,
                 info = family)
    # Leave-one-out: PSIS means and the seeded Bayesian bootstrap.
    psis <- suppressWarnings(loo::psis(
      -stored, r_eff = .relative_eff_from_log_lik(stored, .chain_id(fit))
    ))
    mu_loo <- suppressWarnings(loo::E_loo(mu, psis,
                                          log_ratios = -stored))$value
    w <- .with_local_seed(2026, matrix(stats::rexp(length(mu)), nrow(mu)))
    w <- w / rowSums(w)
    expect_equal(
      suppressWarnings(suppressMessages(loo_R2(fit, summary = FALSE))),
      .loo_r2_from_weights(sd$y_ipd, mu_loo, w), tolerance = 1e-10,
      info = family
    )
  }
  fit <- .estimand_fit("binomial", "study", n_draws = 20L)
  expect_message(bayes_R2(fit),
                 "R squared uses the patients of every patient-level study")
})

# Real draws. One small fit per intercept mode that has a study unit and one
# without, reused by the criteria below.
.criteria_stan <- local({
  cache <- NULL
  function() {
    if (is.null(cache)) {
      sim <- .sim_several("binomial", "treatment")
      fit_one <- function(...) {
        suppressWarnings(mlumr(sim$data, ..., chains = 2, iter = 600,
                               warmup = 300, seed = 2026, refresh = 0,
                               verbose = FALSE))
      }
      cache <<- list(
        spfa = fit_one(model = "spfa", intercepts = "treatment"),
        relaxed = fit_one(model = "relaxed", relax = "x1",
                          slope_class = .criteria_classes,
                          intercepts = "treatment"),
        study = fit_one(model = "spfa", intercepts = "study")
      )
    }
    cache
  }
})

test_that("DIC of real fits of the second shape", {
  skip_on_cran()
  skip_if_not_installed("rstan")
  fits <- .criteria_stan()
  for (name in names(fits)) {
    dic <- calculate_dic(fits[[name]])
    dev <- -2 * rowSums(extract_log_lik(fits[[name]]))
    expect_equal(dic$DIC, mean(dev) + stats::var(dev) / 2, info = name)
    expect_true(dic$pD > 0, info = name)
  }
})

test_that("LOO and WAIC of real fits of the second shape, by unit", {
  skip_on_cran()
  skip_if_not_installed("rstan")
  skip_if_not_installed("loo")
  fits <- .criteria_stan()
  for (unit in c("observation", "arm", "aggregate", "study")) {
    l <- suppressWarnings(calculate_loo(fits$spfa, unit = unit))
    w <- suppressWarnings(calculate_waic(fits$spfa, unit = unit))
    expect_true(is.finite(l$estimates["elpd_loo", "Estimate"]), info = unit)
    expect_true(is.finite(w$estimates["elpd_waic", "Estimate"]), info = unit)
    expect_equal(sum(l$pointwise[, "elpd_loo"]),
                 l$estimates["elpd_loo", "Estimate"], info = unit)
  }
  expect_error(calculate_loo(fits$study, unit = "study"), "not available")
})

test_that("compare_models ranks real fits of the second shape", {
  skip_on_cran()
  skip_if_not_installed("rstan")
  skip_if_not_installed("loo")
  fits <- .criteria_stan()
  utils::capture.output(dic <- compare_models(spfa = fits$spfa,
                                              relaxed = fits$relaxed,
                                              study = fits$study))
  expect_identical(nrow(dic), 3L)
  utils::capture.output(cmp <- suppressMessages(suppressWarnings(compare_models(
    spfa = fits$spfa, relaxed = fits$relaxed, criterion = "loo",
    unit = "study"
  ))))
  expect_identical(nrow(cmp), 2L)
})

test_that("R squared of real fits of the second shape", {
  skip_on_cran()
  skip_if_not_installed("rstan")
  skip_if_not_installed("loo")
  fit <- .criteria_stan()$spfa
  # The fitted means reproduce the program's pointwise terms.
  fitted <- suppressMessages(.ipd_fitted_means(fit))
  y <- matrix(fitted$y, nrow(fitted$mu), ncol(fitted$mu), byrow = TRUE)
  stored <- as.matrix(fit$draws[, .ordered_log_lik_columns(fit$draws, "ipd")])
  expect_equal(unname(stats::dbinom(y, 1, fitted$mu, log = TRUE)),
               unname(stored), tolerance = 1e-6)
  r2 <- suppressMessages(bayes_R2(fit, summary = FALSE))
  expect_true(all(r2 >= 0 & r2 <= 1))
  lr2 <- suppressWarnings(suppressMessages(loo_R2(fit, summary = FALSE)))
  expect_true(all(lr2 >= -1 & lr2 <= 1))
})

test_that("compare_models() refuses fits whose rows belong to other study arms", {
  skip_if_not_installed("loo")
  # The same outcomes, sizes and row order; only the treatments of the two
  # aggregate studies are swapped, so the arms are numbered alike in both.
  build <- function(g1, g2) {
    dat <- combine_data(
      ipd = list(.net_ipd("A", "P1", 30), .net_ipd("B", "P2", 20, shift = 0.3)),
      agd = list(.net_agd(.net_agd_frame(g1, "G1", 0.2, 0.4, n = 70, r = 25)),
                 .net_agd(.net_agd_frame(g2, "G2", 0.1, 0.5, n = 80, r = 30)))
    )
    d <- .net_distr()
    dat <- .net_integrate(dat, x1 = d$x1, x2 = d$x2)
    env <- new.env()
    local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                          .package = "mlumr")
    .estimand_draws(suppressWarnings(.several_fit(
      dat, model = "spfa", intercepts = "treatment"
    )), 100L)
  }
  kept <- build("A", "B")
  swapped <- build("B", "A")
  expect_identical(kept$layout$arm_agd, swapped$layout$arm_agd)
  expect_identical(kept$stan_data$r_agd, swapped$stan_data$r_agd)
  why <- "the study and treatment of each row"
  expect_error(compare_models(kept = kept, swapped = swapped), why,
               fixed = TRUE)
  for (unit in c("arm", "study")) {
    expect_error(suppressWarnings(compare_models(
      kept = kept, swapped = swapped, criterion = "loo", unit = unit
    )), why, fixed = TRUE)
  }
  # The same data twice compare.
  utils::capture.output(cmp <- compare_models(a = kept, b = kept))
  expect_identical(nrow(cmp), 2L)
})

test_that("compare_models() keeps the study and the treatment of a row apart", {
  skip_if_not_installed("loo")
  # A carriage return is a legal label character. Study "G\rX" given
  # treatment A and study "G" given treatment "X\rA" are different arms
  # with the same outcomes; joined by that character they would read alike.
  build <- function(study, trt) {
    dat <- combine_data(
      ipd = list(.net_ipd("A", "P1", 30),
                 .net_ipd("X\rA", "P2", 20, shift = 0.3)),
      agd = list(.net_agd(.net_agd_frame(trt, study, 0.2, 0.4, n = 70,
                                         r = 25)))
    )
    d <- .net_distr()
    dat <- .net_integrate(dat, x1 = d$x1, x2 = d$x2)
    env <- new.env()
    local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                          .package = "mlumr")
    .estimand_draws(suppressWarnings(.several_fit(
      dat, model = "spfa", intercepts = "study"
    )), 100L)
  }
  one <- build("G\rX", "A")
  other <- build("G", "X\rA")
  expect_identical(one$layout$arm_agd, other$layout$arm_agd)
  expect_identical(one$stan_data$r_agd, other$stan_data$r_agd)
  expect_error(compare_models(one = one, other = other),
               "the study and treatment of each row", fixed = TRUE)
})

# The warnings an expression gives, muffled.
.warnings_of <- function(expr) {
  seen <- character()
  withCallingHandlers(expr, warning = function(w) {
    seen <<- c(seen, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
  seen
}

test_that("PSIS-LOO is refused for rows whose likelihood can be zero", {
  skip_if_not_installed("loo")
  # Binary aggregate rows read by the two-parameter binomial (code 2) or the
  # two-moment model (code 5): a held-out row can have likelihood zero where
  # the posterior without it goes but the full posterior does not, on every
  # unit, and the Pareto k does not show it.
  units <- c("observation", "arm", "aggregate", "study")
  for (agd_likelihood in c("binomial2", "binomial_moments")) {
    sim <- .sim_several("binomial", "treatment")
    fit <- .estimand_fit("binomial", "treatment", sim = sim, n_draws = 100L,
                         agd_likelihood = agd_likelihood)
    code <- .binary_agd_codes[[agd_likelihood]]
    expect_identical(as.integer(fit$stan_data$agd_family), code)
    why <- sprintf("agd_likelihood = \"%s\"", agd_likelihood)
    for (unit in units) {
      err <- expect_error(suppressMessages(calculate_loo(fit, unit = unit)),
                          "cannot compute PSIS-LOO", fixed = TRUE)
      expect_match(conditionMessage(err), why, fixed = TRUE)
      expect_match(conditionMessage(err), "does not flag", fixed = TRUE)
      expect_error(suppressMessages(compare_models(
        a = fit, b = fit, criterion = "loo", unit = unit
      )), "compare_models() cannot compute PSIS-LOO for a", fixed = TRUE)
    }
    # WAIC is kept on the three released units, with a warning every time,
    # and refused on the study unit with its own reason.
    for (unit in units[1:3]) {
      for (time in 1:2) {
        seen <- .warnings_of(suppressMessages(calculate_waic(fit,
                                                             unit = unit)))
        expect_identical(sum(grepl("not an estimate of leave-one-out", seen)),
                         1L)
      }
    }
    err <- expect_error(suppressMessages(calculate_waic(fit, unit = "study")),
                        "WAIC reads the full posterior only", fixed = TRUE)
    expect_match(conditionMessage(err), why, fixed = TRUE)
    expect_false(grepl("importance", conditionMessage(err)))
    expect_error(suppressWarnings(suppressMessages(compare_models(
      a = fit, b = fit, criterion = "waic", unit = "study"
    ))), "WAIC reads the full posterior only", fixed = TRUE)
    seen <- .warnings_of(utils::capture.output(suppressMessages(
      compare_models(a = fit, b = fit, criterion = "waic")
    )))
    expect_identical(sum(grepl("not an estimate of leave-one-out", seen)), 2L)
  }
  # The plain binomial is scored.
  plain <- .estimand_fit("binomial", "treatment", n_draws = 100L)
  expect_s3_class(suppressWarnings(calculate_loo(plain)), "psis_loo")
  seen <- .warnings_of(calculate_waic(plain))
  expect_false(any(grepl("not an estimate of leave-one-out", seen)))
})

# Normal data in two treatments of five studies each, three with patients
# and two with an aggregate mean, all of 30 patients.
.conjugate_data <- function() {
  withr::local_seed(2026)
  rows <- data.frame(study = paste0("S", 1:10),
                     trt = rep(c("A", "B"), each = 5),
                     ipd = rep(c(TRUE, TRUE, TRUE, FALSE, FALSE), 2),
                     shift = c(0, 0.3, -0.2, 0.4, -0.4, 0.1, -0.3, 0.2, -0.1,
                               0.3),
                     stringsAsFactors = FALSE)
  mu <- c(A = 0.2, B = 0.8)
  ipd <- list()
  agd <- list()
  for (s in seq_len(nrow(rows))) {
    st <- rows[s, ]
    n <- 30L
    x1 <- stats::rnorm(n, st$shift)
    y <- stats::rnorm(n, mu[[st$trt]] + 0.5 * x1)
    if (st$ipd) {
      ipd[[length(ipd) + 1L]] <- set_ipd(
        data.frame(trt = st$trt, study = st$study, y = y, x1 = x1),
        "trt", "y", "x1", family = "normal", study = "study"
      )
    } else {
      agd[[length(agd) + 1L]] <- set_agd(
        data.frame(trt = st$trt, study = st$study, n = n, y_mean = mean(y),
                   y_se = stats::sd(y) / sqrt(n), x1_mean = mean(x1),
                   x1_sd = stats::sd(x1)),
        "trt", family = "normal", outcome_n = "n", outcome_mean = "y_mean",
        outcome_se = "y_se", cov_means = "x1_mean", cov_sds = "x1_sd",
        study = "study"
      )
    }
  }
  add_integration(combine_data(ipd = ipd, agd = agd), n_int = 64L,
                  verbose = FALSE,
                  x1 = distr(stats::qnorm, mean = x1_mean, sd = x1_sd))
}

test_that("the study unit of LOO agrees with study deletion in a conjugate normal model", {
  skip_if_not_installed("loo")
  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  fit <- suppressWarnings(.several_fit(.conjugate_data(), model = "spfa",
                                       intercepts = "treatment"))
  sd <- fit$stan_data
  lay <- fit$layout
  # Each row is linear in theta = (mu[1], mu[2], beta) with known noise: the
  # patients' sigma is held at 1 and an aggregate mean has its own SE. The
  # model's own terms: normal_lpdf(y | mu[a] + x' beta, sigma) for a patient,
  # normal_lpdf(y | mu[a] + mean(X_int[k]) beta, se) for an aggregate row.
  n_mu <- max(lay$mu_ipd, lay$mu_agd)
  design <- function(a, x) cbind(outer(a, seq_len(n_mu), "==") + 0, x)
  xbar <- apply(sd$X_int, c(1L, 3L), mean)
  A <- rbind(design(lay$mu_ipd, as.matrix(sd$X_ipd)),
             design(lay$mu_agd, xbar))
  y <- c(sd$y_ipd, sd$y_agd)
  s <- c(rep(1, length(sd$y_ipd)), sd$se_agd)
  prior_sd <- 3
  posterior <- function(keep) {
    prec <- crossprod(A[keep, , drop = FALSE] / s[keep]) +
      diag(1 / prior_sd^2, ncol(A))
    cov <- solve(prec)
    list(mean = drop(cov %*% crossprod(A[keep, , drop = FALSE],
                                       y[keep] / s[keep]^2)), cov = cov)
  }
  # The exact elpd of each study held out: log p(y_j | y_-j). The studies
  # are read from the data, not from the helper the unit uses.
  study <- c(fit$data$ipd$data$.study, fit$data$agd$data$.study)
  exact <- vapply(fit$data$studies$study, function(j) {
    out <- study == j
    p <- posterior(!out)
    m <- drop(A[out, , drop = FALSE] %*% p$mean)
    v <- A[out, , drop = FALSE] %*% p$cov %*% t(A[out, , drop = FALSE]) +
      diag(s[out]^2, sum(out))
    r <- chol(v)
    z <- backsolve(r, y[out] - m, transpose = TRUE)
    -0.5 * sum(z^2) - sum(log(diag(r))) - 0.5 * sum(out) * log(2 * pi)
  }, numeric(1))
  # Draws from the exact full posterior, and the model's terms on them.
  withr::local_seed(2026)
  full <- posterior(rep(TRUE, length(y)))
  n_draws <- 8000L
  theta <- matrix(stats::rnorm(n_draws * ncol(A)), n_draws) %*%
    chol(full$cov)
  theta <- sweep(theta, 2L, full$mean, "+")
  fitted <- theta %*% t(A)
  log_lik <- stats::dnorm(matrix(y, n_draws, length(y), byrow = TRUE),
                          fitted, matrix(s, n_draws, length(y), byrow = TRUE),
                          log = TRUE)
  n_ipd <- length(sd$y_ipd)
  colnames(log_lik) <- c(sprintf("log_lik_ipd[%d]", seq_len(n_ipd)),
                         sprintf("log_lik_agd[%d]", seq_along(sd$y_agd)))
  fit$draws <- as.data.frame(log_lik, check.names = FALSE)
  fit$sampling_args$chains <- 1L
  res <- calculate_loo(fit, unit = "study")
  expect_lt(max(res$diagnostics$pareto_k), 0.5)
  pointwise <- res$pointwise[, "elpd_loo"]
  mcse <- res$pointwise[, "mcse_elpd_loo"]
  # Within four Monte Carlo standard errors of the exact value, study by
  # study.
  expect_true(all(abs(pointwise - exact) < 4 * mcse + 1e-3))
  expect_lt(abs(sum(pointwise) - sum(exact)), 4 * sqrt(sum(mcse^2)))
})

test_that("loo_R2() does not need the residual SD or the dispersion", {
  skip_if_not_installed("loo")
  # loo_R2() reads the fitted means and the patients' pointwise terms only;
  # bayes_R2() also reads `sigma` or `phi`.
  for (family in c("normal", "negbinomial")) {
    fit <- .estimand_fit(family, "study", n_draws = 50L)
    aux <- if (family == "normal") "sigma" else "phi[1]"
    fit$draws[[aux]] <- NULL
    r2 <- suppressWarnings(suppressMessages(loo_R2(fit, summary = FALSE)))
    expect_length(r2, 50L)
    expect_true(all(r2 >= -1 & r2 <= 1))
    expect_error(suppressMessages(bayes_R2(fit)), aux, fixed = TRUE)
  }
})
