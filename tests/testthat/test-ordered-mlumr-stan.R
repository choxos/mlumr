# One short sampled ordered fit per link: the pointwise log likelihood the
# program stores for each patient and each aggregate row equals R/ordered.R's
# on the same draws, which is what the observation, arm and aggregate units
# of calculate_loo() and calculate_waic() sum.

.om_stan_fit <- function(link) {
  suppressMessages(suppressWarnings(mlumr(
    .om_data(), model = "spfa", link = link, cutpoints = "treatment",
    chains = 2, iter = 300, warmup = 150, seed = 2026, refresh = 0,
    verbose = FALSE
  )))
}

# R/ordered.R's log likelihood of every patient and row, draw by draw.
.om_r_log_lik <- function(fit) {
  sd <- fit$stan_data
  d <- fit$draws
  link <- fit$link
  n_gap <- sd$n_cat - 2L
  set_of_mu <- if (sd$cut_per_treatment == 1L) sd$trt_of_mu else
    rep(1L, sd$n_mu)
  counts <- ifelse(sd$reported == 1L, sd$r_agd, NA)
  t(vapply(seq_len(nrow(d)), function(s) {
    draw <- d[s, ]
    mu <- vapply(seq_len(sd$n_mu), function(a) draw[[sprintf("mu[%d]", a)]],
                 numeric(1))
    beta <- vapply(seq_len(sd$n_cov),
                   function(j) draw[[sprintf("beta[1,%d]", j)]], numeric(1))
    gap <- function(t) {
      vapply(seq_len(n_gap),
             function(g) draw[[sprintf("cut_gap[%d,%d]", t, g)]], numeric(1))
    }
    ipd <- vapply(seq_len(sd$n_ipd), function(i) {
      a <- sd$mu_ipd[i]
      .ordered_patient_loglik(sd$y_ipd[i], mu[a] + sum(sd$X_ipd[i, ] * beta),
                              gap(set_of_mu[a]), link)
    }, numeric(1))
    agd <- vapply(seq_len(sd$n_agd_rows), function(k) {
      a <- sd$mu_agd[k]
      x <- matrix(sd$X_int[k, , ], sd$n_int)
      .ordered_row_loglik(counts[k, ], mu[a] + drop(x %*% beta),
                          gap(set_of_mu[a]), link)
    }, numeric(1))
    c(ipd, agd)
  }, numeric(sd$n_ipd + sd$n_agd_rows)))
}

test_that("a sampled ordered fit scores each patient and row as R/ordered.R", {
  skip_on_cran()
  skip_if_not_installed("loo")
  for (link in c("logit", "probit", "cloglog")) {
    fit <- .om_stan_fit(link)
    expect_s3_class(fit, "mlumr_fit")
    expect_identical(fit$family, "ordered")
    stored <- .log_lik_by_unit(fit, "observation")
    expect_true(all(is.finite(stored)), label = link)
    expect_equal(unname(stored), .om_r_log_lik(fit), tolerance = 1e-8,
                 label = link)
    for (unit in c("observation", "arm", "aggregate")) {
      loo_fit <- suppressWarnings(calculate_loo(fit, unit = unit))
      expect_true(is.finite(loo_fit$estimates["elpd_loo", "Estimate"]),
                  label = paste(link, unit))
      waic_fit <- suppressWarnings(calculate_waic(fit, unit = unit))
      expect_true(is.finite(waic_fit$estimates["elpd_waic", "Estimate"]),
                  label = paste(link, unit))
    }
    expect_output(print(fit), "Cut points")
    # The resolution check's two identities at every stored draw: the log
    # density moves at finer points by the change of the aggregate terms
    # alone, and the patients' terms do not move.
    fine <- .resolution_fine_data(fit, 2L * fit$data$n_int)
    engine <- .resolution_stan_engine(fit)
    at <- engine$evaluate(fine$stan_data)
    lr <- at$lp - engine$lp_fitted
    cols <- function(pattern) grep(pattern, colnames(at$gq), value = TRUE)
    agd <- cols("^log_lik_agd\\[")
    ipd <- cols("^log_lik_ipd\\[")
    stored <- as.matrix(fit$draws)
    expect_equal(lr, rowSums(at$gq[, agd]) - rowSums(stored[, agd]),
                 tolerance = 1e-8, label = paste(link, "aggregate change"))
    expect_equal(unname(at$gq[, ipd]), unname(stored[, ipd]),
                 tolerance = 1e-10, label = paste(link, "patients"))
    expect_true(isTRUE(.resolution_check_ratio(fit, at$gq, lr)))
    # The readers on the sampled draws: each study population's categories
    # are the program's, sum to one, and give the binary contrasts per cut.
    p <- predict(fit, population = "S1", summary = FALSE)
    expect_true(all(as.matrix(p) >= 0))
    m <- as.matrix(p[sprintf("p[S1 (A), S1, %s]", .om_cats)])
    expect_equal(rowSums(m), rep(1, nrow(m)), tolerance = 1e-12)
    pop <- match("S1", fit$layout$populations$label)
    a <- match("S1", fit$layout$mu$study)
    cols <- sprintf("log_mass_pop[%d,%d,%d]", a, pop, 1:4)
    expect_equal(unname(m), exp(unname(as.matrix(fit$draws[cols]))),
                 tolerance = 1e-12)
    me <- marginal_effects(fit, population = "S1", pool = "treatment",
                           weights = "n")
    expect_true(all(is.finite(me$mean)), label = link)
    ce <- conditional_effects(fit, newdata = data.frame(x = 0),
                              pool = "treatment", weights = "n")
    expect_true(all(is.finite(ce$mean)), label = link)
    r <- posterior_ranks(fit, lower_better = TRUE, population = "S1",
                         weights = "n", cut = "moderate", effect = "lor")
    expect_true(all(is.finite(r$mean)), label = link)
    # The resolution check reads its watched estimands with the readers.
    if (link == "logit") {
      res <- suppressMessages(suppressWarnings(check_resolution(fit)))
      expect_s3_class(res, "mlumr_resolution")
      est <- res$estimands
      effects <- est$estimand[est$source == "marginal_effects"]
      expect_true(all(c("LOR", "RD", "RR", "RD_CATEGORY") %in%
                        unique(sub(",.*$", "", effects))))
      expect_true(any(est$source == "predict"))
      expect_true(all(c("at least mild", "severe") %in%
                        unlist(strsplit(est$estimand, ", "))))
    }
  }
})

test_that("a sampled ordered fit runs matching, refits, studies and the sweep", {
  skip_on_cran()
  skip_if_not_installed("loo")
  fit <- suppressMessages(suppressWarnings(mlumr(
    .om_data(), model = "spfa", intercepts = "hierarchical",
    prior_het = prior_normal(0, 0.5), chains = 2, iter = 1000, warmup = 500,
    seed = 2026, refresh = 0, verbose = FALSE
  )))
  # Matching anchors on the stored log density, then refits one unit, at a
  # step size small enough for a between-study SD: a divergent transition
  # would leave the unit as matched.
  mm <- suppressMessages(suppressWarnings(calculate_loo(
    fit, unit = "observation",
    moment_match = list(refit = 1L, refit_seed = 2026L, refit_adapt_delta = 0.999)
  )))
  expect_true(is.finite(mm$estimates["elpd_loo", "Estimate"]))
  expect_identical(nrow(mm$refit), 1L)
  expect_identical(mm$refit$result, "refitted")
  study <- suppressMessages(suppressWarnings(
    calculate_loo(fit, unit = "study")
  ))
  expect_true(all(is.finite(study$pointwise[, "elpd_loo"])))
  dic <- suppressMessages(suppressWarnings(calculate_dic(fit)))
  expect_true(is.finite(dic$DIC))
  check <- check_row_fit(fit)
  expect_identical(check$status, "checked")
  # The check reads all 1000 draws: its counts are the program's.
  a <- match("S2", fit$layout$mu$study)
  p <- fit$layout$pop_agd[[1L]]
  mass <- vapply(1:4, function(j) {
    mean(exp(fit$draws[[sprintf("log_mass_pop[%d,%d,%d]", a, p, j)]]))
  }, 0)
  expect_equal(check$groups$fitted[1:4], fit$stan_data$n_agd[[1L]] * mass,
               tolerance = 1e-8)
  expect_output(prior_summary(fit), "anchored Dirichlet")
  sweep <- suppressMessages(suppressWarnings(prior_sensitivity(
    fit, prior_beta_scales = NULL, prior_aux_scales = 1,
    estimand = list(population = "S1"),
    verbose = FALSE
  )))
  expect_identical(unique(sweep$prior), "aux")
  expect_true(all(is.finite(sweep$mean)))
})
