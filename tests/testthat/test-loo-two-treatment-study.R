# The study unit for two-treatment data whose sources hold several studies:
# a source has one intercept, so a held-out study leaves out some of the rows
# that inform it and is predicted from the source's other studies. Pure
# tests bind the installed program to mocked fits; the last test samples.

# The data and mocked fits are in helper-loo-study-unit.R.

test_that("each study of a two-treatment fit is one unit of its patients and rows", {
  fit <- .tts_fit()
  units <- .log_lik_units(fit, "study")
  n_ipd <- fit$stan_data$n_ipd
  study <- c(fit$data$ipd$data$.study, fit$data$agd$data$.study)
  expect_identical(units$groups, lapply(c("P1", "P2", "G1", "G2"),
                                        function(s) which(study == s)))
  # The groups partition the columns, and the unit's term is their sum.
  expect_identical(sort(unlist(units$groups)), seq_len(n_ipd + 4L))
  ll <- .log_lik_by_unit(fit, "study")
  expect_equal(ll[, 3L], rowSums(units$log_lik[, n_ipd + 1:2]), tolerance = 1e-12)
  view <- .tieagg_diagnostic_view(fit)
  expect_identical(.loo_unit_labels(view, "study", units$groups, n_ipd, 4L),
                   c("study P1", "study P2", "study G1", "study G2"))
  skip_if_not_installed("loo")
  res <- suppressWarnings(calculate_loo(fit, unit = "study"))
  expect_identical(nrow(res$pointwise), 4L)
  waic <- suppressWarnings(calculate_waic(fit, unit = "study"))
  expect_identical(nrow(waic$pointwise), 4L)
})

test_that("a study label both sources use is one study", {
  fit <- .tts_fit(.tts_data(studies_ipd = c("P1", "G1")))
  units <- .log_lik_units(fit, "study")
  n_ipd <- fit$stan_data$n_ipd
  expect_length(units$groups, 3L)
  # G1 holds its patients and its two comparator rows.
  expect_identical(units$groups[[2L]],
                   c(which(fit$data$ipd$data$.study == "G1"), n_ipd + 1:2))
})

test_that("a source of one study leaves its intercept to its prior and is refused", {
  one <- .tts_fit(.tts_data(studies_agd = rep("G1", 4L)))
  one_study <- paste0("the comparator rows hold one study (G1), and a ",
                      "two-treatment fit gives a source one intercept")
  expect_error(.log_lik_units(one, "study"), one_study, fixed = TRUE)
  both <- .tts_fit(.tts_data(studies_ipd = "P1", studies_agd = rep("G1", 4L)))
  expect_error(.log_lik_units(both, "study"),
               "the index patients and the comparator rows hold one study (P1, G1)",
               fixed = TRUE)
  expect_no_match(tryCatch(.log_lik_units(one, "study"),
                           error = conditionMessage),
                  "not implemented", fixed = TRUE)
})

test_that("the data without a study remove exactly its terms", {
  fit <- .tts_fit()
  model <- .loo_mm_model(fit)
  u <- .mm_points(model)
  ll <- .loo_mm_log_lik(model, fit, u)
  for (g in .log_lik_units(fit, "study")$groups) {
    cut <- .loo_refit_model(fit, .loo_refit_cut(fit, g))
    expect_lt(.loo_refit_identity(model, cut, u, rowSums(ll[, g, drop = FALSE])),
              1e-10)
  }
})

test_that("moment matching and the refit route take the two-treatment study unit", {
  skip_if_not_installed("loo")
  fit <- .tts_fit()
  stored <- .loo_mm_draws(fit, .loo_mm_model(fit))
  local_mocked_bindings(
    .loo_refit_sample = function(object, model_cut, sd_cut, inits, iter, seed,
                                 adapt_delta = NULL) {
      list(draws = stored, chain_id = rep(1:4, each = nrow(stored) / 4L),
           adapt_delta = 0.8, divergent = 0, treedepth = 0, rhat = 1,
           ess_bulk = 1000, ess_tail = 1000, seconds = 0)
    },
    .package = "mlumr"
  )
  res <- suppressMessages(suppressWarnings(calculate_loo(
    fit, unit = "study", moment_match = list(k_threshold = -1, max_iters = 1L,
                                             refit = 3L)
  )))
  mm <- res$moment_match
  expect_identical(sort(mm$unit), 1:4)
  expect_identical(mm$label[mm$unit == 3L], "study G1")
  expect_identical(res$refit$unit, 3L)
  expect_lt(res$refit$identity, 1e-10)
})

test_that("a two-treatment study refit agrees with a refit on data cut by hand", {
  skip_on_cran()
  skip_if_not_installed("loo")
  fit <- suppressWarnings(mlumr(.tts_data(n = 200L), model = "spfa", chains = 2,
                                iter = 1000, warmup = 500, refresh = 0,
                                seed = 2026, verbose = FALSE, engine = "rstan"))
  plain <- suppressWarnings(calculate_loo(fit, unit = "study"))
  j <- which.min(plain$diagnostics$pareto_k)
  g <- .log_lik_units(fit, "study")$groups[[j]]
  # The program on the stored data with the study's patients or rows taken
  # out by hand, field by field, the rest as fitted.
  sd <- .loo_mm_sampler_data(fit)
  n_ipd <- sd$n_ipd
  pat <- g[g <= n_ipd]
  rows <- g[g > n_ipd] - n_ipd
  keep_p <- setdiff(seq_len(n_ipd), pat)
  keep_r <- setdiff(seq_len(sd$n_agd_rows), rows)
  for (f in c("y_ipd", "mu_ipd", "pop_ipd")) sd[[f]] <- as.array(sd[[f]][keep_p])
  for (f in c("X_ipd", "Xq_ipd")) sd[[f]] <- sd[[f]][keep_p, , drop = FALSE]
  for (f in c("n_agd", "r_agd", "mu_agd", "pop_agd")) {
    sd[[f]] <- as.array(sd[[f]][keep_r])
  }
  for (f in c("X_int", "Xq_int")) sd[[f]] <- sd[[f]][keep_r, , , drop = FALSE]
  sd$n_ipd <- length(keep_p)
  sd$n_agd_rows <- length(keep_r)
  brute <- suppressWarnings(rstan::sampling(
    stanmodels$mlumr_binary, data = sd, chains = 4, iter = 1500, warmup = 500,
    seed = 2027, refresh = 0, control = list(adapt_delta = 0.95)
  ))
  model <- .loo_mm_model(fit)
  draws <- as.matrix(brute)[, .loo_mm_column_names(model$pars), drop = FALSE]
  ll_all <- .loo_mm_log_lik(model, fit, .loo_mm_unconstrain(model, draws))
  ll <- rowSums(ll_all[, g, drop = FALSE])
  w <- exp(ll - max(ll))
  r_eff <- loo::relative_eff(matrix(w, ncol = 1L), chain_id = rep(1:4, each = 1000L))
  exact <- .log_sum_exp(ll) - log(length(ll))
  exact_se <- sqrt(stats::var(w) / (length(w) * r_eff)) / mean(w)
  # PSIS of the study unit, and the package's own refit of it.
  expect_lt(abs(plain$pointwise[j, "elpd_loo"] - exact),
            0.05 + 4 * (exact_se + plain$pointwise[j, "mcse_elpd_loo"]))
  res <- suppressMessages(suppressWarnings(calculate_loo(
    fit, unit = "study",
    moment_match = list(refit = j, refit_iter = 1500L, refit_seed = 2026L,
                        refit_adapt_delta = 0.95)
  )))
  rf <- res$refit
  expect_identical(rf$result, "refitted")
  expect_lt(abs(rf$elpd - exact), 0.03 + 4 * sqrt(rf$mcse^2 + exact_se^2))
})
