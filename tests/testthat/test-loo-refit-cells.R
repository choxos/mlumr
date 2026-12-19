# The refit route of calculate_loo() on every unit, for both data shapes and
# for aggregate rows whose likelihood can be zero or not, against a refit of
# the program on data cut by hand. Every test samples.

# Data of the second shape with two treatments, each with a patient-level
# study, so that every aggregate unit is informed by other data as well:
#
#   S1  patient-level  A  100 patients
#   S2  aggregate      A  one row
#   S3  patient-level  B  100 patients
#   S4  aggregate      B  two rows
#   S5  aggregate      B  one row
.rc_network <- function(seed = 2026) {
  withr::local_seed(seed)
  mu <- c(S1 = -0.3, S2 = -0.2, S3 = 0.3, S4 = 0.4, S5 = 0.2)
  patients <- function(study, n, shift = 0) {
    x <- stats::rnorm(n, shift)
    list(x = x, y = stats::rbinom(n, 1, stats::plogis(mu[[study]] + 0.5 * x)))
  }
  ipd <- Map(function(study, trt) {
    p <- patients(study, 100L)
    set_ipd(data.frame(trt = trt, study = study, y = p$y, x = p$x),
            "trt", "y", "x", study = "study")
  }, c("S1", "S3"), c("A", "B"))
  rows <- data.frame(trt = c("A", "B", "B", "B"),
                     study = c("S2", "S4", "S4", "S5"),
                     n = c(150L, 100L, 100L, 150L),
                     shift = c(0.2, -0.3, 0.4, 0.1))
  agd <- do.call(rbind, lapply(seq_len(nrow(rows)), function(i) {
    p <- patients(rows$study[i], rows$n[i], rows$shift[i])
    data.frame(trt = rows$trt[i], study = rows$study[i], n = rows$n[i],
               r = sum(p$y), x_mean = mean(p$x), x_sd = stats::sd(p$x))
  }))
  agd <- set_agd(agd, "trt", outcome_n = "n", outcome_r = "r",
                 cov_means = "x_mean", cov_sds = "x_sd", study = "study")
  dat <- suppressMessages(combine_data(ipd = unname(ipd), agd = list(agd)))
  add_integration(dat, n_int = 32L, verbose = FALSE,
                  x = distr(stats::qnorm, mean = x_mean, sd = x_sd))
}

.rc_fit <- function(dat, ...) {
  suppressWarnings(mlumr(dat, model = "spfa", ..., chains = 2, iter = 2000,
                         warmup = 1000, refresh = 0, seed = 2026,
                         verbose = FALSE, engine = "rstan"))
}

# The held-out unit's log predictive density from a refit on the fitted Stan
# data with the unit's patients and rows taken out by hand, field by field.
# Over the refit's draws a zero likelihood is a term of the mean.
.rc_brute <- function(fit, g, iter = 3000L, seed = 2027L, adapt_delta = 0.99) {
  sd <- .loo_mm_sampler_data(fit)
  n_ipd <- as.integer(sd$n_ipd)
  n_rows <- as.integer(sd$n_agd_rows)
  keep_p <- setdiff(seq_len(n_ipd), g[g <= n_ipd])
  keep_r <- setdiff(seq_len(n_rows), g[g > n_ipd] - n_ipd)
  cut <- function(x, keep, n) {
    d <- dim(as.array(x))
    if (!length(x) || d[1L] != n) return(x)
    switch(length(d),
           as.array(as.array(x)[keep]),
           x[keep, , drop = FALSE],
           x[keep, , , drop = FALSE])
  }
  ipd_fields <- c("y_ipd", "mu_ipd", "pop_ipd", "follow_up_ipd", "X_ipd",
                  "Xq_ipd")
  agd_fields <- c("n_agd", "r_agd", "mu_agd", "pop_agd", "E_agd",
                  "agd_target_weight", "X_int", "Xq_int", "c_int")
  for (f in intersect(ipd_fields, names(sd))) sd[[f]] <- cut(sd[[f]], keep_p, n_ipd)
  for (f in intersect(agd_fields, names(sd))) sd[[f]] <- cut(sd[[f]], keep_r, n_rows)
  # A population left without patients or rows is taken out and the others
  # renumbered, as the program requires every population to hold members.
  pops <- sort(unique(c(as.vector(sd$pop_ipd), as.vector(sd$pop_agd))))
  pops <- pops[pops > 0]
  if (length(pops) < sd$n_pop) {
    # Effects in a population that is gone go with it.
    if (length(sd$effect_pop)) {
      keep_e <- as.vector(sd$effect_pop) %in% pops
      for (f in c("effect_mu", "effect_ref", "effect_pop")) {
        sd[[f]] <- as.array(as.vector(sd[[f]])[keep_e])
      }
      sd$n_effect <- sum(keep_e)
      sd$effect_pop <- as.array(match(as.vector(sd$effect_pop), pops))
    }
    renumber <- function(x) {
      x <- as.vector(x)
      as.array(ifelse(x > 0, match(x, pops), 0L))
    }
    sd$pop_ipd <- renumber(sd$pop_ipd)
    sd$pop_agd <- renumber(sd$pop_agd)
    sd$n_pop <- length(pops)
  }
  # No other field is indexed by patient or row (`R_inv` is square in the
  # basis, whose size can equal the number of rows).
  others <- setdiff(names(sd), c(ipd_fields, agd_fields, "n_ipd", "n_agd_rows",
                                 "R_inv"))
  stale <- others[vapply(others, function(f) {
    d <- dim(as.array(sd[[f]]))
    length(sd[[f]]) > 1L && d[1L] %in% c(n_ipd, n_rows)
  }, logical(1))]
  expect_identical(stale, character(0))
  sd$n_ipd <- length(keep_p)
  sd$n_agd_rows <- length(keep_r)
  program <- stanmodels[[sub("_(spfa|relaxed)$", "", fit$model_name)]]
  out <- suppressWarnings(rstan::sampling(
    program, data = sd, chains = 4, iter = iter, warmup = 1000, seed = seed,
    refresh = 0, control = list(adapt_delta = adapt_delta)
  ))
  model <- .loo_mm_model(fit)
  draws <- as.matrix(out)[, .loo_mm_column_names(model$pars), drop = FALSE]
  ll_all <- .loo_mm_log_lik(model, fit, .loo_mm_unconstrain(model, draws))
  ll <- rowSums(ll_all[, g, drop = FALSE])
  if (!any(is.finite(ll))) return(list(elpd = -Inf, se = 0))
  w <- exp(ll - max(ll))
  r_eff <- loo::relative_eff(matrix(w, ncol = 1L),
                             chain_id = rep(1:4, each = iter - 1000L))
  list(elpd = .log_sum_exp(ll) - log(length(ll)),
       se = sqrt(stats::var(w) / (length(w) * r_eff)) / mean(w))
}

# The unit of `unit` holding column `column`, refitted by calculate_loo()
# and by hand.
.rc_cell <- function(fit, unit, column, adapt_delta = 0.99) {
  groups <- .log_lik_units(fit, unit)$groups
  j <- which(vapply(groups, function(g) column %in% g, logical(1)))
  res <- suppressMessages(suppressWarnings(calculate_loo(
    fit, unit = unit,
    moment_match = list(refit = j, refit_iter = 3000L,
                        refit_adapt_delta = adapt_delta, refit_seed = 2026L)
  )))
  list(res = res, j = j,
       brute = .rc_brute(fit, groups[[j]], adapt_delta = adapt_delta))
}

.rc_expect_agrees <- function(cell, info) {
  rf <- cell$res$refit
  row <- rf[rf$unit == cell$j, , drop = FALSE]
  expect_identical(row$result, "refitted", info = info)
  expect_identical(unname(cell$res$pointwise[cell$j, "elpd_loo"]), row$elpd,
                   info = info)
  expect_lt(abs(row$elpd - cell$brute$elpd),
            0.05 + 4 * sqrt(row$mcse^2 + cell$brute$se^2), label = info)
}

test_that("each unit of a two-treatment fit is refitted as a refit by hand", {
  skip_on_cran()
  skip_if_not_installed("loo")
  withr::local_options(mlumr.binomial2_scores_noted = TRUE)
  dat <- .tts_data(n = 200L)
  for (lik in c("binomial", "binomial2")) {
    fit <- .rc_fit(dat, agd_likelihood = if (lik == "binomial2") lik)
    first_row <- fit$stan_data$n_ipd + 1L
    for (unit in c("observation", "study")) {
      .rc_expect_agrees(.rc_cell(fit, unit, first_row),
                        paste(lik, unit))
    }
  }
})

test_that("a two-treatment arm or aggregate unit, the sole informer of its intercept, is not scored by a refit", {
  skip_on_cran()
  skip_if_not_installed("loo")
  withr::local_options(mlumr.binomial2_scores_noted = TRUE)
  # The comparator's rows are its one arm and all its aggregate evidence, so
  # either unit leaves the comparator intercept to its prior: the refit's
  # draws are a prior prediction, over which the held-out rows' likelihood
  # is too concentrated for the plain mean or the bridge to estimate. The
  # rows of a binomial fit keep their PSIS terms; those of a fit whose rows
  # can have likelihood zero have none to keep, and the call stops by name.
  dat <- .tts_data(n = 200L)
  plain <- .rc_fit(dat)
  j <- plain$stan_data$n_ipd + 1L
  mm <- list(refit = j, refit_iter = 3000L, refit_adapt_delta = 0.99,
                    refit_seed = 2026L)
  for (unit in c("arm", "aggregate")) {
    res <- suppressMessages(suppressWarnings(calculate_loo(
      plain, unit = unit, moment_match = mm
    )))
    expect_identical(res$refit$unit, j, info = unit)
    expect_match(res$refit$result, "^not refitted: ", info = unit)
    expect_false(res$moment_match$status[res$moment_match$unit == j] == "refitted",
                 info = unit)
    expect_true(is.finite(res$pointwise[j, "elpd_loo"]), info = unit)
  }
  approx <- .rc_fit(dat, agd_likelihood = "binomial2")
  for (unit in c("arm", "aggregate")) {
    expect_error(suppressMessages(suppressWarnings(calculate_loo(
      approx, unit = unit, moment_match = mm
    ))), sprintf("calculate_loo() cannot score %s: its aggregate rows can have likelihood zero",
                 if (unit == "arm") "B arm 2" else "all aggregate rows"),
    fixed = TRUE, info = unit)
  }
})

test_that("each unit of a fit of the second shape is refitted as a refit by hand", {
  skip_on_cran()
  skip_if_not_installed("loo")
  withr::local_options(mlumr.binomial2_scores_noted = TRUE)
  dat <- .rc_network()
  for (intercepts in c("treatment", "hierarchical")) {
    for (lik in c("binomial", "binomial2")) {
      args <- list(dat, intercepts = intercepts,
                   agd_likelihood = if (lik == "binomial2") lik)
      if (intercepts == "hierarchical") args$prior_het <- prior_normal(0, 0.5)
      fit <- do.call(.rc_fit, args)
      # The first row of S4, which holds two rows.
      s4 <- fit$stan_data$n_ipd + which(fit$data$agd$data$.study == "S4")[1L]
      for (unit in c("observation", "arm", "aggregate", "study")) {
        # Without a study the between-study SD is less informed, and the
        # hierarchical refits need smaller steps to avoid divergences.
        ad <- if (intercepts == "hierarchical") 0.999 else 0.99
        .rc_expect_agrees(.rc_cell(fit, unit, s4, adapt_delta = ad),
                          paste(intercepts, lik, unit))
      }
    }
  }
})
