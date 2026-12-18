# Pure-R tests for calculate_loo(), calculate_waic(), and mixed-criterion
# compare_models(). No Stan compilation: we construct mock mlumr_fit
# objects whose $draws carries the vector-indexed `log_lik_ipd[i]` and
# `log_lik_agd[i]` columns that all ten shipping Stan models emit.

make_ll_fit <- function(model = "spfa", n_draws = 400,
                        n_ipd = 12L, n_agd = 4L, seed = 2026) {
  set.seed(seed)
  ll_ipd <- matrix(rnorm(n_draws * n_ipd, -5, 0.5), nrow = n_draws)
  ll_agd <- matrix(rnorm(n_draws * n_agd, -6, 0.5), nrow = n_draws)
  colnames(ll_ipd) <- sprintf("log_lik_ipd[%d]", seq_len(n_ipd))
  colnames(ll_agd) <- sprintf("log_lik_agd[%d]", seq_len(n_agd))

  draws <- data.frame(
    ll_ipd, ll_agd,
    lor_index = rnorm(n_draws, 0.5, 0.2),
    lor_comparator = rnorm(n_draws, 0.4, 0.2),
    check.names = FALSE
  )

  out <- list(
    draws = draws,
    summary = data.frame(
      variable = c("mu_index", "lor_index"),
      mean = c(-0.5, 0.5), sd = c(0.1, 0.2),
      Rhat = c(1.001, 1.002), n_eff = c(800, 700),
      stringsAsFactors = FALSE
    ),
    model = model,
    diagnostics = list(n_divergent = 0, n_max_treedepth = 0),
    sampling_args = list(adapt_delta = 0.95, max_treedepth = 15, chains = 4),
    stan_data = list(n_ipd = n_ipd, n_agd_rows = n_agd)
  )
  class(out) <- c("mlumr_fit", "list")
  out
}




test_that("calculate_loo returns a psis_loo object", {
  skip_if_not_installed("loo")
  fit <- make_ll_fit()
  result <- suppressWarnings(calculate_loo(fit))
  expect_s3_class(result, "psis_loo")
  expect_s3_class(result, "loo")
  # The `loo` object must expose `elpd_loo`, p_loo, looic
  expect_true(all(c("elpd_loo", "p_loo", "looic") %in%
                    rownames(result$estimates)))
})


test_that("calculate_loo uses stable relative efficiency for tiny likelihoods", {
  skip_if_not_installed("loo")
  fit <- make_ll_fit()
  ll_cols <- grep("^log_lik_", names(fit$draws), value = TRUE)
  fit$draws[, ll_cols] <- fit$draws[, ll_cols] - 10000

  result <- suppressWarnings(calculate_loo(fit))

  expect_s3_class(result, "psis_loo")
})


test_that("calculate_waic returns a waic object", {
  skip_if_not_installed("loo")
  fit <- make_ll_fit()
  result <- suppressWarnings(calculate_waic(fit))
  expect_s3_class(result, "waic")
  expect_s3_class(result, "loo")
  expect_true(all(c("elpd_waic", "p_waic", "waic") %in%
                    rownames(result$estimates)))
})


test_that("calculate_loo errors informatively without pointwise log_lik", {
  fit <- make_ll_fit()
  fit$draws <- fit$draws[, c("lor_index", "lor_comparator")]
  expect_error(calculate_loo(fit),
               "Pointwise log-likelihood columns not found")
})


test_that("compare_models with criterion = 'loo' returns a compare.loo", {
  skip_if_not_installed("loo")
  fit1 <- make_ll_fit("spfa", seed = 2026)
  fit2 <- make_ll_fit("relaxed", seed = 2026)
  out <- suppressWarnings(
    capture.output(cmp <- compare_models(fit1, fit2, criterion = "loo"))
  )
  expect_s3_class(cmp, "compare.loo")
  # Two rows, one per model
  expect_equal(nrow(cmp), 2L)
  expect_true(any(grepl("Model Comparison \\(LOO\\)", out)))
})


test_that("compare_models with criterion = 'waic' returns a compare.loo", {
  skip_if_not_installed("loo")
  fit1 <- make_ll_fit("spfa", seed = 2026)
  fit2 <- make_ll_fit("relaxed", seed = 2026)
  out <- suppressWarnings(
    capture.output(cmp <- compare_models(fit1, fit2, criterion = "waic"))
  )
  expect_s3_class(cmp, "compare.loo")
  expect_equal(nrow(cmp), 2L)
})


test_that("compare_models rejects mixed mlumr_fit + mlumr_dic for LOO/WAIC", {
  skip_if_not_installed("loo")
  fit <- make_ll_fit("spfa")
  dic <- calculate_dic(fit)
  expect_error(
    compare_models(fit, dic, criterion = "loo"),
    "needs the fits, not `mlumr_dic` objects"
  )
})


test_that("survival LOO/WAIC can group the comparator pseudo-IPD by arm/aggregate", {
  glb <- mlumr:::.log_lik_by_unit
  draws <- data.frame(
    `log_lik_ipd[1]` = c(-1, -2), `log_lik_ipd[2]` = c(-1.5, -2.5),
    `log_lik_agd[1]` = c(-0.1, -0.2), `log_lik_agd[2]` = c(-0.3, -0.4),
    `log_lik_agd[3]` = c(-0.5, -0.6), `log_lik_agd[4]` = c(-0.7, -0.8),
    check.names = FALSE
  )
  obj <- structure(list(family = "survival", draws = draws,
                        stan_data = list(n_ipd = 2L, n_agd = 4L,
                                         agd_arm = c(1L, 1L, 2L, 2L))),
                   class = c("mlumr_fit", "list"))
  arm <- glb(obj, "arm")
  expect_equal(ncol(arm), 4L)
  expect_equal(unname(arm[, 3]), c(-0.1 - 0.3, -0.2 - 0.4))
  expect_equal(unname(arm[, 4]), c(-0.5 - 0.7, -0.6 - 0.8))
  agg <- glb(obj, "aggregate")
  expect_equal(ncol(agg), 3L)
  expect_equal(unname(agg[, 3]), c(-1.6, -2.0))
  bad <- obj
  bad$stan_data$agd_arm <- c(1L, 2L)
  expect_error(glb(bad, "arm"), "arm map")
})


test_that("the expected columns follow the family's pointwise unit", {
  # A regression guard: every complete fit below passed before and must pass
  # after. Survival counts one column per reconstructed pseudo-individual.
  surv <- make_ll_fit(n_ipd = 3L, n_agd = 4L)
  surv$family <- "survival"
  surv$stan_data <- list(n_ipd = 3L, n_agd_rows = 1L, n_agd = 4L)
  expect_identical(ncol(mlumr:::extract_log_lik(surv)), 7L)
  # Elsewhere `n_agd` is each row's sample size and the columns are the rows.
  bin <- make_ll_fit(n_ipd = 3L, n_agd = 1L)
  bin$stan_data <- list(n_ipd = 3L, n_agd_rows = 1L, n_agd = 200L)
  expect_identical(ncol(mlumr:::extract_log_lik(bin)), 4L)
  # Expanded tied rows: one column per original observation.
  tied <- make_ll_fit(n_ipd = 3L, n_agd = 6L)
  tied$stan_data <- list(n_ipd = 3L, n_agd_rows = 3L,
                         agd_count = c(2L, 1L, 3L))
  expect_identical(ncol(mlumr:::extract_log_lik(tied)), 9L)
  # A complete fit in another column order scores exactly as before.
  fit <- make_ll_fit(n_ipd = 5L, n_agd = 2L)
  shuffled <- fit
  shuffled$draws <- shuffled$draws[, rev(seq_along(shuffled$draws))]
  expect_identical(calculate_dic(shuffled)$DIC, calculate_dic(fit)$DIC)
})

test_that("a score with likelihood terms not saved is refused", {
  # A fit saved with `pars = "log_lik_agd", include = FALSE` still used that
  # evidence in the posterior; scoring the columns left would report a subset.
  fit <- make_ll_fit(n_ipd = 3L, n_agd = 2L)
  fit$draws[c("log_lik_agd[1]", "log_lik_agd[2]")] <- NULL
  expect_error(calculate_dic(fit), "Refit with the generated quantities")
  surv <- make_ll_fit(n_ipd = 3L, n_agd = 4L)
  surv$family <- "survival"
  surv$stan_data <- list(n_ipd = 3L, n_agd = 4L, agd_arm = c(1L, 1L, 2L, 2L))
  surv$draws[grep("^log_lik_ipd", names(surv$draws))] <- NULL
  expect_error(mlumr:::.log_lik_by_unit(surv, "arm"),
               "Refit with the generated quantities")
})

test_that("LOO/WAIC comparison pairs the same observations", {
  skip_if_not_installed("loo")
  a <- make_ll_fit(n_ipd = 6L, n_agd = 2L, seed = 1)
  b <- make_ll_fit(n_ipd = 6L, n_agd = 2L, seed = 2)
  a$stan_data$y_ipd <- b$stan_data$y_ipd <- c(0L, 1L, 1L, 0L, 1L, 0L)
  a$stan_data$r_agd <- b$stan_data$r_agd <- c(3L, 5L)
  out <- capture.output(
    cmp <- suppressWarnings(compare_models(a, b, criterion = "waic"))
  )
  expect_s3_class(cmp, "compare.loo")
  # The same data stored in another row order is not the same pairing.
  b$stan_data$y_ipd <- rev(b$stan_data$y_ipd)
  expect_error(capture.output(compare_models(a, b, criterion = "waic")),
               "same row order.*SPFA and SPFA #1 differ in `stan_data\\$y_ipd`")
})

# Two fits of one data set, the second free to be changed by a test.
scored_pair <- function() {
  a <- make_ll_fit(n_ipd = 6L, n_agd = 2L, seed = 1)
  b <- make_ll_fit("relaxed", n_ipd = 6L, n_agd = 2L, seed = 2)
  a$stan_data$y_ipd <- b$stan_data$y_ipd <- c(1.2, 3.4, 0.7, 2.2, 5.1, 3.3)
  a$stan_data$y_agd <- b$stan_data$y_agd <- c(2.5, 2.9)
  a$stan_data$se_agd <- b$stan_data$se_agd <- c(0.3, 0.4)
  a$stan_data$mu_agd <- b$stan_data$mu_agd <- c(2L, 3L)
  list(a = a, b = b)
}

compare_quietly <- function(...) {
  utils::capture.output(out <- suppressWarnings(compare_models(...)))
  out
}

test_that("every criterion refuses fits scored on different data", {
  skip_if_not_installed("loo")
  p <- scored_pair()
  for (criterion in c("dic", "loo", "waic")) {
    expect_no_error(compare_quietly(p$a, p$b, criterion = criterion))
  }
  # The same outcome in another unit shifts every mean deviance.
  mg <- p$b
  for (f in c("y_ipd", "y_agd", "se_agd")) mg$stan_data[[f]] <- 1000 * mg$stan_data[[f]]
  for (criterion in c("dic", "loo", "waic")) {
    expect_error(
      compare_quietly(g = p$a, mg = mg, criterion = criterion),
      paste0("g and mg differ in `stan_data\\$y_ipd`, `stan_data\\$y_agd`, ",
             "`stan_data\\$se_agd`\\."),
      info = criterion
    )
  }
  # Exactly, and in row order: a reordering or a last-digit change is refused.
  moved <- p$b
  moved$stan_data$y_ipd <- rev(moved$stan_data$y_ipd)
  expect_error(compare_quietly(p$a, moved), "same row order")
  nudged <- p$b
  nudged$stan_data$y_ipd[1] <- nudged$stan_data$y_ipd[1] * (1 + 1e-12)
  expect_error(compare_quietly(p$a, nudged), "`stan_data\\$y_ipd`")
  # The storage type is not part of the data.
  p$a$stan_data$n_agd <- c(40L, 60L)
  p$b$stan_data$n_agd <- c(40, 60)
  expect_no_error(compare_quietly(p$a, p$b))
})

test_that("LOO and WAIC refuse units that hold different observations", {
  skip_if_not_installed("loo")
  p <- scored_pair()
  # The two aggregate rows as one arm against two: other units.
  merged <- p$b
  merged$stan_data$mu_agd <- c(2L, 2L)
  expect_no_error(compare_quietly(p$a, merged, criterion = "loo"))
  expect_no_error(compare_quietly(p$a, merged, criterion = "dic"))
  for (criterion in c("loo", "waic")) {
    expect_error(
      compare_quietly(p$a, merged, criterion = criterion, unit = "arm"),
      "SPFA and Relaxed SPFA differ in the units of `unit = \"arm\"`",
      info = criterion
    )
  }
})

test_that("LOO and WAIC pair the units of fits that list them in another order", {
  skip_if_not_installed("loo")
  p <- scored_pair()
  # The two arms numbered the other way: each unit holds the same row, so
  # the units are paired by what they hold, not by their position.
  regrouped <- p$b
  regrouped$stan_data$mu_agd <- c(3L, 2L)
  for (criterion in c("loo", "waic")) {
    expect_message(
      cmp <- compare_quietly(p$a, regrouped, criterion = criterion,
                             unit = "arm"),
      "lists the units of `unit = \"arm\"` in another order", fixed = TRUE
    )
    # The totals are summed over the units in another order: to rounding.
    expect_equal(
      cmp, compare_quietly(p$a, p$b, criterion = criterion, unit = "arm"),
      tolerance = 1e-12, info = criterion
    )
  }
})

test_that("a field one family's likelihood reads is compared only between such fits", {
  skip_if_not_installed("loo")
  counts <- function(model, family, n_patients = c(40, 60)) {
    fit <- make_ll_fit(model, n_ipd = 6L, n_agd = 2L)
    fit$family <- family
    nb <- family == "negbinomial"
    fit$stan_data <- c(fit$stan_data, list(
      y_ipd = c(0L, 2L, 1L, 4L, 0L, 3L), E_ipd = rep(1.5, 6),
      r_agd = c(30L, 41L), E_agd = c(80, 95), overdispersed = as.integer(nb),
      n_agd_patients = if (nb) n_patients else numeric(0)
    ))
    fit
  }
  nb <- counts("spfa", "negbinomial")
  for (criterion in c("dic", "loo", "waic")) {
    expect_error(
      compare_quietly(nb, counts("relaxed", "negbinomial", c(40, 61)),
                      criterion = criterion),
      "SPFA and Relaxed SPFA differ in `stan_data\\$n_agd_patients`\\.",
      info = criterion
    )
    # The Poisson likelihood does not read it, so the outcomes still pair.
    expect_no_error(compare_quietly(nb, counts("relaxed", "poisson"),
                                    criterion = criterion))
  }
  # Two fits that read it are compared even when the first fit does not.
  expect_error(
    compare_quietly(pois = counts("spfa", "poisson"), nb1 = nb,
                    nb2 = counts("relaxed", "negbinomial", c(40, 61))),
    "nb1 and nb2 differ in `stan_data\\$n_agd_patients`\\."
  )
})

test_that("a DIC ranking needs the fits", {
  p <- scored_pair()
  expect_error(compare_models(calculate_dic(p$a), p$b),
               "needs the fits, not `mlumr_dic` objects")
  expect_error(compare_models(p$a, list()), "takes `mlumr_fit` objects")
})

test_that("LOO and WAIC objects carry no copy of the data", {
  skip_if_not_installed("loo")
  fit <- scored_pair()$a
  expect_null(attr(suppressWarnings(calculate_loo(fit)), "yhash"))
  expect_null(attr(suppressWarnings(calculate_waic(fit)), "yhash"))
})

test_that("calculate_loo takes moment_match after the arguments for loo", {
  skip_if_not_installed("loo")
  fit <- make_ll_fit()
  # No unit needs matching here, so the PSIS result comes back as it is.
  expect_message(res <- calculate_loo(fit, moment_match = TRUE),
                 "no unit has a Pareto k above")
  expect_identical(res, calculate_loo(fit))
  # What the matrix method does read still reaches it.
  res <- calculate_loo(fit, cores = 1, save_psis = TRUE)
  expect_s3_class(res, "psis_loo")
  expect_false(is.null(res$psis_object))
})


# ---- The pointwise unit, for every family ---------------------------------

# A fit of `family` whose Stan data carries the arm map the fitted programs
# store: `agd_arm` per pseudo-individual for survival, `mu_agd` (the intercept
# of each aggregate row) for the other families.
make_unit_fit <- function(family, n_ipd = 5L, n_agd = 4L, arm = NULL,
                          seed = 2026) {
  fit <- make_ll_fit(n_ipd = n_ipd, n_agd = n_agd, seed = seed)
  fit$family <- family
  fit$stan_data <- if (identical(family, "survival")) {
    list(n_ipd = n_ipd, n_agd = n_agd,
         agd_arm = if (is.null(arm)) rep(1L, n_agd) else arm)
  } else {
    list(n_ipd = n_ipd, n_agd_rows = n_agd,
         mu_agd = if (is.null(arm)) rep(2L, n_agd) else arm)
  }
  fit
}

unit_families <- c("binomial", "normal", "poisson", "negbinomial", "survival")
units <- c("observation", "arm", "aggregate")

# Lets only the deprecation warning through, so a test sees exactly that one.
only_deprecation <- function(expr) {
  withCallingHandlers(expr, warning = function(w) {
    if (!inherits(w, "mlumr_deprecated")) invokeRestart("muffleWarning")
  })
}


test_that("grouping keeps the total log likelihood of each draw", {
  withr::local_options(mlumr.quiet_survival_loo = TRUE)
  for (family in unit_families) {
    fit <- make_unit_fit(family, arm = if (family == "survival") {
      c(1L, 1L, 2L, 2L)
    })
    total <- rowSums(extract_log_lik(fit))
    for (unit in units) {
      expect_equal(rowSums(.log_lik_by_unit(fit, unit)), total,
                   info = paste(family, unit))
    }
  }
})


test_that("the unit map partitions the per-observation columns", {
  withr::local_options(mlumr.quiet_survival_loo = TRUE)
  for (family in unit_families) {
    fit <- make_unit_fit(family, arm = if (family == "survival") {
      c(1L, 2L, 2L, 1L)
    } else {
      c(2L, 3L, 3L, 2L)
    })
    for (unit in units) {
      u <- .log_lik_units(fit, unit)
      info <- paste(family, unit)
      expect_identical(u$log_lik, extract_log_lik(fit), info = info)
      expect_identical(sort(unlist(u$groups)), seq_len(ncol(u$log_lik)),
                       info = info)
      sums <- vapply(u$groups, function(g) {
        rowSums(u$log_lik[, g, drop = FALSE])
      }, numeric(nrow(u$log_lik)))
      expect_equal(unname(.log_lik_by_unit(fit, unit)), unname(sums),
                   info = info)
    }
  }
})


test_that("unit = \"observation\" is the per-observation score in every family", {
  skip_if_not_installed("loo")
  withr::local_options(mlumr.quiet_survival_loo = TRUE)
  for (family in unit_families) {
    fit <- make_unit_fit(family)
    ll <- extract_log_lik(fit)
    expect_identical(.log_lik_by_unit(fit, "observation"), ll, info = family)
    expected <- suppressWarnings(
      loo::loo(ll, r_eff = .relative_eff_from_log_lik(ll, .chain_id(fit)))
    )
    expect_identical(suppressWarnings(calculate_loo(fit)), expected,
                     info = family)
    expect_identical(
      suppressWarnings(calculate_loo(fit, unit = "observation")), expected,
      info = family
    )
    expected_waic <- suppressWarnings(loo::waic(ll))
    expect_identical(suppressWarnings(calculate_waic(fit)), expected_waic,
                     info = family)
  }
})


test_that("arm and aggregate group the rows of every non-survival family", {
  for (family in setdiff(unit_families, "survival")) {
    fit <- make_unit_fit(family, n_ipd = 3L, n_agd = 4L)
    ll <- extract_log_lik(fit)
    agd <- ll[, 3L + seq_len(4L), drop = FALSE]
    # One comparator intercept: one arm, the same unit as "aggregate".
    for (unit in c("arm", "aggregate")) {
      grouped <- .log_lik_by_unit(fit, unit)
      expect_identical(ncol(grouped), 4L, info = paste(family, unit))
      expect_equal(unname(grouped[, 1:3]), unname(ll[, 1:3]),
                   info = paste(family, unit))
      expect_equal(unname(grouped[, 4]), unname(rowSums(agd)),
                   info = paste(family, unit))
    }
    # Two intercepts among the rows: two arms.
    two <- make_unit_fit(family, n_ipd = 3L, n_agd = 4L,
                         arm = c(2L, 2L, 3L, 3L))
    arm <- .log_lik_by_unit(two, "arm")
    expect_identical(ncol(arm), 5L, info = family)
    expect_equal(unname(arm[, 4]), unname(rowSums(agd[, 1:2])), info = family)
    expect_equal(unname(arm[, 5]), unname(rowSums(agd[, 3:4])), info = family)
    expect_identical(ncol(.log_lik_by_unit(two, "aggregate")), 4L,
                     info = family)
    # A fit made before the arm map was stored has one comparator intercept.
    old <- fit
    old$stan_data$mu_agd <- NULL
    expect_identical(.log_lik_by_unit(old, "arm"),
                     .log_lik_by_unit(fit, "arm"), info = family)
    bad <- fit
    bad$stan_data$mu_agd <- c(2L, 2L, 2L)
    expect_error(.log_lik_by_unit(bad, "arm"), "arm map", info = family)
  }
})


test_that("survival_unit is a deprecated alias that returns the same object", {
  skip_if_not_installed("loo")
  withr::local_options(mlumr.quiet_survival_loo = TRUE)
  fit <- make_unit_fit("survival", arm = c(1L, 1L, 2L, 2L))
  for (unit in units) {
    expect_warning(
      old <- only_deprecation(calculate_loo(fit, survival_unit = unit)),
      class = "mlumr_deprecated"
    )
    expect_identical(old, suppressWarnings(calculate_loo(fit, unit = unit)),
                     info = unit)
    expect_warning(
      old <- only_deprecation(calculate_waic(fit, survival_unit = unit)),
      class = "mlumr_deprecated"
    )
    expect_identical(old, suppressWarnings(calculate_waic(fit, unit = unit)),
                     info = unit)
  }
  # The old name still matches partially within its own choices.
  expect_identical(
    suppressWarnings(calculate_loo(fit, survival_unit = "agg")),
    suppressWarnings(calculate_loo(fit, unit = "aggregate"))
  )
  # A positional unit is the new argument and is not deprecated.
  expect_no_warning(only_deprecation(calculate_loo(fit, "arm")))
  expect_error(calculate_loo(fit, unit = "arm", survival_unit = "arm"),
               "`survival_unit` is the old name of `unit`; supply `unit` only.",
               fixed = TRUE)
  expect_error(calculate_waic(fit, unit = "arm", survival_unit = "aggregate"),
               "supply `unit` only", fixed = TRUE)

  other <- make_unit_fit("survival", arm = c(1L, 1L, 2L, 2L), seed = 1)
  expect_warning(
    utils::capture.output(old <- only_deprecation(
      compare_models(fit, other, criterion = "loo", survival_unit = "arm")
    )),
    class = "mlumr_deprecated"
  )
  utils::capture.output(new <- suppressWarnings(
    compare_models(fit, other, criterion = "loo", unit = "arm")
  ))
  expect_identical(old, new)
})


test_that("compare_models forwards the unit to LOO and WAIC", {
  skip_if_not_installed("loo")
  for (family in c("normal", "negbinomial")) {
    a <- make_unit_fit(family, arm = c(2L, 2L, 3L, 3L), seed = 1)
    b <- make_unit_fit(family, arm = c(2L, 2L, 3L, 3L), seed = 2)
    for (criterion in c("loo", "waic")) {
      calc <- if (criterion == "loo") calculate_loo else calculate_waic
      for (unit in c("arm", "aggregate")) {
        utils::capture.output(cmp <- suppressWarnings(
          compare_models(A = a, B = b, criterion = criterion, unit = unit)
        ))
        expected <- suppressWarnings(loo::loo_compare(list(
          A = calc(a, unit = unit), B = calc(b, unit = unit)
        )))
        expect_identical(cmp, expected,
                         info = paste(family, criterion, unit))
      }
    }
  }
})
