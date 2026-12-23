# The study unit under hierarchical intercepts on sampled fits: the closed
# form of a normal outcome, a comparison with refitting without each study,
# moment matching, WAIC, compare_models() across intercept modes, and fits
# from either engine or read back from disk. No pass rule rests on one
# draw of the sampler (see `.isu_deletion_table()` for the deletion check).

.isu_cache <- local({
  cache <- list()
  function(key, make) {
    if (is.null(cache[[key]])) cache[[key]] <<- make()
    cache[[key]]
  }
})

test_that("the integrated study terms of a normal fit match the closed form", {
  skip_on_cran()
  skip_if_not_installed("loo")
  fit <- .isu_cache("normal", function() .isu_fit(.isu_data("normal"), "normal"))
  got <- suppressMessages(.log_lik_by_unit(fit, "study"))
  expect_lt(max(abs(got - .isu_normal_closed_form(fit))), 1e-8)
  # tau as the program draws it, through the transform the unit inverts.
  model <- .loo_mm_model(fit)
  u <- .loo_mm_unconstrain(model, .loo_mm_draws(fit, model))
  expect_equal(exp(u[, match("tau.1", model$pars)]), fit$draws[["tau[1]"]],
               tolerance = 1e-12)
})

test_that("the integrated unit estimates leaving each study out of a normal fit", {
  skip_on_cran()
  skip_if_not_installed("loo")
  fit <- .isu_cache("normal", function() .isu_fit(.isu_data("normal"), "normal"))
  tab <- .isu_deletion_table(fit)
  # S5 informs its intercept far better than tau does: the integrated term
  # matches leaving it out, the conditional one is off by about a nat.
  s5 <- tab[tab$study == "S5", ]
  expect_lt(s5$k, 0.7)
  expect_lt(abs(s5$integrated - s5$refit), 0.25)
  expect_gt(abs(s5$conditional - s5$refit), 0.5)
  # Every study with a Pareto k below 0.5 agrees within the tolerance.
  ok <- tab[!is.na(tab$refit) & tab$k < 0.5, ]
  expect_true(all(abs(ok$integrated - ok$refit) < ok$tolerance),
              label = paste(capture.output(print(ok)), collapse = "\n"))
})

test_that("moment matching runs on the integrated study unit", {
  skip_on_cran()
  skip_if_not_installed("loo")
  fit <- .isu_cache("normal", function() .isu_fit(.isu_data("normal"), "normal"))
  plain <- suppressMessages(suppressWarnings(calculate_loo(fit, unit = "study")))
  k <- plain$diagnostics$pareto_k
  # The highest k is matched whatever the draws.
  msgs <- character(0)
  res <- withCallingHandlers(
    suppressWarnings(calculate_loo(
      fit, unit = "study", moment_match = list(k_threshold = sort(k, TRUE)[2L])
    )),
    message = function(m) {
      msgs <<- c(msgs, conditionMessage(m))
      invokeRestart("muffleMessage")
    }
  )
  matched <- res$moment_match$unit
  expect_true(which.max(k) %in% matched)
  expect_identical(res$moment_match$k_before, k[matched])
  expect_identical(res$pointwise[-matched, , drop = FALSE],
                   plain$pointwise[-matched, , drop = FALSE])
  expect_true(all(is.finite(res$pointwise[, "elpd_loo"])))
  expect_match(msgs, "integrated over the between-study", all = FALSE)
  expect_match(msgs, "Moment matching: \\d+ of 6 unit\\(s\\)", all = FALSE)
})

test_that("a study refit without its data scores its integrated term", {
  skip_on_cran()
  skip_if_not_installed("loo")
  fit <- .isu_cache("normal", function() .isu_fit(.isu_data("normal"), "normal"))
  plain <- suppressMessages(suppressWarnings(calculate_loo(fit, unit = "study")))
  # The study whose integrated term PSIS estimates best; refit without it,
  # its estimate agrees with PSIS within their Monte Carlo errors.
  j <- which.min(plain$diagnostics$pareto_k)
  res <- suppressMessages(suppressWarnings(calculate_loo(
    fit, unit = "study",
    moment_match = list(refit = j, refit_iter = 4000L, refit_seed = 2026L,
                        refit_adapt_delta = 0.99)
  )))
  rf <- res$refit
  expect_identical(rf$unit, j)
  expect_lt(rf$identity, 1e-8)
  expect_identical(rf$result, "refitted")
  expect_lt(abs(rf$elpd - plain$pointwise[j, "elpd_loo"]),
            0.05 + 4 * (rf$mcse + plain$pointwise[j, "mcse_elpd_loo"]))
})

test_that("WAIC and compare_models() read the integrated terms on real fits", {
  skip_on_cran()
  skip_if_not_installed("loo")
  dat <- .isu_data("binomial")
  hier <- .isu_cache("binary", function() .isu_fit(dat, "binomial"))
  treat <- .isu_fit(dat, "binomial", intercepts = "treatment")
  integrated <- suppressMessages(.log_lik_by_unit(hier, "study"))
  expect_identical(suppressMessages(suppressWarnings(
    calculate_waic(hier, unit = "study")
  )), suppressWarnings(loo::waic(integrated)))
  utils::capture.output(cmp <- suppressMessages(suppressWarnings(
    compare_models(treatment = treat, hierarchical = hier, criterion = "loo",
                   unit = "study")
  )))
  expect_identical(nrow(cmp), 2L)
  # The conditional terms of the other units are unchanged.
  ll <- extract_log_lik(hier)
  expect_identical(suppressWarnings(calculate_loo(hier)), suppressWarnings(
    loo::loo(ll, r_eff = .relative_eff_from_log_lik(ll, .chain_id(hier)))
  ))
})

test_that("a fit from either engine, or read back from disk, gives the same unit", {
  skip_on_cran()
  skip_if_not_installed("loo")
  fit <- .isu_cache("binary", function() {
    .isu_fit(.isu_data("binomial"), "binomial")
  })
  live <- suppressMessages(.log_lik_by_unit(fit, "study"))
  path <- withr::local_tempfile(fileext = ".rds")
  saveRDS(fit, path)
  expect_identical(suppressMessages(.log_lik_by_unit(readRDS(path), "study")),
                   live)
  skip_if_not(cmdstan_is_usable())
  cfit <- .isu_fit(.isu_data("binomial"), "binomial", engine = "cmdstanr")
  before <- suppressMessages(.log_lik_by_unit(cfit, "study"))
  expect_true(all(is.finite(before)))
  unlink(cfit$stanfit$output_files())
  expect_identical(suppressMessages(.log_lik_by_unit(cfit, "study")), before)
})

test_that("the study unit takes sampled survival fits with reconstructed curves", {
  skip_on_cran()
  skip_if_not_installed("loo")
  dat <- .sim_survival_several("replicated")
  dat$agd$pseudo_ipd$.time <- ceiling(dat$agd$pseudo_ipd$.time)
  fit_surv <- function(...) {
    suppressWarnings(suppressMessages(mlumr(
      dat, model = "spfa", distribution = "weibull", chains = 2, iter = 1000,
      warmup = 500, seed = 2026, refresh = 0, verbose = FALSE, ...
    )))
  }
  fits <- list(
    hierarchical = fit_surv(intercepts = "hierarchical",
                            prior_het = prior_normal(0, 0.5)),
    treatment = fit_surv(intercepts = "treatment", aux_by = ".trt")
  )
  study_of_col <- c(dat$ipd$data$.study, dat$agd$pseudo_ipd$.study)
  expected <- lapply(dat$studies$study, function(s) which(study_of_col == s))
  for (nm in names(fits)) {
    fit <- fits[[nm]]
    expect_false(.tieagg_rows_are_original(fit$stan_data), label = nm)
    expect_identical(.log_lik_units(fit, "study")$groups, expected,
                     info = nm)
    l <- suppressMessages(suppressWarnings(calculate_loo(fit,
                                                         unit = "study")))
    w <- suppressMessages(suppressWarnings(calculate_waic(fit,
                                                          unit = "study")))
    expect_identical(nrow(l$pointwise), 6L, label = nm)
    expect_true(all(is.finite(c(l$pointwise[, "elpd_loo"],
                                w$pointwise[, "elpd_waic"]))), label = nm)
  }
})
