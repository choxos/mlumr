# Moment matching on fitted models: the installed programs reproduce the
# stored pointwise log likelihood on every route, the matched estimates of
# influential aggregate rows agree with exact refits, and the result does not
# depend on how the fit was kept. Pass rules are fixed here, seed 2026.

.mm_fit <- function(dat, engine = "rstan", iter = 1000L, ...) {
  suppressWarnings(mlumr(dat, chains = 2, iter = iter, warmup = iter / 2,
                         refresh = 0, seed = 2026, verbose = FALSE,
                         engine = engine, ...))
}

# The stored terms at the stored draws, and the program's log density with
# the Jacobian against Stan's own `lp__` at the same draws.
.mm_anchor_check <- function(fit, label) {
  units <- .log_lik_units(fit, "observation")
  engine <- .loo_mm_stan_engine(fit, units$log_lik)
  at <- engine$log_lik(engine$unconstrain(engine$draws))
  rel <- max(abs(at - units$log_lik) / pmax(1, abs(units$log_lik)))
  expect_lt(rel, 1e-8, label = paste(label, "pointwise log likelihood"))
  lp <- engine$log_prob(engine$unconstrain(engine$draws[1:50, , drop = FALSE]))
  # rstan's lp__ drops the constants that log_prob() also drops; cmdstanr's
  # CSV keeps 18 digits.
  expect_lt(max(abs(lp - fit$draws$lp__[1:50])), 1e-6,
            label = paste(label, "log density"))
}

test_that("the installed programs reproduce the stored terms on both engines", {
  skip_on_cran()
  skip_if_not_installed("loo")
  engines <- if (cmdstan_is_usable()) c("rstan", "cmdstanr") else "rstan"
  surv <- sim_survival_data(n_ipd = 100, n_agd = 100, n_int = 16)
  specs <- list(
    binary = list(dat = .mm_binary_data(), args = list(model = "spfa")),
    normal = list(dat = .mm_normal_data(), args = list(model = "relaxed")),
    poisson = list(dat = .mm_count_data("poisson"), args = list(model = "spfa")),
    negbinomial = list(dat = .mm_count_data("negbinomial"),
                       args = list(model = "spfa")),
    weibull = list(dat = surv, args = list(model = "spfa",
                                           distribution = "weibull")),
    tied = list(dat = sim_survival_data(n_ipd = 100, n_agd = 100, n_int = 16,
                                        round_agd = 1),
                args = list(model = "spfa", distribution = "weibull")),
    mspline = list(dat = surv, args = list(model = "spfa",
                                           distribution = "mspline",
                                           n_knots = 3)),
    network = list(dat = .sim_several("binomial", "treatment")$data,
                   args = list(model = "spfa", intercepts = "treatment")),
    # The only layout whose mu_0, tau and z_mu have a size.
    hierarchical = list(dat = .sim_several("binomial", "hierarchical")$data,
                        args = list(model = "spfa", intercepts = "hierarchical",
                                    prior_het = prior_normal(0, 0.5)))
  )
  for (nm in names(specs)) {
    for (engine in engines) {
      fit <- do.call(.mm_fit, c(list(specs[[nm]]$dat, engine = engine,
                                     iter = 400L), specs[[nm]]$args))
      .mm_anchor_check(fit, paste(nm, engine))
    }
  }
})

test_that("matched aggregate rows agree with exact refits", {
  skip_on_cran()
  skip_if_not_installed("loo")
  # The pass rule was fixed from pilots of four fit seeds per design: over
  # 15 rows above 0.7 the matched value was within 0.03 + 2 Monte Carlo SE
  # of the exact refit, whose SE (by the delta method) is the larger error;
  # PSIS missed by up to 0.33. A refit is the reference only where its own
  # plain mean is reliable, Pareto k below 0.7: for a row that conflicts
  # more strongly than these, refits of 40000 draws have k above 1 and
  # disagree with each other by 1.5, and are no reference.
  designs <- list(binomial = .mm_binary_data(r4 = 100),
                  normal = .mm_normal_data(y4 = 2))
  for (family in names(designs)) {
    fit <- .mm_fit(designs[[family]], iter = 2000L, model = "spfa")
    plain <- suppressWarnings(calculate_loo(fit))
    expect_message(res <- suppressWarnings(calculate_loo(fit,
                                                         moment_match = TRUE)),
                   "unit\\(s\\) had a Pareto k above 0.697 before matching")
    n_ipd <- fit$stan_data$n_ipd
    high <- which(plain$diagnostics$pareto_k[n_ipd + 1:4] > 0.7)
    compared <- 0L
    for (k in high) {
      j <- n_ipd + k
      expect_lt(res$diagnostics$pareto_k[j], 0.7,
                label = sprintf("%s row %d k after", family, k))
      ex <- .mm_exact_agd(fit, k, iter = 20000L)
      if (ex$khat >= 0.7) next
      compared <- compared + 1L
      expect_lt(abs(res$pointwise[j, "elpd_loo"] - ex$elpd),
                0.05 + 3 * ex$mcse,
                label = sprintf("%s row %d matched against exact", family, k))
    }
    expect_gt(compared, 0L, label = paste(family, "rows compared"))
    expect_equal(res$estimates["elpd_loo", "Estimate"],
                 sum(res$pointwise[, "elpd_loo"]))
  }
})

test_that("moment matching runs on a survival fit and on arms of several treatments", {
  skip_on_cran()
  skip_if_not_installed("loo")
  # One index patient with a late event at a high-risk profile.
  dat <- sim_survival_data(n_ipd = 150, n_agd = 150, n_int = 16)
  dat$ipd$data$.time[1] <- 8
  dat$ipd$data$.status[1] <- 1L
  dat$ipd$data$age[1] <- 2
  surv <- .mm_fit(dat, model = "spfa", distribution = "weibull")
  sev <- .mm_fit(.sim_several("binomial", "treatment")$data, iter = 2000L,
                 model = "spfa", intercepts = "treatment")
  cases <- list(list(surv, "observation", 0.697), list(sev, "arm", 0.5))
  for (case in cases) {
    fit <- case[[1]]
    unit <- case[[2]]
    thr <- case[[3]]
    plain <- suppressWarnings(calculate_loo(fit, unit = unit))
    res <- suppressMessages(suppressWarnings(
      calculate_loo(fit, unit = unit, moment_match = list(k_threshold = thr))
    ))
    expect_s3_class(res, "psis_loo")
    expect_identical(dim(res), dim(plain))
    above <- plain$diagnostics$pareto_k > thr
    expect_gt(sum(above), 0L, label = paste(unit, "units above the threshold"))
    # Units below the threshold keep their terms; matched units end below it
    # with new estimates.
    expect_identical(res$pointwise[!above, ], plain$pointwise[!above, ])
    expect_true(all(res$diagnostics$pareto_k[above] < thr))
    expect_true(all(res$pointwise[above, "elpd_loo"] !=
                      plain$pointwise[above, "elpd_loo"]))
  }
})

test_that("a fit read back from disk, or without CmdStan files, matches the same", {
  skip_on_cran()
  skip_if_not_installed("loo")
  fit <- .mm_fit(.mm_binary_data(), model = "spfa")
  live <- suppressMessages(suppressWarnings(calculate_loo(fit,
                                                          moment_match = TRUE)))
  path <- withr::local_tempfile(fileext = ".rds")
  saveRDS(fit, path)
  back <- readRDS(path)
  expect_identical(
    suppressMessages(suppressWarnings(calculate_loo(back, moment_match = TRUE))),
    live
  )
  skip_if_not(cmdstan_is_usable())
  cfit <- .mm_fit(.mm_binary_data(), engine = "cmdstanr", model = "spfa")
  unlink(cfit$stanfit$output_files())
  res <- suppressMessages(suppressWarnings(calculate_loo(cfit,
                                                         moment_match = TRUE)))
  expect_s3_class(res, "psis_loo")
})
