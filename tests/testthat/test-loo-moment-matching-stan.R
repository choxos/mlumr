# Moment matching on fitted models: the installed programs reproduce the
# stored pointwise log likelihood on every route, and matching keeps its
# invariants on a fit of each program, whatever the draws. These tests check
# the wiring only; the accuracy of the matched estimates is not tested here.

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

# Matching on `unit`, at the default threshold when it matches some unit and
# otherwise at the second highest Pareto k, so that at least the highest is
# matched whatever the draws. The matched units are those the result lists.
.mm_setting <- function(k, n_draws) {
  default <- min(0.5, 1 - 1 / log10(n_draws))
  if (max(k) > default) TRUE else list(k_threshold = sort(k, TRUE)[2L])
}

# `must`, a unit's index, lowers the threshold below that unit's Pareto k,
# so that it is matched whatever the draws.
.mm_invariants <- function(fit, unit, label, must = NULL) {
  plain <- suppressWarnings(suppressMessages(calculate_loo(fit, unit = unit)))
  k <- plain$diagnostics$pareto_k
  mm <- .mm_setting(k, nrow(fit$draws))
  if (!is.null(must)) {
    default <- min(0.5, 1 - 1 / log10(nrow(fit$draws)))
    mm <- list(k_threshold = min(default, k[must] - 1e-6))
  }
  msgs <- character(0)
  res <- withCallingHandlers(
    suppressWarnings(calculate_loo(fit, unit = unit, moment_match = mm)),
    message = function(m) {
      msgs <<- c(msgs, conditionMessage(m))
      invokeRestart("muffleMessage")
    }
  )
  info <- paste(label, unit)
  expect_s3_class(res, "psis_loo")
  expect_identical(dim(res), dim(plain))
  expect_match(msgs, "Moment matching: \\d+ of \\d+ unit\\(s\\) had a Pareto k",
               all = FALSE, info = info)
  matched <- res$moment_match$unit
  expect_gt(length(matched), 0L, label = paste(info, "matched units"))
  if (!is.null(must)) expect_true(must %in% matched, label = paste(info, "forced unit"))
  # Units not matched keep their terms exactly; matched units report the k
  # of the weights their estimates use.
  expect_identical(res$pointwise[-matched, , drop = FALSE],
                   plain$pointwise[-matched, , drop = FALSE], info = info)
  expect_identical(res$diagnostics$pareto_k[matched], res$moment_match$k,
                   info = info)
  expect_identical(res$moment_match$k_before, k[matched], info = info)
  expect_true(all(is.na(res$pointwise[matched, "mcse_elpd_loo"])), info = info)
  # Every matched unit carries a status and a reason for stopping, and its
  # indicators, which need no evaluation of the program, are finite.
  mm <- res$moment_match
  expect_true(all(mm$status %in% c("matched", "high k", "sole informer")), info = info)
  expect_true(all(mm$stop %in% c("threshold reached", "no step accepted",
                                 "iteration cap", "numerical failure")), info = info)
  expect_identical(mm$status == "sole informer", nzchar(mm$sole_informer), info = info)
  expect_true(all(is.finite(mm$shift_max) & is.finite(mm$resid_mean_max)), info = info)
  expect_identical(sort(unique(res$moment_match_blocks$unit)), sort(matched), info = info)
  # The totals are the sums of the pointwise terms.
  for (col in c("elpd_loo", "p_loo", "looic")) {
    expect_equal(res$estimates[col, "Estimate"], sum(res$pointwise[, col]),
                 tolerance = 1e-12, info = paste(info, col))
  }
  # A threshold above every k returns the PSIS result as it is.
  expect_message(
    above <- suppressWarnings(calculate_loo(
      fit, unit = unit, moment_match = list(k_threshold = max(k) + 0.1)
    )),
    "no unit has a Pareto k above"
  )
  expect_identical(above, plain, info = info)
  invisible(res)
}

test_that("matching keeps its invariants on a two-treatment fit of each program", {
  skip_on_cran()
  skip_if_not_installed("loo")
  specs <- list(
    binary = .mm_binary_data(r4 = 130),
    normal = .mm_normal_data(y4 = 2.3),
    poisson = .mm_count_data("poisson")
  )
  for (nm in names(specs)) {
    fit <- .mm_fit(specs[[nm]], model = "spfa")
    .mm_invariants(fit, "observation", nm)
  }
})

test_that("matching keeps its invariants on studies of several treatments", {
  skip_on_cran()
  skip_if_not_installed("loo")
  fit <- .mm_fit(.sim_several("binomial", "treatment")$data, model = "spfa",
                 intercepts = "treatment")
  .mm_invariants(fit, "study", "network")
})

test_that("matching keeps its invariants on a Weibull fit", {
  skip_on_cran()
  skip_if_not_installed("loo")
  # One index patient with a late event at a high-risk profile.
  dat <- sim_survival_data(n_ipd = 150, n_agd = 150, n_int = 16)
  dat$ipd$data$.time[1] <- 8
  dat$ipd$data$.status[1] <- 1L
  dat$ipd$data$age[1] <- 2
  fit <- .mm_fit(dat, model = "spfa", distribution = "weibull")
  .mm_invariants(fit, "observation", "weibull")
})

test_that("a fit read back from disk, or without CmdStan files, matches the same", {
  skip_on_cran()
  skip_if_not_installed("loo")
  # Some unit is matched whatever the draws, so the program is bound again.
  matched_loo <- function(f) {
    k <- suppressWarnings(calculate_loo(f))$diagnostics$pareto_k
    suppressMessages(suppressWarnings(
      calculate_loo(f, moment_match = .mm_setting(k, nrow(f$draws)))
    ))
  }
  fit <- .mm_fit(.mm_binary_data(), model = "spfa")
  live <- matched_loo(fit)
  expect_gt(NROW(live$moment_match), 0L)
  path <- withr::local_tempfile(fileext = ".rds")
  saveRDS(fit, path)
  expect_identical(matched_loo(readRDS(path)), live)
  skip_if_not(cmdstan_is_usable())
  cfit <- .mm_fit(.mm_binary_data(), engine = "cmdstanr", model = "spfa")
  before <- matched_loo(cfit)
  expect_gt(NROW(before$moment_match), 0L)
  unlink(cfit$stanfit$output_files())
  expect_identical(matched_loo(cfit), before)
})

test_that("matching reads a joint cohort where its record is, on every unit", {
  skip_on_cran()
  skip_if_not_installed("loo")
  # The cohort's record is the first aggregate row, ahead of the ordinary
  # rows, so its column is put in place by the order of the data.
  dat <- .mm_joint_data()
  for (link in c("logit", "probit", "cloglog")) {
    for (qr in c(FALSE, TRUE)) {
      fit <- .mm_fit(dat, iter = 400L, model = "spfa", intercepts = "treatment",
                     link = link, qr = qr)
      .mm_anchor_check(fit, sprintf("joint %s, qr = %s", link, qr))
    }
  }
  fit <- .mm_fit(dat, model = "spfa", intercepts = "treatment", qr = TRUE)
  cohort_col <- fit$stan_data$n_ipd + 1L
  want <- c(observation = "aggregate row 1 (study S2, treatment B)",
            arm = "study S2, treatment B", aggregate = "all aggregate rows",
            study = "study S2")
  for (unit in names(want)) {
    g <- .log_lik_units(fit, unit)$groups
    cohort <- which(vapply(g, function(x) cohort_col %in% x, logical(1)))
    res <- .mm_invariants(fit, unit, "joint", must = cohort)
    mm <- res$moment_match
    expect_identical(mm$label[mm$unit == cohort], want[[unit]], info = unit)
    expect_true(is.finite(res$pointwise[cohort, "elpd_loo"]), info = unit)
    # Only all the aggregate rows together inform B's intercept alone.
    expect_identical(mm$sole_informer[mm$unit == cohort],
                     if (unit == "aggregate") "the intercept of treatment B" else "",
                     info = unit)
  }
})

test_that("a fit pooled over an estimated correlation is refused, and a node fit is matched", {
  skip_on_cran()
  skip_if_not_installed("loo")
  fit <- .mm_fit(.mm_joint_data(cor = NULL), iter = 400L, model = "spfa",
                 intercepts = "treatment")
  expect_length(fit$joint_pool$fits, 3L)
  expect_error(suppressWarnings(calculate_loo(fit, moment_match = TRUE)),
               paste0("a fit pooled over the nodes of an estimated correlation ",
                      "has three. Call calculate_loo() without `moment_match`, ",
                      "or on a node fit"), fixed = TRUE)
  expect_error(suppressWarnings(calculate_loo(fit, moment_match = TRUE)),
               "holds that node's correlation fixed", fixed = TRUE)
  node <- fit$joint_pool$fits[[2L]]
  .mm_anchor_check(node, "middle node")
  .mm_invariants(node, "observation", "middle node",
                 must = node$stan_data$n_ipd + 1L)
})

test_that("matching keeps its invariants on tied survival data of three treatments", {
  skip_on_cran()
  skip_if_not_installed("loo")
  dat <- .mm_tied_survival_data()
  for (dist in c("weibull", "mspline")) {
    for (opt in c("all", "none")) {
      args <- list(dat, iter = 400L, model = "spfa", distribution = dist,
                   aux_by = ".trt", intercepts = "treatment", optimization = opt)
      if (dist == "mspline") args$n_knots <- 3
      .mm_anchor_check(do.call(.mm_fit, args), paste("tied", dist, opt))
    }
  }
  fit <- .mm_fit(dat, model = "spfa", distribution = "weibull", aux_by = ".trt",
                 intercepts = "treatment", optimization = "all")
  pseudo <- fit$data$agd$pseudo_ipd
  expect_lt(fit$stan_data$n_agd, nrow(pseudo))
  n_ipd <- fit$stan_data$n_ipd
  arms <- unique(sprintf("study %s, treatment %s", pseudo$.study, pseudo$.trt))
  for (unit in c("observation", "arm", "study", "aggregate")) {
    res <- .mm_invariants(fit, unit, "tied weibull")
    if (unit == "arm") {
      # Every matched arm is named by the arm of the data it holds.
      mm <- res$moment_match[res$moment_match$unit > n_ipd, ]
      expect_identical(mm$label, arms[mm$unit - n_ipd])
    }
    # All the aggregate data alone inform B's and C's intercepts and shapes;
    # no other unit informs a parameter alone.
    mm <- res$moment_match
    flag <- if (unit == "aggregate") paste(
      "the intercept of treatment B", "the intercept of treatment C",
      "the baseline shape of treatment B", "the baseline shape of treatment C",
      sep = "; "
    ) else ""
    expect_identical(mm$sole_informer,
                     ifelse(mm$unit > n_ipd & unit == "aggregate", flag, ""),
                     info = unit)
  }
})

test_that("a refit samples the posterior without the unit and checks its estimate", {
  skip_on_cran()
  skip_if_not_installed("loo")
  # Row 4 of 200 disagrees with the other rows; its leave-one-out density by
  # quadrature on these data is -8.4577 (the earlier refit studies).
  fit <- .mm_fit(.mm_binary_data(r4 = 100), model = "spfa")
  i <- fit$stan_data$n_ipd + 4L
  msgs <- character(0)
  res <- withCallingHandlers(
    suppressWarnings(calculate_loo(
      fit, moment_match = list(refit = i, refit_iter = 4000L,
                               refit_seed = 2026L, refit_adapt_delta = 0.99)
    )),
    message = function(m) {
      msgs <<- c(msgs, conditionMessage(m))
      invokeRestart("muffleMessage")
    }
  )
  rf <- res$refit
  expect_identical(rf$unit, i)
  expect_lt(rf$identity, 1e-8)
  expect_identical(rf$result, "refitted")
  expect_identical(res$moment_match$status[res$moment_match$unit == i], "refitted")
  expect_identical(rf$divergent, 0)
  expect_lte(rf$rhat, 1.01)
  expect_lt(abs(rf$elpd - (-8.4577)), 0.1 + 4 * rf$mcse)
  expect_equal(unname(res$pointwise[i, "elpd_loo"]), rf$elpd)
  expect_match(paste(msgs, collapse = " "), "Refitted without the unit", fixed = TRUE)
})
