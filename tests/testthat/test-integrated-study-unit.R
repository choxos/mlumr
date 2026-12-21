# The study unit under hierarchical intercepts: each study's intercepts are
# integrated over the between-study distribution. The quadrature is checked
# with row likelihoods given as R functions; the grouping and the program's
# evaluation on fits whose draws come from the program's own generated
# quantities (helper-several-estimands.R), so nothing is sampled.

# log integral phi(z) exp(f(m + tau z)) dz by stats::integrate(), on the
# range where the integrand is within exp(-60) of its maximum.
.isu_reference <- function(f, m, tau) {
  h <- function(z) f(m + tau * z) + stats::dnorm(z, log = TRUE)
  grid <- seq(-40, 40, by = 0.002)
  i <- which.max(h(grid))
  mode <- stats::optimize(h, grid[max(1L, i - 2L)] + c(0, 0.008),
                          maximum = TRUE, tol = 1e-12)$maximum
  top <- h(mode)
  zz <- mode + seq(-30, 30, length.out = 20001)
  keep <- range(zz[h(zz) > top - 60])
  top + log(stats::integrate(function(z) exp(h(z) - top), keep[1], keep[2],
                             subdivisions = 2000L, rel.tol = 1e-13,
                             abs.tol = 0)$value)
}

# Draws of the treatment mean and tau, and arms given as functions of the
# intercept: Bernoulli logit patients, a binomial aggregate row whose
# probability is averaged over its integration points, a small arm with
# two events, and an arm of 5000 patients that informs its intercept far
# better than tau does, so its mass lies far in the tail of phi.
.isu_arms <- function() {
  withr::local_seed(2026)
  bern <- function(k, n) {
    function(mu) {
      k * stats::plogis(mu, log.p = TRUE) +
        (n - k) * stats::plogis(-mu, log.p = TRUE)
    }
  }
  x_int <- stats::qnorm(seq(0.5, 31.5) / 32)
  list(
    f = list(
      bern(45, 150),
      function(mu) {
        p <- vapply(mu, function(a) mean(stats::plogis(a + 0.5 * x_int)), 0)
        stats::dbinom(60, 200, p, log = TRUE)
      },
      bern(2, 30),
      bern(4000, 5000)
    ),
    m = stats::rnorm(40, -0.6, 0.25),
    tau = exp(stats::rnorm(40, log(0.3), 0.6))
  )
}

.isu_arm_ll <- function(arms) {
  function(z, rows = seq_len(nrow(z))) {
    mu <- arms$m[rows] + arms$tau[rows] * z
    matrix(vapply(seq_along(arms$f), function(a) arms$f[[a]](mu[, a]),
                  numeric(nrow(z))), nrow(z))
  }
}

test_that("Gauss-Hermite rules integrate polynomials against exp(-x^2)", {
  for (n in c(1L, 5L, 17L, 25L)) {
    rule <- .gauss_hermite(n)
    for (k in 0:(n - 1L)) {
      expect_equal(sum(exp(rule$log_w) * rule$x^(2 * k)), gamma(k + 0.5),
                   tolerance = 1e-10, info = paste(n, k))
    }
    expect_equal(sum(exp(rule$log_w) * rule$x), 0, tolerance = 1e-12)
  }
})

test_that("arm integrals match stats::integrate() where phi has no mass", {
  arms <- .isu_arms()
  n_arms <- length(arms$f)
  m <- matrix(arms$m, length(arms$m), n_arms)
  # Starts far from every arm's integrand, as the stored draws can be.
  got <- .integrate_arms(.isu_arm_ll(arms), m, arms$tau, rep(3, n_arms),
                         rep(1, n_arms))
  ref <- vapply(seq_len(n_arms), function(a) {
    vapply(seq_along(arms$m), function(d) {
      .isu_reference(arms$f[[a]], arms$m[d], arms$tau[d])
    }, numeric(1))
  }, numeric(length(arms$m)))
  expect_lt(max(abs(got - ref)), 1e-6)
  # The large arm's integrand sits, for most draws, two or more SDs of phi
  # from zero.
  expect_gt(stats::median(abs(stats::qlogis(0.8) - arms$m) / arms$tau), 2)
  # A rule on phi alone, with the same nodes, misses it.
  rule <- .gauss_hermite(.study_unit_nodes)
  on_phi <- vapply(seq_along(arms$m), function(d) {
    v <- rule$log_w + arms$f[[4]](arms$m[d] + arms$tau[d] * sqrt(2) * rule$x)
    max(v) + log(sum(exp(v - max(v)))) - 0.5 * log(pi)
  }, numeric(1))
  expect_gt(max(abs(on_phi - ref[, 4])), 1)
})

test_that("a Gaussian arm is integrated exactly", {
  withr::local_seed(2026)
  n_draws <- 30
  y <- stats::rnorm(50, 1, 1)
  m <- matrix(stats::rnorm(n_draws, 0, 0.3), n_draws, 1)
  tau <- stats::runif(n_draws, 0.05, 4)
  sigma <- stats::runif(n_draws, 0.7, 1.3)
  arm_ll <- function(z, rows = seq_len(nrow(z))) {
    mu <- m[rows] + tau[rows] * z
    matrix(vapply(seq_along(rows), function(i) {
      sum(stats::dnorm(y, mu[i], sigma[rows[i]], log = TRUE))
    }, numeric(1)))
  }
  got <- .integrate_arms(arm_ll, m, tau, 0, 1, n_nodes = 3L)
  exact <- vapply(seq_len(n_draws), function(d) {
    .isu_gaussian_arm(y - m[d], sigma[d]^2, tau[d])
  }, numeric(1))
  expect_lt(max(abs(got - exact)), 1e-9)
})

# One binomial arm under the logit link, `y` events of `n`, as a function of
# `z`, and the log of its integral against phi by stats::integrate() split
# at the integrand's mode, found on a grid wide enough for every case here.
.isu_binomial_arm <- function(y, n, m, tau) {
  function(z, rows = seq_len(nrow(z))) {
    matrix(stats::dbinom(y, n, stats::plogis(m + tau * z), log = TRUE),
           nrow(z))
  }
}

.isu_binomial_reference <- function(y, n, m, tau) {
  h <- function(z) {
    stats::dbinom(y, n, stats::plogis(m + tau * z), log = TRUE) +
      stats::dnorm(z, log = TRUE)
  }
  grid <- seq(-400, 400, length.out = 400001)
  hg <- h(grid)
  top <- max(hg)
  mode <- grid[which.max(hg)]
  f <- function(z) {
    v <- exp(h(z) - top)
    v[!is.finite(v)] <- 0
    v
  }
  part <- function(a, b) {
    stats::integrate(f, a, b, rel.tol = 1e-13, abs.tol = 0,
                     subdivisions = 2000L)$value
  }
  top + log(part(mode - 40, mode) + part(mode, mode + 40))
}

.isu_binomial_start <- function(y, n) {
  p <- (y + 0.5) / (n + 1)
  c(start = stats::qlogis(p), spacing = 1 / sqrt((n + 1) * p * (1 - p)))
}

test_that("the mode is found where it lies far in the tail of phi", {
  # 5000 events of 5000 patients, treatment mean -4 and tau 0.05: the
  # integrand's mode is near z = 90, far from the arm's own logit.
  st <- .isu_binomial_start(5000, 5000)
  got <- .integrate_arms(.isu_binomial_arm(5000, 5000, -4, 0.05),
                         matrix(-4), 0.05, st[["start"]], st[["spacing"]])
  expect_lt(abs(as.numeric(got) -
                  .isu_binomial_reference(5000, 5000, -4, 0.05)), 1e-8)
  expect_false(any(attr(got, "unconverged")))
  # Too few rounds to find it: the arm is flagged, not integrated silently.
  short <- .integrate_arms(.isu_binomial_arm(5000, 5000, -4, 0.05),
                           matrix(-4), 0.05, st[["start"]], st[["spacing"]],
                           max_rounds = 2L)
  expect_true(attr(short, "unconverged")[1, 1])
})

test_that("an arm whose mode is not found is refused by study", {
  fit <- .isu_strata_fit("hierarchical", n_draws = 5L)
  integrate_arms <- .integrate_arms
  local_mocked_bindings(.integrate_arms = function(...) {
    out <- integrate_arms(...)
    attr(out, "unconverged")[2, 1] <- TRUE
    out
  }, .package = "mlumr")
  arm1 <- fit$data$arms$study[fit$data$arms$arm == 1]
  expect_error(suppressMessages(calculate_loo(fit, unit = "study")),
               sprintf(paste0(
                 "calculate_loo() cannot compute `unit = \"study\"` for this ",
                 "fit, whose study intercepts are integrated with the fit's ",
                 "own Stan program: the mode of the integral over the ",
                 "intercepts of study %s was not found at 1 draw(s)"
               ), arm1), fixed = TRUE)
})

test_that("arms whose events are all or none are integrated to the stated accuracy", {
  # The worst errors measured for such arms (the help of calculate_loo()):
  # about 3e-6 at tau 2 and 1.2e-3 at tau 6, for a logit arm of 15 patients.
  for (yn in list(c(15, 15), c(0, 15), c(1, 200))) {
    st <- .isu_binomial_start(yn[1], yn[2])
    for (tau in c(2, 6)) {
      for (m in c(-4, 0, 4)) {
        got <- .integrate_arms(.isu_binomial_arm(yn[1], yn[2], m, tau),
                               matrix(m), tau, st[["start"]],
                               st[["spacing"]])
        err <- abs(as.numeric(got) -
                     .isu_binomial_reference(yn[1], yn[2], m, tau))
        expect_lt(err, if (tau == 2) 5e-6 else 2e-3,
                  label = paste(yn[1], yn[2], tau, m))
        expect_false(any(attr(got, "unconverged")))
      }
    }
  }
})

test_that("each row's term reads its own arm's intercept only, in every program", {
  for (family in c("binomial", "normal", "poisson", "negbinomial")) {
    fit <- .estimand_fit(family, "hierarchical", n_draws = 3L,
                         sim = .sim_strata(family))
    model <- .loo_mm_model(fit)
    u <- .loo_mm_unconstrain(model, .loo_mm_draws(fit, model))
    base <- .loo_mm_log_lik(model, fit, u)
    arm_of_col <- c(fit$layout$mu_ipd, fit$layout$mu_agd)
    for (a in seq_len(fit$stan_data$n_mu)) {
      moved <- u
      z <- match(sprintf("z_mu.%d", a), model$pars)
      moved[, z] <- moved[, z] + 0.7
      changed <- colSums(.loo_mm_log_lik(model, fit, moved) != base) > 0
      expect_identical(which(changed), which(arm_of_col == a),
                       info = paste(family, a))
    }
  }
})

test_that("the program's study terms match the normal closed form", {
  # An arm of patients (S1, S3), arms of one aggregate row, an arm of two
  # rows (S2, S6) and a study with arms of two treatments (S5).
  fit <- .estimand_fit("normal", "hierarchical", n_draws = 25L,
                       sim = .sim_strata("normal"))
  units <- .log_lik_units(fit, "study")
  got <- suppressMessages(.log_lik_by_unit(fit, "study"))
  expect_identical(dim(got), c(25L, length(units$groups)))
  expect_lt(max(abs(got - .isu_normal_closed_form(fit))), 1e-8)
  # The integrated terms differ from the conditional ones.
  conditional <- vapply(units$groups, function(g) {
    rowSums(units$log_lik[, g, drop = FALSE])
  }, numeric(25))
  expect_gt(max(abs(got - conditional)), 1)
})

test_that("calculate_loo() and calculate_waic() score the integrated terms", {
  skip_if_not_installed("loo")
  fit <- .estimand_fit("binomial", "hierarchical", n_draws = 60L,
                       sim = .sim_strata("binomial"))
  integrated <- suppressMessages(.log_lik_by_unit(fit, "study"))
  r_eff <- .relative_eff_from_log_lik(integrated, .chain_id(fit))
  expect_message(
    res <- suppressWarnings(calculate_loo(fit, unit = "study")),
    "each study's intercepts are integrated over the between-study",
    fixed = TRUE
  )
  expect_identical(res, suppressWarnings(loo::loo(integrated, r_eff = r_eff)))
  expect_identical(nrow(res$pointwise), nrow(fit$data$studies))
  expect_message(
    waic <- suppressWarnings(calculate_waic(fit, unit = "study")),
    "predictive density of its data as a new study of the same treatments",
    fixed = TRUE
  )
  expect_identical(waic, suppressWarnings(loo::waic(integrated)))
  # The other units still read the conditional terms.
  for (unit in c("observation", "arm", "aggregate")) {
    ll <- .log_lik_by_unit(fit, unit)
    expect_identical(
      suppressWarnings(calculate_loo(fit, unit = unit)),
      suppressWarnings(loo::loo(ll, r_eff = .relative_eff_from_log_lik(
        ll, .chain_id(fit)
      ))), info = unit
    )
  }
})

test_that("the refusals in front of the integrated study unit keep their texts", {
  skip_if_not_installed("loo")
  # A has one study (S1), B three, C two.
  dat <- suppressMessages(combine_data(
    ipd = list(.net_ipd("A", "S1", 30), .net_ipd("B", "S3", 20)),
    agd = list(.net_agd(rbind(.net_agd_frame("B", "S4", 0.1, 0.5),
                              .net_agd_frame("C", "S5", 0.2, 0.4),
                              .net_agd_frame("C", "S6", -0.1, 0.3),
                              .net_agd_frame("B", "S6", 0.3, 0.6))))
  ))
  dat <- do.call(.net_integrate, c(list(dat), .net_distr()))
  single <- .estimand_fit("binomial", "hierarchical", sim = list(data = dat))
  for (f in c("calculate_loo", "calculate_waic")) {
    expect_error(get(f)(single, unit = "study"),
                 paste0("`unit = \"study\"` is not available in ", f, "(): A ",
                        "has only one study, so leaving it out leaves the ",
                        "treatment's intercept to its prior"), fixed = TRUE)
  }
  expect_error(calculate_loo(.isu_strata_fit("study"), unit = "study"),
               paste0("under intercepts = \"study\" each study's intercepts ",
                      "are informed by that study alone, so leaving it out ",
                      "leaves them to their prior and the criterion would ",
                      "score a prediction from the prior, not from the other ",
                      "studies. The study unit is offered under intercepts = ",
                      "\"treatment\" and \"hierarchical\"."),
               fixed = TRUE)
  zero <- .isu_strata_fit("hierarchical")
  zero$stan_data$agd_family <- 2L
  expect_error(calculate_loo(zero, unit = "study"),
               "calculate_loo() cannot compute PSIS-LOO for this fit",
               fixed = TRUE)
  expect_error(suppressWarnings(calculate_waic(zero, unit = "study")),
               "WAIC reads the full posterior only", fixed = TRUE)
})

test_that("a fit the installed program does not reproduce is refused for the unit", {
  fit <- .isu_strata_fit("hierarchical")
  off <- fit
  off$draws[["log_lik_agd[2]"]] <- off$draws[["log_lik_agd[2]"]] + 1e-3
  expect_error(suppressMessages(calculate_waic(off, unit = "study")),
               paste0("calculate_waic() cannot compute `unit = \"study\"` for ",
                      "this fit, whose study intercepts are integrated with ",
                      "the fit's own Stan program: the installed program ",
                      "mlumr_binary does not reproduce the pointwise log ",
                      "likelihood"), fixed = TRUE)
  lack <- fit
  lack$stan_data$trt_of_mu <- NULL
  expect_error(suppressMessages(calculate_loo(lack, unit = "study")),
               paste0("its stored Stan data lack trt_of_mu, which the ",
                      "installed program mlumr_binary declares, so the fit ",
                      "was made by an earlier version of mlumr. Refit with ",
                      "this version for the study unit, or use another unit."),
               fixed = TRUE)
  gone <- fit
  gone$draws[["tau[1]"]] <- NULL
  expect_error(suppressMessages(calculate_loo(gone, unit = "study")),
               "does not store the draws of tau[1], which the study unit reads",
               fixed = TRUE)
  # Moment matching keeps its own words.
  expect_error(suppressMessages(calculate_loo(gone, moment_match = TRUE,
                                              unit = "study")),
               "calculate_loo() cannot compute `unit = \"study\"`",
               fixed = TRUE)
})

test_that("compare_models() ranks treatment and hierarchical intercepts by study", {
  skip_if_not_installed("loo")
  treat <- .isu_strata_fit("treatment", n_draws = 60L)
  hier <- .isu_strata_fit("hierarchical", n_draws = 60L)
  msgs <- character(0)
  for (criterion in c("loo", "waic")) {
    utils::capture.output(cmp <- withCallingHandlers(
      suppressWarnings(compare_models(treatment = treat, hierarchical = hier,
                                      criterion = criterion, unit = "study")),
      message = function(m) {
        msgs <<- c(msgs, conditionMessage(m))
        invokeRestart("muffleMessage")
      }
    ))
    expect_s3_class(cmp, "compare.loo")
    expect_identical(nrow(cmp), 2L)
  }
  expect_match(msgs, "Under unit = \"study\" a held-out study's intercepts",
               all = FALSE, fixed = TRUE)
  # Fits under study intercepts are still refused by name.
  expect_error(compare_models(a = hier, b = .isu_strata_fit("study"),
                              criterion = "loo", unit = "study"),
               "compare_models() cannot use `unit = \"study\"` for b",
               fixed = TRUE)
})

# Reconstructed survival data of several treatments, with tied times so that
# the program stores one aggregate term per tied row: A in S1 (patients) and
# S4, B in S2 and S5, C in S3 and S6.
.isu_survival_data <- function() {
  dat <- .sim_survival_several("replicated")
  dat$agd$pseudo_ipd$.time <- ceiling(dat$agd$pseudo_ipd$.time)
  dat
}

test_that("survival study units follow each pseudo-individual's study", {
  dat <- .isu_survival_data()
  study_of_col <- c(dat$ipd$data$.study, dat$agd$pseudo_ipd$.study)
  expected <- lapply(dat$studies$study, function(s) which(study_of_col == s))
  fits <- list(
    hierarchical = .surv_several_fit(dat, intercepts = "hierarchical",
                                     prior_het = prior_normal(0, 0.5)),
    treatment = .surv_several_fit(dat, intercepts = "treatment",
                                  aux_by = ".trt")
  )
  for (nm in names(fits)) {
    fit <- .isu_survival_draws(fits[[nm]], 4L)
    expect_false(.tieagg_rows_are_original(fit$stan_data))
    expect_identical(.log_lik_units(fit, "study")$groups, expected, info = nm)
  }
})

test_that("survival terms read their own arm's intercept, and integrate per arm", {
  dat <- .isu_survival_data()
  for (dist in c("weibull", "mspline")) {
    args <- list(dat, intercepts = "hierarchical",
                 prior_het = prior_normal(0, 0.5), distribution = dist)
    if (dist == "mspline") args$n_knots <- 3
    fit <- .isu_survival_draws(do.call(.surv_several_fit, args), 3L)
    model <- .loo_mm_model(fit)
    u <- .loo_mm_unconstrain(model, .loo_mm_draws(fit, model))
    base <- .loo_mm_log_lik(model, fit, u)
    lay <- fit$layout
    arm_of_col <- c(lay$arm_ipd, lay$arm_agd_lik)
    sd <- fit$stan_data
    for (a in seq_len(sd$n_mu)) {
      moved <- u
      z <- match(sprintf("z_mu.%d", a), model$pars)
      moved[, z] <- moved[, z] + 0.7
      changed <- colSums(.loo_mm_log_lik(model, fit, moved) != base) > 0
      expect_identical(which(changed), which(arm_of_col == lay$mu$arm[a]),
                       info = paste(dist, a))
    }
    # Each arm's log integral at one draw against stats::integrate() of the
    # program's terms over the arm's z.
    arms <- attr(.study_integrated(model, fit, u[1, , drop = FALSE]), "arms")
    for (a in seq_len(sd$n_mu)) {
      cols <- arm_of_col == lay$mu$arm[a]
      h <- function(zz) {
        uu <- u[rep(1L, length(zz)), , drop = FALSE]
        uu[, match(sprintf("z_mu.%d", a), model$pars)] <- zz
        rowSums(.loo_mm_log_lik(model, fit, uu)[, cols, drop = FALSE]) +
          stats::dnorm(zz, log = TRUE)
      }
      mode <- stats::optimize(h, c(-30, 30), maximum = TRUE,
                              tol = 1e-10)$maximum
      top <- h(mode)
      ref <- top + log(stats::integrate(function(zz) exp(h(zz) - top),
                                        mode - 10, mode + 10,
                                        rel.tol = 1e-11)$value)
      expect_lt(abs(arms[1, a] - ref), 1e-8, label = paste(dist, a))
    }
  }
})

test_that("calculate_loo() and moment matching take the survival study unit", {
  skip_if_not_installed("loo")
  fit <- .isu_survival_draws(.surv_several_fit(
    .isu_survival_data(), intercepts = "hierarchical",
    prior_het = prior_normal(0, 0.5)
  ), 40L)
  plain <- suppressWarnings(suppressMessages(calculate_loo(fit,
                                                           unit = "study")))
  expect_identical(nrow(plain$pointwise), 6L)
  k <- plain$diagnostics$pareto_k
  res <- suppressWarnings(suppressMessages(calculate_loo(
    fit, unit = "study",
    moment_match = list(k_threshold = sort(k, TRUE)[2L], max_iters = 2L)
  )))
  expect_true(which.max(k) %in% res$moment_match$unit)
  expect_true(all(is.finite(res$pointwise[, "elpd_loo"])))
})
