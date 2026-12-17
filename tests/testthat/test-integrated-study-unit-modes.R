# The study unit's integral over an arm's intercept when the integrand has
# more than one mode or a heavy side. The arms are R functions of the
# intercept (the row terms of the programs written out), so nothing is
# sampled; the reference is stats::integrate() on a dense grid, split at
# every extremum of the log integrand.

.modes_reference <- function(f, m, tau, lim = 30, step = 0.002) {
  psi <- function(z) {
    v <- f(m + tau * z) + stats::dnorm(z, log = TRUE)
    v[is.nan(v)] <- -Inf
    v
  }
  zz <- seq(-lim, lim, by = step)
  pz <- psi(zz)
  top <- max(pz)
  keep <- which(pz > top - 70)
  i <- seq(min(keep), max(keep))
  d <- diff(pz[i])
  turn <- which(diff(sign(d)) != 0) + 1L
  cuts <- sort(unique(c(zz[max(1L, min(keep) - 1L)], zz[i][turn],
                        zz[min(length(zz), max(keep) + 1L)])))
  g <- function(z) {
    v <- exp(psi(z) - top)
    v[!is.finite(v)] <- 0
    v
  }
  part <- function(a, b) {
    stats::integrate(g, a, b, rel.tol = 1e-13, abs.tol = 0,
                     subdivisions = 5000L)$value
  }
  parts <- vapply(seq_len(length(cuts) - 1L),
                  function(j) part(cuts[j], cuts[j + 1L]), numeric(1))
  # The mass of each mode, split at the minima between the maxima.
  maxima <- zz[i][which(diff(sign(d)) == -2) + 1L]
  minima <- zz[i][which(diff(sign(d)) == 2) + 1L]
  b <- c(cuts[1L], minima, cuts[length(cuts)])
  mass <- vapply(seq_len(length(b) - 1L),
                 function(j) part(b[j], b[j + 1L]), numeric(1))
  list(value = top + log(sum(parts)), modes = maxima,
       share = mass / sum(mass))
}

# One arm at one draw through the helper, from a start on the intercept
# scale.
.modes_integrate <- function(f, m, tau, start, ...) {
  arm_ll <- function(z, rows) matrix(f(m + tau * z), nrow(z))
  .integrate_arms(arm_ll, matrix(m), tau, start, 0.5 * tau, ...)
}

.lme <- function(x) {
  top <- apply(x, 1L, max)
  top + log(rowMeans(exp(x - top)))
}

# The arms: each family whose log likelihood is not concave in the
# intercept, at a setting with two modes.
.modes_cases <- function() {
  link <- list(
    logit = list(function(e) stats::plogis(e, log.p = TRUE),
                 function(e) stats::plogis(-e, log.p = TRUE)),
    probit = list(function(e) stats::pnorm(e, log.p = TRUE),
                  function(e) stats::pnorm(-e, log.p = TRUE)),
    cloglog = list(function(e) log1p(-exp(-exp(e))), function(e) -exp(e))
  )
  # A binomial row at the probability averaged over its points.
  binomial_row <- function(r, n, offs, lk) {
    function(mu) {
      eta <- outer(mu, offs, "+")
      lchoose(n, r) + r * .lme(lk[[1]](eta)) + (n - r) * .lme(lk[[2]](eta))
    }
  }
  # Three ordered categories at logit cuts 0 and 1, averaged over two
  # equally weighted points.
  ordered <- function(mu) {
    vapply(mu, function(a) {
      eta <- a + c(-3, 3)
      p1 <- mean(stats::plogis(-eta))
      p3 <- mean(1 - stats::plogis(1 - eta))
      10 * log(p1) + 10 * log(1 - p1 - p3) + 10 * log(p3) +
        lfactorial(30) - 3 * lfactorial(10)
    }, numeric(1))
  }
  # Survival pseudo-individuals under the exponential: each row's density
  # averaged over the arm's points.
  pseudo <- function(n_events, offs) {
    function(mu) {
      eta <- outer(mu, offs, "+")
      n_events * .lme(eta - exp(eta))
    }
  }
  # Log-logistic patients censored at `t` who entered at `entry`.
  delayed <- function(n, t, entry, shape) {
    function(mu) {
      n * (log1p(exp(shape * (log(entry) - mu))) -
             log1p(exp(shape * (log(t) - mu))))
    }
  }
  list(
    list(name = "three ordered categories", f = ordered, m = 0.5, tau = 2),
    list(name = "binomial row, logit", m = 0, tau = sqrt(0.5),
         f = binomial_row(600, 1000, c(-6, 6), link$logit)),
    list(name = "binomial row, probit", m = 0, tau = 0.8,
         f = binomial_row(600, 1000, c(-6, 6), link$probit)),
    list(name = "binomial row, cloglog", m = 0, tau = 0.7,
         f = binomial_row(600, 1000, c(-6, 6), link$cloglog)),
    list(name = "normal row, log link", m = -5, tau = 3,
         f = function(mu) stats::dnorm(1, exp(mu), 0.5, log = TRUE)),
    list(name = "survival pseudo-individuals", m = 0, tau = 1.5,
         f = pseudo(5, c(-3, 3))),
    list(name = "log-logistic patients with delayed entry", m = 0, tau = 1.5,
         f = delayed(10, 10, 9, 2))
  )
}

test_that("integrands of two modes are integrated right from any start", {
  for (case in .modes_cases()) {
    ref <- .modes_reference(case$f, case$m, case$tau)
    # Two modes, the smaller holding a real share of the mass.
    expect_gte(sum(ref$share > 1e-3), 2L, label = case$name)
    # Starts at each mode and between them.
    starts <- case$m + case$tau * c(ref$modes, mean(ref$modes[1:2]))
    for (st in starts) {
      got <- .modes_integrate(case$f, case$m, case$tau, st)
      expect_lt(abs(as.numeric(got) - ref$value), 1e-8,
                label = paste(case$name, "from", round(st, 2)))
      expect_true(attr(got, "composite")[1, 1], label = case$name)
      expect_false(attr(got, "unresolved")[1, 1], label = case$name)
      expect_false(attr(got, "unconverged")[1, 1], label = case$name)
    }
  }
  # The example's integral, as stats::integrate() gives it.
  ref <- .modes_reference(.modes_cases()[[1]]$f, 0.5, 2)
  expect_equal(ref$value, -11.78386, tolerance = 1e-6)
})

test_that("mass outside the rule's span is found by the scan", {
  # A narrow normal likelihood far in the tail of phi above a flat floor:
  # the rules at the peak agree, and the floor's mass under phi, near
  # z = 0, lies outside their span.
  f <- function(mu) {
    a <- -(mu - 7.5)^2 / (2 * 0.05^2)
    pmax(a, -41) + log1p(exp(-abs(a + 41)))
  }
  ref <- .modes_reference(f, 0, 1, lim = 40, step = 0.0005)
  expect_gt(min(ref$share), 1e-5)
  got <- .modes_integrate(f, 0, 1, 7.5)
  expect_lt(abs(as.numeric(got) - ref$value), 1e-8)
  expect_true(attr(got, "composite")[1, 1])
  # Without the scan the rule is accepted and misses that mass.
  blind <- .modes_integrate(f, 0, 1, 7.5, scan = FALSE)
  expect_lt(attr(blind, "gap")[1, 1], 1e-12)
  expect_false(attr(blind, "composite")[1, 1])
  expect_gt(abs(as.numeric(blind) - ref$value), 1e-5)
})

test_that("an arm whose integrand is flat on one side is integrated right", {
  # No events in 15 patients under logit: the integrand falls off like phi
  # on one side and steeply on the other, where the rule at the mode was
  # off by up to 1e-3.
  f <- function(mu) stats::dbinom(0, 15, stats::plogis(mu), log = TRUE)
  for (tau in c(4, 6)) {
    for (m in c(-4, 0)) {
      ref <- .modes_reference(f, m, tau)
      expect_identical(sum(ref$share > 1e-12), 1L)
      got <- .modes_integrate(f, m, tau, stats::qlogis(0.5 / 16))
      expect_lt(abs(as.numeric(got) - ref$value), 1e-8,
                label = paste(tau, m))
      expect_true(attr(got, "composite")[1, 1])
    }
  }
})

test_that("an arm the composite rule cannot resolve is flagged, not returned", {
  # A likelihood with a ripple far finer than any panel: the composite rule
  # never agrees with its doubled rule.
  f <- function(mu) {
    stats::dbinom(3, 10, stats::plogis(mu), log = TRUE) + 0.01 * sin(1e4 * mu)
  }
  got <- .modes_integrate(f, 0, 1, 0)
  expect_true(attr(got, "composite")[1, 1])
  expect_true(attr(got, "unresolved")[1, 1])
  expect_false(attr(got, "unconverged")[1, 1])
})

test_that("an unresolved arm is refused by study", {
  fit <- .isu_strata_fit("hierarchical", n_draws = 5L)
  integrate_arms <- .integrate_arms
  local_mocked_bindings(.integrate_arms = function(...) {
    out <- integrate_arms(...)
    attr(out, "unresolved")[3, 1] <- TRUE
    out
  }, .package = "mlumr")
  arm1 <- fit$data$arms$study[fit$data$arms$arm == 1]
  expect_error(suppressMessages(calculate_loo(fit, unit = "study")),
               sprintf(paste0(
                 "the integral over the intercepts of study %s has mass the ",
                 "Gauss-Hermite rule does not cover (a second mode or a heavy ",
                 "side) at 1 draw(s)"
               ), arm1), fixed = TRUE)
})

test_that("the fixture fits stay on the rule, and only some are scanned", {
  integrate_arms <- .integrate_arms
  seen <- NULL
  local_mocked_bindings(.integrate_arms = function(...) {
    out <- integrate_arms(...)
    seen <<- list(scan = list(...)$scan, composite = attr(out, "composite"),
                  passes = attr(out, "passes"))
    out
  }, .package = "mlumr")
  for (family in c("binomial", "normal", "poisson", "negbinomial")) {
    fit <- .estimand_fit(family, "hierarchical", n_draws = 10L,
                         sim = .sim_strata(family))
    model <- .loo_mm_model(fit)
    u <- .loo_mm_unconstrain(model, .loo_mm_draws(fit, model))
    .study_integrated(model, fit, u)
    expect_false(any(seen$composite), label = family)
    # Binomial rows at averaged probabilities are scanned; the others are
    # concave in the intercept.
    expect_identical(seen$scan, family == "binomial", label = family)
  }
  # Survival pseudo-individuals are scanned; a point of the scan in the
  # steep tail of an arm's own mode does not send it to the composite rule.
  dat <- .sim_survival_several("replicated")
  dat$agd$pseudo_ipd$.time <- ceiling(dat$agd$pseudo_ipd$.time)
  fit <- .isu_survival_draws(.surv_several_fit(
    dat, intercepts = "hierarchical",
    prior_het = prior_normal(0, 0.5), distribution = "mspline", n_knots = 3
  ), 20L)
  model <- .loo_mm_model(fit)
  u <- .loo_mm_unconstrain(model, .loo_mm_draws(fit, model))
  .study_integrated(model, fit, u)
  expect_true(seen$scan)
  expect_false(any(seen$composite))
})

test_that("log-concave fits are told apart from the others", {
  obj <- function(family, ...) list(family = family, stan_data = list(...))
  expect_true(.study_unit_log_concave(obj("normal", link = 1L)))
  expect_false(.study_unit_log_concave(obj("normal", link = 2L)))
  # Binary patients only, or with Poisson rows.
  expect_true(.study_unit_log_concave(obj("binomial", link = 2L,
                                          n_agd_rows = 0L, agd_family = 1L)))
  expect_true(.study_unit_log_concave(obj("binomial", link = 3L,
                                          n_agd_rows = 4L, agd_family = 3L)))
  # Binomial rows at averaged probabilities under every link.
  for (lk in 1:3) {
    expect_false(.study_unit_log_concave(obj("binomial", link = lk,
                                             n_agd_rows = 4L,
                                             agd_family = 1L)))
  }
  # Exact rows: concave under logit only.
  expect_true(.study_unit_log_concave(obj("binomial", link = 1L,
                                          n_agd_rows = 4L, agd_family = 6L)))
  expect_false(.study_unit_log_concave(obj("binomial", link = 2L,
                                           n_agd_rows = 4L, agd_family = 6L)))
  # Count rows; binary rows read by a count program (cloglog).
  for (fam in c("poisson", "negbinomial")) {
    expect_true(.study_unit_log_concave(obj(fam, link = 1L, n_agd_rows = 4L,
                                            agd_family = 4L)))
    expect_false(.study_unit_log_concave(obj(fam, link = 1L, n_agd_rows = 4L,
                                             agd_family = 6L)))
  }
  # Survival: pseudo-individuals, and delayed entry beyond proportional
  # hazards.
  surv <- function(distribution, n_agd, delay) {
    list(family = "survival", distribution = distribution,
         stan_data = list(n_agd = n_agd, ipd_delay_time = delay))
  }
  expect_false(.study_unit_log_concave(surv("weibull", 10L, 0)))
  expect_true(.study_unit_log_concave(surv("weibull", 0L, c(0, 1))))
  expect_true(.study_unit_log_concave(surv("weibull-aft", 0L, c(0, 1))))
  expect_true(.study_unit_log_concave(surv("loglogistic", 0L, c(0, 0))))
  expect_false(.study_unit_log_concave(surv("loglogistic", 0L, c(0, 1))))
  expect_true(.study_unit_log_concave(surv("mspline", 0L, NULL)))
})
