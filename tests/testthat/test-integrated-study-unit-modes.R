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

test_that("pseudo-individuals with two narrow modes are integrated right", {
  # Twenty exponential events at t = 1 over points at log hazard offsets
  # -4 and 4, tau = 6: the likelihood has two modes as narrow as each
  # other, about 0.04 wide in z and 1.3 apart, so from either mode the other
  # lies outside the rule's span and between the points of the fixed grid.
  # The rule and the fixed grid alone were off by up to 0.70.
  f <- function(mu) {
    eta <- outer(mu, c(-4, 4), "+")
    20 * .lme(eta - exp(eta))
  }
  for (m in c(-4, 0, 4)) {
    ref <- .modes_reference(f, m, 6, lim = 20, step = 0.0002)
    expect_gte(sum(ref$share > 0.2), 2L)
    for (st in m + 6 * ref$modes) {
      got <- .modes_integrate(f, m, 6, st, fine = TRUE)
      expect_lt(abs(as.numeric(got) - ref$value), 1e-8,
                label = paste(m, round(st, 2)))
      expect_true(attr(got, "composite")[1, 1])
      expect_false(attr(got, "over_budget")[1, 1])
    }
  }
  # At the found mode's own width the fixed grid misses the other mode.
  blind <- .modes_integrate(f, 0, 6, -3.99)
  expect_gt(abs(as.numeric(blind) -
                  .modes_reference(f, 0, 6, lim = 20, step = 0.0002)$value),
            0.5)
})

test_that("a scan beyond its budget is flagged, and refused by study", {
  # 2000 events: the found mode is about 0.004 wide, so the scan would take
  # some 2000 points.
  f <- function(mu) {
    eta <- outer(mu, c(-4, 4), "+")
    2000 * .lme(eta - exp(eta))
  }
  got <- .modes_integrate(f, 0, 6, 3.6, fine = TRUE)
  expect_true(attr(got, "over_budget")[1, 1])
  expect_false(attr(got, "composite")[1, 1])
  expect_lt(attr(got, "passes"), 100)
  fit <- .isu_strata_fit("hierarchical", n_draws = 5L)
  integrate_arms <- .integrate_arms
  local_mocked_bindings(.integrate_arms = function(...) {
    out <- integrate_arms(...)
    attr(out, "over_budget")[2, 1] <- TRUE
    out
  }, .package = "mlumr")
  arm1 <- fit$data$arms$study[fit$data$arms$arm == 1]
  expect_error(suppressMessages(calculate_loo(fit, unit = "study")),
               sprintf(paste0(
                 "the integral over the intercepts of study %s may have a ",
                 "second mode as narrow as the one found, and the scan that ",
                 "looks for it at a step tied to that width would take more ",
                 "than 400 evaluations at 1 draw(s)"
               ), arm1), fixed = TRUE)
})

test_that("arms whose likelihood is unimodal are told apart from the others", {
  obj <- function(family, ...) list(family = family, stan_data = list(...))
  # Columns: two patients of arm 1, then rows: one of arm 2, two of arm 3.
  arm_of_col <- c(1L, 1L, 2L, 3L, 3L)
  um <- function(o) .study_unit_unimodal_arms(o, arm_of_col, 2L)
  expect_identical(um(obj("binomial", n_mu = 3L, link = 2L, n_agd_rows = 3L,
                          agd_family = 1L)), c(TRUE, TRUE, FALSE))
  expect_identical(um(obj("binomial", n_mu = 3L, link = 2L, n_agd_rows = 3L,
                          agd_family = 6L)), c(TRUE, FALSE, FALSE))
  expect_identical(um(obj("poisson", n_mu = 3L, link = 1L, n_agd_rows = 3L,
                          agd_family = 1L)), c(TRUE, TRUE, FALSE))
  expect_identical(um(obj("normal", n_mu = 3L, link = 2L, n_agd_rows = 3L)),
                   rep(TRUE, 3L))
  surv <- list(family = "survival", distribution = "loglogistic",
               stan_data = list(n_mu = 3L, n_agd = 3L,
                                ipd_delay_time = c(0, 1)))
  expect_identical(um(surv), rep(FALSE, 3L))
  surv$stan_data$ipd_delay_time <- c(0, 0)
  expect_identical(um(surv), c(TRUE, FALSE, FALSE))
  surv$distribution <- "weibull"
  surv$stan_data$ipd_delay_time <- c(0, 1)
  expect_identical(um(surv), c(TRUE, FALSE, FALSE))
  # Aggregate data alone: every column is a row's.
  surv$stan_data$ipd_delay_time <- numeric(0)
  expect_identical(.study_unit_unimodal_arms(surv, c(1L, 2L, 3L, 3L), 0L),
                   rep(FALSE, 3L))
  expect_identical(
    .study_unit_unimodal_arms(obj("binomial", n_mu = 3L, link = 2L,
                                  n_agd_rows = 4L, agd_family = 1L),
                              c(1L, 2L, 3L, 3L), 0L),
    c(TRUE, TRUE, FALSE)
  )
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
    seen <<- list(scan = list(...)$scan, fine = list(...)$fine,
                  composite = attr(out, "composite"),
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
    # Arms of two averaged binomial rows (S2, S6) get the finer scan.
    lay <- fit$layout
    rows <- tabulate(lay$mu$mu[match(.agd_lik_arms(lay), lay$mu$arm)],
                     fit$stan_data$n_mu)
    expect_identical(seen$fine, family == "binomial" & rows > 1L,
                     label = family)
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
  # Arms of pseudo-individuals get the finer scan, arms of patients none.
  expect_true(any(seen$fine))
  expect_false(all(seen$fine))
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
  # A joint subgroup arm, even beside no other rows or beside exact logit
  # rows.
  expect_false(.study_unit_log_concave(obj("binomial", link = 1L, G = 1L,
                                           n_agd_rows = 0L, agd_family = 1L)))
  expect_false(.study_unit_log_concave(obj("binomial", link = 1L, G = 1L,
                                           n_agd_rows = 2L, agd_family = 6L)))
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

test_that("a joint subgroup arm is integrated, with the finer scan", {
  # Data of the second shape with a joint arm of C in S3: every treatment
  # has two studies, so the study unit is offered under hierarchical
  # intercepts and reads the joint arm's `log_lik_joint` term.
  c_rows <- data.frame(
    trt = "C", study = "S3",
    sub = c(NA, "x1 < 0", "x1 >= 0", "x2 == 0", "x2 == 1"),
    n = c(120, 60, 60, 72, 48), r = c(40, 15, 25, 30, 10),
    x1_mean = c(0, NA, NA, NA, NA), x1_sd = c(1, NA, NA, NA, NA),
    x2_mean = c(0.4, NA, NA, NA, NA)
  )
  tables <- set_agd(c_rows, "trt", outcome_n = "n", outcome_r = "r",
                    cov_means = c("x1_mean", "x2_mean"),
                    cov_sds = c("x1_sd", NA), study = "study",
                    subgroup = "sub", subgroup_method = "joint")
  rows <- rbind(.net_agd_frame("B", "S4", 0.1, 0.5, n = 80, r = 30),
                .net_agd_frame("C", "S6", 0.2, 0.4, n = 90, r = 35))
  dat <- combine_data(
    ipd = list(.net_ipd("A", "S1", 30), .net_ipd("B", "S2", 20, shift = 0.3),
               .net_ipd("A", "S5", 25)),
    agd = list(.net_agd(rows), tables)
  )
  dat <- suppressWarnings(add_integration(
    dat, n_int = 64L, verbose = FALSE, cor = matrix(c(1, 0.3, 0.3, 1), 2L),
    cor_adjust = "none",
    x1 = distr(stats::qnorm, mean = x1_mean, sd = x1_sd),
    x2 = distr(qbern, prob = x2_mean)
  ))
  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  fit <- suppressWarnings(.several_fit(dat, model = "spfa",
                                       intercepts = "hierarchical",
                                       prior_het = prior_normal(0, 0.5)))
  fit <- .estimand_draws(fit, 3L)
  sd <- fit$stan_data
  expect_identical(sd$G, 1L)
  lay <- fit$layout
  arm_of_col <- c(lay$mu_ipd,
                  lay$mu$mu[match(.agd_lik_arms(lay), lay$mu$arm)])
  joint_arm <- arm_of_col[length(lay$mu_ipd) + sd$joint_row]
  expect_false(.study_unit_log_concave(fit))
  fine <- !.study_unit_unimodal_arms(fit, arm_of_col, length(lay$mu_ipd))
  expect_true(fine[joint_arm])
  # Each arm's log integral at one draw against stats::integrate() of the
  # program's terms over the arm's z.
  model <- .loo_mm_model(fit)
  u <- .loo_mm_unconstrain(model, .loo_mm_draws(fit, model))
  arms <- attr(.study_integrated(model, fit, u[1, , drop = FALSE]), "arms")
  for (a in seq_len(sd$n_mu)) {
    cols <- arm_of_col == a
    h <- function(zz) {
      uu <- u[rep(1L, length(zz)), , drop = FALSE]
      uu[, match(sprintf("z_mu.%d", a), model$pars)] <- zz
      rowSums(.loo_mm_log_lik(model, fit, uu)[, cols, drop = FALSE]) +
        stats::dnorm(zz, log = TRUE)
    }
    zz <- seq(-12, 12, by = 0.05)
    hz <- h(zz)
    top <- max(hz)
    keep <- range(zz[hz > top - 60])
    ref <- top + log(stats::integrate(function(x) exp(h(x) - top),
                                      keep[1] - 0.5, keep[2] + 0.5,
                                      rel.tol = 1e-12,
                                      subdivisions = 2000L)$value)
    expect_lt(abs(arms[1, a] - ref), 1e-8, label = paste("arm", a))
  }
})
