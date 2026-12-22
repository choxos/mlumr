# naive() and stc() on survival data of the second shape: the estimands of
# mlumr(), the two-treatment numbers with two treatments, and frequentist
# oracles on three treatments.

.surv_dists <- c("exponential", "weibull", "gompertz", "exponential-aft",
                 "weibull-aft", "lognormal", "loglogistic", "gamma",
                 "gengamma", "mspline", "pexp")

# The rows of each arm of a three-treatment fixture, as one data frame.
.surv_stack <- function(dat) {
  ipd <- dat$ipd$data
  pseudo <- dat$agd$pseudo_ipd
  cols <- c(".study", ".trt", ".time", ".status")
  out <- rbind(ipd[cols], pseudo[cols])
  out$arm <- factor(paste0(out$.study, out$.trt),
                    levels = unique(paste0(out$.study, out$.trt)))
  out$event <- as.integer(out$.status == 1L)
  out
}

test_that("naive() and stc() report the rows, effects and horizon of mlumr()", {
  dat <- .sim_survival_several("three")
  settings <- list(c("weibull", ".study"), c("weibull", "none"),
                   c("lognormal", ".study"), c("lognormal", "none"),
                   c("exponential-aft", ".study"), c("mspline", ".trt"),
                   c("exponential", ".study"), c("exponential", ".trt"))
  for (s in settings) {
    info <- paste(s, collapse = ", ")
    fit <- .estimand_draws(.surv_several_fit(dat, distribution = s[[1L]],
                                             aux_by = s[[2L]]), 4L)
    me <- suppressMessages(marginal_effects(fit, population = ".all"))
    st <- suppressMessages(suppressWarnings(
      stc(dat, population = ".all", n_boot = 0, distribution = s[[1L]],
          aux_by = s[[2L]])
    ))
    targeted <- st[!is.na(st$population), ]
    expect_identical(targeted$variable, me$variable, info = info)
    expect_identical(targeted$effect, me$effect, info = info)
    expect_equal(targeted$at_time, me$at_time, info = info)
    expect_equal(targeted$horizon, me$horizon, info = info)
    expect_equal(attr(st, "rmst_horizon"), max(fit$sent$rmst_grid_times),
                 info = info)
    # Proportional hazards only: an AFT contrast has no time.
    if (!s[[1L]] %in% c("weibull", "mspline", "exponential")) next
    # At times given, the estimate and its benchmark have the same rows,
    # each read at the same time.
    at <- fit$sent$pred_times[c(2L, 7L)]
    me_t <- marginal_effects(fit, population = ".all", at_time = at)
    st_t <- suppressWarnings(stc(dat, population = ".all", n_boot = 0,
                                 distribution = s[[1L]], aux_by = s[[2L]],
                                 at_time = at))
    targeted <- st_t[!is.na(st_t$population), ]
    expect_identical(targeted$variable, me_t$variable, info = info)
    expect_equal(targeted$at_time, me_t$at_time, info = info)
  }
  res <- naive(dat)
  expect_identical(unique(res$effect), c("HR", "RMSTD", "RMSTR"))
  expect_equal(attr(res, "rmst_horizon"), max(fit$sent$rmst_grid_times))
  # The rule of the fit: the smallest of each arm's largest observed time.
  stack <- .surv_stack(dat)
  expect_equal(attr(res, "rmst_horizon"),
               min(tapply(stack$.time, stack$arm, max)))
})

test_that("with two treatments in the second shape, the two-treatment numbers", {
  two <- .sim_survival_several("two")
  net <- .surv_two_network(two)
  classic <- naive(two)
  res <- naive(net)
  hr <- res[res$effect == "HR", ]
  expect_equal(log(hr$estimate), classic$log_hr, tolerance = 1e-10)
  expect_equal(hr$se, unname(classic$se), tolerance = 1e-10)
  for (d in .surv_dists) {
    for (a in c(".study", ".trt", "none")) {
      info <- paste(d, a)
      c1 <- suppressWarnings(stc(two, distribution = d, aux_by = a,
                                 n_boot = 0))
      n1 <- suppressWarnings(stc(net, population = "S2", distribution = d,
                                 aux_by = a, n_boot = 0))
      rmstd <- n1[n1$effect == "RMSTD" & n1$population %in% "S2", ]
      expect_equal(rmstd$estimate, c1$rmst_diff, tolerance = 1e-10,
                   info = info)
      expect_equal(attr(n1, "rmst_horizon"), c1$horizon, info = info)
    }
  }
  # The bootstrap resamples the arms in the same order, so its standard
  # error is the two-treatment one.
  for (s in list(c("weibull", ".study"), c("weibull", "none"),
                 c("pexp", "none"))) {
    c1 <- stc(two, distribution = s[[1L]], aux_by = s[[2L]], n_boot = 4,
              seed = 2026)
    n1 <- stc(net, population = "S2", distribution = s[[1L]],
              aux_by = s[[2L]], n_boot = 4, seed = 2026)
    rmstd <- n1[n1$effect == "RMSTD" & n1$population %in% "S2", ]
    expect_equal(rmstd$se, c1$se, tolerance = 1e-10,
                 info = paste(s, collapse = " "))
  }
})

test_that("naive() on three treatments is coxph() and survfit()", {
  dat <- .sim_survival_several("three")
  res <- naive(dat)
  stack <- .surv_stack(dat)
  cox <- survival::coxph(survival::Surv(.time, event) ~ arm, data = stack)
  b <- c(0, unname(stats::coef(cox)))
  V <- rbind(0, cbind(0, unname(stats::vcov(cox))))
  pairs <- list(c(1, 2), c(1, 3), c(2, 3))
  hr <- res[res$effect == "HR", ]
  for (p in seq_along(pairs)) {
    i <- pairs[[p]]
    expect_equal(log(hr$estimate[[p]]), b[i[1]] - b[i[2]], tolerance = 1e-8)
    expect_equal(hr$se[[p]],
                 sqrt(V[i[1], i[1]] + V[i[2], i[2]] - 2 * V[i[1], i[2]]),
                 tolerance = 1e-8)
  }
  km <- survival::survfit(survival::Surv(.time, event) ~ arm, data = stack)
  tab <- summary(km, rmean = attr(res, "rmst_horizon"))$table
  r <- unname(tab[, "rmean"])
  se <- unname(tab[, "se(rmean)"])
  rmstd <- res[res$effect == "RMSTD", ]
  rmstr <- res[res$effect == "RMSTR", ]
  for (p in seq_along(pairs)) {
    i <- pairs[[p]]
    expect_equal(rmstd$estimate[[p]], r[i[1]] - r[i[2]], tolerance = 1e-10)
    expect_equal(rmstd$se[[p]], sqrt(sum(se[i]^2)), tolerance = 1e-10)
    expect_equal(rmstr$estimate[[p]], r[i[1]] / r[i[2]], tolerance = 1e-10)
    expect_equal(rmstr$se[[p]], sqrt(sum((se[i] / r[i])^2)),
                 tolerance = 1e-10)
  }
  # Pooled rows are the weighted arm scores.
  two_arm <- .sim_survival_several("two_arm")
  per_arm <- naive(two_arm)
  pooled <- naive(two_arm, pool = "treatment", weights = "n")
  log_hr <- log(per_arm$estimate[per_arm$effect == "HR"])
  names(log_hr) <- per_arm$contrast[per_arm$effect == "HR"]
  expect_equal(log(pooled$estimate[pooled$variable == "hr[A vs B]"]),
               mean(log_hr[c("S1 (A) vs S2 (B)", "S1 (A) vs S3 (B)")]),
               tolerance = 1e-10)
})

test_that("stc() on three treatments is flexsurvreg() standardized", {
  skip_if_not_installed("flexsurv")
  dat <- .sim_survival_several("two_arm")
  stack <- .surv_stack(dat)
  ipd <- dat$ipd$data
  arm_rows <- function(study, trt) {
    stack[stack$.study == study & stack$.trt == trt, ]
  }
  ipd_a <- ipd[ipd$.study == "S1", ]
  points <- function(k) matrix(dat$integration_points[k, , ], ncol = 2L)
  # Population S3 has arms of 40 (B) and 20 (C) patients.
  x_s3 <- rbind(points(1), points(2))
  w_s3 <- rep(c(40, 20) / 60, each = dat$n_int) / dat$n_int
  # A shape per arm: the hazard ratio has no default time, so one is given;
  # the benchmark reads it there, as marginal_effects() does.
  at <- max(stack$.time) / 50
  st <- stc(dat, population = c("S1", "S3"), n_boot = 0, at_time = at)
  h <- attr(st, "rmst_horizon")
  expect_identical(unique(stats::na.omit(st$at_time)), at)
  fa <- flexsurv::flexsurvreg(survival::Surv(.time, .status == 1) ~ x1 + x2,
                              data = ipd_a, dist = "weibull")
  fb <- flexsurv::flexsurvreg(survival::Surv(.time, .status == 1) ~ 1,
                              data = arm_rows("S3", "B"), dist = "weibull")
  ea <- fa$res[, "est"]
  scale_a <- ea[["scale"]] * exp(drop(x_s3 %*% ea[c("x1", "x2")]))
  surv_a <- function(t) {
    vapply(t, function(u) {
      sum(w_s3 * stats::pweibull(u, ea[["shape"]], scale_a, lower.tail = FALSE))
    }, numeric(1))
  }
  eb <- fb$res[, "est"]
  rmst_a <- stats::integrate(surv_a, 0, h, rel.tol = 1e-10)$value
  rmst_b <- stats::integrate(function(t) {
    stats::pweibull(t, eb[["shape"]], eb[["scale"]], lower.tail = FALSE)
  }, 0, h, rel.tol = 1e-10)$value
  row <- function(v) st$estimate[st$variable == v]
  expect_equal(row("rmstd[S1 (A) vs S3 (B), S3]"), rmst_a - rmst_b,
               tolerance = 1e-5)
  expect_equal(row("rmstr[S1 (A) vs S3 (B), S3]"), rmst_a / rmst_b,
               tolerance = 1e-5)
  # The marginal hazards at the time given.
  haz <- function(shape, scale) {
    stats::dweibull(at, shape, scale) /
      stats::pweibull(at, shape, scale, lower.tail = FALSE)
  }
  s_a <- stats::pweibull(at, ea[["shape"]], scale_a, lower.tail = FALSE)
  h_a <- sum(w_s3 * haz(ea[["shape"]], scale_a) * s_a) / sum(w_s3 * s_a)
  expect_equal(log(row("hr[S1 (A) vs S3 (B), S3]")),
               log(h_a) - log(haz(eb[["shape"]], eb[["scale"]])),
               tolerance = 1e-5)

  # One shape for two patient-level arms: one flexsurvreg() with a shift.
  st <- stc(dat, population = "S1", aux_by = "none", n_boot = 0)
  both <- ipd[ipd$.study %in% c("S1", "S2"), ]
  both$second <- as.numeric(both$.trt == "B")
  fs <- flexsurv::flexsurvreg(
    survival::Surv(.time, .status == 1) ~ second + x1 + x2, data = both,
    dist = "weibull"
  )
  e <- fs$res[, "est"]
  x_s1 <- as.matrix(ipd_a[c("x1", "x2")])
  scale_of <- function(second) {
    e[["scale"]] * exp(second * e[["second"]] + drop(x_s1 %*% e[c("x1", "x2")]))
  }
  rmst_of <- function(second) {
    stats::integrate(function(t) {
      vapply(t, function(u) {
        mean(stats::pweibull(u, e[["shape"]], scale_of(second),
                             lower.tail = FALSE))
      }, numeric(1))
    }, 0, h, rel.tol = 1e-10)$value
  }
  # The hazard ratio at t -> 0 is that of the mean hazards.
  log_mean_h <- function(second) log(mean(scale_of(second)^-e[["shape"]]))
  expect_equal(log(row("hr[S1 (A) vs S2 (B), S1]")),
               log_mean_h(0) - log_mean_h(1), tolerance = 1e-4)
  expect_equal(row("rmstd[S1 (A) vs S2 (B), S1]"), rmst_of(0) - rmst_of(1),
               tolerance = 1e-4)
})

test_that("a population of several aggregate arms weighs them by patients", {
  dat <- .sim_survival_several("two_arm")
  fit <- .surv_several_fit(dat)
  layout <- .layout_skeleton(dat, model = "spfa", intercepts = "study")
  pop <- layout$populations$pop[layout$populations$study == "S3"]
  target <- .bench_surv_target(dat, layout, pop)
  size <- as.vector(fit$sent$agd_row_weight)
  expect_equal(target$w,
               rep(size / sum(size), each = dat$n_int) / dat$n_int)
  expect_equal(size, c(40, 20))
})

test_that("aux_by = \".trt\" is the per arm fit of \".study\"", {
  dat <- .sim_survival_several("two_arm")
  study <- stc(dat, population = ".all", n_boot = 0)
  trt <- stc(dat, population = ".all", n_boot = 0, aux_by = ".trt")
  expect_identical(trt$estimate, study$estimate)
})

test_that("a horizon past an arm's follow-up warns with the fit's class", {
  dat <- .sim_survival_several("three")
  expect_warning(naive(dat, rmst_horizon = 4), "S2 (B) (2.52)",
                 class = "mlumr_rmst_extrapolation", fixed = TRUE)
  expect_warning(stc(dat, population = "S2", n_boot = 0, rmst_horizon = 4),
                 "S2 (B) (2.52): S2 (B) has no rows past the horizon",
                 class = "mlumr_rmst_extrapolation", fixed = TRUE)
  expect_warning(stc(dat, population = "S2", n_boot = 0, rmst_horizon = 4,
                     aux_by = "none"),
                 "the shared baseline has rows past the horizon",
                 class = "mlumr_rmst_extrapolation", fixed = TRUE)
})

test_that("naive() and stc() refuse what survival data of this shape lack", {
  dat <- .sim_survival_several("three")
  expect_error(naive(.sim_survival_several("two"), rmst_horizon = 2),
               "`rmst_horizon` apply to data with more than two treatments",
               fixed = TRUE)
  expect_error(naive(.bench_two("binomial")$network, rmst_horizon = 2),
               "`rmst_horizon` applies to survival data.", fixed = TRUE)
  expect_error(stc(dat, n_boot = 0),
               "Name the target with `population`", fixed = TRUE)
  expect_error(stc(dat, population = "S2", n_boot = 0, rmst_horizon = -1),
               "`rmst_horizon` must be a single positive finite time.",
               fixed = TRUE)
  expect_error(stc(dat, population = "S2", n_boot = 0,
                   knots = list(internal = 1, boundary = c(0, 9))),
               "`knots` applies only to", fixed = TRUE)
  expect_error(stc(dat, population = "S2", n_boot = 0,
                   distribution = "mspline",
                   knots = list(S1 = list(internal = 1, boundary = c(0, 9)))),
               "must be a list named by the groups (S1 (A), S2 (B), S3 (C))",
               fixed = TRUE)
  silent <- dat
  silent$agd$pseudo_ipd$.status[silent$agd$pseudo_ipd$.trt == "C"] <- 0L
  expect_error(naive(silent), paste("The naive comparison needs at least one",
                                    "event in each arm; S3 (C) has none."),
               fixed = TRUE)
  expect_error(stc(silent, population = "S2", n_boot = 0),
               "Survival STC needs at least one event in each arm; S3 (C)",
               fixed = TRUE)
})

test_that("the results print and summarize", {
  dat <- .sim_survival_several("three")
  expect_output(summary(naive(dat)), "Cox model with the arm as a factor")
  expect_output(print(stc(dat, population = "S2", n_boot = 0)),
                "baseline shapes: one per arm")
})

test_that("the default horizon is the fit's under every aux_by and intercepts", {
  # The fit and the benchmarks read the study arms, whatever the intercepts.
  for (layout in c("replicated", "two_arm")) {
    dat <- .sim_survival_several(layout)
    for (s in list(c("study", ".study"), c("study", ".trt"), c("study", "none"),
                   c("treatment", ".trt"), c("treatment", "none"))) {
      info <- paste(layout, s[[1L]], s[[2L]])
      fit <- .surv_several_fit(dat, intercepts = s[[1L]], aux_by = s[[2L]])
      expect_equal(attr(stc(dat, population = "S2", n_boot = 0,
                            aux_by = s[[2L]]), "rmst_horizon"),
                   max(fit$sent$rmst_grid_times), info = info)
      expect_equal(attr(naive(dat), "rmst_horizon"),
                   max(fit$sent$rmst_grid_times), info = info)
    }
  }
})

test_that("left- and interval-censored arms take the piecewise baseline", {
  two <- .sim_survival_several("two")
  two$agd$pseudo_ipd$.status[1:3] <- 3L
  two$agd$pseudo_ipd$.start_time[1:3] <- two$agd$pseudo_ipd$.time[1:3] / 2
  two$ipd$data$.status[1] <- 2L
  net <- .surv_two_network(two)
  classic <- naive(two)
  res <- naive(net)
  expect_identical(classic$method, "pexp")
  expect_identical(attr(res, "method"), "pexp")
  expect_identical(attr(res, "knots"), classic$knots)
  hr <- res[res$effect == "HR", ]
  expect_equal(log(hr$estimate), classic$log_hr, tolerance = 1e-8)
  expect_equal(hr$se, unname(classic$se), tolerance = 1e-8)
  # The RMST of the interval-censored arm is Turnbull's.
  rows <- net$agd$pseudo_ipd
  lower <- ifelse(rows$.status == 3L, rows$.start_time, rows$.time)
  upper <- ifelse(rows$.status == 0L, NA, rows$.time)
  tb <- survival::survfit(survival::Surv(lower, upper, type = "interval2") ~ 1)
  arms <- attr(res, "arms")
  turnbull <- summary(tb, rmean = attr(res, "rmst_horizon"))$table[["rmean"]]
  expect_equal(arms$rmst[[2L]], turnbull, tolerance = 1e-10)
  # An arm with both interval censoring and delayed entry has no RMST.
  both <- net
  both$agd$pseudo_ipd$.delay_time[4] <- 0.01
  res <- suppressWarnings(naive(both))
  expect_setequal(res$effect, c("HR", "RMSTD", "RMSTR"))
  expect_true(all(is.na(res$estimate[res$effect != "HR"])))
  expect_true(all(is.finite(res$estimate[res$effect == "HR"])))
})

test_that("stc() pools arms with weights as marginal_effects() does", {
  dat <- .sim_survival_several("replicated")
  fit <- .estimand_draws(.surv_several_fit(dat), 4L)
  me <- marginal_effects(fit, population = "S2", pool = "treatment",
                         weights = "n")
  pooled <- stc(dat, population = "S2", pool = "treatment", weights = "n",
                n_boot = 0)
  targeted <- pooled[!is.na(pooled$population), ]
  expect_identical(targeted$variable, me$variable)
  per_arm <- stc(dat, population = "S2", n_boot = 0)
  w <- attr(pooled, "weights")
  a <- setNames(w$weight[w$treatment == "A"], w$study[w$treatment == "A"])
  b <- setNames(w$weight[w$treatment == "B"], w$study[w$treatment == "B"])
  pair <- function(sa, sb) {
    per_arm$estimate[per_arm$variable ==
                       sprintf("rmstd[%s (A) vs %s (B), S2]", sa, sb)]
  }
  mix <- 0
  for (sa in names(a)) for (sb in names(b)) mix <- mix + a[[sa]] * b[[sb]] *
    pair(sa, sb)
  expect_equal(pooled$estimate[pooled$variable == "rmstd[A vs B, S2]"], mix,
               tolerance = 1e-10)
})

test_that("two aggregate arms with one shape are one flexsurvreg() fit", {
  skip_if_not_installed("flexsurv")
  dat <- .sim_survival_several("two_arm")
  st <- stc(dat, population = "S3", aux_by = "none", n_boot = 0)
  rows <- dat$agd$pseudo_ipd
  rows$second <- as.numeric(rows$.trt == "C")
  fs <- flexsurv::flexsurvreg(survival::Surv(.time, .status == 1) ~ second,
                              data = rows, dist = "weibull")
  e <- fs$res[, "est"]
  h <- attr(st, "rmst_horizon")
  rmst_of <- function(second) {
    stats::integrate(function(t) {
      stats::pweibull(t, e[["shape"]], e[["scale"]] * exp(second * e[["second"]]),
                      lower.tail = FALSE)
    }, 0, h, rel.tol = 1e-10)$value
  }
  row <- function(v) st$estimate[st$variable == v]
  expect_equal(log(row("hr[S3 (B) vs S3 (C), S3]")),
               e[["shape"]] * e[["second"]], tolerance = 1e-4)
  expect_equal(row("rmstd[S3 (B) vs S3 (C), S3]"), rmst_of(0) - rmst_of(1),
               tolerance = 1e-4)
})

test_that("every distribution and aux_by runs on three treatments", {
  dat <- .sim_survival_several("three")
  for (d in .surv_dists) {
    for (a in c(".study", ".trt", "none")) {
      st <- suppressMessages(suppressWarnings(
        stc(dat, population = ".all", n_boot = 0, distribution = d,
            aux_by = a)
      ))
      targeted <- st[!is.na(st$population), ]
      formed <- targeted$adjustment != "not available"
      expect_true(any(formed) && all(is.finite(targeted$estimate[formed])),
                  info = paste(d, a))
      # An AFT distribution without a shape has one time ratio, as in mlumr().
      ratio <- if (d %in% c("exponential", "weibull", "gompertz", "mspline",
                            "pexp")) "HR" else
        if (a == "none" || d == "exponential-aft") "TR" else "EXP_DELTA_ETA"
      # The RMST effects and the cumulative hazard ratio first, for every
      # model; a hazard ratio between arms of different shapes has no
      # default time and is left out, as in mlumr().
      omitted <- ratio == "HR" && a != "none" && d != "exponential"
      expect_identical(unique(targeted$effect),
                       c("RMSTD", "RMSTR", "CHR", if (!omitted) ratio),
                       info = paste(d, a))
    }
  }
})

test_that("the bootstrap of three arms gives the covariance of every row", {
  dat <- .sim_survival_several("three")
  st <- stc(dat, population = "S2", n_boot = 20, seed = 2026)
  V <- attr(st, "vcov")
  targeted <- !is.na(st$population) & st$adjustment != "not available"
  expect_true(all(is.finite(V[targeted, targeted])))
  expect_equal(st$se[targeted], unname(sqrt(diag(V)[targeted])))
  expect_identical(attr(st, "n_boot"), 20L)
  # The same seed gives the same resamples.
  again <- stc(dat, population = "S2", n_boot = 20, seed = 2026)
  expect_identical(again$se, st$se)
})

test_that("an exponential hazard ratio per arm is the t -> 0 limit", {
  skip_if_not_installed("flexsurv")
  # Without a shape the hazard ratio does not depend on a baseline shape, so
  # the fit reads its t -> 0 limit, the ratio of the standardized hazards.
  dat <- .sim_survival_several("three")
  ipd <- dat$ipd$data
  fa <- flexsurv::flexsurvreg(survival::Surv(.time, .status == 1) ~ x1 + x2,
                              data = ipd, dist = "exp")
  pseudo <- dat$agd$pseudo_ipd
  fb <- flexsurv::flexsurvreg(survival::Surv(.time, .status == 1) ~ 1,
                              data = pseudo[pseudo$.trt == "B", ],
                              dist = "exp")
  e <- fa$res[, "est"]
  expect_false(isTRUE(all.equal(unname(e[c("x1", "x2")]), c(0, 0))))
  x_s2 <- matrix(dat$integration_points[1L, , ], ncol = 2L)
  rate_a <- e[["rate"]] * exp(drop(x_s2 %*% e[c("x1", "x2")]))
  for (a in c(".study", ".trt")) {
    st <- stc(dat, population = "S2", n_boot = 0, distribution = "exponential",
              aux_by = a)
    row <- st[st$variable == "hr[S1 (A) vs S2 (B), S2]", ]
    expect_equal(row$estimate, mean(rate_a) / fb$res["rate", "est"],
                 tolerance = 1e-6, info = a)
    expect_identical(row$at_time, 0, info = a)
  }
})

test_that("an RMST needs patients at risk from time zero", {
  dat <- .sim_survival_several("three")
  finite <- function(res) is.finite(res$estimate) & is.finite(res$se)
  # Everybody in one arm enters at 1: what happened before is not observed.
  late <- dat
  p <- late$agd$pseudo_ipd
  b <- p$.trt == "B"
  p$.delay_time[b] <- 1
  p$.time[b] <- 1 + p$.time[b]
  late$agd$pseudo_ipd <- p
  expect_warning(res <- naive(late), "S2 (B) (nobody at risk from 0 to 1)",
                 fixed = TRUE)
  of_b <- grepl("S2 (B)", res$contrast, fixed = TRUE)
  expect_identical(finite(res), res$effect == "HR" | !of_b)
  # Two arms observed from the start, in one of which the only early patient
  # leaves before the others enter, by censoring or by dying.
  for (status in 0:1) {
    gap <- late
    first <- which(b)[1L]
    gap$agd$pseudo_ipd$.delay_time[first] <- 0
    gap$agd$pseudo_ipd$.time[first] <- 0.5
    gap$agd$pseudo_ipd$.status[first] <- status
    expect_warning(res <- naive(gap), "nobody at risk from 0.5 to 1",
                   fixed = TRUE)
    expect_identical(finite(res), res$effect == "HR" | !of_b)
    # Up to the time that patient leaves, the estimate is that of the data.
    expect_true(all(finite(naive(gap, rmst_horizon = 0.5))))
  }
  # Others enter as the last ones at risk leave: the estimate is zero from
  # there on if all of them die, and stays positive if one is censored.
  at <- function(event) {
    mlumr:::.unobserved_time(c(0, 0, 1), c(1, 1, 2), c(event, TRUE))
  }
  expect_match(at(c(TRUE, TRUE)), "everybody at risk dies at 1")
  expect_identical(at(c(TRUE, FALSE)), NA_character_)
  expect_identical(at(c(FALSE, FALSE)), NA_character_)
  # Delayed entry with somebody at risk throughout is estimated.
  some <- late
  some$agd$pseudo_ipd$.delay_time[which(b)[1:10]] <- 0
  expect_true(all(finite(naive(some))))
})

test_that("the comparisons do not depend on the session's contrast option", {
  two <- .sim_survival_several("two")
  dat <- .sim_survival_several("three")
  interval <- dat
  p <- interval$agd$pseudo_ipd
  p$.start_time <- pmax(p$.time - 0.1, 0)
  p$.status[p$.status == 1L] <- 3L
  interval$agd$pseudo_ipd <- p
  counts <- .bench_two("negbinomial")$network
  compare <- function() {
    list(
      two = naive(two)[c("estimate", "se")],
      cox = as.data.frame(naive(dat))[c("estimate", "se")],
      pexp = as.data.frame(naive(interval))[c("estimate", "se")],
      counts = as.data.frame(naive(counts))[c("estimate", "se")],
      stc = as.data.frame(stc(counts, population = "S2"))[c("estimate", "se")]
    )
  }
  default <- suppressWarnings(compare())
  withr::local_options(contrasts = c("contr.sum", "contr.poly"))
  other <- suppressWarnings(compare())
  # Two parameterizations of one Cox model agree to its convergence.
  expect_equal(other, default, tolerance = 1e-8)
})

test_that("a hazard ratio and an RMST of the same patients covary", {
  # Two arms with one event time, 1, and the rest censored at 2. The RMST to
  # 2 is `2 - d / n`, and where the arms have equal shares of dead both the
  # log hazard ratio and the RMST difference are, to first order, multiples
  # of the difference of the shares: their correlation is -1.
  arm <- function(trt, study, n, d) {
    data.frame(trt = trt, study = study, time = rep(1:2, c(d, n - d)),
               status = rep(1:0, c(d, n - d)), x_mean = 0, x_sd = 1)
  }
  curves <- function(...) {
    combine_data(list(), lapply(list(...), function(d) {
      set_agd_surv(d, "trt", time = "time", status = "status",
                   study = "study", cov_means = "x_mean", cov_sds = "x_sd",
                   cov_types = "continuous")
    }))
  }
  n <- 400
  fit <- naive(curves(arm("A", "S1", n, 160), arm("B", "S2", n, 160)),
               rmst_horizon = 2)
  V <- attr(fit, "vcov")
  expect_equal(unname(cov2cor(V)[1, 2]), -1, tolerance = 1e-6)

  # Three arms, against a bootstrap of the patients of each arm.
  dat <- .sim_survival_several("three")
  res <- naive(dat)
  V <- attr(res, "vcov")
  expect_gt(min(eigen(V, symmetric = TRUE)$values), -1e-10 * max(V))
  h <- attr(res, "rmst_horizon")
  stack <- .surv_stack(dat)
  withr::local_seed(2026)
  draws <- replicate(400, {
    s <- do.call(rbind, lapply(split(stack, stack$arm), function(d) {
      d[sample.int(nrow(d), replace = TRUE), ]
    }))
    b <- c(0, stats::coef(survival::coxph(
      survival::Surv(.time, event) ~ arm, data = s
    )))
    r <- summary(survival::survfit(survival::Surv(.time, event) ~ arm,
                                   data = s), rmean = h)$table[, "rmean"]
    c(b[1] - b[2], b[1] - b[3], b[2] - b[3],
      r[1] - r[2], r[1] - r[3], r[2] - r[3])
  })
  expect_equal(unname(cov2cor(V)[1:3, 4:6]),
               unname(cor(t(draws))[1:3, 4:6]), tolerance = 0.1)

  # Without a patient-level influence the covariance is not known.
  dat$agd$pseudo_ipd$.start_time <- dat$agd$pseudo_ipd$.time / 2
  dat$agd$pseudo_ipd$.status[1:3] <- 3L
  res <- naive(dat)
  V <- attr(res, "vcov")
  hr <- res$effect == "HR"
  expect_true(all(is.na(V[hr, !hr])))
  expect_true(all(is.finite(V[hr, hr])) && all(is.finite(V[!hr, !hr])))
  expect_true(all(is.finite(res$se)))
})

test_that("an unadjusted survival row says that it contrasts fitted curves", {
  # Equal deaths at 1 and different censoring times: equal Kaplan-Meier RMSTs
  # to 2, and exponential rates of 20 / 60 and 20 / 80.
  arm <- function(trt, study, last) {
    data.frame(trt = trt, study = study, time = rep(c(1, last), each = 20),
               status = rep(1:0, each = 20), x_mean = 0, x_sd = 1)
  }
  pat <- data.frame(trt = "C", study = "S0", time = rep(1:2, each = 20),
                    status = rep(1:0, each = 20), x = rep(-1:2, 10))
  dat <- combine_data(
    list(set_ipd(pat, "trt", covariates = "x", family = "survival",
                 time = "time", status = "status", study = "study")),
    lapply(list(arm("A", "S1", 2), arm("B", "S2", 3)), function(d) {
      set_agd_surv(d, "trt", time = "time", status = "status",
                   study = "study", cov_means = "x_mean", cov_sds = "x_sd",
                   cov_types = "continuous")
    })
  )
  dat <- suppressWarnings(add_integration(
    dat, n_int = 8L, verbose = FALSE,
    x = distr(stats::qnorm, mean = x_mean, sd = x_sd)
  ))
  crude <- naive(dat, rmst_horizon = 2)
  expect_equal(.bench_row(crude, "rmstd", "S1 (A) vs S2 (B)")$estimate, 0)
  st <- stc(dat, population = "S0", distribution = "exponential", n_boot = 0,
            rmst_horizon = 2)
  row <- .bench_row(st, "rmstd", "S1 (A) vs S2 (B)")
  expect_equal(row$estimate, 3 * (1 - exp(-2 / 3)) - 4 * (1 - exp(-1 / 2)),
               tolerance = 1e-6)
  expect_match(row$note, "by the arms' fitted curves", fixed = TRUE)
})

test_that("an RMST horizon before an arm's first time is that arm's RMST", {
  rows <- .sim_survival_several("two")$agd$pseudo_ipd
  first <- min(rows$.time)
  h <- first / 2
  arm <- .naive_surv_rmst(rows, h)
  expect_identical(c(arm$rmst, arm$se), c(h, 0))
  expect_identical(arm$influence, numeric(nrow(rows)))
  # The limit from above, with the first death just before the horizon.
  near <- .naive_surv_rmst(rows, first * (1 + 1e-9))
  expect_equal(near$rmst, first, tolerance = 1e-8)
  expect_lt(near$se, 1e-8)
})
