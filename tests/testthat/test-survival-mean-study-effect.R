# study_effect = "mean" for survival fits of several treatments: the curves
# averaged over the between-study distribution, checked against
# stats::integrate() per draw and row, the readers that take them, and the
# scalar effects they define. Parameter draws are random and the program's
# generated quantities come from rstan::gqs() (helper-several-estimands.R);
# nothing is sampled.

.mean_het <- list(intercepts = "hierarchical", prior_het = prior_normal(0, 0.5),
                  prior_trt = prior_normal(0, 3))

.mean_fit <- function(distribution, n_draws = 3L, ...) {
  dat <- .sim_survival_several("replicated")
  .estimand_draws(do.call(.surv_several_fit, c(
    list(dat, distribution = distribution), .mean_het, list(...)
  )), n_draws)
}

# The draw `d` of the shapes of group `g`, and the flexible bases at times
# `idx` of `stem` ("pred" or "rmst").
.mean_shapes <- function(fit, g, d) {
  lapply(mlumr:::.surv_group_shapes(fit, g), function(v) {
    if (is.matrix(v)) v[d, , drop = FALSE] else v[d]
  })
}
.mean_basis <- function(fit, g, stem, r) {
  sd <- fit$stan_data
  if (is.null(sd$n_scoef)) return(NULL)
  pick <- function(b) {
    if (is.null(b)) return(NULL)
    matrix(b[g, , ], ncol = sd$n_scoef)[r, , drop = FALSE]
  }
  list(m = pick(sd[[paste0(stem, "_basis_group")]]),
       i = pick(sd[[paste0(stem, "_ibasis_group")]]))
}

# log E[S(t | eta + tau u)] and log E[f(t | eta + tau u)] by integrate(),
# split at the mode, on the range where the integrand is within exp(-60)
# of its peak; the curve of one draw is the typical study's
# (`.surv_conditional_logs()` without `tau`).
.mean_oracle <- function(fit, shapes, basis, t, eta, tau,
                         what = c("s", "f")) {
  curve <- function(e) {
    l <- mlumr:::.surv_conditional_logs(fit, matrix(e, 1L), shapes, t, basis,
                                        hazard = "f" %in% what)
    ls <- as.vector(l$log_s)
    lf <- as.vector(l$log_h) + ls
    if (!is.null(l$log_f)) {
      have <- !is.na(as.vector(l$log_f))
      lf[have] <- as.vector(l$log_f)[have]
    }
    list(s = ls, f = lf)
  }
  one <- function(which) {
    g <- function(u) {
      v <- stats::dnorm(u, log = TRUE) + curve(eta + tau * u)[[which]]
      v[is.nan(v)] <- -Inf
      v
    }
    grid <- seq(-200, 200, by = 0.25)
    b <- grid[which.max(g(grid))]
    o <- stats::optimize(g, b + c(-0.25, 0.25), maximum = TRUE, tol = 1e-12)
    m <- o$maximum
    top <- o$objective
    edge <- function(side) {
      step <- 1e-4
      while (g(m + side * step) - top > -60) step <- step * 1.5
      m + side * step
    }
    f <- function(u) exp(g(u) - top)
    top + log(stats::integrate(f, edge(-1), m, rel.tol = 1e-12)$value +
                stats::integrate(f, m, edge(1), rel.tol = 1e-12)$value)
  }
  vapply(what, one, numeric(1))
}

test_that("the averaged curves match numerical integration for every distribution", {
  for (dist in c("exponential", "weibull", "gompertz", "exponential-aft",
                 "weibull-aft", "lognormal", "loglogistic", "gamma",
                 "gengamma", "mspline", "pexp")) {
    fit <- .mean_fit(dist, aux_by = "none")
    sd <- fit$stan_data
    tau <- fit$draws[["tau[1]"]]
    unit <- mlumr:::.network_units(fit, "mean")[2L, ]
    g <- mlumr:::.surv_unit_group(fit, unit)
    a <- mlumr:::.unit_intercept(fit, unit)
    beta <- mlumr:::.group_slopes(fit, unit$group)
    # Four rows of the population, which keeps the integrals few.
    rows <- mlumr:::.target_rows(fit, 2L)
    rows <- list(x = rows$x[c(1L, 5L, 9L, 13L), , drop = FALSE],
                 w = c(0.1, 0.2, 0.3, 0.4))
    got <- mlumr:::.surv_rows_estimands(fit, a, beta, g, rows, tau)
    eta <- a + beta %*% t(rows$x)
    times <- c(1L, 13L, 30L, length(sd$pred_times))
    d <- which.max(tau)
    shapes <- .mean_shapes(fit, g, d)
    for (r in times) {
      basis <- .mean_basis(fit, g, "pred", r)
      ref <- vapply(seq_len(ncol(eta)), function(i) {
        .mean_oracle(fit, shapes, basis, sd$pred_times[r], eta[d, i], tau[d])
      }, numeric(2))
      s <- sum(rows$w * exp(ref["s", ]))
      info <- sprintf("%s t = %g", dist, sd$pred_times[r])
      expect_equal(exp(got$log_s[d, r]), s, tolerance = 1e-9, info = info)
      expect_equal(exp(got$log_h[d, r]), sum(rows$w * exp(ref["f", ])) / s,
                   tolerance = 1e-9, info = info)
    }
    # The RMST: the trapezoid rule over the averaged curve on the RMST grid.
    grid <- sd$rmst_grid_times
    s_grid <- vapply(seq_along(grid), function(r) {
      basis <- .mean_basis(fit, g, "rmst", r)
      sum(rows$w * vapply(seq_len(ncol(eta)), function(i) {
        exp(.mean_oracle(fit, shapes, basis, grid[r], eta[d, i], tau[d],
                         "s"))
      }, numeric(1)))
    }, numeric(1))
    rmst <- sum(diff(grid) * (s_grid[-1L] + s_grid[-length(grid)]) / 2)
    expect_equal(got$rmst[d], rmst, tolerance = 1e-9, info = dist)
  }
})

test_that("single rows at extreme settings match numerical integration", {
  fit <- .mean_fit("weibull", 1L, aux_by = "none")
  for (dist in c(2L, 5L, 7L, 8L, 9L)) {
    obj <- list(surv_info = list(dist_code = dist))
    for (st in list(c(eta = -8, tau = 6, t = 1e-3, aux = 3, aux2 = 0.6),
                    c(eta = 6, tau = 0.05, t = 50, aux = 0.6, aux2 = 1.4),
                    c(eta = 0, tau = 4, t = 200, aux = 1.5, aux2 = 3))) {
      shapes <- list(aux = st[["aux"]], aux2 = st[["aux2"]])
      got <- mlumr:::.surv_mean_logs(obj, matrix(st[["eta"]]), shapes,
                                     st[["t"]], NULL, TRUE, st[["tau"]])
      fit$surv_info$dist_code <- dist
      ref <- .mean_oracle(fit, shapes, NULL, st[["t"]], st[["eta"]],
                          st[["tau"]])
      info <- sprintf("dist %d eta %g tau %g", dist, st[["eta"]], st[["tau"]])
      expect_equal(as.vector(got$log_s), ref[["s"]], tolerance = 1e-10,
                   info = info)
      expect_equal(as.vector(got$log_f), ref[["f"]], tolerance = 1e-10,
                   info = info)
    }
  }
})

test_that("every reader takes the averaged curves of a hierarchical fit", {
  fit <- .mean_fit("weibull", 4L, aux_by = "none")
  tau <- fit$draws[["tau[1]"]]
  rows <- mlumr:::.target_rows(fit, 2L)
  units <- mlumr:::.network_units(fit, "mean")
  ref <- lapply(seq_len(nrow(units)), function(j) {
    mlumr:::.surv_rows_estimands(
      fit, mlumr:::.unit_intercept(fit, units[j, ]),
      mlumr:::.group_slopes(fit, units$group[j]), 1L, rows, tau
    )
  })
  pred_times <- fit$stan_data$pred_times
  # One row per draw and treatment, one column per prediction time (the
  # survival and cumulative hazard also have the origin).
  curve <- function(type, j) {
    out <- suppressWarnings(predict(fit, population = "S2", type = type,
                                    study_effect = "mean", summary = FALSE))
    expect_true(all(out$study_effect == "mean"))
    unname(as.matrix(out[out$treatment == units$treatment[j],
                         sprintf("t_%.15g", pred_times)]))
  }
  rm <- suppressWarnings(predict(fit, population = "S2", type = "rmst",
                                 study_effect = "mean", summary = FALSE))
  for (j in seq_len(nrow(units))) {
    expect_equal(curve("survival", j), exp(ref[[j]]$log_s),
                 ignore_attr = TRUE)
    expect_equal(curve("hazard", j), exp(ref[[j]]$log_h), ignore_attr = TRUE)
    expect_equal(curve("cumhaz", j), -ref[[j]]$log_s, ignore_attr = TRUE)
    expect_equal(rm$value[rm$treatment == units$treatment[j]], ref[[j]]$rmst)
  }
  # The averaged curves are not those of the typical study.
  typical <- suppressWarnings(predict(fit, population = "S2", type = "rmst",
                                      summary = FALSE))
  expect_false(isTRUE(all.equal(typical$value, rm$value)))
  expect_s3_class(suppressWarnings(
    predict(fit, population = "S2", type = "median", study_effect = "mean")
  ), "mlumr_prediction")
  # Contrasts of the averaged RMST.
  me <- suppressWarnings(marginal_effects(fit, population = "S2",
                                          effect = "rmstd",
                                          study_effect = "mean",
                                          summary = FALSE))
  expect_equal(me[[1L]], ref[[1L]]$rmst - ref[[2L]]$rmst,
               ignore_attr = TRUE)
  # Ranks on the averaged RMST.
  rk <- suppressWarnings(posterior_ranks(fit, lower_better = FALSE,
                                         population = "S2", type = "rmst",
                                         study_effect = "mean",
                                         summary = FALSE))
  scores <- sapply(ref, `[[`, "rmst")
  expect_equal(unname(as.matrix(rk[1:3])), t(apply(-scores, 1L, rank)),
               ignore_attr = TRUE)
  expect_s3_class(suppressWarnings(posterior_rank_probs(
    fit, lower_better = FALSE, population = "S2", type = "rmst",
    study_effect = "mean"
  )), "data.frame")
  # A profile is a target of one row.
  profile <- data.frame(x1 = c(0, 1), x2 = c(0, 1))
  cp <- conditional_predict(fit, newdata = profile, study_effect = "mean",
                            summary = FALSE)
  one <- predict(fit, newdata = profile[2L, , drop = FALSE],
                 study_effect = "mean", summary = FALSE)
  cols <- grep("^t_", names(one), value = TRUE)
  expect_equal(cp[cp$profile == 2L, cols], one[cols], ignore_attr = TRUE)
  ce <- suppressWarnings(conditional_effects(fit, newdata = profile,
                                             effect = "rmstd",
                                             study_effect = "mean"))
  expect_true(all(ce$study_effect == "mean"))
})

test_that("the hazard ratio of the averaged curves of one shape is the typical study's", {
  fit <- .mean_fit("weibull", 4L, aux_by = "none")
  mean <- marginal_effects(fit, population = "S2", effect = "hr",
                           study_effect = "mean", summary = FALSE)
  typical <- marginal_effects(fit, population = "S2", effect = "hr",
                              study_effect = "typical", summary = FALSE)
  expect_identical(unname(as.matrix(mean)), unname(as.matrix(typical)))
  # The limit it is: the ratio of the averaged hazards near t = 0.
  units <- mlumr:::.network_units(fit, "mean")
  rows <- mlumr:::.target_rows(fit, 2L)
  tau <- fit$draws[["tau[1]"]]
  near <- function(j) {
    eta <- mlumr:::.unit_intercept(fit, units[j, ]) +
      mlumr:::.group_slopes(fit, units$group[j]) %*% t(rows$x)
    logs <- mlumr:::.surv_conditional_logs(
      fit, eta, mlumr:::.surv_group_shapes(fit, 1L), 1e-40, tau = tau
    )
    mlumr:::.surv_standardize_logs(logs, eta, rows$w, TRUE)$log_h
  }
  expect_equal(exp(near(1L) - near(2L))[, 1L], mean[[1L]], tolerance = 1e-8,
               ignore_attr = TRUE)
})

test_that("between shapes the hazard ratio of the averaged curves is read at at_time", {
  fit <- .mean_fit("weibull", 4L, aux_by = ".trt")
  at <- fit$stan_data$pred_times[[7L]]
  hr <- marginal_effects(fit, population = "S2", effect = "hr",
                         study_effect = "mean", at_time = at,
                         summary = FALSE)
  pr <- predict(fit, population = "S2", type = "hazard",
                study_effect = "mean", times = at, summary = FALSE)
  col <- sprintf("t_%.15g", at)
  expect_equal(hr[[1L]], pr[[col]][pr$treatment == "A"] /
                 pr[[col]][pr$treatment == "B"], ignore_attr = TRUE)
  typical <- marginal_effects(fit, population = "S2", effect = "hr",
                              at_time = at, summary = FALSE)
  expect_false(isTRUE(all.equal(hr[[1L]], typical[[1L]])))
})

test_that("the averaged curves of an AFT fit are rescaled copies by the time ratio", {
  fit <- .mean_fit("weibull-aft", 4L, aux_by = "none")
  tr <- marginal_effects(fit, population = "S2", effect = "tr",
                         study_effect = "mean", summary = FALSE)
  typical <- marginal_effects(fit, population = "S2", effect = "tr",
                              summary = FALSE)
  expect_identical(unname(as.matrix(tr)), unname(as.matrix(typical)))
  units <- mlumr:::.network_units(fit, "mean")
  rows <- mlumr:::.target_rows(fit, 2L)
  tau <- fit$draws[["tau[1]"]]
  shapes <- mlumr:::.surv_group_shapes(fit, 1L)
  log_s <- function(j, d, times) {
    beta <- mlumr:::.group_slopes(fit, units$group[j])[d, , drop = FALSE]
    eta <- mlumr:::.unit_intercept(fit, units[j, ])[d] + beta %*% t(rows$x)
    one <- lapply(shapes, `[`, d)
    logs <- mlumr:::.surv_conditional_logs(fit, eta, one, times,
                                           hazard = FALSE, tau = tau[d])
    mlumr:::.surv_standardize_logs(logs, eta, rows$w, FALSE)$log_s
  }
  times <- c(0.05, 0.5, 2, 9)
  for (d in seq_len(nrow(fit$draws))) {
    # S_bar_A(t) = S_bar_B(t / TR), TR = exp(a_A - a_B).
    expect_equal(log_s(1L, d, times), log_s(2L, d, times / tr[[1L]][d]),
                 tolerance = 1e-9)
  }
})

test_that("the exponentiated location contrast is refused for the averaged curves", {
  said <- "has no exponentiated location contrast under study_effect = \"mean\""
  profile <- data.frame(x1 = 0, x2 = 1)
  for (args in list(list("weibull-aft", aux_by = ".trt"),
                    list("lognormal", aux_by = "none", model = "relaxed"))) {
    fit <- do.call(.mean_fit, c(args, list(n_draws = 2L)))
    for (eff in c("exp_delta_eta", "all")) {
      expect_error(marginal_effects(fit, population = "S2", effect = eff,
                                    study_effect = "mean"),
                   said, fixed = TRUE)
      if (is.null(args$model)) {
        expect_error(conditional_effects(fit, newdata = profile, effect = eff,
                                         study_effect = "mean"),
                     said, fixed = TRUE)
      }
    }
    if (!is.null(args$model)) {
      # At one profile a relaxed fit of one shape has a time ratio, which
      # averaging over the studies leaves as it is.
      expect_error(conditional_effects(fit, newdata = profile,
                                       effect = "exp_delta_eta",
                                       study_effect = "mean"),
                   "except at one covariate profile", fixed = TRUE)
      ratio <- lapply(c("typical", "mean"), function(s) {
        out <- conditional_effects(fit, newdata = profile, effect = "tr",
                                   study_effect = s)
        out$mean[out$effect == "TR"]
      })
      expect_gt(length(ratio[[1L]]), 0L)
      expect_equal(ratio[[1L]], ratio[[2L]], tolerance = 1e-10)
    }
    expect_no_error(suppressWarnings(
      marginal_effects(fit, population = "S2", effect = "rmstr",
                       study_effect = "mean")
    ))
    expect_no_error(marginal_effects(fit, population = "S2",
                                     effect = "exp_delta_eta"))
  }
})

# log of the midpoint sum of dnorm(u) exp(lf(eta + tau u)) over the range
# where the log integrand is within 60 of its peak, found on a grid (the log
# integrand is concave, so the grid's best point lies within one step of
# the peak however narrow it is).
.mean_dense <- function(lf, eta, tau, n = 2e5) {
  g <- function(u) {
    v <- stats::dnorm(u, log = TRUE) + lf(eta + tau * u)
    v[is.nan(v)] <- -Inf
    v
  }
  u <- seq(-4000, 4000, length.out = 2e5 + 1)
  b <- u[which.max(g(u))]
  u <- seq(b - 0.04, b + 0.04, length.out = 1e5 + 1)
  gu <- g(u)
  m <- u[which.max(gu)]
  top <- max(gu)
  edge <- function(side) {
    inner <- 0
    outer <- 1e-8
    while (g(m + side * outer) - top > -60) outer <- outer * 2
    for (i in 1:100) {
      mid <- (inner + outer) / 2
      if (g(m + side * mid) - top > -60) inner <- mid else outer <- mid
    }
    m + side * outer
  }
  a <- edge(-1)
  h <- (edge(1) - a) / n
  top + log(h * sum(exp(g(a + h * (seq_len(n) - 0.5)) - top)))
}

test_that("a slope that overflows at the center still finds the mode", {
  # A generalized gamma of small scale: at u = 0 the log variable is 1000,
  # where its hazard overflows, while the averaged survival is moderate.
  obj <- list(surv_info = list(dist_code = 9L))
  for (st in list(c(aux = 1e-3, aux2 = 1, tau = 0.5, t = exp(1)),
                  c(aux = 1e-3, aux2 = 3, tau = 2, t = exp(1)),
                  c(aux = 1e-3, aux2 = 0.5, tau = 0.5, t = exp(3)),
                  c(aux = 3e-3, aux2 = 1, tau = 6, t = exp(1)))) {
    got <- mlumr:::.surv_mean_logs(
      obj, matrix(0), list(aux = st[["aux"]], aux2 = st[["aux2"]]),
      st[["t"]], NULL, TRUE, st[["tau"]]
    )
    curve <- function(fun) {
      function(e) fun(9L, st[["t"]], e, st[["aux"]], st[["aux2"]])
    }
    info <- paste(names(st), st, collapse = " ")
    expect_equal(as.vector(got$log_s),
                 .mean_dense(curve(mlumr:::.r_log_surv), 0, st[["tau"]]),
                 tolerance = 1e-9, info = info)
    expect_equal(as.vector(got$log_f),
                 .mean_dense(curve(mlumr:::.r_log_density), 0, st[["tau"]]),
                 tolerance = 1e-9, info = info)
  }
  # The slope of the log gamma survival far in its tail: the hazard of the
  # log variable, exp(w) - (k - 1) to a relative k^2 exp(-2 w).
  far <- mlumr:::.log_gamma_variable_surv(c(30, 700, 1000), 2)
  expect_equal(far$d1, -(exp(c(30, 700, 1000)) - 1))
  expect_true(all(far$d2 < 0))
})

# E[Q(k, exp(c + s u))] with the two variables exchanged: E[Phi((log G - c) /
# s)] for a gamma variable G of shape k, by integrate() over sqrt(k) log(G /
# k), whose density has unit scale at any large k.
.gamma_mean_oracle <- function(c, s, k) {
  f <- function(v) {
    u <- v / sqrt(k)
    exp(stats::dgamma(k, k, log = TRUE) + log(k) / 2 - k * (expm1(u) - u)) *
      stats::pnorm((log(k) + u - c) / s)
  }
  stats::integrate(f, -12, 12, rel.tol = 1e-12, subdivisions = 2000L)$value
}

test_that("the averaged gamma survival resolves a large shape", {
  # The survival turns over a width 1 / sqrt(k) of the normal shift.
  t <- exp(-0.23)
  for (k in c(20, 100, 1000, 1e5)) {
    for (tau in c(0.3, 0.5, 1, 2)) {
      info <- sprintf("shape %g tau %g", k, tau)
      got <- mlumr:::.surv_mean_logs(
        list(surv_info = list(dist_code = 8L)), matrix(-log(k)),
        list(aux = k, aux2 = 1), t, NULL, FALSE, tau
      )$log_s
      expect_equal(exp(as.vector(got)),
                   .gamma_mean_oracle(log(t) + log(k), tau, k),
                   tolerance = 1e-10, info = info)
      # The generalized gamma of the same curve: sigma = 1 / sqrt(k).
      got <- mlumr:::.surv_mean_logs(
        list(surv_info = list(dist_code = 9L)), matrix(0),
        list(aux = 1 / sqrt(k), aux2 = k), t, NULL, FALSE, tau
      )$log_s
      expect_equal(exp(as.vector(got)),
                   .gamma_mean_oracle(log(t) + log(k), tau, k),
                   tolerance = 1e-10, info = info)
    }
  }
})

test_that("an averaged curve keeps the cumulative hazard near time zero", {
  # To first order the failure probability of eta + tau u is that at eta
  # times exp(p^2 tau^2 / 2), p the power of exp(-eta) in it.
  t <- 1e-12
  a <- 2.5
  tau <- 0.4
  lead <- t^a * exp(-a * 0.3 + a^2 * tau^2 / 2)
  cases <- list(list(5L, lead), list(7L, lead),
                list(8L, lead / gamma(a + 1)))
  for (case in cases) {
    got <- mlumr:::.surv_mean_logs(
      list(surv_info = list(dist_code = case[[1L]])), matrix(0.3),
      list(aux = a, aux2 = 1), c(0, t), NULL, FALSE, tau
    )$log_s
    expect_identical(as.vector(got)[[1L]], 0)
    expect_equal(-as.vector(got)[[2L]] / case[[2L]], 1, tolerance = 1e-9,
                 info = paste("dist", case[[1L]]))
  }
})
