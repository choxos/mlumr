# predict() and marginal_effects() calibrated to an external mean outcome on
# one treatment in a target population, on hand-built draws.

# A two-treatment fit of hand-built draws: covariates x1 and x2 centered at
# 1 and 0.5, slopes shared (`"spfa"`) or by treatment (`"relaxed"`).
.cal_fit <- function(family = "binomial", link = "logit", model = "relaxed",
                     n = 40L) {
  d <- withr::with_seed(2026, {
    d <- data.frame(mu_index = stats::rnorm(n, -0.5, 0.3),
                    mu_comparator = stats::rnorm(n, -1, 0.3))
    if (model == "relaxed") {
      d[["beta_index[1]"]] <- stats::rnorm(n, 0.5, 0.1)
      d[["beta_index[2]"]] <- stats::rnorm(n, -0.3, 0.1)
      d[["beta_comparator[1]"]] <- stats::rnorm(n, 0.8, 0.1)
      d[["beta_comparator[2]"]] <- stats::rnorm(n, 0.2, 0.1)
    } else {
      d[["beta[1]"]] <- stats::rnorm(n, 0.5, 0.1)
      d[["beta[2]"]] <- stats::rnorm(n, -0.3, 0.1)
    }
    d$sigma <- exp(stats::rnorm(n, 0, 0.1))
    d
  })
  structure(list(
    draws = d, family = family, link = link, model = model,
    data = list(covariates = c("x1", "x2"), index_treatment = "A",
                comparator_treatment = "B",
                ipd = list(data = data.frame(x1 = 0, x2 = 0))),
    stan_data = list(cov_center = c(x1 = 1, x2 = 0.5))
  ), class = c("mlumr_fit", "list"))
}

.cal_newdata <- data.frame(x1 = c(0, 1, 2, 3), x2 = c(0, 1, 0, 1))

# Covariate part of each target row, draws by rows.
.cal_z <- function(fit, side) {
  x <- sweep(as.matrix(.cal_newdata), 2L, fit$stan_data$cov_center)
  cols <- if (fit$model == "relaxed") {
    sprintf("beta_%s[%d]", side, 1:2)
  } else {
    sprintf("beta[%d]", 1:2)
  }
  as.matrix(fit$draws[cols]) %*% t(x)
}

# The anchor's location per draw by uniroot(), independent of the solver.
.cal_oracle <- function(z, b, inv) {
  vapply(seq_len(nrow(z)), function(s) {
    stats::uniroot(function(L) mean(inv(L + z[s, ])) - b[s], c(-40, 40),
                   tol = 1e-13)$root
  }, numeric(1))
}

test_that("predict() moves both treatments by the shift that matches the anchor", {
  withr::local_options(mlumr.quiet_relaxed_index = TRUE)
  fit <- .cal_fit()
  p <- predict(fit, newdata = .cal_newdata, baseline = 0.3,
               baseline_trt = "B", summary = FALSE)
  expect_lt(max(abs(p$p_comparator_target - 0.3)), 1e-9)
  L <- .cal_oracle(.cal_z(fit, "comparator"), rep(0.3, 40), stats::plogis)
  a <- L + (fit$draws$mu_index - fit$draws$mu_comparator)
  hand <- rowMeans(stats::plogis(a + .cal_z(fit, "index")))
  expect_equal(p$p_index_target, hand, tolerance = 1e-9)
  cal <- attr(p, "calibration")
  expect_identical(cal$treatment, "B")
  expect_identical(cal$scale, "log-odds")
  expect_equal(cal$draws$shift, L - fit$draws$mu_comparator,
               tolerance = 1e-9)
  uncal <- predict(fit, newdata = .cal_newdata, summary = FALSE)
  expect_equal(cal$draws$uncalibrated, uncal$p_comparator_target)
  # The link scale of the same baseline gives the same predictions.
  link <- predict(fit, newdata = .cal_newdata, baseline = stats::qlogis(0.3),
                  baseline_trt = "B", baseline_type = "link",
                  summary = FALSE)
  expect_equal(link$p_index_target, p$p_index_target, tolerance = 1e-9)
})

test_that("one baseline draw is paired with each posterior draw", {
  withr::local_options(mlumr.quiet_relaxed_index = TRUE)
  fit <- .cal_fit()
  b <- distr(stats::qbeta, shape1 = 30, shape2 = 70)
  withr::local_seed(2026)
  before <- stats::runif(1)
  withr::local_seed(2026)
  p <- predict(fit, newdata = .cal_newdata, baseline = b,
               baseline_trt = "A", summary = FALSE)
  # The session's stream is left as it was.
  expect_identical(stats::runif(1), before)
  u <- withr::with_seed(2026, stats::runif(40))
  expect_equal(p$p_index_target, stats::qbeta(u, 30, 70), tolerance = 1e-9)
  expect_identical(attr(p, "calibration")$draws$baseline,
                   stats::qbeta(u, 30, 70))
  again <- predict(fit, newdata = .cal_newdata, baseline = b,
                   baseline_trt = "A", summary = FALSE, seed = 7)
  u7 <- withr::with_seed(7, stats::runif(40))
  expect_equal(again$p_index_target, stats::qbeta(u7, 30, 70),
               tolerance = 1e-9)
})

test_that("the anchor's intercept is the solved location itself", {
  # b - mean(z) is 1; forming the shift 1 - 1e16 first would lose it.
  fit <- .cal_fit("normal", "identity", "spfa")
  fit$draws$mu_index <- 1e16
  fit$draws[["beta[1]"]] <- fit$draws[["beta[2]"]] <- 0
  p <- predict(fit, newdata = .cal_newdata, baseline = 1, baseline_trt = "A",
               summary = FALSE)
  expect_identical(unique(p$y_index_target), 1)
})

test_that("calibrated effects are those of the calibrated means", {
  withr::local_options(mlumr.quiet_relaxed_index = TRUE)
  fit <- .cal_fit()
  me <- marginal_effects(fit, newdata = .cal_newdata, baseline = 0.3,
                         baseline_trt = "B", summary = FALSE)
  p <- predict(fit, newdata = .cal_newdata, baseline = 0.3,
               baseline_trt = "B", summary = FALSE)
  expect_equal(me$lor_target, stats::qlogis(p$p_index_target) -
                 stats::qlogis(p$p_comparator_target), tolerance = 1e-9)
  expect_equal(me$rd_target, p$p_index_target - p$p_comparator_target,
               tolerance = 1e-9)
  # A common shift moves a marginal log odds ratio here: the slopes differ.
  plain <- marginal_effects(fit, newdata = .cal_newdata, summary = FALSE)
  expect_gt(max(abs(me$lor_target - plain$lor_target)), 1e-3)
  expect_false(is.null(attr(me, "calibration")))
})

test_that("effects a calibration cannot change are returned with a message", {
  fit <- .cal_fit("normal", "identity", "spfa")
  plain <- marginal_effects(fit, newdata = .cal_newdata, summary = FALSE)
  expect_message(
    me <- marginal_effects(fit, newdata = .cal_newdata, baseline = 2,
                           baseline_trt = "A", summary = FALSE),
    "mean differences and standardized mean differences are unchanged"
  )
  expect_equal(me$delta_target, plain$delta_target, tolerance = 1e-12)
  count <- .cal_fit("poisson", "log", "spfa")
  plain <- marginal_effects(count, newdata = .cal_newdata, summary = FALSE)
  expect_message(
    me <- marginal_effects(count, newdata = .cal_newdata, baseline = 2,
                           baseline_trt = "B", summary = FALSE),
    "rate ratios are unchanged"
  )
  expect_equal(me$rr_target, plain$rr_target, tolerance = 1e-12)
})

test_that("a normal log-link SMD is divided by the SD of the shifted means", {
  withr::local_options(mlumr.quiet_relaxed_index = TRUE)
  fit <- .cal_fit("normal", "log")
  b <- 3
  args <- list(fit, newdata = .cal_newdata, baseline = b, baseline_trt = "A",
               summary = FALSE)
  md <- do.call(marginal_effects, c(args, effect = "md"))
  plain <- marginal_effects(fit, newdata = .cal_newdata, effect = "md",
                            summary = FALSE)
  shift <- attr(md, "calibration")$draws$shift
  # Every mean, and so the difference, multiplies by exp(shift).
  expect_equal(md$delta_target, exp(shift) * plain$delta_target,
               tolerance = 1e-10)
  resid <- do.call(marginal_effects, c(args, effect = "smd",
                                       standardize_by = "residual"))
  expect_equal(resid$smd_target, md$delta_target / fit$draws$sigma,
               tolerance = 1e-10)
  # The pooled SD by hand from the calibrated conditional means.
  zi <- .cal_z(fit, "index")
  zc <- .cal_z(fit, "comparator")
  la <- log(b) - log(rowMeans(exp(zi)))
  lc <- la + (fit$draws$mu_comparator - fit$draws$mu_index)
  mi <- exp(la + zi)
  mc <- exp(lc + zc)
  var_of <- function(m) rowMeans(m^2) - rowMeans(m)^2
  sd_i <- sqrt(fit$draws$sigma^2 + var_of(mi))
  sd_c <- sqrt(fit$draws$sigma^2 + var_of(mc))
  hand <- (rowMeans(mi) - rowMeans(mc)) / sqrt((sd_i^2 + sd_c^2) / 2)
  pooled <- do.call(marginal_effects, c(args, effect = "smd"))
  expect_equal(pooled$smd_target, hand, tolerance = 1e-9)
  plain_smd <- marginal_effects(fit, newdata = .cal_newdata, effect = "smd",
                                summary = FALSE)
  expect_gt(max(abs(pooled$smd_target - plain_smd$smd_target)), 1e-3)
})

test_that("printing a calibrated result states the shift", {
  withr::local_options(mlumr.quiet_relaxed_index = TRUE)
  fit <- .cal_fit()
  p <- predict(fit, newdata = .cal_newdata, baseline = 0.3,
               baseline_trt = "B")
  out <- utils::capture.output(print(p))
  s <- attr(p, "calibration")$summary
  shift <- s[s$quantity == "shift", ]
  pattern <- paste0(
    "For treatment B in this target population, matching the external ",
    "mean required a median intercept shift of %s on the log-odds scale ",
    "(95%% interval %s to %s). The other treatments take the same shift."
  )
  expected <- sprintf(pattern, format(signif(shift$q50, 3)),
                      format(signif(shift$q2.5, 3)),
                      format(signif(shift$q97.5, 3)))
  expect_true(grepl(expected, paste(out, collapse = " "), fixed = TRUE))
  me <- marginal_effects(fit, newdata = .cal_newdata, baseline = 0.3,
                         baseline_trt = "B", probs = c(0.1, 0.9))
  out <- paste(utils::capture.output(print(me)), collapse = " ")
  expect_match(out, "a median intercept shift of")
  expect_match(out, "80% interval")
  s <- attr(me, "calibration")$summary
  expect_identical(names(s), c("quantity", "mean", "sd", "q10", "q50",
                               "q90"))
  # An uncalibrated result prints as before.
  plain <- predict(fit, newdata = .cal_newdata)
  expect_false(any(grepl("intercept shift",
                         utils::capture.output(print(plain)))))
})

test_that("calibration is refused where it is not defined", {
  withr::local_options(mlumr.quiet_relaxed_index = TRUE)
  fit <- .cal_fit()
  nd <- .cal_newdata
  expect_error(predict(fit, baseline = 0.3, baseline_trt = "B"),
               "pass that study's patient-level covariates as `newdata`")
  expect_error(predict(fit, newdata = nd, baseline = 0.3),
               "`baseline` needs `baseline_trt`")
  expect_error(predict(fit, newdata = nd, baseline = 0.3, baseline_trt = "C"),
               "`baseline_trt` must name a treatment of this fit: A, B.",
               fixed = TRUE)
  expect_error(predict(fit, newdata = nd, baseline = c(0.2, 0.3),
                       baseline_trt = "B"),
               "must be a distr() or one finite number", fixed = TRUE)
  expect_error(predict(fit, newdata = nd,
                       baseline = distr(stats::qnorm, mean = 0.3, sd = 0.05),
                       baseline_trt = "B"),
               "support outside the range of a probability.*-Inf and Inf")
  expect_no_error(predict(fit, newdata = nd,
                          baseline = distr(stats::qnorm, mean = -1, sd = 0.2),
                          baseline_trt = "B", baseline_type = "link"))
  count <- .cal_fit("poisson", "log", "spfa")
  expect_error(predict(count, newdata = nd,
                       baseline = distr(stats::qnorm, mean = 2, sd = 1),
                       baseline_trt = "B"),
               "range of a mean or rate")
  expect_error(marginal_effects(fit, newdata = nd, seed = 3),
               "`seed` applies with `baseline` only.", fixed = TRUE)
  expect_error(predict(fit, newdata = nd, baseline_type = "link"),
               "`baseline_type` applies with `baseline` only.", fixed = TRUE)
  expect_error(predict(fit, newdata = nd, baseline_trt = "B"),
               "`baseline_trt` applies with `baseline` only.", fixed = TRUE)
  surv <- fit
  surv$family <- "survival"
  expect_error(predict(surv, newdata = nd, baseline = 0.3,
                       baseline_trt = "B"),
               "not available for survival fits")
})

test_that("failed draws stop the call with their count by reason", {
  withr::local_options(mlumr.quiet_relaxed_index = TRUE)
  fit <- .cal_fit()
  nd <- .cal_newdata
  expect_error(predict(fit, newdata = nd, baseline = 1, baseline_trt = "B"),
               paste0("The calibration failed for 40 of 40 draws: 40 with a ",
                      "baseline at or rounded to an endpoint of a ",
                      "probability."), fixed = TRUE)
  fit$draws$mu_comparator[3] <- NaN
  expect_error(predict(fit, newdata = nd, baseline = 0.3, baseline_trt = "B"),
               "1 of 40 draws: 1 with fit draws that are not finite",
               fixed = TRUE)
  # A uniform baseline on [0, 1.2] puts some draws outside a probability;
  # its support check reads 1.2 and refuses first.
  expect_error(predict(fit, newdata = nd,
                       baseline = distr(stats::qunif, min = 0, max = 1.2),
                       baseline_trt = "B"), "quantiles at 0 and 1 are 0 and 1.2")
  big <- .cal_fit("binomial", "logit")
  expect_error(predict(big, newdata = nd, baseline = 800, baseline_trt = "B",
                       baseline_type = "link"),
               "40 with a baseline at or rounded to an endpoint of the link")
})

# ---- Several treatments or studies ------------------------------------------

.cal_net_newdata <- data.frame(x1 = c(-1, 0, 1, 2), x2 = c(0, 1, 1, 0))

# The target rows of a fit of the second shape, centered.
.cal_net_x <- function(fit) {
  sweep(as.matrix(.cal_net_newdata), 2L, fit$stan_data$cov_center)
}

test_that("a treatment with several arms is calibrated through a named arm", {
  fit <- .estimand_fit("binomial", "study", n_draws = 20L)
  nd <- .cal_net_newdata
  expect_error(predict(fit, newdata = nd, baseline = 0.3, baseline_trt = "B"),
               paste0("Treatment B has several arms (S3 (B), S4 (B)), and a ",
                      "baseline anchors one. Name an arm as `baseline_trt`"),
               fixed = TRUE)
  expect_error(predict(fit, newdata = nd, baseline = 0.3, baseline_trt = "B"),
               "study_effect = \"typical\" anchors the treatment itself")
  expect_error(predict(fit, newdata = nd, baseline = 0.3, baseline_trt = "D"),
               "must name a treatment or an arm of this fit: S1 (A)",
               fixed = TRUE)
  p <- predict(fit, newdata = nd, baseline = 0.3, baseline_trt = "S3 (B)",
               summary = FALSE)
  expect_lt(max(abs(p[["p[S3 (B), Target]"]] - 0.3)), 1e-9)
  # Every other arm keeps its fitted difference from S3 (B).
  x <- .cal_net_x(fit)
  beta <- .group_slopes(fit, 1L)
  z <- beta %*% t(x)
  L <- .cal_oracle(z, rep(0.3, 20), stats::plogis)
  for (i in c(1L, 3L, 4L, 5L, 6L)) {
    a <- L + (fit$draws[[sprintf("mu[%d]", i)]] - fit$draws[["mu[2]"]])
    unit <- fit$layout$mu[i, ]
    col <- sprintf("p[%s (%s), Target]", unit$study, unit$treatment)
    expect_equal(p[[col]], rowMeans(stats::plogis(a + z)), tolerance = 1e-9,
                 label = col)
  }
  expect_identical(attr(p, "calibration")$unit, "arm")
})

test_that("an anchor in a later slope group keeps its own slopes", {
  fit <- .estimand_fit("binomial", "study", model = "relaxed", relax = "x1",
                       slope_class = c(A = "k1", B = "k2", C = "k2"))
  nd <- .cal_net_newdata
  x <- .cal_net_x(fit)
  z <- .group_slopes(fit, 2L) %*% t(x)
  L <- .cal_oracle(z, rep(0.4, 20), stats::plogis)
  p <- predict(fit, newdata = nd, baseline = 0.4, baseline_trt = "S5 (C)",
               summary = FALSE)
  expect_lt(max(abs(p[["p[S5 (C), Target]"]] - 0.4)), 1e-9)
  # S1 (A) is in the first group, with its own slopes.
  a <- L + (fit$draws[["mu[1]"]] - fit$draws[["mu[5]"]])
  z1 <- .group_slopes(fit, 1L) %*% t(x)
  expect_equal(p[["p[S1 (A), Target]"]], rowMeans(stats::plogis(a + z1)),
               tolerance = 1e-9)
})

test_that("pooled contrasts of repeated arms use the calibrated means", {
  fit <- .estimand_fit("binomial", "study", n_draws = 20L)
  nd <- .cal_net_newdata
  w <- c(S1 = 1, S2 = 3, S3 = 2, S4 = 1, S5 = 1, S6 = 1)
  me <- marginal_effects(fit, newdata = nd, baseline = 0.3,
                         baseline_trt = "S4 (B)", pool = "treatment",
                         weights = w, effect = "lor", summary = FALSE)
  z <- .group_slopes(fit, 1L) %*% t(.cal_net_x(fit))
  L <- .cal_oracle(z, rep(0.3, 20), stats::plogis)
  m <- function(i) {
    a <- L + (fit$draws[[sprintf("mu[%d]", i)]] - fit$draws[["mu[4]"]])
    stats::qlogis(rowMeans(stats::plogis(a + z)))
  }
  # Arms: S1 (A) mu[1], S3 (B) mu[2], S2 (A) mu[3], S4 (B) mu[4].
  hand <- (1 * m(1L) + 3 * m(3L)) / 4 - (2 * m(2L) + 1 * m(4L)) / 3
  expect_equal(me[["lor[A vs B, Target]"]], hand, tolerance = 1e-9)
  # Pooled rate ratios of a count fit do not move.
  count <- .estimand_fit("poisson", "study", n_draws = 20L)
  plain <- marginal_effects(count, newdata = nd, pool = "treatment",
                            weights = w, summary = FALSE)
  expect_message(
    cal <- marginal_effects(count, newdata = nd, pool = "treatment",
                            weights = w, baseline = 2,
                            baseline_trt = "S5 (C)", summary = FALSE),
    "rate ratios are unchanged"
  )
  expect_equal(unlist(cal), unlist(plain), tolerance = 1e-10)
  # One intercept per treatment: a treatment is named directly.
  trt <- .estimand_fit("binomial", "treatment", n_draws = 20L)
  p <- predict(trt, newdata = nd, baseline = 0.4, baseline_trt = "C",
               summary = FALSE)
  expect_lt(max(abs(p[["p[C, Target]"]] - 0.4)), 1e-9)
  expect_identical(attr(p, "calibration")$unit, "treatment")
})

test_that("hierarchical fits anchor the typical study or one observed arm", {
  fit <- .estimand_fit("binomial", "hierarchical", n_draws = 20L)
  nd <- .cal_net_newdata
  p <- predict(fit, newdata = nd, baseline = 0.3, baseline_trt = "B",
               summary = FALSE)
  expect_lt(max(abs(p[["p[B, Target]"]] - 0.3)), 1e-9)
  # The typical intercepts keep their differences d_trt.
  z <- .group_slopes(fit, 1L) %*% t(.cal_net_x(fit))
  L <- .cal_oracle(z, rep(0.3, 20), stats::plogis)
  a_c <- L + (fit$draws[["d_trt[2]"]] - fit$draws[["d_trt[1]"]])
  expect_equal(p[["p[C, Target]"]], rowMeans(stats::plogis(a_c + z)),
               tolerance = 1e-9)
  me <- marginal_effects(fit, newdata = nd, baseline = 0.3,
                         baseline_trt = "B", effect = "lor")
  expect_identical(me$study_effect, rep("typical", 3))
  expect_error(predict(fit, newdata = nd, baseline = 0.3, baseline_trt = "B",
                       study_effect = "new_shared"),
               "gives the same calibrated means and contrasts as \"typical\"",
               fixed = TRUE)
  expect_error(predict(fit, newdata = nd, baseline = 0.3, baseline_trt = "B",
                       study_effect = "new"),
               "each treatment in a different new study")
  expect_error(marginal_effects(fit, newdata = nd, baseline = 0.3,
                                baseline_trt = "B", study_effect = "mean"),
               "A baseline for the mean over studies is not available")
  expect_error(predict(fit, newdata = nd, baseline = 0.3, baseline_trt = "B",
                       study_effect = "observed"),
               "Treatment B has several arms (S3 (B), S4 (B), S8 (B))",
               fixed = TRUE)
  obs <- predict(fit, newdata = nd, baseline = 0.3, baseline_trt = "S4 (B)",
                 study_effect = "observed", summary = FALSE)
  expect_lt(max(abs(obs[["p[S4 (B), Target]"]] - 0.3)), 1e-9)
})

# ---- Imputed fits -------------------------------------------------------------

test_that("every stacked draw of an imputed fit has its own baseline draw", {
  withr::local_options(mlumr.quiet_relaxed_index = TRUE)
  fit <- .cal_fit()
  mi <- structure(list(fits = list(fit, fit), model = "relaxed"),
                  class = "mlumr_mi_fit")
  b <- distr(stats::qbeta, shape1 = 30, shape2 = 70)
  p <- predict(mi, newdata = .cal_newdata, baseline = b, baseline_trt = "B",
               summary = FALSE)
  expect_identical(attr(p, "imputation"), rep(1:2, each = 40L))
  draws <- attr(p, "calibration")$draws
  expect_identical(draws$imputation, rep(1:2, each = 40L))
  # One uniform stream over the stacked draws, so two identical fits get
  # different baseline draws, and the seed reproduces them.
  u <- withr::with_seed(2026, stats::runif(80))
  expect_identical(draws$baseline, stats::qbeta(u, 30, 70))
  expect_equal(p$p_comparator_target, stats::qbeta(u, 30, 70),
               tolerance = 1e-9)
  expect_false(isTRUE(all.equal(draws$baseline[1:40], draws$baseline[41:80])))
  again <- predict(mi, newdata = .cal_newdata, baseline = b,
                   baseline_trt = "B", summary = FALSE)
  expect_identical(again, p)
  # Arguments given inline are evaluated once each: the baseline, its
  # treatment and the seed, for one fit and for an imputed fit.
  calls <- 0
  once <- function(x) {
    calls <<- calls + 1
    x
  }
  inline <- predict(mi, newdata = .cal_newdata,
                    baseline = once(distr(stats::qbeta, shape1 = 30,
                                          shape2 = 70)),
                    baseline_trt = once("B"), seed = once(2026),
                    summary = FALSE)
  expect_identical(inline, p)
  expect_identical(calls, 3)
  me <- marginal_effects(mi, newdata = .cal_newdata,
                         baseline = once(distr(stats::qbeta, shape1 = 30,
                                               shape2 = 70)),
                         baseline_trt = once("B"), seed = once(2026),
                         effect = "rd", summary = FALSE)
  expect_identical(calls, 6)
  expect_length(me$rd_target, 80L)
  one <- predict(fit, newdata = .cal_newdata,
                 baseline = once(distr(stats::qbeta, shape1 = 30,
                                       shape2 = 70)),
                 baseline_trt = once("B"), seed = once(2026),
                 summary = FALSE)
  expect_identical(calls, 9)
  expect_identical(nrow(one), 40L)
  one <- marginal_effects(fit, newdata = .cal_newdata,
                          baseline = once(distr(stats::qbeta, shape1 = 30,
                                                shape2 = 70)),
                          baseline_trt = once("B"), seed = once(2026),
                          effect = "rd", summary = FALSE)
  expect_identical(calls, 12)
  expect_length(one$rd_target, 40L)
  # The summary is that of the stacked draws.
  s <- predict(mi, newdata = .cal_newdata, baseline = b, baseline_trt = "B")
  shift <- attr(s, "calibration")$summary
  expect_equal(shift$q50[shift$quantity == "shift"],
               unname(stats::quantile(draws$shift, 0.5)))
  expect_true(all(c("between_var", "between_share") %in% names(s)))
  me <- marginal_effects(mi, newdata = .cal_newdata, baseline = b,
                         baseline_trt = "B", effect = "lor",
                         summary = FALSE)
  expect_equal(me$lor_target, stats::qlogis(p$p_index_target) -
                 stats::qlogis(p$p_comparator_target), tolerance = 1e-9)
  # Without a baseline an imputed fit is predicted as before.
  expect_null(attr(predict(mi, newdata = .cal_newdata), "calibration"))
})

# ---- Ranks --------------------------------------------------------------------

test_that("ranks without a baseline are those of the uncalibrated fit", {
  fit <- .estimand_fit("binomial", "hierarchical", n_draws = 10L)
  # The ranks of a new study, with its seed and with the default one, as
  # they were before ranks took a baseline: nothing else is drawn. (The
  # values are those of the fixture's between-study SDs of 0.2 to 6.)
  rank_draws <- function(x) unname(as.matrix(x[grep("^rank", names(x))]))
  plain <- posterior_ranks(fit, FALSE, population = "S1",
                           study_effect = "new", seed = 5, summary = FALSE)
  expect_identical(rank_draws(plain), matrix(c(
    3L, 1L, 3L, 3L, 1L, 3L, 2L, 2L, 2L, 1L, 1L, 3L, 2L, 2L, 3L, 1L, 3L, 3L,
    1L, 2L, 2L, 2L, 1L, 1L, 2L, 2L, 1L, 1L, 3L, 3L
  ), 10L))
  default <- posterior_ranks(fit, FALSE, population = "S1",
                             study_effect = "new", summary = FALSE)
  expect_identical(rank_draws(default), matrix(c(
    1L, 3L, 1L, 3L, 2L, 3L, 3L, 3L, 2L, 3L, 2L, 2L, 2L, 2L, 3L, 2L, 2L, 1L,
    3L, 2L, 3L, 1L, 3L, 1L, 1L, 1L, 1L, 2L, 1L, 1L
  ), 10L))
  expect_identical(posterior_ranks(fit, FALSE, population = "S1",
                                   study_effect = "new", seed = 5,
                                   summary = FALSE, baseline = NULL),
                   plain)
  expect_null(attr(plain, "calibration"))
  expect_error(posterior_ranks(fit, FALSE, population = "S1",
                               baseline_trt = "B"),
               "`baseline_trt` applies with `baseline` only.", fixed = TRUE)
  expect_error(posterior_rank_probs(fit, FALSE, population = "S1",
                                    baseline_type = "link"),
               "`baseline_type` applies with `baseline` only.", fixed = TRUE)
})

test_that("ranks are taken within each joint draw on the calibrated means", {
  withr::local_options(mlumr.quiet_relaxed_index = TRUE)
  fit <- .cal_fit()
  args <- list(fit, newdata = .cal_newdata, baseline = 0.3, baseline_trt = "B")
  r <- do.call(posterior_ranks, c(args, lower_better = FALSE,
                                  summary = FALSE))
  pred <- do.call(predict, c(args, type = "link", summary = FALSE))
  expect_identical(unname(as.matrix(r[1:2])), .rank_rows(-as.matrix(pred)))
  expect_identical(attr(r, "calibration")$draws$shift,
                   attr(pred, "calibration")$draws$shift)
  p <- do.call(posterior_rank_probs, c(args, lower_better = FALSE))
  expect_equal(p[["p_rank[1]"]][1], mean(pred[[1]] > pred[[2]]))
  out <- paste(utils::capture.output(print(p)), collapse = " ")
  expect_match(out, "For treatment B in this target population")
  expect_error(posterior_ranks(fit, FALSE, baseline = 0.3,
                               baseline_trt = "B"),
               "given by `newdata`")
  surv <- fit
  surv$family <- "survival"
  expect_error(posterior_ranks(surv, FALSE, newdata = .cal_newdata,
                               baseline = 0.3, baseline_trt = "B"),
               "not available for survival fits")
})

test_that("calibrated ranks keep their order where every risk rounds to one", {
  withr::local_options(mlumr.quiet_relaxed_index = TRUE)
  fit <- .cal_fit()
  args <- list(fit, newdata = .cal_newdata, baseline = 40, baseline_trt = "B",
               baseline_type = "link")
  response <- do.call(predict, c(args, summary = FALSE))
  expect_true(all(response == 1))
  link <- do.call(predict, c(args, type = "link", summary = FALSE))
  r <- do.call(posterior_ranks, c(args, lower_better = FALSE,
                                  summary = FALSE))
  expect_identical(unname(as.matrix(r[1:2])), .rank_rows(-as.matrix(link)))
  expect_gt(length(unique(r[[1]])), 1L)
  # The same for treatments of a fit of the second shape.
  net <- .estimand_fit("binomial", "treatment", n_draws = 20L)
  nd <- .cal_net_newdata
  p <- predict(net, newdata = nd, baseline = 40, baseline_trt = "A",
               baseline_type = "link", summary = FALSE)
  expect_true(all(as.matrix(p) > 1 - 1e-12))
  lp <- predict(net, newdata = nd, baseline = 40, baseline_trt = "A",
                baseline_type = "link", type = "link", summary = FALSE)
  rn <- posterior_ranks(net, FALSE, newdata = nd, baseline = 40,
                        baseline_trt = "A", baseline_type = "link",
                        summary = FALSE)
  expect_identical(unname(as.matrix(rn[1:3])), .rank_rows(-as.matrix(lp)))
})

test_that("a calibration can reverse the ranks of pooled arms", {
  # No covariate effect; A has intercept 0 in both its arms, B arms at -2
  # and 2, C far below. Pooled on the risk difference with equal weights,
  # B ranks above A at a shift of -2 and below it at a shift of 2.
  fit <- .estimand_fit("binomial", "study", n_draws = 4L)
  fit$draws[grep("^beta\\[", names(fit$draws))] <- 0
  mu <- c(0, -2, 0, 2, -10, -10)
  for (i in seq_along(mu)) fit$draws[[sprintf("mu[%d]", i)]] <- mu[i]
  w <- c(S1 = 1, S2 = 1, S3 = 1, S4 = 1, S5 = 1, S6 = 1)
  rank_at <- function(b) {
    r <- posterior_ranks(fit, FALSE, newdata = .cal_net_newdata, effect = "rd",
                         weights = w, baseline = stats::plogis(b),
                         baseline_trt = "S1 (A)", summary = FALSE)
    expect_equal(attr(r, "calibration")$draws$shift, rep(b, 4L),
                 tolerance = 1e-9)
    unlist(r[1L, 1:2])
  }
  expect_identical(unname(rank_at(-2)), c(2L, 1L))
  expect_identical(unname(rank_at(2)), c(1L, 2L))
})

test_that("ranks of an imputed fit stack the calibrated joint draws", {
  withr::local_options(mlumr.quiet_relaxed_index = TRUE)
  fit <- .cal_fit()
  mi <- structure(list(fits = list(fit, fit), model = "relaxed"),
                  class = "mlumr_mi_fit")
  b <- distr(stats::qbeta, shape1 = 30, shape2 = 70)
  r <- posterior_ranks(mi, FALSE, newdata = .cal_newdata, baseline = b,
                       baseline_trt = "B", summary = FALSE)
  pred <- predict(mi, newdata = .cal_newdata, baseline = b,
                  baseline_trt = "B", type = "link", summary = FALSE)
  expect_identical(unname(as.matrix(r[1:2])),
                   .rank_rows(-unname(as.matrix(pred))))
  expect_identical(attr(r, "calibration")$draws,
                   attr(pred, "calibration")$draws)
  s <- posterior_ranks(mi, FALSE, newdata = .cal_newdata, baseline = b,
                       baseline_trt = "B")
  expect_true(all(c("between_var", "between_share") %in% names(s)))
})

test_that("solving in chunks of draws gives the unchunked result", {
  # identical(), not a tolerance: every step of a draw's root is
  # elementwise or row by row, so it cannot depend on the other draws in
  # its chunk on any platform.
  withr::local_options(mlumr.quiet_relaxed_index = TRUE)
  u <- withr::with_seed(2026, stats::runif(40))
  spec <- .calibration_spec(distr(stats::qbeta, shape1 = 30, shape2 = 70),
                            "B", NULL, NULL, NULL)
  for (fit in list(.cal_fit(), .cal_fit("normal", "log"),
                   .cal_fit("normal", "identity", "spfa"))) {
    whole <- .calibrate_fit(fit, .cal_newdata, spec, u, cells = 1e6)
    # Four rows a draw: chunks of one, two and three draws, the last short.
    for (cells in c(4, 9, 12)) {
      parts <- .calibrate_fit(fit, .cal_newdata, spec, u, cells = cells)
      expect_identical(parts$draws, whole$draws)
      expect_identical(parts$fit$draws, whole$fit$draws)
    }
  }
  net <- .estimand_fit("binomial", "study", n_draws = 20L)
  spec$trt <- "S3 (B)"
  u <- u[1:20]
  whole <- .calibrate_fit(net, .cal_net_newdata, spec, u)
  parts <- .calibrate_fit(net, .cal_net_newdata, spec, u, cells = 7)
  expect_identical(parts$draws, whole$draws)
  # A failed draw is counted in its chunk.
  spec$trt <- "B"
  fit <- .cal_fit()
  fit$draws$mu_comparator[39] <- NaN
  expect_error(.calibrate_fit(fit, .cal_newdata, spec, rep(0.5, 40),
                              cells = 8),
               "1 of 40 draws: 1 with fit draws that are not finite")
})
