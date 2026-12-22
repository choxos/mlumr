# stc(penalty = "firth"): the binary outcome model by a likelihood penalized
# with Jeffreys' prior, its intercept estimated again. The oracles are the
# definitions: the penalized log likelihood written out here, and the closed
# forms of saturated models.

# The plain penalized fit, without the second estimate of the intercept.
.pen_plain <- function(x, y, link = "logit", offset = NULL) {
  mlumr:::.stc_scoring_fit(x, y, offset = offset,
                           family = stats::binomial(link),
                           refit_intercept = FALSE)
}

.pen_full <- function(x, y, link = "logit", offset = NULL) {
  mlumr:::.stc_scoring_fit(x, y, offset = offset,
                           family = stats::binomial(link))
}

# l(beta) + 0.5 log det(X' W X) from the definitions.
.pen_objective <- function(beta, x, y, link, offset = 0) {
  fam <- stats::binomial(link)
  eta <- drop(x %*% beta) + offset
  p <- fam$linkinv(eta)
  w <- fam$mu.eta(eta)^2 / (p * (1 - p))
  sum(stats::dbinom(y, 1, p, log = TRUE)) +
    0.5 * as.numeric(determinant(crossprod(x, w * x))$modulus)
}

.pen_design <- function(n = 60L, seed = 2026) {
  withr::local_seed(seed)
  x <- cbind(1, stats::rnorm(n), stats::rbinom(n, 1, 0.3))
  colnames(x) <- c("(Intercept)", "x1", "x2")
  x
}

# Two-treatment data: `x1` continuous, `x2` a rare binary covariate. Under
# "quasi" every patient with x2 = 1 has the event; under "complete" the
# event is x1 > 0.
.pen_frame <- function(kind = "quasi", n = 60L, seed = 2026) {
  withr::local_seed(seed)
  x1 <- stats::rnorm(n)
  x2 <- rep(0:1, c(n - n %/% 12L, n %/% 12L))
  y <- switch(kind,
    ordinary = stats::rbinom(n, 1, stats::plogis(-0.3 + 0.7 * x1)),
    quasi = ifelse(x2 == 1, 1L,
                   stats::rbinom(n, 1, stats::plogis(-0.3 + 0.7 * x1))),
    complete = as.integer(x1 > 0),
    none = rep(0L, n),
    all = rep(1L, n)
  )
  data.frame(trt = "A", study = "S1", y = y, x1 = x1, x2 = x2, fu = 2)
}

.pen_points <- function(dat) {
  add_integration(dat, n_int = 64L, verbose = FALSE,
                  cor = diag(2), cor_adjust = "none",
                  x1 = distr(stats::qnorm, mean = x1_mean, sd = x1_sd),
                  x2 = distr(qbern, prob = x2_mean))
}

.pen_agd <- function(trt = "B", study = "S2") {
  set_agd(data.frame(trt = trt, study = study, n = 150, r = 60,
                     x1_mean = 0.2, x1_sd = 1, x2_mean = 0.15),
          "trt", outcome_n = "n", outcome_r = "r",
          cov_means = c("x1_mean", "x2_mean"), cov_sds = c("x1_sd", NA),
          cov_types = c("continuous", "binary"), study = "study")
}

.pen_data <- function(kind = "quasi", ...) {
  .pen_points(combine_data(
    set_ipd(.pen_frame(kind, ...), "trt", "y", c("x1", "x2"),
            study = "study"),
    .pen_agd()
  ))
}

test_that("a saturated logit adds half an event to each cell", {
  # One cell: r events of n give (r + 1/2) / (n + 1).
  one <- matrix(1, 12, 1, dimnames = list(NULL, "(Intercept)"))
  for (r in c(0, 3, 12)) {
    y <- rep(1:0, c(r, 12 - r))
    expect_equal(stats::plogis(.pen_plain(one, y)$coefficients[[1L]]),
                 (r + 0.5) / 13, tolerance = 1e-8)
  }
  # Two groups, one of them without an event: 0 of 9 and 5 of 7.
  x <- cbind("(Intercept)" = 1, g = rep(0:1, c(9, 7)))
  y <- c(rep(0, 9), rep(1:0, c(5, 2)))
  beta <- .pen_plain(x, y)$coefficients
  expect_equal(stats::plogis(c(beta[[1L]], sum(beta))),
               c(0.5 / 10, 5.5 / 8), tolerance = 1e-8)
})

test_that("the plain fit maximizes the penalized likelihood for every link", {
  x <- .pen_design()
  offset <- withr::with_seed(2026, log(stats::runif(nrow(x), 0.3, 4)))
  for (case in list(list("logit", 0), list("probit", 0), list("cloglog", 0),
                    list("cloglog", offset))) {
    link <- case[[1L]]
    o <- rep_len(case[[2L]], nrow(x))
    p <- stats::binomial(link)$linkinv(drop(x %*% c(-0.8, 0.7, 0.5)) + o)
    y <- withr::with_seed(2026, stats::rbinom(nrow(x), 1, p))
    # Every patient with x2 = 1 has the event: quasi-complete separation.
    for (outcome in list(y, ifelse(x[, "x2"] == 1, 1, y))) {
      fit <- .pen_plain(x, outcome, link, o)
      expect_true(fit$converged)
      best <- stats::optim(c(0, 0, 0), .pen_objective, x = x, y = outcome,
                           link = link, offset = o, method = "BFGS",
                           control = list(fnscale = -1, reltol = 1e-15,
                                          maxit = 1000))
      expect_equal(unname(fit$coefficients), best$par, tolerance = 1e-4)
      expect_gte(.pen_objective(fit$coefficients, x, outcome, link, o),
                 best$value - 1e-9)
    }
  }
})

test_that("the slopes are the penalized ones and the intercept is refitted", {
  x <- .pen_design()
  y <- withr::with_seed(2026, stats::rbinom(nrow(x), 1, 0.2))
  for (link in c("logit", "probit", "cloglog")) {
    plain <- .pen_plain(x, y, link)$coefficients
    fit <- .pen_full(x, y, link)
    expect_equal(fit$coefficients[-1L], plain[-1L])
    # The one-parameter maximum likelihood fit with the slopes as an offset.
    slopes <- drop(x[, -1L] %*% plain[-1L])
    alone <- stats::glm(y ~ 1 + offset(slopes),
                        family = stats::binomial(link), epsilon = 1e-14)
    expect_equal(fit$coefficients[[1L]], stats::coef(alone)[[1L]],
                 tolerance = 1e-6)
  }
  # Under the logit the mean prediction is then the observed proportion.
  expect_equal(mean(.pen_full(x, y)$fitted.values), mean(y),
               tolerance = 1e-8)
})

test_that("the covariance is the inverse expected information", {
  dat <- .pen_data()
  fit <- stc(dat, penalty = "firth")$glm_fit
  x <- stats::model.matrix(fit)
  p <- stats::plogis(drop(x %*% stats::coef(fit)))
  expect_equal(stats::vcov(fit), solve(crossprod(x, p * (1 - p) * x)),
               tolerance = 1e-8)
  expect_s3_class(summary(fit), "summary.glm")
})

test_that("separated outcomes get a finite estimate, and are refused without", {
  skip_if_not_installed("detectseparation")
  for (kind in c("quasi", "complete")) {
    dat <- .pen_data(kind)
    for (link in c("logit", "probit", "cloglog")) {
      expect_error(suppressWarnings(stc(dat, link = link)),
                   "penalty = \"firth\"", fixed = TRUE)
      expect_silent(res <- stc(dat, link = link, penalty = "firth"))
      expect_true(all(is.finite(c(res$estimate, res$se, res$rd, res$rd_se))))
      expect_identical(res$penalty, "firth")
      expect_identical(res$separation$status, "separated")
    }
  }
  expect_output(print(res), "the outcomes are separated in A")
  expect_output(summary(res), "penalized likelihood")
})

test_that("arms with no events, or all events, are fitted", {
  for (kind in c("none", "all")) {
    dat <- .pen_data(kind)
    expect_error(suppressWarnings(stc(dat)), "separated")
    for (link in c("logit", "probit", "cloglog")) {
      res <- stc(dat, link = link, penalty = "firth")
      expect_true(is.finite(res$estimate) && is.finite(res$se))
      expect_true(res$p_hat_index > 0 && res$p_hat_index < 1)
    }
  }
  # Without slopes the boundary gives (r + 1/2) / (n + 1) under the logit.
  one <- matrix(1, 20, 1, dimnames = list(NULL, "(Intercept)"))
  expect_equal(.pen_full(one, rep(0, 20))$fitted.values[[1L]], 0.5 / 21,
               tolerance = 1e-8)
})

test_that("the units and origin of a covariate do not change the result", {
  frame <- .pen_frame()
  agd <- data.frame(trt = "B", n = 150, r = 60, x1_mean = 0.2, x1_sd = 1,
                    x2_mean = 0.15)
  run <- function(shift, scale) {
    f <- frame
    a <- agd
    f$x1 <- shift + scale * f$x1
    a$x1_mean <- shift + scale * a$x1_mean
    a$x1_sd <- scale * a$x1_sd
    stc(.pen_points(combine_data(
      set_ipd(f, "trt", "y", c("x1", "x2")),
      set_agd(a, "trt", outcome_n = "n", outcome_r = "r",
              cov_means = c("x1_mean", "x2_mean"), cov_sds = c("x1_sd", NA),
              cov_types = c("continuous", "binary"))
    )), penalty = "firth")
  }
  base <- run(0, 1)
  for (moved in list(run(2020, 1), run(0, 1e5), run(-3, 1e-3))) {
    expect_equal(moved[c("estimate", "se", "rd", "rd_se")],
                 base[c("estimate", "se", "rd", "rd_se")], tolerance = 1e-6)
  }
})

test_that("large well-behaved data are close to maximum likelihood", {
  dat <- .pen_data("ordinary", n = 5000L)
  ml <- suppressWarnings(stc(dat))
  pen <- stc(dat, penalty = "firth")
  # The penalty is of order 1 / n, the standard error of order 1 / sqrt(n).
  expect_lt(abs(pen$estimate - ml$estimate), 0.02 * ml$se)
  expect_equal(pen$se, ml$se, tolerance = 0.01)
  expect_false(identical(pen$estimate, ml$estimate))
})

test_that("a collinear design is refused as without the penalty", {
  frame <- .pen_frame("ordinary")
  frame$x2 <- as.integer(frame$x1 > 0)
  frame$x1 <- 2 * frame$x2 - 1
  dat <- suppressWarnings(.pen_points(combine_data(
    set_ipd(frame, "trt", "y", c("x1", "x2")), .pen_agd()
  )))
  for (penalty in c("none", "firth")) {
    expect_error(suppressWarnings(stc(dat, penalty = penalty)),
                 "aliased coefficients")
  }
})

test_that("a penalized fit that does not converge is refused", {
  local_mocked_bindings(
    .stc_jeffreys_scoring = function(z, ...) {
      list(coef = rep(0, ncol(z)), converged = FALSE, iter = 1L)
    },
    .package = "mlumr"
  )
  expect_error(stc(.pen_data(), penalty = "firth"), "did not converge")
})

test_that("an unrun separation check informs and does not warn", {
  local_mocked_bindings(
    .stc_separation_status = function(fit) {
      list(status = "unknown", reason = "the linear program was not run")
    },
    .package = "mlumr"
  )
  expect_silent(res <- stc(.pen_data(), penalty = "firth"))
  expect_identical(res$separation$status, "unknown")
  shown <- utils::capture.output(print(res))
  expect_true(any(grepl("Separation: not checked in A", shown)))
  expect_false(any(grepl("NOT VERIFIED", shown)))
})

test_that("several treatments take the penalty in each arm's model", {
  skip_if_not_installed("detectseparation")
  second <- .pen_frame("ordinary", n = 80L, seed = 2027)
  second$trt <- "C"
  second$study <- "S3"
  arm <- function(f) set_ipd(f, "trt", "y", c("x1", "x2"), study = "study")
  dat <- .pen_points(combine_data(list(arm(.pen_frame()), arm(second)),
                                  .pen_agd()))
  expect_error(stc(dat, population = "S2"),
               "The outcome model of S1 (A): The STC outcome model is separated",
               fixed = TRUE)
  expect_silent(res <- stc(dat, population = "S2", penalty = "firth"))
  expect_identical(attr(res, "penalty"), "firth")
  status <- vapply(attr(res, "separation"), `[[`, "", "status")
  expect_identical(status, c("S1 (A)" = "separated", "S3 (C)" = "not_separated"))
  expect_output(print(res), "the outcomes are separated in S1 (A).",
                fixed = TRUE)
  # The row of the separated arm is the two-treatment result.
  two <- stc(.pen_data(), penalty = "firth")
  row <- res[res$effect == "LOR" & grepl("A", res$contrast) &
               grepl("B", res$contrast), ]
  expect_equal(c(abs(row$estimate), row$se), c(abs(two$estimate), two$se),
               tolerance = 1e-8)
})

test_that("two ordered categories give the binary result", {
  cats <- c("no", "yes")
  frame <- .pen_frame()
  frame$cat <- cats[frame$y + 1L]
  agd <- data.frame(trt = "B", study = "S2", no = 90, yes = 60, x1_mean = 0.2,
                    x1_sd = 1, x2_mean = 0.15)
  dat <- .pen_points(combine_data(
    set_ipd(frame, "trt", "cat", c("x1", "x2"), family = "ordered",
            study = "study", categories = cats),
    set_agd(agd, "trt", family = "ordered", outcome_r = cats,
            categories = cats, cov_means = c("x1_mean", "x2_mean"),
            cov_sds = c("x1_sd", NA), cov_types = c("continuous", "binary"),
            study = "study")
  ))
  res <- stc(dat, population = "S2", penalty = "firth")
  two <- stc(.pen_data(), penalty = "firth")
  lor <- res[res$effect == "LOR", ]
  expect_equal(c(lor$estimate, lor$se), c(two$estimate, two$se),
               tolerance = 1e-8)
  expect_identical(attr(res, "penalty"), "firth")
})

test_that("binary patients paired with counts take the penalty", {
  frames <- .sim_exponential(n_ipd = 60L)
  frames$ipd$fu <- rep(c(0.5, 2, 3), 20)
  frames$ipd$event <- as.integer(frames$ipd$x1 > 0.3)
  dat <- .mixed_data("binomial", "poisson", frames)
  expect_error(suppressWarnings(stc(dat)))
  expect_silent(res <- stc(dat, penalty = "firth"))
  expect_identical(res$family, "poisson")
  expect_identical(res$penalty, "firth")
  expect_true(is.finite(res$estimate) && is.finite(res$se))
  if (requireNamespace("detectseparation", quietly = TRUE)) {
    expect_identical(res$separation$status, "separated")
  }
  # The fitted model carries the offset, and glm() refits its null model.
  fit <- res$glm_fit
  expect_equal(unname(fit$offset), log(frames$ipd$fu))
  expect_true(is.finite(fit$null.deviance))
  # The follow-up in other units moves the log rate of the model alone.
  frames$ipd$fu <- 12 * frames$ipd$fu
  months <- stc(.mixed_data("binomial", "poisson", frames), penalty = "firth")
  expect_equal(stats::coef(months$glm_fit),
               stats::coef(fit) - c(log(12), 0), tolerance = 1e-6)
  expect_equal(months$se, res$se, tolerance = 1e-6)
})

test_that("imputed data carry the penalty into every imputation", {
  skip_if_not_installed("detectseparation")
  # Imputations that differ in one outcome, separated and not.
  first <- .pen_data()
  second <- first
  second$ipd$data$.outcome[[nrow(second$ipd$data)]] <- 0L
  mi <- structure(list(imputations = list(first, second), m = 2L,
                       family = "binomial", covariates = first$covariates,
                       index_treatment = first$index_treatment,
                       comparator_treatment = first$comparator_treatment,
                       has_integration = TRUE), class = "mlumr_mi_data")
  expect_error(suppressWarnings(stc(mi)), "separated")
  pooled <- stc(mi, penalty = "firth")
  each <- lapply(list(first, second), stc, penalty = "firth")
  expect_equal(pooled$estimate, mean(vapply(each, `[[`, 0, "estimate")))
  expect_identical(pooled$penalty, "firth")
  expect_output(print(pooled), "separated in imputation 1.A", fixed = TRUE)
})

test_that("a joint arm pooled over its nodes carries the penalty", {
  skip_if_not_installed("detectseparation")
  dat <- .rc_joint_data(cor = NULL)
  dat$ipd$data$.outcome <- as.integer(dat$ipd$data$x1 > 0)
  expect_error(suppressMessages(suppressWarnings(stc(dat))),
               "penalty = \"firth\"")
  res <- suppressMessages(stc(dat, penalty = "firth"))
  expect_length(res$joint_pool$results, 3L)
  expect_identical(res$penalty, "firth")
  expect_identical(res$separation$status, "separated")
  expect_true(is.finite(res$estimate) && is.finite(res$se))
})

test_that("follow-up times orders of magnitude apart are fitted", {
  # An offset is outside the conditions under which the finiteness of the
  # estimate is published, so extreme ones are tried here.
  x <- .pen_design(20L)[, 1:2]
  for (seed in 1:5) {
    offset <- withr::with_seed(seed, log(10^stats::runif(20, -3, 3)))
    for (y in list(rep(0, 20), rep(1, 20), as.numeric(x[, 2] > 0))) {
      fit <- .pen_full(x, y, "cloglog", offset)
      expect_true(fit$converged)
      expect_true(all(is.finite(fit$coefficients)))
    }
  }
})

test_that("the highest of several local maxima is kept", {
  # Data on which scoring from one common probability alone stops at a
  # local maximum of the penalized likelihood, near the coefficients
  # (0.06, 0.71, -1.51).
  x <- cbind(
    "(Intercept)" = 1,
    x1 = c(-0.7, 1.7, 2.1, 1.5, 0, 1.2, -0.1, 1.1, -0.4, 1, -0.4, 0.3, 0.7,
           -0.3, 0.5, 0.9, 1.9, 1.6, 0.1, 1.1),
    x2 = c(-1.3, -0.2, 0.1, -0.3, 0.7, -0.8, 1.4, 0.8, -0.4, -1.4, -1.4, -0.3,
           0.3, 0.7, 0.4, -0.4, 0.3, -0.3, 1.3, 0)
  )
  y <- c(1, 1, 1, 1, 0, 1, 0, 0, 1, 1, 1, 1, 1, 0, 1, 1, 1, 1, 0, 1)
  climb <- function(start) {
    stats::optim(start, .pen_objective, x = x, y = y, link = "cloglog",
                 method = "BFGS", control = list(fnscale = -1,
                                                 reltol = 1e-14))$value
  }
  best <- .pen_objective(.pen_plain(x, y, "cloglog")$coefficients, x, y,
                         "cloglog")
  expect_gt(best, climb(c(0.06, 0.71, -1.51)) + 1e-3)
  expect_equal(best, climb(c(0.4, 0.54, -2.16)), tolerance = 1e-8)
})

test_that("the penalty is refused where there is no binary outcome model", {
  refused <- function(dat, why) {
    expect_error(suppressMessages(stc(dat, penalty = "firth")), why)
  }
  refused(.sim_several("normal")$data, "family = 'normal' is not binary")
  refused(.sim_several("poisson")$data, "family = 'poisson' is not binary")
  refused(.sim_several("negbinomial")$data,
          "family = 'negbinomial' is not binary")
  refused(.sim_survival_several("three"), "fits survival curves")
  # Count patients beside binary rows: the outcome model is a count model.
  refused(.mixed_data("poisson", "binomial"),
          "family = 'poisson' is not binary")
  # Ordered data with three categories.
  frame <- .pen_frame()
  frame$cat <- c("low", "mid", "high")[1L + frame$y + (frame$x1 > 1)]
  agd <- data.frame(trt = "B", low = 90, mid = 40, high = 20, x1_mean = 0.2,
                    x1_sd = 1, x2_mean = 0.15)
  cats <- c("low", "mid", "high")
  refused(.pen_points(combine_data(
    set_ipd(frame, "trt", "cat", c("x1", "x2"), family = "ordered",
            categories = cats),
    set_agd(agd, "trt", family = "ordered", outcome_r = cats,
            categories = cats, cov_means = c("x1_mean", "x2_mean"),
            cov_sds = c("x1_sd", NA), cov_types = c("continuous", "binary"))
  )), "more than two categories is a cumulative link model")
  refused(.agd_only_sim("binomial")$data, "aggregate sources only")
  expect_error(stc(.pen_data(), penalty = "ridge"), "should be one of")
})

test_that("the default is maximum likelihood, with its result unchanged", {
  dat <- .pen_data("ordinary")
  res <- suppressWarnings(stc(dat))
  frame <- .pen_frame("ordinary")
  ml <- stats::glm(y ~ x1 + x2, family = stats::binomial(), data = frame)
  expect_equal(stats::coef(res$glm_fit), stats::coef(ml))
  expect_equal(stats::vcov(res$glm_fit), stats::vcov(ml))
  expect_identical(res$penalty, "none")
  expect_false(any(grepl("penal", utils::capture.output(print(res)))))
})

test_that("the maximum is found where glm() reports a false one", {
  # glm() converges with coefficients near 1e15 and a log likelihood of -144.
  ipd <- data.frame(
    trt = "A", y = as.integer(seq_len(20) %in% c(12, 14, 15, 18, 20)),
    x = rep(0:1, c(18, 2)),
    z = c(0.2, -0.4, 0.9, 1.8, 1, 1.1, -0.3, 1, 0, 1.6, 0.2, -1, -0.3, 0.5,
          -1.2, 0.3, -0.5, -0.4, -0.6, 1.3)
  )
  agd <- data.frame(trt = "B", n = 100, r = 30, x_mean = 0.1, z_mean = 0,
                    z_sd = 1)
  dat <- add_integration(
    combine_data(
      set_ipd(ipd, "trt", "y", c("x", "z")),
      set_agd(agd, "trt", outcome_n = "n", outcome_r = "r",
              cov_means = c("x_mean", "z_mean"), cov_sds = c(NA, "z_sd"),
              cov_types = c("binary", "continuous"))
    ), n_int = 16L, verbose = FALSE, x = distr(qbern, prob = x_mean),
    z = distr(qnorm, mean = z_mean, sd = z_sd)
  )
  fit <- suppressWarnings(stc(dat, link = "cloglog"))$glm_fit
  loglik <- function(b) {
    rate <- exp(b[1] + b[2] * ipd$x + b[3] * ipd$z)
    sum(ifelse(ipd$y == 1, log(-expm1(-rate)), -rate))
  }
  best <- stats::optim(c(-1, 0, 0), loglik, method = "BFGS",
                       control = list(fnscale = -1, reltol = 1e-14))
  expect_equal(unname(coef(fit)), best$par, tolerance = 1e-5)
  expect_equal(as.numeric(stats::logLik(fit)), best$value, tolerance = 1e-9)
})
