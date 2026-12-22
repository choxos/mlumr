# Tests for conditional_effects() and conditional_predict()
# These require a fitted model so they are slow.

make_conditional_fit <- function() {
  draws <- data.frame(
    mu_index = c(1000, 1),
    mu_comparator = c(-1000, 0),
    check.names = FALSE
  )
  draws[["beta[1]"]] <- c(0, 0.5)

  structure(
    list(
      draws = draws,
      family = "binomial",
      link = "logit",
      model = "spfa",
      data = list(
        covariates = "x",
        ipd = list(data = data.frame(x = c(0, 2))),
        index_treatment = "A",
        comparator_treatment = "B"
      )
    ),
    class = c("mlumr_fit", "list")
  )
}


test_that("conditional summaries validate arguments and newdata", {
  fit <- make_conditional_fit()

  expect_error(conditional_effects(list()), "`object` must be an mlumr_fit object")
  expect_error(conditional_effects(fit, effect = c("rd", "rr")),
               "`effect` must be a single non-missing string")
  expect_error(conditional_effects(fit, summary = NA),
               "`summary` must be TRUE or FALSE")
  expect_error(conditional_effects(fit, probs = c(0.5, 0.5)),
               "`probs` must be unique")

  expect_error(conditional_predict(fit, type = "r"), "`type` must be one of")
  expect_error(conditional_predict(fit, newdata = list(x = 0)),
               "`newdata` must be a data frame")
  expect_error(conditional_predict(fit, newdata = data.frame(x = numeric(0))),
               "`newdata` must contain at least one row")
  expect_error(conditional_predict(fit, newdata = data.frame(z = 0)),
               "Missing covariates")
  expect_error(conditional_predict(fit, newdata = data.frame(x = "0")),
               "must be numeric")
  expect_error(conditional_predict(fit, newdata = data.frame(x = Inf)),
               "must be finite")
  # The order of two columns of one name must not choose the profile.
  expect_error(conditional_predict(fit, newdata = data.frame(
    x = 0, x = 2, check.names = FALSE
  )), "Several columns of `newdata` have the name `x`", fixed = TRUE)

  broken <- fit
  broken$draws[["beta[1]"]] <- NULL
  expect_error(conditional_effects(broken, newdata = data.frame(x = 0)),
               "Missing conditional parameter draw column")
})


test_that("newdata columns of class integer64 are read as their values", {
  skip_if_not_installed("bit64")
  fit <- make_conditional_fit()
  whole <- data.frame(x = c(0, 60))
  long <- data.frame(x = bit64::as.integer64(c(0, 60)))
  expect_identical(conditional_predict(fit, newdata = long),
                   conditional_predict(fit, newdata = whole))
  long$x <- bit64::as.integer64(c("0", "9007199254740993"))
  expect_error(conditional_predict(fit, newdata = long),
               "holds whole numbers a double cannot hold exactly")
})


test_that("conditional link effects use eta differences directly", {
  fit <- make_conditional_fit()

  effects <- conditional_effects(
    fit,
    newdata = data.frame(x = 0),
    effect = "link_effect",
    summary = FALSE
  )
  expect_equal(effects$link_effect, c(2000, 1))

  lor_alias <- conditional_effects(
    fit,
    newdata = data.frame(x = 0),
    effect = "lor",
    summary = FALSE
  )
  expect_equal(lor_alias$link_effect, c(2000, 1))

  rr <- conditional_effects(
    fit,
    newdata = data.frame(x = 0),
    effect = "rr",
    summary = FALSE
  )
  expect_identical(rr$rr[1], Inf)
  expect_equal(rr$rr[2], plogis(1) / plogis(0))

  link_pred <- conditional_predict(
    fit,
    newdata = data.frame(x = 0),
    type = "link",
    summary = FALSE
  )
  expect_equal(link_pred$index, c(1000, 1))
  expect_equal(link_pred$comparator, c(-1000, 0))
})


test_that("conditional_effects works with default and custom newdata", {
  skip_on_cran()

  set.seed(2026)
  n <- 80
  x1 <- rbinom(n, 1, 0.5)
  outcome <- rbinom(n, 1, plogis(-0.3 + 0.8 * x1))

  ipd_df <- data.frame(trt = "A", outcome = outcome, x1 = x1)
  agd_df <- data.frame(trt = "B", n_total = 200, n_events = 70, x1_mean = 0.4)

  ipd <- set_ipd(ipd_df, "trt", "outcome", "x1")
  agd <- set_agd(agd_df, "trt", outcome_n = "n_total",
                 outcome_r = "n_events", cov_means = "x1_mean")
  dat <- combine_data(ipd, agd)
  dat <- add_integration(dat, n_int = 32,
                         x1 = distr(qbern, prob = x1_mean))

  fit <- mlumr(dat, model = "spfa", chains = 2, iter = 500,
               warmup = 250, refresh = 0, seed = 2026)

  # Default newdata (IPD means)
  ce <- conditional_effects(fit)
  expect_s3_class(ce, "data.frame")
  expect_true(nrow(ce) > 0)
  expect_true(all(c("profile", "effect", "mean", "sd") %in% names(ce)))

  # Custom newdata
  profiles <- data.frame(x1 = c(0, 1))
  ce2 <- conditional_effects(fit, newdata = profiles)
  expect_s3_class(ce2, "data.frame")
  expect_true(nrow(ce2) >= 2)

  # summary = FALSE returns draws
  ce_draws <- conditional_effects(fit, summary = FALSE)
  expect_s3_class(ce_draws, "data.frame")
  expect_true("profile" %in% names(ce_draws))
  expect_true(nrow(ce_draws) > nrow(ce))
})


test_that("conditional_predict works with response and link types", {
  skip_on_cran()

  set.seed(2026)
  n <- 80
  x1 <- rbinom(n, 1, 0.5)
  outcome <- rbinom(n, 1, plogis(-0.3 + 0.8 * x1))

  ipd_df <- data.frame(trt = "A", outcome = outcome, x1 = x1)
  agd_df <- data.frame(trt = "B", n_total = 200, n_events = 70, x1_mean = 0.4)

  ipd <- set_ipd(ipd_df, "trt", "outcome", "x1")
  agd <- set_agd(agd_df, "trt", outcome_n = "n_total",
                 outcome_r = "n_events", cov_means = "x1_mean")
  dat <- combine_data(ipd, agd)
  dat <- add_integration(dat, n_int = 32,
                         x1 = distr(qbern, prob = x1_mean))

  fit <- mlumr(dat, model = "spfa", chains = 2, iter = 500,
               warmup = 250, refresh = 0, seed = 2026)

  # Response type (default)
  cp <- conditional_predict(fit, type = "response")
  expect_s3_class(cp, "data.frame")
  expect_true(nrow(cp) > 0)
  expect_true(all(c("treatment", "mean") %in% names(cp)))

  # Link type
  cp_link <- conditional_predict(fit, type = "link")
  expect_s3_class(cp_link, "data.frame")
  expect_true(nrow(cp_link) > 0)

  # Custom newdata
  profiles <- data.frame(x1 = c(0, 1))
  cp2 <- conditional_predict(fit, newdata = profiles)
  expect_true(nrow(cp2) >= 4)  # 2 profiles x 2 treatments

  # summary = FALSE
  cp_draws <- conditional_predict(fit, summary = FALSE)
  expect_s3_class(cp_draws, "data.frame")
  expect_true(nrow(cp_draws) > nrow(cp))
})

# R names a quantile with `format()`, which prints to the display precision,
# while every lookup in the package builds the name from the probability
# itself. The two agree for a round probability and not otherwise, so a
# caller asking for a third got a column of NA out of finite draws. The
# summary now carries the package's own names, so no lookup can disagree
# with them.

test_that("a quantile whose name R would round is still reported", {
  s <- mlumr:::.summarize_draw_vector(c(0, 1, 2), probs = c(1 / 3, 0.5))
  qname <- mlumr:::.quantile_names(1 / 3)
  # The two spellings, which is the whole of the bug.
  expect_false(identical(qname, paste0("q", names(stats::quantile(0, 1 / 3)))))
  expect_true(qname %in% names(s))
  expect_equal(unname(s[[qname]]), 2 / 3)
  expect_false(is.na(s[[qname]]))

  # And the matrix summary agrees with the vector one it is built from.
  m <- mlumr:::.summarize_draw_matrix(matrix(c(0, 1, 2, 3, 4, 5), ncol = 2),
                                      probs = c(1 / 3, 0.5))
  expect_true(qname %in% names(m))
  expect_false(anyNA(m[[qname]]))
})


# ---- Survival conditional predictions by type -------------------------------

# A survival fit from three stored draws with one covariate: a Weibull with a
# shape per study, or an M-spline baseline with a basis per study.
make_conditional_surv_fit <- function(kind = c("weibull", "mspline")) {
  kind <- match.arg(kind)
  draws <- data.frame(mu_index = c(-0.2, 0.1, 0.3),
                      mu_comparator = c(-0.5, -0.4, 0.2),
                      `beta[1]` = c(0.4, 0.5, 0.6), check.names = FALSE)
  sd <- list(n_strata = 2L)
  if (kind == "weibull") {
    draws$aux_val <- c(1.2, 1.3, 1.4)
    draws$aux_val_cmp <- c(0.8, 0.9, 1.1)
    surv_info <- list(kind = "parametric", dist_code = 2L,
                      distribution = "weibull", is_ph = TRUE)
  } else {
    draws[c("scoef_idx[1]", "scoef_idx[2]")] <- cbind(c(0.3, 0.4, 0.5),
                                                      c(0.7, 0.6, 0.5))
    draws[c("scoef_cmp[1]", "scoef_cmp[2]")] <- cbind(c(0.2, 0.6, 0.1),
                                                      c(0.8, 0.4, 0.9))
    surv_info <- list(kind = "mspline", is_ph = TRUE)
    sd <- c(sd, list(
      n_scoef = 2L,
      pred_basis = cbind(c(0.9, 0.5, 0.1), c(0.1, 0.4, 0.8)),
      pred_ibasis = cbind(c(0.4, 0.8, 0.95), c(0.05, 0.3, 0.7)),
      pred_basis_cmp = cbind(c(0.7, 0.4, 0.2), c(0.3, 0.6, 0.6)),
      pred_ibasis_cmp = cbind(c(0.3, 0.6, 0.9), c(0.1, 0.4, 0.8))
    ))
  }
  structure(list(
    family = "survival", model = "spfa", draws = draws, surv_info = surv_info,
    pred_times = c(0.5, 1, 2), stan_data = sd,
    data = list(covariates = "x", index_treatment = "A",
                comparator_treatment = "B",
                ipd = list(data = data.frame(x = c(0, 1))))
  ), class = "mlumr_fit")
}

test_that("survival conditional_predict honors the survival types", {
  nd <- data.frame(x = c(-1, 1.5))
  times <- c(0.5, 1, 2)
  for (kind in c("weibull", "mspline")) {
    fit <- make_conditional_surv_fit(kind)
    d <- fit$draws
    curves <- function(type) {
      conditional_predict(fit, newdata = nd, type = type, summary = FALSE)
    }
    surv <- curves("survival")
    expect_identical(conditional_predict(fit, newdata = nd, summary = FALSE),
                     surv, info = kind)
    haz <- curves("hazard")
    cumhaz <- curves("cumhaz")
    tcols <- sprintf("t_%.15g", times)
    for (p in 1:2) {
      for (trt in c("A", "B")) {
        rows <- surv$profile == p & surv$treatment == trt
        cmp <- trt == "B"
        eta <- (if (cmp) d$mu_comparator else d$mu_index) + d[["beta[1]"]] * nd$x[p]
        if (kind == "weibull") {
          a <- if (cmp) d$aux_val_cmp else d$aux_val
          want_h <- outer(seq_along(eta), times, function(i, t) {
            a[i] * t^(a[i] - 1) * exp(eta[i])
          })
          want_ch <- outer(seq_along(eta), times, function(i, t) {
            t^a[i] * exp(eta[i])
          })
        } else {
          sfx <- if (cmp) "_cmp" else ""
          scoef <- as.matrix(d[, sprintf("scoef_%s[%d]", if (cmp) "cmp" else "idx", 1:2)])
          want_h <- scoef %*% t(fit$stan_data[[paste0("pred_basis", sfx)]]) * exp(eta)
          want_ch <- scoef %*% t(fit$stan_data[[paste0("pred_ibasis", sfx)]]) * exp(eta)
        }
        info <- paste(kind, p, trt)
        expect_equal(unname(as.matrix(haz[rows, tcols])), unname(want_h),
                     tolerance = 1e-12, info = info)
        expect_equal(unname(as.matrix(cumhaz[rows, tcols])), unname(want_ch),
                     tolerance = 1e-12, info = info)
        expect_equal(unname(as.matrix(surv[rows, tcols])), unname(exp(-want_ch)),
                     tolerance = 1e-12, info = info)
      }
    }
    s <- conditional_predict(fit, newdata = nd, type = "hazard")
    expect_identical(names(s)[1:3], c("profile", "treatment", "time"))
    expect_equal(s$mean[s$profile == 1 & s$treatment == "A"],
                 unname(colMeans(haz[haz$profile == 1 & haz$treatment == "A", tcols])),
                 tolerance = 1e-12)
  }
})

test_that("survival conditional_predict refuses the other types by name", {
  fit <- make_conditional_surv_fit()
  for (type in c("response", "link", "rmst", "median", "loghr", "banana")) {
    expect_error(conditional_predict(fit, type = type),
                 sprintf("must be \"survival\", \"hazard\" or \"cumhaz\", not \"%s\"", type),
                 fixed = TRUE)
  }
  expect_error(conditional_predict(fit, type = c("hazard", "cumhaz")),
               "must be \"survival\"", fixed = TRUE)
})
