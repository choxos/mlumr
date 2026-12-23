# The standardized mean difference of the normal family: the marginal mean
# difference divided by the outcome SD the model implies in the population.
# For treatment k, sd_k = sqrt(sigma_k^2 + Var_x(g^{-1}(eta_k(x)))), the
# variance taken over the population's covariate rows with the weights that
# give the marginal mean; the two treatments are pooled as
# sqrt((sd_index^2 + sd_comparator^2) / 2).

# ---- A normal fit built from stored draws ----------------------------------

# Two covariates, IPD rows for the index population and aggregate rows with
# unequal `agd_weight` and different covariate means for the comparator
# population. The `delta_*` draws are computed here by a plain loop, as the
# Stan program computes them, so they are an oracle for the mean difference.
# Under the log link, `shift` moves both intercepts and multiplies `sigma` by
# `exp(shift)`, which multiplies every mean, the mean difference and the
# outcome SD by `exp(shift)` and so leaves the SMD unchanged.
smd_mock_fit <- function(link = "identity", model = "spfa", n_agd = 2L,
                         n_int = 8L, n_draws = 40L, zero_slopes = FALSE,
                         agd_weight = c(30, 10)[seq_len(n_agd)],
                         seed = 2026, shift = 0) {
  withr::local_seed(seed)
  covariates <- c("age", "bmi")
  n_ipd <- 40L
  ipd_raw <- data.frame(age = stats::rnorm(n_ipd, 60, 8),
                        bmi = stats::rnorm(n_ipd, 27, 3))
  agd_mean <- cbind(age = c(66, 54)[seq_len(n_agd)],
                    bmi = c(29, 25)[seq_len(n_agd)])
  int_raw <- array(NA_real_, c(n_agd, n_int, 2L),
                   dimnames = list(NULL, NULL, covariates))
  z <- stats::qnorm((seq_len(n_int) - 0.5) / n_int)
  for (k in seq_len(n_agd)) {
    int_raw[k, , 1] <- agd_mean[k, 1] + 8 * z
    int_raw[k, , 2] <- agd_mean[k, 2] + 3 * rev(z)
  }
  center <- c(age = 61, bmi = 27.5)
  x_ipd <- sweep(as.matrix(ipd_raw), 2, center)
  x_int <- sweep(int_raw, 3, center)

  if (identical(link, "log")) {
    mu_i <- stats::rnorm(n_draws, log(100), 0.02)
    mu_c <- stats::rnorm(n_draws, log(110), 0.02)
    slope_i <- cbind(stats::rnorm(n_draws, 0.02, 0.002),
                     stats::rnorm(n_draws, -0.03, 0.002))
    slope_c <- cbind(stats::rnorm(n_draws, 0.005, 0.002),
                     stats::rnorm(n_draws, 0.04, 0.002))
    sigma <- stats::rgamma(n_draws, 100, 10)
    mu_i <- mu_i + shift
    mu_c <- mu_c + shift
    sigma <- sigma * exp(shift)
    inv <- exp
  } else {
    mu_i <- stats::rnorm(n_draws, 140, 1)
    mu_c <- stats::rnorm(n_draws, 145, 1)
    slope_i <- cbind(stats::rnorm(n_draws, 1, 0.05),
                     stats::rnorm(n_draws, 0.5, 0.05))
    slope_c <- cbind(stats::rnorm(n_draws, 0.3, 0.05),
                     stats::rnorm(n_draws, -0.8, 0.05))
    sigma <- stats::rgamma(n_draws, 100, 12.5)
    inv <- identity
  }
  if (identical(model, "spfa")) slope_c <- slope_i
  if (zero_slopes) slope_i <- slope_c <- slope_i * 0

  draws <- data.frame(mu_index = mu_i, mu_comparator = mu_c, sigma = sigma)
  if (identical(model, "spfa")) {
    for (j in 1:2) draws[[paste0("beta[", j, "]")]] <- slope_i[, j]
  } else {
    for (j in 1:2) {
      draws[[paste0("beta_index[", j, "]")]] <- slope_i[, j]
      draws[[paste0("beta_comparator[", j, "]")]] <- slope_c[, j]
    }
  }
  # Marginal means by a plain loop over the rows.
  mean_at <- function(x, d) {
    c(index = inv(mu_i[d] + sum(slope_i[d, ] * x)),
      comparator = inv(mu_c[d] + sum(slope_c[d, ] * x)))
  }
  delta_index <- delta_comparator <- numeric(n_draws)
  for (d in seq_len(n_draws)) {
    acc <- 0
    for (i in seq_len(n_ipd)) acc <- acc + mean_at(x_ipd[i, ], d)
    acc <- acc / n_ipd
    delta_index[d] <- acc[["index"]] - acc[["comparator"]]
    acc <- 0
    for (k in seq_len(n_agd)) {
      row <- 0
      for (m in seq_len(n_int)) row <- row + mean_at(x_int[k, m, ], d)
      acc <- acc + agd_weight[k] * row / n_int
    }
    acc <- acc / sum(agd_weight)
    delta_comparator[d] <- acc[["index"]] - acc[["comparator"]]
  }
  draws$delta_index <- delta_index
  draws$delta_comparator <- delta_comparator

  structure(list(
    family = "normal", link = link, model = model, draws = draws,
    data = list(covariates = covariates, ipd = list(data = ipd_raw),
                index_treatment = "A", comparator_treatment = "B"),
    stan_data = list(X_ipd = x_ipd, X_int = x_int,
                     agd_weight = as.array(agd_weight), cov_center = center),
    int_raw = int_raw
  ), class = "mlumr_fit")
}

# Per-draw outcome SD of one treatment in one population, by a plain loop over
# `X_int[k, m, ]` (not the flattening the package uses).
smd_oracle_sd <- function(fit, population, treatment) {
  dr <- fit$draws
  inv <- if (identical(fit$link, "log")) exp else identity
  slope <- if (identical(fit$model, "spfa")) {
    as.matrix(dr[, c("beta[1]", "beta[2]")])
  } else {
    as.matrix(dr[, paste0("beta_", treatment, "[", 1:2, "]")])
  }
  mu <- dr[[paste0("mu_", treatment)]]
  rows <- list()
  wts <- numeric(0)
  if (population == "index") {
    x <- fit$stan_data$X_ipd
    for (i in seq_len(nrow(x))) rows[[i]] <- x[i, ]
    wts <- rep(1, nrow(x))
  } else {
    x <- fit$stan_data$X_int
    aw <- as.numeric(fit$stan_data$agd_weight)
    for (k in seq_len(dim(x)[1])) {
      for (m in seq_len(dim(x)[2])) {
        rows[[length(rows) + 1L]] <- x[k, m, ]
        wts <- c(wts, aw[k] / dim(x)[2])
      }
    }
  }
  wts <- wts / sum(wts)
  vapply(seq_len(nrow(dr)), function(d) {
    m <- vapply(rows, function(r) inv(mu[d] + sum(slope[d, ] * r)), 0)
    mbar <- sum(wts * m)
    sqrt(dr$sigma[d]^2 + sum(wts * (m - mbar)^2))
  }, 0)
}

smd_draws <- function(fit, ...) {
  suppressMessages(marginal_effects(fit, effect = "smd", summary = FALSE, ...))
}

smd_links <- c("identity", "log")

# ---- The definition ---------------------------------------------------------

test_that("with no covariate effect the SMD is the mean difference over sigma", {
  for (link in smd_links) {
    fit <- smd_mock_fit(link, zero_slopes = TRUE)
    out <- smd_draws(fit)
    expect_equal(out$smd_index, fit$draws$delta_index / fit$draws$sigma,
                 tolerance = 1e-12, info = link)
    expect_equal(out$smd_comparator,
                 fit$draws$delta_comparator / fit$draws$sigma,
                 tolerance = 1e-12, info = link)
  }
})

test_that("the pooled SD is the oracle's in each population, link and model", {
  withr::local_options(mlumr.quiet_relaxed_index = TRUE)
  for (link in smd_links) {
    for (model in c("spfa", "relaxed")) {
      info <- paste(link, model)
      fit <- smd_mock_fit(link, model)
      out <- smd_draws(fit)
      for (pop in c("index", "comparator")) {
        pooled <- sqrt((smd_oracle_sd(fit, pop, "index")^2 +
                          smd_oracle_sd(fit, pop, "comparator")^2) / 2)
        expect_equal(out[[paste0("smd_", pop)]],
                     fit$draws[[paste0("delta_", pop)]] / pooled,
                     tolerance = 1e-10, info = paste(info, pop))
      }
    }
  }
})

test_that("the SD matches a direct simulation of outcomes at fixed parameters", {
  withr::local_options(mlumr.quiet_relaxed_index = TRUE)
  n_sim <- 400000L
  for (link in smd_links) {
    fit <- smd_mock_fit(link, "relaxed", n_draws = 1L)
    dr <- fit$draws
    inv <- if (identical(link, "log")) exp else identity
    out <- smd_draws(fit)
    for (pop in c("index", "comparator")) {
      info <- paste(link, pop)
      withr::local_seed(2026)
      if (pop == "index") {
        x <- fit$stan_data$X_ipd[sample.int(nrow(fit$stan_data$X_ipd), n_sim,
                                            replace = TRUE), ]
      } else {
        aw <- as.numeric(fit$stan_data$agd_weight)
        k <- sample.int(length(aw), n_sim, replace = TRUE, prob = aw)
        m <- sample.int(dim(fit$stan_data$X_int)[2], n_sim, replace = TRUE)
        x <- cbind(fit$stan_data$X_int[cbind(k, m, 1L)],
                   fit$stan_data$X_int[cbind(k, m, 2L)])
      }
      sim_sd <- function(trt) {
        b <- unlist(dr[1, paste0("beta_", trt, "[", 1:2, "]")])
        mean_y <- inv(dr[[paste0("mu_", trt)]] + as.vector(x %*% b))
        stats::sd(stats::rnorm(n_sim, mean_y, dr$sigma))
      }
      sd_i <- sim_sd("index")
      sd_c <- sim_sd("comparator")
      # The two treatments differ, so pooling is exercised.
      expect_gt(abs(sd_i - sd_c) / sd_c, 0.05)
      pooled_sim <- sqrt((sd_i^2 + sd_c^2) / 2)
      pooled_fn <- dr[[paste0("delta_", pop)]] / out[[paste0("smd_", pop)]]
      # The covariate spread is a material part of the SD here.
      expect_gt(pooled_fn / dr$sigma, 1.1)
      expect_equal(pooled_fn, pooled_sim, tolerance = 0.01, info = info)
    }
  }
})

test_that("standardize_by = \"residual\" is the mean difference over sigma exactly", {
  withr::local_options(mlumr.quiet_relaxed_index = TRUE)
  for (link in smd_links) {
    for (model in c("spfa", "relaxed")) {
      info <- paste(link, model)
      fit <- smd_mock_fit(link, model)
      out <- smd_draws(fit, standardize_by = "residual")
      expect_identical(out$smd_index, fit$draws$delta_index / fit$draws$sigma,
                       info = info)
      expect_identical(out$smd_comparator,
                       fit$draws$delta_comparator / fit$draws$sigma,
                       info = info)
      nd <- fit$data$ipd$data
      md <- suppressMessages(marginal_effects(fit, newdata = nd, effect = "md",
                                              summary = FALSE))
      tgt <- smd_draws(fit, newdata = nd, standardize_by = "residual")
      expect_identical(tgt$smd_target, md$delta_target / fit$draws$sigma,
                       info = info)
    }
  }
})

test_that("the sign follows the mean difference row of the same call", {
  fit <- smd_mock_fit("identity", "relaxed")
  withr::local_options(mlumr.quiet_relaxed_index = TRUE)
  out <- smd_draws(fit)
  expect_true(any(fit$draws$delta_index < 0) || any(fit$draws$delta_index > 0))
  expect_identical(sign(out$smd_index), sign(fit$draws$delta_index))
  expect_identical(sign(out$smd_comparator), sign(fit$draws$delta_comparator))
})

# ---- Populations and weights -----------------------------------------------

test_that("the comparator variance uses each aggregate row's weight", {
  fit <- smd_mock_fit("identity", "relaxed", agd_weight = c(30, 10))
  withr::local_options(mlumr.quiet_relaxed_index = TRUE)
  out <- smd_draws(fit, population = "comparator")
  expect_named(out, "smd_comparator")
  pooled <- fit$draws$delta_comparator / out$smd_comparator
  oracle <- sqrt((smd_oracle_sd(fit, "comparator", "index")^2 +
                    smd_oracle_sd(fit, "comparator", "comparator")^2) / 2)
  expect_equal(pooled, oracle, tolerance = 1e-10)
  # Equal weights would give a different SD, so the weights are used.
  flat <- fit
  flat$stan_data$agd_weight <- as.array(c(1, 1))
  flat_oracle <- sqrt((smd_oracle_sd(flat, "comparator", "index")^2 +
                         smd_oracle_sd(flat, "comparator", "comparator")^2) / 2)
  expect_gt(max(abs(flat_oracle - oracle) / oracle), 1e-3)
})

test_that("a built-in population equals the same population through newdata", {
  withr::local_options(mlumr.quiet_relaxed_index = TRUE)
  for (link in smd_links) {
    for (sb in c("pooled", "residual")) {
      info <- paste(link, sb)
      fit <- smd_mock_fit(link, "relaxed", n_agd = 1L)
      builtin <- smd_draws(fit, standardize_by = sb)
      idx <- smd_draws(fit, newdata = fit$data$ipd$data, standardize_by = sb)
      expect_equal(idx$smd_target, builtin$smd_index, tolerance = 1e-10,
                   info = info)
      # One aggregate row: its integration points are the population.
      nd <- as.data.frame(matrix(fit$int_raw[1, , ], ncol = 2,
                                 dimnames = list(NULL, c("age", "bmi"))))
      cmp <- smd_draws(fit, newdata = nd, standardize_by = sb)
      expect_equal(cmp$smd_target, builtin$smd_comparator, tolerance = 1e-10,
                   info = info)
    }
  }
})

# ---- Extreme scales ---------------------------------------------------------

# The SMD has no unit, so rescaling every mean and SD must leave it unchanged
# while the squares of those quantities overflow or underflow. Adding 400 to a
# linear predictor rounds it at about 6e-14, and the mean difference and the
# spread of the conditional means are differences of such terms; the largest
# relative change seen here is about 1e-11, so 1e-10 leaves room for that
# rounding and nothing else. Scaling by a power of two is exact, so the
# identity link is held to 1e-14.
test_that("the SMD is unchanged when every mean and SD is rescaled to an extreme", {
  withr::local_options(mlumr.quiet_relaxed_index = TRUE)
  for (model in c("spfa", "relaxed")) {
    for (sb in c("pooled", "residual")) {
      fit <- smd_mock_fit("log", model)
      nd <- fit$data$ipd$data
      base <- smd_draws(fit, standardize_by = sb)
      base_nd <- smd_draws(fit, newdata = nd, standardize_by = sb)
      for (a in c(-400, 400)) {
        info <- paste("log", model, sb, a)
        far <- smd_mock_fit("log", model, shift = a)
        out <- smd_draws(far, standardize_by = sb)
        expect_true(all(is.finite(far$draws$delta_comparator)), info = info)
        expect_equal(out, base, tolerance = 1e-10, info = info)
        expect_equal(smd_draws(far, newdata = nd, standardize_by = sb),
                     base_nd, tolerance = 1e-10, info = info)
      }
      fit <- smd_mock_fit("identity", model)
      base <- smd_draws(fit, standardize_by = sb)
      for (k in c(-560, 560)) {
        far <- fit
        far$draws <- fit$draws * 2^k
        expect_equal(smd_draws(far, standardize_by = sb), base,
                     tolerance = 1e-14, info = paste("identity", model, sb, k))
      }
    }
  }
})

test_that("a zero spread of the conditional means survives an extreme scale", {
  withr::local_seed(2026)
  n_draws <- 6L
  mu_i <- stats::rnorm(n_draws, 0, 0.3)
  mu_c <- stats::rnorm(n_draws, -0.5, 0.3)
  b_c <- stats::rnorm(n_draws, 0.8, 0.1)
  sigma <- stats::rgamma(n_draws, 20, 20)
  x <- matrix(c(-1, 1), ncol = 1)
  w <- c(1, 1)
  # The index slope is zero, so the index treatment's conditional means do not
  # spread at all; the comparator's do.
  one_side <- function(a) {
    list(
      fit = structure(list(
        family = "normal", link = "log", model = "relaxed",
        data = list(covariates = "z"),
        draws = data.frame(mu_index = mu_i + a, mu_comparator = mu_c + a,
                           "beta_index[1]" = 0, "beta_comparator[1]" = b_c,
                           sigma = sigma * exp(a), check.names = FALSE)
      ), class = "mlumr_fit"),
      m_i = exp(mu_i + a),
      m_c = cbind(exp(mu_c + a - b_c), exp(mu_c + a + b_c))
    )
  }
  # Oracle at the ordinary scale: equal weights on two rows give the variance
  # ((m_1 - m_2) / 2)^2.
  ref <- one_side(0)
  md0 <- ref$m_i - rowMeans(ref$m_c)
  v_c <- ((ref$m_c[, 1] - ref$m_c[, 2]) / 2)^2
  oracle <- md0 / sqrt((2 * sigma^2 + v_c) / 2)
  # A single row: neither treatment spreads, so the pooled SD is sigma.
  single <- md0 / sigma
  for (a in c(0, -400, 400)) {
    s <- one_side(a)
    md <- s$m_i - rowMeans(s$m_c)
    for (sb in c("pooled", "residual")) {
      expected <- if (sb == "pooled") oracle else single
      expect_equal(mlumr:::.smd_from_md(s$fit, md, x, w, sb), expected,
                   tolerance = 1e-10, info = paste(a, sb))
    }
    md1 <- s$m_i - exp(mu_c + a - b_c)
    expect_equal(mlumr:::.smd_from_md(s$fit, md1, x[1, , drop = FALSE], 1, "pooled"),
                 (ref$m_i - ref$m_c[, 1]) / sigma, tolerance = 1e-10,
                 info = paste(a, "single row"))
  }
})

# Near the largest double the pooled SD is representable while a sum of
# squares, one treatment's SD or a difference of two means is not. Each
# oracle is written in units of 1e308 so it cannot overflow itself.
test_that("the SMD survives SDs and means near the largest double", {
  withr::local_options(mlumr.quiet_relaxed_index = TRUE)
  big_fit <- function(sigma, b_i) {
    structure(list(
      family = "normal", link = "identity", model = "relaxed",
      data = list(covariates = "z"),
      draws = data.frame(mu_index = 0, mu_comparator = 0,
                         "beta_index[1]" = b_i, "beta_comparator[1]" = 0,
                         sigma = sigma, check.names = FALSE)
    ), class = "mlumr_fit")
  }
  x <- matrix(c(-1, 1), ncol = 1)
  md <- 1e308
  # Both treatments have SD 1.3e308, so the unpooled hypotenuse overflows.
  expect_equal(mlumr:::.smd_from_md(big_fit(1.3e308, 0), md, x, c(1, 1),
                                    "pooled"),
               1 / 1.3, tolerance = 1e-12)
  # The index means are +-1.3e308, so the index SD is sqrt(2) * 1.3e308 and
  # overflows, while the pooled SD is 1.3e308 * sqrt(1.5).
  expect_equal(mlumr:::.smd_from_md(big_fit(1.3e308, 1.3e308), md, x, c(1, 1),
                                    "pooled"),
               1 / (1.3 * sqrt(1.5)), tolerance = 1e-12)
  # Weights 1/4 and 3/4 on means -+1.5e308 put the weighted mean at 0.75e308,
  # so the lower mean minus it is -2.25e308, while the SD of the means is
  # sqrt(3) / 4 * 3e308. The residual SD of 1 is negligible next to it.
  expect_equal(mlumr:::.smd_from_md(big_fit(1, 1.5e308), md, x, c(1, 3),
                                    "pooled"),
               sqrt(2) / (sqrt(3) / 4 * 3), tolerance = 1e-12)
})

# Under the log link a conditional mean can overflow while the marginal mean
# and the pooled SD are representable. Equally weighted rows put the index
# linear predictors at 710 and 0 and the comparator ones at 709 and -1, with
# sigma = 1, so exp(710) overflows. The oracle is written in units of
# exp(709), where every term is an ordinary double.
test_that("a log-link SMD survives a conditional mean that overflows", {
  withr::local_options(mlumr.quiet_relaxed_index = TRUE)
  fit <- smd_mock_fit("log", "relaxed", n_draws = 1L)
  fit$draws$mu_index <- 355
  fit$draws$mu_comparator <- 354
  fit$draws[["beta_index[1]"]] <- fit$draws[["beta_comparator[1]"]] <- 355
  fit$draws[["beta_index[2]"]] <- fit$draws[["beta_comparator[2]"]] <- 0
  fit$draws$sigma <- 1
  m_i <- c(exp(1), exp(-709))
  m_c <- c(1, exp(-710))
  s <- exp(-709)
  md_unit <- mean(m_i) - mean(m_c)
  v_i <- mean((m_i - mean(m_i))^2)
  v_c <- mean((m_c - mean(m_c))^2)
  oracle <- md_unit / sqrt((s^2 + v_i + s^2 + v_c) / 2)
  # Age is centered at 61 and bmi at 27.5, so the covariate is +-1; both row
  # orders.
  for (age in list(c(62, 60), c(60, 62))) {
    nd <- data.frame(age = age, bmi = 27.5)
    md <- suppressMessages(marginal_effects(fit, newdata = nd, effect = "md",
                                            summary = FALSE))
    expect_equal(md[[1]], exp(709) * md_unit, tolerance = 1e-12,
                 info = paste("first age", age[1]))
    expect_equal(smd_draws(fit, newdata = nd)[[1]], oracle,
                 tolerance = 1e-12, info = paste("first age", age[1]))
  }
})

# The marginal mean difference itself can overflow while the SMD is finite:
# comparator log means 710 and 712 against an index mean near zero, sigma = 1.
# In units of exp(711) the SMD is -sqrt(2) (1 + exp(-2)) / (1 - exp(-2)).
test_that("a log-link SMD is finite where its mean difference overflows", {
  withr::local_options(mlumr.quiet_relaxed_index = TRUE)
  fit <- smd_mock_fit("log", "relaxed", n_draws = 1L)
  fit$draws$mu_index <- -711
  fit$draws$mu_comparator <- 711
  fit$draws[["beta_index[1]"]] <- fit$draws[["beta_index[2]"]] <- 0
  fit$draws[["beta_comparator[1]"]] <- 1
  fit$draws[["beta_comparator[2]"]] <- 0
  fit$draws$sigma <- 1
  nd <- data.frame(age = c(60, 62), bmi = 27.5)
  md <- suppressMessages(marginal_effects(fit, newdata = nd, effect = "md",
                                          summary = FALSE))
  expect_identical(md[[1]], -Inf)
  expect_equal(smd_draws(fit, newdata = nd)[[1]],
               -sqrt(2) * (1 + exp(-2)) / (1 - exp(-2)), tolerance = 1e-12)
  # The same rows as the fit's index population, whose stored difference is
  # -Inf: the log marginal means of the program are read instead.
  fit$stan_data$X_ipd <- cbind(c(-1, 1), 0)
  fit$draws$delta_index <- -Inf
  fit$draws$link_y_index_index <- -711
  fit$draws$link_y_comparator_index <- 711 + log(cosh(1))
  expect_equal(smd_draws(fit, population = "index")[[1]],
               -sqrt(2) * (1 + exp(-2)) / (1 - exp(-2)), tolerance = 1e-12)
})

# A draw is rescaled only when one of its conditional means overflows, so
# every other draw keeps the values it had without the rescaling. The
# constants are this function's output before the rescaling existed; one
# covariate and dyadic draws keep the identity link free of
# platform-dependent sums, so it is held bit for bit, and the log link, whose
# `exp()` may differ in the last bit across platforms, to 1e-12.
test_that("the SMD of a draw with no overflowing mean is unchanged", {
  withr::local_options(mlumr.quiet_relaxed_index = TRUE)
  hand_fit <- function(link, shift = 0) {
    structure(list(
      family = "normal", link = link, model = "relaxed",
      data = list(covariates = "z"),
      draws = data.frame(mu_index = c(4.5, 4.25, 4.75) + shift,
                         mu_comparator = c(4.625, 4.5, 4.375) + shift,
                         "beta_index[1]" = c(0.25, -0.125, 0.5),
                         "beta_comparator[1]" = c(0.375, 0.25, -0.25),
                         sigma = c(12.5, 20, 9.75), check.names = FALSE)
    ), class = "mlumr_fit")
  }
  x <- matrix(c(-1, 0.5, 2), ncol = 1)
  w <- c(1, 2, 1)
  md <- c(-7.5, 3.25, 12)
  expect_equal(mlumr:::.smd_from_md(hand_fit("log"), md, x, w, "pooled"),
               c(-0x1.5e10b2aeaab22p-3, 0x1.ce7689519e6a1p-4,
                 0x1.79569a0f71c71p-3),
               tolerance = 1e-12)
  expect_identical(mlumr:::.smd_from_md(hand_fit("identity"), md, x, w,
                                        "pooled"),
                   c(-0x1.3316763b27869p-1, 0x1.4cc81ed196f5bp-3,
                     0x1.3ac9389d5edf9p+0))
  # On the rescaled path a zero, missing or undefined mean difference keeps
  # its meaning.
  out <- mlumr:::.smd_from_md(hand_fit("log", 710), c(0, NA, NaN), x, w,
                              "pooled")
  expect_identical(out[1], 0)
  expect_true(is.na(out[2]))
  expect_true(is.nan(out[3]))
})

# ---- Output -----------------------------------------------------------------

test_that("effect = \"smd\" returns only the SMD and \"all\" does not gain it", {
  fit <- smd_mock_fit()
  nd <- fit$data$ipd$data
  s <- marginal_effects(fit, effect = "smd")
  expect_identical(s$effect, c("SMD", "SMD"))
  expect_identical(s$population, c("Index", "Comparator"))
  expect_identical(s$variable, c("smd_index", "smd_comparator"))
  expect_identical(attr(s, "standardize_by"), "pooled")
  expect_s3_class(s, "mlumr_marginal_effects")
  expect_identical(marginal_effects(fit, effect = "smd",
                                    population = "index")$variable, "smd_index")
  t <- marginal_effects(fit, effect = "smd", newdata = nd,
                        standardize_by = "residual")
  expect_identical(t$effect, "SMD")
  expect_identical(t$population, "Target")
  expect_identical(attr(t, "standardize_by"), "residual")
  expect_named(smd_draws(fit, newdata = nd), "smd_target")
  expect_identical(marginal_effects(fit)$effect, c("MD", "MD"))
  expect_identical(marginal_effects(fit, newdata = nd)$effect, "MD")
  expect_identical(marginal_effects(fit, effect = "md", newdata = nd)$effect,
                   "MD")
  expect_s3_class(plot(s), "ggplot")
})

# ---- Refusals ---------------------------------------------------------------

test_that("the SMD is refused outside the normal family", {
  fit <- smd_mock_fit()
  for (family in c("binomial", "poisson", "negbinomial", "survival")) {
    other <- fit
    other$family <- family
    expect_error(marginal_effects(other, effect = "smd"),
                 paste0("normal family only.*", family), info = family)
    expect_error(marginal_effects(other, effect = "smd",
                                  newdata = fit$data$ipd$data),
                 paste0("normal family only.*", family), info = family)
  }
})

test_that("standardize_by is checked and belongs to the SMD only", {
  fit <- smd_mock_fit()
  expect_error(marginal_effects(fit, effect = "smd", standardize_by = "index"),
               "`standardize_by` must be one of")
  expect_error(marginal_effects(fit, effect = "smd",
                                standardize_by = c("pooled", "residual", "x")),
               "`standardize_by` must be one of")
  expect_error(marginal_effects(fit, effect = "md", standardize_by = "pooled"),
               "`standardize_by` applies to `effect = \"smd\"` only")
  expect_error(marginal_effects(fit, standardize_by = "residual"),
               "`standardize_by` applies to `effect = \"smd\"` only")
})

test_that("naive() and stc() results neither give nor report the SMD", {
  withr::local_seed(2026)
  ipd <- set_ipd(data.frame(trt = "A", age = stats::rnorm(80, 60, 8),
                            y = stats::rnorm(80, 140, 15)),
                 treatment = "trt", outcome = "y", covariates = "age",
                 family = "normal")
  agd <- set_agd(data.frame(trt = "B", n = 60, y_mean = 145, y_se = 2,
                            age_mean = 65, age_sd = 8),
                 treatment = "trt", family = "normal", outcome_n = "n",
                 outcome_mean = "y_mean", outcome_se = "y_se",
                 cov_means = "age_mean", cov_sds = "age_sd")
  dat <- suppressWarnings(
    add_integration(combine_data(ipd, agd), n_int = 32, verbose = FALSE,
                    age = distr(qnorm, mean = age_mean, sd = age_sd))
  )
  for (res in list(naive(dat), suppressWarnings(stc(dat)))) {
    expect_error(marginal_effects(res, effect = "smd"),
                 "`object` must be an mlumr_fit object")
    expect_false(any(grepl("SMD", mlumr:::.effect_measures_df(res)$Measure,
                           ignore.case = TRUE)))
  }
})

# ---- A fitted model ---------------------------------------------------------

test_that("a fitted normal model gives the same SMD for a population and its newdata", {
  skip_on_cran()
  withr::local_seed(2026)
  ipd_df <- data.frame(trt = "A", age = stats::rnorm(150, 60, 8))
  ipd_df$y <- 140 + 0.8 * (ipd_df$age - 60) + stats::rnorm(150, 0, 8)
  ipd <- set_ipd(ipd_df, treatment = "trt", outcome = "y", covariates = "age",
                 family = "normal")
  agd <- set_agd(data.frame(trt = "B", n = 120, y_mean = 150, y_se = 1.2,
                            age_mean = 65, age_sd = 8),
                 treatment = "trt", family = "normal", outcome_n = "n",
                 outcome_mean = "y_mean", outcome_se = "y_se",
                 cov_means = "age_mean", cov_sds = "age_sd")
  dat <- suppressWarnings(
    add_integration(combine_data(ipd, agd), n_int = 32, verbose = FALSE,
                    age = distr(qnorm, mean = age_mean, sd = age_sd))
  )
  for (link in smd_links) {
    fit <- suppressWarnings(mlumr(dat, link = link, chains = 2, iter = 400,
                                  warmup = 200, seed = 2026, refresh = 0,
                                  verbose = FALSE))
    int_rows <- as.data.frame(matrix(dat$integration_points[1, , ], ncol = 1,
                                     dimnames = list(NULL, "age")))
    for (sb in c("pooled", "residual")) {
      info <- paste(link, sb)
      builtin <- marginal_effects(fit, effect = "smd", standardize_by = sb)
      idx <- marginal_effects(fit, effect = "smd", standardize_by = sb,
                              newdata = ipd_df["age"])
      cmp <- marginal_effects(fit, effect = "smd", standardize_by = sb,
                              newdata = int_rows)
      for (cl in c("mean", "sd", "q2.5", "q50", "q97.5")) {
        expect_equal(idx[[cl]], builtin[[cl]][1], tolerance = 1e-6,
                     info = paste(info, "index", cl))
        expect_equal(cmp[[cl]], builtin[[cl]][2], tolerance = 1e-6,
                     info = paste(info, "comparator", cl))
      }
    }
    raw <- marginal_effects(fit, effect = "smd", summary = FALSE,
                            standardize_by = "residual")
    expect_identical(raw$smd_index, fit$draws$delta_index / fit$draws$sigma,
                     info = link)
  }
})
