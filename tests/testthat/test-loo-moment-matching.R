# Moment matching in calculate_loo(): the plumbing on conjugate models
# with closed-form leave-one-out (no Stan), and the refusals of fits that do
# not match the installed programs. Pass rules are fixed here, seed 2026.

# Draws are exact posterior draws, four "chains" of 1000.
.toy_chain <- rep(1:4, each = 1000L)
.toy_y <- c(-0.3, 0.2, 0.4, -0.1, 0.1, 5.5)   # the last one is an outlier

# The log Jacobian of sigma^2 = exp(2 u) is added to the toy's log density
# in the unconstrained space, where the densities of moved draws are compared.
.toy_jacobian <- TRUE

# The default threshold at 4000 draws.
.toy_threshold <- 0.5

# Normal mean, known variance one, prior N(0, 10^2). The posterior and each
# leave-one-out posterior are normal; the predictive density of a held-out
# point is N(m_-i, 1 + v_-i).
.toy_known_variance <- function() {
  y <- .toy_y
  post <- function(yy) {
    p <- length(yy) + 1 / 100
    c(m = sum(yy) / p, v = 1 / p)
  }
  withr::local_seed(2026)
  pp <- post(y)
  mu <- stats::rnorm(4000L, pp[["m"]], sqrt(pp[["v"]]))
  exact <- vapply(seq_along(y), function(i) {
    q <- post(y[-i])
    stats::dnorm(y[i], q[["m"]], sqrt(1 + q[["v"]]), log = TRUE)
  }, numeric(1))
  lik <- function(m) {
    vapply(y, function(yi) stats::dnorm(yi, m, 1, log = TRUE), numeric(length(m)))
  }
  ll <- lik(mu)
  engine <- list(
    draws = cbind(mu = mu),
    unconstrain = function(p) p,
    log_prob = function(u) {
      stats::dnorm(u[, 1], 0, 10, log = TRUE) + rowSums(lik(u[, 1]))
    },
    log_lik = function(u) lik(u[, 1]),
    ll = ll
  )
  list(engine = engine, exact = exact, ll = ll)
}

# Normal mean and variance with the conjugate normal inverse gamma prior:
# sigma^2 ~ IG(2, 2), mu | sigma^2 ~ N(0, sigma^2 / 0.1). The leave-one-out
# predictive density is Student t with 2 a_-i degrees of freedom, location
# m_-i and squared scale b_-i (k_-i + 1) / (a_-i k_-i). The engine moves
# (mu, log sigma).
.toy_scale <- function(jacobian = .toy_jacobian) {
  y <- .toy_y
  m0 <- 0
  k0 <- 0.1
  a0 <- 2
  b0 <- 2
  nig <- function(yy) {
    n <- length(yy)
    kn <- k0 + n
    c(m = (k0 * m0 + sum(yy)) / kn, k = kn, a = a0 + n / 2,
      b = b0 + 0.5 * sum((yy - mean(yy))^2) +
        k0 * n * (mean(yy) - m0)^2 / (2 * kn))
  }
  withr::local_seed(2026)
  q <- nig(y)
  s2 <- 1 / stats::rgamma(4000L, q[["a"]], q[["b"]])
  mu <- stats::rnorm(4000L, q[["m"]], sqrt(s2 / q[["k"]]))
  exact <- vapply(seq_along(y), function(i) {
    r <- nig(y[-i])
    sc <- sqrt(r[["b"]] * (r[["k"]] + 1) / (r[["a"]] * r[["k"]]))
    stats::dt((y[i] - r[["m"]]) / sc, 2 * r[["a"]], log = TRUE) - log(sc)
  }, numeric(1))
  lik <- function(m, s) {
    vapply(y, function(yi) stats::dnorm(yi, m, s, log = TRUE), numeric(length(m)))
  }
  engine <- list(
    draws = cbind(mu = mu, sigma = sqrt(s2)),
    unconstrain = function(p) cbind(p[, 1], log(p[, 2])),
    log_prob = function(u) {
      s2 <- exp(2 * u[, 2])
      dens <- -(a0 + 1) * log(s2) - b0 / s2 +
        stats::dnorm(u[, 1], m0, sqrt(s2 / k0), log = TRUE) +
        rowSums(lik(u[, 1], sqrt(s2)))
      if (jacobian) dens + log(2) + 2 * u[, 2] else dens
    },
    log_lik = function(u) lik(u[, 1], exp(u[, 2])),
    ll = lik(mu, sqrt(s2))
  )
  list(engine = engine, exact = exact, ll = engine$ll)
}

.toy_run <- function(toy) {
  ll <- toy$ll
  r_eff <- .relative_eff_from_log_lik(ll, .toy_chain)
  loo0 <- suppressWarnings(loo::loo(ll, r_eff = r_eff))
  loo1 <- suppressWarnings(.loo_mm_run(loo0, toy$engine,
                                       as.list(seq_len(ncol(ll))), r_eff,
                                       list(), .toy_threshold))
  list(before = loo0, after = loo1)
}

test_that("moment matching moves an outlier's PSIS estimate to the exact value", {
  skip_if_not_installed("loo")
  toy <- .toy_known_variance()
  r <- .toy_run(toy)
  out <- length(.toy_y)
  # The outlier is above the threshold before and below it after.
  expect_gt(r$before$diagnostics$pareto_k[out], .toy_threshold)
  expect_lt(r$after$diagnostics$pareto_k[out], .toy_threshold)
  err_psis <- abs(r$before$pointwise[out, "elpd_loo"] - toy$exact[out])
  err_mm <- abs(r$after$pointwise[out, "elpd_loo"] - toy$exact[out])
  expect_lt(err_mm, 0.05)
  expect_lt(err_mm, err_psis)
  # Units below the threshold are not touched; the matched unit has no
  # Monte Carlo SE in the table and a row of diagnostics.
  expect_identical(r$after$pointwise[-out, ], r$before$pointwise[-out, ])
  expect_true(is.na(r$after$pointwise[out, "mcse_elpd_loo"]))
  expect_identical(r$after$moment_match$unit, out)
  expect_identical(r$after$moment_match$k, r$after$diagnostics$pareto_k[out])
  expect_equal(r$after$estimates["elpd_loo", "Estimate"],
               sum(r$after$pointwise[, "elpd_loo"]))
})

test_that("moment matching reads log_prob with the Jacobian of a constrained scale", {
  skip_if_not_installed("loo")
  toy <- .toy_scale()
  r <- .toy_run(toy)
  out <- length(.toy_y)
  expect_gt(r$before$diagnostics$pareto_k[out], 0.7)
  expect_lt(r$after$diagnostics$pareto_k[out], .toy_threshold)
  # Without the Jacobian the matched estimate is off by about 1.5.
  expect_lt(abs(r$after$pointwise[out, "elpd_loo"] - toy$exact[out]), 0.05)
})

test_that("a unit far below log density zero is matched without underflow", {
  skip_if_not_installed("loo")
  toy <- .toy_scale(jacobian = TRUE)
  base <- .toy_run(toy)
  out <- length(.toy_y)
  # A constant added to a unit's log likelihood moves its elpd by the same
  # constant and nothing else; the terms are exponentiated after a shift.
  low <- toy
  low$ll[, out] <- low$ll[, out] - 2000
  low$engine$ll <- low$ll
  f <- toy$engine$log_lik
  low$engine$log_lik <- function(u) {
    v <- f(u)
    v[, out] <- v[, out] - 2000
    v
  }
  shifted <- .toy_run(low)
  expect_equal(shifted$after$pointwise[out, "elpd_loo"],
               base$after$pointwise[out, "elpd_loo"] - 2000, tolerance = 1e-10)
  expect_equal(shifted$after$diagnostics$pareto_k[out],
               base$after$diagnostics$pareto_k[out])
  expect_equal(shifted$after$pointwise[out, "p_loo"],
               base$after$pointwise[out, "p_loo"], tolerance = 1e-8)
})

test_that("a matched unit reports the Pareto k of the weights its estimate uses", {
  skip_if_not_installed("loo")
  toy <- .toy_known_variance()
  r <- .toy_run(toy)
  out <- length(.toy_y)
  mm <- r$after$moment_match
  expect_identical(r$after$diagnostics$pareto_k[out], mm$k)
  expect_true(mm$split_used)
  # The k of the split weights, from the unit's map, against the k of the
  # last move of all draws, which differs from it here.
  e <- toy$engine
  u <- e$unconstrain(e$draws)
  ll0 <- toy$ll[, out]
  r_eff <- .relative_eff_from_log_lik(toy$ll, .toy_chain)[out]
  m <- .loo_mm_unit(u, e$log_prob(u), ll0, e$log_prob,
                    function(x) e$log_lik(x)[, out], r_eff, .toy_threshold,
                    list())
  s <- .loo_mm_split_ratios(u, m$map, seq_len(nrow(u) %/% 2L), e$log_prob,
                            function(x) e$log_lik(x)[, out] - max(ll0))
  k_split <- .loo_mm_psis(s$lr, r_eff)$k
  expect_gt(abs(k_split - mm$k_last_move), 0.01)
  expect_equal(mm$k, k_split, tolerance = 1e-12)
})

test_that("matching goes on while the k of the split weights is above the threshold", {
  skip_if_not_installed("loo")
  toy <- .toy_known_variance()
  ll <- toy$ll
  r_eff <- .relative_eff_from_log_lik(ll, .toy_chain)
  loo0 <- suppressWarnings(loo::loo(ll, r_eff = r_eff))
  # At 0.2 only the outlier is matched. Two shifts bring the k of the moved
  # draws to 0.14, where the split weights still have a k of 0.26; matching
  # goes on until the split weights are below the threshold too.
  res <- .loo_mm_run(loo0, toy$engine, as.list(seq_along(.toy_y)), r_eff,
                     list(), 0.2)
  mm <- res$moment_match
  expect_identical(mm$unit, length(.toy_y))
  expect_true(mm$split_used)
  expect_lte(mm$k, 0.2)
  expect_lte(mm$k_last_move, 0.2)
})

test_that("a unit is matched with the relative efficiency of its own chains", {
  skip_if_not_installed("loo")
  # Two chains whose draws alternate, the second the mirror image of the
  # first about the posterior mean. Within a chain the draws are
  # independent; read as one chain, neighbors are antithetic and the
  # relative efficiency is well above one.
  y <- .toy_y
  p <- length(y) + 1 / 100
  withr::local_seed(2026)
  z <- stats::rnorm(2000L) / sqrt(p)
  mu <- as.vector(rbind(sum(y) / p + z, sum(y) / p - z))
  chain <- rep(1:2, 2000L)
  lik <- function(m) {
    vapply(y, function(yi) stats::dnorm(yi, m, 1, log = TRUE), numeric(length(m)))
  }
  ll <- lik(mu)
  engine <- list(
    draws = cbind(mu = mu), unconstrain = function(p) p,
    log_prob = function(u) {
      stats::dnorm(u[, 1], 0, 10, log = TRUE) + rowSums(lik(u[, 1]))
    },
    log_lik = function(u) lik(u[, 1]), ll = ll
  )
  r_eff <- .relative_eff_from_log_lik(ll, chain)
  one <- suppressWarnings(.relative_eff_from_log_lik(ll, rep(1L, 4000L)))
  expect_true(all(one / r_eff > 1.15))
  loo0 <- suppressWarnings(loo::loo(ll, r_eff = r_eff))
  # Without the split, and matched past every k, the moved draws are the
  # posterior without the unit and their weights are close to equal, so
  # the effective size is the number of draws times the relative
  # efficiency the unit was matched with.
  res <- .loo_mm_run(loo0, engine, as.list(seq_along(y)), r_eff,
                     list(split = FALSE), -1)
  expect_identical(res$moment_match$unit, seq_along(y))
  expect_equal(res$diagnostics$n_eff / 4000, r_eff, tolerance = 1e-3)
})

# The split step and the composed map against closed forms. Draws are
# normal quantiles, so the checks are deterministic. With f = N(0, I) and a
# map T(u) = A u + b, the moved draws have density p = N(b, A A'); taking
# the unit's likelihood as L = f / p makes p the posterior without the
# unit, and the split proposal (f + p) / 2 gives the oracle log ratios
# log p - log(f + p) up to a constant.
.mm_dmvn <- function(x, mu, Sigma) {
  L <- t(chol(Sigma))
  z <- forwardsolve(L, t(sweep(x, 2L, mu)))
  -0.5 * colSums(z^2) - sum(log(diag(L))) - ncol(x) / 2 * log(2 * pi)
}

.mm_split_check <- function(map, n = 200L) {
  q <- stats::qnorm((seq_len(n) - 0.5) / n)
  grid <- if (ncol(map$A) == 1L) matrix(q) else as.matrix(expand.grid(q, q))
  dimnames(grid) <- NULL
  u <- rbind(grid, grid)
  moved <- seq_len(nrow(grid))
  d <- ncol(map$A)
  Sp <- map$A %*% t(map$A)
  log_f <- function(x) .mm_dmvn(x, rep(0, d), diag(d))
  log_lik <- function(x) log_f(x) - .mm_dmvn(x, map$b, Sp)
  own <- .loo_mm_split_ratios(u, map, moved, log_f, log_lik)
  v <- u
  v[moved, ] <- .loo_mm_affine(grid, map)
  lp <- .mm_dmvn(v, map$b, Sp)
  oracle <- lp - log(exp(log_f(v)) + exp(lp))
  dev <- own$lr - oracle
  w <- .loo_mm_psis(own$lr, 1)
  list(spread = max(dev) - min(dev),
       elpd = .log_sum_exp(own$ll + w$lw))
}

test_that("the split step weighs draws by the mixture of the two densities", {
  skip_if_not_installed("loo")
  map_of <- function(A, b) {
    list(A = A, b = b, logdet = as.numeric(determinant(A)$modulus))
  }
  # One dimension: a shift with a scale. The exact leave-one-out density of
  # L = f / p under p is log 1 = 0.
  one <- .mm_split_check(map_of(matrix(2), 1), n = 20000L)
  expect_lt(one$spread, 1e-10)
  expect_lt(abs(one$elpd), 1e-4)
  # Two dimensions: a covariance map followed by a scale that does not
  # commute with it, and a shift.
  M <- matrix(c(1.2, 0.8, 0, 0.6), 2)
  S <- diag(c(1.5, 0.7))
  two <- .mm_split_check(map_of(S %*% M, c(0.8, -0.6)))
  expect_lt(two$spread, 1e-10)
  expect_lt(abs(two$elpd), 1e-3)
})

test_that("steps compose in the order they are kept and the map inverts", {
  withr::local_seed(2026)
  x <- matrix(stats::rnorm(4000), ncol = 2) %*% matrix(c(1, 0.5, 0, 0.8), 2)
  w <- exp(-0.5 * rowSums((x - 1)^2))
  w <- w / sum(w)
  id <- list(A = diag(2), b = c(0, 0), logdet = 0)
  s1 <- .loo_mm_step("cov", x, w)
  map1 <- .loo_mm_compose(id, s1)
  x1 <- .loo_mm_affine(x, map1)
  # The covariance step gives the draws the weighted mean and covariance.
  xw <- colSums(w * x)
  expect_equal(colMeans(x1), xw, tolerance = 1e-12)
  expect_equal(crossprod(sweep(x1, 2L, colMeans(x1))) / nrow(x1),
               crossprod(sqrt(w) * sweep(x, 2L, xw)), tolerance = 1e-12)
  w1 <- exp(-0.5 * rowSums((x1 - 0.5)^2))
  w1 <- w1 / sum(w1)
  s2 <- .loo_mm_step("scale", x1, w1)
  map2 <- .loo_mm_compose(map1, s2)
  # The composed map equals the two steps applied one after the other.
  x2 <- sweep(x1 %*% t(s2$M), 2L, s2$b, "+")
  expect_equal(.loo_mm_affine(x, map2), x2, tolerance = 1e-12)
  expect_equal(.loo_mm_affine_inverse(x2, map2), x, tolerance = 1e-12)
  expect_equal(map2$logdet, log(abs(det(s2$M %*% s1$M))), tolerance = 1e-12)
})

test_that("moment_match settings are checked", {
  expect_null(.moment_match_settings(FALSE))
  expect_identical(.moment_match_settings(TRUE), list())
  expect_identical(.moment_match_settings(list(k_threshold = 0.5, split = FALSE)),
                   list(k_threshold = 0.5, split = FALSE))
  expect_error(.moment_match_settings("yes"), "must be TRUE, FALSE, or a named list")
  expect_error(.moment_match_settings(list(0.5)), "named list")
  expect_error(.moment_match_settings(list(k_treshold = 0.5)),
               "unknown setting\\(s\\) k_treshold")
  expect_error(.moment_match_settings(list(max_iters = 0)), "at least 1")
  expect_error(.moment_match_settings(list(cov = NA)), "TRUE or FALSE")
})

# A fit of the second shape from the mocked backend, whose stored pointwise
# terms are replaced by drawn ones; with `wild` the first aggregate row's
# importance ratios have a heavy tail.
.mm_scored_fit <- function(family = "binomial", wild = TRUE, S = 400L) {
  sim <- .sim_several(family, "treatment")
  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  fit <- suppressWarnings(.several_fit(sim$data, model = "spfa",
                                       intercepts = "treatment"))
  withr::local_seed(2026)
  n_ipd <- fit$stan_data$n_ipd
  n_agd <- fit$stan_data$n_agd_rows
  ll_ipd <- matrix(stats::rnorm(S * n_ipd, -0.7, 0.02), S)
  ll_agd <- matrix(stats::rnorm(S * n_agd, -4, 0.2), S)
  if (wild) ll_agd[, 1] <- -4 - exp(stats::rnorm(S, 0, 1.5))
  colnames(ll_ipd) <- sprintf("log_lik_ipd[%d]", seq_len(n_ipd))
  colnames(ll_agd) <- sprintf("log_lik_agd[%d]", seq_len(n_agd))
  fit$draws <- as.data.frame(cbind(ll_ipd, ll_agd), optional = TRUE)
  fit$chain_ids <- rep(1:2, each = S / 2L)
  fit
}

test_that("moment_match = FALSE gives the result it gave before, on every unit", {
  skip_if_not_installed("loo")
  fit <- .mm_scored_fit()
  for (unit in c("observation", "arm", "aggregate", "study")) {
    plain <- suppressWarnings(calculate_loo(fit, unit = unit))
    expect_identical(suppressWarnings(calculate_loo(fit, unit = unit,
                                                    moment_match = FALSE)),
                     plain, info = unit)
    log_lik <- .log_lik_by_unit(fit, unit)
    expect_identical(plain, suppressWarnings(loo::loo(
      log_lik, r_eff = .relative_eff_from_log_lik(log_lik, .chain_id(fit))
    )), info = unit)
  }
})

test_that("with no unit above the threshold the PSIS result is returned, with a message", {
  skip_if_not_installed("loo")
  fit <- .mm_scored_fit(wild = FALSE)
  expect_message(res <- calculate_loo(fit, moment_match = TRUE),
                 "no unit has a Pareto k above 0.5,")
  expect_identical(res, calculate_loo(fit))
  expect_message(calculate_loo(fit, moment_match = list(k_threshold = 0.9)),
                 "above 0.9")
})

test_that("the refusals in front of moment matching keep their texts", {
  skip_if_not_installed("loo")
  fit <- .mm_scored_fit()
  # Two-treatment data have no study unit.
  two <- fit
  two$data$arms <- NULL
  expect_error(calculate_loo(two, unit = "study", moment_match = TRUE),
               "the study unit is not implemented for two-treatment data",
               fixed = TRUE)
  zero <- fit
  zero$stan_data$agd_family <- 5L
  expect_error(calculate_loo(zero, moment_match = TRUE),
               "calculate_loo() cannot compute PSIS-LOO for this fit",
               fixed = TRUE)
  expect_error(calculate_loo(.several_imputed(), moment_match = TRUE),
               "calculate_loo() does not take multiply imputed data",
               fixed = TRUE)
  study <- fit
  study$layout$intercepts <- "study"
  expect_error(calculate_loo(study, unit = "study", moment_match = TRUE),
               "under intercepts = \"study\" each study's intercepts", fixed = TRUE)
})

test_that("moment matching refuses other importance sampling and saved weights", {
  skip_if_not_installed("loo")
  fit <- .mm_scored_fit()
  for (m in c("sis", "tis")) {
    expect_error(suppressWarnings(calculate_loo(fit, is_method = m,
                                                moment_match = TRUE)),
                 sprintf("and is_method = \"%s\" was given", m), fixed = TRUE)
  }
  expect_error(suppressWarnings(calculate_loo(fit, save_psis = TRUE,
                                              moment_match = TRUE)),
               "save_psis = TRUE would return weights that fit no stored draws",
               fixed = TRUE)
})

test_that("a fit whose stored data lack a field the program declares is refused", {
  skip_if_not_installed("loo")
  fit <- .mm_scored_fit("poisson")
  fit$stan_data$agd_target_weight <- NULL
  expect_error(suppressWarnings(calculate_loo(fit, moment_match = TRUE)),
               paste0("its stored Stan data lack agd_target_weight, which the ",
                      "installed program mlumr_poisson declares"),
               fixed = TRUE)
})

test_that("a fit sampled from a program no longer installed is refused", {
  skip_if_not_installed("loo")
  fit <- .mm_scored_fit()
  fit$stanfit <- methods::new("stanfit", model_name = "mlumr_survival_spfa")
  expect_error(suppressWarnings(calculate_loo(fit, moment_match = TRUE)),
               paste0("it was sampled from the Stan program ",
                      "mlumr_survival_spfa, which this version of mlumr no ",
                      "longer installs"), fixed = TRUE)
  fit$stanfit <- structure(
    list(metadata = function() list(model_name = "mlumr_binary_spfa_model")),
    class = c("CmdStanMCMC", "CmdStanFit")
  )
  expect_error(suppressWarnings(calculate_loo(fit, moment_match = TRUE)),
               "the Stan program mlumr_binary_spfa, which", fixed = TRUE)
})

test_that("a fit that names no installed program is refused", {
  skip_if_not_installed("loo")
  fit <- .mm_scored_fit()
  fit$family <- NULL
  fit$likelihood <- NULL
  expect_error(suppressWarnings(calculate_loo(fit, moment_match = TRUE)),
               "does not say which of the installed Stan programs",
               fixed = TRUE)
})

# A two-treatment binary fit whose stored draws and terms come from the
# installed program at drawn parameter values, as a fit's would.
.mm_program_fit <- function(S = 400L) {
  withr::local_seed(2026)
  n <- 120
  x1 <- stats::rbinom(n, 1, 0.5)
  ipd <- set_ipd(data.frame(trt = "A", y = stats::rbinom(n, 1, 0.4), x1 = x1),
                 "trt", "y", "x1")
  agd <- set_agd(data.frame(trt = "B", n = c(150, 100), r = c(50, 70),
                            x1_mean = c(0.4, 0.5)),
                 "trt", outcome_n = "n", outcome_r = "r", cov_means = "x1_mean")
  dat <- add_integration(combine_data(ipd, agd), n_int = 32, verbose = FALSE,
                         x1 = distr(qbern, prob = x1_mean))
  env <- new.env()
  local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                        .package = "mlumr")
  fit <- suppressWarnings(.several_fit(dat, model = "spfa"))
  model <- .loo_mm_model(fit)
  withr::local_seed(2026)
  center <- c(-0.4, -0.2, 0.3)[seq_along(model$pars)]
  pars <- sweep(matrix(stats::rnorm(S * length(model$pars), 0, 0.15), S), 2,
                center, "+")
  colnames(pars) <- .loo_mm_column_names(model$pars)
  upars <- .loo_mm_unconstrain(model, pars)
  ll <- .loo_mm_log_lik(model, fit, upars)
  colnames(ll) <- c(sprintf("log_lik_ipd[%d]", seq_len(n)),
                    sprintf("log_lik_agd[%d]", 1:2))
  lp__ <- apply(upars, 1L, function(u) {
    rstan::log_prob(model$instance, u, adjust_transform = TRUE)
  })
  fit$draws <- as.data.frame(cbind(pars, ll, lp__ = lp__), optional = TRUE)
  fit$chain_ids <- rep(1:2, each = S / 2L)
  fit
}

test_that("the installed program reproduces terms it wrote, and refuses others", {
  skip_if_not_installed("loo")
  fit <- .mm_program_fit()
  units <- .log_lik_units(fit, "aggregate")
  engine <- .loo_mm_stan_engine(fit, units$log_lik)
  # Bit identical: one process, the same program at the same values.
  expect_identical(unname(engine$log_lik(engine$unconstrain(engine$draws))),
                   unname(units$log_lik))
  # Stored terms the program does not reproduce.
  off <- fit
  off$draws[["log_lik_agd[2]"]] <- off$draws[["log_lik_agd[2]"]] * (1 + 1e-6)
  expect_error(.loo_mm_stan_engine(off, .log_lik_units(off, "aggregate")$log_lik),
               paste0("the installed program mlumr_binary does not reproduce ",
                      "the pointwise log likelihood stored on the fit"),
               fixed = TRUE)
  # A log density the program does not reproduce, as after a change of
  # the priors, which leaves the pointwise terms as they were.
  prior <- fit
  prior$draws$lp__ <- prior$draws$lp__ + 0.5
  expect_error(.loo_mm_stan_engine(prior, units$log_lik),
               paste0("the installed program mlumr_binary does not reproduce ",
                      "the log density (lp__) stored on the fit"),
               fixed = TRUE)
  # Pointwise terms of another number of observations.
  expect_error(.loo_mm_stan_engine(fit, units$log_lik[, -1]),
               paste0("the installed program mlumr_binary gives 122 pointwise ",
                      "log-likelihood column(s) where the fit stores 121"),
               fixed = TRUE)
  # A fit without lp__, whose log density cannot be checked.
  bare <- fit
  bare$draws$lp__ <- NULL
  expect_error(.loo_mm_stan_engine(bare, units$log_lik),
               "the fit does not store the log density lp__", fixed = TRUE)
  # Parameter draws that were not kept.
  gone <- fit
  gone$draws[["beta_tilde[2]"]] <- NULL
  expect_error(.loo_mm_stan_engine(gone, units$log_lik),
               "the fit does not store the draws of beta_tilde[2]", fixed = TRUE)
})

test_that("stored data the installed program cannot read are refused", {
  skip_if_not_installed("loo")
  fit <- .mm_program_fit()
  # Every declared field is present, one with the wrong shape.
  fit$stan_data$X_int <- fit$stan_data$X_int[, 1:16, , drop = FALSE]
  before <- getOption("try.outFile")
  expect_error(.loo_mm_model(fit),
               paste0("rstan could not bind the installed program mlumr_binary ",
                      "to the fit's stored data"), fixed = TRUE)
  expect_identical(getOption("try.outFile"), before)
})

test_that("moment matching runs on the installed program and reports the units", {
  skip_if_not_installed("loo")
  fit <- .mm_program_fit()
  plain <- suppressWarnings(calculate_loo(fit, unit = "aggregate"))
  expect_gt(max(plain$diagnostics$pareto_k), 0.7)
  msgs <- character(0)
  res <- withCallingHandlers(
    suppressWarnings(calculate_loo(fit, unit = "aggregate",
                                   moment_match = list(max_iters = 3L))),
    message = function(m) {
      msgs <<- c(msgs, conditionMessage(m))
      invokeRestart("muffleMessage")
    }
  )
  expect_s3_class(res, "psis_loo")
  expect_identical(dim(res), dim(plain))
  expect_match(msgs, "Moment matching: 1 of 121 unit\\(s\\) had a Pareto k above",
               all = FALSE)
  # The patients were below the threshold and keep their terms.
  expect_identical(res$pointwise[1:120, ], plain$pointwise[1:120, ])
})

test_that("a unit whose split fails keeps the estimate of its moved draws, and is named", {
  skip_if_not_installed("loo")
  fit <- .mm_program_fit()
  run <- function(...) {
    msgs <- character(0)
    res <- withCallingHandlers(
      suppressWarnings(calculate_loo(fit, unit = "aggregate",
                                     moment_match = list(max_iters = 3L, ...))),
      message = function(m) {
        msgs <<- c(msgs, conditionMessage(m))
        invokeRestart("muffleMessage")
      }
    )
    list(res = res, msg = paste(msgs, collapse = " "))
  }
  plain <- run(split = FALSE)
  local_mocked_bindings(.loo_mm_split_ratios = function(...) stop("no split"),
                        .package = "mlumr")
  failed <- run()
  expect_false(failed$res$moment_match$split_used)
  expect_identical(failed$res$pointwise, plain$res$pointwise)
  expect_match(failed$msg, paste0("The split estimate failed for all aggregate ",
                                  "rows, whose estimates use the moved draws alone"),
               fixed = TRUE)
  expect_no_match(plain$msg, "split estimate failed", fixed = TRUE)
})

test_that("compare_models() passes moment_match to LOO only", {
  skip_if_not_installed("loo")
  fit <- .mm_scored_fit(wild = FALSE)
  expect_error(compare_models(fit, fit, moment_match = TRUE),
               "`moment_match` applies to criterion = \"loo\" only", fixed = TRUE)
  expect_error(compare_models(fit, fit, criterion = "loo", moment_match = "x"),
               "must be TRUE, FALSE, or a named list")
  msgs <- character(0)
  utils::capture.output(cmp <- withCallingHandlers(
    suppressWarnings(compare_models(a = fit, b = fit, criterion = "loo",
                                    moment_match = TRUE)),
    message = function(m) {
      msgs <<- c(msgs, conditionMessage(m))
      invokeRestart("muffleMessage")
    }
  ))
  expect_s3_class(cmp, "compare.loo")
  expect_identical(sum(grepl("no unit has a Pareto k above", msgs)), 2L)
})

# One aggregate row, the commonest shape: the fit's program binds and gives
# one term per patient and one for the row at unconstrained values.
.mm_one_row_data <- function(family) {
  withr::local_seed(2026)
  n <- 80
  ipd <- data.frame(trt = "A", x1 = stats::rbinom(n, 1, 0.5),
                    pyears = stats::runif(n, 0.5, 2))
  ipd$y <- switch(family,
    binomial = stats::rbinom(n, 1, 0.4),
    normal = stats::rnorm(n, 1),
    poisson = stats::rpois(n, ipd$pyears),
    negbinomial = stats::rnbinom(n, size = 1.5, mu = ipd$pyears)
  )
  count <- family %in% c("poisson", "negbinomial")
  ipd_obj <- if (count) {
    set_ipd(ipd, "trt", "y", "x1", family = family, exposure = "pyears")
  } else {
    set_ipd(ipd, "trt", "y", "x1", family = family)
  }
  agd <- data.frame(trt = "B", n = 150L, r = 50L, y_mean = 1.4, y_se = 0.1,
                    pyears = 200, x1_mean = 0.4)
  agd_obj <- switch(family,
    binomial = set_agd(agd, "trt", outcome_n = "n", outcome_r = "r",
                       cov_means = "x1_mean"),
    normal = set_agd(agd, "trt", family = "normal", outcome_n = "n",
                     outcome_mean = "y_mean", outcome_se = "y_se",
                     cov_means = "x1_mean"),
    poisson = set_agd(agd, "trt", family = "poisson", outcome_r = "r",
                      outcome_E = "pyears", cov_means = "x1_mean",
                      rate_row_weights = "exposure"),
    negbinomial = set_agd(agd, "trt", family = "negbinomial",
                          outcome_n = "n", outcome_r = "r",
                          outcome_E = "pyears", cov_means = "x1_mean",
                          rate_row_weights = "exposure")
  )
  add_integration(combine_data(ipd_obj, agd_obj), n_int = 32, verbose = FALSE,
                  x1 = distr(qbern, prob = x1_mean))
}

.mm_bind_check <- function(fit, n_cols) {
  model <- .loo_mm_model(fit)
  withr::local_seed(2026)
  upars <- matrix(stats::rnorm(3L * model$n_upars, 0, 0.1), 3L)
  ll <- .loo_mm_log_lik(model, fit, upars)
  expect_identical(dim(ll), c(3L, as.integer(n_cols)))
  expect_true(all(is.finite(ll)))
}

test_that("a fit with one aggregate row binds for every count and binary family", {
  for (family in c("binomial", "normal", "poisson", "negbinomial")) {
    env <- new.env()
    local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                          .package = "mlumr")
    fit <- suppressWarnings(.several_fit(.mm_one_row_data(family),
                                         model = "spfa"))
    expect_identical(as.integer(fit$stan_data$n_agd_rows), 1L, label = family)
    .mm_bind_check(fit, fit$stan_data$n_ipd + 1L)
  }
})

test_that("a survival fit with one retained comparator row binds", {
  dat <- sim_survival_data(n_ipd = 60, n_agd = 40, n_int = 16, round_agd = 1)
  # Every pseudo-individual has the same time and status, so tie
  # aggregation keeps one row and its fields are stored as scalars.
  dat$agd$pseudo_ipd$.time <- 2
  dat$agd$pseudo_ipd$.status <- 1L
  for (dist in c("weibull", "mspline")) {
    env <- new.env()
    local_mocked_bindings(.mlumr_fit_backend = .several_backend(env),
                          .package = "mlumr")
    args <- list(dat, model = "spfa", distribution = dist)
    if (dist == "mspline") args$n_knots <- 3
    fit <- suppressWarnings(do.call(.several_fit, args))
    expect_identical(as.integer(fit$stan_data$n_agd), 1L, label = dist)
    expect_false(is.array(fit$stan_data$agd_time), label = dist)
    .mm_bind_check(fit, fit$stan_data$n_ipd + 40L)
  }
})

test_that("a matched unit that alone informs a parameter is flagged, not verified by its k", {
  skip_if_not_installed("loo")
  fit <- .mm_program_fit()
  msgs <- character(0)
  res <- withCallingHandlers(
    suppressWarnings(calculate_loo(fit, unit = "aggregate",
                                   moment_match = list(max_iters = 3L))),
    message = function(m) {
      msgs <<- c(msgs, conditionMessage(m))
      invokeRestart("muffleMessage")
    }
  )
  # The aggregate rows alone inform the comparator intercept.
  mm <- res$moment_match
  expect_identical(mm$sole_informer[mm$unit == 121L],
                   "the intercept of treatment B")
  msg <- paste(msgs, collapse = " ")
  expect_match(msg, paste0("Matched unit(s) that alone inform a parameter: ",
                           "all aggregate rows (the intercept of treatment B)"),
               fixed = TRUE)
  expect_match(msg, "does not verify their estimates, whatever its value",
               fixed = TRUE)
  expect_match(msg, "A refit without each of them estimates", fixed = TRUE)
  # The estimate is not changed by the flag.
  expect_s3_class(res, "mlumr_psis_loo")
  expect_s3_class(res, "psis_loo")
  plain <- res
  class(plain) <- setdiff(class(plain), "mlumr_psis_loo")
  expect_identical(res$pointwise, plain$pointwise)
  shown <- utils::capture.output(print(res))
  expect_true(any(grepl("alone inform a parameter", shown, fixed = TRUE)))
  # A unit that informs nothing alone carries no flag and no note.
  k <- suppressWarnings(calculate_loo(fit))$diagnostics$pareto_k
  obs <- suppressMessages(suppressWarnings(calculate_loo(
    fit, moment_match = list(k_threshold = sort(k, TRUE)[3L], max_iters = 1L)
  )))
  expect_gt(NROW(obs$moment_match), 0L)
  expect_true(all(obs$moment_match$sole_informer == ""))
  expect_false(inherits(obs, "mlumr_psis_loo"))
})
