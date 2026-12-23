# add_integration() under `cor_mapping = "exact"`: the latent correlation is
# estimated at the margins of the population in which the correlation was
# observed and transported unchanged to every aggregate row.
#
# Values that are not closed forms come from an oracle that does not use the
# engine's angular kernel: the conditional integral
#   P(Z1 <= a, Z2 <= b) = integral over z < a of dnorm(z) pnorm((b - rho z) / s) dz,
# with s = sqrt(1 - rho^2), as in test-copula-correlation.R.

ex_cov <- function(a, b, rho) {
  if (rho == 0 || is.infinite(a) || is.infinite(b)) return(0)
  s <- sqrt((1 - rho) * (1 + rho))
  f <- function(z) stats::dnorm(z) * (stats::pnorm((b - rho * z) / s) - stats::pnorm(b))
  knots <- b / rho + s * c(-64, -16, -4, -1, 0, 1, 4, 16, 64)
  edges <- c(-Inf, sort(knots[knots < a & knots > -40]), a)
  sum(vapply(seq_len(length(edges) - 1L), function(k) {
    stats::integrate(f, edges[k], edges[k + 1L], rel.tol = 1e-12, abs.tol = 1e-16,
                     subdivisions = 2000L)$value
  }, numeric(1)))
}

ex_cdf <- function(a, b, rho) {
  if (a == -Inf || b == -Inf) return(0)
  if (a == Inf) return(stats::pnorm(b))
  if (b == Inf) return(stats::pnorm(a))
  ex_cov(a, b, rho) + stats::pnorm(a) * stats::pnorm(b)
}

ex_score <- function(support, prob, scale) {
  value <- if (scale == "pearson") support else cumsum(prob) - prob / 2
  mu <- sum(prob * value)
  (value - mu) / sqrt(sum(prob * (value - mu)^2))
}

# Cell probabilities of two discrete margins under latent `rho`.
ex_cells <- function(p1, p2, rho) {
  cut1 <- c(-Inf, stats::qnorm(cumsum(p1)[-length(p1)]), Inf)
  cut2 <- c(-Inf, stats::qnorm(cumsum(p2)[-length(p2)]), Inf)
  outer(seq_along(p1), seq_along(p2), Vectorize(function(i, j) {
    ex_cdf(cut1[i + 1], cut2[j + 1], rho) - ex_cdf(cut1[i], cut2[j + 1], rho) -
      ex_cdf(cut1[i + 1], cut2[j], rho) + ex_cdf(cut1[i], cut2[j], rho)
  }))
}

ex_discrete <- function(s1, p1, s2, p2, rho, scale) {
  sum(ex_cells(p1, p2, rho) * outer(ex_score(s1, p1, scale), ex_score(s2, p2, scale)))
}

# Spearman correlation of a discrete margin with a continuous one:
# sqrt(12) E[score(X) (pnorm(Z2) - 1/2)], with the inner expectation given
# Z1 by numerical integration.
ex_discrete_continuous <- function(s1, p1, rho) {
  cut <- c(-Inf, stats::qnorm(cumsum(p1)[-length(p1)]), Inf)
  u <- ex_score(s1, p1, "spearman")
  sd <- sqrt((1 - rho) * (1 + rho))
  rank_given <- function(z) {
    vapply(z, function(zz) {
      stats::integrate(function(w) (stats::pnorm(w) - 0.5) * stats::dnorm(w, rho * zz, sd),
                       -Inf, Inf, rel.tol = 1e-12)$value
    }, numeric(1))
  }
  sqrt(12) * sum(vapply(seq_along(p1), function(i) {
    u[i] * stats::integrate(function(z) stats::dnorm(z) * rank_given(z), cut[i],
                            cut[i + 1], rel.tol = 1e-10)$value
  }, numeric(1)))
}

ex_solve <- function(f, target) {
  stats::uniroot(function(r) f(r) - target, c(-0.99, 0.99), tol = 1e-13)$root
}

ex_freq <- function(v) {
  lv <- sort(unique(v))
  list(support = lv, prob = as.numeric(table(factor(v, lv))) / length(v))
}

# Two-treatment data: two binaries, an ordered covariate and a continuous
# one, from fixed sequences.
ex_two <- function(agd = NULL) {
  i <- seq_len(48)
  b1 <- rep(c(0, 1, 1, 0, 0, 1, 0, 1, 1, 1, 0, 0), 4)
  ipd <- data.frame(trt = "A", y = rep(c(0, 1, 1, 0), 12), b1 = b1,
                    b2 = rep(c(1, 1, 0, 0, 1, 0, 0, 0), 6),
                    o = rep(c(0, 1, 2, 2, 1, 0, 1, 2, 0, 1, 1, 2), 4),
                    x = round(sin(1.1 * i) + 0.5 * b1, 3))
  agd <- agd %||% data.frame(trt = "B", n = 80, r = 30, b1_mean = 0.4,
                             b2_mean = 0.3, o_mean = 1.1, x_mean = 0.2, x_sd = 0.8)
  combine_data(
    set_ipd(ipd, "trt", "y", c("b1", "b2", "o", "x")),
    set_agd(agd, "trt", outcome_n = "n", outcome_r = "r",
            cov_means = c("b1_mean", "b2_mean", "o_mean", "x_mean"),
            cov_sds = c(NA, NA, NA, "x_sd"),
            cov_types = c("binary", "binary", "continuous", "continuous"))
  )
}

ex_two_distr <- function() {
  list(b1 = distr(qbern, prob = b1_mean), b2 = distr(qbern, prob = b2_mean),
       o = distr(qbinom, size = 2, prob = o_mean / 2),
       x = distr(qnorm, mean = x_mean, sd = x_sd))
}

ex_integrate <- function(dat, ..., n_int = 64L) {
  suppressWarnings(do.call(add_integration, c(list(dat, n_int = n_int, verbose = FALSE),
                                              ex_two_distr(), list(...))))
}


test_that("the latent from the patient-level data matches an independent oracle", {
  dat <- ex_integrate(ex_two())
  st <- dat$integration_specs$studies[[1L]]
  expect_identical(st$cor_mapping, "exact")
  expect_identical(st$cor_adjust, "spearman")
  ipd <- dat$ipd$data
  r <- stats::cor(ipd[, c("b1", "b2", "o", "x")], method = "spearman")
  f1 <- ex_freq(ipd$b1)
  f2 <- ex_freq(ipd$b2)
  fo <- ex_freq(ipd$o)
  # binary by binary: the tetrachoric correlation of the observed table.
  bb <- ex_solve(function(rho) {
    ex_discrete(f1$support, f1$prob, f2$support, f2$prob, rho, "spearman")
  }, r["b1", "b2"])
  expect_equal(st$copula_cor["b1", "b2"], bb, tolerance = 1e-8)
  # ordered by binary, on midranks.
  ob <- ex_solve(function(rho) {
    ex_discrete(fo$support, fo$prob, f1$support, f1$prob, rho, "spearman")
  }, r["o", "b1"])
  expect_equal(st$copula_cor["o", "b1"], ob, tolerance = 1e-8)
  # binary by continuous.
  bx <- ex_solve(function(rho) ex_discrete_continuous(f1$support, f1$prob, rho),
                 r["b1", "x"])
  expect_equal(st$copula_cor["b1", "x"], bx, tolerance = 1e-7)
  # The covariate-scale correlation is the sample one, as before.
  expect_equal(st$cor, r, tolerance = 1e-15)
  expect_identical(st$source$type, "ipd")
  expect_identical(st$source$studies[[1L]]$n, 48L)
})


test_that("two rows of one study share the latent matrix and realize their own correlation", {
  agd <- data.frame(trt = "B", study = "S", n = 80, r = 30,
                    b1_mean = c(0.12, 0.6), b2_mean = c(0.06, 0.6),
                    o_mean = c(0.15, 1.5), x_mean = 0.2, x_sd = 0.8)
  dat <- ex_integrate(ex_two(agd), n_int = 4096L)
  specs <- dat$integration_specs$studies
  expect_length(specs, 1L)
  latent <- specs[[1L]]$copula_cor
  realized <- lapply(1:2, function(k) {
    stats::cor(dat$integration_points[k, , ], method = "spearman")
  })
  # The pair of the binary b2 and the ordered o, whose latent value is
  # large: at each row's margins (b2 Bernoulli, o binomial of size 2).
  implied <- lapply(1:2, function(k) {
    p <- agd$b2_mean[k]
    q <- stats::dbinom(0:2, 2, agd$o_mean[k] / 2)
    .copula_cor_forward(latent["b2", "o"], .copula_margin(c(0, 1), c(1 - p, p)),
                        .copula_margin(0:2, q), "spearman")$value
  })
  for (k in 1:2) {
    expect_lt(abs(realized[[k]]["b2", "o"] - implied[[k]]), 0.01)
  }
  expect_gt(abs(implied[[1L]] - implied[[2L]]), 0.05)
  expect_gt(abs(realized[[1L]]["b2", "o"] - realized[[2L]]["b2", "o"]), 0.05)
})


# Two patient-level studies with different prevalences whose tables are the
# Gaussian copula's at one latent correlation, 0.5, to the nearest count.
ex_network <- function(rho = 0.5, constant_b2_in = NULL) {
  study_ipd <- function(trt, study, p1, p2, n) {
    cells <- ex_cells(c(1 - p1, p1), c(1 - p2, p2), rho)
    counts <- round(cells * n)
    grid <- expand.grid(b1 = 0:1, b2 = 0:1)
    rows <- grid[rep(seq_len(4), c(counts)), ]
    m <- nrow(rows)
    if (identical(constant_b2_in, study)) rows$b2 <- 0
    data.frame(trt = trt, study = study, y = rep(c(0, 1), length.out = m),
               b1 = rows$b1, b2 = rows$b2,
               x = round(sin(seq_len(m)) + rows$b1, 3))
  }
  agd <- data.frame(trt = "C", study = "S3", n = 60, r = 20, b1_mean = 0.3,
                    b2_mean = 0.4, x_mean = 0, x_sd = 1)
  covs <- c("b1", "b2", "x")
  ipd <- function(df) set_ipd(df, "trt", "y", covs, study = "study")
  combine_data(
    ipd = list(ipd(study_ipd("A", "S1", 0.1, 0.15, 20000)),
               ipd(study_ipd("B", "S2", 0.5, 0.6, 20000))),
    agd = list(set_agd(agd, "trt", outcome_n = "n", outcome_r = "r",
                       cov_means = paste0(covs, "_mean"), cov_sds = c(NA, NA, "x_sd"),
                       study = "study"))
  )
}

ex_network_distr <- function() {
  list(b1 = distr(qbern, prob = b1_mean), b2 = distr(qbern, prob = b2_mean),
       x = distr(qnorm, mean = x_mean, sd = x_sd))
}

test_that("studies are pooled by pair after inversion at their own margins", {
  dat <- suppressWarnings(do.call(add_integration, c(list(ex_network(), n_int = 64L,
                                                          verbose = FALSE),
                                                     ex_network_distr())))
  st <- dat$integration_specs$studies$S3
  # The latent of each study recovers 0.5 to the rounding of the counts,
  # and so does their average.
  expect_lt(abs(st$copula_cor["b1", "b2"] - 0.5), 2e-3)
  studies <- st$source$studies
  expect_length(studies, 2L)
  for (s in studies) expect_lt(abs(s$latent["b1", "b2"] - 0.5), 2e-3)
  w <- vapply(studies, `[[`, numeric(1), "n")
  pooled <- sum(w * vapply(studies, function(s) s$latent["b1", "b2"], numeric(1))) / sum(w)
  expect_equal(st$copula_cor["b1", "b2"], pooled, tolerance = 1e-14)
  # Pooling the covariate-scale correlations first and mapping at either
  # study's margins does not recover it.
  phi <- sum(w * vapply(studies, function(s) s$cor["b1", "b2"], numeric(1))) / sum(w)
  for (s in studies) {
    wrong <- .copula_cor_inverse(phi, s$margins$b1, s$margins$b2, "spearman")$rho
    expect_gt(abs(wrong - 0.5), 0.04)
  }
})

test_that("a study in which a covariate is constant still informs its other pairs", {
  expect_message(
    dat <- suppressWarnings(do.call(add_integration,
                                    c(list(ex_network(constant_b2_in = "S2"),
                                           n_int = 64L), ex_network_distr()))),
    "Patient-level study S2 is left out of the correlation of `b1` and `b2`: `b2` is constant"
  )
  st <- dat$integration_specs$studies$S3
  s1 <- st$source$studies[[1L]]
  s2 <- st$source$studies[[2L]]
  # The weighted average of one value: `v * w / w`, equal to `v` up to the
  # last bits.
  expect_equal(st$copula_cor["b1", "b2"], s1$latent["b1", "b2"], tolerance = 1e-14)
  expect_true(is.na(s2$latent["b1", "b2"]))
  w <- c(s1$n, s2$n)
  expect_equal(st$copula_cor["b1", "x"],
               sum(w * c(s1$latent["b1", "x"], s2$latent["b1", "x"])) / sum(w),
               tolerance = 1e-14)
})

test_that("a pair no source can estimate is refused by name", {
  dat <- ex_network(constant_b2_in = "S2")
  dat$ipd$data$b2[dat$ipd$data$.study == "S1"] <- 1
  expect_error(
    suppressMessages(do.call(add_integration, c(list(dat, verbose = FALSE),
                                                ex_network_distr()))),
    "The correlation of `b1` and `b2` cannot be estimated from the patient-level data"
  )
})


test_that("a supplied correlation of a discrete covariate needs its source margin", {
  dat <- ex_two()
  cor <- diag(4)
  dimnames(cor) <- list(c("b1", "b2", "o", "x"), c("b1", "b2", "o", "x"))
  cor["b1", "x"] <- cor["x", "b1"] <- 0.3
  expect_error(ex_integrate(dat, cor = cor),
               paste0("involves `b1`.*`cor_margins`.*`cor_adjust = \"none\"`.*",
                      "`cor_mapping = \"legacy\"`"))
  # A covariate whose correlations are all zero needs none.
  d <- ex_integrate(dat, cor = cor, cor_margins = list(b1 = distr(qbern, prob = 0.25)))
  st <- d$integration_specs$studies[[1L]]
  expect_identical(st$cor_adjust, "pearson")
  # Point-biserial of a Gaussian margin: r = rho dnorm(qnorm(p)) / sqrt(p (1 - p)).
  rho <- 0.3 * sqrt(0.25 * 0.75) / stats::dnorm(stats::qnorm(0.25))
  expect_equal(st$copula_cor["b1", "x"], rho, tolerance = 1e-9)
  expect_identical(st$copula_cor["b2", "o"], 0)
  # A margin for a continuous covariate is ignored on the Spearman scale and
  # must be Gaussian on the Pearson scale.
  gamma_margins <- list(b1 = distr(qbern, prob = 0.25),
                        x = distr(qgamma, shape = 2, rate = 1))
  expect_error(ex_integrate(dat, cor = cor, cor_margins = gamma_margins),
               "must be Gaussian")
  expect_silent(ex_integrate(dat, cor = cor, cor_adjust = "spearman",
                             cor_margins = gamma_margins))
})

test_that("cor_margins refuses shapes it cannot read", {
  dat <- ex_two()
  cor <- diag(4)
  dimnames(cor) <- list(c("b1", "b2", "o", "x"), c("b1", "b2", "o", "x"))
  cor["b1", "x"] <- cor["x", "b1"] <- 0.3
  bad <- list(
    list(m = list(distr(qbern, prob = 0.2)), why = "named list of distr"),
    list(m = list(b1 = 0.2), why = "named list of distr"),
    list(m = list(w = distr(qbern, prob = 0.2)), why = "unknown covariates: w"),
    list(m = list(b1 = distr(qnorm, mean = 0, sd = 1)), why = "is continuous"),
    list(m = list(b1 = distr(qbern, prob = b1_mean)), why = "of constants"),
    list(m = list(S = list(b1 = distr(qbern, prob = 0.2))), why = "named list of distr")
  )
  for (b in bad) {
    expect_error(ex_integrate(dat, cor = cor, cor_margins = b$m), b$why)
  }
  expect_error(ex_integrate(dat, cor_margins = list(b1 = distr(qbern, prob = 0.2))),
               "describes a supplied `cor`")
  expect_error(ex_integrate(dat, cor = cor, cor_mapping = "legacy",
                            cor_margins = list(b1 = distr(qbern, prob = 0.2))),
               "applies to `cor_mapping = \"exact\"`")
  expect_error(ex_integrate(dat, cor_mapping = "legacy", cor_repair = "regularize"),
               "applies to `cor_mapping = \"exact\"`")
  expect_error(ex_integrate(dat, cor_mapping = "approximate"), "`cor_mapping` must be one of")
})

test_that("a count margin is read to a bounded tail and matches the engine", {
  i <- seq_len(40)
  ipd <- data.frame(trt = "A", y = rep(0:1, 20), k = rep(c(0, 1, 2, 3, 1, 2, 0, 5), 5),
                    x = round(cos(i), 3))
  agd <- data.frame(trt = "B", n = 80, r = 30, k_mean = 2.5, x_mean = 0, x_sd = 1)
  dat <- combine_data(
    set_ipd(ipd, "trt", "y", c("k", "x")),
    set_agd(agd, "trt", outcome_n = "n", outcome_r = "r", cov_means = c("k_mean", "x_mean"),
            cov_sds = c(NA, "x_sd"), cov_types = c("continuous", "continuous"))
  )
  cor <- matrix(c(1, 0.4, 0.4, 1), 2, dimnames = list(c("k", "x"), c("k", "x")))
  for (scale in c("spearman", "pearson")) {
    d <- suppressWarnings(add_integration(
      dat, n_int = 64L, verbose = FALSE, cor = cor, cor_adjust = scale,
      cor_margins = list(k = distr(qpois, lambda = 2.5)),
      k = distr(qpois, lambda = k_mean), x = distr(qnorm, mean = x_mean, sd = x_sd)
    ))
    # The engine at a margin cut far beyond the bound, at 80 levels.
    p <- stats::dpois(0:80, 2.5)
    direct <- .copula_cor_inverse(0.4, .copula_margin(0:80, p / sum(p)),
                                  .copula_margin(continuous = TRUE, gaussian = TRUE),
                                  scale)$rho
    expect_equal(d$integration_specs$studies[[1L]]$copula_cor["k", "x"], direct,
                 tolerance = 1e-9)
    lv <- .distr_levels(distr(qpois, lambda = 2.5), scale = scale)
    expect_lte(lv$bound, 1e-10)
    expect_equal(lv$prob[-length(lv$prob)], stats::dpois(lv$support[-length(lv$support)], 2.5),
                 tolerance = 1e-12)
  }
  # On the Pearson scale an unbounded tail with no moment bound is refused.
  heavy <- function(p) floor(pmax(stats::qt(p, df = 3), 0))
  expect_error(.distr_levels(distr(heavy), scale = "pearson"),
               "cannot be bounded|more than 5000 levels")
})

test_that("cor_margins may be given by study when cor is", {
  dat <- .net_data()
  m <- matrix(c(1, 0.3, 0.3, 1), 2, dimnames = list(c("x1", "x2"), c("x1", "x2")))
  d <- suppressWarnings(.net_integrate(dat, cor = list(S3 = m, S4 = m),
                                       cor_margins = list(S3 = list(x2 = distr(qbern, prob = 0.2)),
                                                          S4 = list(x2 = distr(qbern, prob = 0.6))),
                                       x1 = distr(qnorm, mean = x1_mean, sd = x1_sd),
                                       x2 = distr(qbern, prob = x2_mean)))
  latent <- function(p) {
    .copula_cor_inverse(0.3, .copula_margin(c(0, 1), c(1 - p, p)),
                        .copula_margin(continuous = TRUE, gaussian = TRUE), "pearson")$rho
  }
  specs <- d$integration_specs$studies
  expect_equal(specs$S3$copula_cor["x1", "x2"], latent(0.2), tolerance = 1e-12)
  expect_equal(specs$S4$copula_cor["x1", "x2"], latent(0.6), tolerance = 1e-12)
  expect_error(suppressWarnings(.net_integrate(
    dat, cor = list(S4 = m), cor_margins = list(S3 = list(x2 = distr(qbern, prob = 0.2))),
    x1 = distr(qnorm, mean = x1_mean, sd = x1_sd), x2 = distr(qbern, prob = x2_mean)
  )), "names studies that `cor` gives no matrix for: S3")
  # S3 takes the patient-level estimate and needs no margin.
  d2 <- suppressWarnings(.net_integrate(
    dat, cor = list(S4 = m), cor_margins = list(x2 = distr(qbern, prob = 0.6)),
    x1 = distr(qnorm, mean = x1_mean, sd = x1_sd), x2 = distr(qbern, prob = x2_mean)
  ))
  expect_identical(d2$integration_specs$studies$S3$cor_source, "ipd_within_study")
  expect_equal(d2$integration_specs$studies$S4$copula_cor["x1", "x2"], latent(0.6),
               tolerance = 1e-12)
})


test_that("cor_adjust = \"none\" without a matrix is refused under the exact maps", {
  dat <- ex_two()
  expect_error(ex_integrate(dat, cor_adjust = "none"),
               "Omit `cor_adjust`, or give a latent matrix in `cor`")
  expect_s3_class(ex_integrate(dat, cor_adjust = "none", cor_mapping = "legacy"), "mlumr_data")
  # A latent matrix under "none" is used as given.
  latent <- diag(4)
  dimnames(latent) <- list(c("b1", "b2", "o", "x"), c("b1", "b2", "o", "x"))
  latent["b1", "o"] <- latent["o", "b1"] <- 0.37
  d <- ex_integrate(dat, cor = latent, cor_adjust = "none")
  expect_identical(d$integration_specs$studies[[1L]]$copula_cor, latent)
})

test_that("the nonbinary discrete warning is gone under the exact maps", {
  warnings_of <- function(...) {
    w <- character()
    withCallingHandlers(
      do.call(add_integration, c(list(ex_two(), n_int = 256L, verbose = FALSE),
                                 ex_two_distr(), list(...))),
      warning = function(x) {
        w <<- c(w, conditionMessage(x))
        invokeRestart("muffleWarning")
      }
    )
    w
  }
  expect_false(any(grepl("nonbinary discrete marginal", warnings_of())))
  expect_true(any(grepl("nonbinary discrete marginal",
                        warnings_of(cor_mapping = "legacy"))))
})

test_that("Pearson with a continuous margin that is not Gaussian stays refused", {
  dat <- ex_two()
  expect_error(
    suppressWarnings(add_integration(
      dat, n_int = 64L, verbose = FALSE, cor_adjust = "pearson",
      b1 = distr(qbern, prob = b1_mean), b2 = distr(qbern, prob = b2_mean),
      o = distr(qbinom, size = 2, prob = o_mean / 2),
      x = distr(qgamma, shape = 4, rate = 2)
    )),
    "cannot be used with non-Gaussian continuous margins"
  )
})


# A binary pair whose table has an empty cell: the sample correlation sits at
# a bound of what the observed margins allow.
ex_empty_cell <- function() {
  ipd <- data.frame(trt = "A", y = rep(0:1, 20),
                    b1 = rep(c(0, 0, 1, 1, 0), 8), b2 = rep(c(0, 0, 1, 0, 0), 8),
                    x = round(sin(seq_len(40)), 3))
  agd <- data.frame(trt = "B", n = 80, r = 30, b1_mean = 0.4, b2_mean = 0.2,
                    x_mean = 0, x_sd = 1)
  combine_data(
    set_ipd(ipd, "trt", "y", c("b1", "b2", "x")),
    set_agd(agd, "trt", outcome_n = "n", outcome_r = "r",
            cov_means = c("b1_mean", "b2_mean", "x_mean"), cov_sds = c(NA, NA, "x_sd"))
  )
}

ex_empty_distr <- function() {
  list(b1 = distr(qbern, prob = b1_mean), b2 = distr(qbern, prob = b2_mean),
       x = distr(qnorm, mean = x_mean, sd = x_sd))
}

test_that("an estimate at a bound is refused, and half counts repair a discrete pair", {
  dat <- ex_empty_cell()
  call <- function(...) {
    do.call(add_integration, c(list(dat, n_int = 64L, verbose = FALSE),
                               ex_empty_distr(), list(...)))
  }
  expect_error(suppressWarnings(call()),
               paste0("`b1` and `b2` in the patient-level data .* at 1 .*",
                      "counts by `b1` \\(rows 0, 1\\) and `b2` \\(columns 0, 1\\): ",
                      "\\[24, 0; 8, 8\\].*`cor_repair = \"regularize\"`"))
  expect_warning(d <- call(cor_repair = "regularize"),
                 class = "mlumr_copula_repair")
  st <- d$integration_specs$studies[[1L]]
  rec <- Filter(function(r) r$type == "half_counts", st$repairs)
  expect_length(rec, 1L)
  expect_identical(rec[[1L]]$pair, c("b1", "b2"))
  expect_identical(rec[[1L]]$endpoint, 1)
  expect_identical(unclass(rec[[1L]]$table)[2, 2], 8L)
  # The estimate is the inversion of the table with one half in every cell.
  tab <- matrix(c(24, 8, 0, 8), 2) + 0.5
  p <- tab / sum(tab)
  m1 <- .copula_margin(c(0, 1), rowSums(p))
  m2 <- .copula_margin(c(0, 1), colSums(p))
  target <- .table_cor(p, c(0, 1), c(0, 1), "spearman")
  phi <- (p[2, 2] - sum(p[2, ]) * sum(p[, 2])) /
    sqrt(prod(rowSums(p)) * prod(colSums(p)))
  expect_equal(target, phi, tolerance = 1e-14)
  expect_equal(st$copula_cor["b1", "b2"],
               .copula_cor_inverse(target, m1, m2, "spearman")$rho, tolerance = 1e-12)
  expect_identical(st$copula_cor_unrepaired["b1", "b2"], 1)
  expect_identical(st$cor_repair, "regularize")
  # The warning names the pair, the table and the estimate, and says the
  # estimate rests on the prior.
  expect_warning(call(cor_repair = "regularize"),
                 "`b1` and `b2`.*\\[24, 0; 8, 8\\].*rests on the prior")
})

test_that("a mixed pair at a bound stays an error under regularize", {
  dat <- ex_empty_cell()
  dat$ipd$data$x <- dat$ipd$data$b1 + seq_len(40) / 1000
  expect_error(
    suppressWarnings(do.call(add_integration,
                             c(list(dat, n_int = 64L, verbose = FALSE, cor_repair = "regularize"),
                               ex_empty_distr()))),
    "`b1` and `x` in the patient-level data .*not identified"
  )
})

test_that("a supplied target outside or at a bound of the attainable interval is refused", {
  dat <- ex_empty_cell()
  covs <- c("b1", "b2", "x")
  cor <- diag(3)
  dimnames(cor) <- list(covs, covs)
  cor["b1", "x"] <- cor["x", "b1"] <- 0.9
  margins <- list(b1 = distr(qbern, prob = 0.4))
  call <- function(cor, ...) {
    do.call(add_integration, c(list(dat, n_int = 64L, verbose = FALSE, cor = cor,
                                    cor_adjust = "spearman", cor_margins = margins),
                               ex_empty_distr(), list(...)))
  }
  expect_error(suppressWarnings(call(cor, cor_repair = "regularize")),
               "`b1` and `x`, 0.9, lies outside the interval \\[-0.8.*, 0.8.*\\]")
  bound <- .copula_cor_bounds(.copula_margin(c(0, 1), c(0.6, 0.4)),
                              .copula_margin(continuous = TRUE), "spearman")
  cor["b1", "x"] <- cor["x", "b1"] <- bound[[2L]]
  expect_error(suppressWarnings(call(cor)),
               "`b1` and `x`, .* is at or indistinguishably near a bound")
})

test_that("a latent matrix that is not positive definite is refused or regularized", {
  # Four balanced binaries with every phi -0.30: each latent value is
  # sin(-0.3 pi / 2) = -0.454, and the matrix has least eigenvalue
  # 1 - 3 * 0.454 = -0.362.
  covs <- paste0("b", 1:4)
  ipd <- data.frame(trt = "A", y = rep(0:1, 20), b1 = rep(0:1, 20), b2 = rep(1:0, 20),
                    b3 = rep(c(0, 0, 1, 1), 10), b4 = rep(c(1, 0, 0, 1), 10))
  agd <- data.frame(trt = "B", n = 80, r = 30, b1_mean = 0.5, b2_mean = 0.5,
                    b3_mean = 0.5, b4_mean = 0.5)
  dat <- combine_data(set_ipd(ipd, "trt", "y", covs),
                      set_agd(agd, "trt", outcome_n = "n", outcome_r = "r",
                              cov_means = paste0(covs, "_mean")))
  cor <- matrix(-0.3, 4, 4, dimnames = list(covs, covs))
  diag(cor) <- 1
  margins <- stats::setNames(rep(list(distr(qbern, prob = 0.5)), 4), covs)
  ds <- list(b1 = distr(qbern, prob = b1_mean), b2 = distr(qbern, prob = b2_mean),
             b3 = distr(qbern, prob = b3_mean), b4 = distr(qbern, prob = b4_mean))
  call <- function(...) {
    do.call(add_integration, c(list(dat, n_int = 64L, verbose = FALSE, cor = cor,
                                    cor_margins = margins), ds, list(...)))
  }
  expect_equal(sin(-0.3 * pi / 2), -0.4539905, tolerance = 1e-7)
  expect_error(suppressWarnings(call()),
               "not positive definite \\(least eigenvalue -0.362\\).*not those of one Gaussian copula")
  expect_warning(d <- call(cor_repair = "regularize"),
                 "least eigenvalue -0.362.*nearest correlation matrix")
  st <- d$integration_specs$studies[[1L]]
  expect_equal(st$copula_cor_unrepaired[1, 2], sin(-0.3 * pi / 2), tolerance = 1e-9)
  rec <- st$repairs[[1L]]
  expect_identical(rec$type, "nearest_pd")
  expect_equal(rec$least_eigenvalue_before, 1 + 3 * sin(-0.3 * pi / 2), tolerance = 1e-9)
  expect_gt(rec$least_eigenvalue_after, 0)
  expect_equal(rec$largest_change, max(abs(st$copula_cor - st$copula_cor_unrepaired)))
})


test_that("the legacy maps reproduce the earlier points", {
  captured <- readRDS(test_path("legacy-copula-captures.rds"))
  cases <- .legacy_cases()
  expect_named(captured, names(cases))
  for (nm in names(cases)) {
    # The captures were made before the ranked construction, so they are
    # reproduced under the legacy construction too.
    now <- .legacy_capture(cases[[nm]], cor_mapping = "legacy",
                           construction = "legacy")
    # The captures were taken on one platform; the fixtures pass through
    # sin(), cos() and a Cholesky factor, whose last bits differ between
    # platforms, so the values are compared to rounding and not bit for bit.
    expect_equal(now$points, captured[[nm]]$points, tolerance = 1e-12, info = nm)
    expect_equal(now$copula, captured[[nm]]$copula, tolerance = 1e-12, info = nm)
    expect_identical(now$warnings, captured[[nm]]$warnings, info = nm)
    expect_identical(now$messages, captured[[nm]]$messages, info = nm)
  }
})

test_that("the stored latent matrix replays exactly under both mappings", {
  for (mapping in c("exact", "legacy")) {
    for (dat in list(ex_two(), .net_data())) {
      ds <- if (.is_network_data(dat)) .net_distr() else ex_two_distr()
      d <- suppressWarnings(do.call(add_integration, c(list(dat, n_int = 32L, verbose = FALSE,
                                                            cor_mapping = mapping), ds)))
      expect_identical(.regenerate_integration(d)$data, d)
    }
  }
})

test_that("an object without cor_mapping replays and remaps as legacy", {
  d <- suppressWarnings(do.call(add_integration, c(list(ex_two(), n_int = 32L,
                                                        verbose = FALSE,
                                                        cor_mapping = "legacy"),
                                                   ex_two_distr())))
  old <- d
  old$integration_specs$studies[[1L]][
    c("cor_mapping", "copula_cor_unrepaired", "repairs", "cor_repair", "source")
  ] <- NULL
  expect_identical(.regenerate_integration(old)$data$integration_points,
                   d$integration_points)
  scaled <- d$int_cor * 0.5
  diag(scaled) <- 1
  a <- .regenerate_integration(old, scaled)$data
  b <- .regenerate_integration(d, scaled)$data
  expect_identical(a$integration_points, b$integration_points)
})

test_that("a scenario is mapped at the stored source margins", {
  d <- ex_integrate(ex_two())
  st <- d$integration_specs$studies[[1L]]
  scenario <- st$cor * 0.4
  diag(scenario) <- 1
  rebuilt <- .regenerate_integration(d, scenario)
  got <- rebuilt$data$integration_specs$studies[[1L]]$copula_cor
  # By hand: each pair inverted at the observed margins of the patient-level
  # data; two continuous margins by the closed form.
  ipd <- d$ipd$data
  margin <- function(v) {
    f <- ex_freq(v)
    .copula_margin(f$support, f$prob)
  }
  m <- list(b1 = margin(ipd$b1), b2 = margin(ipd$b2), o = margin(ipd$o),
            x = .copula_margin(continuous = TRUE, gaussian = TRUE))
  covs <- names(m)
  for (i in 1:3) {
    for (j in (i + 1):4) {
      want <- .copula_cor_inverse(scenario[i, j], m[[i]], m[[j]], "spearman")$rho
      expect_equal(got[covs[i], covs[j]], want, tolerance = 1e-12)
    }
  }
  # The points are those add_integration() draws from that latent matrix.
  by_hand <- ex_integrate(ex_two(), cor = got, cor_adjust = "none")
  expect_identical(rebuilt$data$integration_points, by_hand$integration_points)
  # A scenario that no copula can give is named.
  bad <- st$cor
  bad["b1", "x"] <- bad["x", "b1"] <- 0.9
  expect_error(.regenerate_integration(d, bad, label = "scenario `strong`"),
               "scenario `strong`, study .*: The correlation of `b1` and `x`.*outside the interval")
})


test_that("cor_scale 1 rebuilds the stored latent matrix from several sources", {
  # Each source's own correlation is scaled and inverted at its own margins,
  # so a multiplier of 1 gives back the stored matrix and points, where
  # inverting the pooled covariate-scale matrix at each source would not.
  d <- suppressWarnings(do.call(add_integration, c(list(.net_data(), n_int = 32L,
                                                        verbose = FALSE),
                                                   .net_distr())))
  scen <- .integration_scenarios(d$integration_specs, NULL, c(1, 0.5))
  one <- .regenerate_integration(d, scen[["cor_scale 1"]]$cor)$data
  expect_identical(one$integration_points, d$integration_points)
  expect_identical(one$integration_specs$studies$S3$copula_cor,
                   d$integration_specs$studies$S3$copula_cor)
  half <- .regenerate_integration(d, scen[["cor_scale 0.5"]]$cor)$data
  st <- d$integration_specs$studies$S3
  want <- Reduce(`+`, lapply(st$source$studies, function(s) {
    s$n * .copula_cor_inverse(0.5 * s$cor["x1", "x2"], s$margins$x1, s$margins$x2,
                              "spearman")$rho
  })) / sum(vapply(st$source$studies, `[[`, numeric(1), "n"))
  expect_equal(half$integration_specs$studies$S3$copula_cor["x1", "x2"], want,
               tolerance = 1e-14)
})

test_that("check_integration compares each row with the map at its own margins", {
  agd <- data.frame(trt = "B", study = "S", n = 80, r = 30,
                    b1_mean = c(0.08, 0.7), b2_mean = c(0.12, 0.65),
                    o_mean = c(0.3, 1.6), x_mean = 0.2, x_sd = 0.8)
  dat <- ex_integrate(ex_two(agd), n_int = 1024L)
  ck <- suppressWarnings(do.call(check_integration,
                                 c(list(dat, verbose = FALSE), ex_two_distr())))
  expect_identical(ck$verdict$target_correlation, "close")
  tab <- ck$correlations
  expect_true(all(c("cor_target", "cor_latent", "cor_implied") %in% names(tab)))
  bo <- tab[tab$pair == "b2~o", ]
  expect_equal(bo$cor_latent, rep(round(dat$int_copula_cor["b2", "o"], 4), 2))
  expect_gt(abs(diff(bo$cor_implied)), 0.05)
  # Against the one covariate-scale target, as before, a row fails.
  expect_gt(max(abs(tab$cor_doubled - tab$cor_target)), 0.05)
  # Implied targets from a wrong latent matrix fail the check.
  real <- .exact_row_targets
  local_mocked_bindings(.exact_row_targets = function(latent, ...) {
    real(latent * 0.3, ...)
  })
  ck_wrong <- suppressWarnings(do.call(check_integration,
                                       c(list(dat, verbose = FALSE), ex_two_distr())))
  expect_identical(ck_wrong$verdict$target_correlation, "review")
})

test_that("check_integration checks data built by the legacy maps as before", {
  dat <- suppressWarnings(do.call(add_integration, c(list(ex_two(), n_int = 256L,
                                                          verbose = FALSE,
                                                          cor_mapping = "legacy"),
                                                     ex_two_distr())))
  ck <- suppressWarnings(do.call(check_integration,
                                 c(list(dat, verbose = FALSE), ex_two_distr())))
  expect_true(all(is.na(ck$correlations$cor_implied)))
  # Each row against the one covariate-scale target, as before.
  expect_lte(max(abs(ck$correlations$abs_diff_target -
                       abs(ck$correlations$cor_doubled - ck$correlations$cor_target))),
             1e-4 + 1e-12)
})

test_that("a user's quantile function is mapped by the margin it draws", {
  withr::local_seed(2026)
  ipd <- data.frame(trt = "A", y = rep(0:1, 50), x = stats::rnorm(100),
                    w = stats::rnorm(100))
  points <- function(x, m, s, r, scale, n_int = 4096L) {
    agd <- data.frame(trt = "B", n = 100, r = 40, x_mean = m, x_sd = s,
                      w_mean = 0, w_sd = 1)
    dat <- combine_data(
      set_ipd(ipd, "trt", "y", c("x", "w")),
      set_agd(agd, "trt", outcome_n = "n", outcome_r = "r",
              cov_means = c("x_mean", "w_mean"),
              cov_sds = c("x_sd", "w_sd"))
    )
    cor <- matrix(c(1, r, r, 1), 2, dimnames = rep(list(c("x", "w")), 2))
    w <- distr(stats::qnorm, mean = 0, sd = 1)
    suppressWarnings(add_integration(
      dat, n_int = n_int, cor = cor, cor_adjust = scale,
      cor_margins = list(x = x, w = w), x = x, w = w, verbose = FALSE
    ))
  }
  latent <- function(d) unname(d$int_copula_cor[1L, 2L])
  half <- distr(function(p) ifelse(p <= 0.5, 0, 0.5))
  for (scale in c("pearson", "spearman")) {
    expect_equal(
      latent(points(half, 0.25, 0.25, 0.5, scale)),
      latent(points(distr(qbern, prob = 0.5), 0.5, 0.5, 0.5, scale)),
      tolerance = 1e-8, info = scale
    )
  }
  ck <- check_integration(points(half, 0.25, 0.25, 0.5, "pearson", 64L),
                          x = half, w = distr(stats::qnorm, mean = 0, sd = 1),
                          verbose = FALSE)
  m <- ck$marginals[ck$marginals$covariate == "x", ]
  expect_equal(c(m$mean_declared, m$sd_declared), c(0.25, 0.25),
               tolerance = 1e-8)
  expect_lte(m$grid_error, 1)

  # A lognormal quantile function that is called `qnorm` is refused where
  # one called `qlnorm` is, and not read as a Gaussian margin.
  qnorm <- function(p) stats::qlnorm(p)
  expect_error(
    points(distr(qnorm), exp(0.5), sqrt((exp(1) - 1) * exp(1)), 0.5,
           "pearson"),
    "non-Gaussian continuous margins"
  )
})
