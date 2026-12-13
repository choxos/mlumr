# Exact maps between covariate-scale and Gaussian copula correlations.
#
# Every expectation that is not a closed form comes from an oracle that does
# not use the angular kernel: the conditional integral
#   P(Z1 <= a, Z2 <= b) = integral over z < a of dnorm(z) pnorm((b - rho z) / s) dz,
# with s = sqrt(1 - rho^2), rectangle probabilities built from it, or a direct
# expectation by numerical integration.

cc_bin <- function(p) .copula_margin(c(0, 1), c(1 - p, p))
cc_cont <- .copula_margin(continuous = TRUE)
cc_gauss <- .copula_margin(continuous = TRUE, gaussian = TRUE)
cc_ord1 <- .copula_margin(c(0, 1, 4), c(0.25, 0.25, 0.5))
cc_ord2 <- .copula_margin(c(0, 2, 3), c(0.2, 0.5, 0.3))
cc_pois <- stats::dpois(0:8, 2) / sum(stats::dpois(0:8, 2))
cc_count <- .copula_margin(0:8, cc_pois)

# Phi2(a, b; rho) - Phi(a) Phi(b) by the conditional integral, split around
# the step of the integrand at z = b / rho, whose width is s.
cc_oracle_cov <- function(a, b, rho) {
  if (rho == 0 || is.infinite(a) || is.infinite(b)) {
    return(0)
  }
  s <- sqrt((1 - rho) * (1 + rho))
  integrand <- function(z) stats::dnorm(z) * (stats::pnorm((b - rho * z) / s) - stats::pnorm(b))
  knots <- b / rho + s * c(-64, -16, -4, -1, 0, 1, 4, 16, 64)
  edges <- c(-Inf, sort(knots[knots < a & knots > -40]), a)
  sum(vapply(seq_len(length(edges) - 1L), function(k) {
    stats::integrate(integrand, edges[k], edges[k + 1L], rel.tol = 1e-12,
                     abs.tol = 1e-16, subdivisions = 2000L)$value
  }, numeric(1)))
}

cc_oracle_cdf <- function(a, b, rho) {
  if (a == -Inf || b == -Inf) {
    return(0)
  }
  if (a == Inf) {
    return(stats::pnorm(b))
  }
  if (b == Inf) {
    return(stats::pnorm(a))
  }
  cc_oracle_cov(a, b, rho) + stats::pnorm(a) * stats::pnorm(b)
}

# Standardized score of a discrete margin, from its definition.
cc_score <- function(support, prob, scale) {
  value <- if (scale == "pearson") support else cumsum(prob) - prob / 2
  mu <- sum(prob * value)
  (value - mu) / sqrt(sum(prob * (value - mu)^2))
}

# Correlation of two discrete margins from rectangle probabilities.
cc_oracle_discrete <- function(s1, p1, s2, p2, rho, scale) {
  cut1 <- c(-Inf, stats::qnorm(cumsum(p1)[-length(p1)]), Inf)
  cut2 <- c(-Inf, stats::qnorm(cumsum(p2)[-length(p2)]), Inf)
  u <- cc_score(s1, p1, scale)
  v <- cc_score(s2, p2, scale)
  total <- 0
  for (i in seq_along(p1)) {
    for (j in seq_along(p2)) {
      cell <- cc_oracle_cdf(cut1[i + 1], cut2[j + 1], rho) - cc_oracle_cdf(cut1[i], cut2[j + 1], rho) -
        cc_oracle_cdf(cut1[i + 1], cut2[j], rho) + cc_oracle_cdf(cut1[i], cut2[j], rho)
      total <- total + cell * u[i] * v[j]
    }
  }
  total
}

# E[pnorm(Z2) - 1/2 | Z1 = z] by numerical integration over Z2.
cc_cond_rank <- function(z, rho) {
  s <- sqrt((1 - rho) * (1 + rho))
  vapply(z, function(zz) {
    stats::integrate(function(w) (stats::pnorm(w) - 0.5) * stats::dnorm(w, rho * zz, s),
                     -Inf, Inf, rel.tol = 1e-12)$value
  }, numeric(1))
}

# Spearman correlation of a discrete margin with a continuous one: the direct
# expectation of score(X) * sqrt(12) (pnorm(Z2) - 1/2), by nested integration.
cc_oracle_mixed_spearman <- function(support, prob, rho) {
  cut <- c(-Inf, stats::qnorm(cumsum(prob)[-length(prob)]), Inf)
  u <- cc_score(support, prob, "spearman")
  sqrt(12) * sum(vapply(seq_along(prob), function(k) {
    u[k] * stats::integrate(function(z) stats::dnorm(z) * cc_cond_rank(z, rho),
                            cut[k], cut[k + 1], rel.tol = 1e-11)$value
  }, numeric(1)))
}

# Pearson correlation of a discrete margin with a Gaussian one: the direct
# expectation E[score(X) Z2] = sum_k score_k integral of z dnorm(z)
# P(X = x_k | Z2 = z) dz, with P(Z1 <= c | Z2 = z) = pnorm((c - rho z) / s).
cc_oracle_mixed_pearson <- function(support, prob, rho) {
  cut <- c(-Inf, stats::qnorm(cumsum(prob)[-length(prob)]), Inf)
  u <- cc_score(support, prob, "pearson")
  s <- sqrt((1 - rho) * (1 + rho))
  sum(vapply(seq_along(prob), function(k) {
    cell <- function(z) stats::pnorm((cut[k + 1] - rho * z) / s) - stats::pnorm((cut[k] - rho * z) / s)
    u[k] * stats::integrate(function(z) z * stats::dnorm(z) * cell(z), -Inf, Inf, rel.tol = 1e-12)$value
  }, numeric(1)))
}

# Correlation under a coupling on the uniform scale, from the margins alone:
# g1 and g2 are standardized scores as functions of u in (0, 1).
cc_coupling <- function(g1, g2, knots, comonotone) {
  knots <- sort(unique(c(0, 1, knots)))
  sum(vapply(seq_len(length(knots) - 1L), function(k) {
    other <- if (comonotone) function(u) g2(u) else function(u) g2(1 - u)
    stats::integrate(function(u) g1(u) * other(u), knots[k], knots[k + 1L],
                     rel.tol = 1e-12)$value
  }, numeric(1)))
}

cc_step <- function(support, prob, scale) {
  score <- cc_score(support, prob, scale)
  cum <- cumsum(prob)
  function(u) score[findInterval(u, cum[-length(cum)], left.open = TRUE) + 1L]
}


test_that("the kernel matches the conditional integral on a grid", {
  thresholds <- c(-6, -2.5, 0, 0.4, 1.3, 6)
  for (rho in c(0, 0.3, -0.3, 0.9, -0.9, 0.999, -0.999)) {
    for (a in thresholds) {
      for (b in c(-6, -0.7, 0, 2.2, 6)) {
        expect_lt(abs(.bvn_cov_kernel(a, b, rho)[["value"]] - cc_oracle_cov(a, b, rho)), 1e-12)
      }
    }
  }
  # Near the singular corner, where one quadrature pass over the whole range
  # reports a small error while missing a feature of width acos(rho).
  expect_lt(abs(.bvn_cov_kernel(0.7, 0.7 + 1e-7, 1 - 1e-10)[["value"]] -
                  cc_oracle_cov(0.7, 0.7 + 1e-7, 1 - 1e-10)), 1e-12)
  expect_lt(abs(.bvn_cov_kernel(-1.2, 1.2 + 1e-6, -1 + 1e-9)[["value"]] -
                  cc_oracle_cov(-1.2, 1.2 + 1e-6, -1 + 1e-9)), 1e-12)
  expect_lt(.bvn_cov_kernel(0.3, -1.1, 0.5)[["error"]], 1e-12)
})

test_that("the kernel takes its exact values at the endpoints and infinite thresholds", {
  for (a in c(-6, -0.4, 0, 1.3)) {
    for (b in c(-2, 0, 0.4, 6)) {
      expect_equal(.bvn_cov_kernel(a, b, 0)[["value"]], 0)
      # Absolute comparisons: the expressions on the right lose relative
      # precision to cancellation when a threshold is large.
      expect_lt(abs(.bvn_cov_kernel(a, b, 1)[["value"]] -
                      (min(pnorm(a), pnorm(b)) - pnorm(a) * pnorm(b))), 4 * .Machine$double.eps)
      expect_lt(abs(.bvn_cov_kernel(a, b, -1)[["value"]] -
                      (max(0, pnorm(a) + pnorm(b) - 1) - pnorm(a) * pnorm(b))), 4 * .Machine$double.eps)
    }
  }
  for (rho in c(-1, -0.5, 0.5, 1)) {
    expect_equal(.bvn_cov_kernel(Inf, 0.3, rho)[["value"]], 0)
    expect_equal(.bvn_cov_kernel(0.3, -Inf, rho)[["value"]], 0)
  }
  expect_error(.bvn_cov_kernel(0, 0, 1.1), "correlation in \\[-1, 1\\]")
})

test_that("margins are validated and a single level is refused by name", {
  expect_error(.copula_margin(1, 1), "one level")
  expect_error(.copula_margin(c(0, 1), c(0.5, 0.5 + 1e-9)), "sum to one")
  expect_error(.copula_margin(c(1, 0), c(0.5, 0.5)), "strictly increasing")
  expect_error(.copula_margin(c(0, 1), c(1, 0)), "positive")
  expect_error(.copula_cor_forward(0.5, cc_bin(0.3), cc_cont, "pearson"), "Gaussian")
  expect_error(.copula_cor_forward(1.5, cc_bin(0.3), cc_gauss, "pearson"), "\\[-1, 1\\]")
})

test_that("two binaries match the arcsine law and rectangle probabilities", {
  for (rho in c(-0.9, -0.3, 0, 0.3, 0.9)) {
    for (scale in c("pearson", "spearman")) {
      expect_equal(.copula_cor_forward(rho, cc_bin(0.5), cc_bin(0.5), scale)$value,
                   2 * asin(rho) / pi, tolerance = 1e-13)
    }
  }
  for (rho in c(-0.5, 0, 0.5)) {
    oracle <- cc_oracle_discrete(c(0, 1), c(0.9, 0.1), c(0, 1), c(0.5, 0.5), rho, "pearson")
    expect_equal(.copula_cor_forward(rho, cc_bin(0.1), cc_bin(0.5), "pearson")$value,
                 oracle, tolerance = 1e-11)
    expect_equal(.copula_cor_forward(rho, cc_bin(0.1), cc_bin(0.5), "spearman")$value,
                 oracle, tolerance = 1e-11)
  }
  # Rectangle probabilities from the conditional integral give this value.
  expect_equal(.copula_cor_forward(0.5, cc_bin(0.1), cc_bin(0.5), "pearson")$value,
               0.225328255938855, tolerance = 1e-13)
})

test_that("a binary with a Gaussian margin matches the direct expectation", {
  p <- 0.1
  for (rho in c(-0.6, 0, 0.5)) {
    direct <- cc_oracle_mixed_pearson(c(0, 1), c(1 - p, p), rho)
    expect_equal(.copula_cor_forward(rho, cc_bin(p), cc_gauss, "pearson")$value, direct,
                 tolerance = 1e-12)
  }
  # The direct expectation above gives this value at latent 0.5.
  expect_equal(.copula_cor_forward(0.5, cc_bin(0.1), cc_gauss, "pearson")$value,
               0.292497219887478, tolerance = 1e-13)
})

test_that("a binary with a continuous margin matches the direct Spearman expectation", {
  p <- 0.1
  a <- stats::qnorm(1 - p)
  for (rho in c(-0.6, 0, 0.5)) {
    # E[(1{Z1 > a} - p) (pnorm(Z2) - 1/2)], standardized.
    direct <- sqrt(12) / sqrt(p * (1 - p)) *
      stats::integrate(function(z) stats::dnorm(z) * cc_cond_rank(z, rho), a, Inf, rel.tol = 1e-11)$value
    expect_equal(.copula_cor_forward(rho, cc_bin(p), cc_cont, "spearman")$value, direct,
                 tolerance = 1e-10)
    expect_equal(.copula_cor_forward(rho, cc_cont, cc_bin(p), "spearman")$value, direct,
                 tolerance = 1e-10)
  }
  # The nested integration above gives this value at latent 0.5.
  expect_equal(.copula_cor_forward(0.5, cc_bin(0.1), cc_cont, "spearman")$value,
               0.281499522492331, tolerance = 1e-13)
})

test_that("two ordered margins match rectangle probabilities on both scales", {
  for (rho in c(-0.5, 0, 0.5)) {
    for (scale in c("pearson", "spearman")) {
      oracle <- cc_oracle_discrete(c(0, 1, 4), c(0.25, 0.25, 0.5), c(0, 2, 3), c(0.2, 0.5, 0.3), rho, scale)
      expect_equal(.copula_cor_forward(rho, cc_ord1, cc_ord2, scale)$value, oracle,
                   tolerance = 1e-11)
    }
  }
  # Rectangle probabilities from the conditional integral give these values.
  expect_equal(.copula_cor_forward(0.5, cc_ord1, cc_ord2, "pearson")$value,
               0.379717035328721, tolerance = 1e-13)
  expect_equal(.copula_cor_forward(0.5, cc_ord1, cc_ord2, "spearman")$value,
               0.395406325227962, tolerance = 1e-13)
  # Thresholds above the median come from the upper tail; a reflected
  # threshold changes the value of an asymmetric three-level margin.
  expect_equal(cc_ord2$threshold, c(stats::qnorm(0.2), stats::qnorm(0.3, lower.tail = FALSE)),
               tolerance = 1e-15)
})

test_that("asymmetric margins give a forward map that is not odd", {
  for (rho in c(0.3, 0.7)) {
    plus <- .copula_cor_forward(rho, cc_ord1, cc_ord2, "pearson")$value
    minus <- .copula_cor_forward(-rho, cc_ord1, cc_ord2, "pearson")$value
    expect_gt(abs(plus + minus), 1e-3)
    plus <- .copula_cor_forward(rho, cc_bin(0.1), cc_bin(0.3), "pearson")$value
    minus <- .copula_cor_forward(-rho, cc_bin(0.1), cc_bin(0.3), "pearson")$value
    expect_gt(abs(plus + minus), 1e-3)
    expect_equal(minus, cc_oracle_discrete(c(0, 1), c(0.9, 0.1), c(0, 1), c(0.7, 0.3), -rho, "pearson"),
                 tolerance = 1e-11)
  }
})

test_that("ordered and count margins with a Gaussian or continuous margin match direct integration", {
  for (rho in c(-0.6, 0, 0.5)) {
    expect_equal(.copula_cor_forward(rho, cc_ord1, cc_gauss, "pearson")$value,
                 cc_oracle_mixed_pearson(c(0, 1, 4), c(0.25, 0.25, 0.5), rho), tolerance = 1e-12)
    expect_equal(.copula_cor_forward(rho, cc_gauss, cc_ord1, "spearman")$value,
                 cc_oracle_mixed_spearman(c(0, 1, 4), c(0.25, 0.25, 0.5), rho), tolerance = 1e-10)
    expect_equal(.copula_cor_forward(rho, cc_count, cc_cont, "spearman")$value,
                 cc_oracle_mixed_spearman(0:8, cc_pois, rho), tolerance = 1e-10)
  }
})

test_that("the two continuous pairs keep their closed forms", {
  for (rho in c(-0.9, 0, 0.4)) {
    direct <- 12 * stats::integrate(function(z) {
      (stats::pnorm(z) - 0.5) * stats::dnorm(z) * cc_cond_rank(z, rho)
    }, -Inf, Inf, rel.tol = 1e-11)$value
    expect_equal(.copula_cor_forward(rho, cc_cont, cc_cont, "spearman")$value, direct, tolerance = 1e-10)
    expect_equal(.copula_cor_forward(rho, cc_cont, cc_gauss, "spearman")$value, 6 / pi * asin(rho / 2))
    expect_equal(.copula_cor_forward(rho, cc_gauss, cc_gauss, "pearson")$value, rho)
  }
})

test_that("the attainable interval is the correlation of the extreme couplings", {
  check <- function(m1, m2, scale, g1, g2, knots) {
    bounds <- .copula_cor_bounds(m1, m2, scale)
    expect_equal(bounds$upper, cc_coupling(g1, g2, knots, TRUE), tolerance = 1e-11)
    expect_equal(bounds$lower, cc_coupling(g1, g2, knots, FALSE), tolerance = 1e-11)
  }
  p1 <- c(0.9, 0.1)
  p2 <- c(0.5, 0.5)
  check(cc_bin(0.1), cc_bin(0.5), "pearson", cc_step(c(0, 1), p1, "pearson"),
        cc_step(c(0, 1), p2, "pearson"), c(cumsum(p1), cumsum(p2), 1 - cumsum(p2)))
  bounds <- .copula_cor_bounds(cc_bin(0.1), cc_bin(0.5), "pearson")
  denom <- sqrt(0.1 * 0.9 * 0.5 * 0.5)
  expect_equal(c(bounds$lower, bounds$upper), c(max(0, 0.1 + 0.5 - 1) - 0.05, min(0.1, 0.5) - 0.05) / denom,
               tolerance = 1e-15)
  q1 <- c(0.25, 0.25, 0.5)
  q2 <- c(0.2, 0.5, 0.3)
  for (scale in c("pearson", "spearman")) {
    check(cc_ord1, cc_ord2, scale, cc_step(c(0, 1, 4), q1, scale), cc_step(c(0, 2, 3), q2, scale),
          c(cumsum(q1), cumsum(q2), 1 - cumsum(q2)))
  }
  rank_score <- function(u) sqrt(12) * (u - 0.5)
  check(cc_ord1, cc_cont, "spearman", cc_step(c(0, 1, 4), q1, "spearman"), rank_score, cumsum(q1))
  check(cc_count, cc_cont, "spearman", cc_step(0:8, cc_pois, "spearman"), rank_score, cumsum(cc_pois))
  check(cc_ord1, cc_gauss, "pearson", cc_step(c(0, 1, 4), q1, "pearson"), stats::qnorm, cumsum(q1))
  for (p in c(0.1, 0.5)) {
    bounds <- .copula_cor_bounds(cc_bin(p), cc_cont, "spearman")
    expect_equal(c(bounds$lower, bounds$upper), c(-1, 1) * sqrt(3 * p * (1 - p)), tolerance = 1e-14)
  }
  expect_equal(unlist(.copula_cor_bounds(cc_cont, cc_cont, "spearman")[1:2]), c(lower = -1, upper = 1))
  expect_equal(unlist(.copula_cor_bounds(cc_gauss, cc_gauss, "pearson")[1:2]), c(lower = -1, upper = 1))
})

test_that("the inverse recovers the latent correlation on a grid", {
  pairs <- list(
    list(cc_bin(0.1), cc_bin(0.5), c("pearson", "spearman")),
    list(cc_bin(0.3), cc_bin(0.5), c("pearson", "spearman")),
    list(cc_ord1, cc_ord2, c("pearson", "spearman")),
    list(cc_ord1, cc_count, c("pearson", "spearman")),
    list(cc_bin(0.1), cc_cont, "spearman"),
    list(cc_count, cc_cont, "spearman"),
    list(cc_ord1, cc_gauss, c("pearson", "spearman")),
    list(cc_cont, cc_cont, "spearman"),
    list(cc_gauss, cc_gauss, c("pearson", "spearman"))
  )
  for (pair in pairs) {
    for (scale in pair[[3]]) {
      for (rho in c(-0.95, -0.6, -0.2, 0.1, 0.5, 0.8, 0.95)) {
        target <- .copula_cor_forward(rho, pair[[1]], pair[[2]], scale)$value
        back <- .copula_cor_inverse(target, pair[[1]], pair[[2]], scale)
        expect_identical(back$status, "interior")
        expect_lt(abs(back$rho - rho), 1e-10)
        expect_lte(back$error, 1e-10)
      }
    }
  }
  # Two binaries of prevalence 0.1 at latent -0.95 lie within rounding of
  # their lower bound: the target is reported as the endpoint, not solved.
  target <- .copula_cor_forward(-0.95, cc_bin(0.1), cc_bin(0.1), "pearson")$value
  expect_identical(.copula_cor_inverse(target, cc_bin(0.1), cc_bin(0.1), "pearson")$status, "lower")
})

test_that("every status of the inverse is reached and nothing is clipped", {
  # Infeasible: the balanced binary with a continuous margin cannot reach 0.9
  # on the Spearman scale, whose bound is sqrt(3) / 2.
  out <- .copula_cor_inverse(0.9, cc_bin(0.5), cc_cont, "spearman")
  expect_identical(out$status, "infeasible")
  expect_true(is.na(out$rho))
  expect_equal(out$interval, c(-1, 1) * sqrt(3) / 2, tolerance = 1e-14)
  # Exact endpoints.
  out <- .copula_cor_inverse(1 / 3, cc_bin(0.1), cc_bin(0.5), "pearson")
  expect_identical(out$status, "upper")
  expect_identical(out$rho, 1)
  out <- .copula_cor_inverse(-1 / 3, cc_bin(0.1), cc_bin(0.5), "spearman")
  expect_identical(out$status, "lower")
  expect_identical(out$rho, -1)
  out <- .copula_cor_inverse(sqrt(3 * 0.09), cc_bin(0.1), cc_cont, "spearman")
  expect_identical(out$status, "upper")
  # Ill conditioned: latent 0.98 sits about 4.8e-12 below the bound 1/3, so a
  # small residual certifies nothing; the bracket holds the latent value.
  target <- .copula_cor_forward(0.98, cc_bin(0.1), cc_bin(0.5), "pearson")$value
  expect_lt(1 / 3 - target, 5e-12)
  out <- .copula_cor_inverse(target, cc_bin(0.1), cc_bin(0.5), "pearson")
  expect_identical(out$status, "ill_conditioned")
  expect_true(is.na(out$rho))
  expect_gt(out$error, 1e-8)
  expect_true(out$bracket[1] < 0.98 && out$bracket[2] > 0.98)
  # Zero returns zero for every kind of pair.
  for (args in list(list(cc_bin(0.1), cc_bin(0.5), "pearson"), list(cc_ord1, cc_cont, "spearman"),
                    list(cc_ord1, cc_gauss, "pearson"), list(cc_cont, cc_cont, "spearman"),
                    list(cc_gauss, cc_gauss, "pearson"))) {
    out <- do.call(.copula_cor_inverse, c(list(0), args))
    expect_identical(out$rho, 0)
    expect_identical(out$status, "interior")
  }
  expect_error(.copula_cor_inverse(NA_real_, cc_bin(0.1), cc_bin(0.5), "pearson"), "finite")
})

test_that("a target beyond the bound of a linear branch is infeasible", {
  # The linear branch has a closed inverse, which would give a latent value
  # above one without the check.
  out <- .copula_cor_inverse(0.85, cc_bin(0.5), cc_gauss, "pearson")
  expect_identical(out$status, "infeasible")
  expect_true(is.na(out$rho))
  expect_equal(out$interval, c(-1, 1) * 2 * stats::dnorm(0), tolerance = 1e-14)
})

test_that("extreme masses keep their thresholds", {
  tiny <- 1e-13
  upper <- cc_bin(tiny)
  expect_identical(upper$threshold, stats::qnorm(tiny, lower.tail = FALSE))
  expect_equal(.copula_cor_forward(0.5, upper, cc_gauss, "pearson")$value,
               0.5 * stats::dnorm(stats::qnorm(tiny, lower.tail = FALSE)) / sqrt(tiny * (1 - tiny)),
               tolerance = 1e-12)
  expect_identical(.copula_margin(c(0, 1), c(tiny, 1 - tiny))$threshold, stats::qnorm(tiny))
})

test_that("the regression anchors show how far the prevalence-free rules are off", {
  # Exact inverses, checked by rectangle probabilities at the returned latent
  # value; the four-digit anchors and the present rule sin(pi r / 2) are the
  # values stated when the present rule was found to be off.
  out <- .copula_cor_inverse(-0.11, cc_bin(0.1), cc_bin(0.1), "pearson")
  expect_identical(out$status, "interior")
  expect_equal(cc_oracle_discrete(c(0, 1), c(0.9, 0.1), c(0, 1), c(0.9, 0.1), out$rho, "pearson"), -0.11,
               tolerance = 1e-10)
  expect_equal(out$rho, -0.6557, tolerance = 1e-4)
  expect_equal(sin(pi * -0.11 / 2), -0.1719, tolerance = 1e-3)
  out <- .copula_cor_inverse(0.3, cc_bin(0.1), cc_bin(0.5), "spearman")
  expect_identical(out$status, "interior")
  expect_equal(cc_oracle_discrete(c(0, 1), c(0.9, 0.1), c(0, 1), c(0.5, 0.5), out$rho, "spearman"), 0.3,
               tolerance = 1e-10)
  expect_equal(out$rho, 0.7071, tolerance = 1e-4)
  expect_equal(sin(pi * 0.3 / 2), 0.4540, tolerance = 1e-3)
})

test_that("midranks give the Spearman correlation of average ranks", {
  set.seed(2026)
  n <- 4000
  n_batch <- 50
  rho <- 0.5
  draws <- vapply(seq_len(n_batch), function(i) {
    z1 <- stats::rnorm(n)
    z2 <- rho * z1 + sqrt(1 - rho^2) * stats::rnorm(n)
    x1 <- c(0, 1, 4)[findInterval(stats::pnorm(z1), c(0.25, 0.5), left.open = TRUE) + 1L]
    x2 <- c(0, 2, 3)[findInterval(stats::pnorm(z2), c(0.2, 0.7), left.open = TRUE) + 1L]
    b1 <- as.numeric(z1 > stats::qnorm(0.9))
    c(ordered = stats::cor(x1, x2, method = "spearman"),
      mixed = stats::cor(x1, exp(z2), method = "spearman"),
      binary = stats::cor(b1, exp(z2), method = "spearman"))
  }, numeric(3))
  target <- c(.copula_cor_forward(rho, cc_ord1, cc_ord2, "spearman")$value,
              .copula_cor_forward(rho, cc_ord1, cc_cont, "spearman")$value,
              .copula_cor_forward(rho, cc_bin(0.1), cc_cont, "spearman")$value)
  mcse <- apply(draws, 1, stats::sd) / sqrt(n_batch)
  # Within five Monte Carlo standard errors of the batch means.
  expect_true(all(abs(rowMeans(draws) - target) < 5 * mcse))
})

# Series of the kernel in rho (Mehler): H = dnorm(a) dnorm(b)
# sum_n He_n(a) He_n(b) rho^(n + 1) / (n + 1)!, with |He_n(x)| at most
# 1.086435 sqrt(n!) exp(x^2 / 4) (Cramer), so the terms after n = 2 sum to at
# most 1.086435^2 / (2 pi) exp(-(a^2 + b^2) / 4) |rho|^4 / (4 (1 - |rho|)).
cc_series_cov <- function(a, b, rho) {
  value <- stats::dnorm(a) * stats::dnorm(b) *
    (rho + a * b * rho^2 / 2 + (a^2 - 1) * (b^2 - 1) * rho^3 / 6)
  bound <- 1.086435^2 / (2 * pi) * exp(-(a^2 + b^2) / 4) * abs(rho)^4 / (4 * (1 - abs(rho)))
  c(value = value, bound = bound + 4 * .Machine$double.eps * abs(value))
}

test_that("the kernel is certified for correlations down to the smallest double", {
  # A latent value of this size came from inverting a phi that is zero up to
  # rounding for two binaries of prevalences near 0.05 and 0.067.
  for (rho in c(4.37459e-14, -4.37459e-14)) {
    k <- .bvn_cov_kernel(1.64485, 1.50109, rho)
    s <- cc_series_cov(1.64485, 1.50109, rho)
    expect_lte(abs(k[["value"]] - s[["value"]]), k[["error"]] + s[["bound"]])
    expect_equal(k[["value"]] / s[["value"]], 1, tolerance = 1e-12)
  }
  thresholds <- c(-8, -1.5, 0, 1.3, 8)
  pairs <- unique(rbind(expand.grid(a = thresholds, b = thresholds),
                        data.frame(a = thresholds, b = -thresholds)))
  small <- c(5e-324, 1e-300, 1e-200, 1e-100, 1e-30, 1e-16, 4.37459e-14, 1e-10, 1e-6, 1e-3)
  large <- c(0.3, 0.5, 0.7, 0.99, 1 - 1e-6)
  for (i in seq_len(nrow(pairs))) {
    a <- pairs$a[i]
    b <- pairs$b[i]
    for (rho in c(small, -small)) {
      k <- .bvn_cov_kernel(a, b, rho)
      expect_true(all(is.finite(k)))
      s <- cc_series_cov(a, b, rho)
      expect_lte(abs(k[["value"]] - s[["value"]]), k[["error"]] + s[["bound"]])
    }
    for (rho in c(large, -large)) {
      k <- .bvn_cov_kernel(a, b, rho)
      expect_lte(abs(k[["value"]] - cc_oracle_cov(a, b, rho)), k[["error"]] + 1e-15)
    }
    expect_true(all(is.finite(.bvn_cov_kernel(a, b, 1 - 1e-15))))
    expect_true(all(is.finite(.bvn_cov_kernel(a, b, -1 + 1e-15))))
  }
})

test_that("the kernel is continuous across the change of variable at one half", {
  for (a in c(-3, 0, 1.3)) {
    for (b in c(-1.5, 0.4, 2.5)) {
      for (sign in c(-1, 1)) {
        at <- .bvn_cov_kernel(a, b, sign * 0.5)
        for (step in c(-1e-15, 1e-15, -1e-9, 1e-9)) {
          near <- .bvn_cov_kernel(a, b, sign * 0.5 + step)
          slope <- .bvn_density(a, b, sign * 0.5)
          expect_lte(abs(near[["value"]] - at[["value"]] - slope * step),
                     near[["error"]] + at[["error"]] + abs(step)^2)
        }
      }
    }
  }
})

test_that("the inverse resolves targets near zero without an error", {
  pairs <- list(list(cc_bin(0.05), cc_bin(1 / 15), "pearson"),
                list(cc_bin(0.1), cc_cont, "spearman"),
                list(cc_ord1, cc_count, "spearman"))
  for (pair in pairs) {
    slope <- .copula_cor_forward(0, pair[[1]], pair[[2]], pair[[3]])$derivative
    bounds <- .copula_cor_bounds(pair[[1]], pair[[2]], pair[[3]])
    for (sign in c(-1, 1)) {
      bound <- if (sign > 0) bounds$upper else bounds$lower
      tiny <- sign * 10^-c(300, 200, 100, 50, 20, 14, 10)
      for (target in tiny) {
        out <- do.call(.copula_cor_inverse, c(list(target), pair))
        expect_identical(out$status, "interior")
        expect_lte(out$error, 1e-10)
        # Near zero the root is the linear term of the series of f.
        expect_equal(out$rho, target / slope, tolerance = 1e-6)
      }
      for (target in c(sign * c(1e-6, 1e-3), bound * (1 - 10^-c(2, 6, 10, 14)))) {
        out <- do.call(.copula_cor_inverse, c(list(target), pair))
        expect_true(out$status %in% c("interior", "ill_conditioned", "lower", "upper"))
        expect_true(is.finite(out$error) && all(is.finite(out$bracket)))
      }
    }
  }
})
