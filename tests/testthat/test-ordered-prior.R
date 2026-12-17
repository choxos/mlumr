# The anchored conditional Dirichlet prior on the cut point gaps: a proper
# density whose draws, mapped to category probabilities at the anchor, are
# the flat Dirichlet it is built from.

links <- c("logit", "probit", "cloglog")
cdf <- function(z, link) {
  switch(link, logit = stats::plogis(z), probit = stats::pnorm(z),
         cloglog = -expm1(-exp(z)))
}

test_that("the gap density integrates to one", {
  for (link in links) {
    f3 <- function(g) {
      exp(.ordered_dirichlet_gap_logdens(matrix(g, ncol = 1L), link))
    }
    expect_equal(stats::integrate(f3, 0, Inf, rel.tol = 1e-10)$value, 1,
                 tolerance = 1e-8)
    inner <- function(g1) {
      vapply(g1, function(a) {
        stats::integrate(function(g2) {
          exp(.ordered_dirichlet_gap_logdens(cbind(a, g2), link))
        }, 0, Inf, rel.tol = 1e-10)$value
      }, numeric(1))
    }
    expect_equal(stats::integrate(inner, 0, Inf, rel.tol = 1e-8)$value, 1,
                 tolerance = 1e-6)
  }
})

test_that("draws of the prior follow its density", {
  set.seed(2026)
  for (link in links) {
    gaps <- .ordered_dirichlet_gap_draws(5e4, 4L, link)
    # P(gap_1 < t1, gap_2 < t2) from the draws and from the density.
    for (t in list(c(0.5, 0.5), c(2, 0.3))) {
      emp <- mean(gaps[, 1] < t[1] & gaps[, 2] < t[2])
      num <- stats::integrate(function(g1) {
        vapply(g1, function(a) {
          stats::integrate(function(g2) {
            exp(.ordered_dirichlet_gap_logdens(cbind(a, g2), link))
          }, 0, t[2], rel.tol = 1e-10)$value
        }, numeric(1))
      }, 0, t[1], rel.tol = 1e-8)$value
      # Binomial standard error of the empirical frequency, at most 0.0023.
      expect_lt(abs(emp - num), 5 * sqrt(num * (1 - num) / 5e4) + 1e-6)
    }
  }
})

test_that("at the anchor the categories are a scaled flat Dirichlet", {
  set.seed(2026)
  for (link in links) {
    n_cat <- 5L
    anchor <- .ordered_anchor(n_cat, link)
    gaps <- .ordered_dirichlet_gap_draws(1e5, n_cat, link)
    cut <- cbind(0, t(apply(gaps, 1L, cumsum)))
    q <- cdf(anchor$eta - cut, link)
    p <- cbind(1 - q[, 1], q[, -4] - q[, -1], q[, 4])
    expect_equal(p[, 1], rep(1 / n_cat, nrow(p)), tolerance = 1e-12)
    expect_equal(colMeans(p[, -1]), rep(anchor$q / 4, 4), tolerance = 0.01)
    # P(some category below 0.01) = 1 - (1 - 4 * 0.0125)^3 = 0.142625.
    expect_equal(mean(apply(p, 1L, min) < 0.01), 1 - 0.95^3,
                 tolerance = 0.03)
  }
})

test_that("two categories have no gaps and the half-normal alternative is proper", {
  expect_identical(.ordered_dirichlet_gap_logdens(numeric(0), "logit"), 0)
  f <- function(g) {
    exp(.ordered_halfnormal_gap_logdens(matrix(g, ncol = 1L), 2.5))
  }
  expect_equal(stats::integrate(f, 0, Inf)$value, 1, tolerance = 1e-8)
  expect_equal(.ordered_halfnormal_gap_logdens(c(0.3, 1.2), 1.5),
               sum(log(2) + stats::dnorm(c(0.3, 1.2), 0, 1.5, log = TRUE)))
})

test_that("draws and densities keep their dimensions at two and three categories", {
  set.seed(2026)
  for (link in links) {
    expect_identical(dim(.ordered_dirichlet_gap_draws(5, 2L, link)),
                     c(5L, 0L))
    expect_identical(dim(.ordered_dirichlet_gap_draws(1, 2L, link)),
                     c(1L, 0L))
    expect_identical(dim(.ordered_dirichlet_gap_draws(5, 3L, link)),
                     c(5L, 1L))
    expect_identical(dim(.ordered_dirichlet_gap_draws(1, 4L, link)),
                     c(1L, 2L))
    expect_identical(.ordered_dirichlet_gap_logdens(matrix(0, 3, 0), link),
                     c(0, 0, 0))
    g <- matrix(c(0.2, 1, 3), ncol = 1L)
    expect_equal(.ordered_dirichlet_gap_logdens(g, link),
                 vapply(g[, 1], .ordered_dirichlet_gap_logdens, 0,
                        link = link))
  }
})
