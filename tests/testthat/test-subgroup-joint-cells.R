# The cells of the joint law of two subgroup tables: the bivariate normal
# probability of each cell, the points of each cell by equal-weight
# conditional inversion, and the two mixtures built from them. The
# single-table rows keep their arithmetic.

# Two cuts of the latent scale, the designated level above each.
.jc_split <- function(c) list(level = c(c, Inf), rest = c(-Inf, c))

# Independent checks of one set of cells: the same orthant integrated over
# the other score, and the angular covariance kernel.
.jc_checks <- function(c1, c2, rho) {
  out <- .joint_cell_pi(.jc_split(c1), .jc_split(c2), rho)
  sides <- list(c(-c1, -c2, rho), c(-c1, c2, -rho), c(c1, -c2, -rho),
                c(c1, c2, rho))
  swapped <- vapply(sides, function(s) .log_orthant(s[[2]], s[[1]], s[[3]]),
                    numeric(1))
  kernel <- vapply(sides, function(s) {
    stats::pnorm(s[[1]]) * stats::pnorm(s[[2]]) +
      .bvn_cov_kernel(s[[1]], s[[2]], s[[3]])[["value"]]
  }, numeric(1))
  list(pi = out,
       log_dev = max(abs(out$log_pi - swapped) / pmax(1, abs(swapped))),
       abs_dev = max(abs(out$pi - kernel)),
       margin_dev = max(abs(log(out$pi[[1]] + out$pi[[2]]) -
                              stats::pnorm(c1, lower.tail = FALSE,
                                           log.p = TRUE)),
                        abs(log(out$pi[[1]] + out$pi[[3]]) -
                              stats::pnorm(c2, lower.tail = FALSE,
                                           log.p = TRUE))))
}

test_that("cell probabilities agree between independent evaluations", {
  rhos <- c(-0.999999, -0.999, -0.5, -1e-8, 1e-8, 0.4, 0.95, 0.999,
            0.999999)
  cuts <- rbind(c(0, 0), c(-3, 2.5), c(2.5, 2.5), c(6, -6), c(-8, 6),
                c(8, 8))
  worst <- c(log = 0, abs = 0, margin = 0)
  for (r in rhos) {
    for (i in seq_len(nrow(cuts))) {
      ch <- .jc_checks(cuts[i, 1], cuts[i, 2], r)
      worst <- pmax(worst, c(ch$log_dev, ch$abs_dev, ch$margin_dev))
      expect_true(all(is.finite(ch$pi$log_pi)))
    }
  }
  # Relative agreement on the log scale holds the smallest cells (some
  # below 1e-300, logarithms in the millions) to their precision.
  expect_lt(worst[["log"]], 1e-9)
  expect_lt(worst[["abs"]], 1e-10)
  expect_lt(worst[["margin"]], 1e-9)
  # Closed forms: independence, and balanced margins.
  ind <- .joint_cell_pi(.jc_split(0.3), .jc_split(-1.2), 0)
  expect_equal(unname(ind$pi[[1]]),
               stats::pnorm(-0.3) * stats::pnorm(1.2), tolerance = 1e-15)
  for (r in c(-0.9, 0.4, 0.99)) {
    bal <- .joint_cell_pi(.jc_split(0), .jc_split(0), r)
    expect_lt(abs(bal$pi[[1]] - (0.25 + asin(r) / (2 * pi))), 1e-14)
    expect_lt(abs(bal$pi[[2]] - (0.25 - asin(r) / (2 * pi))), 1e-14)
  }
})

test_that("the first score of each cell inverts its exact distribution", {
  sob <- as.matrix(randtoolbox::sobol(n = 256L, dim = 2L))[, 1]
  ks <- function(p) {
    p <- sort(p)
    n <- length(p)
    max(pmax(seq_len(n) / n - p, p - (seq_len(n) - 1) / n))
  }
  worst <- 0
  for (case in list(c(0.4, 0, 0), c(0.95, -0.5, 0.3), c(-0.99, 1.5, -2),
                    c(0.9999, 0, 0), c(0.3, 6, -6))) {
    rho <- case[[1]]
    for (lev in list(c("level", "level"), c("level", "rest"),
                     c("rest", "level"), c("rest", "rest"))) {
      i1 <- .jc_split(case[[2]])[[lev[[1]]]]
      i2 <- .jc_split(case[[3]])[[lev[[2]]]]
      z <- .joint_first_scores(sob, i1, i2, rho)
      expect_true(all(z >= i1[[1]] & z <= i1[[2]]))
      expect_lt(attr(z, "max_residual"), 1e-12)
      # The exact distribution function in the cell, from the orthants,
      # independent of the tabulation.
      s2 <- .joint_side(i2)
      tail <- vapply(z, function(x) {
        if (i1[[1]] == -Inf) {
          .log_orthant(x, s2[["at"]], s2[["sign"]] * rho)
        } else {
          .log_orthant(-x, s2[["at"]], -s2[["sign"]] * rho)
        }
      }, numeric(1))
      lp <- attr(z, "log_total")
      cdf <- if (i1[[1]] == -Inf) exp(tail - lp) else 1 - exp(tail - lp)
      worst <- max(worst, abs(cdf - sob))
      expect_lt(abs(ks(cdf) - ks(sob)), 1e-8)
    }
  }
  expect_lt(worst, 1e-8)
  expect_lt(ks(sob), 1 / 256 + 1e-12)
})

test_that("truncated normal quantiles keep their precision in the tails", {
  v <- c(1e-6, 0.1, 0.5, 0.9, 1 - 1e-6)
  for (ab in list(c(-1, 2), c(9, 12), c(-15, -10), c(30, Inf),
                  c(-Inf, -30))) {
    q <- .trunc_norm_q(v, rep(ab[[1]], 5), rep(ab[[2]], 5))
    expect_true(all(q >= ab[[1]] & q <= ab[[2]]))
    # The truncated distribution function at q, on the log scale.
    level <- exp(.log_norm_interval(rep(ab[[1]], 5), q) -
                   .log_norm_interval(ab[[1]], ab[[2]]))
    expect_lt(max(abs(level - v)), 1e-12)
  }
})

# An arm of 300 patients reported by a cut of `x1` and by the binary `x2`,
# with a third covariate `x3` the tables do not split.
.jc_agd <- function(cut = 0, n = c(140, 160, 180, 120)) {
  rows <- data.frame(
    trt = "B",
    sub = c(NA, sprintf("x1 < %s", cut), sprintf("x1 >= %s", cut),
            "x2 == 0", "x2 == 1"),
    n = c(300, n), r = c(90, 40, 50, 60, 30),
    x1_mean = c(0, NA, NA, NA, NA), x1_sd = c(1, NA, NA, NA, NA),
    x2_mean = c(0.4, NA, NA, NA, NA), x3_mean = c(1, NA, NA, NA, NA),
    x3_sd = c(2, NA, NA, NA, NA), stringsAsFactors = FALSE
  )
  set_agd(rows, "trt", outcome_n = "n", outcome_r = "r",
          cov_means = c("x1_mean", "x2_mean", "x3_mean"),
          cov_sds = c("x1_sd", NA, "x3_sd"), subgroup = "sub",
          subgroup_method = "joint")
}

.jc_cor <- function(r12 = 0.5) {
  matrix(c(1, r12, 0.3, r12, 1, -0.2, 0.3, -0.2, 1), 3)
}

.jc_data <- function(agd = .jc_agd(), n_int = 256L, cor = .jc_cor()) {
  withr::local_seed(2026)
  ipd <- set_ipd(data.frame(trt = "A", y = stats::rbinom(100, 1, 0.4),
                            x1 = stats::rnorm(100),
                            x2 = stats::rbinom(100, 1, 0.5),
                            x3 = stats::rnorm(100)),
                 "trt", "y", c("x1", "x2", "x3"))
  suppressWarnings(add_integration(
    combine_data(ipd, agd), n_int = n_int, verbose = FALSE, cor = cor,
    cor_adjust = "none",
    x1 = distr(stats::qnorm, mean = x1_mean, sd = x1_sd),
    x2 = distr(qbern, prob = x2_mean),
    x3 = distr(stats::qnorm, mean = x3_mean, sd = x3_sd)
  ))
}

test_that("cells hold their points and the declared law in each box", {
  dat <- .jc_data()
  cells <- dat$joint_cells[["1"]]
  expect_identical(cells$covs, c("x1", "x2"))
  expect_identical(cells$rho, 0.5)
  expect_identical(dim(cells$X), c(4L, 256L, 3L))
  expect_true(all(cells$X[c("11", "10"), , "x1"] >= 0))
  expect_true(all(cells$X[c("01", "00"), , "x1"] < 0))
  expect_true(all(cells$X[c("11", "01"), , "x2"] == 1))
  expect_true(all(cells$X[c("10", "00"), , "x2"] == 0))
  expect_lt(cells$inversion$max_residual, 1e-12)
  expect_identical(cells$inversion$kept, 0L)
  expect_lt(cells$pi_check[["abs_dev"]], 1e-10)
  # The declared mixture is the arm's distribution: its means and, in a
  # cell, the conditional law of `x3` given the two scores.
  m <- .joint_mixture(cells, "declared")
  mean_of <- function(m) colSums(m$X * m$w)
  expect_equal(sum(m$w), 1, tolerance = 1e-14)
  expect_lt(max(abs(mean_of(m) - c(0, 0.4, 1))), 0.01)
  # The subgroup `x1 >= 0` under the declared law: E[x1 | x1 >= 0] and
  # E[x3 | x1 >= 0] for latent correlation 0.3 and x3 = 1 + 2 Z3.
  up <- .joint_mixture(cells, "declared", table = 1L)
  expect_lt(abs(mean_of(up)[["x1"]] - 2 * stats::dnorm(0)), 0.01)
  expect_lt(abs(mean_of(up)[["x3"]] - (1 + 2 * 0.3 * 2 * stats::dnorm(0))),
            0.02)
  # The subgroup `x2 == 1` (latent Z2 above qnorm(0.6)).
  c2 <- stats::qnorm(0.6)
  x2up <- .joint_mixture(cells, "declared", table = 2L)
  expect_lt(abs(mean_of(x2up)[["x1"]] - 0.5 * stats::dnorm(c2) / 0.4), 0.01)
})

test_that("the two mixtures keep the margins they describe", {
  dat <- .jc_data()
  cells <- dat$joint_cells[["1"]]
  # Declared: the cell probabilities give the declared margins.
  expect_lt(abs(sum(cells$pi) - 1), 1e-12)
  expect_lt(abs(cells$pi[["11"]] + cells$pi[["10"]] - 0.5), 1e-12)
  expect_lt(abs(cells$pi[["11"]] + cells$pi[["01"]] - 0.4), 1e-12)
  # Reported: the expected cells of the cohort give its patient margins.
  q <- cells$q
  expect_lt(abs(sum(q) - 1), 1e-15)
  expect_lt(abs(q[["11"]] + q[["10"]] - 160 / 300), 1e-15)
  expect_lt(abs(q[["11"]] + q[["01"]] - 120 / 300), 1e-15)
  expect_true(all(q > 0))
  # They differ where the reported shares differ from the declared ones.
  expect_gt(max(abs(q - cells$pi)), 0.01)
  # A subgroup's mixture is its cells renormalized; every point is counted
  # once in each mixture.
  sub <- .joint_mixture(cells, "reported", table = 2L, level = FALSE)
  expect_equal(sub$w, rep(q[c("10", "00")] / sum(q[c("10", "00")]) / 256,
                          each = 256), tolerance = 1e-15)
  whole <- .joint_mixture(cells, "reported")
  expect_identical(nrow(whole$X), 4L * 256L)
  expect_equal(sum(whole$w), 1, tolerance = 1e-14)
  # The expected count of cell 11 is the mean of the denominator's
  # normalized summands.
  z <- .joint_log_z(cells$log_pi, 300, 160, 120, moment = TRUE)
  expect_identical(cells$jbar, z[["mean_j"]])
})

test_that("integration resolution moves no probability, share or center", {
  lo <- .jc_data(n_int = 64L)
  hi <- .jc_data(n_int = 256L)
  a <- lo$joint_cells[["1"]]
  b <- hi$joint_cells[["1"]]
  for (f in c("log_pi", "pi", "q", "jbar", "rho", "z")) {
    expect_identical(a[[f]], b[[f]])
  }
  # The centering profile reads the cohort record's declared means.
  expect_identical(lo$agd$data, hi$agd$data)
  expect_identical(.agd_declared_means(lo), .agd_declared_means(hi))
  # Swapping the tables, or naming a primary table, changes nothing.
  swapped <- .jc_agd()
  rows <- .jc_agd()$subgroups
  expect_identical(
    .jc_data(set_agd(data.frame(
      trt = "B", sub = c(NA, "x2 == 1", "x1 >= 0", "x2 == 0", "x1 < 0"),
      n = c(300, 120, 160, 180, 140), r = c(90, 30, 50, 60, 40),
      x1_mean = c(0, NA, NA, NA, NA), x1_sd = c(1, NA, NA, NA, NA),
      x2_mean = c(0.4, NA, NA, NA, NA), x3_mean = c(1, NA, NA, NA, NA),
      x3_sd = c(2, NA, NA, NA, NA)
    ), "trt", outcome_n = "n", outcome_r = "r",
    cov_means = c("x1_mean", "x2_mean", "x3_mean"),
    cov_sds = c("x1_sd", NA, "x3_sd"), subgroup = "sub",
    subgroup_method = "joint", subgroup_primary = "x2"))$joint_cells,
    hi$joint_cells
  )
})

test_that("two binary tables alone are four profiles, nothing integrated", {
  rows <- data.frame(
    trt = "B", sub = c(NA, "a == 0", "a == 1", "b == 0", "b == 1"),
    n = c(100, 70, 30, 55, 45), r = c(30, 20, 10, 15, 15),
    a_mean = c(0.3, NA, NA, NA, NA), b_mean = c(0.45, NA, NA, NA, NA)
  )
  agd <- set_agd(rows, "trt", outcome_n = "n", outcome_r = "r",
                 cov_means = c("a_mean", "b_mean"), subgroup = "sub",
                 subgroup_method = "joint")
  withr::local_seed(2026)
  ipd <- set_ipd(data.frame(trt = "A", y = stats::rbinom(80, 1, 0.4),
                            a = stats::rbinom(80, 1, 0.3),
                            b = stats::rbinom(80, 1, 0.5)),
                 "trt", "y", c("a", "b"))
  dat <- suppressWarnings(add_integration(
    combine_data(ipd, agd), n_int = 64L, verbose = FALSE,
    a = distr(qbern, prob = a_mean), b = distr(qbern, prob = b_mean)
  ))
  cells <- dat$joint_cells[[1L]]
  expect_true(cells$profiles)
  expect_identical(cells$inversion$segments, 0L)
  profile <- rbind(c(1, 1), c(1, 0), c(0, 1), c(0, 0))
  for (c in 1:4) {
    expect_true(all(cells$X[c, , "a"] == profile[c, 1]))
    expect_true(all(cells$X[c, , "b"] == profile[c, 2]))
  }
  expect_lt(abs(cells$pi[["11"]] + cells$pi[["10"]] - 0.3), 1e-12)
})

test_that("rows of one table keep the points of the single-table path", {
  # The first-stage arithmetic, as it stood before the cells shared it.
  before <- function(text, row, ds, cov_names, n_int, copula_cor) {
    iv <- .subgroup_interval(text)
    j <- match(iv$cov, cov_names)
    ends <- .subgroup_latent_ends(iv, ds[[iv$cov]], row)
    n_cov <- length(cov_names)
    s <- as.matrix(randtoolbox::sobol(n = n_int, dim = n_cov))
    u <- s
    uj <- ends[[1L]] + s[, j] * (ends[[2L]] - ends[[1L]])
    u[, j] <- pmin(pmax(uj, ends[[1L]]), ends[[2L]])
    rest <- seq_len(n_cov)[-j]
    b <- copula_cor[rest, j]
    cond_cov <- copula_cor[rest, rest, drop = FALSE] - tcrossprod(b)
    z <- outer(stats::qnorm(u[, j]), b) +
      stats::qnorm(s[, rest, drop = FALSE]) %*% chol(cond_cov)
    u[, rest] <- stats::pnorm(z)
    u
  }
  row <- list(x1_mean = 0, x1_sd = 1, x2_mean = 0.4, x3_mean = 1, x3_sd = 2)
  ds <- list(x1 = distr(stats::qnorm, mean = x1_mean, sd = x1_sd),
             x2 = distr(qbern, prob = x2_mean),
             x3 = distr(stats::qnorm, mean = x3_mean, sd = x3_sd))
  covs <- c("x1", "x2", "x3")
  for (text in c("x1 < 0.3", "x1 >= 0.3", "x2 == 1", "x3 > 2")) {
    for (n_int in c(64L, 1024L)) {
      new <- .subgroup_row_uniforms(text, row, ds, covs, n_int, .jc_cor(),
                                    "row")
      old <- before(text, row, ds, covs, n_int, .jc_cor())
      expect_identical(unclass(new)[, ], old)
    }
  }
})
