# The R law of a binary split against a split of several levels: Z by the
# recursion and in product form, the law and its score, the reported
# cohort's mixture, the cell probabilities, and the refined table of two
# tables of one covariate.

# log Z by direct enumeration of the first rows with the margins.
.lv_brute_z <- function(logw, b, a) {
  g <- as.matrix(expand.grid(lapply(b, function(x) 0:x)))
  g <- g[rowSums(g) == a, , drop = FALSE]
  if (!nrow(g)) return(-Inf)
  v <- apply(g, 1, function(k) {
    s <- 0
    for (j in seq_along(b)) {
      s <- s + (if (k[[j]] == 0) 0 else k[[j]] * logw[1, j]) +
        (if (b[[j]] == k[[j]]) 0 else (b[[j]] - k[[j]]) * logw[2, j]) -
        lfactorial(k[[j]]) - lfactorial(b[[j]] - k[[j]])
    }
    s
  })
  m <- max(v)
  if (m == -Inf) -Inf else m + log(sum(exp(v - m)))
}

.lv_gap <- function(x, y) {
  if (x == -Inf || y == -Inf) return(if (x == y) 0 else Inf)
  abs(x - y)
}

test_that("Z by the recursion and in product form match the enumeration", {
  withr::local_seed(2026)
  worst <- 0
  for (i in 1:150) {
    L <- sample(2:5, 1)
    b <- sample(0:5, L, TRUE)
    a <- sample(0:sum(b), 1)
    lw <- matrix(log(stats::runif(2 * L)), 2)
    # Weights of zero, one or both in a column.
    if (i %% 3 == 0) lw[sample(2 * L, 1)] <- -Inf
    if (i %% 7 == 0) lw[, sample(L, 1)] <- -Inf
    ref <- .lv_brute_z(lw, b, a)
    worst <- max(worst, .lv_gap(.levels_log_z(lw, b, a), ref),
                 .lv_gap(.levels_log_z_product(lw, b, a), ref))
  }
  expect_lt(worst, 1e-12)
  # No table has the margins.
  lw <- matrix(0, 2, 3)
  expect_identical(.levels_log_z(lw, c(1, 2, 0), 4), -Inf)
  expect_identical(.levels_log_z_product(lw, c(1, 2, 0), 4), -Inf)
  expect_identical(.levels_log_z(lw, c(1, -1, 2), 1), -Inf)
})

test_that("the two forms agree at the sizes the law is fitted at", {
  withr::local_seed(2026)
  for (L in 3:5) {
    b <- as.vector(stats::rmultinom(1, 600, rep(1, L)))
    lw <- matrix(log(stats::runif(2 * L)), 2)
    for (a in c(0, 1, 170, 300, 599, 600)) {
      x <- .levels_log_z(lw, b, a)
      y <- .levels_log_z_product(lw, b, a)
      expect_lt(abs(x - y) / max(1, abs(x)), 1e-13)
    }
  }
  # Weights far apart keep the states of small weight (no common scale).
  lw <- rbind(c(-800, 0, -3), c(0, -900, -1))
  b <- c(3, 4, 5)
  expect_lt(abs(.levels_log_z(lw, b, 6) - .lv_brute_z(lw, b, 6)), 1e-12)
  expect_lt(abs(.levels_log_z_product(lw, b, 6) - .lv_brute_z(lw, b, 6)),
            1e-12)
})

test_that("at two levels the law is the law of two binary splits", {
  withr::local_seed(2026)
  worst <- 0
  pis <- list(c(0.16, 0.04, 0.64, 0.16), c(0, 0.4, 0.3, 0.3),
              c(0.49, 0.01, 0.01, 0.49), c(1e-6, 0.3, 0.2, 0.5 - 1e-6))
  us <- list(c(0.3, 0.2, 0.5, 0.1), c(0, 0.4, 1, 0.2), c(1, 1, 0, 0))
  for (h in list(c(9, 4, 6), c(9, 0, 9), c(8, 8, 3), c(6, 2, 5))) {
    N <- h[[1]]
    for (pi in pis) {
      if (pi[[1]] == 0 && h[[2]] + h[[3]] > N) next
      lp <- matrix(log(pi), 2, byrow = TRUE)
      q2 <- .joint_reported_shares(log(pi), N, h[[2]], h[[3]])$q
      q_lev <- .levels_reported_shares(lp, c(h, N - h[[3]]))
      worst <- max(worst, abs(q2 - as.vector(t(q_lev))))
      for (u in us) {
        for (R in 0:N) for (ra in 0:min(R, h[[2]])) for (rb in 0:min(R, h[[3]])) {
          two <- .joint_log_law(u, log(pi), h, c(R, ra, rb), score = TRUE)
          lev <- .levels_log_law(matrix(u, 2, byrow = TRUE), lp,
                                 c(h, N - h[[3]]), c(R, ra, rb, R - rb),
                                 score = TRUE)
          worst <- max(worst, .lv_gap(two, lev))
          if (is.finite(two)) {
            worst <- max(worst, abs(attr(two, "score") - attr(lev, "score")))
          }
        }
      }
    }
  }
  expect_lt(worst, 1e-12)
  z1 <- list(level = c(-Inf, 0.3), rest = c(0.3, Inf))
  z2 <- list(level = c(-Inf, -0.5), rest = c(-0.5, Inf))
  for (rho in c(-0.7, 0, 0.4, 0.95)) {
    expect_equal(as.vector(t(.levels_cell_pi(z1, z2, rho)$log_pi)),
                 unname(.joint_cell_pi(z1, z2, rho)$log_pi), tolerance = 0)
  }
})

# A fixture of four levels.
.lv_fix <- function() {
  list(u = rbind(c(0.3, 0.2, 0.5, 0.1), c(0.6, 0.25, 0.4, 0.05)),
       pi = rbind(c(0.10, 0.15, 0.12, 0.03), c(0.05, 0.20, 0.25, 0.10)),
       h = c(12, 5, 2, 4, 4, 2))
}

test_that("the law is a distribution and moves with the log odds ratios only", {
  f <- .lv_fix()
  lp <- log(f$pi)
  hb <- f$h[-(1:2)]
  grid <- as.matrix(expand.grid(lapply(c(f$h[[2]], hb), function(x) 0:x)))
  tot <- 0
  for (i in seq_len(nrow(grid))) {
    rb <- grid[i, -1]
    ra <- grid[i, 1]
    if (ra > sum(rb)) next
    tot <- tot + exp(.levels_log_law(f$u, lp, f$h, c(sum(rb), ra, rb)))
  }
  expect_lt(abs(tot - 1), 1e-12)
  r <- c(5, 2, 1, 2, 1, 1)
  base <- .levels_log_law(f$u, lp, f$h, r, score = TRUE)
  # Scaling a row or a column of pi leaves it unchanged.
  lp2 <- lp + c(0.7, -1.3) + rep(c(0.2, -2, 1.1, 0.4), each = 2)
  expect_equal(.levels_log_law(f$u, lp2, f$h, r), base[[1]],
               tolerance = 1e-13, ignore_attr = TRUE)
  # The score is the derivative in each log odds ratio against the last
  # level, at fixed risks.
  num <- vapply(1:3, function(j) {
    e <- 1e-5
    up <- lp
    dn <- lp
    up[1, j] <- up[1, j] + e
    dn[1, j] <- dn[1, j] - e
    (.levels_log_law(f$u, up, f$h, r) - .levels_log_law(f$u, dn, f$h, r)) /
      (2 * e)
  }, numeric(1))
  expect_equal(attr(base, "score"), num, tolerance = 1e-8)
  # Moving the last level's cell moves every log odds ratio together.
  up <- lp
  up[1, 4] <- up[1, 4] + 1e-5
  dn <- lp
  dn[1, 4] <- dn[1, 4] - 1e-5
  slope <- (.levels_log_law(f$u, up, f$h, r) -
              .levels_log_law(f$u, dn, f$h, r)) / 2e-5
  expect_equal(slope, -sum(attr(base, "score")), tolerance = 1e-8)
})

test_that("the law and the mixture follow a permutation of the levels and a swap of the binary labels", {
  f <- .lv_fix()
  lp <- log(f$pi)
  r <- c(5, 2, 1, 2, 1, 1)
  base <- .levels_log_law(f$u, lp, f$h, r)
  q <- .levels_reported_shares(lp, f$h)
  p <- c(3, 1, 4, 2)
  expect_equal(.levels_log_law(f$u[, p], lp[, p], c(f$h[1:2], f$h[-(1:2)][p]),
                               c(r[1:2], r[-(1:2)][p])),
               base, tolerance = 1e-13)
  expect_equal(.levels_reported_shares(lp[, p], c(f$h[1:2], f$h[-(1:2)][p])),
               q[, p], tolerance = 1e-13)
  sw <- c(f$h[[1]], f$h[[1]] - f$h[[2]], f$h[-(1:2)])
  rs <- c(r[[1]], r[[1]] - r[[2]], r[-(1:2)])
  expect_equal(.levels_log_law(f$u[2:1, ], lp[2:1, ], sw, rs), base,
               tolerance = 1e-13)
  expect_equal(.levels_reported_shares(lp[2:1, ], sw), q[2:1, ],
               tolerance = 1e-13)
  # The mixture reproduces every patient margin.
  expect_equal(sum(q), 1, tolerance = 1e-14)
  expect_equal(sum(q[1, ]) * f$h[[1]], f$h[[2]], tolerance = 1e-13)
  expect_equal(colSums(q) * f$h[[1]], f$h[-(1:2)], tolerance = 1e-13)
})

test_that("the law takes structural zeros, margins at their ends and risks of zero and one without floors", {
  f <- .lv_fix()
  lp <- log(f$pi)
  # A cell of probability zero holds no patient: margins that force one
  # into it are impossible, and the cell's risk is never read.
  lz <- lp
  lz[1, 1] <- -Inf
  u <- f$u
  u[1, 1] <- NaN
  expect_error(.levels_log_law(u, lz, f$h, c(5, 2, 1, 2, 1, 1)),
               "2 by L cell risks")
  u[1, 1] <- 0.99
  h0 <- c(12, 11, 2, 4, 4, 2)
  expect_error(.levels_log_law(u, lz, h0, c(0, 0, 0, 0, 0, 0)),
               "impossible")
  # With the zero cell all of the first level is in the rest.
  out <- .levels_log_law(u, lz, f$h, c(3, 1, 2, 0, 1, 0))
  q <- .levels_reported_shares(lz, f$h)
  expect_identical(q[1, 1], 0)
  # The first level's two events are then events of the rest's risk 0.6.
  u2 <- u
  u2[1, 1] <- 0.01
  expect_identical(.levels_log_law(u2, lz, f$h, c(3, 1, 2, 0, 1, 0)), out)
  # Margins at 0 and N.
  for (a in c(0, 12)) {
    h <- c(12, a, 2, 4, 4, 2)
    expect_equal(sum(.levels_reported_shares(lp, h)[1, ]), a / 12)
    expect_true(is.finite(.levels_log_law(f$u, lp, h, c(4, a / 3, 1, 1, 1, 1))))
  }
  # Every event or no event.
  expect_true(is.finite(.levels_log_law(f$u, lp, f$h, f$h)))
  expect_true(is.finite(.levels_log_law(f$u, lp, f$h, c(0, 0, 0, 0, 0, 0))))
  # Risks of zero and one: a level of risk zero has no events, of risk one
  # no non-events.
  u <- f$u
  u[, 2] <- 0
  expect_identical(.levels_log_law(u, lp, f$h, c(3, 1, 1, 1, 1, 0)), -Inf)
  expect_true(is.finite(.levels_log_law(u, lp, f$h, c(3, 1, 1, 0, 1, 1))))
  u[, 3] <- 1
  expect_identical(.levels_log_law(u, lp, f$h, c(4, 1, 1, 0, 3, 0)), -Inf)
  expect_true(is.finite(.levels_log_law(u, lp, f$h, c(5, 2, 1, 0, 4, 0))))
  # Inconsistent margins are refused.
  expect_error(.levels_log_law(f$u, lp, c(12, 5, 2, 4, 4, 3), f$h),
               "do not add up")
})

test_that("the cell probabilities are rectangles of the latent scores", {
  z1 <- list(level = c(-Inf, 0), rest = c(0, Inf))
  # Half of a band symmetric about zero is below zero on the first score at
  # every correlation.
  for (rho in c(-0.9, -0.3, 0.5, 0.97)) {
    cp <- .levels_cell_pi(z1, list(c(-Inf, -0.8), c(-0.8, 0.8),
                                   c(0.8, Inf)), rho)
    expect_equal(unname(cp$pi[1, 2]), (2 * stats::pnorm(0.8) - 1) / 2,
                 tolerance = 1e-12)
    expect_equal(sum(cp$pi), 1, tolerance = 1e-12)
    expect_lt(cp$abs_dev, 1e-10)
  }
  # Independence: products.
  z1 <- list(level = c(0.4, Inf), rest = c(-Inf, 0.4))
  z2 <- list(c(-Inf, -1), c(-1, 0.2), c(0.2, 1.5), c(1.5, Inf))
  cp <- .levels_cell_pi(z1, z2, 0)
  band <- diff(stats::pnorm(c(-Inf, -1, 0.2, 1.5, Inf)))
  expect_equal(cp$pi, rbind(stats::pnorm(0.4, lower.tail = FALSE) * band,
                            stats::pnorm(0.4) * band),
               tolerance = 1e-13, ignore_attr = TRUE)
  # A small band far in a tail keeps its relative accuracy.
  cp <- .levels_cell_pi(list(level = c(-Inf, -3), rest = c(-3, Inf)),
                        list(c(-Inf, 4), c(4, 4.5), c(4.5, Inf)), 0.6)
  expect_lt(cp$pi[1, 2], 1e-8)
  expect_lt(cp$log_dev, 1e-9)
  # A level of probability zero has no interval: its cells are empty.
  cp <- .levels_cell_pi(list(level = c(-Inf, Inf), rest = NULL),
                        list(c(-Inf, 0), NULL, c(0, Inf)), 0.5)
  expect_identical(cp$log_pi[2, ], rep(-Inf, 3))
  expect_identical(unname(cp$log_pi[1, 2]), -Inf)
})

test_that("the levels of an ordered covariate are bands of its latent score", {
  d <- distr(qbinom, size = 3, prob = 0.4)
  ivs <- lapply(c("k == 0", "k == 1", "k >= 2"), .subgroup_interval)
  z <- .levels_bands(ivs, d, list())
  cum <- stats::qnorm(stats::pbinom(0:1, 3, 0.4))
  expect_equal(z[[1]][[2]], cum[[1]], tolerance = 1e-12)
  expect_equal(z[[2]], cum, tolerance = 1e-12)
  expect_equal(z[[3]][[1]], cum[[2]], tolerance = 1e-12)
  cp <- .levels_cell_pi(list(level = c(-Inf, 0.2), rest = c(0.2, Inf)), z,
                        0.3)
  expect_equal(colSums(cp$pi), stats::dbinom(0:2, 3, 0.4) +
                 c(0, 0, stats::dbinom(3, 3, 0.4)), tolerance = 1e-10)
})

test_that("a nominal split is refused with its reason", {
  expect_error(.levels_refuse_nominal("region", "S1 (A)"),
               "no latent score.*several log odds ratios")
})

test_that("two tables of one covariate are one refined table", {
  t1 <- data.frame(.subgroup = c("age >= 50", "age < 50"), .n = c(140, 60),
                   .r = c(50, 15))
  t2 <- data.frame(.subgroup = c("age < 65", "age >= 65"), .n = c(150, 50),
                   .r = c(45, 20))
  out <- .refine_same_covariate(list(t1, t2))
  expect_identical(out$.subgroup,
                   c("age < 50", "age >= 50 & age < 65", "age >= 65"))
  expect_identical(out$.n, c(60, 90, 50))
  expect_identical(out$.r, c(15, 30, 20))
  # The refined conditions are read back as the same bands.
  expect_false(is.character(.subgroup_interval(out$.subgroup[[2]])))
  # Row order does not matter.
  out2 <- .refine_same_covariate(list(t2[2:1, ], t1))
  expect_identical(out2[, c(".n", ".r")], out[, c(".n", ".r")])
  # Counts that do not nest.
  bad <- t2
  bad$.n <- c(55, 145)
  expect_error(.refine_same_covariate(list(t1, bad)), "leave -5 patients")
  bad <- t2
  bad$.r <- c(10, 55)
  expect_error(.refine_same_covariate(list(t1, bad)), "events")
  bad <- t2
  bad$.r <- c(45, 20)
  bad$.n <- c(80, 120)
  expect_error(.refine_same_covariate(list(t1, bad)), "non-events")
  bad <- t2
  bad$.n <- c(150, 51)
  expect_error(.refine_same_covariate(list(t1, bad)), "different totals")
  # Two tables at one cut must agree.
  t3 <- data.frame(.subgroup = c("age < 50", "age >= 50"), .n = c(61, 139),
                   .r = c(15, 50))
  expect_error(.refine_same_covariate(list(t1, t3)), "below the same cut")
  # A band of zero patients is left out.
  t4 <- data.frame(.subgroup = c("age < 50", "age >= 50 & age < 65",
                                 "age >= 65"), .n = c(60, 0, 140),
                   .r = c(15, 0, 50))
  t5 <- data.frame(.subgroup = c("age < 65", "age >= 65"), .n = c(60, 140),
                   .r = c(15, 50))
  out <- .refine_same_covariate(list(t4, t5))
  expect_identical(out$.n, c(60, 140))
  expect_identical(attr(out, "empty"), "age >= 50 & age < 65")
})

test_that("cuts that hold the same patients under the margin are one cut", {
  d <- distr(qbinom, size = 2, prob = 0.4)
  key <- .refine_latent_key("k", d, list())
  a <- data.frame(.subgroup = c("k > 0", "k == 0"), .n = c(64, 36),
                  .r = c(20, 9))
  b <- data.frame(.subgroup = c("k < 1", "k >= 1"), .n = c(36, 64),
                  .r = c(9, 20))
  c2 <- data.frame(.subgroup = c("k <= 1", "k > 1"), .n = c(84, 16),
                   .r = c(25, 4))
  out <- .refine_same_covariate(list(a, b, c2), key = key)
  expect_identical(out$.n, c(36, 48, 16))
  expect_identical(out$.r, c(9, 16, 4))
  # Equivalent cuts with different counts are refused.
  b$.n <- c(40, 60)
  b$.r <- c(10, 19)
  expect_error(.refine_same_covariate(list(a, b), key = key),
               "below the same cut")
  # Without the margin the two cuts are different cuts, and the band between
  # them, which holds no whole number, would take 4 patients.
  expect_identical(.refine_same_covariate(list(a, b), levels = TRUE)$.n,
                   c(36, 4, 60))
  # A table of levels that leaves out a level of positive probability does
  # not partition the covariate.
  g <- data.frame(.subgroup = c("k == 1", "k == 2"), .n = c(84, 16),
                  .r = c(25, 4))
  expect_error(.refine_same_covariate(list(g, c2), key = key),
               "no row holds values below 1")
  # A cut of probability zero counting patients is refused.
  e <- data.frame(.subgroup = c("k < 0", "k >= 0"), .n = c(3, 97),
                  .r = c(1, 28))
  expect_error(.refine_same_covariate(list(a, e), key = key),
               "probability zero")
})
