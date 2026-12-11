# The R reference of the count-row likelihoods (tests/parity/count-row-reference.R),
# which the layout parity gate compares the programs against, held to
# independent computations: one Bernoulli trial at a time for the exact
# likelihood, explicit patient expansion for the weighted kernels, and the
# moments of the masses for the three-piece law.

.root <- normalizePath(testthat::test_path("..", ".."), mustWork = TRUE)
.cr <- new.env()
sys.source(file.path(.root, "tests", "parity", "count-row-reference.R"),
           envir = .cr)
logs <- function(eta) {
  list(p = stats::plogis(eta, log.p = TRUE),
       q = stats::plogis(-eta, log.p = TRUE))
}
# One trial at a time on the log scale: no binomial coefficient and no
# helper shared with the reference.
trial_masses <- function(eta, c) {
  L <- logs(eta)
  out <- 0
  for (j in seq_along(c)) {
    for (t in seq_len(c[j])) {
      a <- c(out + L$q[j], -Inf)
      b <- c(-Inf, out + L$p[j])
      hi <- pmax(a, b)
      out <- ifelse(hi == -Inf, -Inf, hi + log(exp(a - hi) + exp(b - hi)))
    }
  }
  out
}
exact <- function(eta, c, r) {
  L <- logs(eta)
  .cr$exact_row(r, L$p, L$q, c)
}

test_that("the exact likelihood gives the ruled values at extreme risks", {
  eta <- stats::qlogis(c(1e-20, 1e-12, 0.01))
  c <- c(80, 90, 90)
  expect_equal(as.numeric(exact(eta, c, 131)), -1487.784498, tolerance = 1e-9)
  expect_equal(as.numeric(exact(eta, c, 260)), -6585.393366, tolerance = 1e-9)
  expect_equal(as.numeric(exact(eta, c, 131)), trial_masses(eta, c)[132],
               tolerance = 1e-12)
})

test_that("the exact likelihood agrees with one trial at a time", {
  set.seed(2026)
  worst <- 0
  for (k in seq_len(300)) {
    J <- sample(1:6, 1)
    c <- sample(0:25, J, replace = TRUE)
    if (sum(c) == 0) c[1L] <- 1
    eta <- stats::rnorm(J, 0, sample(c(1, 5, 20), 1))
    ref <- trial_masses(eta, c)
    n <- sum(c)
    for (r in unique(c(0, n, sample(0:n, min(3, n + 1))))) {
      got <- as.numeric(exact(eta, c, r))
      if (ref[r + 1] == -Inf) {
        expect_identical(got, -Inf)
      } else {
        worst <- max(worst, abs(got - ref[r + 1]) / max(1, abs(ref[r + 1])))
      }
    }
  }
  expect_lt(worst, 1e-12)
})

test_that("the exact likelihood takes its endpoints and impossible totals", {
  # Probabilities 0 and 1 with counts 3 and 2: two events for certain.
  expect_identical(as.numeric(.cr$exact_row(2, c(-Inf, 0), c(0, -Inf),
                                            c(3, 2))), 0)
  expect_identical(as.numeric(.cr$exact_row(3, c(-Inf, 0), c(0, -Inf),
                                            c(3, 2))), -Inf)
  expect_identical(as.numeric(exact(c(0, 1), c(2, 2), 5)), -Inf)
  expect_identical(as.numeric(exact(c(0, 1), c(2, 2), -1)), -Inf)
  # One stratum, and identical profiles merged into one.
  expect_equal(as.numeric(exact(0.3, 17, 6)),
               stats::dbinom(6, 17, stats::plogis(0.3), log = TRUE),
               tolerance = 1e-13)
  expect_equal(as.numeric(exact(c(0.3, 0.3, 0.3), c(5, 6, 6), 6)),
               stats::dbinom(6, 17, stats::plogis(0.3), log = TRUE),
               tolerance = 1e-13)
  # A stratum of count 0 is skipped.
  expect_identical(exact(c(0.3, 2), c(17, 0), 6), exact(0.3, 17, 6))
})

test_that("the exact likelihood works on the shorter side", {
  # r and n - r take the same work, and an imbalanced row (98, 1, 1) keeps
  # every stratum.
  set.seed(2026)
  eta <- stats::rnorm(4)
  c <- c(30, 25, 20, 15)
  expect_identical(attr(exact(eta, c, 20), "work"),
                   attr(exact(-eta, c, 70), "work"))
  expect_equal(as.numeric(exact(eta, c, 20)),
               as.numeric(exact(-eta, c, 70)), tolerance = 1e-13)
  eta <- c(-2, 1, 3)
  expect_equal(as.numeric(exact(eta, c(98, 1, 1), 15)),
               trial_masses(eta, c(98, 1, 1))[16], tolerance = 1e-12)
})

test_that("the gradient of the exact likelihood is E[R_j | R = r] - c_j p_j", {
  set.seed(2026)
  for (k in seq_len(20)) {
    J <- sample(2:4, 1)
    c <- sample(1:12, J, replace = TRUE)
    eta <- stats::rnorm(J, 0, 2)
    r <- sample(0:sum(c), 1)
    total <- as.numeric(exact(eta, c, r))
    for (j in seq_len(J)) {
      i <- seq(0, c[j])
      rest <- trial_masses(eta[-j], c[-j])
      ok <- r - i >= 0 & r - i <= sum(c[-j])
      lb <- stats::dbinom(i, c[j], stats::plogis(eta[j]), log = TRUE)
      expected <- sum(i[ok] * exp(lb[ok] + rest[r - i[ok] + 1] - total)) -
        c[j] * stats::plogis(eta[j])
      h <- 1e-6
      up <- replace(eta, j, eta[j] + h)
      down <- replace(eta, j, eta[j] - h)
      fd <- (as.numeric(exact(up, c, r)) - as.numeric(exact(down, c, r))) /
        (2 * h)
      expect_equal(fd, expected, tolerance = 1e-6, label = paste(k, j))
    }
  }
})

test_that("the three-piece law has the row's mass, mean and variance", {
  set.seed(2026)
  worst <- c(mass = 0, mean = 0, var = 0)
  for (k in seq_len(400)) {
    n <- sample(c(1:20, 50, 200), 1)
    N <- sample(1:12, 1)
    w <- stats::runif(N)
    w <- w / sum(w)
    eta <- stats::rnorm(N, stats::rnorm(1), stats::runif(1, 0, 3))
    L <- logs(eta)
    mo <- .cr$row_moments(n, L$p, L$q, log(w))
    law <- with(mo, .cr$three_piece_masses(n, lu, l1u, d0, g, k, h, hb))
    if (law$deficit > 0) next
    m <- exp(law$log_mass)
    x <- seq(0, n)
    # The law is built on the smaller tail, whose mean is n exp(lu).
    mu <- n * exp(mo$lu)
    worst <- pmax(worst, c(abs(sum(m) - 1), abs(sum(x * m) - mu) / n,
                           abs(sum((x - mu)^2 * m) - mo$V) / max(1, mo$V)))
  }
  expect_lt(worst[["mass"]], 1e-11)
  expect_lt(worst[["mean"]], 1e-11)
  expect_lt(worst[["var"]], 1e-9)
})

test_that("the three-piece law is exact where its moments fix the law", {
  # Ten patients at .1 and ten at .9: the published worked row.
  eta <- stats::qlogis(rep(c(0.1, 0.9), each = 10))
  L <- logs(eta)
  w <- rep(-log(20), 20)
  expect_equal(exp(.cr$moments_row(7, 20, L$p, L$q, w)), 0.024633,
               tolerance = 1e-4)
  expect_equal(exp(.cr$moments_row(7, 20, L$p, L$q, w)),
               exp(trial_masses(c(stats::qlogis(0.1), stats::qlogis(0.9)),
                                c(10, 10))[8]), tolerance = 1e-10)
  # Equal risks give the binomial, and one patient the Bernoulli at the mean.
  L <- logs(rep(0.4, 3))
  expect_equal(.cr$moments_row(4, 9, L$p, L$q, rep(-log(3), 3)),
               stats::dbinom(4, 9, stats::plogis(0.4), log = TRUE),
               tolerance = 1e-13)
  L <- logs(c(-1, 2))
  expect_equal(.cr$moments_row(1, 1, L$p, L$q, log(c(0.25, 0.75))),
               log(0.25 * stats::plogis(-1) + 0.75 * stats::plogis(2)),
               tolerance = 1e-13)
})

test_that("the three-piece law is symmetric and ignores how a point is split", {
  set.seed(2026)
  eta <- stats::rnorm(5, -1, 1.5)
  w <- stats::runif(5)
  w <- w / sum(w)
  L <- logs(eta)
  one <- vapply(0:30, function(r) .cr$moments_row(r, 30, L$p, L$q, log(w)),
                numeric(1))
  # Events and non-events exchange.
  mirror <- vapply(0:30, function(r) .cr$moments_row(r, 30, L$q, L$p, log(w)),
                   numeric(1))
  expect_equal(one, rev(mirror), tolerance = 1e-12)
  # The first point split into two copies of half its weight.
  L2 <- logs(c(eta[1L], eta))
  w2 <- c(w[1L] / 2, w[1L] / 2, w[-1L])
  split <- vapply(0:30, function(r) {
    .cr$moments_row(r, 30, L2$p, L2$q, log(w2))
  }, numeric(1))
  expect_equal(one, split, tolerance = 1e-12)
})

test_that("the three-piece law is mirrored once when both means round high", {
  # Eight patients at -0.5 and 0.5 on the logit scale: n u and n (1 - u)
  # are each 4 in exact arithmetic, and as computed both can exceed n / 2.
  L <- logs(c(-0.5, 0.5))
  lw <- rep(-log(2), 2)
  expect_true(8 * exp(.cr$log_wmean_exp(L$p, lw)) > 4 &&
                8 * exp(.cr$log_wmean_exp(L$q, lw)) > 4)
  law <- vapply(0:8, function(r) .cr$moments_row(r, 8, L$p, L$q, lw),
                numeric(1))
  expect_equal(sum(exp(law)), 1, tolerance = 1e-12)
  expect_equal(law, rev(law), tolerance = 1e-12)
})

test_that("two patients read the exact law out to risks of 1e-20", {
  # Two moments fix the law of two patients, whose risks go to 1e-20 at a
  # logit of 46.5; beyond 36.7 one minus the risk rounds to one, so the
  # mean's whole part must not be read from the rounded sum.
  grid <- seq(-46.5, 46.5, by = 1.5)
  lae <- function(a, b) max(a, b) + log1p(exp(-abs(a - b)))
  worst <- 0
  for (a in grid) {
    for (b in grid[grid >= a]) {
      L <- logs(c(a, b))
      want <- c(L$q[1] + L$q[2], lae(L$p[1] + L$q[2], L$q[1] + L$p[2]),
                L$p[1] + L$p[2])
      got <- vapply(0:2, function(r) {
        .cr$moments_row(r, 2, L$p, L$q, rep(-log(2), 2), c(1, 1))
      }, numeric(1))
      worst <- max(worst, abs(got - want))
    }
  }
  expect_lt(worst, 1e-10)
  # Rows of the kind that lost their tail: no events at logits 40 and 80,
  # two at -20 and -40, one at -800 and -801.
  for (row in list(list(c(40, 80), 0), list(c(-20, -40), 2),
                   list(c(-800, -801), 1))) {
    L <- logs(row[[1]])
    want <- c(L$q[1] + L$q[2], lae(L$p[1] + L$q[2], L$q[1] + L$p[2]),
              L$p[1] + L$p[2])[row[[2]] + 1L]
    got <- .cr$moments_row(row[[2]], 2, L$p, L$q, rep(-log(2), 2), c(1, 1))
    expect_equal(got, want, tolerance = 1e-12)
    expect_true(is.finite(got))
  }
  # An expected count that is whole: risks summing to one.
  L <- logs(c(-0.75, 0.75))
  expect_equal(.cr$moments_row(1, 2, L$p, L$q, rep(-log(2), 2), c(1, 1)),
               lae(L$p[1] + L$q[2], L$q[1] + L$p[2]), tolerance = 1e-13)
})

test_that("the three-piece law at its floor is k + Bernoulli(h)", {
  # Points at 0 and 1 with weights .3 and .7 in a row of 5: the mean 3.5 has
  # no spread left, so the law is 3 + Bernoulli(.5).
  law <- .cr$moments_row(3, 5, c(-Inf, 0), c(0, -Inf), log(c(0.3, 0.7)))
  expect_equal(exp(law), 0.5, tolerance = 1e-13)
  expect_identical(.cr$moments_row(2, 5, c(-Inf, 0), c(0, -Inf),
                                   log(c(0.3, 0.7))), -Inf)
})

test_that("weighted kernels equal the unweighted ones on the expanded row", {
  set.seed(2026)
  for (k in seq_len(50)) {
    J <- sample(2:5, 1)
    c <- sample(1:8, J, replace = TRUE)
    n <- sum(c)
    eta <- stats::rnorm(J, -0.5, 1.5)
    L <- logs(eta)
    big <- logs(rep(eta, c))
    r <- sample(0:n, 1)
    lw <- log(c) - log(n)
    expect_equal(.cr$binomial_row_weighted(r, n, L$p, L$q, lw),
                 lchoose(n, r) + r * .cr$log_wmean_exp(big$p, rep(-log(n), n)) +
                   (n - r) * .cr$log_wmean_exp(big$q, rep(-log(n), n)),
                 tolerance = 1e-12)
    # The two-parameter binomial on n points of weight 1 / n each.
    expect_equal(.cr$binomial2_row_weighted(r, n, L$p, L$q, c),
                 .cr$binomial2_row_weighted(r, n, big$p, big$q, rep(1, n)),
                 tolerance = 1e-10)
    # The moment likelihood likewise.
    expect_equal(.cr$moments_row(r, n, L$p, L$q, lw),
                 .cr$moments_row(r, n, big$p, big$q, rep(-log(n), n)),
                 tolerance = 1e-10)
  }
})

test_that("the weighted two-parameter binomial takes its cases from counts", {
  # Every stratum at an endpoint: the count is the count of sure events.
  expect_identical(.cr$binomial2_row_weighted(2, 5, c(-Inf, 0), c(0, -Inf),
                                              c(3, 2)), 0)
  expect_identical(.cr$binomial2_row_weighted(3, 5, c(-Inf, 0), c(0, -Inf),
                                              c(3, 2)), -Inf)
  # A point of count 0 is padding and changes nothing.
  L <- logs(c(-1, 1, 1))
  expect_identical(.cr$binomial2_row_weighted(4, 10, L$p, L$q, c(6, 4, 0)),
                   .cr$binomial2_row_weighted(4, 10, L$p[1:2], L$q[1:2],
                                              c(6, 4)))
})
