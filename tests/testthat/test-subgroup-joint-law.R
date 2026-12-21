# The R law of two binary subgroup tables of one cohort, against an
# independent oracle: every 2 by 2 table of counts with the reported patient
# margins, its multinomial probability, and binomial events in each cell,
# summed directly.

# P(r | h) for every event margin r = (R, r_a, r_b), by enumeration.
.jw_oracle <- function(u, pi, h) {
  N <- h[[1]]
  a <- h[[2]]
  b <- h[[3]]
  out <- array(0, c(N + 1, a + 1, b + 1))
  js <- max(0, a + b - N):min(a, b)
  w <- vapply(js, function(j) {
    x <- c(j, a - j, b - j, N - a - b + j)
    if (any(x > 0 & pi == 0)) return(0)
    exp(lfactorial(N) - sum(lfactorial(x)) + sum(ifelse(x == 0, 0,
                                                        x * log(pi))))
  }, numeric(1))
  w <- w / sum(w)
  for (i in seq_along(js)) {
    j <- js[[i]]
    x <- c(j, a - j, b - j, N - a - b + j)
    if (w[[i]] == 0) next
    grid <- as.matrix(expand.grid(lapply(x, function(n) 0:n)))
    p <- w[[i]] * apply(grid, 1, function(rc) prod(stats::dbinom(rc, x, u)))
    idx <- cbind(rowSums(grid), grid[, 1] + grid[, 2], grid[, 1] + grid[, 3])
    for (m in seq_len(nrow(grid))) {
      out[idx[m, 1] + 1, idx[m, 2] + 1, idx[m, 3] + 1] <-
        out[idx[m, 1] + 1, idx[m, 2] + 1, idx[m, 3] + 1] + p[[m]]
    }
  }
  out
}

.jw_compare <- function(u, pi, h) {
  ref <- .jw_oracle(u, pi, h)
  log_pi <- log(pi)
  worst <- 0
  for (R in 0:h[[1]]) for (ra in 0:h[[2]]) for (rb in 0:h[[3]]) {
    law <- .joint_log_law(u, log_pi, h, c(R, ra, rb))
    p <- ref[R + 1, ra + 1, rb + 1]
    if (p == 0) {
      if (law != -Inf) worst <- Inf
    } else {
      worst <- max(worst, abs(law - log(p)))
    }
  }
  # The law is a distribution over the event margins.
  expect_lt(abs(sum(ref) - 1), 1e-12)
  worst
}

test_that("the law matches the enumeration of small cohorts", {
  withr::local_seed(2026)
  worst <- 0
  pis <- list(c(0.16, 0.04, 0.64, 0.16), c(0.25, 0.25, 0.25, 0.25),
              c(0.49, 0.01, 0.01, 0.49), c(1e-6, 0.3, 0.2, 0.5 - 1e-6),
              c(0, 0.4, 0.3, 0.3))
  us <- list(c(0.3, 0.2, 0.5, 0.1), c(0, 0.4, 1, 0.2), c(1, 1, 0, 0),
             c(0.999, 1e-4, 0.5, 0.5))
  for (N in c(1, 2, 3)) {
    for (a in 0:N) for (b in 0:N) {
      for (pi in pis) {
        # A cell of probability zero holds no patient: margins that force
        # patients into it are impossible.
        if (pi[[1]] == 0 && a + b > N) next
        for (u in us) worst <- max(worst, .jw_compare(u, pi, c(N, a, b)))
      }
    }
  }
  # The larger cohorts are enumerated in tests/repo.
  expect_lt(worst, 1e-12)
})

test_that("Z is one sum and the law moves with the log odds ratio only", {
  # The single sum against the double sum over the free counts.
  logw <- log(c(0.2, 0.1, 0.3, 0.4))
  direct <- function(t, a, b) {
    tot <- 0
    for (x11 in 0:t) for (x10 in 0:(t - x11)) for (x01 in 0:(t - x11 - x10)) {
      x <- c(x11, x10, x01, t - x11 - x10 - x01)
      if (x11 + x10 != a || x11 + x01 != b) next
      tot <- tot + exp(sum(x * logw) - sum(lfactorial(x)))
    }
    log(tot)
  }
  for (m in list(c(7, 3, 4), c(6, 0, 6), c(5, 5, 0), c(12, 6, 6))) {
    expect_lt(abs(.joint_log_z(logw, m[[1]], m[[2]], m[[3]]) -
                    direct(m[[1]], m[[2]], m[[3]])), 1e-13)
  }
  expect_identical(.joint_log_z(logw, 3, 3, 4), -Inf)
  # Row and column factors of the cell probabilities leave the law alone.
  u <- c(0.35, 0.2, 0.15, 0.4)
  pi <- c(0.16, 0.04, 0.64, 0.16)
  h <- c(600, 300, 300)
  r <- c(150, 70, 90)
  base <- .joint_log_law(u, log(pi), h, r)
  scaled <- log(pi) + log(c(2, 2, 0.3, 0.3)) + log(c(5, 0.1, 5, 0.1))
  expect_lt(abs(.joint_log_law(u, scaled, h, r) - base), 1e-10)
  # Its derivative in the log odds ratio, against a central difference.
  d <- 1e-5
  at <- function(e) .joint_log_law(u, log(pi) + c(e, 0, 0, 0), h, r)
  fd <- (at(d) - at(-d)) / (2 * d)
  score <- attr(.joint_log_law(u, log(pi), h, r, score = TRUE), "score")
  expect_lt(abs(score - fd), 1e-6)
  expect_gt(abs(score), 1e-3)
})

test_that("the law reads the cells of a joint arm's data", {
  rows <- data.frame(
    trt = "B", sub = c(NA, "x1 < 0", "x1 >= 0", "x2 == 0", "x2 == 1"),
    n = c(200, 100, 100, 120, 80), r = c(60, 20, 40, 30, 30),
    x1_mean = c(0, NA, NA, NA, NA), x1_sd = c(1, NA, NA, NA, NA),
    x2_mean = c(0.4, NA, NA, NA, NA)
  )
  agd <- set_agd(rows, "trt", outcome_n = "n", outcome_r = "r",
                 cov_means = c("x1_mean", "x2_mean"),
                 cov_sds = c("x1_sd", NA), subgroup = "sub",
                 subgroup_method = "joint")
  withr::local_seed(2026)
  ipd <- set_ipd(data.frame(trt = "A", y = stats::rbinom(100, 1, 0.4),
                            x1 = stats::rnorm(100),
                            x2 = stats::rbinom(100, 1, 0.5)),
                 "trt", "y", c("x1", "x2"))
  dat <- suppressWarnings(add_integration(
    combine_data(ipd, agd), n_int = 64L, verbose = FALSE,
    x1 = distr(stats::qnorm, mean = x1_mean, sd = x1_sd),
    x2 = distr(qbern, prob = x2_mean)
  ))
  k <- .joint_rows(dat$agd$data)
  d <- dat$agd$data[k, ]
  co <- list(N = d$.n, a = d$.joint_a, b = d$.joint_b, R = d$.r,
             r_a = d$.joint_ra, r_b = d$.joint_rb)
  expect_identical(unlist(co[c("N", "a", "b", "R", "r_a", "r_b")],
                          use.names = FALSE), c(200, 100, 80, 60, 40, 30))
  cells <- dat$joint_cells[[as.character(k)]]
  # Cell risks of a logistic model at the cells' mean profiles.
  X <- apply(cells$X, c(1, 3), mean)
  u <- stats::plogis(-1 + 0.8 * X[, "x1"] - 0.6 * X[, "x2"])
  law <- .joint_log_law(u, cells$log_pi, c(co$N, co$a, co$b),
                        c(co$R, co$r_a, co$r_b))
  expect_true(is.finite(law) && law < 0)
  score <- attr(.joint_log_law(u, cells$log_pi, c(co$N, co$a, co$b),
                               c(co$R, co$r_a, co$r_b), score = TRUE),
                "score")
  expect_true(is.finite(score))
})
