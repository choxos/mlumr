# The R law of two binary subgroup tables of one cohort (the mirror the
# Stan program is held to), against an independent oracle: every 2 by 2 table of counts with the reported patient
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
    law <- mlumr:::.joint_log_law(u, log_pi, h, c(R, ra, rb))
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

test_that("the law matches the enumeration of every table of counts", {
  withr::local_seed(2026)
  worst <- 0
  pis <- list(c(0.16, 0.04, 0.64, 0.16), c(0.25, 0.25, 0.25, 0.25),
              c(0.49, 0.01, 0.01, 0.49), c(1e-6, 0.3, 0.2, 0.5 - 1e-6),
              c(0, 0.4, 0.3, 0.3))
  us <- list(c(0.3, 0.2, 0.5, 0.1), c(0, 0.4, 1, 0.2), c(1, 1, 0, 0),
             c(0.999, 1e-4, 0.5, 0.5))
  for (N in c(1, 2, 3, 5)) {
    for (a in 0:N) for (b in 0:N) {
      for (pi in pis) {
        # A cell of probability zero holds no patient: margins that force
        # patients into it are impossible.
        if (pi[[1]] == 0 && a + b > N) next
        for (u in us) worst <- max(worst, .jw_compare(u, pi, c(N, a, b)))
      }
    }
  }
  # A larger cohort with random risks and margins at both ends.
  for (h in list(c(9, 4, 6), c(9, 0, 9), c(8, 8, 3))) {
    worst <- max(worst, .jw_compare(stats::runif(4), pis[[1]], h))
  }
  expect_lt(worst, 1e-12)
})
