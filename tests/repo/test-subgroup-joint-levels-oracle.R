# The R law of a binary split against a split of several levels, against an
# independent oracle: every 2 by L table of counts with the reported patient
# margins, its multinomial probability, and binomial events in each cell,
# summed directly. No convolution and no recursion.

# P(r | h) for every event margin, by enumeration. The result is keyed by
# the events in the binary level and in each level, "ra r_1 ... r_L".
.jl_oracle <- function(u, pi, h) {
  N <- h[[1]]
  a <- h[[2]]
  b <- h[-(1:2)]
  L <- length(b)
  first <- as.matrix(expand.grid(lapply(b, function(x) 0:x)))
  first <- first[rowSums(first) == a, , drop = FALSE]
  w <- apply(first, 1, function(k) {
    x <- rbind(k, b - k)
    if (any(x > 0 & pi == 0)) return(0)
    exp(lfactorial(N) - sum(lfactorial(x)) +
          sum(ifelse(x == 0, 0, x * log(pi))))
  })
  w <- w / sum(w)
  out <- list()
  for (i in seq_len(nrow(first))) {
    if (w[[i]] == 0) next
    x <- rbind(first[i, ], b - first[i, ])
    grid <- as.matrix(expand.grid(lapply(as.vector(x), function(n) 0:n)))
    p <- w[[i]] * apply(grid, 1, function(e) {
      prod(stats::dbinom(e, as.vector(x), as.vector(u)))
    })
    for (m in seq_len(nrow(grid))) {
      e <- matrix(grid[m, ], 2)
      key <- paste(c(sum(e[1, ]), colSums(e)), collapse = " ")
      out[[key]] <- (if (is.null(out[[key]])) 0 else out[[key]]) + p[[m]]
    }
  }
  out
}

.jl_compare <- function(u, pi, h) {
  ref <- .jl_oracle(u, pi, h)
  # The enumeration is a distribution over the event margins.
  worst <- abs(sum(unlist(ref)) - 1)
  b <- h[-(1:2)]
  grid <- as.matrix(expand.grid(lapply(c(h[[2]], b), function(x) 0:x)))
  for (i in seq_len(nrow(grid))) {
    ra <- grid[i, 1]
    rb <- grid[i, -1]
    if (ra > sum(rb)) next
    law <- mlumr:::.levels_log_law(u, log(pi), h, c(sum(rb), ra, rb))
    p <- ref[[paste(c(ra, rb), collapse = " ")]]
    if (is.null(p) || p == 0) {
      if (law != -Inf) worst <- Inf
    } else {
      worst <- max(worst, abs(law - log(p)))
    }
  }
  worst
}

.jl_cases <- function(L) {
  withr::local_seed(2026 + L)
  pis <- list(matrix(stats::runif(2 * L), 2), matrix(1, 2, L),
              matrix(c(rep(c(0.49, 0.01), L - 1), 0.01, 0.49), 2))
  # A structural zero and a cell near zero.
  z <- matrix(stats::runif(2 * L), 2)
  z[1, 1] <- 0
  z[2, L] <- 1e-7
  pis[[4]] <- z
  us <- list(matrix(stats::runif(2 * L), 2),
             matrix(c(0, 1, rep(c(0.3, 0.7), L - 1)), 2),
             matrix(c(1, 1, 0, 0, rep(0.999, 2 * (L - 2))), 2),
             matrix(c(1e-4, 0.5), 2, L))
  list(pis = lapply(pis, function(p) p / sum(p)), us = us)
}

test_that("the law matches the enumeration of every table of counts", {
  sizes <- list(`2` = 0:5, `3` = 0:4, `4` = 0:3, `5` = 0:2)
  worst <- 0
  for (L in 2:5) {
    cs <- .jl_cases(L)
    for (N in c(1, 2, 3)) {
      cols <- as.matrix(expand.grid(rep(list(sizes[[as.character(L)]]), L)))
      cols <- cols[rowSums(cols) == N, , drop = FALSE]
      # At most five placements of the patients in the levels, spread
      # over all of them.
      cols <- cols[unique(round(seq(1, nrow(cols), length.out = 5))), ,
                   drop = FALSE]
      for (ci in seq_len(nrow(cols))) for (a in 0:N) {
        h <- c(N, a, cols[ci, ])
        for (pi in cs$pis) {
          # Margins that force a patient into the structural zero.
          if (pi[1, 1] == 0 && h[[3]] > N - a) next
          for (u in cs$us) worst <- max(worst, .jl_compare(u, pi, h))
        }
      }
    }
    # A larger cohort, margins at both ends.
    b <- list(c(4, 2), c(2, 2, 2), c(2, 2, 1, 1), c(2, 1, 1, 1, 1))[[L - 1]]
    for (a in c(0, 3, 6)) {
      for (pi in cs$pis[1:3]) {
        worst <- max(worst, .jl_compare(cs$us[[1]], pi, c(6, a, b)))
      }
    }
  }
  expect_lt(worst, 1e-12)
})

test_that("at two levels the law agrees with the law of two binary splits", {
  withr::local_seed(2026)
  worst <- 0
  for (rep in 1:200) {
    N <- sample(1:40, 1)
    a <- sample(0:N, 1)
    b <- sample(0:N, 1)
    pi <- stats::runif(4)
    pi <- pi / sum(pi)
    u <- stats::runif(4)
    R <- sample(0:N, 1)
    ra <- sample(0:min(R, a), 1)
    rb <- sample(0:min(R, b), 1)
    two <- mlumr:::.joint_log_law(u, log(pi), c(N, a, b), c(R, ra, rb))
    lev <- mlumr:::.levels_log_law(matrix(u, 2, byrow = TRUE),
                                   matrix(log(pi), 2, byrow = TRUE),
                                   c(N, a, b, N - b), c(R, ra, rb, R - rb))
    if (two == -Inf || lev == -Inf) {
      expect_identical(lev, two)
    } else {
      worst <- max(worst, abs(two - lev) / max(1, abs(two)))
    }
  }
  # A different order of summation: equal to a few units of rounding.
  expect_lt(worst, 1e-13)
})
