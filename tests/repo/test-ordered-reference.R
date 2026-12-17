# The ordered likelihood of R/ordered.R held to the multiple precision
# reference in tests/parity/ordered-reference.R, component by component: the
# log probability of an interval and its first and second derivatives in
# (x, d), the open ends, groups with their gradients in eta and the gaps,
# rows and log category masses. Each bound is the one stated for that link
# and region; there is no common slack.

skip_if_not_installed("Rmpfr")
.root <- normalizePath(testthat::test_path("..", ".."), mustWork = TRUE)
.ref <- new.env()
sys.source(file.path(.root, "tests", "parity", "ordered-reference.R"),
           envir = .ref)
.ns <- asNamespace("mlumr")
links <- c("logit", "probit", "cloglog")
# Error relative to max(|reference|, 1), and relative to |reference|.
scaled <- function(a, b) max(abs(a - b) / pmax(abs(b), 1))
relative <- function(a, b) max(abs(a - b) / abs(b))

regions <- function(link) {
  set.seed(2026)
  far_x <- switch(link,
    logit = stats::runif(60, -40, 40),
    probit = stats::runif(60, -40, 40),
    cloglog = c(stats::runif(40, -750, 30), stats::runif(20, 690, 720))
  )
  list(
    narrow = list(x = stats::runif(60, -8, 8), d = 10^stats::runif(60, -12, -3)),
    moderate = list(x = stats::runif(60, -8, 8), d = 10^stats::runif(60, -3, 1)),
    far = list(x = far_x, d = 10^stats::runif(60, -12, 1)),
    # Both sides of the probit switches: the narrow series at
    # d (1 + |m|) = 0.2, the tail form at x = -5, the reflection at m = 0.
    seams = list(x = c(-5 + c(-1e-9, 1e-9), 0.1 + c(-1e-9, 1e-9),
                       (-1.3 + 0.2 / 2.3 / 2) + c(-1e-12, 1e-12),
                       c(-3.9, -2.1) * sqrt(2) + 5e-7),
                 d = c(1, 1, 0.2, 0.2, 0.2 / 2.3, 0.2 / 2.3, 1e-6, 1e-6))
  )
}

# Bounds per link and region: log p relative to |log p|, the first
# derivatives relative to max(|value|, 1) (dL/dd relative to itself), and the
# second derivatives relative to max(|value|, 1). Each is a few times the
# worst error measured on 300 points per region. The cloglog far region
# (predictors to 720) is bounded by the rounding of y = x - d in doubles:
# exp(y) then carries a relative error up to |y| 1.1e-16, 8e-14 at 709.
bounds <- function(link, region) {
  switch(link,
    logit = c(logp = 1e-15, grad = 1e-15, hess = 2e-14),
    probit = if (region == "narrow") {
      c(logp = 1e-15, grad = 1e-15, hess = 1e-15)
    } else {
      c(logp = 5e-15, grad = 1e-13, hess = 3e-11)
    },
    cloglog = if (region == "far") {
      c(logp = 1e-13, grad = 1e-13, hess = 1e-13)
    } else {
      c(logp = 2e-15, grad = 2e-14, hess = 1e-13)
    }
  )
}

test_that("interval log probabilities and derivatives match the reference", {
  for (link in links) {
    for (rg in names(regions(link))) {
      r <- regions(link)[[rg]]
      ref <- .ref$ref_interval(r$x, r$d, link)
      got <- .ns$.ordered_interval_derivatives(r$x, r$d, link)
      ok <- is.finite(ref[, "logp"])
      info <- paste(link, rg)
      expect_identical(is.finite(got$logp), ok, info = info)
      b <- bounds(link, rg)
      expect_lt(relative(got$logp[ok], ref[ok, "logp"]), b[["logp"]],
                label = paste(info, "log p"))
      expect_lt(scaled(got$gx[ok], ref[ok, "gx"]), b[["grad"]],
                label = paste(info, "dL/dx"))
      expect_lt(relative(got$gd[ok], ref[ok, "gd"]), b[["grad"]],
                label = paste(info, "dL/dd"))
      for (h in c("hxx", "hxd", "hdd")) {
        fin <- ok & is.finite(ref[, h])
        expect_lt(scaled(got[[h]][fin], ref[fin, h]), b[["hess"]],
                  label = paste(info, h))
      }
    }
  }
})

test_that("open ends match the reference", {
  set.seed(2026)
  for (link in links) {
    z <- if (link == "cloglog") {
      c(stats::runif(40, -750, 30), stats::runif(10, 690, 712))
    } else {
      stats::runif(50, -40, 40)
    }
    for (upper in c(TRUE, FALSE)) {
      ref <- .ref$ref_open(z, link, upper)
      got <- .ns$.ordered_open_derivatives(z, link, upper)
      ok <- is.finite(ref[, "logp"]) & ref[, "logp"] != 0
      fin <- is.finite(ref[, "g"])
      info <- paste(link, if (upper) "upper" else "lower")
      expect_lt(relative(got$logp[ok], ref[ok, "logp"]), 1e-14, label = info)
      expect_lt(scaled(got$g[fin], ref[fin, "g"]), 1e-14, label = info)
      expect_lt(scaled(got$h[fin], ref[fin, "h"]), 2e-13, label = info)
      # A gradient is finite wherever the reference's is.
      expect_true(all(is.finite(got$g[fin])), label = info)
    }
  }
})

test_that("groups, rows and masses match the reference", {
  set.seed(2026)
  for (link in links) {
    for (case in 1:4) {
      n_cat <- 5L
      eta <- stats::rnorm(12, 0, c(1, 4, 15, 30)[case])
      w <- stats::runif(12)
      w[4] <- 0
      gap <- 10^stats::runif(3, c(-12, -3, -1, 0)[case], 0.5)
      for (counts in list(c(4, NA, 0, 7, NA), c(3, 5, NA, NA, 2),
                          c(1, 2, 3, 4, 5))) {
        ref <- .ref$ref_row(counts, eta, gap, link, weights = w)
        got <- .ns$.ordered_row_loglik(counts, eta, gap, link, w)
        expect_lt(abs(got - ref$loglik) / max(abs(ref$loglik), 1), 1e-13,
                  label = paste(link, case))
      }
      lm <- .ns$.ordered_log_category_mass(eta, gap, link, w)
      expect_lt(scaled(lm$log_mass, .ref$ref_log_mass(eta, gap, link, w)),
                1e-13, label = paste(link, case, "masses"))
    }
  }
})

test_that("every contiguous group of up to five categories matches the reference", {
  set.seed(2026)
  for (link in links) {
    for (n_cat in 2:5) {
      gap <- 10^stats::runif(n_cat - 2L, -6, 0.5)
      eta <- stats::rnorm(4, 0, 6)
      for (lo in 0:(n_cat - 1L)) {
        for (hi in (lo + 1L):n_cat) {
          ref <- .ref$ref_group(eta, rep(lo, 4), rep(hi, 4), gap, link)
          got <- .ns$.ordered_group_log_prob(eta, lo, hi, gap, link)
          # Relative to max(|log p|, 1): a log probability near 0 inherits
          # the rounding of eta - c in doubles, which the reference does not.
          expect_lt(scaled(got, ref[, "logp"]), 1e-13,
                    label = paste(link, n_cat, lo, hi))
        }
      }
    }
  }
})

test_that("the gap prior matches the change of variables written out", {
  set.seed(2026)
  for (link in links) {
    for (n_cat in 3:8) {
      gap <- 10^stats::runif(n_cat - 2L, -3, 0.7)
      expect_equal(.ns$.ordered_dirichlet_gap_logdens(gap, link),
                   .ref$ref_dirichlet_gap_logdens(gap, link),
                   tolerance = 1e-12, label = paste(link, n_cat))
    }
  }
})
