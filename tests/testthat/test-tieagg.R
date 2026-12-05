# Contract tests for the tie-aggregation helpers in R/tieagg.R (no Stan): the
# row key, the collapse and its exactness against a pure-R likelihood, the
# metadata invariants the restore enforces, the canonical expanded names, the
# representation states, and the diagnostics view on a synthetic fit object.
# The fit path and the compiled models are covered by test-tieagg-fit.R, the
# native log density by tests/parity/reuse-parity-gate.R.

# ---- helpers -----------------------------------------------------------------

# A synthetic parametric survival stan_data with a controllable tie pattern.
# `rows` holds (arm, time, status) and optionally start and delay; duplicate
# rows are the intended ties.
make_sd <- function(rows, extra = list()) {
  n <- nrow(rows)
  sd <- list(
    n_agd = n,
    n_agd_rows = max(rows$arm),
    agd_arm = as.integer(rows$arm),
    agd_time = as.numeric(rows$time),
    agd_start_time = as.numeric(rows$start %||% rep(0, n)),
    agd_delay_time = as.numeric(rows$delay %||% rep(0, n)),
    agd_status = as.integer(rows$status),
    n_int = 3L,
    cov_center = c(0.1, -0.2)
  )
  c(sd, extra)
}
`%||%` <- function(a, b) if (is.null(a)) b else a
# Values only: names and the representation-state attribute dropped.
plain <- function(x) {
  attr(x, "tieagg_state") <- NULL
  unname(x)
}

# Exponential proportional-hazards log-likelihood with a log link: hazard
# exp(eta), cumulative hazard exp(eta) * t. Status 1 = event, 0 = right
# censored; start and delay are zero in these fixtures.
row_ll <- function(time, status, eta) {
  if (status == 1L) eta - exp(eta) * time else -exp(eta) * time
}
# Per-row AgD term: log mean over the arm's integration grid.
agd_row_loglik <- function(sd, eta_grid) {
  vapply(seq_len(sd$n_agd), function(j) {
    lm <- vapply(eta_grid[[sd$agd_arm[j]]], function(e) {
      row_ll(sd$agd_time[j], sd$agd_status[j], e)
    }, numeric(1))
    log(sum(exp(lm))) - log(length(lm))
  }, numeric(1))
}
eta_grid <- function(n_arms, n_int = 3L) {
  lapply(seq_len(n_arms), function(a) (a - 1) * 0.10 + seq_len(n_int) * 0.05)
}

tied_rows <- data.frame(
  arm    = c(1L, 1L, 1L, 2L, 2L, 1L, 2L, 1L),
  time   = c(5, 5, 5, 8, 8, 3, 5, 8),
  status = c(1L, 1L, 1L, 0L, 0L, 1L, 1L, 0L)
)
# Keys: (1,5,1) x3 -> rows 1,2,3; (2,8,0) x2 -> rows 4,5; (1,3,1) row 6;
# (2,5,1) row 7 (same time as rows 1..3, other arm); (1,8,0) row 8 (same
# time and status as rows 4,5, other arm). U = 5, N = 8.

# ---- collapse ----------------------------------------------------------------

test_that("the collapse keeps first occurrences, counts, and a map that restores", {
  sd <- make_sd(tied_rows)
  coll <- .tieagg_collapse_survival(sd)
  expect_identical(coll$n_agd, 5L)
  expect_identical(coll$agd_count, c(3L, 2L, 1L, 1L, 1L))
  map <- attr(coll, "tieagg_map")
  expect_identical(map, c(1L, 1L, 1L, 2L, 2L, 3L, 4L, 5L))
  expect_identical(attr(coll, "tieagg_original_arm"), sd$agd_arm)
  expect_identical(attr(coll, "tieagg_n_original"), 8L)
  expect_identical(attr(coll, "tieagg_state"), "compact")
  expect_identical(attr(coll, "tieagg_version"), .tieagg_version)
  for (f in c("agd_time", "agd_start_time", "agd_delay_time", "agd_status",
              "agd_arm")) {
    expect_identical(coll[[f]][map], sd[[f]], info = f)
  }
  # Everything that is not a per-row array is untouched.
  expect_identical(coll$cov_center, sd$cov_center)
  expect_identical(coll$n_int, sd$n_int)
  expect_identical(coll$n_agd_rows, sd$n_agd_rows)
})

test_that("the weighted joint equals the unweighted joint", {
  sd <- make_sd(tied_rows)
  coll <- .tieagg_collapse_survival(sd)
  g <- eta_grid(2L)
  full <- agd_row_loglik(sd, g)
  unique_ll <- agd_row_loglik(coll, g)
  # The retained-row values are the original values, bitwise.
  expect_identical(unique_ll, full[match(seq_len(coll$n_agd), attr(coll, "tieagg_map"))])
  # The weighted sum equals the plain sum algebraically; in floating point
  # the two associate differently, which is why parity is checked natively
  # at a stated tolerance rather than asserted bitwise.
  expect_equal(sum(coll$agd_count * unique_ll), sum(full), tolerance = 1e-14)
  # Restored pointwise values are the originals, in the original order.
  r <- .tieagg_restore_pointwise(coll, unique_ll)
  expect_identical(plain(r$log_lik_agd), full)
  expect_identical(r$agd_arm, sd$agd_arm)
  # Per-arm sums through the restored arm sequence equal the originals.
  expect_identical(tapply(plain(r$log_lik_agd), r$agd_arm, sum),
                   tapply(full, sd$agd_arm, sum))
})

test_that("no ties, all ties, and one row", {
  none <- make_sd(data.frame(arm = 1L, time = c(1, 2, 3), status = 1L))
  c0 <- .tieagg_collapse_survival(none)
  expect_identical(c0$n_agd, 3L)
  expect_identical(c0$agd_count, c(1L, 1L, 1L))
  expect_identical(attr(c0, "tieagg_map"), 1:3)

  all <- make_sd(data.frame(arm = 1L, time = 2, status = c(1L, 1L, 1L, 1L)))
  c1 <- .tieagg_collapse_survival(all)
  expect_identical(c1$n_agd, 1L)
  expect_identical(c1$agd_count, 4L)
  expect_identical(attr(c1, "tieagg_map"), rep(1L, 4))

  one <- make_sd(data.frame(arm = 1L, time = 2, status = 1L))
  c2 <- .tieagg_collapse_survival(one)
  expect_identical(c2$n_agd, 1L)
  expect_identical(c2$agd_count, 1L)
})

test_that("collapse = FALSE gives unit counts and the same metadata", {
  sd <- make_sd(tied_rows)
  unit <- .tieagg_prepare_survival(sd, collapse = FALSE)
  expect_identical(unit$n_agd, 8L)
  expect_identical(unit$agd_count, rep(1L, 8))
  expect_identical(attr(unit, "tieagg_map"), 1:8)
  expect_identical(attr(unit, "tieagg_state"), "compact")
  expect_identical(unname(unit[names(sd)]), unname(sd))
  expect_identical(.tieagg_prepare_survival(sd, collapse = TRUE),
                   .tieagg_collapse_survival(sd))
  expect_error(.tieagg_prepare_survival(sd, collapse = NA), "logical")
  expect_error(.tieagg_prepare_survival(unit, collapse = TRUE), "already been prepared")
  expect_error(.tieagg_prepare_survival(unit, collapse = FALSE), "already been prepared")
  expect_error(.tieagg_collapse_survival(.tieagg_collapse_survival(sd)),
               "already been prepared")
})

# ---- the row key -------------------------------------------------------------

test_that("adjacent and display-equal doubles never merge", {
  t1 <- 0.1 + 0.2                       # 0.30000000000000004
  t2 <- 0.3
  expect_false(t1 == t2)
  expect_identical(format(t1, digits = 15), format(t2, digits = 15))
  sd <- make_sd(data.frame(arm = 1L, time = c(t1, t2, t1), status = 1L))
  coll <- .tieagg_collapse_survival(sd)
  expect_identical(coll$n_agd, 2L)
  expect_identical(attr(coll, "tieagg_map"), c(1L, 2L, 1L))
  # One unit in the last place apart.
  t3 <- t2 * (1 + .Machine$double.eps)
  expect_false(t3 == t2)
  sd <- make_sd(data.frame(arm = 1L, time = c(t2, t3), status = 1L))
  expect_identical(.tieagg_collapse_survival(sd)$n_agd, 2L)
  # Positive and negative zero give identical contributions and share a key.
  sd <- make_sd(data.frame(arm = 1L, time = 2, status = 1L, start = 0,
                           delay = c(0, -0)))
  expect_identical(1 / sd$agd_delay_time, c(Inf, -Inf))
  coll <- .tieagg_collapse_survival(sd)
  expect_identical(coll$n_agd, 1L)
  expect_identical(coll$agd_count, 2L)
})

test_that("without aggregation the row fields are validated and no key is built", {
  sd <- make_sd(tied_rows)
  expect_null(.tieagg_row_key(sd, key = FALSE))
  bad <- sd
  bad$agd_start_time[2] <- Inf
  expect_error(.tieagg_row_key(bad, key = FALSE), "agd_start_time")
  expect_error(.tieagg_prepare_survival(bad, collapse = FALSE), "agd_start_time")
  # The basis matrices are still checked, and the path without raw times
  # (isolated already-transformed inputs) builds no key either.
  basis <- c(sd, list(b_agd = matrix(1, 8, 2), ib_agd = matrix(1, 8, 2),
                      ib_agd_start = matrix(0, 8, 2), ib_agd_delay = matrix(0, 8, 2)))
  expect_null(.tieagg_row_key(basis, key = FALSE))
  short <- basis
  short$b_agd <- matrix(1, 7, 2)
  expect_error(.tieagg_row_key(short, key = FALSE), "b_agd")
  expect_error(.tieagg_prepare_survival(short, collapse = FALSE), "b_agd")
  no_time <- basis[setdiff(names(basis), c("agd_time", "agd_start_time",
                                           "agd_delay_time"))]
  expect_null(.tieagg_row_key(no_time, key = FALSE))
  expect_type(.tieagg_row_key(no_time), "character")
})

test_that("same time with a different status, arm, entry, or lower bound stays apart", {
  rows <- data.frame(arm = c(1L, 1L, 2L, 1L, 1L, 1L),
                     time = 4, status = c(1L, 0L, 1L, 1L, 1L, 1L),
                     start = c(0, 0, 0, 0, 3, 0),
                     delay = c(0, 0, 0, 1, 0, 0))
  # Rows 1 and 6 are the only identical pair.
  coll <- .tieagg_collapse_survival(make_sd(rows))
  expect_identical(coll$n_agd, 5L)
  expect_identical(attr(coll, "tieagg_map"), c(1L, 2L, 3L, 4L, 5L, 1L))
})

test_that("the key refuses malformed row fields", {
  sd <- make_sd(tied_rows)
  bad <- sd
  bad$agd_time[2] <- NA_real_
  expect_error(.tieagg_collapse_survival(bad), "finite")
  bad <- sd
  bad$agd_time[2] <- Inf
  expect_error(.tieagg_collapse_survival(bad), "finite")
  bad <- sd
  bad$agd_status[1] <- 4L
  expect_error(.tieagg_collapse_survival(bad), "0..3")
  bad <- sd
  bad$agd_arm[1] <- 0L
  expect_error(.tieagg_collapse_survival(bad), "positive integer")
  bad <- sd
  bad$agd_start_time <- bad$agd_start_time[-1]
  expect_error(.tieagg_collapse_survival(bad), "one value per AgD row")
  bad <- sd
  bad$agd_arm <- bad$agd_arm[-1]
  expect_error(.tieagg_collapse_survival(bad), "one value per AgD row")
  bad <- sd
  bad$n_agd <- 7.5
  expect_error(.tieagg_collapse_survival(bad), "n_agd")
})

test_that("M-spline basis rows collapse with the times and are checked against them", {
  rows <- data.frame(arm = 1L, time = c(2, 3, 2, 5), status = c(1L, 1L, 1L, 0L))
  basis <- function(t) cbind(t, t^2, 1)
  extra <- list(b_agd = basis(rows$time), ib_agd = basis(rows$time) / 2,
                ib_agd_start = basis(rep(0, 4)), ib_agd_delay = basis(rep(0, 4)))
  sd <- make_sd(rows, extra)
  coll <- .tieagg_collapse_survival(sd)
  expect_identical(coll$n_agd, 3L)
  map <- attr(coll, "tieagg_map")
  for (f in names(extra)) {
    expect_identical(unname(coll[[f]][map, , drop = FALSE]), unname(sd[[f]]), info = f)
    expect_identical(nrow(coll[[f]]), 3L, info = f)
  }
  # Equal times with different basis rows would make the raw-time key merge
  # rows with different contributions; that state is refused, not keyed.
  bad <- sd
  bad$b_agd[3, 2] <- bad$b_agd[3, 2] + 1e-9
  expect_error(.tieagg_collapse_survival(bad), "single deterministic function")
  bad <- sd
  bad$ib_agd <- bad$ib_agd[-1, , drop = FALSE]
  expect_error(.tieagg_collapse_survival(bad), "one row per AgD row")
})

test_that("without raw times the key is the exact basis rows", {
  basis <- rbind(c(1, 2), c(1, 2), c(1, 2 + 1e-15), c(3, 4))
  sd <- list(n_agd = 4L, n_agd_rows = 1L, agd_arm = rep(1L, 4),
             agd_status = c(1L, 1L, 1L, 0L), b_agd = basis, ib_agd = basis,
             ib_agd_start = basis * 0, ib_agd_delay = basis * 0)
  coll <- .tieagg_collapse_survival(sd)
  expect_identical(coll$n_agd, 3L)
  expect_identical(attr(coll, "tieagg_map"), c(1L, 1L, 2L, 3L))
  expect_identical(nrow(coll$b_agd), 3L)
})

# ---- restore: invariants, names, states -------------------------------------

restore_fixture <- function() {
  sd <- make_sd(tied_rows)
  coll <- .tieagg_collapse_survival(sd)
  set.seed(2026)
  m <- matrix(stats::rnorm(4 * coll$n_agd), 4, coll$n_agd)
  colnames(m) <- paste0("log_lik_agd[", seq_len(coll$n_agd), "]")
  list(sd = sd, coll = coll, m = m)
}

test_that("the restore expands by the map and names the result canonically", {
  f <- restore_fixture()
  r <- .tieagg_restore_pointwise(f$coll, f$m)
  expect_identical(dim(r$log_lik_agd), c(4L, 8L))
  expect_identical(colnames(r$log_lik_agd), paste0("log_lik_agd[", 1:8, "]"))
  map <- attr(f$coll, "tieagg_map")
  expect_identical(plain(r$log_lik_agd), unname(f$m[, map]))
  expect_identical(attr(r$log_lik_agd, "tieagg_state"), "expanded")
  expect_identical(r$agd_arm, f$sd$agd_arm)
  expect_identical(r$n_original, 8L)
  # Column order is taken from the names, not the position.
  perm <- f$m[, c(3, 1, 5, 2, 4)]
  expect_identical(plain(.tieagg_restore_pointwise(f$coll, perm)$log_lik_agd),
                   plain(r$log_lik_agd))
  # Unnamed columns are positional.
  expect_identical(plain(.tieagg_restore_pointwise(f$coll, unname(f$m))$log_lik_agd),
                   plain(r$log_lik_agd))
  # One draw as a vector, named or not.
  v <- .tieagg_restore_pointwise(f$coll, f$m[1, ])
  expect_identical(names(v$log_lik_agd), paste0("log_lik_agd[", 1:8, "]"))
  expect_identical(plain(v$log_lik_agd), unname(f$m[1, map]))
  expect_identical(plain(.tieagg_restore_pointwise(f$coll, unname(f$m[1, ]))$log_lik_agd),
                   plain(v$log_lik_agd))
})

test_that("the restore refuses a compact matrix that is not the retained rows", {
  f <- restore_fixture()
  expect_error(.tieagg_restore_pointwise(f$coll, f$m[, 1:4]), "exactly the 5 retained rows")
  expect_error(.tieagg_restore_pointwise(f$coll, cbind(f$m, f$m[, 1])), "exactly the 5")
  dup <- f$m
  colnames(dup)[2] <- colnames(dup)[1]
  expect_error(.tieagg_restore_pointwise(f$coll, dup), "each present once")
  off <- f$m
  colnames(off)[5] <- "log_lik_agd[6]"
  expect_error(.tieagg_restore_pointwise(f$coll, off), "each present once")
  nf <- f$m
  nf[2, 3] <- NaN
  expect_error(.tieagg_restore_pointwise(f$coll, nf), "finite")
  nf[2, 3] <- -Inf
  expect_error(.tieagg_restore_pointwise(f$coll, nf), "finite")
  expect_error(.tieagg_restore_pointwise(f$coll, "a"), "numeric")
  expect_error(.tieagg_restore_pointwise(f$coll, f$m[integer(), , drop = FALSE]),
               "exactly the 5")
})

test_that("an expanded matrix is not expanded twice", {
  f <- restore_fixture()
  r <- .tieagg_restore_pointwise(f$coll, f$m)
  expect_error(.tieagg_restore_pointwise(f$coll, r$log_lik_agd), "already in the expanded")
  # Even when U == N, the state attribute decides, not the length.
  sd1 <- make_sd(data.frame(arm = 1L, time = c(1, 2, 3), status = 1L))
  c1 <- .tieagg_collapse_survival(sd1)
  m1 <- matrix(1:6 / 2, 2, 3, dimnames = list(NULL, paste0("log_lik_agd[", 1:3, "]")))
  r1 <- .tieagg_restore_pointwise(c1, m1)
  expect_identical(plain(r1$log_lik_agd), unname(m1))
  expect_error(.tieagg_restore_pointwise(c1, r1$log_lik_agd), "already in the expanded")
})

test_that("the metadata are checked against the fitted multiplicities", {
  f <- restore_fixture()
  # Apply one edit to the compact data `x`, then ask for the restore.
  refused <- function(msg, edit) {
    x <- f$coll
    eval(substitute(edit))
    expect_error(.tieagg_restore_pointwise(x, f$m), msg)
  }
  refused("missing", attr(x, "tieagg_map") <- NULL)
  refused("missing", attr(x, "tieagg_state") <- NULL)
  refused("not in the compact", attr(x, "tieagg_state") <- "expanded")
  refused("missing", x$agd_count <- NULL)
  refused("sum to", x$agd_count[1] <- 2L)
  # Same sum, wrong histogram: counts swapped between two retained rows.
  refused("histogram", x$agd_count[c(1, 3)] <- x$agd_count[c(3, 1)])
  refused("whole multiplicity", x$agd_count[1:2] <- c(1.5, 3.5))
  refused("per retained row", x$agd_count <- x$agd_count[-1])
  refused("1..5", attr(x, "tieagg_map")[1] <- 9L)
  refused("each of the 8",
          attr(x, "tieagg_map") <- attr(x, "tieagg_map")[-1])
  # A map permutation that keeps the histogram but moves a row between arms.
  refused("arm sequence disagrees",
          attr(x, "tieagg_map")[c(6, 7)] <- attr(x, "tieagg_map")[c(7, 6)])
  refused("arm sequence disagrees", attr(x, "tieagg_original_arm")[1] <- 2L)
  refused("sum to", attr(x, "tieagg_n_original") <- 9L)
  refused("per retained row", x$n_agd <- 4L)
  refused("arm index per retained", x$agd_arm <- x$agd_arm[-1])
})

test_that("a same-histogram permutation within one arm is invisible to the metadata", {
  # Rows 6 (key (1,3,1)) and 8 (key (1,8,0)) are singleton groups in arm 1;
  # swapping their retained rows keeps every invariant and changes which
  # value each observation receives. Only a comparison against the
  # uncollapsed model can see that; the native gate makes it.
  f <- restore_fixture()
  x <- f$coll
  m <- attr(x, "tieagg_map")
  m[c(6, 8)] <- m[c(8, 6)]
  attr(x, "tieagg_map") <- m
  r <- .tieagg_restore_pointwise(x, f$m)
  good <- .tieagg_restore_pointwise(f$coll, f$m)
  expect_false(identical(plain(r$log_lik_agd), plain(good$log_lik_agd)))
  expect_equal(rowSums(r$log_lik_agd), rowSums(good$log_lik_agd))
})

test_that("the positional expander validates the map against the column count", {
  m <- matrix(1:6, 2, 3)
  expect_identical(.expand_tieagg_loglik(m, c(1L, 1L, 3L, 2L)), m[, c(1, 1, 3, 2)])
  expect_identical(.expand_tieagg_loglik(c(a = 1, b = 2, c = 3), c(3L, 3L, 1L)),
                   c(c = 3, c = 3, a = 1))
  expect_error(.expand_tieagg_loglik(m, c(1L, 4L)), "1..3")
  expect_error(.expand_tieagg_loglik(m, c(1L, 0L)), "1..3")
  expect_error(.expand_tieagg_loglik(m, c(1.5, 2)), "1..3")
  expect_error(.expand_tieagg_loglik(m, integer()), "1..3")
  expect_error(.expand_tieagg_loglik("x", 1L), "numeric")
})

# ---- the diagnostics view ----------------------------------------------------

fake_fit <- function() {
  f <- restore_fixture()
  set.seed(7)
  draws <- data.frame(`beta[1]` = stats::rnorm(4), lp__ = stats::rnorm(4),
                      check.names = FALSE)
  # Compact likelihood columns in a scrambled order, interleaved with others.
  draws[["log_lik_agd[3]"]] <- f$m[, 3]
  draws[["log_lik_ipd[1]"]] <- stats::rnorm(4)
  draws[["log_lik_agd[1]"]] <- f$m[, 1]
  draws[["log_lik_agd[5]"]] <- f$m[, 5]
  draws[["log_lik_agd[2]"]] <- f$m[, 2]
  draws[["log_lik_agd[4]"]] <- f$m[, 4]
  fit <- list(draws = draws, stan_data = f$coll, family = "survival",
              chain_ids = rep(1L, 4))
  list(fit = fit, f = f)
}

test_that("the view expands the draws and the arm map and leaves the fit alone", {
  x <- fake_fit()
  before <- x$fit
  v <- .tieagg_diagnostic_view(x$fit)
  expect_identical(x$fit, before)
  agd <- grep("^log_lik_agd\\[", names(v$draws), value = TRUE)
  expect_identical(agd, paste0("log_lik_agd[", 1:8, "]"))
  map <- attr(x$f$coll, "tieagg_map")
  expect_identical(unname(as.matrix(v$draws[, agd])), unname(x$f$m[, map]))
  kept <- c("beta[1]", "lp__", "log_lik_ipd[1]")
  expect_identical(v$draws[, kept], x$fit$draws[, kept])
  expect_identical(attr(v$draws, "tieagg_state"), "expanded")
  for (f in c("agd_arm", "agd_time", "agd_start_time", "agd_delay_time",
              "agd_status")) {
    expect_identical(v$stan_data[[f]], x$f$sd[[f]], info = f)
  }
  expect_identical(v$stan_data$agd_count, x$f$coll$agd_count)
  expect_identical(v$stan_data$n_agd, x$f$coll$n_agd)
  expect_identical(attr(v$stan_data, "tieagg_state"), "expanded")
  expect_identical(v$family, "survival")
  expect_identical(v$chain_ids, x$fit$chain_ids)
  # Idempotent: a view of a view is the view.
  expect_identical(.tieagg_diagnostic_view(v), v)
})

test_that("the view passes through fits without tie aggregation and refuses broken ones", {
  x <- fake_fit()
  # A fit from before tie aggregation: no multiplicities and no metadata.
  legacy <- x$fit
  legacy$stan_data$agd_count <- NULL
  attributes(legacy$stan_data) <- attributes(legacy$stan_data)["names"]
  expect_identical(.tieagg_diagnostic_view(legacy), legacy)
  # Multiplicities removed or overwritten with ones while the row map still
  # shows merged rows: refused, not scored as if every row were retained.
  no_count <- x$fit
  no_count$stan_data$agd_count <- NULL
  expect_false(.tieagg_rows_are_original(no_count$stan_data))
  expect_error(.tieagg_diagnostic_view(no_count), "missing")
  ones <- x$fit
  ones$stan_data$agd_count <- rep(1L, ones$stan_data$n_agd)
  expect_false(.tieagg_rows_are_original(ones$stan_data))
  expect_error(.tieagg_diagnostic_view(ones), "multiplicities sum")
  expect_error(.tieagg_expand_rows(ones$stan_data), "multiplicities sum")
  # No row map: nothing to restore with, so the object is handed on as it is
  # and the per-observation guard refuses it.
  nometa <- x$fit
  attributes(nometa$stan_data) <- attributes(nometa$stan_data)["names"]
  expect_identical(.tieagg_diagnostic_view(nometa), nometa)
  expect_error(.assert_agd_loglik_per_observation(nometa),
               "collapsed tied aggregate rows")
  expect_error(.tieagg_expand_rows(nometa$stan_data), "missing")
  # Row map and multiplicities both lost, original row count kept: the count
  # proves rows were merged, so the view refuses instead of scoring the
  # retained rows. Expanded draws still pass.
  lost <- x$fit
  lost$stan_data$agd_count <- NULL
  attr(lost$stan_data, "tieagg_map") <- NULL
  expect_identical(attr(lost$stan_data, "tieagg_n_original"), 8L)
  expect_error(.tieagg_diagnostic_view(lost), "row map and multiplicities")
  lost_ones <- lost
  lost_ones$stan_data$agd_count <- rep(1L, lost_ones$stan_data$n_agd)
  expect_error(.tieagg_diagnostic_view(lost_ones), "row map and multiplicities")
  # The expanded tag alone is not enough: the draws must hold one column per
  # original observation.
  lost_tagged <- lost
  attr(lost_tagged$draws, "tieagg_state") <- "expanded"
  expect_error(.tieagg_diagnostic_view(lost_tagged), "row map and multiplicities")
  lost_expanded <- lost
  lost_expanded$draws <- .tieagg_diagnostic_view(x$fit)$draws
  expect_identical(.tieagg_diagnostic_view(lost_expanded), lost_expanded)
  nostate <- x$fit
  attr(nostate$stan_data, "tieagg_state") <- NULL
  expect_error(.tieagg_diagnostic_view(nostate), "missing")
  # Every multiplicity 1: the rows are the original rows.
  unit <- x$fit
  unit$stan_data <- .tieagg_prepare_survival(x$f$sd, collapse = FALSE)
  expect_identical(.tieagg_diagnostic_view(unit), unit)
  expect_identical(.tieagg_expand_rows(unit$stan_data), unit$stan_data)
  nodraws <- x$fit
  nodraws$draws <- NULL
  expect_error(.tieagg_diagnostic_view(nodraws), "no named draws")
  nocols <- x$fit
  nocols$draws <- nocols$draws[, c("beta[1]", "lp__")]
  expect_error(.tieagg_diagnostic_view(nocols), "no `log_lik_agd`")
  partial <- x$fit
  partial$draws[["log_lik_agd[5]"]] <- NULL
  expect_error(.tieagg_diagnostic_view(partial), "exactly the 5")
  wrongcount <- x$fit
  wrongcount$stan_data$agd_count[c(1, 3)] <- wrongcount$stan_data$agd_count[c(3, 1)]
  expect_error(.tieagg_diagnostic_view(wrongcount), "histogram")
  matrix_draws <- x$fit
  matrix_draws$draws <- as.matrix(matrix_draws$draws)
  v <- .tieagg_diagnostic_view(matrix_draws)
  expect_identical(grep("^log_lik_agd\\[", colnames(v$draws), value = TRUE),
                   paste0("log_lik_agd[", 1:8, "]"))
})
