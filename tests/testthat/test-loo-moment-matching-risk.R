# What moment matching records about each matched unit beyond its estimate:
# its status, why matching stopped, the k of the moved and split weights,
# the failed candidate steps, and the indicators of how far the draws were
# moved. Conjugate toys from test-loo-moment-matching.R and fits whose
# stored draws come from the installed program; no sampling.

.risk_toy_unit <- function(threshold = .toy_threshold, settings = list(),
                           log_lik = NULL, chain_id = NULL) {
  toy <- .toy_known_variance()
  e <- toy$engine
  u <- e$unconstrain(e$draws)
  out <- length(.toy_y)
  ll0 <- toy$ll[, out]
  f <- log_lik %||% function(x) e$log_lik(x)[, out]
  .loo_mm_unit(u, e$log_prob(u), ll0, e$log_prob, f, 1, threshold, settings,
               chain_id = chain_id)
}

test_that("matching records why it stopped", {
  skip_if_not_installed("loo")
  expect_identical(.risk_toy_unit()$stop, "threshold reached")
  capped <- .risk_toy_unit(threshold = -1, settings = list(max_iters = 1L))
  expect_identical(capped$stop, "iteration cap")
  expect_identical(capped$steps, "shift")
  # A step that never moves the draws never lowers the k.
  local_mocked_bindings(
    .loo_mm_step = function(type, x, w) list(M = diag(ncol(x)), b = rep(0, ncol(x))),
    .package = "mlumr"
  )
  still <- .risk_toy_unit()
  expect_identical(still$stop, "no step accepted")
  expect_identical(still$steps, "")
  expect_identical(still$failed, 0L)
})

test_that("a ratio that cannot be evaluated fails its candidate, not its weight", {
  skip_if_not_installed("loo")
  expect_error(.loo_mm_psis(c(0, NA, 1, 2), 1), "1 importance ratio")
  toy <- .toy_known_variance()
  stored <- toy$engine$draws[, 1]
  out <- length(.toy_y)
  # The likelihood is not a number at one draw of every move.
  broken <- function(x) {
    v <- toy$engine$log_lik(x)[, out]
    if (!isTRUE(all.equal(x[, 1], stored))) v[1] <- NaN
    v
  }
  r <- .risk_toy_unit(log_lik = broken)
  expect_identical(r$stop, "numerical failure")
  expect_identical(r$steps, "")
  # Shift, scale and covariance were each tried once and failed.
  expect_identical(r$failed, 3L)
  # The estimate is that of the stored draws, which needed no evaluation.
  plain <- .risk_toy_unit(threshold = 2)
  expect_equal(r$elpd, plain$elpd, tolerance = 1e-12)
})

test_that("a covariance step without a Cholesky factor fails as a candidate", {
  skip_if_not_installed("loo")
  real <- .loo_mm_step
  local_mocked_bindings(
    .loo_mm_step = function(type, x, w) {
      if (type == "cov") stop("leading minor is not positive")
      list(M = diag(ncol(x)), b = rep(0, ncol(x)))
    },
    .package = "mlumr"
  )
  r <- NULL
  expect_no_error(r <- .risk_toy_unit())
  expect_identical(r$stop, "no step accepted")
  expect_identical(r$failed, 1L)
  expect_true(is.function(real))
})

test_that("the split moves the first half of each chain's draws", {
  expect_identical(.loo_mm_split_rows(rep(1:2, each = 5L)), c(1L, 2L, 6L, 7L))
  # Interleaved chains: the first half of each chain, in its own order.
  expect_identical(.loo_mm_split_rows(rep(1:2, 5L)), 1:4)
  expect_identical(.loo_mm_split_rows(rep(1L, 7L)), 1:3)
  expect_identical(.loo_mm_split_rows(c(2L, 2L, 1L, 1L)), c(1L, 3L))
  skip_if_not_installed("loo")
  seen <- NULL
  real <- .loo_mm_split_ratios
  local_mocked_bindings(
    .loo_mm_split_ratios = function(upars, map, moved, ...) {
      seen <<- moved
      real(upars, map, moved, ...)
    },
    .package = "mlumr"
  )
  r <- .risk_toy_unit(chain_id = .toy_chain)
  expect_true(r$split_used)
  # Four chains of 1000 in storage order: 500 of each are moved.
  expect_identical(tabulate(.toy_chain[seen], 4L), rep(500L, 4L))
})

test_that("the split weighs each density by its share of the draws", {
  skip_if_not_installed("loo")
  # An odd number of draws: 21 moved and 20 as they are. The oracle log
  # ratio is log p - log((20 f + 21 p) / 41) up to a constant.
  map <- list(A = matrix(2), b = 1, logdet = log(2))
  q <- stats::qnorm((seq_len(21L) - 0.5) / 21L)
  u <- matrix(c(q, q[-1L]))
  moved <- seq_len(21L)
  log_f <- function(x) stats::dnorm(x[, 1], log = TRUE)
  log_p <- function(x) stats::dnorm(x[, 1], 1, 2, log = TRUE)
  s <- .loo_mm_split_ratios(u, map, moved, log_f, function(x) log_f(x) - log_p(x))
  v <- u
  v[moved, ] <- 1 + 2 * u[moved, ]
  oracle <- log_p(v) - log((20 * exp(log_f(v)) + 21 * exp(log_p(v))) / 41)
  dev <- s$lr - oracle
  expect_lt(max(dev) - min(dev), 1e-10)
  expect_identical(s$v, v)
})

test_that("the k of every split is kept, and a last split worse than an earlier one is named", {
  skip_if_not_installed("loo")
  toy <- .toy_known_variance()
  ll <- toy$ll
  r_eff <- .relative_eff_from_log_lik(ll, .toy_chain)
  loo0 <- suppressWarnings(loo::loo(ll, r_eff = r_eff))
  calls <- 0L
  real <- .loo_mm_split_ratios
  local_mocked_bindings(
    .loo_mm_split_ratios = function(...) {
      calls <<- calls + 1L
      s <- real(...)
      # The second split gets five huge ratios, so a heavy tail.
      if (calls == 2L) s$lr[1:5] <- s$lr[1:5] + 30
      s
    },
    .package = "mlumr"
  )
  res <- .loo_mm_run(loo0, toy$engine, as.list(seq_along(.toy_y)), r_eff,
                     list(max_iters = 3L), 0.2)
  mm <- res$moment_match
  expect_identical(mm$stop, "iteration cap")
  expect_true(mm$split_used)
  expect_identical(mm$k, mm$k_split)
  expect_gt(mm$k_split, mm$k_split_best)
  expect_message(.loo_mm_report(loo0, res, 0.2, sprintf("point %d", 1:6)),
                 "point 6 ended with a higher Pareto k than an earlier split",
                 fixed = TRUE)
})

test_that("the indicators measure the move and what is left of it", {
  withr::local_seed(2026)
  u <- matrix(stats::rnorm(3000), ncol = 3)
  x <- sweep(u %*% diag(c(2, 1, 0.6)), 2L, c(1, 0, -1), "+")
  w <- rep(1 / 1000, 1000)
  sd_of <- function(z) sqrt(mean((z - mean(z))^2))
  ind <- .loo_mm_indicators(u, x, x, w)
  expect_equal(ind$shift, (colMeans(x) - colMeans(u)) / apply(u, 2L, sd_of),
               tolerance = 1e-12)
  expect_equal(ind$log_scale, log(c(2, 1, 0.6)), tolerance = 1e-12)
  expect_equal(ind$resid_mean, rep(0, 3), tolerance = 1e-12)
  expect_equal(ind$resid_log_sd, rep(0, 3), tolerance = 1e-12)
  # Weights that move the mean up and halve the variance, read on a
  # rotated coordinate.
  z <- x[, 1]
  w2 <- exp(z / sd_of(z) - (z - mean(z))^2 / (2 * sd_of(z)^2))
  w2 <- w2 / sum(w2)
  R <- matrix(c(1, 1, 0, 0, 1, 0, 0, 0, 1), 3, byrow = TRUE)
  rot <- .loo_mm_indicators(u, x, x, w2, R)
  y <- x %*% t(R)
  expect_equal(rot$resid_mean[1], (sum(w2 * y[, 1]) - mean(y[, 1])) / sd_of(y[, 1]),
               tolerance = 1e-12)
  wsd <- sqrt(sum(w2 * (y[, 1] - sum(w2 * y[, 1]))^2))
  expect_equal(rot$resid_log_sd[1], log(wsd / sd_of(y[, 1])), tolerance = 1e-12)
  expect_lt(rot$resid_log_sd[1], -0.05)
  by_block <- .loo_mm_block_summary(
    ind, list(names = c("a", "b", "c"),
              blocks = list(list(label = "first", coords = 1L),
                            list(label = "rest", coords = 2:3)))
  )
  expect_identical(by_block$block, c("first", "rest"))
  expect_identical(by_block$log_scale_at, c("a", "c"))
  top <- .loo_mm_unit_maxima(by_block)
  expect_identical(top$log_scale_at, "first: a")
  expect_equal(top$log_scale_max, log(2), tolerance = 1e-12)
})

test_that("the indicators of a fit with the QR rotation read the program's allbeta", {
  fit <- .mm_mock_fit(.mm_joint_data(), model = "spfa", intercepts = "treatment",
                      qr = TRUE)
  model <- .loo_mm_model(fit)
  coords <- .loo_mm_coords(fit, model)
  u <- .mm_points(model)
  bt <- which(startsWith(model$pars, "beta_tilde."))
  read <- u %*% t(coords$readout)
  for (s in seq_len(nrow(u))) {
    gq <- rstan::constrain_pars(model$instance, u[s, ])
    expect_equal(read[s, bt], as.vector(gq$allbeta), tolerance = 1e-12)
  }
  expect_identical(coords$names[bt], sprintf("allbeta[%d]", seq_along(bt)))
  # The blocks are those of the sole-informer rule, on the same parameters.
  blocks <- .sole_informer_blocks(fit)
  expect_identical(vapply(coords$blocks, `[[`, "", "label"),
                   vapply(blocks, `[[`, "", "label"))
  for (j in seq_along(blocks)) {
    expect_identical(model$pars[coords$blocks[[j]]$coords], blocks[[j]]$pars)
  }
})

test_that("every matched unit carries a status, and the note says what its k does not show", {
  skip_if_not_installed("loo")
  fit <- .mm_program_fit()
  msgs <- character(0)
  k <- suppressWarnings(calculate_loo(fit))$diagnostics$pareto_k
  res <- withCallingHandlers(
    suppressWarnings(calculate_loo(
      fit, moment_match = list(k_threshold = sort(k, TRUE)[4L], max_iters = 2L)
    )),
    message = function(m) {
      msgs <<- c(msgs, conditionMessage(m))
      invokeRestart("muffleMessage")
    }
  )
  mm <- res$moment_match
  expect_gt(nrow(mm), 0L)
  expect_true(all(mm$status %in% c("matched", "high k", "sole informer")))
  thr <- sort(k, TRUE)[4L]
  expect_identical(mm$status, ifelse(nzchar(mm$sole_informer), "sole informer",
                                     ifelse(mm$k > thr, "high k", "matched")))
  expect_true(all(mm$stop %in% c("threshold reached", "no step accepted",
                                 "iteration cap", "numerical failure")))
  expect_identical(mm$k_moved <= thr | mm$stop != "threshold reached",
                   rep(TRUE, nrow(mm)))
  expect_identical(mm$k[mm$split_used], mm$k_split[mm$split_used])
  for (nm in c("shift_max", "log_scale_max", "resid_mean_max", "resid_log_sd_max")) {
    expect_true(all(is.finite(mm[[nm]])), info = nm)
  }
  expect_identical(sort(unique(res$moment_match_blocks$unit)), sort(mm$unit))
  msg <- paste(msgs, collapse = " ")
  caveat <- paste0("does not show that those draws cover the posterior ",
                   "without the unit")
  expect_match(msg, caveat, fixed = TRUE)
  expect_match(msg, "Where a matched unit could change a conclusion, refit",
               fixed = TRUE)
  expect_match(msg, "qualifies each matched unit in moment_match$status",
               fixed = TRUE)
  expect_s3_class(res, "mlumr_psis_loo")
  shown <- paste(utils::capture.output(print(res)), collapse = " ")
  expect_match(gsub("\\s+", " ", shown), caveat, fixed = TRUE)
})
