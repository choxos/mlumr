# compare_models() repeats the moment matching statuses of each fit, with
# the records of matching kept with their units when a fit's units are put
# in another fit's order; and a refitted unit is read with the k of the
# estimate it reports, so loo's methods never count it among high k values.
# No sampling: the LOO objects are built from given terms.

# A LOO object of `n` units with moment matching records for `status`
# (named by unit), its refits among them.
.cms_loo <- function(n = 6L, status = c(`2` = "matched", `5` = "refitted"),
                     seed = 2026) {
  ll <- withr::with_seed(seed, matrix(stats::rnorm(400L * n, -1, 0.3), 400L))
  ic <- suppressWarnings(loo::loo(ll, r_eff = rep(1, n)))
  units <- as.integer(names(status))
  ic$moment_match <- data.frame(unit = units, label = sprintf("unit %d", units),
                                status = unname(status), k = 0.1 * units)
  ic$moment_match_blocks <- data.frame(unit = rep(units, each = 2L),
                                       block = rep(c("a", "b"), length(units)),
                                       shift = rep(units, each = 2L))
  refitted <- units[status == "refitted"]
  ic$refit <- data.frame(unit = refitted, label = sprintf("unit %d", refitted),
                         result = "refitted", elpd = -refitted)
  ic
}

test_that("the matching records move with their units when units are reordered", {
  skip_if_not_installed("loo")
  ic <- .cms_loo()
  perm <- c(5L, 3L, 1L, 6L, 2L, 4L)
  moved <- .reorder_scoring_units(ic, perm)
  # Each status, block and refit is now at the position its unit took.
  expect_identical(.loo_mm_unit_status(moved), .loo_mm_unit_status(ic)[perm])
  at <- match(c(2L, 5L), perm)
  expect_identical(moved$moment_match$unit, at)
  expect_identical(moved$moment_match_blocks$unit, rep(at, each = 2L))
  expect_identical(moved$moment_match_blocks$shift, rep(c(2L, 5L), each = 2L))
  expect_identical(moved$refit$unit, match(5L, perm))
  expect_identical(moved$refit$elpd, -5L)
  expect_identical(moved$pointwise, ic$pointwise[perm, , drop = FALSE])
})

# Two-treatment data whose patients the second fit holds in another order.
.cms_ipd <- function() {
  data.frame(trt = "Zeta", study = "S1",
             y = c(1, 0, 1, 1, 0, 0, 1, 0, 1, 0, 1, 1),
             x1 = round(seq(-1.4, 1.4, length.out = 12), 2),
             x2 = rep(0:1, 6))
}

.cms_data <- function(ipd = .cms_ipd()) {
  dat <- combine_data(
    set_ipd(ipd, "trt", "y", c("x1", "x2"), study = "study"),
    set_agd(data.frame(trt = "Alpha", x1_mean = 0.3, x1_sd = 0.9, x2_mean = 0.5,
                       n = 40L, r = 15L),
            "trt", outcome_n = "n", outcome_r = "r",
            cov_means = c("x1_mean", "x2_mean"), cov_sds = c("x1_sd", NA),
            cov_types = c("continuous", "binary"))
  )
  suppressWarnings(add_integration(dat, n_int = 4L, verbose = FALSE,
                                   x1 = distr(stats::qnorm, mean = x1_mean, sd = x1_sd),
                                   x2 = distr(qbern, prob = x2_mean)))
}

.cms_fit <- function(dat, terms, ...) {
  fit <- .two_treatment_capture_fit(dat, list(...))$fit
  n_ipd <- fit$stan_data$n_ipd
  colnames(terms) <- c(sprintf("log_lik_ipd[%d]", seq_len(n_ipd)),
                       sprintf("log_lik_agd[%d]", seq_len(ncol(terms) - n_ipd)))
  fit$draws <- as.data.frame(terms, optional = TRUE)
  fit$chain_ids <- rep(1:2, each = nrow(terms) / 2L)
  fit
}

test_that("compare_models() repeats the statuses, each with its unit after pairing", {
  skip_if_not_installed("loo")
  order <- c(2:12, 1L)
  terms <- withr::with_seed(2026, matrix(stats::rnorm(200L * 13L, -1, 0.3), 200L))
  a <- .cms_fit(.cms_data(), terms)
  b <- .cms_fit(.cms_data(.cms_ipd()[order, ]), terms[, c(order, 13L)],
                model = "relaxed")
  # a matched patients 1 and 3 and refitted the aggregate row; b matched
  # the same two patients, at their own rows, and patient 5 as well.
  records <- list(
    a = c(`1` = "matched", `3` = "high k", `13` = "refitted"),
    b = stats::setNames(c("matched", "high k", "sole informer"),
                        match(c(1L, 3L, 5L), order))
  )
  local_mocked_bindings(
    calculate_loo = function(object, unit, moment_match, ...) {
      ll <- extract_log_lik(object)
      ic <- suppressWarnings(loo::loo(ll, r_eff = rep(1, ncol(ll))))
      st <- records[[if (identical(object, a)) "a" else "b"]]
      u <- as.integer(names(st))
      ic$moment_match <- data.frame(unit = u, status = unname(st))
      ic$refit <- data.frame(unit = u[st == "refitted"])
      ic
    },
    .package = "mlumr"
  )
  shown <- utils::capture.output(cmp <- suppressMessages(suppressWarnings(
    compare_models(a = a, b = b, criterion = "loo", moment_match = TRUE)
  )))
  counts <- attr(cmp, "moment_match")
  expect_identical(counts$model, c("a", "b"))
  expect_identical(counts$matched, c(1L, 1L))
  expect_identical(counts$high_k, c(1L, 1L))
  expect_identical(counts$sole_informer, c(0L, 1L))
  expect_identical(counts$refitted, c(1L, 0L))
  # Paired by what each row holds, patients 1 and 3 are matched in both; the
  # aggregate row only in a, patient 5 only in b.
  pairs <- attr(cmp, "moment_match_pairs")
  expect_identical(pairs$matched_in_a_only, 1L)
  expect_identical(pairs$matched_in_b_only, 1L)
  text <- paste(shown, collapse = " ")
  expect_match(text, "units of each fit by status", fixed = TRUE)
  expect_match(text, "a and b, 1 matched in a only and 1 in b only", fixed = TRUE)
  rests <- paste0("a Pareto k at or below the threshold after matching does ",
                  "not show that they cover the posterior without the unit")
  expect_match(gsub("\\s+", " ", text), rests, fixed = TRUE)
  # Without matching nothing is added.
  plain <- suppressMessages(suppressWarnings(utils::capture.output(
    cmp0 <- compare_models(a = a, b = a, criterion = "waic")
  )))
  expect_null(attr(cmp0, "moment_match"))
  expect_no_match(paste(plain, collapse = " "), "units of each fit by status",
                  fixed = TRUE)
})

test_that("a refitted unit is read with the k of its estimate, never as a high k", {
  skip_if_not_installed("loo")
  fit <- .mm_program_fit()
  model <- .loo_mm_model(fit)
  stored <- .loo_mm_draws(fit, model)
  local_mocked_bindings(
    .loo_refit_sample = function(object, model_cut, sd_cut, inits, iter, seed,
                                 adapt_delta = NULL) {
      list(draws = stored, chain_id = rep(1:4, each = nrow(stored) / 4L),
           adapt_delta = 0.8, divergent = 0, treedepth = 0, rhat = 1,
           ess_bulk = 1000, ess_tail = 1000, seconds = 0)
    },
    .package = "mlumr"
  )
  res <- suppressMessages(suppressWarnings(calculate_loo(
    fit, unit = "aggregate", moment_match = list(max_iters = 3L, refit = 121L)
  )))
  i <- 121L
  rf <- res$refit
  expect_identical(rf$result, "refitted")
  thr <- min(1 - 1 / log10(nrow(stored)), 0.7)
  # Matching left it above loo's threshold; its estimate now rests on the
  # refit, whose k loo's methods read and do not count as high.
  expect_gt(rf$matched_k, thr)
  expect_lte(rf$k, thr)
  expect_identical(unname(res$diagnostics$pareto_k[i]), rf$k)
  expect_identical(unname(res$pointwise[i, "influence_pareto_k"]), rf$k)
  expect_false(i %in% loo::pareto_k_ids(res, threshold = thr))
  expect_no_error(utils::capture.output(print(res)))
  expect_no_error(loo::pareto_k_table(res))
  expect_identical(res$moment_match$k[res$moment_match$unit == i], rf$matched_k)
})

test_that("a matched unit's pointwise k is its k after matching", {
  skip_if_not_installed("loo")
  r <- .toy_run(.toy_known_variance())
  mm <- r$after$moment_match
  expect_identical(unname(r$after$pointwise[mm$unit, "influence_pareto_k"]), mm$k)
  expect_identical(unname(r$after$diagnostics$pareto_k[mm$unit]), mm$k)
})

test_that("an estimate whose k is above the threshold given is not accepted", {
  skip_if_not_installed("loo")
  near <- local({
    withr::local_seed(2026)
    xf <- stats::rnorm(4000L)
    xh <- stats::rnorm(4000L, 0.5, 1.2)
    ll <- function(x) stats::dnorm(x, log = TRUE) - stats::dnorm(x, 0.5, 1.2, log = TRUE)
    list(h = ll(xh), f = ll(xf), chain = rep(1:4, each = 1000L))
  })
  ok <- .loo_refit_estimate(near$h, near$chain, near$f, near$chain)
  expect_false(is.na(ok$method))
  no <- .loo_refit_estimate(near$h, near$chain, near$f, near$chain, k_max = -Inf)
  expect_true(is.na(no$method))
})

test_that("a pooled fit's node k and node objects move with their units", {
  skip_if_not_installed("loo")
  fit <- .mm_program_fit()
  # Three node fits of the same data with other terms each, pooled 1 : 4 : 1.
  node <- function(k) {
    f <- fit
    cols <- grepl("^log_lik_", names(f$draws))
    ll <- as.matrix(f$draws[, cols])
    f$draws[, cols] <- ll + withr::with_seed(2026 + k, stats::rnorm(length(ll), 0, 0.05))
    f
  }
  pooled <- fit
  pooled$joint_pool <- list(nodes = data.frame(rho = c(-0.5, 0, 0.5),
                                               weight = c(1, 4, 1) / 6),
                            fits = lapply(1:3, node))
  ic <- suppressWarnings(calculate_loo(pooled))
  n <- nrow(ic$pointwise)
  perm <- c(n, seq_len(n - 1L))
  moved <- .reorder_scoring_units(ic, perm)
  expect_identical(attr(moved, "pareto_k_nodes"),
                   attr(ic, "pareto_k_nodes")[perm, , drop = FALSE])
  # The pooled k is still the largest of the nodes' at each unit.
  expect_identical(moved$diagnostics$pareto_k,
                   apply(attr(moved, "pareto_k_nodes"), 1L, max))
  for (k in 1:3) {
    expect_identical(attr(moved, "node_loo")[[k]]$pointwise,
                     attr(ic, "node_loo")[[k]]$pointwise[perm, , drop = FALSE])
  }
})
