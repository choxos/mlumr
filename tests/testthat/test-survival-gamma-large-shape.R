# The gamma and generalized gamma likelihoods above a shape of 500, where the
# incomplete gamma comes from functions of the package's own (Temme's
# expansion near x = k, the lower series and the upper continued fraction
# away from it). Stan's gamma_q() gave a NaN shape derivative there, so a
# generalized gamma fit whose second shape wandered above 500 stalled.
#
# The references are 256-bit values and derivatives stored by
# tests/parity/build-incomplete-gamma-reference.R; the full comparison, every
# row in both derivatives at double precision, is
# tests/parity/incomplete-gamma-check.R. These tests check the values of
# every row above 500 and the gradients of a few, through CmdStan.

.large_shape_reference <- function() {
  path <- testthat::test_path("incomplete-gamma-reference.rds")
  expect_true(file.exists(path))
  readRDS(path)
}

expose_large_shape <- local({
  cached <- NULL
  function() {
    if (!is.null(cached)) return(cached)
    skip_if_not_installed("rstan")
    stan_dir <- stan_source_path()
    expect_true(file.exists(file.path(stan_dir, "include",
                                      "survival_functions.stan")))
    code <- paste(
      "functions {",
      "#include include/priors_functions.stan",
      "#include include/survival_functions.stan",
      "}",
      sep = "\n"
    )
    env <- new.env()
    suppressWarnings(
      rstan::expose_stan_functions(
        rstan::stanc(model_code = code, isystem = stan_dir,
                     allow_undefined = TRUE),
        env = env
      )
    )
    cached <<- env
    env
  }
})

# Relative error, and the tolerance for a value reached through log x. The
# functions form u = log x - log k, which carries a rounding of about
# eps (|log x| + |log k|), and z = sqrt(k) u multiplies it by sqrt(k): that
# is the conditioning of the inputs. Rows reached through z itself (the
# generalized gamma) take 1e-13.
.rel_error <- function(x, y) abs(x - y) / pmax(1, abs(y))
.log_x_tolerance <- function(k, log_x) {
  z <- sqrt(k) * (log_x - log(k))
  dz <- sqrt(k) * .Machine$double.eps * (abs(log_x) + abs(log(k)) + 1)
  1e-13 + 8 * dz * (1 + pmin(abs(z), 8))
}

.likelihood_value <- function(env, r) {
  aux <- if (r$dist == 8) r$k else r$sigma
  if (r$kind == "hazard") {
    env$log_haz_full(r$dist, r$t, r$eta, aux, r$k)
  } else {
    env$surv_ll_status(r$dist, r$t, r$t_lower, r$t_entry, r$status, r$eta,
                       aux, r$k)
  }
}

test_that("the incomplete gamma log tails above a shape of 500 match the reference", {
  skip_on_cran()
  ref <- .large_shape_reference()
  env <- expose_large_shape()
  tl <- ref$tails[ref$tails$k > 500, ]
  expect_gt(nrow(tl), 100L)
  log_p <- mapply(env$log_gamma_cdf_from_log_x, tl$k, tl$log_x)
  log_q <- mapply(env$log_gamma_surv_from_log_x, tl$k, tl$log_x)
  tol <- .log_x_tolerance(tl$k, tl$log_x)
  ratio <- pmax(.rel_error(log_p, tl$log_p), .rel_error(log_q, tl$log_q)) / tol
  expect_true(all(is.finite(ratio)))
  worst <- which.max(ratio)
  expect_lte(max(ratio), 1,
             label = sprintf("error over tolerance at k = %g, log x = %.17g",
                             tl$k[worst], tl$log_x[worst]))
})

test_that("the likelihoods above a shape of 500 match the reference", {
  skip_on_cran()
  ref <- .large_shape_reference()
  env <- expose_large_shape()
  lk <- ref$likelihoods[ref$likelihoods$k > 500, ]
  expect_gt(nrow(lk), 300L)
  value <- vapply(seq_len(nrow(lk)), function(i) .likelihood_value(env, lk[i, ]),
                  numeric(1))
  tol <- ifelse(lk$dist == 8, .log_x_tolerance(lk$k, log(lk$k * abs(lk$w))), 1e-13)
  ratio <- .rel_error(value, lk$value) / tol
  expect_true(all(is.finite(ratio)))
  worst <- which.max(ratio)
  expect_lte(max(ratio), 1,
             label = sprintf("error over tolerance at dist %d, k = %g, %s %d",
                             lk$dist[worst], lk$k[worst], lk$kind[worst],
                             lk$status[worst]))
})

test_that("time zero and an overflowing time keep their limits above a shape of 500", {
  skip_on_cran()
  env <- expose_large_shape()
  expect_identical(env$log_gamma_surv_from_log_x(1e4, -Inf), 0)
  expect_identical(env$log_gamma_cdf_from_log_x(1e4, -Inf), -Inf)
  # The generalized gamma at t = 0, which restricted mean survival reaches.
  expect_identical(env$log_surv_scalar(9, 0, 0.3, 0.7, 1e4), 0)
  expect_identical(env$log_cdf_scalar(9, 0, 0.3, 0.7, 1e4), -Inf)
  # A small sigma sends log x = log k + z / sqrt(k) past the double range.
  expect_identical(env$log_surv_scalar(9, 1e300, 0, 0.01, 1e3), -Inf)
  expect_identical(env$log_cdf_scalar(9, 1e300, 0, 0.01, 1e3), 0)
})

test_that("the gradients above a shape of 500 are finite and match the reference", {
  skip_on_cran()
  skip_if(!cmdstan_is_usable(), "CmdStan is not usable here")
  ref <- .large_shape_reference()
  tl <- ref$tails
  lk <- ref$likelihoods
  near <- function(a, b) abs(a - b) <= 1e-12 * abs(b)
  # Log tails: x = k exactly at 1e4 (where z = 0), four SDs above at 1e8,
  # and the series side of the lower band edge at 2500.5.
  pick_tail <- function(k, log_x) which(tl$k == k & near(tl$log_x, log_x))[1L]
  tails <- data.frame(
    row = c(pick_tail(1e4, log(1e4)), pick_tail(1e4, log(1e4)),
            pick_tail(1e8, log(1e8 + 4e4)), pick_tail(2500.5, log(0.79 * 2500.5))),
    upper = c(0L, 1L, 1L, 0L)
  )
  # Likelihoods: an event with delayed entry, an interval, a far right
  # censoring and a gamma hazard.
  pick_row <- function(dist, k, w, kind, status, entered) {
    which(lk$dist == dist & lk$k == k & lk$w == w & lk$kind == kind &
            lk$status == status & (lk$t_entry > 0) == entered)[1L]
  }
  rows <- c(pick_row(9, 1e6, 2, "status", 1L, TRUE),
            pick_row(9, 501, -0.3, "status", 3L, FALSE),
            pick_row(9, 1e8, 40, "status", 0L, FALSE),
            pick_row(8, 1e4, 1.3, "hazard", 1L, FALSE))
  expect_false(anyNA(c(tails$row, rows)))
  n_tail <- nrow(tails)
  n_row <- length(rows)
  code <- paste(
    "functions {",
    "#include include/priors_functions.stan",
    "#include include/survival_functions.stan",
    "}",
    "data {",
    "  int n_tail;",
    "  vector[n_tail] tail_k;",
    "  vector[n_tail] tail_log_x;",
    "  array[n_tail] int upper_tail;",
    "  int n_row;",
    "  array[n_row] int dist;",
    "  array[n_row] int hazard;",
    "  array[n_row] int status;",
    "  vector[n_row] row_k;",
    "  vector[n_row] t;",
    "  vector[n_row] t_lower;",
    "  vector[n_row] t_entry;",
    "  vector[n_row] eta;",
    "  vector[n_row] sigma;",
    "}",
    "parameters {",
    "  vector[n_tail + n_row] a;",
    "  vector[n_tail + n_row] b;",
    "}",
    "model {",
    "  for (i in 1:n_tail) {",
    "    real k = tail_k[i] * exp(a[i]);",
    "    real log_x = tail_log_x[i] + b[i];",
    "    target += upper_tail[i] ? log_gamma_surv_from_log_x(k, log_x)",
    "                       : log_gamma_cdf_from_log_x(k, log_x);",
    "  }",
    "  for (j in 1:n_row) {",
    "    real k = row_k[j] * exp(a[n_tail + j]);",
    "    real e = eta[j] + b[n_tail + j];",
    "    real aux = dist[j] == 8 ? k : sigma[j];",
    "    target += hazard[j] ? log_haz_full(dist[j], t[j], e, aux, k)",
    "      : surv_ll_status(dist[j], t[j], t_lower[j], t_entry[j], status[j],",
    "                       e, aux, k);",
    "  }",
    "}",
    sep = "\n"
  )
  file <- file.path(tempdir(), "gamma_large_shape_gradient.stan")
  writeLines(code, file)
  mod <- tryCatch(
    cmdstanr::cmdstan_model(file, include_paths = stan_source_path(),
                            quiet = TRUE),
    error = function(e) e
  )
  if (inherits(mod, "error")) {
    fail(paste("CmdStan could not build the probe:", conditionMessage(mod)))
    return(invisible())
  }
  r <- lk[rows, ]
  data <- list(n_tail = n_tail, tail_k = tl$k[tails$row],
               tail_log_x = tl$log_x[tails$row], upper_tail = tails$upper,
               n_row = n_row, dist = r$dist,
               hazard = as.integer(r$kind == "hazard"), status = r$status,
               row_k = r$k, t = r$t, t_lower = r$t_lower, t_entry = r$t_entry,
               eta = r$eta, sigma = r$sigma)
  n <- n_tail + n_row
  out <- utils::capture.output(
    diag_run <- tryCatch(
      suppressWarnings(mod$diagnose(data = data,
                                    init = list(list(a = numeric(n),
                                                     b = numeric(n))),
                                    seed = 2026, error = 1e-2)),
      error = function(e) e
    )
  )
  if (inherits(diag_run, "error")) {
    fail(paste0("diagnose failed: ", conditionMessage(diag_run), "\n",
                paste(utils::tail(out, 8L), collapse = "\n")))
    return(invisible())
  }
  g <- diag_run$gradients()$model
  expect_length(g, 2L * n)
  expected <- c(
    ifelse(tails$upper == 1L, tl$dlog_q_dlog_k[tails$row],
           tl$dlog_p_dlog_k[tails$row]),
    r$dvalue_dlog_k,
    ifelse(tails$upper == 1L, tl$dlog_q_dlog_x[tails$row],
           tl$dlog_p_dlog_x[tails$row]),
    r$dvalue_deta
  )
  expect_true(all(is.finite(g)))
  # CmdStan prints the gradient to six significant digits.
  expect_equal(g, expected, tolerance = 1e-5)
})
