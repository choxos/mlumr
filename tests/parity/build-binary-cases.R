#!/usr/bin/env Rscript
# Build the Stan data fixtures for the binary parity gate.
#
# Usage:
#   Rscript tests/parity/build-binary-cases.R OUTPUT.rds
#
# Two kinds of case:
#
# * "public": the data a two-treatment call sends to the sampler, captured from
#   the public route (set_ipd(), set_agd(), combine_data(), add_integration(),
#   mlumr()) with the sampler replaced by a capture. The 0.2.2 programs read
#   the same list, because the layout fields the current program needs were
#   added next to the fields they read. A fixture the package refuses aborts
#   the builder; nothing is skipped.
# * "layout": data for layouts no public call builds yet, assembled here from
#   index vectors: three and four treatments, patients on several treatments,
#   several studies of a treatment with their own intercepts, populations of
#   several aggregate rows. The gate compares the program with the model
#   written in R.
#
# The gate (binary-parity-gate.R) reads the result in a process that does not
# load mlumr, because cmdstanr's model methods cannot be loaded next to the
# package's own copy of TBB.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) stop("Usage: Rscript build-binary-cases.R OUTPUT.rds")
out_file <- args[[1L]]

script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
if (length(script) != 1L) stop("Run this script with Rscript.")
# Always the source tree this script sits in, never an installed copy.
pkgload::load_all(normalizePath(file.path(dirname(script), "..", "..")),
                  quiet = TRUE)

ns <- asNamespace("mlumr")
capture_backend <- function(engine, model_name, stan_data, ...) {
  stop(structure(class = c("binary_capture", "condition"),
                 list(message = "captured", call = NULL,
                      stan_data = stan_data, model_name = model_name)))
}
unlockBinding(".mlumr_fit_backend", ns)
assign(".mlumr_fit_backend", capture_backend, envir = ns)
lockBinding(".mlumr_fit_backend", ns)

capture_stan_data <- function(dat, ...) {
  res <- tryCatch(
    suppressWarnings(mlumr(dat, ..., chains = 1, iter = 2, warmup = 1,
                           refresh = 0, verbose = FALSE, seed = 2026)),
    binary_capture = function(cond) cond)
  if (!inherits(res, "binary_capture")) {
    stop("mlumr() returned without reaching the sampler.")
  }
  res
}

cases <- list()

# ---- Two-treatment cases through the public route ---------------------------

binary_data <- function(n_cov = 2L, agd_rows = 1L, n_int = 32L) {
  set.seed(2026)
  n <- 90L
  covs <- c("age", "bmi", "score")[seq_len(n_cov)]
  X <- data.frame(age = stats::rnorm(n, 0.3, 1), bmi = stats::rnorm(n, 0.1, 0.8),
                  score = stats::rnorm(n, -0.2, 1.3))
  eta <- -0.4 + 0.5 * X$age - 0.3 * X$bmi + 0.2 * X$score
  ipd <- data.frame(trt = "A", y = stats::rbinom(n, 1, stats::plogis(eta)), X)
  agd <- data.frame(trt = "B", n = c(140L, 95L), r = c(61L, 33L),
                    age_mean = c(0.1, 0.6), age_sd = c(1.1, 0.9),
                    bmi_mean = c(0.3, -0.1), bmi_sd = c(0.7, 0.9),
                    score_mean = c(0.2, -0.4), score_sd = c(1.2, 1.0))
  agd <- agd[seq_len(agd_rows), , drop = FALSE]
  ipd_obj <- set_ipd(ipd, "trt", "y", covs, family = "binomial")
  agd_obj <- set_agd(agd, "trt", family = "binomial", outcome_n = "n",
                     outcome_r = "r", cov_means = paste0(covs, "_mean"),
                     cov_sds = paste0(covs, "_sd"))
  dists <- list(age = distr(stats::qnorm, mean = age_mean, sd = age_sd),
                bmi = distr(stats::qnorm, mean = bmi_mean, sd = bmi_sd),
                score = distr(stats::qnorm, mean = score_mean, sd = score_sd))
  suppressWarnings(suppressMessages(do.call(
    add_integration,
    c(list(combine_data(ipd_obj, agd_obj), n_int = n_int, verbose = FALSE),
      dists[covs]))))
}

add_public <- function(id, model, data_args = list(), fit = list()) {
  dat <- do.call(binary_data, data_args)
  cap <- do.call(capture_stan_data, c(list(dat, model = model), fit))
  if (!identical(cap$model_name, "mlumr_binary")) {
    stop("Unexpected program for ", id, ": ", cap$model_name)
  }
  cases[[id]] <<- list(type = "public", id = id, data = cap$stan_data,
                       frozen = paste0("mlumr_binary_", model))
}

for (m in c("spfa", "relaxed")) {
  for (l in c("logit", "probit", "cloglog")) {
    add_public(sprintf("%s_%s", l, m), m, fit = list(link = l))
  }
  add_public(sprintf("logit_%s_qr", m), m, fit = list(qr = TRUE))
  add_public(sprintf("logit_%s_two_agd_rows", m), m,
             data_args = list(agd_rows = 2L))
}
add_public("logit_spfa_one_covariate", "spfa", data_args = list(n_cov = 1L))
add_public("probit_relaxed_three_covariates_qr", "relaxed",
           data_args = list(n_cov = 3L), fit = list(link = "probit", qr = TRUE))
add_public("logit_spfa_student_t_priors", "spfa",
           fit = list(prior_intercept = prior_student_t(4, 0, 5),
                      prior_beta = prior_student_t(5, 0, 1.5)))
add_public("logit_relaxed_comparator_prior", "relaxed",
           fit = list(prior_beta_comparator = prior_normal(0.2, 0.7)))
add_public("cloglog_spfa_no_center", "spfa",
           fit = list(link = "cloglog", center = FALSE))
add_public("cloglog_relaxed_two_agd_rows_qr", "relaxed",
           data_args = list(agd_rows = 2L),
           fit = list(link = "cloglog", qr = TRUE))

# ---- Layouts assembled from index vectors ------------------------------------

# One design row per predictor: an indicator for the row's intercept, then the
# covariates in the columns of the row's slope group.
design <- function(mu_idx, slope_idx, X, n_mu, n_slope) {
  n_cov <- ncol(X)
  D <- matrix(0, nrow(X), n_mu + n_slope * n_cov)
  D[cbind(seq_len(nrow(X)), mu_idx)] <- 1
  for (i in seq_len(nrow(X))) {
    D[i, n_mu + (slope_idx[i] - 1L) * n_cov + seq_len(n_cov)] <- X[i, ]
  }
  D
}

# spec fields: K (treatments), trt_of_mu (treatment of each intercept), relaxed,
# n_cov, ipd_mu (intercept of each patient), agd_mu (intercept of each
# aggregate row), pop_ipd and pop_agd (population of each patient and row; the
# default is one population of all patients and one per distinct aggregate
# intercept), effects (rows of intercept, reference, population), link, qr,
# student (Student t priors).
build_layout <- function(id, spec) {
  set.seed(2026 + length(cases))
  n_cov <- spec$n_cov
  n_mu <- length(spec$trt_of_mu)
  n_slope <- if (spec$relaxed) spec$K else 1L
  slope_of_mu <- if (spec$relaxed) spec$trt_of_mu else rep(1L, n_mu)
  nB <- n_mu + n_slope * n_cov
  n_int <- 16L
  draw_X <- function(n, shift) {
    matrix(stats::rnorm(n * n_cov, shift, 1), n, n_cov)
  }

  n_ipd <- length(spec$ipd_mu)
  X_ipd <- draw_X(n_ipd, 0.2)
  Xq_ipd <- design(spec$ipd_mu, slope_of_mu[spec$ipd_mu], X_ipd, n_mu, n_slope)
  n_agd_rows <- length(spec$agd_mu)
  X_int <- array(0, c(n_agd_rows, n_int, n_cov))
  Xq_int <- array(0, c(n_agd_rows, n_int, nB))
  for (k in seq_len(n_agd_rows)) {
    a <- spec$agd_mu[k]
    X_int[k, , ] <- draw_X(n_int, -0.1 * k)
    Xq_int[k, , ] <- design(rep(a, n_int), rep(slope_of_mu[a], n_int),
                            matrix(X_int[k, , ], n_int, n_cov), n_mu, n_slope)
  }
  n_agd <- as.integer(60L + 15L * seq_len(n_agd_rows))

  R_inv <- diag(nB)
  if (isTRUE(spec$qr)) {
    stacked <- rbind(Xq_ipd, matrix(aperm(Xq_int, c(2, 1, 3)), ncol = nB))
    R <- qr.R(qr(stacked))
    R_inv <- solve(R * sign(diag(R)) / sqrt(nrow(stacked) - 1))
    Xq_ipd <- Xq_ipd %*% R_inv
    for (k in seq_len(n_agd_rows)) Xq_int[k, , ] <- Xq_int[k, , ] %*% R_inv
  }

  pop_ipd <- spec$pop_ipd
  pop_agd <- spec$pop_agd
  if (is.null(pop_ipd)) pop_ipd <- rep(as.integer(n_ipd > 0L), n_ipd)
  if (is.null(pop_agd)) {
    pop_agd <- max(pop_ipd, 0L) + match(spec$agd_mu, unique(spec$agd_mu))
  }
  n_pop <- max(pop_ipd, pop_agd)
  effects <- spec$effects
  if (is.null(effects)) {
    pairs <- utils::combn(n_mu, 2L)
    effects <- cbind(rep(pairs[1L, ], n_pop), rep(pairs[2L, ], n_pop),
                     rep(seq_len(n_pop), each = ncol(pairs)))
  }

  student <- isTRUE(spec$student)
  data <- list(
    n_ipd = n_ipd, y_ipd = as.array(stats::rbinom(n_ipd, 1, 0.45)),
    n_cov = n_cov, X_ipd = X_ipd,
    n_agd_rows = n_agd_rows, n_agd = as.array(n_agd),
    r_agd = as.array(as.integer(round(n_agd *
                                        stats::runif(n_agd_rows, 0.2, 0.7)))),
    n_int = n_int, X_int = X_int,
    n_mu = n_mu, n_slope = n_slope, slope_of_mu = as.array(slope_of_mu),
    mu_ipd = as.array(spec$ipd_mu), mu_agd = as.array(spec$agd_mu),
    qr = as.integer(isTRUE(spec$qr)), nB = nB, Xq_ipd = Xq_ipd,
    Xq_int = Xq_int, R_inv = R_inv,
    prior_intercept_mean = 0.1, prior_intercept_sd = 4,
    prior_intercept_dist = as.integer(student), prior_intercept_df = 4,
    prior_slope_mean = matrix(seq(-0.2, 0.2, length.out = n_slope * n_cov),
                              n_slope, n_cov),
    prior_slope_sd = matrix(seq(1, 2.5, length.out = n_slope * n_cov),
                            n_slope, n_cov),
    prior_slope_dist = as.array(rep(as.integer(student), n_slope)),
    prior_slope_df = as.array(rep(5, n_slope)),
    link = match(spec$link, c("logit", "probit", "cloglog")),
    n_pop = n_pop, pop_ipd = as.array(pop_ipd), pop_agd = as.array(pop_agd),
    n_effect = nrow(effects), effect_mu = as.array(effects[, 1L]),
    effect_ref = as.array(effects[, 2L]), effect_pop = as.array(effects[, 3L]),
    n_delta = n_slope - 1L, delta_slope = as.array(seq_len(n_slope)[-1L]),
    delta_ref = as.array(rep(1L, n_slope - 1L)))
  cases[[id]] <<- list(type = "layout", id = id, data = data)
}

# Three treatments: patients on two of them, aggregate rows on two of them.
build_layout("three_treatments_spfa_logit", list(
  K = 3L, trt_of_mu = 1:3, relaxed = FALSE, n_cov = 2L, link = "logit",
  ipd_mu = rep(1:2, c(40L, 30L)), agd_mu = c(2L, 3L, 3L)))
# The same shape, relaxed: patients span two slope groups, so the fused GLM
# does not apply and the logit likelihood takes the other branch.
build_layout("three_treatments_relaxed_logit", list(
  K = 3L, trt_of_mu = 1:3, relaxed = TRUE, n_cov = 2L, link = "logit",
  ipd_mu = rep(1:2, c(40L, 30L)), agd_mu = c(2L, 3L, 3L)))
build_layout("four_treatments_relaxed_probit", list(
  K = 4L, trt_of_mu = 1:4, relaxed = TRUE, n_cov = 2L, link = "probit",
  ipd_mu = rep(c(1L, 3L), c(35L, 35L)), agd_mu = c(2L, 3L, 4L)))
build_layout("three_treatments_spfa_cloglog_student_t", list(
  K = 3L, trt_of_mu = 1:3, relaxed = FALSE, n_cov = 3L, link = "cloglog",
  student = TRUE, ipd_mu = rep(1L, 50L), agd_mu = c(2L, 3L)))
build_layout("three_treatments_relaxed_cloglog_qr", list(
  K = 3L, trt_of_mu = 1:3, relaxed = TRUE, n_cov = 2L, link = "cloglog",
  qr = TRUE, ipd_mu = rep(1:2, c(40L, 40L)), agd_mu = c(2L, 3L, 3L)))
# Two treatments, two studies each, every study with its own intercept; each
# patient study is its own population.
build_layout("study_intercepts_relaxed_logit", list(
  K = 2L, trt_of_mu = c(1L, 1L, 2L, 2L), relaxed = TRUE, n_cov = 2L,
  link = "logit", ipd_mu = rep(c(1L, 3L), c(40L, 30L)),
  agd_mu = c(2L, 4L, 4L), pop_ipd = rep(1:2, c(40L, 30L)),
  pop_agd = c(3L, 4L, 4L)))
build_layout("study_intercepts_spfa_probit_qr", list(
  K = 3L, trt_of_mu = c(1L, 2L, 2L, 3L), relaxed = FALSE, n_cov = 2L,
  link = "probit", qr = TRUE, ipd_mu = rep(1:2, c(40L, 30L)),
  agd_mu = c(3L, 4L)))
# One population of five aggregate rows from three intercepts, and patients
# that are in no population.
build_layout("pooled_aggregate_population_spfa_logit", list(
  K = 3L, trt_of_mu = 1:3, relaxed = FALSE, n_cov = 1L, link = "logit",
  ipd_mu = rep(1L, 30L), agd_mu = c(1L, 1L, 2L, 3L, 3L),
  pop_ipd = rep(0L, 30L), pop_agd = rep(1L, 5L)))
# Aggregate data alone.
build_layout("aggregate_only_spfa_logit", list(
  K = 3L, trt_of_mu = 1:3, relaxed = FALSE, n_cov = 1L, link = "logit",
  ipd_mu = integer(0), agd_mu = c(1L, 1L, 2L, 3L, 3L)))

dir.create(dirname(out_file), recursive = TRUE, showWarnings = FALSE)
saveRDS(cases, out_file)
count <- function(type) sum(vapply(cases, function(c) c$type == type, logical(1)))
cat(sprintf("Wrote %d cases (%d public, %d layout) to %s\n", length(cases),
            count("public"), count("layout"), out_file))
