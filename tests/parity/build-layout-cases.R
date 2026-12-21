#!/usr/bin/env Rscript
# Build the Stan data fixtures for the layout parity gate: the binary, normal
# and count programs, the last under its Poisson and its negative binomial
# likelihood, and the aggregate likelihoods and pairs of likelihoods the
# binary and count programs also fit: the two-parameter binomial for
# aggregate rows (binomial2, poisson_binomial2), binary data with counts
# (binomial_poisson, poisson_binomial) and the negative binomial on one side
# only (negbinomial_poisson, poisson_negbinomial), named <IPD>_<AgD>; the
# two-moment count model and the exact likelihood of binary rows
# (binomial_moments, binomial_exact, poisson_binomial_moments); and families
# ending in _strata, whose odd rows are given as strata (the normal program's
# among them).
#
# Usage:
#   Rscript tests/parity/build-layout-cases.R OUTPUT.rds
#
# Two kinds of case for each family:
#
# * "public": the data a two-treatment call sends to the sampler, captured from
#   the public route (set_ipd(), set_agd(), combine_data(), add_integration(),
#   mlumr()) with the sampler replaced by a capture. The 0.2.2 programs read
#   the same list, because the layout fields the current programs need were
#   added next to the fields they read. The negative binomial family has no
#   0.2.2 program, so its cases carry no `frozen` name and the gate compares
#   them with the model written in R. A fixture the package refuses aborts
#   the builder; nothing is skipped.
# * "layout": data for layouts no public call builds yet. Some are assembled
#   here from index vectors: three and four treatments, patients on several
#   treatments, several studies of a treatment with their own intercepts,
#   populations of several aggregate rows. The "net_" ones are built by the
#   package's layout, design and QR code from data of nine studies: slopes
#   relaxed for some covariates only, slope classes, treatment intercepts
#   under QR, and hierarchical intercepts with and without QR. The gate
#   compares the program with the model written in R.
#
# The gate (layout-parity-gate.R) reads the result in a process that does not
# load mlumr, because cmdstanr's model methods cannot be loaded next to the
# package's own copy of TBB.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) stop("Usage: Rscript build-layout-cases.R OUTPUT.rds")
out_file <- args[[1L]]

script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
if (length(script) != 1L) stop("Run this script with Rscript.")
# Always the source tree this script sits in, never an installed copy.
pkgload::load_all(normalizePath(file.path(dirname(script), "..", "..")),
                  quiet = TRUE)

ns <- asNamespace("mlumr")
capture_backend <- function(engine, model_name, stan_data, ...) {
  stop(structure(class = c("layout_capture", "condition"),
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
    layout_capture = function(cond) cond)
  if (!inherits(res, "layout_capture")) {
    stop("mlumr() returned without reaching the sampler.")
  }
  res
}

# The cases of the family being built; `all_cases` collects every family's
# under <family>_<id>.
family <- NULL
cases <- list()
all_cases <- list()
programs <- c(binomial = "mlumr_binary", normal = "mlumr_normal",
              poisson = "mlumr_poisson", negbinomial = "mlumr_poisson",
              binomial2 = "mlumr_binary", binomial_poisson = "mlumr_binary",
              poisson_binomial = "mlumr_poisson",
              poisson_binomial2 = "mlumr_poisson",
              negbinomial_poisson = "mlumr_poisson",
              poisson_negbinomial = "mlumr_poisson",
              binomial_moments = "mlumr_binary",
              binomial_exact = "mlumr_binary",
              poisson_binomial_moments = "mlumr_poisson",
              poisson_binomial_exact = "mlumr_poisson")
# The families with some aggregate rows given as strata: the program of the
# family without the suffix.
strata_families <- c("binomial_strata", "binomial2_strata",
                     "binomial_poisson_strata", "poisson_strata",
                     "negbinomial_strata", "poisson_binomial2_strata",
                     "binomial_moments_strata", "binomial_exact_strata",
                     "poisson_binomial_exact_strata", "normal_strata")
base_family <- function(f) sub("_strata$", "", f)
programs <- c(programs, stats::setNames(programs[base_family(strata_families)],
                                        strata_families))
links <- list(binomial = c("logit", "probit", "cloglog"),
              normal = c("identity", "log"), poisson = "log",
              negbinomial = "log")
links <- c(links, list(binomial2 = links$binomial,
                        binomial_poisson = links$binomial,
                        poisson_binomial = "log", poisson_binomial2 = "log",
                        negbinomial_poisson = "log",
                        poisson_negbinomial = "log",
                        binomial_moments = links$binomial,
                        binomial_exact = links$binomial,
                        poisson_binomial_moments = "log",
                        poisson_binomial_exact = "log"))
links <- c(links, stats::setNames(links[base_family(strata_families)],
                                  strata_families))
# The families a 0.2.2 program fits.
has_frozen <- function() family %in% c("binomial", "normal", "poisson")
start_family <- function(name) {
  family <<- name
  cases <<- list()
}
end_family <- function() {
  names(cases) <- paste0(family, "_", names(cases))
  all_cases <<- c(all_cases, cases)
}

# ---- Two-treatment cases through the public route ---------------------------

# Patients on treatment A and one or two aggregate rows on treatment B, with
# an outcome of the family being built. The second aggregate row has its own
# sample size and exposure, so a population of both rows is not their plain
# average. Count rows declare `rate_row_weights = "exposure"`, the weighting
# 0.2.2 fitted, unless `patients`, which gives their sizes and weighs the
# rows by them.
public_data <- function(n_cov = 2L, agd_rows = 1L, n_int = 32L,
                        patients = FALSE) {
  set.seed(2026)
  n <- 90L
  covs <- c("age", "bmi", "score")[seq_len(n_cov)]
  X <- data.frame(age = stats::rnorm(n, 0.3, 1), bmi = stats::rnorm(n, 0.1, 0.8),
                  score = stats::rnorm(n, -0.2, 1.3))
  eta <- -0.4 + 0.5 * X$age - 0.3 * X$bmi + 0.2 * X$score
  agd <- data.frame(trt = "B", n = c(140L, 95L),
                    age_mean = c(0.1, 0.6), age_sd = c(1.1, 0.9),
                    bmi_mean = c(0.3, -0.1), bmi_sd = c(0.7, 0.9),
                    score_mean = c(0.2, -0.4), score_sd = c(1.2, 1.0))
  ipd <- data.frame(trt = "A", X)
  ipd_args <- list()
  if (family == "binomial") {
    ipd$y <- stats::rbinom(n, 1, stats::plogis(eta))
    agd$r <- c(61L, 33L)
    agd_args <- list(outcome_n = "n", outcome_r = "r")
  } else if (family == "normal") {
    # Positive, so that the same data serve the log link.
    ipd$y <- exp(0.3 * eta) + stats::rnorm(n, 0, 0.25)
    agd$y <- c(1.05, 0.82)
    agd$se <- c(0.04, 0.06)
    agd_args <- list(outcome_n = "n", outcome_mean = "y", outcome_se = "se")
  } else {
    ipd$E <- stats::runif(n, 0.5, 2.5)
    ipd$y <- if (family == "poisson") {
      stats::rpois(n, ipd$E * exp(eta))
    } else {
      stats::rnbinom(n, size = 1.5, mu = ipd$E * exp(eta))
    }
    agd$r <- c(88L, 41L)
    agd$E <- c(131.5, 72.25)
    ipd_args <- list(exposure = "E")
    agd_args <- list(outcome_r = "r", outcome_E = "E",
                     rate_row_weights = if (patients) "patients" else "exposure")
    # The patients behind each row, which the negative binomial reads, and
    # the rows' weights under "patients".
    if (family == "negbinomial" || patients) agd_args$outcome_n <- "n"
  }
  agd <- agd[seq_len(agd_rows), , drop = FALSE]
  ipd_obj <- do.call(set_ipd, c(list(ipd, "trt", "y", covs, family = family),
                                ipd_args))
  agd_obj <- do.call(set_agd, c(
    list(agd, "trt", family = family, cov_means = paste0(covs, "_mean"),
         cov_sds = paste0(covs, "_sd")),
    agd_args))
  dists <- list(age = distr(stats::qnorm, mean = age_mean, sd = age_sd),
                bmi = distr(stats::qnorm, mean = bmi_mean, sd = bmi_sd),
                score = distr(stats::qnorm, mean = score_mean, sd = score_sd))
  suppressWarnings(suppressMessages(do.call(
    add_integration,
    c(list(combine_data(ipd_obj, agd_obj), n_int = n_int, verbose = FALSE,
           construction = "legacy"),
      dists[covs]))))
}

# `frozen = FALSE` compares a case of a family 0.2.2 fitted with the R
# reference, for data 0.2.2 could not weigh.
add_public <- function(id, model, data_args = list(), fit = list(),
                       frozen = TRUE) {
  dat <- do.call(public_data, data_args)
  cap <- do.call(capture_stan_data, c(list(dat, model = model), fit))
  if (!identical(cap$model_name, programs[[family]])) {
    stop("Unexpected program for ", id, ": ", cap$model_name)
  }
  cases[[id]] <<- list(type = "public", family = family,
                       id = paste0(family, "_", id), data = cap$stan_data,
                       frozen = if (frozen && has_frozen()) {
                         paste0(programs[[family]], "_", model)
                       })
}

# The public cases of one family: every link under both models, QR, two
# aggregate rows, one and three covariates, Student t priors, a comparator
# slope prior and no centering. `first` and `last` are the family's first and
# last link.
public_cases <- function() {
  first <- links[[family]][1L]
  last <- utils::tail(links[[family]], 1L)
  for (m in c("spfa", "relaxed")) {
    for (l in links[[family]]) {
      add_public(sprintf("%s_%s", l, m), m, fit = list(link = l))
    }
    add_public(sprintf("%s_%s_qr", first, m), m, fit = list(qr = TRUE))
    add_public(sprintf("%s_%s_two_agd_rows", first, m), m,
               data_args = list(agd_rows = 2L))
  }
  add_public(sprintf("%s_spfa_one_covariate", first), "spfa",
             data_args = list(n_cov = 1L))
  second <- links[[family]][min(2L, length(links[[family]]))]
  add_public(sprintf("%s_relaxed_three_covariates_qr", second), "relaxed",
             data_args = list(n_cov = 3L), fit = list(link = second, qr = TRUE))
  add_public(sprintf("%s_spfa_student_t_priors", first), "spfa",
             fit = list(prior_intercept = prior_student_t(4, 0, 5),
                        prior_beta = prior_student_t(5, 0, 1.5)))
  add_public(sprintf("%s_relaxed_comparator_prior", first), "relaxed",
             fit = list(prior_beta_comparator = prior_normal(0.2, 0.7)))
  add_public(sprintf("%s_spfa_no_center", last), "spfa",
             fit = list(link = last, center = FALSE))
  add_public(sprintf("%s_relaxed_two_agd_rows_qr", last), "relaxed",
             data_args = list(agd_rows = 2L), fit = list(link = last, qr = TRUE))
}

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

# The outcome fields of the family being built. Aggregate rows get unequal
# sample sizes and exposures, and patients unequal exposures, so that a
# dropped weight or offset changes the result. The priors of the residual SD
# and of the negative binomial dispersion rotate through their three
# distributions, with a location away from zero.
#
# The aggregate likelihood and the side of the negative binomial are the
# switches of the program; a binary side paired with counts carries the
# follow-up time of each patient or row. The two-parameter binomial is given
# events below a third of each row, so that no row has more events than the
# size of its binomial at the gate's points.
outcome_fields <- function(n_ipd, n_agd_rows, student) {
  family <- base_family(family)
  n_agd <- as.integer(60L + 15L * seq_len(n_agd_rows))
  binary_codes <- c(binomial = 1L, binomial2 = 2L, binomial_moments = 5L,
                    binomial_exact = 6L)
  if (family %in% names(binary_codes)) {
    two <- family == "binomial2"
    y_ipd <- stats::rbinom(n_ipd, 1, 0.45)
    share <- stats::runif(n_agd_rows, 0.2, 0.7) / if (two) 3 else 1
    return(list(y_ipd = as.array(y_ipd), n_agd = as.array(n_agd),
                r_agd = as.array(as.integer(round(n_agd * share))),
                agd_family = binary_codes[[family]],
                E_agd = as.array(numeric(0)),
                agd_target_weight = as.array(numeric(0)),
                follow_up_ipd = as.array(numeric(0))))
  }
  if (family == "binomial_poisson") {
    E_agd <- stats::runif(n_agd_rows, 40, 120)
    return(list(
      y_ipd = as.array(stats::rbinom(n_ipd, 1, 0.45)),
      n_agd = as.array(integer(0)),
      r_agd = as.array(stats::rpois(n_agd_rows, 0.9 * E_agd)),
      agd_family = 3L, E_agd = as.array(E_agd),
      # The rows' weights in their populations: their exposures, as the
      # public route sends them.
      agd_target_weight = as.array(E_agd),
      follow_up_ipd = as.array(stats::runif(n_ipd, 0.3, 3))))
  }
  if (family == "normal") {
    return(list(
      y_ipd = as.array(stats::rnorm(n_ipd, 1.2, 0.8)),
      y_agd = as.array(stats::runif(n_agd_rows, 0.8, 1.8)),
      se_agd = as.array(stats::runif(n_agd_rows, 0.05, 0.2)),
      agd_weight = as.array(as.numeric(n_agd)),
      prior_sigma_location = 0.4, prior_sigma_scale = 1.5,
      prior_sigma_dist = if (student) 1L else c(0L, 2L)[length(cases) %% 2L + 1L],
      prior_sigma_df = 4))
  }
  E_ipd <- stats::runif(n_ipd, 0.5, 2.5)
  E_agd <- stats::runif(n_agd_rows, 40, 120)
  ipd_overdispersed <- family %in% c("negbinomial", "negbinomial_poisson")
  agd_family <- c(negbinomial = 4L, poisson_negbinomial = 4L, poisson = 3L,
                  negbinomial_poisson = 3L, poisson_binomial = 1L,
                  poisson_binomial2 = 2L, poisson_binomial_moments = 5L,
                  poisson_binomial_exact = 6L)[[family]]
  overdispersed <- ipd_overdispersed || agd_family == 4L
  fields <- list(y_ipd = as.array(stats::rpois(n_ipd, 1.2 * E_ipd)),
                 E_ipd = as.array(E_ipd),
                 r_agd = as.array(stats::rpois(n_agd_rows, 0.9 * E_agd)),
                 E_agd = as.array(E_agd),
                 overdispersed = as.integer(overdispersed),
                 ipd_overdispersed = as.integer(ipd_overdispersed),
                 agd_family = agd_family,
                 n_agd = as.array(integer(0)),
                 follow_up_agd = as.array(numeric(0)),
                 # Empty unless the aggregate rows are negative binomial.
                 n_agd_patients = as.array(if (agd_family == 4L) {
                   as.numeric(n_agd)
                 } else {
                   numeric(0)
                 }),
                 prior_aux_location = 0.3, prior_aux_scale = 0.8,
                 prior_aux_dist = if (student) 1L else c(0L, 2L)[length(cases) %% 2L + 1L],
                 prior_aux_df = 4)
  if (agd_family %in% c(1L, 2L, 5L, 6L)) {
    # Binary rows: events among n_agd patients by each row's follow-up time,
    # whose exposure n_agd * follow-up weights the row in its population.
    follow_up <- stats::runif(n_agd_rows, 0.5, 3)
    fields$n_agd <- as.array(n_agd)
    share <- stats::runif(n_agd_rows, 0.2, 0.7) / if (agd_family == 2L) 3 else 1
    fields$r_agd <- as.array(as.integer(round(n_agd * share)))
    fields$follow_up_agd <- as.array(follow_up)
    fields$E_agd <- as.array(n_agd * follow_up)
  }
  # The rows' weights in their populations: their exposures, as the public
  # route sends them.
  fields$agd_target_weight <- fields$E_agd
  fields
}

# The strata of the aggregate rows: none, unless the family is one of
# `strata_families`. There the first, third, ... rows are given as strata:
# the row's patients (n_agd, the negative binomial's n_agd_patients, or
# 60 + 15 k, the size outcome_fields() gave row k) in whole counts at its
# points, a third
# of the points with count 0. The other rows keep equal weights.
strata_fields <- function(d) {
  n_rows <- d$n_agd_rows
  if (!family %in% strata_families) {
    return(list(weighted = 0L, stratified = as.array(integer(0)),
                c_int = matrix(integer(0), 0L, d$n_int)))
  }
  # Exact names: `d$n_agd` would match `n_agd_rows` where `n_agd` is absent.
  sizes <- if (length(d[["n_agd"]])) {
    d[["n_agd"]]
  } else if (length(d[["n_agd_patients"]])) {
    d[["n_agd_patients"]]
  } else {
    60L + 15L * seq_len(n_rows)
  }
  stratified <- as.integer(seq_len(n_rows) %% 2L == 1L)
  c_int <- matrix(0L, n_rows, d$n_int)
  for (k in which(stratified == 1L)) {
    p <- stats::runif(d$n_int)
    p[seq(2L, d$n_int, by = 3L)] <- 0
    c_int[k, ] <- as.integer(stats::rmultinom(1L, sizes[k], p))
  }
  list(weighted = 1L, stratified = as.array(stratified), c_int = c_int)
}

# The exact likelihood reads a row without strata as the binomial at its
# averaged probability, which mlumr() accepts only for a row whose patients
# share one profile: in the families of the exact likelihood, every point of
# such a row is its first.
homogeneous_fallback <- function(d) {
  if (!base_family(family) %in% c("binomial_exact", "poisson_binomial_exact")) {
    return(d)
  }
  flat <- if (length(d$stratified)) which(d$stratified == 0L) else
    seq_len(d$n_agd_rows)
  for (k in flat) {
    d$X_int[k, , ] <- rep(d$X_int[k, 1L, ], each = d$n_int)
    d$Xq_int[k, , ] <- rep(d$Xq_int[k, 1L, ], each = d$n_int)
  }
  d
}

# spec fields: K (treatments), trt_of_mu (treatment of each intercept), relaxed,
# n_cov, ipd_mu (intercept of each patient), agd_mu (intercept of each
# aggregate row), pop_ipd and pop_agd (population of each patient and row; the
# default is one population of all patients and one per distinct aggregate
# intercept), effects (rows of intercept, reference, population), link, qr,
# student (Student t priors), edit (a function of the data list, applied
# last), points (unconstrained points the case is also evaluated at).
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
  data <- c(
    list(n_ipd = n_ipd, n_cov = n_cov, X_ipd = X_ipd, n_agd_rows = n_agd_rows),
    outcome_fields(n_ipd, n_agd_rows, student),
    list(
      n_int = n_int, X_int = X_int,
      n_mu = n_mu, n_slope = n_slope, slope_of_mu = as.array(slope_of_mu),
      mu_ipd = as.array(spec$ipd_mu), mu_agd = as.array(spec$agd_mu),
      n_slope_par = n_slope * n_cov,
      slope_map = matrix(seq_len(n_slope * n_cov), n_slope, n_cov, byrow = TRUE),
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
      link = match(spec$link, links[[family]]),
      n_pop = n_pop, pop_ipd = as.array(pop_ipd), pop_agd = as.array(pop_agd),
      n_effect = nrow(effects), effect_mu = as.array(effects[, 1L]),
      effect_ref = as.array(effects[, 2L]), effect_pop = as.array(effects[, 3L]),
      n_delta = n_slope - 1L, delta_slope = as.array(seq_len(n_slope)[-1L]),
      delta_ref = as.array(rep(1L, n_slope - 1L))),
    hierarchical_fields(spec$K, spec$trt_of_mu))
  data <- homogeneous_fallback(c(data, strata_fields(data)))
  # The binary program's joint arm fields, empty: these data have none. Its
  # data are those with an AgD likelihood code and no patient exposure (the
  # count program sends `E_ipd`, the normal program no code), which every
  # caller of this builder has, whatever else it defines.
  if (!is.null(data$agd_family) && is.null(data$E_ipd)) {
    data <- ns$.joint_stan_fields(data, NULL, NULL)
  }
  if (!is.null(spec$edit)) data <- spec$edit(data)
  cases[[id]] <<- list(type = "layout", family = family,
                       id = paste0(family, "_", id), data = data,
                       points = spec$points)
}

# The hierarchical intercept fields: placeholders that are not read, unless
# `het_dist` is given. The treatment differences get a prior away from zero,
# and the between-study SD a prior with location 0.2 of family `het_dist`.
hierarchical_fields <- function(n_trt, trt_of_mu, het_dist = NULL,
                                student = FALSE) {
  on <- !is.null(het_dist)
  list(hierarchical = as.integer(on), n_trt = as.integer(n_trt),
       trt_of_mu = as.array(as.integer(trt_of_mu)),
       prior_trt_mean = if (on) 0.4 else 0, prior_trt_sd = if (on) 1.5 else 1,
       prior_trt_dist = as.integer(on && student), prior_trt_df = 4,
       prior_het_location = if (on) 0.2 else 0,
       prior_het_scale = if (on) 0.8 else 1,
       prior_het_dist = if (on) as.integer(het_dist) else 0L,
       prior_het_df = 3)
}

# The nine layouts, each built once per family under the link named for it.
layout_cases <- function(link) {
  add <- function(shape, suffix = NULL, ...) {
    l <- link[[length(cases) - n_public + 1L]]
    build_layout(paste(c(shape, l, suffix), collapse = "_"),
                 list(link = l, ...))
  }
  n_public <- length(cases)
  # Three treatments: patients on two of them, aggregate rows on two of them.
  add("three_treatments_spfa", K = 3L, trt_of_mu = 1:3, relaxed = FALSE,
      n_cov = 2L, ipd_mu = rep(1:2, c(40L, 30L)), agd_mu = c(2L, 3L, 3L))
  # The same shape, relaxed: patients span two slope groups, so the fused GLM
  # does not apply and the likelihood takes the other branch.
  add("three_treatments_relaxed", K = 3L, trt_of_mu = 1:3, relaxed = TRUE,
      n_cov = 2L, ipd_mu = rep(1:2, c(40L, 30L)), agd_mu = c(2L, 3L, 3L))
  add("four_treatments_relaxed", K = 4L, trt_of_mu = 1:4, relaxed = TRUE,
      n_cov = 2L, ipd_mu = rep(c(1L, 3L), c(35L, 35L)), agd_mu = c(2L, 3L, 4L))
  add("three_treatments_spfa", "student_t", K = 3L, trt_of_mu = 1:3,
      relaxed = FALSE, n_cov = 3L, student = TRUE, ipd_mu = rep(1L, 50L),
      agd_mu = c(2L, 3L))
  add("three_treatments_relaxed", "qr", K = 3L, trt_of_mu = 1:3, relaxed = TRUE,
      n_cov = 2L, qr = TRUE, ipd_mu = rep(1:2, c(40L, 40L)),
      agd_mu = c(2L, 3L, 3L))
  # Two treatments, two studies each, every study with its own intercept; each
  # patient study is its own population.
  add("study_intercepts_relaxed", K = 2L, trt_of_mu = c(1L, 1L, 2L, 2L),
      relaxed = TRUE, n_cov = 2L, ipd_mu = rep(c(1L, 3L), c(40L, 30L)),
      agd_mu = c(2L, 4L, 4L), pop_ipd = rep(1:2, c(40L, 30L)),
      pop_agd = c(3L, 4L, 4L))
  add("study_intercepts_spfa", "qr", K = 3L, trt_of_mu = c(1L, 2L, 2L, 3L),
      relaxed = FALSE, n_cov = 2L, qr = TRUE, ipd_mu = rep(1:2, c(40L, 30L)),
      agd_mu = c(3L, 4L))
  # One population of five aggregate rows from three intercepts, and patients
  # that are in no population.
  add("pooled_aggregate_population_spfa", K = 3L, trt_of_mu = 1:3,
      relaxed = FALSE, n_cov = 1L, ipd_mu = rep(1L, 30L),
      agd_mu = c(1L, 1L, 2L, 3L, 3L), pop_ipd = rep(0L, 30L),
      pop_agd = rep(1L, 5L))
  # Aggregate data alone.
  add("aggregate_only_spfa", K = 3L, trt_of_mu = 1:3, relaxed = FALSE,
      n_cov = 1L, ipd_mu = integer(0), agd_mu = c(1L, 1L, 2L, 3L, 3L))
}

# Two populations of two aggregate rows each, whose target weights are the
# rows' sizes and not their exposures (`rate_row_weights = "patients"`), so
# that weights by exposure, equal weights or the other population's weights
# each move the estimands. Built after a family's other cases, whose seeds it
# leaves as they were.
patients_case <- function(link) {
  edit <- function(d) {
    d$agd_target_weight <- as.array(c(30, 90, 100, 40))
    d
  }
  build_layout(paste0("two_pooled_populations_patients_relaxed_", link),
               list(link = link, K = 3L, trt_of_mu = 1:3, relaxed = TRUE,
                    n_cov = 2L, ipd_mu = rep(1L, 40L),
                    agd_mu = c(2L, 2L, 3L, 3L), edit = edit))
}

# ---- Network layouts built by the package ------------------------------------

# Three treatments in nine studies, three of each treatment, with two
# continuous covariates. The outcomes of these data are not read: the cases
# take synthetic outcomes from outcome_fields(), as the index-vector cases do.
#
#   A  S1 patient-level 60, S2 patient-level 40, S3 aggregate 2 rows
#   B  S4 patient-level 50, S5 aggregate 1 row,  S6 aggregate 2 rows
#   C  S7 aggregate 3 rows, S8 aggregate 2 rows, S9 aggregate 1 row
network_cache <- new.env()
network_data <- function() {
  if (!is.null(network_cache$made)) return(network_cache$made)
  local({
    set.seed(2026)
    ipd_of <- function(trt, study, n, shift) {
      df <- data.frame(trt = trt, study = study,
                       x1 = stats::rnorm(n, shift, 1),
                       x2 = stats::rnorm(n, -shift, 0.8))
      df$y <- stats::rbinom(n, 1, 0.4)
      set_ipd(df, "trt", "y", c("x1", "x2"), study = "study")
    }
    agd_of <- function(trt, study, x1, x2) {
      k <- length(x1)
      df <- data.frame(trt = trt, study = study, n = 40L + 10L * seq_len(k),
                       r = 12L + 3L * seq_len(k), x1_mean = x1, x1_sd = 0.9,
                       x2_mean = x2, x2_sd = 0.7)
      set_agd(df, "trt", outcome_n = "n", outcome_r = "r",
              cov_means = c("x1_mean", "x2_mean"),
              cov_sds = c("x1_sd", "x2_sd"), study = "study")
    }
    ipd <- list(ipd_of("A", "S1", 60L, 0.2), ipd_of("A", "S2", 40L, -0.3),
                ipd_of("B", "S4", 50L, 0.5))
    agd <- list(agd_of("A", "S3", c(-0.4, 0.6), c(0.3, -0.2)),
                agd_of("B", "S5", 0.1, 0.4),
                agd_of("B", "S6", c(0.8, -0.5), c(-0.6, 0.2)),
                agd_of("C", "S7", c(-0.9, 0.2, 1.1), c(0.5, -0.4, 0.1)),
                agd_of("C", "S8", c(0.7, -0.6), c(0.2, 0.9)),
                agd_of("C", "S9", 0.3, -0.3))
    dat <- combine_data(ipd = ipd, agd = agd)
    x1 <- distr(stats::qnorm, mean = x1_mean, sd = x1_sd)
    x2 <- distr(stats::qnorm, mean = x2_mean, sd = x2_sd)
    integrated <- suppressWarnings(add_integration(dat, n_int = 16L, x1 = x1,
                                                   x2 = x2, verbose = FALSE,
                                                   construction = "legacy"))
    network_cache$made <- integrated
    integrated
  })
}
slope_class_k <- c(A = "k1", B = "k2", C = "k2")

# A case from the network data: the layout from .build_layout(), the design
# from .mlumr_qr_design() and the layout fields from .layout_stan_fields().
# Slope priors differ by parameter, and groups that share a slope share its
# prior, as the package requires. The builder adds effects (in every study
# population, the first intercept of treatments 2 and 3 against the first of
# treatment 1) and deltas (every slope group against group 1), which the
# layout of this shape does not report.
build_network <- function(id, link, model, relax = NULL, slope_class = NULL,
                          intercepts = "study", qr = FALSE, student = FALSE,
                          het_dist = NULL) {
  dat <- network_data()
  set.seed(2026 + length(cases))
  layout <- ns$.build_layout(dat, model = model, intercepts = intercepts,
                             slope_class = slope_class, relax = relax)
  X_ipd <- as.matrix(dat$ipd$data[, dat$covariates])
  sd <- ns$.mlumr_qr_design(list(X_ipd = X_ipd, X_int = dat$integration_points),
                            layout, qr = qr)
  fields <- ns$.layout_stan_fields(layout)
  n_slope <- layout$n_slope
  n_cov <- layout$n_cov
  map <- unname(layout$slope_map)
  par_mean <- seq(-0.3, 0.3, length.out = layout$n_slope_par)
  par_sd <- seq(1, 2.5, length.out = layout$n_slope_par)
  priors <- list(prior_slope_mean = matrix(par_mean[map], n_slope, n_cov),
                 prior_slope_sd = matrix(par_sd[map], n_slope, n_cov),
                 prior_slope_dist = as.array(rep(as.integer(student), n_slope)),
                 prior_slope_df = as.array(rep(5, n_slope)))
  ns$.check_shared_slope_priors(layout, priors)

  mu <- layout$mu
  first <- vapply(1:3, function(t) min(mu$mu[mu$trt == t]), numeric(1))
  n_pop <- layout$n_pop
  effects <- cbind(rep(first[2:3], n_pop), first[1L],
                   rep(seq_len(n_pop), each = 2L))
  n_agd_rows <- length(layout$mu_agd)
  added <- c("n_effect", "effect_mu", "effect_ref", "effect_pop", "n_delta",
             "delta_slope", "delta_ref", "hierarchical", "n_trt", "trt_of_mu")
  hier <- hierarchical_fields(fields$n_trt, fields$trt_of_mu,
                              if (fields$hierarchical == 1L) het_dist, student)
  data <- c(list(n_ipd = nrow(X_ipd), n_cov = n_cov, X_ipd = X_ipd,
                 n_agd_rows = n_agd_rows),
            outcome_fields(nrow(X_ipd), n_agd_rows, student),
            list(n_int = dim(dat$integration_points)[2L],
                 X_int = dat$integration_points),
            sd[c("qr", "nB", "Xq_ipd", "Xq_int", "R_inv")],
            fields[setdiff(names(fields), added)], hier, priors,
            list(prior_intercept_mean = 0.1, prior_intercept_sd = 4,
                 prior_intercept_dist = as.integer(student),
                 prior_intercept_df = 4, link = match(link, links[[family]]),
                 n_effect = nrow(effects),
                 effect_mu = as.array(as.integer(effects[, 1L])),
                 effect_ref = as.array(as.integer(effects[, 2L])),
                 effect_pop = as.array(as.integer(effects[, 3L])),
                 n_delta = n_slope - 1L,
                 delta_slope = as.array(seq_len(n_slope)[-1L]),
                 delta_ref = as.array(rep(1L, n_slope - 1L))))
  data <- homogeneous_fallback(c(data, strata_fields(data)))
  # The binary program's joint arm fields, empty: these data have none. Its
  # data are those with an AgD likelihood code and no patient exposure (the
  # count program sends `E_ipd`, the normal program no code), which every
  # caller of this builder has, whatever else it defines.
  if (!is.null(data$agd_family) && is.null(data$E_ipd)) {
    data <- ns$.joint_stan_fields(data, NULL, NULL)
  }
  cases[[id]] <<- list(type = "layout", family = family,
                       id = paste0(family, "_", id), data = data)
}

# The network cases of one family; `link` gives the link of each, in order.
network_cases <- function(link) {
  build_network(paste0("net_partial_relax_", link[[1L]]), link[[1L]],
                "relaxed", relax = "x1")
  build_network(paste0("net_slope_class_qr_", link[[2L]]), link[[2L]],
                "relaxed", slope_class = slope_class_k,
                intercepts = "treatment", qr = TRUE)
  build_network(paste0("net_class_partial_", link[[3L]]), link[[3L]],
                "relaxed", relax = "x1", slope_class = slope_class_k)
  # Hierarchical intercepts. The between-study SD prior is a half Student t,
  # a half normal and an exponential in turn.
  build_network(paste0("net_hier_spfa_", link[[4L]]), link[[4L]], "spfa",
                intercepts = "hierarchical", student = TRUE, het_dist = 1L)
  build_network(paste0("net_hier_partial_relax_qr_", link[[5L]]), link[[5L]],
                "relaxed", relax = "x1", intercepts = "hierarchical",
                qr = TRUE, het_dist = 0L)
  build_network(paste0("net_hier_class_", link[[6L]]), link[[6L]], "relaxed",
                slope_class = slope_class_k, intercepts = "hierarchical",
                het_dist = 2L)
}

# ---- The families ------------------------------------------------------------

start_family("binomial")
public_cases()
layout_cases(c("logit", "logit", "probit", "cloglog", "cloglog", "logit",
               "probit", "logit", "logit"))
network_cases(c("logit", "cloglog", "logit", "logit", "logit", "logit"))
end_family()

start_family("normal")
public_cases()
# The residual SD prior: half Student t and exponential next to the default.
add_public("identity_spfa_student_t_sigma", "spfa",
           fit = list(prior_sigma = prior_student_t(4, 0, 2)))
add_public("log_relaxed_exponential_sigma", "relaxed",
           fit = list(link = "log", prior_sigma = prior_exponential(2)))
# Both links meet the populations of several aggregate rows: the weighted
# mean under the identity link and its logarithmic form under the log link.
layout_cases(c("identity", "identity", "log", "log", "identity", "identity",
               "log", "identity", "log"))
network_cases(c("identity", "log", "identity", "identity", "identity", "log"))
end_family()

start_family("poisson")
public_cases()
layout_cases(rep("log", 9L))
network_cases(rep("log", 6L))
# Rows weighted by their sizes through the public route, which 0.2.2 did not
# fit.
add_public("log_relaxed_two_agd_rows_patients", "relaxed",
           data_args = list(agd_rows = 2L, patients = TRUE), frozen = FALSE)
patients_case("log")
end_family()

start_family("negbinomial")
public_cases()
# The dispersion prior: half Student t and exponential next to the default.
add_public("log_spfa_student_t_dispersion", "spfa",
           fit = list(prior_aux = prior_student_t(4, 0, 0.7)))
add_public("log_relaxed_exponential_dispersion", "relaxed",
           fit = list(prior_aux = prior_exponential(2)))
layout_cases(rep("log", 9L))
network_cases(rep("log", 6L))
end_family()

# The two-parameter binomial under every link.
start_family("binomial2")
layout_cases(c("logit", "logit", "probit", "cloglog", "cloglog", "logit",
               "probit", "logit", "cloglog"))
network_cases(c("logit", "cloglog", "probit", "logit", "cloglog", "logit"))
end_family()

# Binary data paired with counts: the complementary log-log link.
start_family("binomial_poisson")
layout_cases(rep("cloglog", 9L))
network_cases(rep("cloglog", 6L))
patients_case("cloglog")
end_family()

for (f in c("poisson_binomial", "poisson_binomial2", "negbinomial_poisson",
            "poisson_negbinomial", "poisson_binomial_moments")) {
  start_family(f)
  layout_cases(rep("log", 9L))
  network_cases(rep("log", 6L))
  end_family()
}

# A row of two patients whose first point is far from its others, so that
# its variance is below the floor of its mean, where the moment model is
# k + Bernoulli(h): a case of one covariate, without QR, whose design column
# of that covariate follows the point.
floor_case <- function(link) {
  edit <- function(d) {
    x <- c(200, rep(-200, d$n_int - 1L))
    d$X_int[1L, , 1L] <- x
    d$Xq_int[1L, , d$n_mu + 1L] <- x
    d$n_agd[1L] <- 2L
    # One event lies in the floor's support under a slope of either sign.
    d$r_agd[1L] <- 1L
    d
  }
  build_layout(paste0("floor_row_spfa_", link),
               list(link = link, K = 2L, trt_of_mu = 1:2, relaxed = FALSE,
                    n_cov = 1L, ipd_mu = rep(1L, 30L), agd_mu = c(2L, 2L),
                    edit = edit))
}

# A row of two patients, given as strata at x = 1 and x = -1 (padding
# repeats the second), with both events, read at three more points of
# (intercept of treatment A, intercept of treatment B, slope): risks of
# logit -0.75 and 0.75, whose expected count 1 is whole (h = 0); two risks
# near zero (logit -21 and -31); and one risk near one beside one near zero
# (logit 10 and -30). Two moments fix the law of two patients, so the model
# is the exact law there.
two_patient_case <- function(id = "two_patients_spfa_logit", r = 2L,
                             points = list(c(0, 0, 0.75), c(0, -26, 5),
                                           c(0, -10, 20))) {
  edit <- function(d) {
    x <- c(1, rep(-1, d$n_int - 1L))
    d$X_int[1L, , 1L] <- x
    d$Xq_int[1L, , d$n_mu + 1L] <- x
    d$n_agd[1L] <- 2L
    d$r_agd[1L] <- r
    c(d[setdiff(names(d), c("weighted", "stratified", "c_int"))],
      list(weighted = 1L, stratified = as.array(1L),
           c_int = matrix(c(1L, 1L, integer(d$n_int - 2L)), 1L)))
  }
  build_layout(id,
               list(link = "logit", K = 2L, trt_of_mu = 1:2,
                    relaxed = FALSE, n_cov = 1L, ipd_mu = rep(1L, 30L),
                    agd_mu = 2L, edit = edit, points = points))
}

# The two-moment count model and the exact likelihood without strata (every
# row then reads the binomial at its averaged probability), under every link.
for (f in c("binomial_moments", "binomial_exact")) {
  start_family(f)
  layout_cases(c("logit", "logit", "probit", "cloglog", "cloglog", "logit",
                 "probit", "logit", "cloglog"))
  network_cases(c("logit", "cloglog", "probit", "logit", "cloglog", "logit"))
  if (f == "binomial_moments") {
    floor_case("logit")
    two_patient_case()
    # Both patients near certain events and none observed: the mean rounds
    # to a whole number (logits 40 and 80, then 40 and 70).
    two_patient_case("two_patients_saturated_spfa_logit", 0L,
                     list(c(0, 60, 20), c(0, 55, 15)))
  }
  end_family()
}

# Some aggregate rows given as strata, under the links of the family
# without them.
strata_links <- list(
  binomial_strata = list(
    c("logit", "logit", "probit", "cloglog", "cloglog", "logit", "probit",
      "logit", "logit"),
    c("logit", "cloglog", "logit", "logit", "logit", "logit")
  ),
  binomial2_strata = list(
    c("logit", "logit", "probit", "cloglog", "cloglog", "logit", "probit",
      "logit", "cloglog"),
    c("logit", "cloglog", "probit", "logit", "cloglog", "logit")
  ),
  binomial_poisson_strata = list(rep("cloglog", 9L), rep("cloglog", 6L)),
  normal_strata = list(
    c("identity", "identity", "log", "log", "identity", "identity", "log",
      "identity", "log"),
    c("identity", "log", "identity", "identity", "identity", "log")
  )
)
# The two-moment count model and the exact likelihood with strata: the
# links of the two-parameter binomial's.
strata_links <- c(strata_links, list(
  binomial_moments_strata = strata_links$binomial2_strata,
  binomial_exact_strata = strata_links$binomial2_strata
))
for (f in strata_families) {
  start_family(f)
  l <- strata_links[[f]]
  if (is.null(l)) l <- list(rep("log", 9L), rep("log", 6L))
  layout_cases(l[[1L]])
  network_cases(l[[2L]])
  end_family()
}

# ---- Models without covariates ----------------------------------------------

# No covariate, so no slope parameter: every design is its intercept columns
# and every slope group is empty. Patients of one intercept and of two (the
# two forms of the fused GLM), two empty slope groups, aggregate rows alone,
# hierarchical intercepts with and without patients, and the QR form. Built
# after every other case, whose seeds they leave as they were.
no_covariate_cases <- function(link) {
  add <- function(shape, ...) {
    build_layout(paste0("no_covariates_", shape, "_", link),
                 list(link = link, n_cov = 0L, ...))
  }
  hierarchical <- function(d) {
    fields <- hierarchical_fields(3L, c(1L, 1L, 2L, 2L, 3L),
                                  het_dist = length(cases) %% 3L)
    d[names(fields)] <- fields
    d
  }
  add("one_intercept", K = 2L, trt_of_mu = 1:2, relaxed = FALSE,
      ipd_mu = rep(1L, 40L), agd_mu = c(2L, 2L))
  add("two_intercepts", K = 3L, trt_of_mu = 1:3, relaxed = FALSE,
      ipd_mu = rep(1:2, c(30L, 20L)), agd_mu = c(2L, 3L, 3L))
  add("relaxed", K = 3L, trt_of_mu = 1:3, relaxed = TRUE,
      ipd_mu = rep(1:2, c(30L, 20L)), agd_mu = c(2L, 3L, 3L))
  add("qr", K = 3L, trt_of_mu = 1:3, relaxed = FALSE, qr = TRUE,
      ipd_mu = rep(1:2, c(30L, 20L)), agd_mu = c(2L, 3L, 3L))
  add("aggregate_only", K = 3L, trt_of_mu = 1:3, relaxed = FALSE,
      ipd_mu = integer(0), agd_mu = c(1L, 1L, 2L, 3L, 3L))
  add("hierarchical", K = 3L, trt_of_mu = c(1L, 1L, 2L, 2L, 3L),
      relaxed = FALSE, ipd_mu = rep(c(1L, 3L), c(30L, 20L)),
      agd_mu = c(2L, 4L, 5L), edit = hierarchical)
  add("hierarchical_aggregate_only", K = 3L,
      trt_of_mu = c(1L, 1L, 2L, 2L, 3L), relaxed = FALSE,
      ipd_mu = integer(0), agd_mu = 1:5, edit = hierarchical)
}
no_covariate_links <- list(binomial = c("logit", "probit"), binomial2 = "logit",
                           normal = c("identity", "log"), poisson = "log",
                           negbinomial = "log")
for (f in names(no_covariate_links)) {
  start_family(f)
  for (l in no_covariate_links[[f]]) no_covariate_cases(l)
  end_family()
}

# ---- the priors on the log and the flat prior ----

# Copies of fixtures above with those families, so built after all of them.
source(file.path(dirname(script), "prior-families.R"))
for (f in c("binomial", "normal", "poisson", "negbinomial")) {
  l <- if (f == "normal") "identity" else if (f == "binomial") "logit" else "log"
  from <- paste0(f, "_", c("net_partial_relax_", "net_hier_spfa_",
                           "net_hier_partial_relax_qr_"), l)
  for (i in seq_along(from)) {
    case <- all_cases[[from[i]]]
    case$id <- sub(f, paste0(f, "_prior_families"), from[i], fixed = TRUE)
    case$data <- with_prior_families(case$data, positive = 3L + i %% 2L)
    all_cases[[case$id]] <- case
  }
}

# The fixtures cannot carry a row the exact likelihood refuses, so the
# refusal is asserted here through the public route: binary data whose row
# has no strata and whose declared covariates vary, drawn on a grid that
# varies.
family <- "binomial"
refusal <- tryCatch(capture_stan_data(public_data(), model = "spfa",
                                      agd_likelihood = "binomial_exact"),
                    error = function(e) e)
if (!inherits(refusal, "error") ||
      !grepl("has none", conditionMessage(refusal))) {
  stop("agd_likelihood = \"binomial_exact\" did not refuse a row without ",
       "strata on a grid that varies.")
}
cat("binomial_exact refuses a row without strata on a grid that varies\n")

dir.create(dirname(out_file), recursive = TRUE, showWarnings = FALSE)
saveRDS(all_cases, out_file)
for (f in names(programs)) {
  of <- function(type) {
    sum(vapply(all_cases, function(c) c$family == f && c$type == type,
               logical(1)))
  }
  cat(sprintf("%-19s %d public, %d layout\n", f, of("public"), of("layout")))
}
cat(sprintf("Wrote %d cases to %s\n", length(all_cases), out_file))
