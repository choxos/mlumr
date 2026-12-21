#!/usr/bin/env Rscript
# Build the Stan data fixtures for the ordered parity gate.
#
# Usage:
#   Rscript tests/parity/build-ordered-cases.R OUTPUT.rds
#
# No public route sends ordered data to the sampler yet, so every case is
# data assembled here, in two kinds:
#
# * "hand": layouts assembled from index vectors, as build-layout-cases.R
#   assembles its layout cases: two to four treatments, patients on one or
#   more of them, treatment or study intercepts, SPFA or relaxed slopes, two
#   to six categories, one set of cut points or one per treatment, QR on and
#   off (a QR case carries its unrotated twin), aggregate rows that report
#   every category, merge a middle category, merge two or more consecutive
#   ones, merge the last two, are dichotomized, hold a reported zero or an
#   empty extreme category, rows given as strata with points of weight 0,
#   populations of several rows of unequal size, a fixture without patients,
#   rows whose points lie far apart on the linear predictor, the anchored
#   Dirichlet gap prior, the three half families, and models without
#   covariates.
# * "net": the nine studies of build-layout-cases.R, with the layout from
#   .build_layout(), the design from .mlumr_qr_design() and the layout fields
#   from .layout_stan_fields(): slopes relaxed for one covariate, slope
#   classes under QR with treatment intercepts, and hierarchical intercepts
#   with and without QR; the outcomes are replaced by ordered ones.
#
# Each case names the unconstrained points it adds to the gate's shared ones
# (`points`): far from the origin, narrow gaps and wide gaps, and for the far
# apart rows the point where their predictors are -50 and 50.
#
# The package is loaded from the source tree as the layout builder loads it,
# compiling `src/` when its objects are missing or older than the sources
# (as in a fresh CI job), and only relinking otherwise. Only its R code is
# used here. The gate reads the result in a process that does not load
# mlumr.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) stop("Usage: Rscript build-ordered-cases.R OUTPUT.rds")
out_file <- args[[1L]]

script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
if (length(script) != 1L) stop("Run this script with Rscript.")
root <- normalizePath(file.path(dirname(script), "..", ".."))
pkgload::load_all(root, quiet = TRUE)
ns <- asNamespace("mlumr")

link_names <- c("logit", "probit", "cloglog")
# The intercept prior: centered at the anchor of the gap prior, with the SD
# of each link the first build step found.
intercept_sd <- c(logit = 2.5, probit = 1.25, cloglog = 1.5)
# The cases built so far, by id.
built <- new.env()
built$cases <- list()

# ---- outcomes -----------------------------------------------------------------

# The reported categories of a row of C categories (1 where a category starts
# a group). "dichotomized" splits at cut 2 (at cut 1 when C = 2);
# "consecutive" merges categories 3 and 4 into 2; "terminal" merges C into
# C - 1. The two zero kinds report every category.
mask_of <- function(kind, n_cat) {
  m <- rep(1L, n_cat)
  if (n_cat == 2L) return(m)
  switch(kind,
    full = , reported_zero = , empty_extreme = m,
    merged_middle = replace(m, 3L, 0L),
    terminal = replace(m, n_cat, 0L),
    dichotomized = replace(integer(n_cat), c(1L, 3L), 1L),
    consecutive = if (n_cat >= 5L) replace(m, 3:4, 0L) else replace(m, 3L, 0L),
    stop("Unknown mask ", kind)
  )
}

# The ordered fields: a category per patient and the counts of every row,
# sampled with unequal row sizes so that a dropped weight changes a result.
# A reported zero is put in the second group and an empty extreme in the
# last category.
ordered_fields <- function(n_ipd, masks, n_cat, prior, cut_per_treatment) {
  n_rows <- length(masks)
  y <- sample.int(n_cat, n_ipd, replace = TRUE,
                  prob = seq(1, 2, length.out = n_cat))
  r <- matrix(0L, n_rows, n_cat)
  reported <- matrix(0L, n_rows, n_cat)
  for (k in seq_len(n_rows)) {
    m <- mask_of(masks[[k]], n_cat)
    starts <- which(m == 1L)
    p <- stats::runif(length(starts), 0.3, 1)
    if (masks[[k]] == "reported_zero") p[2L] <- 0
    if (masks[[k]] == "empty_extreme") p[length(p)] <- 0
    counts <- stats::rmultinom(1L, 60L + 15L * k, p)
    r[k, starts] <- as.integer(counts)
    reported[k, ] <- m
  }
  aux_dist <- if (identical(prior, "dirichlet")) 0L else as.integer(prior)
  list(n_cat = as.integer(n_cat), y_ipd = as.array(as.integer(y)),
       r_agd = r, reported = reported,
       n_agd = as.array(as.integer(rowSums(r))),
       cut_per_treatment = as.integer(cut_per_treatment),
       prior_gap_dirichlet = as.integer(identical(prior, "dirichlet")),
       prior_aux_location = 0.3, prior_aux_scale = 1.2,
       prior_aux_dist = aux_dist, prior_aux_df = 4)
}

# Odd rows given as strata: the row's patients in whole counts at its points,
# a third of the points with count 0. Even rows keep equal weights.
strata_fields <- function(n_agd, n_int, on) {
  n_rows <- length(n_agd)
  if (!on) {
    return(list(weighted = 0L, stratified = as.array(integer(0)),
                c_int = matrix(integer(0), 0L, n_int)))
  }
  stratified <- as.integer(seq_len(n_rows) %% 2L == 1L)
  c_int <- matrix(0L, n_rows, n_int)
  for (k in which(stratified == 1L)) {
    p <- stats::runif(n_int)
    p[seq(2L, n_int, by = 3L)] <- 0
    c_int[k, ] <- as.integer(stats::rmultinom(1L, n_agd[k], p))
  }
  list(weighted = 1L, stratified = as.array(stratified), c_int = c_int)
}

# The hierarchical intercept fields: placeholders that are not read, unless
# `het_dist` is given (then a prior for the treatment differences away from
# zero and a between-study SD prior of family `het_dist`).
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

no_effects <- list(n_effect = 0L, effect_mu = integer(0),
                   effect_ref = integer(0), effect_pop = integer(0),
                   n_delta = 0L, delta_slope = as.array(integer(0)),
                   delta_ref = as.array(integer(0)))

intercept_prior <- function(n_cat, link, student) {
  list(prior_intercept_mean = ns$.ordered_anchor(n_cat, link)$eta,
       prior_intercept_sd = intercept_sd[[link]],
       prior_intercept_dist = as.integer(student), prior_intercept_df = 4)
}

# ---- extra points -------------------------------------------------------------

# The number of unconstrained parameters before the gaps, and of gaps.
n_before_gaps <- function(d) if (d$hierarchical == 1L) d$n_slope_par else d$nB
n_gaps <- function(d) {
  (if (d$cut_per_treatment == 1L) d$n_trt else 1L) * (d$n_cat - 2L)
}
# A point from the coefficients on the sampling scale (`beta_tilde`, or the
# slopes alone with hierarchical intercepts, where every intercept is mu_0
# plus `trt` and tau is 1) and one log gap for every gap.
point_at <- function(d, beta_tilde, log_gap, mu_0 = 0) {
  u <- c(beta_tilde, rep(log_gap, n_gaps(d)))
  if (d$hierarchical == 1L) {
    u <- c(u, mu_0, rep(0.3, d$n_trt - 1L), 0, rep(0, d$n_mu))
  }
  u
}
extra_points <- function(d) {
  set.seed(2026 + length(built$cases))
  n <- n_before_gaps(d)
  far <- if (d$hierarchical == 1L) {
    point_at(d, stats::rnorm(n, 0, 0.3), 0, mu_0 = 8)
  } else {
    point_at(d, c(rep(8, d$n_mu), stats::rnorm(n - d$n_mu, 0, 0.3)), 0)
  }
  list(far = far,
       narrow = point_at(d, stats::rnorm(n, 0, 0.6), -9),
       wide = point_at(d, stats::rnorm(n, 0, 0.6), 2))
}

# ---- hand-built layouts ---------------------------------------------------------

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

# spec fields: K (treatments), trt_of_mu, relaxed, n_cov, ipd_mu, agd_mu,
# masks (one per row), n_cat, link, qr, het_dist (hierarchical intercepts),
# cut_per_treatment, prior ("dirichlet" or a half family code), strata,
# student, far_apart (rows whose first covariate is -50 at half their points
# and 50 at the others), pop_agd.
hand_case <- function(id, spec) {
  set.seed(2026 + length(built$cases))
  n_cov <- spec$n_cov
  n_mu <- length(spec$trt_of_mu)
  n_slope <- if (isTRUE(spec$relaxed)) spec$K else 1L
  slope_of_mu <- if (isTRUE(spec$relaxed)) spec$trt_of_mu else rep(1L, n_mu)
  nB <- n_mu + n_slope * n_cov
  n_int <- 16L
  draw_X <- function(n, shift) matrix(stats::rnorm(n * n_cov, shift, 1), n, n_cov)

  n_ipd <- length(spec$ipd_mu)
  X_ipd <- draw_X(n_ipd, 0.2)
  D_ipd <- design(spec$ipd_mu, slope_of_mu[spec$ipd_mu], X_ipd, n_mu, n_slope)
  n_rows <- length(spec$agd_mu)
  X_int <- array(0, c(n_rows, n_int, n_cov))
  D_int <- array(0, c(n_rows, n_int, nB))
  for (k in seq_len(n_rows)) {
    a <- spec$agd_mu[k]
    X_int[k, , ] <- if (isTRUE(spec$far_apart)) {
      cbind(rep(c(-50, 50), each = n_int / 2L),
            matrix(0, n_int, n_cov - 1L))
    } else {
      draw_X(n_int, -0.1 * k)
    }
    D_int[k, , ] <- design(rep(a, n_int), rep(slope_of_mu[a], n_int),
                           matrix(X_int[k, , ], n_int, n_cov), n_mu, n_slope)
  }

  het <- spec$het_dist
  hier <- !is.null(het)
  R_inv <- diag(nB)
  Xq_ipd <- D_ipd
  Xq_int <- D_int
  if (isTRUE(spec$qr)) {
    stacked <- rbind(D_ipd, matrix(aperm(D_int, c(2, 1, 3)), ncol = nB))
    R <- qr.R(qr(stacked)) / sqrt(nrow(stacked) - 1)
    if (hier) {
      # The intercepts are not rotated: the slope block of R alone.
      slope <- n_mu + seq_len(nB - n_mu)
      R_inv[slope, slope] <- solve(R[slope, slope, drop = FALSE])
    } else {
      R_inv <- solve(R)
    }
    Xq_ipd <- D_ipd %*% R_inv
    for (k in seq_len(n_rows)) Xq_int[k, , ] <- D_int[k, , ] %*% R_inv
  }

  pop_ipd <- rep(as.integer(n_ipd > 0L), n_ipd)
  pop_agd <- spec$pop_agd %||%
    (max(pop_ipd, 0L) + match(spec$agd_mu, unique(spec$agd_mu)))
  student <- isTRUE(spec$student)
  outcome <- ordered_fields(n_ipd, spec$masks, spec$n_cat,
                            spec$prior %||% "dirichlet",
                            isTRUE(spec$cut_per_treatment))
  data <- c(
    list(n_ipd = n_ipd, n_cov = n_cov, X_ipd = X_ipd, n_agd_rows = n_rows),
    outcome,
    list(n_int = n_int, X_int = X_int,
         n_mu = n_mu, n_slope = n_slope, slope_of_mu = as.array(slope_of_mu),
         mu_ipd = as.array(as.integer(spec$ipd_mu)),
         mu_agd = as.array(as.integer(spec$agd_mu)),
         n_slope_par = n_slope * n_cov,
         slope_map = matrix(seq_len(n_slope * n_cov), n_slope, n_cov,
                            byrow = TRUE),
         qr = as.integer(isTRUE(spec$qr)), nB = nB, Xq_ipd = Xq_ipd,
         Xq_int = Xq_int, R_inv = R_inv),
    intercept_prior(spec$n_cat, spec$link, student),
    list(prior_slope_mean = matrix(seq(-0.2, 0.2, length.out = n_slope * n_cov),
                                   n_slope, n_cov),
         prior_slope_sd = matrix(seq(1, 2.5, length.out = n_slope * n_cov),
                                 n_slope, n_cov),
         prior_slope_dist = as.array(rep(as.integer(student), n_slope)),
         prior_slope_df = as.array(rep(5, n_slope)),
         link = match(spec$link, link_names),
         n_pop = max(pop_ipd, pop_agd), pop_ipd = as.array(pop_ipd),
         pop_agd = as.array(as.integer(pop_agd))),
    no_effects,
    hierarchical_fields(spec$K, spec$trt_of_mu, het, student)
  )
  data <- c(data, strata_fields(data$n_agd, n_int, isTRUE(spec$strata)))
  points <- extra_points(data)
  if (isTRUE(spec$far_apart)) {
    # Intercepts 0, the first covariate's slope 1 in every group, gaps 1:
    # every row's predictors are -50 and 50.
    bt <- numeric(nB)
    bt[n_mu + (seq_len(n_slope) - 1L) * n_cov + 1L] <- 1
    points$far_apart <- point_at(data, bt, 0)
  }
  case <- list(type = "hand", id = id, data = data, points = unname(points))
  if (isTRUE(spec$qr)) {
    # The same model without the rotation: the design itself, R_inv the
    # identity.
    case$unrotated <- utils::modifyList(data, list(
      qr = 0L, Xq_ipd = D_ipd, Xq_int = D_int, R_inv = diag(nB)
    ))
  }
  built$cases[[id]] <- case
}
`%||%` <- function(a, b) if (is.null(a)) b else a

for (l in link_names) {
  # Two categories: the binary model, with one treatment's patients and two
  # rows of the other.
  hand_case(paste0("c2_spfa_", l), list(
    K = 2L, trt_of_mu = 1:2, relaxed = FALSE, n_cov = 2L,
    ipd_mu = rep(1L, 60L), agd_mu = c(2L, 2L), masks = c("full", "full"),
    n_cat = 2L, link = l
  ))
  # Two categories, relaxed slopes, a cut point set per treatment (each
  # empty), hierarchical intercepts under QR.
  hand_case(paste0("c2_hier_relaxed_qr_", l), list(
    K = 2L, trt_of_mu = c(1L, 1L, 2L, 2L), relaxed = TRUE, n_cov = 2L,
    ipd_mu = rep(1:2, c(40L, 30L)), agd_mu = c(2L, 3L, 4L, 4L),
    masks = rep("full", 4L), n_cat = 2L, link = l, qr = TRUE, het_dist = 0L,
    cut_per_treatment = TRUE
  ))
  # Three treatments, three categories, a merged and a dichotomized row.
  hand_case(paste0("c3_three_treatments_", l), list(
    K = 3L, trt_of_mu = 1:3, relaxed = FALSE, n_cov = 2L,
    ipd_mu = rep(1:2, c(40L, 30L)), agd_mu = c(2L, 3L, 3L),
    masks = c("full", "terminal", "dichotomized"), n_cat = 3L, link = l
  ))
  # Four categories, relaxed slopes, one cut point set per treatment, and
  # every kind of row.
  hand_case(paste0("c4_relaxed_treatment_cuts_", l), list(
    K = 3L, trt_of_mu = 1:3, relaxed = TRUE, n_cov = 2L,
    ipd_mu = rep(1:2, c(50L, 30L)), agd_mu = c(2L, 3L, 3L, 3L),
    masks = c("merged_middle", "full", "dichotomized", "reported_zero"),
    n_cat = 4L, link = l, cut_per_treatment = TRUE
  ))
  # Five categories, study intercepts (two studies of each of two
  # treatments), populations of two rows, consecutive and terminal merges and
  # an empty extreme category; Student t priors.
  hand_case(paste0("c5_study_intercepts_", l), list(
    K = 3L, trt_of_mu = c(1L, 1L, 2L, 2L, 3L), relaxed = FALSE, n_cov = 3L,
    ipd_mu = rep(1:3, c(30L, 25L, 20L)), agd_mu = c(2L, 4L, 4L, 5L, 5L),
    masks = c("consecutive", "terminal", "empty_extreme", "full",
              "dichotomized"),
    n_cat = 5L, link = l, student = TRUE
  ))
  # Six categories under QR, with its unrotated twin.
  hand_case(paste0("c6_qr_", l), list(
    K = 2L, trt_of_mu = 1:2, relaxed = TRUE, n_cov = 2L,
    ipd_mu = rep(1L, 70L), agd_mu = c(2L, 2L),
    masks = c("full", "consecutive"), n_cat = 6L, link = l, qr = TRUE
  ))
  # Rows given as strata, with points of weight 0, in a population of
  # several rows.
  hand_case(paste0("c4_strata_", l), list(
    K = 2L, trt_of_mu = 1:2, relaxed = FALSE, n_cov = 2L,
    ipd_mu = rep(1L, 50L), agd_mu = c(2L, 2L, 2L),
    masks = c("full", "merged_middle", "dichotomized"), n_cat = 4L, link = l,
    strata = TRUE
  ))
  # Every row dichotomized at cut 2: the binomial row identity.
  hand_case(paste0("c4_dichotomized_", l), list(
    K = 3L, trt_of_mu = 1:3, relaxed = FALSE, n_cov = 2L,
    ipd_mu = rep(1L, 40L), agd_mu = c(2L, 3L, 3L),
    masks = rep("dichotomized", 3L), n_cat = 4L, link = l
  ))
  # Rows whose points are -50 and 50 on the linear predictor at one point.
  hand_case(paste0("c4_far_apart_", l), list(
    K = 2L, trt_of_mu = 1:2, relaxed = FALSE, n_cov = 1L,
    ipd_mu = rep(1L, 40L), agd_mu = c(2L, 2L),
    masks = c("full", "merged_middle"), n_cat = 4L, link = l,
    far_apart = TRUE
  ))
}
# The half families of the gap prior, one per link.
for (j in 0:2) {
  l <- link_names[j + 1L]
  hand_case(paste0("c5_gap_prior_", j, "_", l), list(
    K = 2L, trt_of_mu = 1:2, relaxed = FALSE, n_cov = 2L,
    ipd_mu = rep(1L, 50L), agd_mu = c(2L, 2L),
    masks = c("full", "merged_middle"), n_cat = 5L, link = l, prior = j,
    cut_per_treatment = j == 1L
  ))
}
# No patients: three treatments of aggregate rows only.
hand_case("c3_no_patients_logit", list(
  K = 3L, trt_of_mu = 1:3, relaxed = FALSE, n_cov = 2L,
  ipd_mu = integer(0), agd_mu = c(1L, 2L, 3L, 3L),
  masks = c("full", "full", "terminal", "full"), n_cat = 3L, link = "logit"
))

# ---- the nine studies ---------------------------------------------------------

network_data <- local({
  made <- NULL
  function() {
    if (!is.null(made)) return(made)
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
    made <<- suppressWarnings(add_integration(dat, n_int = 16L, x1 = x1,
                                              x2 = x2, verbose = FALSE))
    made
  }
})
slope_class_k <- c(A = "k1", B = "k2", C = "k2")
net_masks <- c("full", "merged_middle", "dichotomized", "terminal",
               "reported_zero", "consecutive", "full", "empty_extreme",
               "full", "merged_middle", "full")

net_case <- function(id, link, model, n_cat, relax = NULL, slope_class = NULL,
                     intercepts = "study", qr = FALSE, student = FALSE,
                     het_dist = NULL, cut_per_treatment = FALSE) {
  dat <- network_data()
  set.seed(2026 + length(built$cases))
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
  n_rows <- length(layout$mu_agd)
  keep <- setdiff(names(fields), c(names(no_effects), "hierarchical", "n_trt",
                                   "trt_of_mu"))
  outcome <- ordered_fields(nrow(X_ipd), net_masks[seq_len(n_rows)], n_cat,
                            "dirichlet", cut_per_treatment)
  data <- c(list(n_ipd = nrow(X_ipd), n_cov = n_cov, X_ipd = X_ipd,
                 n_agd_rows = n_rows),
            outcome,
            list(n_int = dim(dat$integration_points)[2L],
                 X_int = dat$integration_points),
            sd[c("qr", "nB", "Xq_ipd", "Xq_int", "R_inv")],
            fields[keep],
            hierarchical_fields(fields$n_trt, fields$trt_of_mu,
                                if (fields$hierarchical == 1L) het_dist,
                                student),
            priors, intercept_prior(n_cat, link, student),
            list(link = match(link, link_names)), no_effects)
  data <- c(data, strata_fields(data$n_agd, data$n_int, FALSE))
  case <- list(type = "net", id = id, data = data,
               points = unname(extra_points(data)))
  if (qr) {
    plain <- ns$.mlumr_qr_design(list(X_ipd = X_ipd,
                                      X_int = dat$integration_points),
                                 layout, qr = FALSE)
    case$unrotated <- utils::modifyList(data, plain[c("qr", "nB", "Xq_ipd",
                                                      "Xq_int", "R_inv")])
  }
  built$cases[[id]] <- case
}

net_case("net_partial_relax_logit", "logit", "relaxed", 4L, relax = "x1")
net_case("net_slope_class_qr_probit", "probit", "relaxed", 5L,
         slope_class = slope_class_k, intercepts = "treatment", qr = TRUE)
net_case("net_hier_spfa_cloglog", "cloglog", "spfa", 4L,
         intercepts = "hierarchical", student = TRUE, het_dist = 1L)
net_case("net_hier_partial_relax_qr_logit", "logit", "relaxed", 3L,
         relax = "x1", intercepts = "hierarchical", qr = TRUE, het_dist = 0L)
net_case("net_hier_class_treatment_cuts_probit", "probit", "relaxed", 5L,
         slope_class = slope_class_k, intercepts = "hierarchical",
         het_dist = 2L, cut_per_treatment = TRUE)

# ---- models without covariates --------------------------------------------------

# No covariate, so no slope parameter: every design is its intercept columns
# and every slope group is empty. Built last, so that every case above keeps
# its seed.
hand_case("c3_no_covariates_logit", list(
  K = 2L, trt_of_mu = 1:2, relaxed = FALSE, n_cov = 0L,
  ipd_mu = rep(1L, 40L), agd_mu = c(2L, 2L), masks = c("full", "terminal"),
  n_cat = 3L, link = "logit"
))
hand_case("c4_no_covariates_treatment_cuts_probit", list(
  K = 3L, trt_of_mu = 1:3, relaxed = TRUE, n_cov = 0L,
  ipd_mu = rep(1:2, c(30L, 25L)), agd_mu = c(2L, 3L, 3L),
  masks = c("full", "merged_middle", "dichotomized"), n_cat = 4L,
  link = "probit", cut_per_treatment = TRUE
))
hand_case("c3_no_covariates_no_patients_cloglog", list(
  K = 3L, trt_of_mu = 1:3, relaxed = FALSE, n_cov = 0L, ipd_mu = integer(0),
  agd_mu = c(1L, 2L, 3L, 3L), masks = c("full", "full", "terminal", "full"),
  n_cat = 3L, link = "cloglog"
))
hand_case("c4_no_covariates_hierarchical_logit", list(
  K = 3L, trt_of_mu = c(1L, 1L, 2L, 2L, 3L), relaxed = FALSE, n_cov = 0L,
  ipd_mu = rep(c(1L, 3L), c(30L, 25L)), agd_mu = c(2L, 4L, 5L),
  masks = c("full", "consecutive", "full"), n_cat = 4L, link = "logit",
  het_dist = 1L, cut_per_treatment = TRUE
))

# ---- the priors on the log and the flat prior -----------------------------------

# Copies of cases above with those families, the gaps' prior among them.
source(file.path(dirname(script), "prior-families.R"))
for (s in list(list("c5_gap_prior_0_logit", 3L),
               list("c5_gap_prior_1_probit", 4L),
               list("net_hier_spfa_cloglog", 3L),
               list("c4_no_covariates_hierarchical_logit", 4L))) {
  case <- built$cases[[s[[1L]]]]
  case$id <- paste0("prior_families_", s[[1L]])
  case$data <- with_prior_families(case$data, positive = s[[2L]])
  built$cases[[case$id]] <- case
}

dir.create(dirname(out_file), recursive = TRUE, showWarnings = FALSE)
saveRDS(built$cases, out_file)
cat(length(built$cases), "cases written to", out_file, "\n")
