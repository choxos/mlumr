#!/usr/bin/env Rscript
# Build the Stan data fixtures for the survival consolidation gate.
#
# Usage:
#   Rscript tests/parity/build-consolidation-cases.R OUTPUT.rds
#
# Every fixture is the data a two-treatment call sends to the sampler,
# captured from the public route (set_ipd(), set_agd_surv(), combine_data(),
# add_integration(), mlumr()) with the sampler replaced by a capture, through
# the simulators of reuse-fixtures.R. A fixture the package refuses aborts the
# builder; nothing is skipped. Three groups:
#
# * core: the eleven distributions, SPFA and relaxed, a baseline shape per
#   study (`aux_by = ".study"`) and one shared (`"none"`): 44 cases. The
#   generalized gamma cases give the second shape its own prior, and the
#   relaxed cases with a shape per study a comparator slope prior of its own,
#   so that a prior read from the wrong field shows.
# * paths: for the Weibull, lognormal, gamma, generalized gamma, M-spline and
#   piecewise exponential baselines, tied comparator times collapsed to rows
#   with multiplicities (the default) and kept row by row with the arm
#   predictor recomputed per row (`optimization = "none"`), QR with and
#   without centering, all four censoring statuses with delayed entry in both
#   sources, one or three covariates, and three comparator arms of unequal
#   sizes with different covariate distributions (assembled from a captured
#   list by make_multi_arm(): mlumr() refuses several comparator arms): 36
#   cases. Five more give the exponential, Gompertz, exponential AFT, Weibull
#   AFT and log-logistic distributions all four statuses with delayed entry.
# * extremes: gamma and generalized gamma shapes on both sides of 500, where
#   the programs move to their functions for large shapes, and generalized
#   gamma second shapes of 1e3, 1e4 and 1e5; a
#   lognormal far tail (times multiplied by 1e4); a Gompertz with long follow
#   up (times multiplied by 10) at shapes whose cumulative hazard reaches
#   exp(690): 8 cases. Two more, built after the networks so that every
#   earlier seed is unchanged, give the M-spline and piecewise exponential
#   baselines covariates multiplied by 10, with points whose slopes put the
#   linear predictors of the integration points far out.
#
# Each case carries the unconstrained points the gate evaluates, fixed here:
# the origin, three draws from N(0, 1), two from N(0, 4), and two with every
# shape coordinate at +4 and at -4 and the rest at zero. A point is usable
# where the model's log density and every generated quantity are finite and
# the log density is at most 1e6 in size: the gate's relative tolerance would
# hide every term below 1e-10 of a larger one, the priors and most rows among
# them. Any point but the origin that is not usable is halved until it is, at
# most four times, and the case records the factor. In the extremes group the
# bound does not apply, and the shape points that group adds keep their
# designed values and need only be finite.
#
# Each two-treatment fixture carries the fields R sends mlumr_survival.stan
# and mlumr_survival_mspline.stan, which fit every survival model (the
# layout, the shape groups, the populations and their arm weights, and for
# the flexible baselines the prediction and RMST bases by shape group); the
# builder checks that they are what survival_layout() and group_bases()
# derive from the two-treatment fields.
#
# * networks: data with three or four treatments written directly in the
#   layout's terms, since mlumr() does not yet fit survival networks: one
#   intercept per arm, per treatment, or hierarchical; a shape per study, per
#   treatment, or one; SPFA, relaxed, classes of treatments and a partly
#   relaxed slope map; patients in two studies and none; an aggregate study
#   with two arms whose population weights them by size; all four statuses
#   with entry; tied rows. The shape regression cases add `aux_reg`, the
#   covariates the shapes depend on (every flexible group then on one set
#   of knots over all the times). The parametric ones are fitted by
#   mlumr_survival.stan and the M-spline and piecewise exponential ones by
#   mlumr_survival_mspline.stan, each shape group with knots of its own
#   placed on its own times, and they are checked against the reference only.
# * networks built by mlumr(): survival data of three treatments through the
#   public route, so that the Stan data are those mlumr() sends: shapes per
#   study, per treatment and shared; study, treatment and hierarchical
#   intercepts; SPFA, relaxed and classes of treatments; an aggregate study
#   with arms of two treatments; tied rows. Each is named by its program
#   alone and checked against the reference only, as the networks above.
#
# The gate (survival-consolidation-gate.R) reads the result in a process that
# does not load mlumr, because cmdstanr's model methods cannot be loaded next
# to the package's own copy of TBB.

args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L) {
  stop("Usage: Rscript build-consolidation-cases.R OUTPUT.rds")
}
out_file <- args[[1L]]

script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
if (length(script) != 1L) stop("Run this script with Rscript.")
parity_dir <- normalizePath(dirname(script), mustWork = TRUE)
source(file.path(parity_dir, "reuse-fixtures.R"))
source(file.path(parity_dir, "layout-reference.R"))
source(file.path(parity_dir, "survival-reference.R"))
# The package internals that build the flexible baselines' knots and bases.
ns <- asNamespace("mlumr")

registry <- new.env()
registry$specs <- list()
add <- function(id, group, model, distribution, fixture = list(),
                fit = list(), arms = 1L, time_scale = 1, shape_points = NULL,
                covariate_scale = 1, slope_points = NULL) {
  spec <- list(id = id, group = group, model = model,
               distribution = distribution, fixture = fixture, fit = fit,
               arms = arms, time_scale = time_scale,
               shape_points = shape_points, covariate_scale = covariate_scale,
               slope_points = slope_points)
  registry$specs[[length(registry$specs) + 1L]] <- spec
}
parametric <- c("exponential", "weibull", "gompertz", "exponential-aft",
                "weibull-aft", "lognormal", "loglogistic", "gamma", "gengamma")
own_aux2_prior <- list(prior_aux2 = prior_student_t(df = 4, mean = 0.5, sd = 1.5))
gengamma_fit <- function(d) if (d == "gengamma") own_aux2_prior else list()

# ---- core --------------------------------------------------------------------

for (d in c(parametric, "mspline", "pexp")) {
  for (m in c("spfa", "relaxed")) {
    for (by in c("study", "none")) {
      fit <- c(list(aux_by = if (by == "study") ".study" else "none"),
               gengamma_fit(d))
      if (m == "relaxed" && by == "study") {
        fit$prior_beta_comparator <- prior_student_t(df = 4, mean = 0.1, sd = 1.5)
      }
      add(sprintf("%s_%s_%s", d, m, by), "core", m, d, fit = fit)
    }
  }
}

# ---- paths -------------------------------------------------------------------

path_models <- c(weibull = "spfa", lognormal = "relaxed", gamma = "spfa",
                 gengamma = "relaxed", mspline = "spfa", pexp = "relaxed")
for (d in names(path_models)) {
  m <- path_models[[d]]
  stem <- paste0(d, "_", m)
  base <- gengamma_fit(d)
  tied <- list(ties = "moderate", seed = 3001L)
  add(paste0(stem, "_tied"), "paths", m, d, fixture = tied, fit = base)
  add(paste0(stem, "_tied_kept"), "paths", m, d, fixture = tied,
      fit = c(base, list(optimization = "none")))
  centered <- d %in% c("lognormal", "gengamma", "pexp")
  add(paste0(stem, if (centered) "_qr" else "_qr_no_center"), "paths", m, d,
      fit = c(base, list(qr = TRUE, center = centered)))
  add(paste0(stem, "_mixed_entry"), "paths", m, d,
      fixture = list(censoring = "mixed", entry = TRUE), fit = base)
  n_cov <- if (centered) 3L else 1L
  add(sprintf("%s_%s_covariate%s", stem, if (n_cov == 1L) "one" else "three",
              if (n_cov == 1L) "" else "s"),
      "paths", m, d, fixture = list(n_cov = n_cov), fit = base)
  add(paste0(stem, "_three_arms"), "paths", m, d,
      fit = c(base, list(aux_by = "none", optimization = "reuse")), arms = 3L)
}

# ---- extremes ----------------------------------------------------------------

for (m in c("spfa", "relaxed")) {
  around_500 <- log(c(480, 520))
  add(paste0("gamma_", m, "_shape_500"), "extremes", m, "gamma",
      shape_points = list(aux = around_500))
  # The generalized gamma also at second shapes of 1e3, 1e4 and 1e5, where
  # its incomplete gamma argument sits near the shape.
  add(paste0("gengamma_", m, "_shape_500"), "extremes", m, "gengamma",
      fit = own_aux2_prior,
      shape_points = list(aux = numeric(5),
                          aux2 = c(around_500, log(c(1e3, 1e4, 1e5)))))
  add(paste0("lognormal_", m, "_far_tail"), "extremes", m, "lognormal",
      time_scale = 1e4, shape_points = list(aux = log(c(0.2, 0.5))))
  # The Gompertz shapes are set from the largest time once it is known.
  add(paste0("gompertz_", m, "_long_follow_up"), "extremes", m, "gompertz",
      time_scale = 10, shape_points = list(aux_times_max = c(600, 690)))
}

# ---- entry for the remaining distributions -----------------------------------

# The four censoring statuses with delayed entry for the parametric
# distributions the paths group leaves out, whose closed-form cumulative hazard
# and log-logistic interval routes no other case reaches. Registered last, so
# the seeds of the cases above are unchanged.
entry_models <- c(exponential = "relaxed", gompertz = "spfa",
                  `exponential-aft` = "spfa", `weibull-aft` = "relaxed",
                  loglogistic = "spfa")
for (d in names(entry_models)) {
  m <- entry_models[[d]]
  add(sprintf("%s_%s_mixed_entry", d, m), "paths", m, d,
      fixture = list(censoring = "mixed", entry = TRUE))
}

# ---- building ----------------------------------------------------------------

# The fields of the layout programs that two-treatment data do not have.
layout_fields <- c("n_mu", "n_slope", "slope_of_mu", "mu_ipd", "mu_agd",
                   "n_slope_par", "slope_map", "hierarchical", "n_trt",
                   "trt_of_mu", "n_aux_group", "aux_group_of_mu", "n_pop",
                   "pop_ipd", "pop_agd", "agd_row_weight", "n_effect",
                   "effect_mu", "effect_ref", "effect_pop", "n_delta",
                   "delta_slope", "delta_ref", "prior_slope_mean",
                   "prior_slope_sd", "prior_slope_dist", "prior_slope_df",
                   "pred_basis_group", "pred_ibasis_group",
                   "rmst_ibasis_group")
time_fields <- c("ipd_time", "ipd_start_time", "ipd_delay_time", "agd_time",
                 "agd_start_time", "agd_delay_time", "pred_times",
                 "rmst_grid_times")
scale_times <- function(sd, f) {
  for (field in time_fields) sd[[field]] <- sd[[field]] * f
  sd
}
# Every covariate multiplied by f, in the covariates the generated quantities
# read and in the design the likelihood reads (its columns after the two
# intercepts; without QR they are the covariates themselves).
scale_covariates <- function(sd, f) {
  stopifnot(sd$qr == 0L, sd$n_mu == 2L)
  slopes <- -(1:2)
  sd$X_ipd <- sd$X_ipd * f
  sd$X_int <- sd$X_int * f
  sd$Xq_ipd[, slopes] <- sd$Xq_ipd[, slopes] * f
  sd$Xq_int[, , slopes] <- sd$Xq_int[, , slopes] * f
  sd
}

shape_coordinates <- function(sd) {
  sd <- survival_layout(sd)
  n_beta_tilde(sd) + seq_len(sum(shape_sizes(sd)))
}
finite_at <- function(sd, u, bound = Inf) {
  lp <- tryCatch(survival_lp(sd, u), error = function(e) NA_real_)
  if (!is.finite(lp) || abs(lp) > bound) return(FALSE)
  # Data that mlumr() sends for several treatments carry no effects; their
  # outputs are those of the layout.
  outputs <- if (identical(sd$n_effect, 0L)) layout_outputs else
    two_treatment_outputs
  out <- tryCatch(unlist(outputs(sd, u)), error = function(e) NA)
  all(is.finite(out))
}

# The gate's points for one case, named, and the factor each point was
# scaled by.
case_points <- function(sd, spec) {
  n <- n_survival_unconstrained(sd)
  shape <- shape_coordinates(sd)
  # The extremes test the numerics far out, where the log density is large
  # by design.
  bound <- if (spec$group == "extremes") Inf else 1e6
  draw <- function() {
    list(origin = numeric(n),
         normal_1 = stats::rnorm(n), normal_2 = stats::rnorm(n),
         normal_3 = stats::rnorm(n),
         wide_1 = stats::rnorm(n, sd = 2), wide_2 = stats::rnorm(n, sd = 2))
  }
  pts <- withr::with_seed(2026, draw())
  pts$shapes_plus <- replace(numeric(n), shape, 4)
  pts$shapes_minus <- replace(numeric(n), shape, -4)
  scale <- stats::setNames(rep(1, length(pts)), names(pts))
  for (nm in names(pts)) {
    while (!finite_at(sd, pts[[nm]] * scale[[nm]], bound)) {
      if (nm == "origin" || scale[[nm]] < 0.1) {
        stop(spec$id, ": the model is not usable at point ", nm, ".")
      }
      scale[[nm]] <- scale[[nm]] / 2
    }
    pts[[nm]] <- pts[[nm]] * scale[[nm]]
  }
  # Every slope parameter at each of the given values, the rest at zero.
  for (k in seq_along(spec$slope_points)) {
    sd_l <- survival_layout(sd)
    u <- replace(numeric(n), sd_l$n_mu + seq_len(sd_l$n_slope_par),
                 spec$slope_points[[k]])
    nm <- sprintf("extreme_%d", k)
    if (!finite_at(sd, u)) stop(spec$id, ": the model is not finite at ", nm)
    pts[[nm]] <- u
    scale[[nm]] <- 1
  }
  sp <- spec$shape_points
  if (!is.null(sp)) {
    g <- survival_layout(sd)$n_aux_group
    if (!is.null(sp$aux_times_max)) {
      sp <- list(aux = log(sp$aux_times_max / max(sd$ipd_time, sd$agd_time)))
    }
    for (k in seq_along(sp[[1L]])) {
      # Shape coordinates by group: the first shape, then the second.
      u <- replace(numeric(n), shape,
                   unlist(lapply(sp, function(v) rep(v[[k]], g))))
      nm <- sprintf("extreme_%d", k)
      if (!finite_at(sd, u)) stop(spec$id, ": the model is not finite at ", nm)
      pts[[nm]] <- u
      scale[[nm]] <- 1
    }
  }
  list(points = pts, scale = scale)
}

# ---- networks ----------------------------------------------------------------

# K-treatment Stan data for mlumr_survival.stan, written directly. `arms` has
# one row per arm: its study, the study's source ("ipd" or "agd"), the
# treatment and the number of patients or pseudo-individuals. Times are drawn
# from a Weibull model whatever `dist`; covariates of an arm are normal around
# its own shift, and an aggregate arm's integration points are drawn from the
# same distribution. Populations are the studies; each population holds the
# effect of every other treatment against treatment 1, read from the first
# intercept of each. With `baseline` "mspline" or "pexp" the data are those of
# mlumr_survival_mspline.stan instead (see spline_fields()); `dist` is then
# not used.
network_data <- function(seed, dist, arms, model = "spfa",
                         intercepts = "study", aux_by = "study",
                         slope_class = NULL, relax = NULL, n_cov = 2L,
                         n_int = 6L, mixed = FALSE, ties = FALSE,
                         reuse = 1L, baseline = "parametric",
                         smooth_prior = c(0, 1, 0, 3), aux_reg = integer(0),
                         reg_prior = c(0, 1, 0, 3)) {
  withr::local_seed(seed)
  n_arm <- nrow(arms)
  arms$shift <- 0.25 * (seq_len(n_arm) - 1L)
  n_trt <- max(arms$trt)
  per_arm <- intercepts != "treatment"
  mu_of_arm <- if (per_arm) seq_len(n_arm) else arms$trt
  n_mu <- max(mu_of_arm)
  trt_of_mu <- if (per_arm) arms$trt else seq_len(n_trt)
  # Slope groups by treatment: one, one per treatment, or the classes.
  group_of_trt <- if (model == "spfa") {
    rep(1L, n_trt)
  } else {
    slope_class %||% seq_len(n_trt)
  }
  n_slope <- max(group_of_trt)
  slope_of_mu <- group_of_trt[trt_of_mu]
  relaxed_cov <- if (model == "spfa") {
    rep(FALSE, n_cov)
  } else if (is.null(relax)) {
    rep(TRUE, n_cov)
  } else {
    seq_len(n_cov) %in% relax
  }
  slope_map <- matrix(0L, n_slope, n_cov)
  next_par <- 0L
  for (c in seq_len(n_cov)) {
    if (relaxed_cov[c]) {
      slope_map[, c] <- next_par + seq_len(n_slope)
      next_par <- next_par + n_slope
    } else {
      slope_map[, c] <- next_par + 1L
      next_par <- next_par + 1L
    }
  }
  study_ids <- unique(arms$study)
  study_of_arm <- match(arms$study, study_ids)
  group_of_mu <- switch(aux_by,
                        none = rep(1L, n_mu),
                        trt = trt_of_mu,
                        study = study_of_arm[match(seq_len(n_mu), mu_of_arm)])
  draw_rows <- function(n, shift) {
    X <- matrix(stats::rnorm(n * n_cov, shift), n, n_cov)
    prognostic <- if (n_cov > 0L) X[, 1] else 0
    t_event <- stats::rweibull(n, 1.3, exp(0.5 - 0.3 * prognostic))
    cens <- stats::rexp(n, 0.15)
    time <- pmin(t_event, cens)
    status <- as.integer(t_event <= cens)
    if (ties) time <- pmax(round(time * 2) / 2, 0.5)
    start <- delay <- numeric(n)
    if (mixed) {
      status <- sample(0:3, n, replace = TRUE, prob = c(0.3, 0.4, 0.1, 0.2))
      start[status == 3L] <- 0.6 * time[status == 3L]
      enter <- stats::runif(n) < 0.4
      lower <- ifelse(status == 3L, start, time)
      delay[enter] <- 0.5 * lower[enter]
    }
    list(X = X, time = time, status = status, start = start, delay = delay)
  }
  ipd_arms <- which(arms$source == "ipd")
  agd_arms <- which(arms$source == "agd")
  ipd <- lapply(ipd_arms, function(a) draw_rows(arms$n[a], arms$shift[a]))
  pick <- function(parts, field) unlist(lapply(parts, `[[`, field))
  X_ipd <- do.call(rbind, c(lapply(ipd, `[[`, "X"),
                            list(matrix(0, 0, n_cov))))
  arm_ipd <- rep(ipd_arms, arms$n[ipd_arms])
  agd <- lapply(agd_arms, function(a) draw_rows(arms$n[a], arms$shift[a]))
  X_int <- array(0, c(length(agd_arms), n_int, n_cov))
  for (k in seq_along(agd_arms)) {
    X_int[k, , ] <- stats::rnorm(n_int * n_cov, arms$shift[agd_arms[k]])
  }
  rows <- data.frame(time = pick(agd, "time") %||% numeric(0),
                     start = pick(agd, "start") %||% numeric(0),
                     delay = pick(agd, "delay") %||% numeric(0),
                     status = pick(agd, "status") %||% integer(0),
                     arm = rep(seq_along(agd_arms), arms$n[agd_arms]))
  # Identical rows of an arm become one row with its multiplicity.
  key <- do.call(paste, rows)
  count <- as.integer(table(key)[unique(key)])
  rows <- rows[!duplicated(key), , drop = FALSE]
  mu_ipd <- mu_of_arm[arm_ipd]
  mu_agd <- mu_of_arm[agd_arms]
  # The design: intercept indicators, then each covariate in the column of
  # its slope parameter for the row's slope group.
  design <- function(X, mu) {
    D <- matrix(0, nrow(X), n_mu + next_par)
    D[cbind(seq_len(nrow(X)), mu)] <- 1
    for (i in seq_len(nrow(X))) {
      D[i, n_mu + slope_map[slope_of_mu[mu[i]], ]] <- X[i, ]
    }
    D
  }
  nB <- n_mu + next_par
  Xq_int <- array(0, c(length(agd_arms), n_int, nB))
  for (k in seq_along(agd_arms)) {
    Xq_int[k, , ] <- design(matrix(X_int[k, , ], n_int, n_cov),
                            rep(mu_agd[k], n_int))
  }
  pops <- study_of_arm
  # Effects: in every population, each treatment's first intercept against
  # treatment 1's.
  first_mu <- vapply(seq_len(n_trt), function(t) min(which(trt_of_mu == t)),
                     integer(1))
  effects <- expand.grid(trt = seq_len(n_trt)[-1L], pop = seq_along(study_ids))
  prior_rows <- function(v) matrix(v, n_slope, n_cov)
  t_max <- max(c(pick(ipd, "time"), rows$time))
  out <- list(
    n_ipd = nrow(X_ipd), n_cov = n_cov, X_ipd = X_ipd,
    ipd_time = pick(ipd, "time") %||% numeric(0),
    ipd_start_time = pick(ipd, "start") %||% numeric(0),
    ipd_delay_time = pick(ipd, "delay") %||% numeric(0),
    ipd_status = pick(ipd, "status") %||% integer(0),
    n_agd = nrow(rows), n_agd_rows = length(agd_arms),
    agd_time = rows$time, agd_start_time = rows$start,
    agd_delay_time = rows$delay, agd_status = rows$status,
    agd_arm = rows$arm, agd_count = count, reuse_arm_eta = reuse,
    n_int = n_int, X_int = X_int,
    n_mu = n_mu, n_slope = n_slope, slope_of_mu = slope_of_mu,
    mu_ipd = mu_ipd, mu_agd = mu_agd,
    qr = 0L, nB = nB, Xq_ipd = design(X_ipd, mu_ipd), Xq_int = Xq_int,
    R_inv = diag(nB),
    prior_intercept_mean = 0, prior_intercept_sd = 10,
    prior_intercept_dist = 0L, prior_intercept_df = 3,
    prior_slope_mean = prior_rows(0.1), prior_slope_sd = prior_rows(2.5),
    prior_slope_dist = rep(1L, n_slope), prior_slope_df = rep(5, n_slope),
    n_slope_par = next_par, slope_map = slope_map,
    hierarchical = as.integer(intercepts == "hierarchical"),
    n_trt = n_trt, trt_of_mu = trt_of_mu,
    prior_trt_mean = 0, prior_trt_sd = 3, prior_trt_dist = 0L,
    prior_trt_df = 3,
    prior_het_location = 0, prior_het_scale = 1, prior_het_dist = 0L,
    prior_het_df = 3,
    dist = dist, link = 1L,
    n_aux_group = max(group_of_mu), aux_group_of_mu = group_of_mu,
    n_pred_times = 4L, pred_times = t_max * c(0.1, 0.3, 0.6, 1),
    n_rmst_grid = 12L, rmst_grid_times = seq(0, t_max, length.out = 12L),
    prior_aux_location = 0, prior_aux_scale = 2, prior_aux_dist = 0L,
    prior_aux_df = 3,
    prior_aux2_location = 0.5, prior_aux2_scale = 1.5, prior_aux2_dist = 1L,
    prior_aux2_df = 4,
    n_pop = length(study_ids), pop_ipd = pops[arm_ipd],
    pop_agd = pops[agd_arms],
    n_effect = nrow(effects), effect_mu = first_mu[effects$trt],
    effect_ref = rep(first_mu[1L], nrow(effects)), effect_pop = effects$pop,
    n_delta = n_slope - 1L, delta_slope = seq_len(n_slope)[-1L],
    delta_ref = rep(1L, n_slope - 1L),
    # Each arm weighted by its pseudo-individuals, so that a population of
    # several arms takes the weighted averages.
    agd_row_weight = as.numeric(arms$n[agd_arms])
  )
  # Arrays keep their dimension, so that one of length one is not written
  # as a scalar.
  arrays <- c("ipd_time", "ipd_start_time", "ipd_delay_time", "ipd_status",
              "agd_time", "agd_start_time", "agd_delay_time", "agd_status",
              "agd_arm", "agd_count", "slope_of_mu", "mu_ipd", "mu_agd",
              "prior_slope_dist", "prior_slope_df", "trt_of_mu",
              "aux_group_of_mu", "pred_times", "rmst_grid_times", "pop_ipd",
              "pop_agd", "effect_mu", "effect_ref", "effect_pop",
              "delta_slope", "delta_ref", "agd_row_weight")
  out[arrays] <- lapply(out[arrays], as.array)
  # Shape regression on the covariates `aux_reg`: their IPD SDs, and the
  # coefficient prior (parametric) or smoothing SD prior (flexible) as
  # location, scale, family code and degrees of freedom.
  reg <- list(n_aux_cov = length(aux_reg), aux_cov = as.array(as.integer(aux_reg)),
              aux_cov_sd = as.array(vapply(aux_reg, function(c) {
                stats::sd(X_ipd[, c])
              }, numeric(1))))
  reg_fields <- function(stem) {
    stats::setNames(as.list(reg_prior),
                    paste0(stem, c("location", "scale", "dist", "df")))
  }
  if (baseline == "parametric") {
    out <- c(out, reg, reg_fields("prior_aux_reg_"))
    out$prior_aux_reg_dist <- as.integer(out$prior_aux_reg_dist)
    return(out)
  }
  out <- spline_fields(out, baseline, group_of_ipd = group_of_mu[mu_ipd],
                       group_of_agd = group_of_mu[mu_agd[rows$arm]],
                       smooth_prior = smooth_prior,
                       common = length(aux_reg) > 0L)
  out <- c(out, reg, reg_fields("prior_aux_reg_smooth_"))
  out$prior_aux_reg_smooth_dist <- as.integer(out$prior_aux_reg_smooth_dist)
  out
}

# The flexible baseline's fields in place of the parametric ones: each shape
# group gets its own knots, three internal ones at quantiles of the group's
# event times between 0 and the group's last time (the package's rule for one
# study), and every row's bases are evaluated on its group's knots; the
# prediction and RMST grids are evaluated on every group's. The random-walk
# anchor and weights are those of each group's basis. `smooth_prior` is the
# smoothing SD prior: location, scale, family code and degrees of freedom.
spline_fields <- function(out, baseline, group_of_ipd, group_of_agd,
                          smooth_prior, n_knots = 3L, common = FALSE) {
  degree <- if (baseline == "pexp") 0L else 3L
  n_group <- out$n_aux_group
  # With `common`, one set of knots over every group's times.
  specs <- lapply(seq_len(n_group), function(g) {
    in_i <- if (common) rep(TRUE, length(group_of_ipd)) else group_of_ipd == g
    in_a <- if (common) rep(TRUE, length(group_of_agd)) else group_of_agd == g
    times <- c(out$ipd_time[in_i], out$agd_time[in_a])
    events <- c(out$ipd_time[in_i & out$ipd_status == 1L],
                out$agd_time[in_a & out$agd_status == 1L])
    ns$.build_mspline_basis(ns$.knots_from_times(times, events, n_knots), degree)
  })
  n_scoef <- unique(vapply(specs, function(x) x$n_scoef, 1L))
  if (length(n_scoef) != 1L) stop("The shape groups' bases differ in size.")
  rows_basis <- function(times, group, integral) {
    basis <- matrix(0, length(times), n_scoef)
    for (g in unique(group)) {
      basis[group == g, ] <- ns$.eval_basis(specs[[g]],
                                            as.numeric(times[group == g]),
                                            integral = integral)
    }
    basis
  }
  grid_basis <- function(times, integral) {
    basis <- array(0, c(n_group, length(times), n_scoef))
    for (g in seq_len(n_group)) {
      basis[g, , ] <- ns$.eval_basis(specs[[g]], as.numeric(times),
                                     integral = integral)
    }
    basis
  }
  for (src in c("ipd", "agd")) {
    group <- if (src == "ipd") group_of_ipd else group_of_agd
    time <- function(field) out[[paste0(src, "_", field)]]
    out[[paste0("b_", src)]] <- rows_basis(time("time"), group, FALSE)
    out[[paste0("ib_", src)]] <- rows_basis(time("time"), group, TRUE)
    out[[paste0("ib_", src, "_start")]] <-
      rows_basis(time("start_time"), group, TRUE)
    out[[paste0("ib_", src, "_delay")]] <-
      rows_basis(time("delay_time"), group, TRUE)
  }
  per_group <- function(f) {
    matrix(unlist(lapply(specs, f)), n_scoef - 1L, n_group)
  }
  parametric_only <- c("dist", "ipd_time", "ipd_start_time", "ipd_delay_time",
                       "agd_time", "agd_start_time", "agd_delay_time",
                       grep("^prior_aux", names(out), value = TRUE))
  out <- out[setdiff(names(out), parametric_only)]
  c(out, list(
    n_scoef = n_scoef,
    pred_basis_group = grid_basis(out$pred_times, FALSE),
    pred_ibasis_group = grid_basis(out$pred_times, TRUE),
    rmst_ibasis_group = grid_basis(out$rmst_grid_times, TRUE),
    lscoef_prior_mean = per_group(ns$.mspline_constant_hazard),
    lscoef_weights = per_group(ns$.rw1_prior_weights),
    prior_sigma_smooth_location = smooth_prior[[1L]],
    prior_sigma_smooth_scale = smooth_prior[[2L]],
    prior_sigma_smooth_dist = as.integer(smooth_prior[[3L]]),
    prior_sigma_smooth_df = smooth_prior[[4L]]
  ))
}

net_arms <- function(study, source, trt, n) {
  data.frame(study = study, source = source, trt = as.integer(trt),
             n = as.integer(n), stringsAsFactors = FALSE)
}
# Three single-arm studies: patients on treatment 1, aggregate arms on 2 and 3.
three <- net_arms(c("S1", "S2", "S3"), c("ipd", "agd", "agd"), 1:3,
                  c(30, 40, 36))
# Four treatments, one study each.
four <- net_arms(c("S1", "S2", "S3", "S4"), c("ipd", "agd", "agd", "agd"),
                 1:4, c(30, 30, 24, 28))
# Two studies for each of three treatments.
replicated <- net_arms(paste0("S", 1:6),
                       c("ipd", "ipd", "agd", "agd", "agd", "agd"),
                       c(1, 1, 2, 2, 3, 3), c(20, 18, 24, 26, 30, 22))
# Patients on treatments 1 and 2, an aggregate study with arms on 2 and 3 of
# unequal size (one population of two arms).
two_arm <- net_arms(c("S1", "S2", "S3", "S3"), c("ipd", "ipd", "agd", "agd"),
                    c(1, 2, 2, 3), c(24, 22, 40, 20))
# No patients: three aggregate studies.
no_ipd <- net_arms(c("S1", "S2", "S3"), rep("agd", 3), 1:3, c(30, 34, 26))
# No aggregate arms: three studies with patients.
no_agd <- net_arms(c("S1", "S2", "S3"), rep("ipd", 3), 1:3, c(30, 34, 26))

network_specs <- list(
  list(id = "net_weibull_spfa_study", dist = 2L, arms = three),
  list(id = "net_gompertz_relaxed_trt", dist = 3L, arms = three,
       model = "relaxed", aux_by = "trt"),
  list(id = "net_lognormal_slope_class", dist = 6L, arms = four,
       model = "relaxed", slope_class = c(1L, 2L, 2L, 2L), aux_by = "none"),
  list(id = "net_weibull-aft_relax_one", dist = 5L, arms = three,
       model = "relaxed", relax = 1L),
  list(id = "net_gamma_hierarchical", dist = 8L, arms = replicated,
       intercepts = "hierarchical", aux_by = "trt"),
  list(id = "net_gengamma_treatment", dist = 9L, arms = replicated,
       intercepts = "treatment", aux_by = "trt", model = "relaxed"),
  list(id = "net_loglogistic_two_ipd_mixed_entry", dist = 7L, arms = two_arm,
       mixed = TRUE),
  list(id = "net_exponential_two_arm_population", dist = 1L, arms = two_arm,
       model = "relaxed", aux_by = "none"),
  list(id = "net_weibull_two_arm_population", dist = 2L, arms = two_arm,
       aux_by = "study"),
  list(id = "net_exponential-aft_no_ipd", dist = 4L, arms = no_ipd,
       model = "relaxed"),
  list(id = "net_gamma_tied_kept", dist = 8L, arms = three, ties = TRUE,
       reuse = 0L, aux_by = "trt"),
  list(id = "net_gengamma_hierarchical_relaxed", dist = 9L, arms = replicated,
       intercepts = "hierarchical", model = "relaxed", aux_by = "study",
       mixed = TRUE),
  list(id = "net_weibull_no_agd", dist = 2L, arms = no_agd, aux_by = "trt"),
  # The flexible baselines, each shape group with knots of its own.
  list(id = "net_mspline_spfa_study", baseline = "mspline", arms = three),
  list(id = "net_pexp_relaxed_trt", baseline = "pexp", arms = three,
       model = "relaxed", aux_by = "trt"),
  list(id = "net_mspline_relax_one", baseline = "mspline", arms = three,
       model = "relaxed", relax = 1L, aux_by = "none"),
  list(id = "net_mspline_hierarchical", baseline = "mspline",
       arms = replicated, intercepts = "hierarchical", aux_by = "trt",
       smooth_prior = c(0, 0.5, 1, 4)),
  list(id = "net_pexp_treatment_slope_class", baseline = "pexp",
       arms = replicated, intercepts = "treatment", aux_by = "trt",
       model = "relaxed", slope_class = c(1L, 2L, 2L)),
  list(id = "net_mspline_two_ipd_mixed_entry", baseline = "mspline",
       arms = two_arm, mixed = TRUE),
  list(id = "net_pexp_two_arm_population", baseline = "pexp", arms = two_arm,
       model = "relaxed", aux_by = "none", smooth_prior = c(0, 1, 2, 3)),
  list(id = "net_mspline_tied_kept", baseline = "mspline", arms = three,
       ties = TRUE, reuse = 0L),
  list(id = "net_pexp_no_ipd", baseline = "pexp", arms = no_ipd,
       model = "relaxed"),
  list(id = "net_mspline_no_agd", baseline = "mspline", arms = no_agd,
       aux_by = "trt")
)

cases <- list()
two_treatment_case <- function(s, i) {
  fixture <- utils::modifyList(list(seed = 2026L + i), s$fixture)
  dat <- do.call(make_data, fixture)
  call_args <- c(list(dat = dat, model = s$model,
                      distribution = s$distribution), s$fit)
  cond <- do.call(capture_stan_data, call_args)
  sd <- cond$stan_data
  if (s$arms > 1L) sd <- make_multi_arm(sd, s$arms)
  if (s$time_scale != 1) sd <- scale_times(sd, s$time_scale)
  if (s$covariate_scale != 1) sd <- scale_covariates(sd, s$covariate_scale)
  # The layout fields R sends are those the reference derives from the
  # two-treatment fields, each sent once.
  if (anyDuplicated(names(sd))) stop(s$id, ": a Stan data field is sent twice.")
  two_treatment <- sd[setdiff(names(sd), layout_fields)]
  derived <- survival_layout(two_treatment)
  for (f in intersect(layout_fields, names(derived))) {
    if (!identical(as.numeric(unlist(sd[[f]])), as.numeric(unlist(derived[[f]])))) {
      stop(s$id, ": R sends ", f, " other than the two-treatment layout.")
    }
  }
  # The flexible baselines' bases by shape group are the two-treatment bases
  # themselves, group 1 the index study's and the last the comparator's.
  if (is_mspline(sd)) {
    if (is.null(sd$pred_basis_group)) stop(s$id, ": no bases by shape group.")
    sent <- group_bases(sd)
    want <- group_bases(survival_layout(two_treatment))
    if (!identical(sent, want)) {
      stop(s$id, ": R sends bases by shape group other than the two-treatment ones.")
    }
  }
  # What each path is for must hold in its data.
  opt <- s$fit$optimization %||% "all"
  strata <- if (identical(s$fit$aux_by, "none")) 1L else 2L
  reuse <- if (opt == "none") 0L else 1L
  stopifnot(sd$n_strata == strata, sd$reuse_arm_eta == reuse,
            sd$n_agd_rows == s$arms, sd$qr == isTRUE(s$fit$qr))
  if (identical(s$fixture$ties, "moderate")) {
    if (opt == "none") {
      stopifnot(all(sd$agd_count == 1L), anyDuplicated(sd$agd_time) > 0L)
    } else {
      stopifnot(any(sd$agd_count > 1L))
    }
  }
  if (identical(s$fixture$censoring, "mixed")) {
    stopifnot(all(0:3 %in% sd$ipd_status), all(0:3 %in% sd$agd_status),
              any(sd$ipd_delay_time > 0), any(sd$agd_delay_time > 0))
  }
  if (s$distribution == "gengamma") {
    stopifnot(sd$prior_aux2_location != sd$prior_aux_location)
  }
  pts <- case_points(sd, s)
  case <- list(id = s$id, group = s$group, stem = cond$model_name,
               model = s$model, distribution = s$distribution,
               fixture = fixture, fit = s$fit, data = sd,
               points = pts$points, scale = pts$scale)
  moved <- pts$scale[pts$scale != 1]
  note <- ""
  if (length(moved)) {
    note <- paste0(" scaled ",
                   paste(names(moved), moved, sep = " x", collapse = ", "))
  }
  cat(sprintf("%-46s %-32s n_ipd=%3d n_agd=%3d rows=%d strata=%d qr=%d%s\n",
              s$id, cond$model_name, sd$n_ipd, sd$n_agd, sd$n_agd_rows,
              sd$n_strata, sd$qr, note))
  case
}
n_early <- length(registry$specs)
for (i in seq_len(n_early)) {
  cases[[registry$specs[[i]]$id]] <- two_treatment_case(registry$specs[[i]], i)
}

network_case <- function(s) {
  args <- s[setdiff(names(s), "id")]
  flexible <- !is.null(s$baseline)
  if (flexible) args$dist <- NA_integer_
  sd <- do.call(network_data, c(list(seed = 2026L + length(cases)), args))
  spec <- list(id = s$id, group = "networks", shape_points = NULL)
  distribution <- if (flexible) s$baseline else parametric[[sd$dist]]
  stem <- if (flexible) "mlumr_survival_mspline" else "mlumr_survival"
  stopifnot(sd$nB == sd$n_mu + sd$n_slope_par)
  if (isTRUE(s$ties)) stopifnot(any(sd$agd_count > 1L))
  if (isTRUE(s$mixed)) {
    entered <- if (flexible) any(sd$ib_agd_delay > 0) else any(sd$agd_delay_time > 0)
    stopifnot(all(0:3 %in% sd$agd_status), entered)
  }
  pts <- case_points(sd, spec)
  moved <- pts$scale[pts$scale != 1]
  cat(sprintf("%-46s %-32s n_ipd=%3d n_agd=%3d rows=%d mu=%d groups=%d%s\n",
              s$id, stem, sd$n_ipd, sd$n_agd, sd$n_agd_rows,
              sd$n_mu, sd$n_aux_group,
              if (length(moved)) paste0(" scaled ", paste(names(moved), moved,
                                                          sep = " x",
                                                          collapse = ", "))
              else ""))
  list(id = s$id, group = "networks", stem = stem,
       model = s$model %||% "spfa", distribution = distribution,
       fixture = list(), fit = args, data = sd, points = pts$points,
       scale = pts$scale)
}
for (s in network_specs) cases[[s$id]] <- network_case(s)

# ---- extremes after the networks ---------------------------------------------

# The flexible baselines with every covariate multiplied by 10, so that the
# integration points reach about 35 covariate units and a slope of one puts
# an exponential of order exp(70) into the cumulative hazards. Besides the
# usual points, every slope parameter at -1 and at +1. Registered here, after
# the networks, so that every case above keeps its seed.
for (m in c("spfa", "relaxed")) {
  d <- if (m == "spfa") "mspline" else "pexp"
  add(sprintf("%s_%s_far_covariates", d, m), "extremes", m, d,
      covariate_scale = 10, slope_points = c(-1, 1))
}
for (i in seq_along(registry$specs)[-seq_len(n_early)]) {
  cases[[registry$specs[[i]]$id]] <- two_treatment_case(registry$specs[[i]], i)
}

# ---- networks built by mlumr() --------------------------------------------

# Survival data of three treatments through the public route, so that the
# Stan data are what mlumr() sends for data of the second shape: one study
# per treatment, a second study for each, or an aggregate study with arms of
# two treatments (40 and 20 patients). Each study draws its own Weibull arm;
# the aggregate times of `ties` are rounded to one decimal. Registered last,
# so that every case above keeps its seed.
network_survival_data <- function(seed, arms, ties = FALSE) {
  withr::local_seed(seed)
  layout <- switch(
    arms,
    three = data.frame(study = c("S1", "S2", "S3"), trt = c("A", "B", "C"),
                       ipd = c(TRUE, FALSE, FALSE), n = c(60, 50, 40)),
    replicated = data.frame(study = paste0("S", 1:6),
                            trt = c("A", "B", "C", "A", "B", "C"),
                            ipd = c(TRUE, FALSE, FALSE, TRUE, FALSE, FALSE),
                            n = c(50, 40, 40, 40, 35, 30)),
    two_arm = data.frame(study = c("S1", "S2", "S3", "S3"),
                         trt = c("A", "B", "B", "C"),
                         ipd = c(TRUE, TRUE, FALSE, FALSE),
                         n = c(50, 40, 40, 20))
  )
  rows <- lapply(seq_len(nrow(layout)), function(a) {
    d <- sim_arm(layout$n[a], mu = -0.4 - 0.2 * (a %% 3), shift = 0.3 * a,
                 n_cov = 2L, shape = 1 + 0.15 * (a %% 3))
    if (ties && !layout$ipd[a]) d$time <- pmax(round(d$time, 1), 0.1)
    cbind(d, trt = layout$trt[a], study = layout$study[a],
          arm = paste0(layout$study[a], layout$trt[a]))
  })
  ipd <- lapply(which(layout$ipd), function(a) {
    mlumr::set_ipd(rows[[a]], "trt", covariates = c("age", "male"),
                   family = "survival", time = "time", status = "status",
                   study = "study")
  })
  agd <- lapply(unique(layout$study[!layout$ipd]), function(st) {
    d <- do.call(rbind, rows[layout$study == st & !layout$ipd])
    for (arm in unique(d$arm)) {
      k <- d$arm == arm
      d$age_mean[k] <- mean(d$age[k])
      d$age_sd[k] <- stats::sd(d$age[k])
      d$male_mean[k] <- mean(d$male[k])
    }
    mlumr::set_agd_surv(d, "trt", arm = "arm", time = "time",
                        status = "status",
                        cov_means = c("age_mean", "male_mean"),
                        cov_sds = c("age_sd", NA),
                        cov_types = c("continuous", "binary"),
                        study = "study")
  })
  dat <- suppressMessages(mlumr::combine_data(ipd, agd))
  suppressWarnings(mlumr::add_integration(
    dat, n_int = 12L, verbose = FALSE, construction = "legacy",
    age = mlumr::distr(stats::qnorm, mean = age_mean, sd = age_sd),
    male = mlumr::distr(mlumr::qbern, prob = male_mean)
  ))
}

hier <- list(intercepts = "hierarchical",
             prior_het = mlumr::prior_normal(0, 0.5),
             prior_trt = mlumr::prior_normal(0, 3))
mlumr_network_specs <- list(
  list(id = "mlumr_net_weibull_study", arms = "three",
       fit = list(distribution = "weibull")),
  list(id = "mlumr_net_gengamma_treatment_relaxed", arms = "replicated",
       fit = list(distribution = "gengamma", model = "relaxed",
                  intercepts = "treatment", aux_by = ".trt")),
  list(id = "mlumr_net_lognormal_hierarchical", arms = "replicated",
       fit = c(list(distribution = "lognormal", aux_by = ".trt"), hier)),
  list(id = "mlumr_net_gompertz_two_arm_class", arms = "two_arm", ties = TRUE,
       fit = list(distribution = "gompertz", model = "relaxed",
                  slope_class = c(A = "a", B = "b", C = "b"),
                  aux_by = "none")),
  list(id = "mlumr_net_mspline_study", arms = "three", ties = TRUE,
       fit = list(distribution = "mspline", n_knots = 3)),
  list(id = "mlumr_net_pexp_treatment_trt", arms = "replicated",
       fit = list(distribution = "pexp", intercepts = "treatment",
                  aux_by = ".trt", n_knots = 3)),
  list(id = "mlumr_net_mspline_hierarchical_none", arms = "replicated",
       fit = c(list(distribution = "mspline", aux_by = "none",
                    n_knots = 3), hier)),
  list(id = "mlumr_net_pexp_two_arm_relaxed", arms = "two_arm", ties = TRUE,
       fit = list(distribution = "pexp", model = "relaxed", relax = "age",
                  n_knots = 3))
)
for (s in mlumr_network_specs) {
  dat <- network_survival_data(2026L + length(cases), s$arms,
                               isTRUE(s$ties))
  fit <- utils::modifyList(list(model = "spfa"), s$fit)
  cap <- do.call(capture_stan_data, c(list(dat), fit))
  sd <- cap$stan_data
  # The program alone names the case: data of the second shape have no
  # two-treatment program to be compared with.
  stem <- cap$program
  stopifnot(sd$n_effect == 0L, !is.null(sd$aux_group_of_mu),
            is.null(sd$n_strata), length(sd$agd_row_weight) == sd$n_agd_rows)
  if (isTRUE(s$ties)) stopifnot(any(sd$agd_count > 1L))
  spec <- list(id = s$id, group = "networks", shape_points = NULL)
  pts <- case_points(sd, spec)
  cases[[s$id]] <- list(id = s$id, group = "networks", stem = stem,
                        model = fit$model, distribution = fit$distribution,
                        fixture = list(arms = s$arms, ties = isTRUE(s$ties)),
                        fit = fit, data = sd, points = pts$points,
                        scale = pts$scale)
  moved <- pts$scale[pts$scale != 1]
  cat(sprintf("%-46s %-32s n_ipd=%3d n_agd=%3d rows=%d mu=%d groups=%d%s\n",
              s$id, stem, sd$n_ipd, sd$n_agd, sd$n_agd_rows,
              sd$n_mu, sd$n_aux_group,
              if (length(moved)) paste0(" scaled ", paste(names(moved), moved,
                                                          sep = " x",
                                                          collapse = ", "))
              else ""))
}

# ---- shape regression ----------------------------------------------------------

# The shapes depend on covariates (`aux_reg`), written directly as the
# networks above are, and judged against the reference: one and two
# covariates over the seven distributions with a shape and the two flexible
# baselines, under every `aux_by`, intercepts per arm and hierarchical,
# SPFA and relaxed, entry with all four statuses, tied rows. Registered
# last, so that every case above keeps its seed.
reg_specs <- list(
  list(id = "net_weibull_aux_reg_none", dist = 2L, arms = three,
       aux_by = "none", aux_reg = 1L),
  list(id = "net_gompertz_aux_reg_trt_relaxed", dist = 3L, arms = three,
       model = "relaxed", aux_by = "trt", aux_reg = 1:2),
  list(id = "net_weibull-aft_aux_reg_hierarchical", dist = 5L,
       arms = replicated, intercepts = "hierarchical", aux_by = "trt",
       aux_reg = 1L),
  list(id = "net_lognormal_aux_reg_mixed_entry", dist = 6L, arms = two_arm,
       mixed = TRUE, aux_reg = 1:2),
  list(id = "net_loglogistic_aux_reg_tied_kept", dist = 7L, arms = three,
       ties = TRUE, reuse = 0L, aux_reg = 2L),
  list(id = "net_gamma_aux_reg_none", dist = 8L, arms = four, aux_by = "none",
       aux_reg = 1:2, reg_prior = c(0.1, 0.5, 1, 4)),
  list(id = "net_gengamma_aux_reg_relaxed", dist = 9L, arms = three,
       model = "relaxed", aux_reg = 1:2),
  list(id = "net_mspline_aux_reg_none", baseline = "mspline", arms = three,
       aux_by = "none", aux_reg = 1L),
  list(id = "net_mspline_aux_reg_study_mixed", baseline = "mspline",
       arms = two_arm, mixed = TRUE, aux_reg = 1:2,
       reg_prior = c(0, 0.5, 1, 4)),
  list(id = "net_pexp_aux_reg_hierarchical", baseline = "pexp",
       arms = replicated, intercepts = "hierarchical", aux_by = "trt",
       aux_reg = 2L),
  # The shapes the regression can reach: a gamma shape and a generalized
  # gamma second shape of 1e3 at the covariate center whose largest point
  # reaches 1e5, and one of 0.05 whose smallest reaches 1e-3.
  list(id = "net_gamma_aux_reg_extreme_k", dist = 8L, arms = three,
       aux_by = "none", aux_reg = 1L, extreme = TRUE),
  list(id = "net_gengamma_aux_reg_extreme_k", dist = 9L, arms = three,
       aux_by = "none", aux_reg = 1L, extreme = TRUE)
)
# Points with the shape of every group at `k` and the regression coefficient
# of that shape set so that the shape of the row with the largest covariate
# is `reach` (the largest shape when `reach > k`, the smallest otherwise);
# every other coordinate zero.
extreme_k_point <- function(sd, k, reach) {
  d <- survival_layout(sd)
  n <- n_survival_unconstrained(d)
  z <- c(d$X_ipd[, d$aux_cov], as.vector(d$X_int[, , d$aux_cov]))
  b <- log(reach / k) / max(z)
  u <- numeric(n)
  g <- d$n_aux_group
  first <- n_beta_tilde(d)
  gamma <- d$dist == 8L
  # aux (k for the gamma, sigma for the generalized gamma), then aux2.
  u[first + seq_len(g)] <- if (gamma) log(k) else 0
  if (!gamma) u[first + g + seq_len(g)] <- log(k)
  reg <- n - d$n_aux_cov * (1L + !gamma) + seq_len(d$n_aux_cov)
  u[if (gamma) reg else reg + d$n_aux_cov] <- b
  u
}
for (s in reg_specs) {
  args <- s[setdiff(names(s), c("id", "extreme"))]
  flexible <- !is.null(s$baseline)
  if (flexible) args$dist <- NA_integer_
  sd <- do.call(network_data, c(list(seed = 2026L + length(cases)), args))
  spec <- list(id = s$id, group = "networks", shape_points = NULL)
  distribution <- if (flexible) s$baseline else parametric[[sd$dist]]
  stem <- if (flexible) "mlumr_survival_mspline" else "mlumr_survival"
  stopifnot(sd$n_aux_cov == length(s$aux_reg))
  pts <- case_points(sd, spec)
  if (isTRUE(s$extreme)) {
    which <- if (sd$dist == 8L) "aux" else "aux2"
    pts$points$extreme_high <- extreme_k_point(sd, 1e3, 1e5)
    pts$points$extreme_low <- extreme_k_point(sd, 0.05, 1e-3)
    reached <- largest_row_shape(sd, pts$points$extreme_high, which)
    for (nm in c("extreme_high", "extreme_low")) {
      if (!finite_at(sd, pts$points[[nm]])) {
        stop(s$id, ": the model is not finite at ", nm)
      }
      pts$scale[[nm]] <- 1
    }
    cat(sprintf("%s: largest %s %.4g\n", s$id, which, reached))
  }
  cases[[s$id]] <- list(id = s$id, group = "networks", stem = stem,
                        model = s$model %||% "spfa",
                        distribution = distribution, fixture = list(),
                        fit = args, data = sd, points = pts$points,
                        scale = pts$scale)
  cat(sprintf("%-46s %-32s n_ipd=%3d n_agd=%3d rows=%d mu=%d groups=%d aux_cov=%d\n",
              s$id, stem, sd$n_ipd, sd$n_agd, sd$n_agd_rows, sd$n_mu,
              sd$n_aux_group, sd$n_aux_cov))
}

# Shape regression through mlumr(): two-treatment data, and data of three
# treatments, so that the Stan data are those R sends.
mlumr_reg_specs <- list(
  list(id = "mlumr_weibull_aux_reg", fit = list(distribution = "weibull",
                                                aux_regression = ~ age)),
  list(id = "mlumr_mspline_aux_reg_relaxed",
       fit = list(distribution = "mspline", model = "relaxed",
                  aux_regression = ~ age + male, n_knots = 3)),
  list(id = "mlumr_net_gengamma_aux_reg", arms = "three",
       fit = list(distribution = "gengamma", aux_regression = ~ age))
)
for (s in mlumr_reg_specs) {
  seed <- 2026L + length(cases)
  dat <- if (is.null(s$arms)) make_data(seed = seed) else
    network_survival_data(seed, s$arms)
  fit <- utils::modifyList(list(model = "spfa"), s$fit)
  cap <- do.call(capture_stan_data, c(list(dat), fit))
  sd <- cap$stan_data
  stopifnot(sd$n_aux_cov > 0L)
  spec <- list(id = s$id, group = "networks", shape_points = NULL)
  pts <- case_points(sd, spec)
  cases[[s$id]] <- list(id = s$id, group = "networks", stem = cap$program,
                        model = fit$model, distribution = fit$distribution,
                        fixture = list(arms = s$arms %||% "two"),
                        fit = fit, data = sd, points = pts$points,
                        scale = pts$scale)
  cat(sprintf("%-46s %-32s n_ipd=%3d n_agd=%3d rows=%d mu=%d groups=%d aux_cov=%d\n",
              s$id, cap$program, sd$n_ipd, sd$n_agd, sd$n_agd_rows, sd$n_mu,
              sd$n_aux_group, sd$n_aux_cov))
}

# ---- models without covariates -----------------------------------------------

# No covariate, so no slope parameter: the design is its intercept columns and
# every slope group is empty. Each likelihood family of both programs with
# patients and with aggregate arms alone, two empty slope groups, and
# hierarchical intercepts. Registered last, so that every case above keeps
# its seed.
no_covariate_specs <- list(
  list(id = "net_exponential_no_covariates", dist = 1L, arms = three),
  list(id = "net_weibull_no_covariates_relaxed", dist = 2L, arms = two_arm,
       model = "relaxed", mixed = TRUE),
  list(id = "net_lognormal_no_covariates_no_ipd", dist = 6L, arms = no_ipd),
  list(id = "net_gengamma_no_covariates", dist = 9L, arms = three,
       aux_by = "trt"),
  list(id = "net_gengamma_no_covariates_no_ipd", dist = 9L, arms = no_ipd,
       aux_by = "none"),
  list(id = "net_weibull_no_covariates_hierarchical", dist = 2L,
       arms = replicated, intercepts = "hierarchical", aux_by = "trt"),
  list(id = "net_mspline_no_covariates", baseline = "mspline",
       arms = two_arm, mixed = TRUE),
  list(id = "net_pexp_no_covariates_no_ipd", baseline = "pexp", arms = no_ipd,
       model = "relaxed", aux_by = "none"),
  list(id = "net_mspline_no_covariates_hierarchical", baseline = "mspline",
       arms = replicated, intercepts = "hierarchical", aux_by = "trt")
)
for (s in no_covariate_specs) {
  cases[[s$id]] <- network_case(c(s, list(n_cov = 0L)))
}

# ---- the priors on the log and the flat prior ---------------------------------

# Copies of network cases above with those families, so built after all of
# them: every positive parameter of both programs.
source(file.path(parity_dir, "prior-families.R"))
for (s in list(list("net_gengamma_treatment", 3L),
               list("net_gengamma_hierarchical_relaxed", 4L),
               list("net_mspline_hierarchical", 3L),
               list("net_mspline_aux_reg_none", 4L))) {
  case <- cases[[s[[1L]]]]
  case$id <- sub("net_", "net_prior_families_", s[[1L]], fixed = TRUE)
  case$data <- with_prior_families(case$data, positive = s[[2L]])
  cases[[case$id]] <- case
}

root <- normalizePath(file.path(parity_dir, "..", ".."))
git <- function(...) {
  tryCatch(system2("git", c("-C", shQuote(root), ...), stdout = TRUE),
           error = function(e) NA_character_)
}
meta <- list(created = format(Sys.time(), "%Y-%m-%d %H:%M:%S %Z"),
             mlumr_version = as.character(utils::packageVersion("mlumr")),
             source_root = root, git_head = git("rev-parse", "HEAD"),
             git_dirty = length(git("status", "--porcelain")) > 0,
             r_version = R.version.string, n_cases = length(cases))
dir.create(dirname(out_file), recursive = TRUE, showWarnings = FALSE)
saveRDS(list(meta = meta, cases = cases), out_file)
cat(sprintf("Wrote %d cases to %s (%s)\n", length(cases), out_file,
            meta$git_head))
