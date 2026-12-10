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
#   exp(690): 8 cases.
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
# The two-treatment fixtures are captured with the test option
# `mlumr.survival_layout_data`, so each also carries the fields R sends
# mlumr_survival.stan (the layout, the shape groups, the populations and
# their arm weights); the builder checks that they are what
# survival_layout() derives from the two-treatment fields.
#
# * networks: data with three or four treatments written directly in the
#   layout's terms, since mlumr() does not yet fit survival networks: one
#   intercept per arm, per treatment, or hierarchical; a shape per study, per
#   treatment, or one; SPFA, relaxed, classes of treatments and a partly
#   relaxed slope map; patients in two studies and none; an aggregate study
#   with two arms whose population weights them by size; all four statuses
#   with entry; tied rows. They are fitted by mlumr_survival.stan alone and
#   checked against the reference only.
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
options(mlumr.survival_layout_data = TRUE)

registry <- new.env()
registry$specs <- list()
add <- function(id, group, model, distribution, fixture = list(),
                fit = list(), arms = 1L, time_scale = 1, shape_points = NULL) {
  spec <- list(id = id, group = group, model = model,
               distribution = distribution, fixture = fixture, fit = fit,
               arms = arms, time_scale = time_scale,
               shape_points = shape_points)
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

# The fields of the layout program that two-treatment data do not have.
layout_fields <- c("n_mu", "n_slope", "slope_of_mu", "mu_ipd", "mu_agd",
                   "n_slope_par", "slope_map", "hierarchical", "n_trt",
                   "trt_of_mu", "n_aux_group", "aux_group_of_mu", "n_pop",
                   "pop_ipd", "pop_agd", "agd_row_weight", "n_effect",
                   "effect_mu", "effect_ref", "effect_pop", "n_delta",
                   "delta_slope", "delta_ref", "prior_slope_mean",
                   "prior_slope_sd", "prior_slope_dist", "prior_slope_df")
time_fields <- c("ipd_time", "ipd_start_time", "ipd_delay_time", "agd_time",
                 "agd_start_time", "agd_delay_time", "pred_times",
                 "rmst_grid_times")
scale_times <- function(sd, f) {
  for (field in time_fields) sd[[field]] <- sd[[field]] * f
  sd
}

shape_coordinates <- function(sd) {
  sd <- survival_layout(sd)
  n_beta_tilde(sd) + seq_len(sum(shape_sizes(sd)))
}
finite_at <- function(sd, u, bound = Inf) {
  lp <- tryCatch(survival_lp(sd, u), error = function(e) NA_real_)
  if (!is.finite(lp) || abs(lp) > bound) return(FALSE)
  out <- tryCatch(unlist(two_treatment_outputs(sd, u)), error = function(e) NA)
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
# intercept of each.
network_data <- function(seed, dist, arms, model = "spfa",
                         intercepts = "study", aux_by = "study",
                         slope_class = NULL, relax = NULL, n_cov = 2L,
                         n_int = 6L, mixed = FALSE, ties = FALSE,
                         reuse = 1L) {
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
    t_event <- stats::rweibull(n, 1.3, exp(0.5 - 0.3 * X[, 1]))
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
  out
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
  list(id = "net_weibull_no_agd", dist = 2L, arms = no_agd, aux_by = "trt")
)

specs <- registry$specs
cases <- list()
for (i in seq_along(specs)) {
  s <- specs[[i]]
  fixture <- utils::modifyList(list(seed = 2026L + i), s$fixture)
  dat <- do.call(make_data, fixture)
  call_args <- c(list(dat = dat, model = s$model,
                      distribution = s$distribution), s$fit)
  cond <- do.call(capture_stan_data, call_args)
  sd <- cond$stan_data
  if (s$arms > 1L) sd <- make_multi_arm(sd, s$arms)
  if (s$time_scale != 1) sd <- scale_times(sd, s$time_scale)
  # The layout fields R sends are those the reference derives from the
  # two-treatment fields, each sent once.
  if (anyDuplicated(names(sd))) stop(s$id, ": a Stan data field is sent twice.")
  derived <- survival_layout(sd[setdiff(names(sd), layout_fields)])
  for (f in intersect(layout_fields, names(derived))) {
    if (!identical(as.numeric(unlist(sd[[f]])), as.numeric(unlist(derived[[f]])))) {
      stop(s$id, ": R sends ", f, " other than the two-treatment layout.")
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
  cases[[s$id]] <- list(id = s$id, group = s$group, stem = cond$model_name,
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
}

for (s in network_specs) {
  args <- s[setdiff(names(s), "id")]
  sd <- do.call(network_data, c(list(seed = 2026L + length(cases)), args))
  spec <- list(id = s$id, group = "networks", shape_points = NULL)
  distribution <- parametric[[sd$dist]]
  stopifnot(sd$nB == sd$n_mu + sd$n_slope_par)
  if (isTRUE(s$ties)) stopifnot(any(sd$agd_count > 1L))
  if (isTRUE(s$mixed)) {
    stopifnot(all(0:3 %in% sd$agd_status), any(sd$agd_delay_time > 0))
  }
  pts <- case_points(sd, spec)
  cases[[s$id]] <- list(id = s$id, group = "networks", stem = "mlumr_survival",
                        model = s$model %||% "spfa",
                        distribution = distribution, fixture = list(),
                        fit = args, data = sd, points = pts$points,
                        scale = pts$scale)
  moved <- pts$scale[pts$scale != 1]
  cat(sprintf("%-46s %-32s n_ipd=%3d n_agd=%3d rows=%d mu=%d groups=%d%s\n",
              s$id, "mlumr_survival", sd$n_ipd, sd$n_agd, sd$n_agd_rows,
              sd$n_mu, sd$n_aux_group,
              if (length(moved)) paste0(" scaled ", paste(names(moved), moved,
                                                          sep = " x",
                                                          collapse = ", "))
              else ""))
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
