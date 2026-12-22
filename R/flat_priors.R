# When prior_flat() is accepted: the data must be shown to give a proper
# posterior before anything is sampled. The conditions are sufficient ones.
#
# The argument is the same in every family. Integrate the likelihood over the
# parameters with a flat prior, the others held, and bound the result by
# something the proper priors integrate.
#
# * One observation whose likelihood has a finite integral over its linear
#   predictor bounds one direction. A count y >= 1 has integral 1 / y whatever
#   the exposure, the dispersion and the covariates; an event at time t seen
#   from time zero at most a polynomial in the shape over t; a normal
#   observation 1. An aggregate row does the same for its intercept, as an
#   average over its integration points. The other observations have a bounded
#   likelihood.
# * A binary observation bounds one side only. An event and a non-event of one
#   intercept bound it together, by a constant plus the distance between their
#   linear predictors, which grows linearly in the slopes: each such intercept
#   costs the slope prior one finite moment. Patients who overlap in the
#   covariates (no separation) give a likelihood that falls exponentially in
#   the intercepts and slopes together.
# * An ordered outcome is binary at its first boundary, whose cut point is
#   fixed at zero, and no category above it is more probable than their sum.

#' Refuse flat priors the data do not show to give a proper posterior
#'
#' Reads the data the program receives, after centering.
#' @param d The Stan data list.
#' @param likelihoods `.resolve_likelihoods()` output.
#' @param link The link of the fit.
#' @param certify As in `.check_proper_posterior()`.
#' @return `invisible(TRUE)`, or an error naming what is missing.
#' @noRd
.check_flat_priors <- function(d, likelihoods, link, certify = FALSE) {
  is_flat <- function(field) d[[field]] == .prior_dist_codes[["flat"]]
  hierarchical <- isTRUE(d$hierarchical == 1L)
  flat <- c(prior_intercept = is_flat("prior_intercept_dist"),
            prior_trt = hierarchical && d$n_trt > 1L &&
              is_flat("prior_trt_dist"),
            prior_beta = d$n_slope_par > 0L && any(is_flat("prior_slope_dist")))
  if (!any(flat)) return(invisible(TRUE))

  if (likelihoods$family == "normal" && identical(link, "log")) {
    .stop_flat(names(which(flat)),
               "under the log link the normal likelihood does not vanish as ",
               "the mean goes to zero, so the posterior is improper")
  }
  if (likelihoods$family == "survival") .check_flat_shape_priors(d, flat)
  location <- .flat_location(d, flat, hierarchical)
  if (ncol(location$design)) .check_flat_location(d, flat, likelihoods, location)
  if (flat[["prior_beta"]]) .check_flat_slopes(d, likelihoods, location$design)
  if (!is.null(d$n_scoef)) {
    .check_flat_baseline(d, flat, location$design, certify)
  }
  invisible(TRUE)
}

.stop_flat <- function(args, ...) {
  .stop_improper(.and_list(paste0("`", args, "`")), " cannot be prior_flat() ",
                 "for these data: ", ..., ". Use a proper prior, for example a ",
                 "wide prior_normal().")
}

# How a side's likelihood bounds its linear predictor.
.flat_kind <- function(likelihood) {
  if (likelihood %in% c("poisson", "negbinomial")) "count"
  else if (likelihood %in% c("normal", "survival")) likelihood
  else "binary"
}

# The intercepts as a linear function of the location parameters with a flat
# prior: one row per intercept. Without hierarchical intercepts those are the
# intercepts themselves, with them mu_0 and the treatment differences.
.flat_location <- function(d, flat, hierarchical) {
  if (!hierarchical) {
    design <- diag(1, d$n_mu)[, rep(flat[["prior_intercept"]], d$n_mu),
                              drop = FALSE]
    return(list(design = design))
  }
  later <- seq_len(d$n_trt)[-1L]
  design <- cbind(1, outer(as.vector(d$trt_of_mu), later, "==") + 0)
  keep <- c(flat[["prior_intercept"]], rep(flat[["prior_trt"]], length(later)))
  list(design = design[, keep, drop = FALSE])
}

# Event and non-event counts of the binary reading of each side by intercept;
# an ordered outcome is read at its first boundary, which an aggregate row
# must report.
.flat_binary_counts <- function(d, side, ordered) {
  if (side == "ipd") {
    y <- as.vector(d$y_ipd) > as.integer(ordered)
    return(list(mu = as.vector(d$mu_ipd), yes = as.numeric(y),
                no = as.numeric(!y)))
  }
  if (ordered) {
    first <- d$r_agd[, 1L]
    seen <- d$reported[, 2L] == 1L
    return(list(mu = as.vector(d$mu_agd)[seen],
                yes = (as.vector(d$n_agd) - first)[seen], no = first[seen]))
  }
  # Arms read through their joint subgroup margins: events and patients of
  # each margin.
  joint <- if (is.matrix(d$R) && is.matrix(d$H)) {
    list(mu = as.vector(d$mu_joint), yes = rowSums(d$R),
         no = rowSums(d$H - d$R))
  }
  list(mu = c(as.vector(d$mu_agd), joint$mu),
       yes = c(as.vector(d$r_agd), joint$yes),
       no = c(as.vector(d$n_agd) - as.vector(d$r_agd), joint$no))
}

# Whether each patient, or reconstructed individual, is an event that bounds
# its linear predictor: observed exactly, or in an interval that starts after
# zero, and at risk from time zero.
.flat_survival_events <- function(d, side) {
  get <- function(field) as.vector(d[[paste0(side, "_", field)]])
  # The spline program reads times through the integrated basis, which is
  # positive at every time after zero.
  after_zero <- function(what) {
    if (is.null(d$n_scoef)) return(get(paste0(what, "_time")) > 0)
    rowSums(d[[paste0("ib_", side, "_", what)]]) > 0
  }
  status <- get("status")
  (status == 1L | (status == 3L & after_zero("start"))) & !after_zero("delay")
}

# The intercepts that carry evidence of their own.
.flat_bounded_intercepts <- function(d, likelihoods) {
  ordered <- likelihoods$family == "ordered"
  out <- logical(d$n_mu)
  yes <- no <- numeric(d$n_mu)
  for (side in c("ipd", "agd")) {
    mu <- as.vector(d[[paste0("mu_", side)]])
    switch(.flat_kind(likelihoods[[side]]),
      normal = out[mu] <- TRUE,
      count = {
        y <- as.vector(d[[if (side == "ipd") "y_ipd" else "r_agd"]])
        out[mu[y > 0]] <- TRUE
      },
      survival = {
        if (side == "agd") mu <- mu[as.vector(d$agd_arm)]
        out[mu[.flat_survival_events(d, side)]] <- TRUE
      },
      binary = {
        b <- .flat_binary_counts(d, side, ordered)
        yes <- yes + tapply(b$yes, factor(b$mu, seq_len(d$n_mu)), sum,
                            default = 0)
        no <- no + tapply(b$no, factor(b$mu, seq_len(d$n_mu)), sum,
                          default = 0)
      }
    )
  }
  out | (yes > 0 & no > 0)
}

.check_flat_location <- function(d, flat, likelihoods, location) {
  args <- names(which(flat[c("prior_intercept", "prior_trt")]))
  bounded <- .flat_bounded_intercepts(d, likelihoods)
  rank <- .flat_rank(location$design[bounded, , drop = FALSE])
  if (rank < ncol(location$design)) {
    kinds <- unique(vapply(likelihoods[c("ipd", "agd")], .flat_kind, ""))
    needs <- c(
      binary = if (likelihoods$family == "ordered") {
        "patients both in the lowest category and above it"
      } else {
        "patients both with and without the event"
      },
      count = "at least one event",
      survival = "an event observed from time zero"
    )[kinds]
    short <- unique(as.vector(d$trt_of_mu)[!bounded])
    .stop_flat(args,
               "each location with a flat prior needs ",
               paste(needs, collapse = " (binary outcomes) or "),
               ", and ", sum(!bounded), " of ", d$n_mu, " intercepts ",
               "(of treatment ", paste(short, collapse = ", "),
               " in the model's order) ",
               if (sum(!bounded) == 1L) "has" else "have", " none")
  }
  # Each of these locations costs the slope prior one finite moment, which a
  # Student t has below its degrees of freedom.
  binary <- any(vapply(likelihoods[c("ipd", "agd")], .flat_kind, "") == "binary")
  student <- as.vector(d$prior_slope_dist) == 1L
  if (binary && d$n_slope_par > 0L && any(student)) {
    df <- min(as.vector(d$prior_slope_df)[student])
    if (df <= ncol(location$design)) {
      .stop_flat(args,
                 "with ", ncol(location$design), " flat location",
                 if (ncol(location$design) > 1L) "s", " a Student t ",
                 "coefficient prior needs more than ",
                 ncol(location$design), " degrees of freedom, and it has ",
                 format(df), ", or give the coefficients a normal prior")
    }
  }
}

# A survival likelihood integrated over a linear predictor grows as a power of
# the shape, so the shape prior must have finite moments. The lognormal SD and
# the generalized gamma's first parameter are scales, whose large values lower
# the likelihood; the exponentials have no shape, and the smoothing SDs of the
# flexible baselines are read by `.check_flat_baseline()`.
.check_flat_shape_priors <- function(d, flat) {
  if (is.null(d$dist)) return(invisible(TRUE))
  heavy <- function(field) {
    names(.prior_dist_codes)[d[[field]] + 1L] %in% c("student_t",
                                                     "log_student_t")
  }
  bad <- c(prior_aux = d$dist %in% c(2L, 3L, 5L, 7L, 8L) &&
             heavy("prior_aux_dist"),
           prior_aux2 = d$dist == 9L && heavy("prior_aux2_dist"),
           # The exponential of a Student t coefficient has no moments.
           prior_aux_reg = isTRUE(d$n_aux_cov > 0L) &&
             heavy("prior_aux_reg_dist"))
  if (any(bad)) {
    .stop_flat(names(which(flat)),
               "the likelihood can grow with the shape, so ",
               .and_list(paste0("`", names(which(bad)), "`")),
               " must have finite moments (normal",
               if (any(bad[1:2])) ", exponential or log-normal",
               "), not a Student t")
  }
}

# A flexible baseline has a hazard of M(t)'w and a cumulative hazard of I(t)'w,
# with log(w) a random walk of the smoothing SD. An exact event integrates over
# its location to M(t)'w / I(t)'w, which is bounded. An event in an interval
# integrates to the log of the ratio of the cumulative hazards at its ends,
# which grows linearly in the SD: each flat direction that only such events
# bound costs the smoothing prior of their shape group one finite moment. An
# event at an internal knot of a piecewise exponential has the hazard of the
# next piece, which M(t)'w / I(t)'w does not bound unless the arm is observed
# in that piece.
.check_flat_baseline <- function(d, flat, location, certify = FALSE) {
  args <- names(which(flat))
  held <- matrix(FALSE, d$n_mu, d$n_scoef)
  open <- held
  exact <- interval <- numeric()
  mu_ipd <- as.vector(d$mu_ipd)
  S <- .flat_slope_design(d, matrix(d$X_ipd, length(mu_ipd), d$n_cov), mu_ipd)
  for (side in c("ipd", "agd")) {
    get <- function(field) d[[paste0(side, "_", field)]]
    basis <- function(prefix, suffix = "") {
      matrix(d[[paste0(prefix, "_", side, suffix)]], ncol = d$n_scoef)
    }
    mu <- as.vector(d[[paste0("mu_", side)]])
    if (side == "agd") mu <- mu[as.vector(d$agd_arm)]
    status <- as.vector(get("status"))
    seen <- basis("ib")
    seen[status == 3L, ] <- basis("ib", "_start")[status == 3L, ]
    seen[status == 2L, ] <- 0
    next_piece <- status == 1L & basis("b") > 0 & basis("ib") <= 0
    for (m in unique(mu)) {
      held[m, ] <- held[m, ] | colSums(seen[mu == m, , drop = FALSE] > 0) > 0
      open[m, ] <- open[m, ] | colSums(next_piece[mu == m, , drop = FALSE]) > 0
    }
    event <- .flat_survival_events(d, side)
    exact <- c(exact, mu[event & status == 1L])
    interval <- c(interval, mu[event & status == 3L])
    if (side == "ipd") {
      rows <- event & status == 1L
      groups <- as.vector(d$aux_group_of_mu)[mu[event & status == 3L]]
    }
  }
  if (any(open & !held & rowSums(location != 0) > 0)) {
    .stop_flat(args, "the last event of an arm falls on an internal knot of ",
               "the piecewise exponential baseline, whose next piece it ",
               "leaves without an upper bound. Moving the knot with `knots` ",
               "is another way")
  }
  rank_of <- function(mu) .flat_rank(location[mu, , drop = FALSE])
  short <- function(k, field) {
    code <- d[[paste0(field, "_dist")]]
    k > 0 && (code == .prior_dist_codes[["log_student_t"]] ||
                (code == .prior_dist_codes[["student_t"]] &&
                   d[[paste0(field, "_df")]] <= k))
  }
  # The flat coefficients that patients with exact events leave open.
  L <- location[mu_ipd[rows], , drop = FALSE]
  S <- S[rows, , drop = FALSE]
  slopes <- ncol(S) - (.flat_rank(cbind(L, S)) - .flat_rank(L))
  of_group <- function(mu, g) mu[as.vector(d$aux_group_of_mu)[mu] == g]
  most <- ncol(location) - rank_of(exact) + slopes
  # More events in intervals can raise the cost of a group up to this.
  cost <- if (certify) most else vapply(seq_len(d$n_aux_group), function(g) {
    rank_of(c(exact, of_group(interval, g))) - rank_of(exact) +
      if (g %in% groups) slopes else 0
  }, 0)
  bad <- c(
    prior_smooth = short(max(cost), "prior_sigma_smooth"),
    prior_aux_reg_smooth = isTRUE(d$n_aux_cov > 0L) &&
      short(most, "prior_aux_reg_smooth")
  )
  if (any(bad)) {
    .stop_flat(args, "only events in intervals bound ", max(cost),
               " of the parameters with a flat prior, so ",
               .and_list(paste0("`", names(which(bad)), "`")),
               " needs as many finite moments, which a Student t has ",
               "below its degrees of freedom")
  }
}

# The columns of the slope parameters with a flat prior, for rows X of the
# intercepts mu.
.flat_slope_design <- function(d, X, mu) {
  flat <- as.vector(d$prior_slope_dist) == .prior_dist_codes[["flat"]]
  map <- matrix(d$slope_map, d$n_slope, d$n_cov)
  out <- matrix(0, nrow(X), d$n_slope_par)
  g <- as.vector(d$slope_of_mu)[mu]
  for (j in seq_len(d$n_cov)) out[cbind(seq_along(mu), map[g, j])] <- X[, j]
  out[, sort(unique(as.vector(map[which(flat), ]))), drop = FALSE]
}

.check_flat_slopes <- function(d, likelihoods, location) {
  design <- function(X, mu) .flat_slope_design(d, X, mu)
  kind <- .flat_kind(likelihoods$ipd)
  mu <- as.vector(d$mu_ipd)
  S <- design(matrix(d$X_ipd, length(mu), d$n_cov), mu)
  fail <- function(...) .stop_flat("prior_beta", ...)
  if (kind != "normal" && !length(mu)) {
    fail("without patient-level data nothing shows that the aggregate rows ",
         "bound every coefficient")
  }
  if (kind == "binary") {
    y <- .flat_binary_counts(d, "ipd", likelihoods$family == "ordered")$yes
    M <- outer(mu, sort(unique(mu)), "==") + 0
    X <- cbind(M, S)
    if (.flat_rank(X) < ncol(X)) {
      fail("the patients' covariates do not determine every coefficient")
    }
    if (!requireNamespace("detectseparation", quietly = TRUE)) {
      fail("whether the covariates separate the patients with and without the ",
           "event must be checked with the detectseparation package, which ",
           "is not installed")
    }
    colnames(X) <- paste0("x", seq_len(ncol(X)))
    separated <- detectseparation::detect_separation(
      X, y, family = stats::binomial(), intercept = FALSE
    )$outcome
    if (!isFALSE(separated)) {
      fail("the covariates and intercepts separate the patients with and ",
           "without the event",
           if (likelihoods$family == "ordered") {
             " (an outcome above the lowest category)"
           }, ", so the coefficients have no finite bound")
    }
    return(invisible(TRUE))
  }
  L <- location[mu, , drop = FALSE]
  use <- switch(kind,
                count = as.vector(d$y_ipd) > 0,
                survival = .flat_survival_events(d, "ipd"),
                normal = rep(TRUE, length(mu)))
  if (kind == "normal") {
    # A normal row reads the mean of its points, one linear predictor; of a
    # row given as strata, weighted by their patients.
    rows <- as.vector(d$mu_agd)
    pw <- .fit_point_weights(d)
    X <- if (is.null(pw)) d$X_int else d$X_int * as.vector(pw) * d$n_int
    means <- matrix(apply(X, c(1L, 3L), mean), length(rows), d$n_cov)
    S <- rbind(S, design(means, rows))
    L <- rbind(L, location[rows, , drop = FALSE])
    use <- rep(TRUE, nrow(S))
  }
  L <- L[use, , drop = FALSE]
  if (.flat_rank(cbind(L, S[use, , drop = FALSE])) <
        .flat_rank(L) + ncol(S)) {
    fail(switch(kind,
                count = "the patients with at least one event",
                survival = "the patients with an event observed from time zero",
                normal = "the patients and aggregate rows"),
         " do not determine every coefficient")
  }
  if (kind == "count" && .flat_kind(likelihoods$agd) == "binary") {
    .check_flat_slope_moments(d, L, S[use, , drop = FALSE], location,
                              mu[use])
  }
  invisible(TRUE)
}

# A flat location that only aggregate events and non-events bound costs a
# finite moment of the coefficients (see above). Where patients with counts
# determine flat coefficients only given the other locations, the coefficients
# move linearly with those, whose priors then pay: a Student t of `mu_0`, the
# treatment differences or the between-study SD needs that many moments.
.check_flat_slope_moments <- function(d, L, S, location, mu) {
  cost <- ncol(location) - .flat_rank(L)
  if (cost < 1L || !isTRUE(d$hierarchical == 1L)) return(invisible(TRUE))
  heavy <- function(field) {
    code <- d[[paste0("prior_", field, "_dist")]]
    code == .prior_dist_codes[["log_student_t"]] ||
      (code == .prior_dist_codes[["student_t"]] &&
         d[[paste0("prior_", field, "_df")]] <= cost)
  }
  few <- c(prior_intercept = heavy("intercept"),
           prior_trt = d$n_trt > 1L && heavy("trt"), prior_het = heavy("het"))
  if (!any(few)) return(invisible(TRUE))
  free <- if (few[["prior_het"]]) diag(1, d$n_mu) else
    .flat_location(d, few, TRUE)$design
  L <- cbind(L, free[mu, , drop = FALSE])
  if (.flat_rank(cbind(L, S)) < .flat_rank(L) + ncol(S)) {
    .stop_flat("prior_beta",
               "the patients with at least one event determine the ",
               "coefficients only given the intercepts, and the binary ",
               "aggregate rows need ", cost, " finite moment",
               if (cost > 1L) "s", " of ",
               .and_list(paste0("`", names(which(few)), "`")),
               ", which a Student t has below its degrees of freedom")
  }
}

# The rank of a design whose columns may be in any units.
.flat_rank <- function(X) {
  if (!length(X)) return(0L)
  size <- sqrt(colSums(X^2))
  if (all(size == 0)) return(0L)
  qr(sweep(X[, size > 0, drop = FALSE], 2L, size[size > 0], "/"))$rank
}


# Proper priors do not make every posterior proper: a likelihood that grows
# without bound where a scale goes to zero needs a prior that vanishes there.

#' Refuse data and priors whose posterior is improper
#'
#' The one gate before sampling: the residual variation of normal patients,
#' exact survival times that a scale or shape can fit without bound, and what
#' flat priors need. Reads the data the program receives, after
#' centering, so the data without a unit can be judged the same way.
#' @inheritParams .check_flat_priors
#' @param certify `TRUE` to pass only data to which any others can be added
#'   and leave the posterior proper.
#' @return `invisible(TRUE)`, or an error of class
#'   `mlumr_improper_posterior`.
#' @noRd
.check_proper_posterior <- function(d, likelihoods, link, certify = FALSE) {
  if (likelihoods$family == "normal") {
    .check_normal_residual_variation(d, link, certify)
  }
  if (likelihoods$family == "survival") .check_survival_exact_times(d, certify)
  .check_flat_priors(d, likelihoods, link, certify)
}

#' The pointwise units without which the posterior is not shown to be proper
#'
#' The leave-one-out predictive density of a unit is an expectation over the
#' posterior without it. Where that is improper the density does not exist,
#' and importance sampling still returns a number for it. Each unit is judged
#' as `mlumr()` judges the data of a fit, on the data without it.
#'
#' Patients and pseudo-individuals are first left out in halves: data that
#' pass with `certify` pass with any observations put back, so for ordinary
#' data two checks clear them all, and only a half that fails is divided.
#' Events at a knot, which can also make a posterior improper, are left out
#' one at a time.
#' @param object An `mlumr_fit` object.
#' @param groups The pointwise columns of each unit, from `.log_lik_units()`.
#' @return The positions of those units in `groups`.
#' @noRd
.improper_without <- function(object, groups) {
  d <- object$stan_data
  # A fit saved without its family or layout fields cannot be judged.
  if (is.null(object$family) || is.null(d$slope_of_mu)) return(integer(0))
  flat <- c("prior_intercept_dist", "prior_slope_dist",
            if (isTRUE(d$hierarchical == 1L)) "prior_trt_dist")
  flat <- any(unlist(d[flat]) == .prior_dist_codes[["flat"]])
  aux <- as.vector(d$prior_aux_dist) %||% 0L
  scale <- switch(object$family,
    normal = !.vanishes_at_zero(d$prior_sigma_dist),
    survival = !is.null(d$dist) && (
      (d$dist %in% c(6L, 9L) && !.vanishes_at_zero(aux)) ||
        (d$dist %in% c(2L, 3L, 5L, 7L, 8L) && aux %in% c(1L, 4L))
    ),
    FALSE
  )
  if (!(flat || scale)) return(integer(0))
  likelihoods <- c(as.list(object$likelihood), list(family = object$family))
  fails <- function(units, certify) {
    cut <- .loo_refit_cut(object, unlist(groups[units]))
    suppressWarnings(tryCatch({
      .check_proper_posterior(cut, likelihoods, object$link, certify)
      FALSE
    }, mlumr_improper_posterior = function(e) TRUE,
    mlumr_posterior_not_established = function(w) TRUE))
  }
  search <- function(units) {
    if (!length(units)) return(integer(0))
    if (length(units) == 1L) return(units[fails(units, FALSE)])
    if (!fails(units, TRUE)) return(integer(0))
    odd <- seq_along(units) %% 2L == 1L
    c(search(units[odd]), search(units[!odd]))
  }
  n_ipd <- as.integer(d$n_ipd %||% 0L)
  first <- vapply(groups, `[`, 0, 1L)
  alone <- lengths(groups) > 1L |
    (object$family != "survival" & first > n_ipd)
  if (flat && !is.null(d$n_scoef)) {
    at_knot <- function(side) {
      rowSums(d[[paste0("b_", side)]] > 0 & d[[paste0("ib_", side)]] <= 0) > 0
    }
    rows <- at_knot("agd")
    if (!.tieagg_rows_are_original(d)) rows <- rows[.tieagg_metadata(d)$map]
    alone <- alone | first %in% which(c(at_knot("ipd"), rows))
  }
  block <- which(!alone)
  odd <- seq_along(block) %% 2L == 1L
  sort(as.integer(c(unlist(lapply(which(alone), search)),
                    search(block[odd]), search(block[!odd]))))
}

#' Why the scores of some units do not exist, for a message
#' @noRd
.improper_without_text <- function(object, unit, groups, improper) {
  view <- .tieagg_diagnostic_view(object)
  n_ipd <- length(.ordered_log_lik_columns(view$draws, "ipd"))
  labels <- .loo_unit_labels(view, unit, groups,
                             n_ipd, length(unlist(groups)) - n_ipd)[improper]
  if (length(labels) > 10L) {
    labels <- c(labels[1:10], paste(length(labels) - 10L, "more"))
  }
  if (length(labels) == 1L) {
    paste0("The posterior without ", labels, " is not shown to be proper ",
           "with these priors")
  } else {
    paste0("The posteriors without each one of ", .and_list(labels),
           " are not shown to be proper with these priors")
  }
}

#' Mark the units whose leave-one-out posterior is improper in a LOO result
#'
#' Their scores and the totals are missing and their Pareto k infinite.
#' @noRd
.loo_mark_improper <- function(out, object, unit, groups, improper) {
  if (!length(improper)) return(out)
  scores <- setdiff(colnames(out$pointwise), "influence_pareto_k")
  out$pointwise[improper, scores] <- NA_real_
  out$pointwise[improper, colnames(out$pointwise) == "influence_pareto_k"] <- Inf
  out$diagnostics$pareto_k[improper] <- Inf
  out$estimates[] <- NA_real_
  totals <- c("elpd_loo", "p_loo", "looic")
  out[c(totals, paste0("se_", totals))] <- NA_real_
  warning(.improper_without_text(object, unit, groups, improper), ", so ",
          "leave-one-out scores do not exist for ",
          if (length(improper) == 1L) "that unit" else "those units",
          ": they and the totals are NA. Proper priors of the intercepts and ",
          "coefficients, and a log-normal prior of a residual SD or scale, ",
          "avoid this.", call. = FALSE)
  out
}

.stop_improper <- function(...) {
  stop(errorCondition(paste0(...), class = "mlumr_improper_posterior",
                      call = NULL))
}

# Whether a scale's prior has every negative moment. Of the priors of a
# positive parameter only the log-normal does: the log Student t has none.
.vanishes_at_zero <- function(dist) {
  isTRUE(as.vector(dist) == .prior_dist_codes[["lognormal"]])
}

# The patients beyond the rank at which two scales that vanish together give a
# divergent integral: two for priors with a finite density at zero, and one for
# two log Student t priors, which put more mass there than any power. Where one
# is a log Student t, a single patient leaves the log of its scale, which has
# a mean for more than one degree of freedom.
.two_scale_excess <- function(dist, df) {
  log_t <- dist == .prior_dist_codes[["log_student_t"]]
  if (all(log_t) || (any(log_t) && df[log_t] <= 1)) 1L else 2L
}

# The rank of X, and whether it fits y exactly to numerical precision
# (residual sum of squares at most 1e-12 of the total, around the mean if X
# spans the constant). No rows are fitted exactly.
.exact_fit <- function(X, y) {
  if (!length(y)) return(list(rank = 0L, exact = TRUE))
  if (.spans_constant(X)) y <- y - mean(y)
  size <- max(abs(y))
  if (size > 0) y <- y / size
  fit <- stats::lm.fit(X, y)
  list(rank = fit$rank, exact = sum(fit$residuals^2) <= 1e-12 * sum(y^2))
}

# Maps the coefficients with one intercept per treatment to those of the
# design, whose intercepts then do not vary between studies.
.pooled_columns <- function(d) {
  slopes <- d$n_slope_par
  rbind(cbind(outer(as.vector(d$trt_of_mu), seq_len(d$n_trt), "==") + 0,
              matrix(0, d$n_mu, slopes)),
        cbind(matrix(0, slopes, d$n_trt), diag(1, slopes)))
}

# The degrees of freedom of a prior by its tail at a distance M, as the power
# of a density `M^-(df + 1)`: -1 for a flat prior, and Inf for a tail that
# falls faster than any power and more slowly than exp(-c M) for any c, as
# that of a hierarchical intercept under an exponential or log-normal
# between-study SD. NULL for a normal tail. The log Student t has the power 0
# up to a logarithm, which makes an integral converge where the powers alone
# are at the limit, so it counts as a little more.
.tail_df <- function(dist, df) {
  switch(names(.prior_dist_codes)[.prior_dist_codes == as.vector(dist)],
         student_t = as.vector(df), log_student_t = 1e-6, flat = -1,
         exponential = , lognormal = Inf, NULL)
}

# The moves of the design's coefficients (intercepts, then slopes) that a prior
# with such a tail allows: `map`, the columns that move together, and `df`.
# With hierarchical intercepts one large between-study SD moves them all.
#
# Moves whose columns have rank r on the rows that hold them place the
# coefficients there with a prior density `M^-(sum(df) + r)`.
.heavy_tailed_moves <- function(d) {
  columns <- function(map, df) {
    if (!is.null(df)) lapply(seq_len(ncol(map)), function(j) {
      list(map = map[, j, drop = FALSE], df = df)
    })
  }
  pad <- function(map) rbind(map, matrix(0, d$n_slope_par, ncol(map)))
  intercept <- .tail_df(d$prior_intercept_dist, d$prior_intercept_df)
  own <- diag(1, d$n_mu)
  mu <- if (isTRUE(d$hierarchical == 1L)) {
    means <- .flat_location(d, c(prior_intercept = TRUE, prior_trt = TRUE),
                            TRUE)$design
    het <- .tail_df(d$prior_het_dist, d$prior_het_df)
    c(columns(pad(means[, 1L, drop = FALSE]), intercept),
      columns(pad(means[, -1L, drop = FALSE]),
              .tail_df(d$prior_trt_dist, d$prior_trt_df)),
      if (!is.null(het)) list(list(map = pad(own), df = het)))
  } else {
    columns(pad(own), intercept)
  }
  group <- matrix(d$slope_map, d$n_slope, d$n_cov)
  slopes <- lapply(seq_len(d$n_slope_par), function(p) {
    g <- row(group)[match(p, group)]
    unit <- diag(1, d$n_mu + d$n_slope_par)[, d$n_mu + p, drop = FALSE]
    columns(unit, .tail_df(d$prior_slope_dist[g], d$prior_slope_df[g]))
  })
  c(mu, unlist(slopes, recursive = FALSE))
}

# Some moves together: the columns that leave the rows of `held` where they
# are (`map`, with a column of zeros), and the degrees of freedom of the moves
# plus the rank those rows take (`df`).
.joint_moves <- function(moves, held) {
  map <- do.call(cbind, c(list(matrix(0, ncol(held), 1L)),
                          lapply(moves, `[[`, "map")))
  N <- if (nrow(held)) .null_space(held %*% map) else diag(1, ncol(map))
  list(map = map %*% N,
       df = sum(vapply(moves, `[[`, 0, "df")) + ncol(map) - ncol(N))
}

# The combinations of `moves` with at most `most` degrees of freedom in all, as
# positions. Moves of flat priors cost nothing and are in each. NULL if there
# are more than 1000.
.move_sets <- function(moves, most) {
  df <- vapply(moves, `[[`, 0, "df")
  sets <- list(which(df < 0))
  for (j in which(df >= 0 & df <= most + sum(df < 0))) {
    sets <- c(sets, lapply(sets, c, j))
    sets <- sets[vapply(sets, function(k) sum(df[k]) <= most, logical(1))]
    if (length(sets) > 1000L) return(NULL)
  }
  sets
}

.spans_constant <- function(X) {
  !nrow(X) || sum(stats::lm.fit(X, rep(1, nrow(X)))$residuals^2) <=
    1e-12 * nrow(X)
}

# Whether some direction lowers the linear predictor of every row of `down`
# and of every row of `not_up` that it moves, and moves none of `fixed`; NA
# when that is not settled.
.falls_only_at <- function(fixed, down, not_up = down[0L, , drop = FALSE]) {
  if (!ncol(down)) return(FALSE)
  A <- -rbind(down, not_up) %*% .null_space(fixed)
  still <- sqrt(rowSums(A^2)) <= 1e-9 * sqrt(rowSums(rbind(down, not_up)^2))
  if (any(still[seq_len(nrow(down))])) return(FALSE)
  .strictly_solvable(A[!still, , drop = FALSE])
}

# An orthonormal basis of the directions X does not see.
.null_space <- function(X) {
  q <- qr(t(X))
  qr.Q(q, complete = TRUE)[, seq_len(ncol(X)) > q$rank, drop = FALSE]
}

# Whether A w > 0 has a solution, by the Ho-Kashyap iteration, which ends at
# one or at a proof that there is none; NA when it ends at neither. The proof
# is a nonnegative combination of rows that is zero: where A w >= 0, those
# rows (`rows`) are zero.
.strict_solution <- function(A) {
  if (!ncol(A)) return(list(exists = FALSE, rows = seq_len(nrow(A))))
  A <- A / sqrt(rowSums(A^2))
  b <- rep(1, nrow(A))
  for (i in seq_len(1000L)) {
    gap <- -stats::lm.fit(A, b)$residuals
    if (all(b + gap > 1e-8)) return(list(exists = TRUE))
    if (all(gap <= 1e-10)) {
      return(list(exists = FALSE, rows = which(gap < -1e-7)))
    }
    b <- b + gap + abs(gap)
  }
  list(exists = NA)
}

.strictly_solvable <- function(A) {
  .strict_solution(unique(A / sqrt(rowSums(A^2))))$exists
}

#' Refuse exact survival times that a scale or shape fits without bound
#'
#' The survival counterpart of `.check_normal_residual_variation()`. The
#' density of an exact time under the log-normal and the generalized gamma is
#' `1 / s` where the location equals the log time, `s` the scale; that of the
#' accelerated Weibull and the log-logistic is proportional to the shape
#' `a = 1 / s`. When the `n` exact times of a shape group are all fitted
#' exactly by a location design of rank `r`, integrating the locations leaves
#' `s^(r - n)`, or `a^(n - r)`. A scale prior with positive density at zero
#' does not integrate the first for `n > r`; a Student t shape prior with `df`
#' degrees of freedom does not integrate the second for `n - r >= df`.
#'
#' * The proportional hazards Weibull needs a linear predictor of
#'   `-a log(t)`, and the Gompertz one of `-a t`, which a normal prior bounds
#'   unless every log time is 0. A prior with a power tail does not: `n`
#'   events contribute `a^n`, and moves of the coefficients with `df` degrees
#'   of freedom in all and rank `r` cost `a^-(df + r)`
#'   (`.heavy_tailed_moves()`), so their degrees of freedom add to those of
#'   the shape.
#' * The gamma's density grows as `sqrt(a)`, so it needs twice the degrees of
#'   freedom. Its linear predictor moves with `log(a)`, which only a power
#'   tail allows.
#' * A reconstructed patient's density is the average over the integration
#'   points of its arm, so one point fits it: an arm fits as many distinct
#'   times as it has affinely independent points, and more where the times
#'   follow its points (`.match_times_to_points()`).
#' * A censored patient whose fitted location contradicts it, such as a time
#'   censored after the events of an arm without covariates, has a likelihood
#'   that vanishes faster than any power, and the posterior is proper.
#' * With hierarchical intercepts a scale can vanish with the between-study
#'   SD, as for normal patients.
#' @param d The Stan data list, after centering.
#' @param certify As in `.check_proper_posterior()`.
#' @return `invisible(TRUE)`, with a warning where the prior alone sets the
#'   scale, and one of class `mlumr_posterior_not_established` where a
#'   contradiction by the censored patients is not established.
#' @noRd
.check_survival_exact_times <- function(d, certify = FALSE) {
  dist <- as.integer(d$dist %||% 0L)
  scale <- dist %in% c(6L, 9L)
  code <- as.vector(d$prior_aux_dist)
  tails <- .prior_dist_codes[c("student_t", "log_student_t")]
  if (!scale && !(dist %in% c(2L, 3L, 5L, 7L, 8L) && code %in% tails)) {
    return(invisible(TRUE))
  }
  # The patients beyond the rank at which the integral diverges.
  excess <- if (scale) 1 else .tail_df(code, d$prior_aux_df)
  if (certify) excess <- -Inf
  rows <- .survival_design_rows(d)
  designs <- list(list(map = diag(1, d$n_mu + d$n_slope_par), excess = excess))
  if (scale && isTRUE(d$hierarchical == 1L) &&
        !.vanishes_at_zero(d$prior_het_dist)) {
    designs[[2L]] <- list(map = .pooled_columns(d), excess = .two_scale_excess(
      c(code, d$prior_het_dist), c(d$prior_aux_df, d$prior_het_df)
    ))
  }
  for (g in seq_len(d$n_aux_group)) {
    in_group <- Filter(function(r) r$group == g, rows)
    if (certify && !any(unlist(lapply(in_group, `[[`, "status")) == 1L)) {
      .stop_improper("A shape group has no exact event left.")
    }
    for (k in seq_along(designs)) {
      design <- designs[[k]]
      found <- if (dist %in% c(2L, 3L, 8L)) {
        others <- Filter(function(r) r$group != g, rows)
        .unbounded_moving_times(in_group, dist, excess, .heavy_tailed_moves(d),
                                held = .stack_designs(others, ncol(design$map)))
      } else {
        .unbounded_exact_times(in_group, design$map, design$excess)
      }
      if (isFALSE(found)) next
      n <- sum(vapply(in_group, function(r) sum(r$count[r$status == 1L]), 0))
      what <- if (scale) "scale" else "shape"
      why <- paste0("The locations fit all ", n, " exact event times that ",
                    "share a ", what, " exactly")
      if (scale && .vanishes_at_zero(code)) {
        warning(why, ", so nothing in the data keeps the scale away from ",
                "zero. The posterior is proper only through `prior_aux`, ",
                "which alone sets the scale.", call. = FALSE)
      } else if (is.na(found)) {
        warning(warningCondition(paste0(
          "Whether the locations can fit all ", n, " exact event times that ",
          "share a ", what, " exactly, beside the censored patients, is not ",
          "established, so the posterior may be improper. ",
          .exact_times_remedy(scale)
        ), class = "mlumr_posterior_not_established"))
      } else {
        .stop_improper(
          why, ", so the posterior is improper as the ", what,
          if (scale) " goes to zero" else " grows",
          if (k == 2L) " together with the between-study SD `tau`", ". ",
          .exact_times_remedy(scale)
        )
      }
      break
    }
  }
  invisible(TRUE)
}

.exact_times_remedy <- function(scale) {
  paste0("This happens with few or tied event times. Use ",
         if (scale) "a log-normal `prior_aux`, which has no mass near zero" else
           "a normal, exponential or log-normal `prior_aux`",
         ", share the shape between arms with `aux_by`, or choose another ",
         "`distribution`.")
}

# The observations of a survival fit by source, one element for the patients
# of each shape group and one per reconstructed arm: the times as log bounds
# of the location, their multiplicities, and the design rows, one per patient
# or (`points`) the distinct integration points any patient of the arm can
# take.
.survival_design_rows <- function(d) {
  X <- .layout_design(d, d$X_ipd, d$X_int)
  group <- as.vector(d$aux_group_of_mu)
  part <- function(side, keep, g, design, points, count, discrete = FALSE) {
    get <- function(field) as.vector(d[[paste0(side, "_", field)]])[keep]
    status <- get("status")
    end <- log(get("time"))
    list(group = g, status = status, count = count, X = design,
         points = points, discrete = discrete, time = end,
         lower = ifelse(status == 2L, -Inf,
                        ifelse(status == 3L, log(get("start_time")), end)),
         upper = ifelse(status == 0L, Inf, end))
  }
  of_ipd <- group[as.vector(d$mu_ipd)]
  ipd <- lapply(unique(of_ipd), function(g) {
    keep <- of_ipd == g
    part("ipd", keep, g, X$ipd[keep, , drop = FALSE], FALSE,
         rep(1, sum(keep)))
  })
  arm <- as.vector(d$agd_arm)
  count <- as.vector(d$agd_count %||% rep(1, length(arm)))
  agd <- lapply(unique(arm), function(k) {
    keep <- arm == k
    # `[` on one row would drop the dimension of the points with it.
    P <- unique(matrix(X$int[k, , ], dim(X$int)[2L]))
    part("agd", keep, group[as.vector(d$mu_agd)[k]], P, TRUE, count[keep],
         discrete = nrow(P) < dim(X$int)[2L])
  })
  c(ipd, agd)
}

.stack_designs <- function(rows, n_coef) {
  do.call(rbind, c(list(matrix(0, 0L, n_coef)), lapply(rows, `[[`, "X")))
}

# `.unbounded_exact_times()` for the families whose linear predictor moves as
# the shape grows: the proportional hazards Weibull (2), the Gompertz (3) and
# the gamma (8). `df` is that of the shape's prior and `held` the rows of the
# other shape groups, whose shapes stay.
.unbounded_moving_times <- function(rows, dist, df, moves, held) {
  if (dist == 3L) {
    on_time <- function(v) ifelse(is.finite(v), exp(v), v)
    rows <- lapply(rows, function(r) {
      r[c("time", "lower", "upper")] <- lapply(r[c("time", "lower", "upper")],
                                               on_time)
      r
    })
  }
  X <- .stack_designs(rows, ncol(held))
  events <- .stack_designs(lapply(rows, function(r) {
    event <- r$status == 1L
    r$X <- r$X[if (r$points) rep(any(event), nrow(r$X)) else event, ,
               drop = FALSE]
    r
  }), ncol(held))
  moves <- Filter(function(m) any(events %*% m$map != 0), moves)
  every <- .joint_moves(moves, held)
  if (dist == 8L) {
    if (!.spans_constant(events %*% every$map)) return(FALSE)
    # At twice the degrees of freedom the power of log(a) that a proper prior
    # leaves makes the integral converge.
    flat <- any(vapply(moves, `[[`, 0, "df") < 0)
    found <- .unbounded_exact_times(rows, diag(1, ncol(held)),
                                    2 * df + if (flat) 0 else 1e-6)
    return(if (isTRUE(found) && !.spans_constant(X %*% every$map)) NA else found)
  }
  fits <- function(move, excess) {
    # The Gompertz also needs the log of its shape in the linear predictor.
    if (dist == 3L && !.spans_constant(events %*% move$map)) return(FALSE)
    .unbounded_exact_times(rows, move$map, excess)
  }
  found <- fits(every, -Inf)
  if (isFALSE(found) || df == -Inf) return(found)
  n <- sum(vapply(rows, function(r) sum(r$count[r$status == 1L]), 0))
  sets <- .move_sets(moves, n - df)
  if (is.null(sets)) return(NA)
  found <- FALSE
  for (k in sets) {
    move <- .joint_moves(moves[k], held)
    one <- fits(move, df + move$df)
    if (isTRUE(one)) return(TRUE)
    if (is.na(one)) found <- NA
  }
  found
}

# Whether the exact times of one shape group are fitted exactly with `excess`
# or more patients beyond the rank, and the censored patients allow it: TRUE,
# FALSE, or NA when the search for allowed locations ends without an answer.
.unbounded_exact_times <- function(rows, map, excess) {
  X <- matrix(0, 0L, ncol(map))
  y <- numeric()
  n <- 0
  arms <- list()
  for (r in rows) {
    event <- r$status == 1L
    if (!any(event)) next
    n <- n + sum(r$count[event])
    P <- r$X %*% map
    if (r$points) {
      times <- unique(r$time[event])
      # A location gives each point one value.
      if (length(times) > nrow(P)) return(FALSE)
      arms <- c(arms, lapply(times, function(t) {
        list(P = P, time = t, discrete = r$discrete)
      }))
    } else {
      X <- rbind(X, P[event, , drop = FALSE])
      y <- c(y, r$time[event])
    }
  }
  if (!n) return(FALSE)
  # The locations that fit the events are `beta + N w`, of which `keep`
  # dimensions must remain.
  keep <- ncol(map) - (n - excess)
  beta <- numeric(ncol(map))
  N <- diag(1, ncol(map))
  fit <- .exact_fit(X, y)
  if (!fit$exact || n - fit$rank < excess) return(FALSE)
  if (length(y)) {
    beta <- stats::lm.fit(X, y)$coefficients
    beta[is.na(beta)] <- 0
    N <- .null_space(X)
  }
  found <- .match_times_to_points(arms, beta, N, keep)
  if (!is.list(found)) return(found)
  beta <- found$beta
  N <- found$N
  chosen <- any(vapply(arms, function(a) nrow(a$P) > 1L, logical(1)))

  # Locations of the exact fit that no censored patient contradicts: each
  # patient whose location is not determined gives a linear inequality in w.
  # Where they hold with room, the rank is that of the events. Where some hold
  # as equalities only, as for a patient censored on the left and one on the
  # right at one time, those pin the location as an event does.
  repeat {
    A <- matrix(0, 0L, ncol(N))
    above <- numeric()
    for (r in rows) {
      P <- r$X %*% map
      eta <- as.vector(P %*% beta)
      slack <- 1e-9 * max(1, abs(eta))
      free <- sqrt(rowSums((P %*% N)^2)) > 1e-9 * sqrt(rowSums(P^2))
      for (i in which(r$status != 1L)) {
        at <- if (r$points) seq_along(eta) else i
        if (any(!free[at] & eta[at] >= r$lower[i] - slack &
                  eta[at] <= r$upper[i] + slack)) next
        at <- at[free[at]]
        if (!length(at)) return(if (chosen) NA else FALSE)
        # Any free point serves a patient of an arm; those censored on the
        # left take another than those censored on the right.
        chosen <- chosen || length(at) > 1L
        one <- at[if (is.finite(r$lower[i])) 1L else length(at)]
        if (is.finite(r$lower[i])) {
          A <- rbind(A, P[one, ] %*% N)
          above <- c(above, r$lower[i] - eta[one])
        }
        if (is.finite(r$upper[i])) {
          A <- rbind(A, -P[one, ] %*% N)
          above <- c(above, eta[one] - r$upper[i])
        }
      }
    }
    if (!nrow(A)) return(TRUE)
    # A w > above has a solution exactly when A w - above t > 0, t > 0 has.
    rows_wt <- unique(cbind(A, -above))
    allowed <- .strict_solution(rbind(rows_wt, c(0 * N[1L, ], 1)))
    if (!isFALSE(allowed$exists)) return(allowed$exists)
    # Without t among the rows of the proof, the others hold as equalities.
    pinned <- allowed$rows
    fit <- if (all(pinned <= nrow(rows_wt))) {
      A <- rows_wt[pinned, seq_len(ncol(N)), drop = FALSE]
      above <- -rows_wt[pinned, ncol(N) + 1L]
      stats::lm.fit(A, above)
    }
    if (is.null(fit) || ncol(N) - fit$rank < keep ||
          any(abs(fit$residuals) > 1e-9 * max(1, abs(above)))) {
      return(if (chosen) NA else FALSE)
    }
    w <- fit$coefficients
    w[is.na(w)] <- 0
    beta <- beta + as.vector(N %*% w)
    N <- N %*% .null_space(A)
  }
}

# An integration point for every distinct event time of the reconstructed
# arms (`arms`, one element per arm and time) such that one location fits them
# all. The locations still open are `beta + N w`. A point they determine fits
# its own time at no cost; any other fits every time and takes one column of
# `N`, of which `keep` must remain. More times than the rank can be fitted, as
# those that are equally spaced on the log scale at equally spaced points, and
# points on a line fit theirs at a lower rank.
#
# The search ends after `nodes` trials. It is complete for up to eight points
# in four dimensions, as with three binary covariates. Without an answer it
# returns NA if the covariates of an arm are all discrete. With a continuous
# covariate it returns FALSE: its points then fit more times than the rank
# only for reported means and SDs in a set of measure zero, and a warning
# would meet every small trial.
# @return `list(beta, N)`, FALSE where there is none, or NA.
.match_times_to_points <- function(arms, beta, N, keep, nodes = 5000L) {
  search <- function(left, beta, N) {
    if (!length(left)) return(list(beta = beta, N = N))
    nodes <<- nodes - 1L
    if (nodes < 0L) return(NA)
    P <- left[[1L]]$P
    gap <- left[[1L]]$time - as.vector(P %*% beta)
    V <- P %*% N
    size <- sqrt(rowSums(V^2))
    free <- size > 1e-9 * sqrt(rowSums(P^2))
    if (any(!free & abs(gap) <= 1e-9 * max(1, abs(left[[1L]]$time)))) {
      return(search(left[-1L], beta, N))
    }
    if (ncol(N) - 1 < keep) return(FALSE)
    for (i in which(free)) {
      v <- V[i, ] / size[[i]]
      found <- search(left[-1L], beta + as.vector(N %*% v) * gap[[i]] / size[[i]],
                      N %*% .null_space(t(v)))
      if (!isFALSE(found)) return(found)
    }
    FALSE
  }
  found <- search(arms, beta, N)
  discrete <- any(vapply(arms, function(a) isTRUE(a$discrete), logical(1)))
  if (!is.list(found) && is.na(found) && !discrete) FALSE else found
}
