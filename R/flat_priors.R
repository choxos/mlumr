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
#' @return `invisible(TRUE)`, or an error naming what is missing.
#' @noRd
.check_flat_priors <- function(d, likelihoods, link) {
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
  status <- get("status")
  (status == 1L | (status == 3L & get("start_time") > 0)) &
    get("delay_time") == 0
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
# the likelihood; the exponentials and the flexible baselines have no shape.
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

.check_flat_slopes <- function(d, likelihoods, location) {
  groups <- which(as.vector(d$prior_slope_dist) == .prior_dist_codes[["flat"]])
  map <- matrix(d$slope_map, d$n_slope, d$n_cov)
  slopes <- sort(unique(as.vector(map[groups, ])))
  # The slope parameters' columns for rows X of the intercepts mu.
  design <- function(X, mu) {
    out <- matrix(0, nrow(X), d$n_slope_par)
    g <- as.vector(d$slope_of_mu)[mu]
    for (j in seq_len(d$n_cov)) out[cbind(seq_along(mu), map[g, j])] <- X[, j]
    out[, slopes, drop = FALSE]
  }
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
  invisible(TRUE)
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
#' The one gate before sampling: the residual variation of normal patients
#' and what flat priors need. Reads the data the program receives, after
#' centering, so the data without a unit can be judged the same way.
#' @inheritParams .check_flat_priors
#' @return `invisible(TRUE)`, or an error of class
#'   `mlumr_improper_posterior`.
#' @noRd
.check_proper_posterior <- function(d, likelihoods, link) {
  if (likelihoods$family == "normal") .check_normal_residual_variation(d, link)
  .check_flat_priors(d, likelihoods, link)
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
# divergent integral: one for each prior whose density is finite at zero, and
# at least one. The log Student t puts more mass there than any power.
.two_scale_excess <- function(...) {
  max(1L, sum(c(...) != .prior_dist_codes[["log_student_t"]]))
}

# The rank of X, and whether it fits y exactly to numerical precision
# (residual sum of squares at most 1e-12 of the total around the mean). X
# spans the constant. No rows are fitted exactly.
.exact_fit <- function(X, y) {
  if (!length(y)) return(list(rank = 0L, exact = TRUE))
  y <- y - mean(y)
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

# The directions of the design's coefficients (intercepts, then slopes) that
# can move by M at a prior density that falls more slowly than exp(-c M) for
# any c, one per column: Student t and flat priors, and each hierarchical
# intercept on its own where the between-study SD has any prior but a
# half-normal, since that SD carries the deviation.
.heavy_tailed_directions <- function(d) {
  heavy <- function(dist) {
    as.vector(dist) %in% .prior_dist_codes[c("student_t", "flat")]
  }
  own <- diag(1, d$n_mu)
  mu <- if (!isTRUE(d$hierarchical == 1L)) {
    own[, rep(heavy(d$prior_intercept_dist), d$n_mu), drop = FALSE]
  } else if (d$prior_het_dist != .prior_dist_codes[["normal"]]) {
    own
  } else {
    .flat_location(d, c(prior_intercept = heavy(d$prior_intercept_dist),
                        prior_trt = heavy(d$prior_trt_dist)), TRUE)$design
  }
  map <- matrix(d$slope_map, d$n_slope, d$n_cov)
  slopes <- seq_len(d$n_slope_par) %in% map[heavy(d$prior_slope_dist), ]
  slope <- diag(1, d$n_slope_par)[, slopes, drop = FALSE]
  rbind(cbind(mu, matrix(0, d$n_mu, ncol(slope))),
        cbind(matrix(0, d$n_slope_par, ncol(mu)), slope))
}

# Whether some direction lowers the linear predictor of every row of `down`
# and moves none of `fixed`. Within the null space of `fixed` this is a strict
# system of linear inequalities, solved by the Ho-Kashyap iteration, which
# ends at a solution or at a proof that there is none.
.falls_only_at <- function(fixed, down) {
  if (!ncol(down)) return(FALSE)
  A <- -down
  if (nrow(fixed)) {
    q <- qr(t(fixed))
    A <- A %*% qr.Q(q, complete = TRUE)[, -seq_len(q$rank), drop = FALSE]
  }
  size <- sqrt(rowSums(A^2))
  if (!ncol(A) || any(size <= 1e-9 * sqrt(rowSums(down^2)))) return(FALSE)
  A <- unique(A / size)
  b <- rep(1, nrow(A))
  for (i in seq_len(1000L)) {
    gap <- -stats::lm.fit(A, b)$residuals
    if (all(b + gap > 1e-8)) return(TRUE)
    if (all(gap <= 1e-10)) return(FALSE)
    b <- b + gap + abs(gap)
  }
  FALSE
}
