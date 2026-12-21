# Identification of the slopes of ordered categorical data. A patient
# reports the exceedance probability F(eta - c_k) at every boundary k; an
# aggregate row reports the mean over its integration points of
# F(eta - c_k) at the boundaries between its reported groups. Rows of one
# intercept on one covariate distribution form a unit, which reports the
# union of their boundaries. The rules below read the rank of three linear
# systems in the intercepts, the free cut points of each set and the slopes;
# the mirror certificate reads the declared distributions.
#
# * First order at zero slopes: each reported boundary of a row is the row
#   at its mean profile. A slope this system identifies is identified by
#   the expected information at zero slopes (`TRUE`), and near zero and at
#   generic values too when every slope its rows use is identified.
# * At the points: each reported boundary of a kept unit at each of its
#   points, after the constraints the intercepts and cut points absorb are
#   peeled off. A slope this system leaves free is aliased in the likelihood
#   (`FALSE`).
# * Between the two the slope is not established (`NA`): a unit that
#   reports two or more boundaries may inform it through the shape of its
#   category counts, and rows of one intercept on different distributions
#   through their means at each boundary. A slope the units inform only
#   through category shape, on covariates declared symmetric about the
#   units' means, has an exact mirror image and is refused (`FALSE`) unless
#   the option `mlumr.mirror_slopes = "fit"` is set.

#' The cut point set of each intercept
#' @param layout A layout of ordered data; `layout$cutpoints` is `"shared"`
#'   or `"treatment"`.
#' @return Integer, one per intercept: 1 for every intercept under shared
#'   cut points, else the intercept's treatment code.
#' @noRd
.ordered_set_of_mu <- function(layout) {
  if (identical(layout$cutpoints, "treatment")) {
    return(as.integer(layout$mu$trt))
  }
  rep(1L, nrow(layout$mu))
}

#' The boundaries each aggregate row reports
#' @return A logical matrix, one row per aggregate row and one column per
#'   boundary `k = 1, ..., C - 1`: `TRUE` when category `k + 1` starts one
#'   of the row's reported groups.
#' @noRd
.ordered_row_boundaries <- function(data) {
  reported <- .ordered_stan_outcomes(data)$reported
  reported[, -1L, drop = FALSE] == 1L
}

#' The units of ordered aggregate rows
#'
#' Rows of one intercept with one point set (or, before
#' [add_integration()], one declared distribution, `.agd_declared_keys()`)
#' see one law of the linear predictor, so together they report the
#' exceedance at the union of their boundaries. Two dichotomies of one
#' distribution at different cuts are two constraints, as one row reporting
#' both boundaries is.
#' @return A list: `unit` (one per aggregate row), `first` (the first row of
#'   each unit), `mu` (each unit's intercept), `K` (logical, units by
#'   boundaries) and `varies` (logical, units by covariates: the covariate
#'   varies over the unit's points, or can under its declared distribution).
#' @noRd
.ordered_units <- function(data, layout) {
  x_int <- data$integration_points
  points <- length(dim(x_int)) == 3L
  key <- if (points) {
    .agd_grid_keys(x_int, .grid_counts(data, x_int))
  } else {
    .agd_declared_keys(data)
  }
  mu <- layout$mu_agd
  id <- paste(mu, key, sep = "\n")
  unit <- match(id, unique(id))
  n_u <- length(unique(id))
  b <- .ordered_row_boundaries(data)
  spread <- .agd_row_spread(data, if (points) x_int)
  K <- matrix(FALSE, n_u, ncol(b))
  varies <- matrix(FALSE, n_u, ncol(spread))
  for (r in seq_along(unit)) {
    K[unit[[r]], ] <- K[unit[[r]], ] | b[r, ]
    varies[unit[[r]], ] <- varies[unit[[r]], ] | spread[r, ]
  }
  first <- match(seq_len(n_u), unit)
  list(unit = unit, first = first, mu = mu[first], K = K, varies = varies,
       points = points)
}

#' Peel off the constraints that nuisance parameters absorb
#'
#' Each kept constraint is a unit and a boundary: `mu_a - c_k^(t)` plus the
#' unit's linear predictor. A cut point `c_k^(t)`, `k >= 2`, of a set
#' without patients that exactly one kept constraint reports solves that
#' constraint whatever the slopes, and so does the intercept of an
#' intercept without patients that holds exactly one kept constraint. Such
#' constraints carry nothing about the slopes and are removed, repeatedly,
#' until none is left: this is leaf removal on the graph of intercepts,
#' cut points and constraints, so the result does not depend on the order.
#' The ordering of the cut points is an inequality and restricts no
#' direction locally.
#' @param units `.ordered_units()`.
#' @param set_of_mu `.ordered_set_of_mu()`.
#' @param mu_ipd The intercept of every patient.
#' @return The logical matrix `K` of the units with the absorbed
#'   constraints set to `FALSE`, with the attribute `by_cut` marking those a
#'   cut point absorbed (rule 1).
#' @noRd
.ordered_peel <- function(units, set_of_mu, mu_ipd) {
  keep <- units$K
  by_cut <- keep & FALSE
  attr(keep, "by_cut") <- by_cut
  if (!nrow(keep)) return(keep)
  set_u <- set_of_mu[units$mu]
  pinned <- unique(set_of_mu[unique(mu_ipd)])
  repeat {
    changed <- FALSE
    for (t in setdiff(unique(set_u), pinned)) {
      for (k in seq_len(ncol(keep))[-1L]) {
        who <- which(set_u == t & keep[, k])
        if (length(who) == 1L) {
          keep[who, k] <- FALSE
          by_cut[who, k] <- TRUE
          changed <- TRUE
        }
      }
    }
    for (a in setdiff(unique(units$mu), mu_ipd)) {
      rows <- units$mu == a
      if (sum(keep[rows, ]) == 1L) {
        keep[rows, ] <- FALSE
        changed <- TRUE
      }
    }
    if (!changed) break
  }
  attr(keep, "by_cut") <- by_cut
  keep
}

#' Rows of a linear system in the intercepts, free cut points and slopes
#'
#' One row per reported boundary: `e(mu_a) - e(c_k^(t))` (no cut point
#' column for `k = 1`, whose cut point is 0) and the profile spread into
#' the slope columns of the row's group.
#' @param mu,set,k The intercept, cut point set and boundary of each row.
#' @param x Profiles, one row per row, already divided by the covariate
#'   scales.
#' @return A list of the nuisance matrix `N` and the slope matrix `S`.
#' @noRd
.ordered_system <- function(mu, set, k, x, layout, n_set, n_cat) {
  n_free <- n_cat - 2L
  n <- length(mu)
  N <- matrix(0, n, layout$n_mu + n_set * n_free)
  N[cbind(seq_len(n), mu)] <- 1
  free <- k >= 2L
  if (any(free)) {
    N[cbind(which(free), layout$n_mu + (set[free] - 1L) * n_free +
              k[free] - 1L)] <- -1
  }
  map <- layout$slope_map
  S <- matrix(0, n, layout$n_slope_par)
  group <- layout$slope_of_mu[mu]
  for (j in seq_len(ncol(x))) {
    S[cbind(seq_len(n), map[group, j])] <- x[, j]
  }
  list(N = N, S = S)
}

#' Stack row blocks of `.ordered_system()`
#' @noRd
.ordered_stack <- function(blocks) {
  list(N = do.call(rbind, lapply(blocks, `[[`, "N")),
       S = do.call(rbind, lapply(blocks, `[[`, "S")))
}

#' Which slope parameters a linear system identifies
#'
#' A parameter is identified when deleting its column lowers the rank of
#' `[N, S]`. The intercepts are eliminated exactly first: the rows of an
#' intercept have its first row subtracted (`.center_on_first()`), and that
#' first row, the only one left on the intercept's column, is dropped with
#' the column, which lowers the rank of the system and of every system
#' without a slope column by one alike. The cut point columns left hold
#' small integers, and the slope columns keep the covariate scales. The
#' rank of `S` less its projection on those columns is numerical, with the
#' tolerance the other identification designs use (`max(dim) * eps *` the
#' largest singular value), and a slope it calls identified must also
#' clear the rounding bound of `.column_separated()`.
#' @return A function of a parameter number: `TRUE` when identified,
#'   `FALSE` when not, `NA` when the rank calls it identified but only at
#'   the scale of rounding.
#' @noRd
.ordered_identifies <- function(system) {
  N <- system$N
  S <- system$S
  keep <- rep(TRUE, nrow(N))
  drop_col <- rep(FALSE, ncol(N))
  for (a in seq_len(ncol(N))) {
    on_a <- which(N[, a] != 0)
    if (!length(on_a) || any(N[on_a, a] != 1)) next
    N[on_a, ] <- .center_on_first(N[on_a, , drop = FALSE])
    S[on_a, ] <- .center_on_first(S[on_a, , drop = FALSE])
    keep[[on_a[[1L]]]] <- FALSE
    drop_col[[a]] <- TRUE
  }
  N <- N[keep, !drop_col, drop = FALSE]
  S <- S[keep, , drop = FALSE]
  R <- if (nrow(N) && ncol(N)) qr.resid(qr(N), S) else S
  tol <- max(dim(R)) * .Machine$double.eps *
    max(c(.design_singular_values(R), 0))
  full <- .design_rank(R, tol)
  function(p) {
    if (full - .design_rank(R[, -p, drop = FALSE], tol) != 1L) return(FALSE)
    if (.column_separated(cbind(N, S), ncol(N) + p)) TRUE else NA
  }
}

#' The patients' rows of an ordered system
#'
#' A patient reports every boundary, so its rows span its row at the first
#' boundary and the differences `e(c_k^(t))` of its set's cut points. One
#' row per patient and one row per free cut point of every set that holds
#' patients give the same span.
#' @noRd
.ordered_patient_block <- function(x_ipd, layout, set_of_mu, n_set, n_cat) {
  mu <- layout$mu_ipd
  out <- list(.ordered_system(mu, set_of_mu[mu], rep(1L, length(mu)), x_ipd,
                              layout, n_set, n_cat))
  if (n_cat < 3L) return(out)
  for (t in unique(set_of_mu[unique(mu)])) {
    k <- seq.int(2L, n_cat - 1L)
    blk <- .ordered_system(rep(1L, length(k)), rep(t, length(k)), k,
                           matrix(0, length(k), ncol(x_ipd)), layout, n_set,
                           n_cat)
    blk$N[, seq_len(layout$n_mu)] <- 0
    out[[length(out) + 1L]] <- blk
  }
  out
}

#' The slope rule of ordered data of three or more categories
#'
#' @param data Ordered data of the second shape.
#' @param layout Its layout, with `cutpoints`.
#' @param profiles The profile of each aggregate row as the identification
#'   design reads it (`.identification_design()`), `declared` its declared
#'   means and `realized` the means of its points (`NULL` without points).
#' @param scale_sd The scale of each covariate.
#' @return `NULL` for data that are not ordered or have two categories;
#'   else a list of functions of a slope parameter number: `l0`,
#'   `l0_declared` and `l0_realized` (the first order system identifies it,
#'   on each profile; `l0_realized` is `NULL` without points), `aliased`
#'   (the system at the points leaves it free), `informed` (a patient or a
#'   kept aggregate constraint uses it), `shapes` (the aggregate rows that
#'   may inform it through category shape) and `mirror` (the mirror
#'   certificate holds), `count` (the constraint count of
#'   `.ordered_count_test()`) and `mean_role` (`.ordered_mean_role()`); and
#'   `units`, `kept`.
#' @noRd
.ordered_slope_rule <- function(data, layout, profiles, declared, realized,
                                scale_sd) {
  n_cat <- length(data$categories)
  if (!identical(data$family, "ordered") || n_cat < 3L) return(NULL)
  covs <- data$covariates
  scale <- function(x) {
    x <- matrix(as.numeric(x), ncol = length(covs))
    sweep(x, 2L, scale_sd, "/")
  }
  set_of_mu <- .ordered_set_of_mu(layout)
  n_set <- max(set_of_mu)
  x_ipd <- scale(as.matrix(data$ipd$data[, covs, drop = FALSE]))
  patients <- .ordered_patient_block(x_ipd, layout, set_of_mu, n_set, n_cat)
  b <- .ordered_row_boundaries(data)
  mu_agd <- layout$mu_agd
  # First order at zero slopes: every reported boundary of every row at the
  # row's profile.
  first_order <- function(prof) {
    if (is.null(prof)) return(NULL)
    at <- which(b, arr.ind = TRUE)
    rows <- at[, 1L]
    blk <- .ordered_system(mu_agd[rows], set_of_mu[mu_agd[rows]], at[, 2L],
                           scale(prof)[rows, , drop = FALSE], layout, n_set,
                           n_cat)
    identifies <- .ordered_identifies(.ordered_stack(c(patients, list(blk))))
    function(p) isTRUE(identifies(p))
  }
  units <- .ordered_units(data, layout)
  kept <- .ordered_peel(units, set_of_mu, layout$mu_ipd)
  aliased <- .ordered_alias_system(data, layout, units, kept, x_ipd,
                                   patients, set_of_mu, n_set, n_cat,
                                   declared, scale_sd)
  map <- layout$slope_map
  groups_of <- function(p) which(apply(map == p, 1L, any))
  cov_of <- function(p) which(apply(map == p, 2L, any))
  shapes <- function(p) {
    u <- which(layout$slope_of_mu[units$mu] %in% groups_of(p) &
                 rowSums(kept) >= 2L & units$varies[, cov_of(p)])
    which(units$unit %in% u)
  }
  informed <- function(p) {
    g <- groups_of(p)
    any(layout$slope_of_mu[layout$mu_ipd] %in% g) ||
      any(rowSums(kept)[layout$slope_of_mu[units$mu] %in% g] > 0L)
  }
  pinned <- unique(set_of_mu[unique(layout$mu_ipd)])
  prof <- scale(if (is.null(profiles)) declared else profiles)
  list(l0 = first_order(profiles), l0_declared = first_order(declared),
       count = .ordered_count_test(layout, units, kept, set_of_mu, pinned),
       mean_role = .ordered_mean_role(layout, b, prof, set_of_mu, pinned,
                                      n_set, n_cat),
       l0_realized = first_order(realized), aliased = aliased,
       informed = informed, shapes = shapes,
       mirror = .ordered_mirror_test(data, layout, units, kept, shapes),
       units = units, kept = kept)
}

#' The alias test of ordered data at the points
#'
#' The kept constraints of a unit at each of its points: a direction of the
#' intercepts, cut points and slopes that leaves `eta - c_k` unchanged at
#' every patient, and at every point of every kept unit for each of its
#' kept boundaries, leaves every reported probability unchanged, and the
#' peeled constraints are solved again by their own nuisance parameters. A
#' unit's rows span its row at its lowest kept boundary at each point and
#' the differences of its kept cut points. Before [add_integration()] a
#' unit's points are its mean and its mean moved by one scale unit in each
#' covariate its declared distribution lets vary, which span the same
#' affine set as the points will.
#' @return A function of a parameter number, `TRUE` when the parameter is
#'   aliased.
#' @noRd
.ordered_alias_system <- function(data, layout, units, kept, x_ipd, patients,
                                  set_of_mu, n_set, n_cat, declared,
                                  scale_sd) {
  x_int <- data$integration_points
  counts <- if (units$points) .grid_counts(data, x_int)
  covs <- data$covariates
  blocks <- patients
  for (u in which(rowSums(kept) > 0L)) {
    r <- units$first[[u]]
    pts <- if (units$points) {
      x <- matrix(x_int[r, , ], dim(x_int)[[2L]], length(covs))
      w <- if (is.null(counts) || is.na(counts[r, 1L])) {
        rep(1, nrow(x))
      } else {
        counts[r, ]
      }
      x[w > 0, , drop = FALSE]
    } else {
      m <- as.numeric(declared[r, ])
      moved <- lapply(which(units$varies[u, ]), function(j) {
        m + scale_sd[[j]] * (seq_along(m) == j)
      })
      do.call(rbind, c(list(m), moved))
    }
    pts <- sweep(matrix(as.numeric(pts), ncol = length(covs)), 2L, scale_sd,
                 "/")
    k <- which(kept[u, ])
    a <- units$mu[[u]]
    blocks[[length(blocks) + 1L]] <- .ordered_system(
      rep(a, nrow(pts)), rep(set_of_mu[[a]], nrow(pts)),
      rep(k[[1L]], nrow(pts)), pts, layout, n_set, n_cat
    )
    if (length(k) > 1L) {
      diff <- .ordered_system(rep(a, length(k) - 1L),
                              rep(set_of_mu[[a]], length(k) - 1L), k[-1L],
                              matrix(0, length(k) - 1L, length(covs)), layout,
                              n_set, n_cat)
      low <- .ordered_system(a, set_of_mu[[a]], k[[1L]],
                             matrix(0, 1L, length(covs)), layout, n_set,
                             n_cat)
      diff$N <- sweep(diff$N, 2L, low$N[1L, ], "-")
      blocks[[length(blocks) + 1L]] <- diff
    }
  }
  identifies <- .ordered_identifies(.ordered_stack(blocks))
  function(p) isFALSE(identifies(p))
}

#' Quantile functions whose distributions are symmetric about their mean
#' @noRd
.ordered_symmetric_margins <- c("qnorm", "qlogis", "qunif")

#' The mirror certificate of ordered data
#'
#' A slope parameter `p` of one slope group `g` has an exact mirror when:
#' no intercept of `g` holds patients; every covariate that varies over a
#' kept unit of `g` has a slope that `g` alone uses (the flipped set `F`);
#' each such unit's declared distribution is symmetric about its mean in
#' every covariate that varies over it (a margin whose quantile function is
#' in `.ordered_symmetric_margins`, or a binary covariate of declared mean
#' 1/2), which with the Gaussian copula of [add_integration()] makes the
#' joint law centrally symmetric about its center (the margins' medians,
#' read from the declared law); the kept units of each intercept of `g`
#' share one center in the covariates of `F`; some unit of `g`
#' informs `p` through category shape (`shapes`); and some population of
#' the layout has another mean of a flipped covariate. Then
#' `beta_F -> -beta_F`, `mu_a -> mu_a + 2 m_a' beta_F` leaves the law of
#' the linear predictor over every kept unit unchanged, the peeled
#' constraints are solved again, and no other row uses `beta_F`; the mean
#' prediction in a population of another mean moves at first order in
#' `beta_F`. No constraint of the group may have been absorbed by a cut
#' point: after the finite reflection the cut point that would solve it
#' again can break the ordering. The certificate is sufficient, not
#' necessary: a slope it does not certify may still have a mirror. It
#' reads the declared distributions, since a finite grid's asymmetry is
#' not evidence for a sign, and records whether the stored points are
#' symmetric too, up to their rounding (`.ordered_grid_reflects()`; the
#' scope: the declared law, or the declared law and the grid on which the
#' fit's likelihood is computed).
#' @return A function of a parameter number: `FALSE`, or a list with
#'   `scope`.
#' @noRd
.ordered_mirror_test <- function(data, layout, units, kept, shapes) {
  # Without add_integration() there is no declared distribution
  # (`integration_specs`), so nothing is certified.
  specs <- data$integration_specs
  if (is.null(specs) || length(dim(data$integration_points)) != 3L) {
    return(function(p) FALSE)
  }
  covs <- data$covariates
  agd <- data$agd$data
  map <- layout$slope_map
  declared <- .agd_declared_means(data, covs)
  x_int <- data$integration_points
  # The center of each unit's declared law: the median of a symmetric
  # margin (its center of symmetry, read from the law itself rather than
  # from the mean column), 1/2 for a binary covariate of mean 1/2, and the
  # value of a covariate that does not vary over the unit's points; `NA`
  # where the law is not certified symmetric.
  centers_of <- t(vapply(seq_along(units$mu), function(u) {
    r <- units$first[[u]]
    ds <- specs$studies[[as.character(agd[[".study"]][[r]])]]$ds
    vapply(seq_along(covs), function(j) {
      if (!units$varies[u, j]) return(as.numeric(x_int[r, 1L, j]))
      d <- ds[[covs[[j]]]]
      if (is.null(d)) return(NA_real_)
      if (identical(data$agd$cov_info[[covs[[j]]]][["type"]], "binary")) {
        ok <- identical(d$qfun_name, "qbern") &&
          identical(as.numeric(declared[r, j]), 0.5)
        return(if (ok) 0.5 else NA_real_)
      }
      if (!d$qfun_name %in% .ordered_symmetric_margins) return(NA_real_)
      center <- tryCatch(eval_distr(d, 0.5, as.list(agd[r, , drop = FALSE])),
                         error = function(e) NA_real_)
      if (length(center) == 1L && is.finite(center)) center else NA_real_
    }, numeric(1))
  }, numeric(length(covs))))
  centers_of <- matrix(centers_of, length(units$mu), length(covs))
  symmetric <- !is.na(rowSums(centers_of))
  x_ipd <- as.matrix(data$ipd$data[, covs, drop = FALSE])
  study_ipd <- as.character(data$ipd$data[[".study"]])
  pop_means <- rbind(
    do.call(rbind, lapply(split(seq_len(nrow(x_ipd)), study_ipd),
                          function(i) colMeans(x_ipd[i, , drop = FALSE]))),
    declared
  )
  function(p) {
    g <- which(apply(map == p, 1L, any))
    if (length(g) != 1L || !length(shapes(p))) return(FALSE)
    mus <- which(layout$slope_of_mu == g)
    if (any(mus %in% layout$mu_ipd)) return(FALSE)
    own <- vapply(seq_len(ncol(map)), function(j) {
      sum(map[, j] == map[g, j]) == 1L
    }, logical(1))
    # A constraint a cut point absorbed is solved again after a small
    # move, but after the finite reflection the cut point it needs can
    # break the ordering of the cut points, so such groups get no
    # certificate; an intercept that absorbed one constraint solves it
    # again whatever the slopes.
    if (any(attr(kept, "by_cut")[units$mu %in% mus, ])) return(FALSE)
    u_g <- which(units$mu %in% mus & rowSums(kept) > 0L)
    if (any(units$varies[u_g, !own, drop = FALSE]) || !all(symmetric[u_g])) {
      return(FALSE)
    }
    flipped <- which(own & apply(units$varies[u_g, , drop = FALSE], 2L, any))
    centers <- NULL
    for (a in unique(units$mu[u_g])) {
      m <- unique(centers_of[u_g[units$mu[u_g] == a], own, drop = FALSE])
      if (nrow(m) != 1L) return(FALSE)
      centers <- rbind(centers, centers_of[u_g[units$mu[u_g] == a][[1L]], ])
    }
    moves <- any(vapply(seq_len(nrow(centers)), function(i) {
      any(sweep(pop_means[, flipped, drop = FALSE], 2L,
                centers[i, flipped]) != 0)
    }, logical(1)))
    if (!moves) return(FALSE)
    # The fitted grid is symmetric too when reflecting every kept unit's
    # points about its center gives the same multiset of points (every
    # point weighs the same).
    grid <- all(vapply(u_g, function(u) {
      r <- units$first[[u]]
      x <- matrix(x_int[r, , ], dim(x_int)[[2L]], length(covs))
      .ordered_grid_reflects(x, flipped, centers_of[u, ])
    }, logical(1)))
    list(scope = if (grid) "declared law and grid" else "declared law")
  }
}

#' Is a grid of equally weighted points symmetric under a reflection?
#'
#' Reflects columns `flipped` of the points `x` about `center` and asks
#' whether the reflected points are the stored ones, as a multiset. The
#' stored points carry the rounding of their computation: a symmetric
#' quantile read at `p` and at `1 - p` (`1 - p` itself rounded) differs from
#' the reflection of the other by a few units in the last place of the
#' point divided by the density there, and `2 * center - x` rounds once
#' more; which of these bits agree depends on the platform's arithmetic. So
#' two points are matched when they agree within `sqrt(eps)` times the
#' column's magnitude (its largest absolute point or center): far above
#' that rounding for any grid the integration builds, and far below the
#' spacing between distinct points of such a grid, of order the column's
#' spread over the number of points, which a grid that is not symmetric
#' misses by.
#' @param x A points by covariates matrix.
#' @param flipped The reflected columns.
#' @param center The center, one value per column.
#' @return `TRUE` or `FALSE`.
#' @noRd
.ordered_grid_reflects <- function(x, flipped, center) {
  y <- x
  y[, flipped] <- sweep(-x[, flipped, drop = FALSE], 2L,
                        2 * center[flipped], "+")
  size <- pmax(apply(abs(x), 2L, max), abs(center))
  tol <- sqrt(.Machine$double.eps) * pmax(size, .Machine$double.xmin)
  near <- function(a, b) {
    # `near[i, k]`: point `i` of `a` matches point `k` of `b`.
    out <- matrix(TRUE, nrow(a), nrow(b))
    for (j in seq_len(ncol(a))) {
      out <- out & abs(outer(a[, j], b[, j], "-")) <= tol[[j]]
    }
    out
  }
  # Same multiset: every reflected point has as many stored points as
  # reflected ones within the tolerance (points closer than it count as one
  # point with their multiplicity).
  identical(rowSums(near(y, x)), rowSums(near(y, y))) &&
    identical(rowSums(near(x, y)), rowSums(near(x, x)))
}

#' Is the mirror override set?
#' @noRd
.ordered_mirror_override <- function() {
  identical(getOption("mlumr.mirror_slopes"), "fit")
}

#' The verdict of the ordered slope rule on one parameter
#'
#' @param ord `.ordered_slope_rule()`.
#' @param p The parameter.
#' @param slope The slope as words ("the `x` slope for group B").
#' @param from What absorbs the means ("its intercepts").
#' @return A list: `identified` (`TRUE`, `FALSE` or `NA`), `reason` (`NA`
#'   when identified) and, for a mirror finding, `mirror = TRUE`, or `NULL` when the first order system leaves
#'   the slope free and no rule of this function applies, which the caller
#'   reads as not established for the row distributions.
#' @noRd
.ordered_verdict <- function(ord, p, slope, from) {
  if (ord$l0(p)) return(NULL)
  if (ord$aliased(p)) {
    reason <- if (!ord$informed(p)) {
      paste("its rows give no constraint beyond what the intercepts and",
            "the cut points only they inform absorb: each intercept",
            "without patients holds rows that report one boundary on one",
            "covariate distribution, or boundaries whose cut points no",
            "other row or patient reports")
    } else {
      paste("over the patients and the integration points of its rows the",
            "covariate is a combination of the intercepts, the cut points",
            "and the other covariates, so the slope is aliased whatever",
            "boundaries the rows report")
    }
    return(list(identified = FALSE, reason = reason))
  }
  mirror <- ord$mirror(p)
  if (!isFALSE(mirror)) {
    scope <- if (identical(mirror$scope, "declared law")) {
      paste("in the declared law; the integration points are not exactly",
            "symmetric, so on them the two fit nearly, not exactly, alike")
    } else {
      "in the declared law and on the integration points"
    }
    return(list(identified = FALSE, mirror = TRUE, reason = paste0(
      "its rows inform it only through the shape of their category counts, ",
      "and the declared distributions of the covariates that vary within ",
      "them are symmetric about the rows' centers, so these slopes and ",
      "their mirror image, with the intercepts moved, give the same ",
      "likelihood (", scope, ") and transport to other populations ",
      "differently; mlumr() fits it as a sensitivity analysis when ",
      "options(mlumr.mirror_slopes = \"fit\") is set"
    )))
  }
  if (!length(ord$shapes(p))) return(NULL)
  reason <- sprintf(paste(
    "The aggregate means cannot separate %s from %s. Rows that report two",
    "or more boundaries on one covariate distribution may still inform it",
    "through the shape of their category counts, which depends on the",
    "spread of the linear predictor over their integration points. That",
    "information vanishes as the slope goes to 0; with normal covariates it",
    "reads only the variance of the linear predictor, and with covariates",
    "symmetric about their means it does not tell the slope's sign. Check",
    "how the slope and the transported treatment effect change under other",
    "priors or a shared slope."
  ), slope, from)
  list(identified = NA, reason = reason)
}

#' The cut points of ordered data and the studies that report them
#'
#' Reads the graph of `.ordered_identification()`: a patient reports every
#' boundary and an aggregate row the boundaries between its groups.
#' @param layout A layout with `cutpoints`.
#' @return A list: `table`, one row per cut point set and boundary (`set`,
#'   `cut`, `between` (the two categories), `studies` (those that report the
#'   boundary in the set), `pinned` (the first boundary, whose cut point is
#'   0) and `identified`); and `message`, the refusal [mlumr()] gives, or
#'   `NULL`.
#' @noRd
.ordered_boundary_table <- function(data, layout) {
  cats <- data$categories
  n_cat <- length(cats)
  graph <- .ordered_layout_graph(data, layout, layout$cutpoints)
  set_of_mu <- .ordered_set_of_mu(layout)
  per_trt <- identical(layout$cutpoints, "treatment")
  set_names <- if (per_trt) data$treatments$treatment else "shared"
  b <- .ordered_row_boundaries(data)
  study_ipd <- as.character(data$ipd$data[[".study"]])
  study_agd <- as.character(data$agd$data[[".study"]])
  n_int <- nrow(layout$mu)
  rows <- lapply(seq_along(set_names), function(t) {
    in_ipd <- set_of_mu[layout$mu_ipd] == t
    in_agd <- set_of_mu[layout$mu_agd] == t
    data.frame(
      set = set_names[[t]],
      cut = seq_len(n_cat - 1L),
      between = sprintf("%s | %s", cats[-n_cat], cats[-1L]),
      studies = vapply(seq_len(n_cat - 1L), function(k) {
        s <- unique(c(study_ipd[in_ipd], study_agd[in_agd & b[, k]]))
        if (length(s)) paste(s, collapse = ", ") else ""
      }, character(1)),
      pinned = seq_len(n_cat - 1L) == 1L,
      identified = c(TRUE, if (n_cat > 2L) {
        graph$id$determined[n_int + (t - 1L) * (n_cat - 2L) +
                              seq_len(n_cat - 2L)]
      }),
      stringsAsFactors = FALSE
    )
  })
  table <- do.call(rbind, rows)
  rownames(table) <- NULL
  list(table = table, message = graph$message)
}

#' Fewer kept constraints than unknowns in a slope group without patients
#'
#' The kept constraints of the units of slope group `g` (after
#' `.ordered_peel()`) are `E` numbers. Holding every other parameter fixed,
#' they depend on the slopes `g` alone uses whose covariates vary over its
#' kept units (`s` of them) and on the nuisance only `g`'s rows reach: its
#' intercepts and the free cut points of sets without patients that no
#' other row reports. That nuisance enters the constraints through an
#' incidence matrix with positive multipliers, so its Jacobian has the
#' rank `q` of the incidence, and the slope directions the constraints can
#' inform after the nuisance moves are at most `E - q`. When
#' `n = s + q > E`, the information is short by at least `n - E` slope
#' directions at every parameter value, and the slopes cannot be
#' determined together on any open set. At a singular point they can
#' still be unique, so the statement is about the information and the
#' set, not about a value or about which slope. A shared cut point,
#' dispersion or slope is not subtracted.
#' @return A function of a parameter number: `NULL`, or a list of `E` and
#'   `n` when `p` belongs to one group without patients and `E < n`.
#' @noRd
.ordered_count_test <- function(layout, units, kept, set_of_mu, pinned) {
  map <- layout$slope_map
  n_cat1 <- ncol(kept)
  function(p) {
    g <- which(apply(map == p, 1L, any))
    if (length(g) != 1L) return(NULL)
    mus <- which(layout$slope_of_mu == g)
    if (any(mus %in% layout$mu_ipd)) return(NULL)
    u_g <- which(units$mu %in% mus & rowSums(kept) > 0L)
    if (!length(u_g)) return(NULL)
    e <- sum(kept[u_g, ])
    own <- vapply(seq_len(ncol(map)), function(j) {
      sum(map[, j] == map[g, j]) == 1L
    }, logical(1))
    slopes <- sum(own & apply(units$varies[u_g, , drop = FALSE], 2L, any))
    set_u <- set_of_mu[units$mu]
    # The nuisance the rows alone reach: the group's intercepts and the
    # free cut points that no row outside the group and no patient
    # reports. Their incidence in the kept constraints, by its rank, is
    # what the constraints can spend on them.
    nuis <- unique(units$mu[u_g])
    private <- list()
    for (t in setdiff(unique(set_u[u_g]), pinned)) {
      others <- setdiff(which(set_u == t & rowSums(kept) > 0L), u_g)
      for (k in seq_len(n_cat1)[-1L]) {
        if (any(kept[u_g[set_u[u_g] == t], k]) && !any(kept[others, k])) {
          private[[length(private) + 1L]] <- c(t, k)
        }
      }
    }
    at <- which(kept[u_g, , drop = FALSE], arr.ind = TRUE)
    inc <- matrix(0, nrow(at), length(nuis) + length(private))
    inc[cbind(seq_len(nrow(at)), match(units$mu[u_g[at[, 1L]]], nuis))] <- 1
    for (i in seq_along(private)) {
      hit <- set_u[u_g[at[, 1L]]] == private[[i]][[1L]] &
        at[, 2L] == private[[i]][[2L]]
      inc[hit, length(nuis) + i] <- -1
    }
    q <- qr(inc)$rank
    n <- slopes + q
    if (e < n) list(e = e, n = n) else NULL
  }
}

#' The role of an arm's row means under cut points of a set without patients
#'
#' For an arm whose cut point set holds no patients, a row's constraint at a
#' boundary whose cut point no other row reports is absorbed by that cut
#' point, so centering the row means would list the arm as informing a
#' slope it does not. The arm informs slope `p` within the study when the
#' slope column of its rows, one row per reported boundary, is not in the
#' span of their intercept and free cut point columns (some combination of
#' the arm's rows cancels the intercept and the cut points and keeps the
#' slope); between studies when that holds for the rows of its intercept
#' and the arm's rows enter such a combination (their nuisance rows are not
#' independent of the other rows'). Arms of sets with patients keep the
#' centered roles, which are exact there: the patients pin the cut points.
#' @param b `.ordered_row_boundaries()`.
#' @param prof The rows' profiles, divided by the covariate scales.
#' @return A function of a parameter number and an arm code: `NA` to keep
#'   the centered role, else `"within-study"`, `"between-study"` or `NULL`.
#' @noRd
.ordered_mean_role <- function(layout, b, prof, set_of_mu, pinned, n_set,
                               n_cat) {
  mu_agd <- layout$mu_agd
  system_of <- function(rows) {
    at <- which(b[rows, , drop = FALSE], arr.ind = TRUE)
    r <- rows[at[, 1L]]
    .ordered_system(mu_agd[r], set_of_mu[mu_agd[r]], at[, 2L],
                    prof[r, , drop = FALSE], layout, n_set, n_cat)
  }
  rank_of <- function(m) if (length(m)) qr(m)$rank else 0L
  informs <- function(sys, p) {
    res <- qr.resid(qr(sys$N), sys$S[, p])
    tol <- max(dim(sys$S)) * .Machine$double.eps *
      max(c(abs(sys$S[, p]), 0))
    any(abs(res) > tol)
  }
  function(p, arm) {
    rows <- which(layout$arm_agd == arm)
    if (!length(rows) || set_of_mu[[mu_agd[[rows[[1L]]]]]] %in% pinned) {
      return(NA)
    }
    if (informs(system_of(rows), p)) return("within-study")
    all_rows <- which(mu_agd == mu_agd[[rows[[1L]]]])
    whole <- system_of(all_rows)
    if (!informs(whole, p)) return(NULL)
    rest <- setdiff(all_rows, rows)
    n_arm <- sum(b[rows, ])
    rest_rank <- if (length(rest)) rank_of(system_of(rest)$N) else 0L
    if (rank_of(whole$N) < rest_rank + n_arm) "between-study" else NULL
  }
}
