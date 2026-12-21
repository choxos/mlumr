# Slopes with an exact mirror image, in every family. Let the rows of a slope
# group without patients have covariates `F` that vary within them, and let
# the law of `x_F` in every row of intercept `a` be symmetric about one
# center `m_a`, jointly in all of `F`, with every other covariate constant
# within the row. Then
#   beta_F -> -beta_F,   mu_a -> mu_a + 2 m_a' beta_F
# leaves the law of the linear predictor over every such row unchanged. An
# aggregate row of any family depends on the slopes only through that law
# (its mean outcome, its variance, its category probabilities, its curve at
# every time), so the likelihood is the same at both, whatever the link, the
# dispersion, the cut points or the baseline shape. A population whose mean
# of `x_F` is not `m_a` can have another mean outcome at the two.
#
# The finding is beside the per-slope verdicts and changes none: the slopes
# can be separated locally and still have a mirror image. The certificate is
# sufficient, not necessary.

#' Margins symmetric about their median, by the name of their quantile
#' function, with the function itself
#' @noRd
.symmetric_margins <- function() {
  list(qnorm = stats::qnorm, qlogis = stats::qlogis, qunif = stats::qunif)
}

#' The mirror images of a layout's slopes
#'
#' One slope group `g` is certified when:
#' * no intercept of `g` holds patients;
#' * every covariate that varies over a kept unit of `g` has a slope that
#'   `g` alone uses; all of them, the set `F`, are reflected together, since
#'   the Gaussian copula of [add_integration()] with symmetric margins is
#'   symmetric under reflecting every coordinate and not a part of them;
#' * the law of `F` in each kept unit is symmetric (`.unit_centers()`), a
#'   covariate constant over the unit being its own center;
#' * the kept units of each intercept share one center in `F`, exactly;
#' * no constraint of ordered rows was absorbed by a cut point, whose value
#'   after the finite reflection can break the ordering;
#' * no covariate of a shape regression varies over a kept unit, since the
#'   curve then depends on it outside the linear predictor.
#'
#' A unit alone in an intercept without patients, read through one number,
#' is set aside: the intercept solves its constraint again whatever the
#' slopes, since the mean outcome is continuous and increasing in it over
#' the whole range of the outcome. Under a log link the mean must also be
#' finite at the reflected slopes, which a symmetric law guarantees, so
#' there such a unit's law must be certified too. Under the identity link
#' of the normal family the rows read their means alone, where the slopes a
#' reflection moves are exactly aliased; nothing is reported.
#'
#' The declared law is the statement; `scope` adds the grid when the stored
#' points are symmetric too, up to the rounding of their computation
#' (`.grid_reflects()`). Without [add_integration()] there is no declared
#' law and nothing is certified.
#' @param data An `mlumr_data` object of the second shape.
#' @param layout Its layout.
#' @param link The link of the fit; `NULL` takes the family default.
#' @param aux_covariates The covariates of a shape regression.
#' @return A data frame, one row per group: `group`, `label`, `covariates`,
#'   `transformation` (`"reflection"`), `scope` (`"declared law"` or
#'   `"declared law and grid"`), `transport` (`"can change"` when a
#'   population of the layout has another mean of a reflected covariate,
#'   else `"not shown"`), `witness` (the first such population), `peeled`
#'   (an intercept of the group solves a constraint set aside), and the
#'   lists `parameters`, `centers` (a matrix, intercepts by covariates) and
#'   `rows`.
#' @noRd
.mirror_symmetries <- function(data, layout, link = NULL,
                               aux_covariates = character(0)) {
  empty <- data.frame(group = integer(0), label = character(0),
                      covariates = character(0), transformation = character(0),
                      scope = character(0), transport = character(0),
                      witness = character(0), peeled = logical(0),
                      stringsAsFactors = FALSE)
  empty$parameters <- empty$centers <- empty$rows <- list()
  family <- data$family %||% "binomial"
  x_int <- data$integration_points
  if (!length(layout$mu_agd) || length(dim(x_int)) != 3L) return(empty)
  if (family == "normal" &&
        identical(check_link(family, link)$link, "identity")) {
    return(empty)
  }
  covs <- data$covariates
  got <- .layout_units(data, layout)
  units <- got$units
  # A covariate also varies when its declared law lets it, though a coarse
  # grid holds one value of it: the statement is about that law.
  can <- .agd_row_spread(data, NULL)
  for (r in seq_along(units$unit)) {
    u <- units$unit[[r]]
    units$varies[u, ] <- units$varies[u, ] | can[r, ]
  }
  lik <- .agd_row_likelihood(data, layout$agd_likelihood)
  one_number <- lik %in% c("binomial", "poisson", "normal", "ordered")
  held <- if (got$ordered) {
    rowSums(got$kept) > 0L
  } else if (one_number) {
    units$mu %in% units$mu[duplicated(units$mu)] |
      units$first %in% .joint_rows(data$agd$data)
  } else {
    rep(TRUE, length(units$mu))
  }
  must_be_finite <- lik %in% c("poisson", "normal")
  centers <- .unit_centers(data, units)
  aux <- which(covs %in% aux_covariates)
  map <- layout$slope_map
  pops <- .symmetry_populations(data)
  one <- function(g) {
    mus <- which(layout$slope_of_mu == g)
    if (any(mus %in% layout$mu_ipd)) return(NULL)
    of_g <- units$mu %in% mus
    u_g <- which(of_g & held)
    if (!length(u_g)) return(NULL)
    if (got$ordered && any(attr(got$kept, "by_cut")[of_g, ])) return(NULL)
    own <- vapply(seq_len(ncol(map)), function(j) {
      sum(map[, j] == map[g, j]) == 1L
    }, logical(1))
    varies <- units$varies[u_g, , drop = FALSE]
    if (any(varies[, !own]) || any(varies[, aux])) return(NULL)
    f <- which(apply(varies, 2L, any))
    if (!length(f)) return(NULL)
    certified <- if (must_be_finite) which(of_g) else u_g
    if (anyNA(centers[certified, ][units$varies[certified, ]])) return(NULL)
    at <- split(u_g, units$mu[u_g])
    m <- lapply(at, function(u) unique(centers[u, f, drop = FALSE]))
    if (any(vapply(m, nrow, integer(1)) != 1L)) return(NULL)
    m <- do.call(rbind, m)
    dimnames(m) <- list(names(at), covs[f])
    moved <- apply(pops[, f, drop = FALSE], 1L, function(p) {
      any(t(m) != p)
    })
    grid <- all(vapply(u_g, function(u) {
      .unit_grid_reflects(data, units$first[[u]], f, centers[u, ])
    }, logical(1)))
    out <- data.frame(
      group = g, label = rownames(map)[[g]],
      covariates = paste(covs[f], collapse = ", "),
      transformation = "reflection",
      scope = if (grid) "declared law and grid" else "declared law",
      transport = if (any(moved)) "can change" else "not shown",
      witness = if (any(moved)) rownames(pops)[[which(moved)[[1L]]]] else
        NA_character_,
      peeled = any(units$K[of_g, ] & !(got$kept & held)[of_g, ]),
      stringsAsFactors = FALSE
    )
    out$parameters <- list(unname(map[g, f]))
    out$centers <- list(m)
    out$rows <- list(which(units$unit %in% u_g))
    out
  }
  out <- do.call(rbind, Filter(Negate(is.null),
                               lapply(seq_len(nrow(map)), one)))
  if (is.null(out)) return(empty)
  rownames(out) <- NULL
  out
}

#' The center of each unit's law in each covariate
#'
#' The median of a symmetric margin (`.symmetric_margins()`, read from the
#' law itself rather than from the mean column), 1/2 for a Bernoulli margin
#' of probability 1/2, and the value of a covariate that does not vary over
#' the unit's points. A row given as strata has its strata for a law
#' (`.strata_centers()`). `NA` where the law is not certified symmetric:
#' another margin, an indicator of a categorical group, a row of a subgroup
#' table (its law is the arm's given a condition), a joint arm, and a unit
#' whose rows are declared about different centers and share points only
#' because integration merged them.
#' @return A matrix, units by covariates.
#' @noRd
.unit_centers <- function(data, units) {
  covs <- data$covariates
  agd <- data$agd$data
  specs <- data$integration_specs$studies
  x_int <- data$integration_points
  given <- .strata_rows_of(data)
  no_law <- c(.joint_rows(agd), .subgroup_rows(agd))
  margin <- function(d, row) {
    if (is.null(d)) return(NA_real_)
    symmetric <- .symmetric_margins()[[d$qfun_name]]
    center <- tryCatch(
      if (!is.null(symmetric) && identical(d$qfun, symmetric)) {
        eval_distr(d, 0.5, row)
      } else if (identical(d$qfun_name, "qbern")) {
        eval_distr_arg(d$args$prob, row, d$envir)
      },
      error = function(e) NULL
    )
    if (length(center) != 1L || !is.finite(center)) return(NA_real_)
    if (is.null(symmetric) && center != 0.5) return(NA_real_)
    as.numeric(center)
  }
  of_row <- function(r, varies) {
    out <- rep(NA_real_, length(covs))
    out[!varies] <- x_int[r, 1L, !varies]
    if (r %in% no_law) return(out)
    if (r %in% given) {
      out[varies] <- .strata_centers(
        matrix(x_int[r, , varies], dim(x_int)[[2L]]),
        data$integration_counts[r, ]
      )
      return(out)
    }
    ds <- specs[[as.character(agd[[".study"]][[r]])]]$ds
    row <- as.list(agd[r, , drop = FALSE])
    out[varies] <- vapply(covs[varies], function(cv) margin(ds[[cv]], row),
                          numeric(1))
    out
  }
  out <- matrix(NA_real_, length(units$first), length(covs))
  for (u in seq_along(units$first)) {
    m <- unique(do.call(rbind, lapply(which(units$unit == u), of_row,
                                      varies = units$varies[u, ])))
    if (nrow(m) == 1L) out[u, ] <- m
  }
  out
}

#' The center of a row's strata, when the strata are symmetric about one
#'
#' The reflection reverses the lexicographic order of the profiles, so the
#' strata are symmetric when the first and last profile, the second and the
#' second last, and so on have one sum and one count each. Exact on the
#' stored values.
#' @param x Profiles in the covariates that vary, one row each.
#' @param n Their counts (0 on padding).
#' @return The center, or `NA`s.
#' @noRd
.strata_centers <- function(x, n) {
  none <- rep(NA_real_, ncol(x))
  id <- do.call(paste, c(lapply(seq_len(ncol(x)), function(j) {
    sprintf("%.17g", x[, j] + 0)
  }), sep = "\r"))
  n <- as.numeric(rowsum(n, id, reorder = FALSE))
  x <- x[!duplicated(id), , drop = FALSE][n > 0, , drop = FALSE]
  n <- n[n > 0]
  o <- do.call(order, as.data.frame(x))
  x <- x[o, , drop = FALSE]
  n <- n[o]
  back <- rev(seq_along(n))
  twice <- x[1L, ] + x[length(n), ]
  if (any(n != n[back])) return(none)
  for (i in seq_along(n)) {
    for (j in seq_len(ncol(x))) {
      if (!isTRUE(.exact_sum_is_zero(c(x[i, j], x[back[[i]], j],
                                       -twice[[j]])))) {
        return(none)
      }
    }
  }
  twice / 2
}

#' The mean covariates of every study population of the data
#' @return A matrix, one named row per study.
#' @noRd
.symmetry_populations <- function(data) {
  covs <- data$covariates
  agd <- .agd_declared_means(data, covs)
  rownames(agd) <- as.character(data$agd$data[[".study"]])
  if (is.null(data$ipd)) return(agd)
  x <- as.matrix(data$ipd$data[, covs, drop = FALSE])
  study <- as.character(data$ipd$data[[".study"]])
  ipd <- do.call(rbind, lapply(split(seq_len(nrow(x)), study), function(i) {
    colMeans(x[i, , drop = FALSE])
  }))
  rbind(ipd, agd)
}

#' Are the stored points of an aggregate row symmetric too?
#' @param r The row; `flipped`, `center` as `.grid_reflects()`.
#' @noRd
.unit_grid_reflects <- function(data, r, flipped, center) {
  # The strata are the row's law, certified symmetric exactly.
  if (r %in% .strata_rows_of(data)) return(TRUE)
  x_int <- data$integration_points
  .grid_reflects(matrix(x_int[r, , ], dim(x_int)[[2L]], dim(x_int)[[3L]]),
                 flipped, center)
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
#' column's spread (its largest distance from the center) plus a few units
#' in the last place of its magnitude: above that rounding for any grid the
#' integration builds, wherever the covariate is located, and far below the
#' spacing between distinct points of such a grid, of order the column's
#' spread over the number of points, which a grid that is not symmetric
#' misses by. The answer words the scope of a finding; no verdict rests on
#' it.
#' @param x A points by covariates matrix.
#' @param flipped The reflected columns.
#' @param center The center, one value per column.
#' @return `TRUE` or `FALSE`.
#' @noRd
.grid_reflects <- function(x, flipped, center) {
  y <- x
  y[, flipped] <- sweep(-x[, flipped, drop = FALSE], 2L,
                        2 * center[flipped], "+")
  size <- pmax(apply(abs(x), 2L, max), abs(center), .Machine$double.xmin)
  spread <- apply(abs(sweep(x, 2L, center)), 2L, max)
  tol <- sqrt(.Machine$double.eps) * spread + 8 * .Machine$double.eps * size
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

#' The mirror images [mlumr()] refuses: those that can change a transported
#' answer
#' @param symmetries `.mirror_symmetries()`, or `NULL`.
#' @noRd
.refused_symmetries <- function(symmetries) {
  symmetries[symmetries$transport %in% "can change", , drop = FALSE]
}

#' The sentence of a mirror image
#' @param s One row of `.mirror_symmetries()`.
#' @noRd
.symmetry_text <- function(s) {
  where <- if (identical(s$scope, "declared law")) {
    paste("in the declared law; the integration points are not exactly",
          "symmetric, so on them the two fit nearly, not exactly, alike")
  } else {
    "in the declared law and on the integration points"
  }
  covs <- strsplit(s$covariates, ", ", fixed = TRUE)[[1L]]
  many <- length(covs) > 1L
  sprintf(paste(
    "group %s (%s): the covariate distribution%s of its rows %s symmetric",
    "about one center per intercept, so %s and %s, with the",
    "intercepts moved, give the same likelihood (%s)%s"
  ), s$label, .name_list(covs), if (many) "s" else "",
  if (many) "are" else "is",
  if (many) "these slopes" else "this slope",
  if (many) "their negatives" else "its negative", where,
  if (identical(s$transport, "can change")) {
    sprintf(paste(", and the two can transport differently to a population",
                  "of another covariate mean, such as %s"), s$witness)
  } else {
    paste("; every population of the data has that mean, so no change of a",
          "transported answer is shown")
  })
}
