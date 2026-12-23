# Certificates behind the slope verdicts of data of the second shape.
#
# `TRUE` needs a certificate that the information identifies the slope at
# zero slopes and at almost every other value; the row means separating the
# slope at zero slopes are not enough when other slopes of the same rows are
# not identified, since the rank without the slope can rise away from zero.
# `FALSE` needs an exact alias: a numerical rank only proposes one, and the
# alias is confirmed on the stored values with exact arithmetic; otherwise
# the slope is not established, with a sentence on its numerical weakness.
#
# Both read a linear system whose rows are observables and whose columns are
# the intercepts, the free cut points of ordered data and the slope
# parameters. A row is a patient (at each boundary, for ordered data), or an
# aggregate row (at each reported boundary) at its mean profile or at each
# of its points. For mean-type likelihoods (binary, Poisson, the mean of a
# negative binomial or two-parameter binomial row, ordered cumulative
# probabilities) the information row of an aggregate row is a positively
# weighted mean of its point rows, and at zero slopes the plain mean.

#' Rows of a verdict system
#'
#' @param pts A list, one element per row: a matrix of points (raw
#'   covariates, one row per point).
#' @param cw A list of integer weights of the points, or `NULL` for equal
#'   weights.
#' @param mu,set,k Each row's intercept, cut point set and boundary.
#' @param obs Each row's observable id (rows of one observable at its points
#'   share it).
#' @param is_ipd Each row is a patient.
#' @return A list of these fields, `x` (the weighted mean of each row's
#'   points, raw) and `n_cat`.
#' @noRd
.verdict_rows <- function(pts, cw, mu, set, k, obs, is_ipd, n_cat) {
  if (is.null(cw)) cw <- lapply(pts, function(x) rep(1, nrow(x)))
  x <- do.call(rbind, Map(function(p, w) colSums(p * w) / sum(w), pts, cw))
  if (is.null(x)) x <- matrix(0, 0L, 0L)
  list(pts = pts, cw = cw, mu = mu, set = set, k = k, obs = obs,
       is_ipd = is_ipd, x = x, n_cat = n_cat)
}

#' Stack verdict systems row-wise
#' @noRd
.verdict_bind <- function(...) {
  all_parts <- list(...)
  parts <- Filter(function(r) length(r$mu), all_parts)
  if (!length(parts)) return(all_parts[[1L]])
  out <- list(pts = do.call(c, lapply(parts, `[[`, "pts")),
              cw = do.call(c, lapply(parts, `[[`, "cw")))
  for (f in c("mu", "set", "k", "obs", "is_ipd")) {
    out[[f]] <- do.call(c, lapply(parts, `[[`, f))
  }
  out$x <- do.call(rbind, lapply(parts, `[[`, "x"))
  out$n_cat <- parts[[1L]]$n_cat
  out
}

#' The matrices of a verdict system
#'
#' `N` is the incidence of the intercepts and the free cut points (exact
#' 0 and +-1), `X` the raw covariates spread into the slope columns, `S` the
#' same divided by the covariate scales.
#' @noRd
.verdict_matrices <- function(rows, layout, n_set, scale_sd) {
  n_cat <- rows$n_cat
  sys <- .ordered_system(rows$mu, rows$set, rows$k,
                         matrix(rows$x, ncol = ncol(layout$slope_map)),
                         layout, n_set, max(n_cat, 2L))
  scale_col <- vapply(seq_len(layout$n_slope_par), function(p) {
    scale_sd[[which(apply(layout$slope_map == p, 2L, any))[[1L]]]]
  }, numeric(1))
  list(N = sys$N, X = sys$S, S = sweep(sys$S, 2L, scale_col, "/"),
       scale_col = scale_col)
}

#' Eliminate the intercept columns of a verdict system exactly
#'
#' For each intercept column whose entries are 0 or 1, the rows on it have
#' its first row subtracted (`.center_on_first()`) and that first row, then
#' alone on the column, is dropped with the column: the rank falls by one,
#' alike with or without any other column. The differences are exact for
#' stored values within a factor of two of each other, so a covariate far
#' from zero relative to its spread leaves no constant direction at the
#' size of rounding. The slope columns keep the covariate scales of
#' `.verdict_matrices()`, so the tolerance stays relative to the whole
#' system, as in the identification design.
#' @param m A verdict system, `[N, S]` or columns of it.
#' @param mu_cols The positions of the intercept columns in `m`.
#' @return A list: the reduced matrix `m`, the number `add` of eliminated
#'   intercepts, and the positions `cols` in `m` of its columns.
#' @noRd
.verdict_reduce <- function(m, mu_cols = integer(0)) {
  keep <- rep(TRUE, nrow(m))
  gone <- integer(0)
  for (a in mu_cols) {
    on_a <- which(m[, a] != 0)
    if (!length(on_a) || any(m[on_a, a] != 1)) next
    m[on_a, ] <- .center_on_first(m[on_a, , drop = FALSE])
    keep[[on_a[[1L]]]] <- FALSE
    gone <- c(gone, a)
  }
  cols <- setdiff(seq_len(ncol(m)), gone)
  list(m = m[keep, cols, drop = FALSE], add = length(gone), cols = cols)
}

#' Numerical rank with the tolerance of the identification designs
#'
#' Taken on the system with its intercepts eliminated exactly
#' (`.verdict_reduce()`).
#' @param mu_cols The positions of the intercept columns in `m`.
#' @noRd
.verdict_rank <- function(m, mu_cols = integer(0)) {
  if (!length(m) || !nrow(m) || !ncol(m)) return(0L)
  red <- .verdict_reduce(m, mu_cols)
  red$add + .verdict_rank_plain(red$m)
}

#' Numerical rank of a matrix, `max(dim) * eps *` its norm the tolerance
#' @noRd
.verdict_rank_plain <- function(m) {
  if (!length(m) || !nrow(m) || !ncol(m)) return(0L)
  d <- .design_singular_values(m)
  if (!length(d) || max(d) == 0) return(0L)
  sum(d > max(dim(m)) * .Machine$double.eps * max(d))
}

#' Full column rank with a stated margin
#'
#' Every intercept column eliminated, and the smallest singular value of
#' the reduced system above 16 times the rounding bound
#' `max(dim) * eps *` its largest: by Weyl's inequality a perturbation of
#' that size cannot lower the rank, so this is a lower bound.
#' @noRd
.verdict_full <- function(m, mu_cols = integer(0)) {
  if (!length(m) || !nrow(m) || !ncol(m)) return(FALSE)
  red <- .verdict_reduce(m, mu_cols)
  if (red$add != length(mu_cols)) return(FALSE)
  if (!ncol(red$m)) return(TRUE)
  if (nrow(red$m) < ncol(red$m)) return(FALSE)
  d <- .design_singular_values(red$m)
  min(d) > 16 * max(dim(red$m)) * .Machine$double.eps * max(d)
}

#' Does deleting column `col` lower the rank, by more than rounding?
#'
#' The rank drop on the reduced system, and the column's distance from the
#' span of the others clearing the bound of `.column_separated()`.
#' @noRd
.verdict_drop <- function(m, col, mu_cols = integer(0)) {
  if (.verdict_rank(m, mu_cols) -
        .verdict_rank(m[, -col, drop = FALSE], mu_cols) != 1L) {
    return(FALSE)
  }
  red <- .verdict_reduce(m, mu_cols)
  at <- match(col, red$cols)
  !is.na(at) && .column_separated(red$m, at)
}

#' Certificates of `TRUE` for one slope parameter
#'
#' 1. `"patients"`: the patients' rows alone identify it. A patient is one
#'    point, so its information row is its row at every parameter value up
#'    to a positive weight, and the rank drop holds at every value.
#' 2. A subset of observables with every parameter they depend on: the
#'    patients with the rows of the slope's own groups (`"rows ..."`), then
#'    the block of the slope (`"block ..."`), the connected component of the
#'    slope in the graph of observables and parameters joined by structural
#'    dependence, read from the point system (a row depends on a slope where
#'    the covariate is not 0 at some point), never from the zero-slope
#'    system. On the subset, `"full"`: the zero-slope system has full column
#'    rank, which persists near zero and, the information being analytic,
#'    at almost every value; a subset of the observables suffices, since
#'    leaving observables out can only lose information.
#' 3. `"bound"` on the same subsets: the zero-slope system loses rank
#'    `r0 - 1` without the slope, and the point system without it has rank
#'    `r0 - 1`.
#'    Every information row is a positive combination of point rows, so
#'    the information without the slope never has rank above `r0 - 1`, and
#'    wherever the zero-slope minor persists the rank is locally constant
#'    with the slope's coordinate fixed on the equivalence set.
#' @param zero The zero-slope system (`.verdict_rows()` at the rows' mean
#'   profiles).
#' @param points The point system: the same observables at their points.
#' @return A function of a parameter number: `"patients"`, `"rows full"`,
#'   `"rows bound"`, `"block full"`, `"block bound"` or `NA`.
#' @noRd
.true_certificates <- function(zero, points, layout, n_set, scale_sd) {
  mz <- .verdict_matrices(zero, layout, n_set, scale_sd)
  mp <- .verdict_matrices(points, layout, n_set, scale_sd)
  az <- cbind(mz$N, mz$S)
  ap <- cbind(mp$N, mp$S)
  off <- ncol(mz$N)
  ipd <- zero$is_ipd
  # Observable by parameter dependence, from the points.
  obs <- unique(points$obs)
  dep <- rowsum((ap != 0) + 0, points$obs, reorder = FALSE)[obs, , drop = FALSE] > 0
  block_of <- function(col) {
    cols <- col
    rows <- integer(0)
    repeat {
      r2 <- which(rowSums(dep[, cols, drop = FALSE]) > 0)
      c2 <- which(colSums(dep[r2, , drop = FALSE]) > 0)
      if (length(r2) == length(rows) && length(c2) == length(cols)) break
      rows <- r2
      cols <- c2
    }
    list(obs = obs[rows], cols = cols)
  }
  # A subset of observables with every parameter they depend on: full
  # column rank at zero, or the rank bound with the points.
  certify <- function(obs_set, col) {
    if (!length(obs_set)) return(NA_character_)
    cols <- which(colSums(dep[obs %in% obs_set, , drop = FALSE]) > 0)
    if (!col %in% cols) return(NA_character_)
    zb <- az[zero$obs %in% obs_set, cols, drop = FALSE]
    mu_cols <- which(cols <= layout$n_mu)
    if (.verdict_full(zb, mu_cols)) return("full")
    j <- match(col, cols)
    r0 <- .verdict_rank(zb, mu_cols)
    pb <- ap[points$obs %in% obs_set, cols[-j], drop = FALSE]
    if (.verdict_drop(zb, j, mu_cols) &&
          .verdict_rank(pb, which(cols[-j] <= layout$n_mu)) == r0 - 1L) {
      return("bound")
    }
    NA_character_
  }
  group_of <- layout$slope_of_mu
  map <- layout$slope_map
  function(p) {
    col <- off + p
    if (any(ipd) && .verdict_drop(az[ipd, , drop = FALSE], col,
                                  seq_len(layout$n_mu))) {
      return("patients")
    }
    # The patients with the rows of the slope's own groups.
    groups <- which(apply(map == p, 1L, any))
    own <- unique(c(zero$obs[ipd],
                    zero$obs[!ipd & group_of[zero$mu] %in% groups]))
    got <- certify(own, col)
    if (!is.na(got)) return(paste("rows", got))
    got <- certify(block_of(col)$obs, col)
    if (!is.na(got)) return(paste("block", got))
    NA_character_
  }
}

#' The alias test on a system, with exact confirmation
#'
#' A slope is a candidate when deleting its column does not lower the
#' numerical rank of `[N, S]`. A candidate is an alias only when a direction
#' with a nonzero slope coordinate leaves every row's value unchanged
#' exactly on the stored values: the null direction of the numerical system
#' that is closest to the slope's axis gives rational weights on the slope
#' columns (`.rational_weights()`), and the rows' values under those
#' weights must lie exactly in the span of the intercepts and cut points
#' (`.exact_in_nuisance()`); failing that, an exact null direction built by
#' elimination and Cramer's rule (`.exact_alias_linear()`) confirms it.
#' @return A function of a parameter number: `"alias"` (confirmed),
#'   `"weak"` (numerically aliased, not confirmed) or `"none"`.
#' @noRd
.exact_alias_test <- function(rows, layout, n_set, scale_sd) {
  # No row left: nothing constrains any slope.
  if (!length(rows$mu)) return(function(p) "alias")
  m <- .verdict_matrices(rows, layout, n_set, scale_sd)
  a <- cbind(m$N, m$S)
  off <- ncol(m$N)
  mu_cols <- seq_len(layout$n_mu)
  full <- .verdict_rank(a, mu_cols)
  # The null directions of the system with its intercepts eliminated
  # exactly, in its own columns; the slope coordinates are those of the
  # full system.
  red <- .verdict_reduce(a, mu_cols)
  slope_at <- match(off + seq_len(layout$n_slope_par), red$cols)
  null <- NULL
  function(p) {
    col <- off + p
    if (full - .verdict_rank(a[, -col, drop = FALSE], mu_cols) == 1L) {
      return("none")
    }
    if (is.null(null) && !nrow(red$m)) {
      # Every row solved an intercept: every slope direction is free.
      null <<- diag(ncol(red$m))
    }
    if (is.null(null)) {
      b <- red$m
      s <- svd(b)
      d <- c(s$d, rep(0, ncol(b) - length(s$d)))
      tol <- max(dim(b)) * .Machine$double.eps * max(c(d, 0))
      v <- if (length(s$d) < ncol(b)) {
        full_v <- qr.Q(qr(s$v), complete = TRUE)
        full_v[, seq_len(ncol(b)) > sum(s$d > tol), drop = FALSE]
      } else {
        s$v[, d <= tol, drop = FALSE]
      }
      null <<- v
    }
    at <- slope_at[[p]]
    v <- if (ncol(null)) drop(null %*% null[at, ]) else numeric(0)
    if (length(v) && abs(v[[at]]) > 1e-12) {
      w <- .rational_weights(v[slope_at] / m$scale_col, p)
      if (!is.null(w) && isTRUE(.exact_in_nuisance(rows, layout, w))) {
        return("alias")
      }
    }
    if (.exact_alias_linear(rows, layout, p)) "alias" else "weak"
  }
}

#' Are the rows' values under slope weights `w` exactly a nuisance pattern?
#'
#' Row `i` has value `r_i = sum_t c_t x_t' w / sum_t c_t` over its points.
#' Without cut points the rows of each intercept must have one value:
#' `r_i W_1 - r_1 W_i = 0` exactly, with integer weights `W`. With cut
#' points (rows of one point), `r_i = mu_a - c_k` must hold for some
#' intercepts and cut points with `c_1 = 0`: potentials are assigned along a
#' spanning forest of the graph of intercepts and cut points, and every
#' other row is checked exactly.
#' @param w Integer-valued weights of the slope parameters.
#' @return `TRUE`, `FALSE` or `NA` (the exact arithmetic could not decide).
#' @noRd
.exact_in_nuisance <- function(rows, layout, w) {
  map <- layout$slope_map
  value <- function(i, scale = 1) {
    cols <- map[layout$slope_of_mu[[rows$mu[[i]]]], ]
    pr <- rows$pts[[i]]
    cw <- rows$cw[[i]]
    terms <- vector("list", nrow(pr))
    for (t in seq_len(nrow(pr))) {
      tm <- .eft_products(as.numeric(pr[t, ]), w[cols] * cw[[t]] * scale)
      if (is.null(tm)) return(NULL)
      terms[[t]] <- tm
    }
    unlist(terms)
  }
  weight <- vapply(rows$cw, sum, numeric(1))
  if (all(rows$k == 1L)) {
    for (a in unique(rows$mu)) {
      idx <- which(rows$mu == a)
      ref <- idx[[1L]]
      for (i in idx[-1L]) {
        e1 <- value(i, weight[[ref]])
        e2 <- value(ref, weight[[i]])
        if (is.null(e1) || is.null(e2)) return(NA)
        z <- .exact_sum_is_zero(c(e1, -e2))
        if (!isTRUE(z)) return(z)
      }
    }
    return(TRUE)
  }
  if (any(lengths(rows$cw) != 1L)) return(NA)
  # Graph of intercept nodes "m<a>" and cut nodes "c<set>:<k>", ground "g".
  node_mu <- paste0("m", rows$mu)
  node_c <- ifelse(rows$k == 1L, "g", paste0("c", rows$set, ":", rows$k))
  vals <- lapply(seq_along(rows$mu), function(i) value(i))
  if (any(vapply(vals, is.null, logical(1)))) return(NA)
  pot <- list(g = numeric(0))
  pending <- seq_along(rows$mu)
  repeat {
    progressed <- FALSE
    for (i in pending) {
      a <- node_mu[[i]]
      c <- node_c[[i]]
      ka <- !is.null(pot[[a]])
      kc <- !is.null(pot[[c]])
      if (ka && kc) {
        z <- .exact_sum_is_zero(c(pot[[a]], -pot[[c]], -vals[[i]]))
        if (!isTRUE(z)) return(z)
      } else if (ka) {
        pot[[c]] <- c(pot[[a]], -vals[[i]])
      } else if (kc) {
        pot[[a]] <- c(pot[[c]], vals[[i]])
      } else {
        next
      }
      pending <- setdiff(pending, i)
      progressed <- TRUE
    }
    if (!length(pending)) return(TRUE)
    if (!progressed) {
      # A component away from the ground: its potential is free.
      pot[[node_mu[[pending[[1L]]]]]] <- numeric(0)
    }
  }
}

#' The verdict systems of a layout
#'
#' Built for every family but survival (whose verdicts read reconstructed
#' curves and are left as they were). Patients are rows of one
#' point; ordered patients report every boundary. An aggregate row enters
#' the zero-slope system at the mean of its points (or, before
#' [add_integration()], its declared means), and the point system at each
#' of its points (before [add_integration()], its declared mean and that
#' mean moved by its declared SD, or by 1/2 for a binary covariate, in each
#' covariate its declared distribution lets vary: the same affine set the
#' points will span, and one set per declared distribution). A joint arm
#' enters through each of its margins, the mean over the weighted points of
#' the margin's cells (`.joint_mixture()`), as its rows in the identification
#' design do. A slope it informs is judged by the rank of those margins, so
#' that `TRUE` needs no certificate there (`joint`).
#' @param declared The declared means of the aggregate rows.
#' @param scale_sd The covariate scales of the identification design.
#' @return `NULL`, or a list: `cert` (`.true_certificates()`), `alias`
#'   (`.exact_alias_test()` on the system the alias is judged on: the row
#'   means under the identity link of the normal family, else the points of
#'   the rows whose constraints no intercept or cut point absorbs),
#'   `identity`, and `joint`, a function of a slope parameter: does its
#'   covariate vary over the cells of a joint arm that uses it?
#' @noRd
.verdict_systems <- function(data, layout, link, declared, scale_sd) {
  family <- data$family %||% "binomial"
  agd <- data$agd$data
  if (identical(family, "survival") || !length(layout$mu_agd) ||
        is.null(declared)) {
    return(NULL)
  }
  covs <- data$covariates
  identity <- family == "normal" &&
    identical(check_link(family, link)$link, "identity")
  n_cat <- length(data$categories)
  ordered <- identical(family, "ordered") && n_cat >= 3L
  n_sys <- if (ordered) n_cat else 2L
  set_of_mu <- if (ordered) .ordered_set_of_mu(layout) else
    rep(1L, nrow(layout$mu))
  n_set <- max(set_of_mu)
  n_agd <- nrow(agd)
  b <- if (ordered) .ordered_row_boundaries(data) else
    matrix(TRUE, n_agd, 1L)
  x_ipd <- if (is.null(data$ipd)) {
    matrix(0, 0L, length(covs))
  } else {
    as.matrix(data$ipd$data[, covs, drop = FALSE])
  }
  storage.mode(x_ipd) <- "double"
  ks <- seq_len(n_sys - 1L)
  pid <- rep(seq_len(nrow(x_ipd)), each = length(ks))
  pk <- rep(ks, times = nrow(x_ipd))
  patients <- .verdict_rows(
    lapply(pid, function(i) x_ipd[i, , drop = FALSE]), NULL,
    layout$mu_ipd[pid], set_of_mu[layout$mu_ipd[pid]], pk,
    paste0("p", pid, ":", pk), rep(TRUE, length(pid)), n_sys
  )
  # Each aggregate row's points and their weights.
  x_int <- data$integration_points
  points <- length(dim(x_int)) == 3L
  counts <- if (points) .grid_counts(data, x_int)
  strata <- data$agd$strata
  row_pts <- lapply(seq_len(n_agd), function(r) {
    if (points) {
      x <- matrix(x_int[r, , ], dim(x_int)[[2L]], length(covs))
      w <- if (is.null(counts) || is.na(counts[r, 1L])) {
        rep(1, nrow(x))
      } else {
        counts[r, ]
      }
      return(list(x = x[w > 0, , drop = FALSE], w = w[w > 0]))
    }
    # Before integration a row given as strata is its strata, each profile
    # with its count, as the grid will be.
    if (!is.null(strata) && r %in% strata$.row) {
      sk <- strata[strata$.row == r, , drop = FALSE]
      x <- as.matrix(sk[, covs, drop = FALSE])
      storage.mode(x) <- "double"
      return(list(x = x, w = as.numeric(sk$.count)))
    }
    m <- as.numeric(declared[r, ])
    vary <- .agd_row_spread(data, NULL)[r, ]
    moved <- lapply(which(vary), function(j) {
      cv <- covs[[j]]
      sd <- if (identical(data$agd$cov_info[[cv]][["type"]], "binary")) {
        0.5
      } else {
        # A continuous covariate given without an SD has no SD column;
        # its SD is unreported, as a missing value is.
        .agd_summary(agd, cv, "_sd", r)
      }
      if (!is.finite(sd) || sd <= 0) sd <- 1
      m + sd * (seq_along(m) == j)
    })
    x <- do.call(rbind, c(list(m), moved))
    list(x = x, w = rep(1, nrow(x)))
  })
  mu_agd <- layout$mu_agd
  # The margins of joint arms, in the order of `.joint_expand_index()`.
  jr <- .joint_design_rows(data)
  joint_slopes <- integer(0)
  for (k in jr$rows) {
    cl <- data$joint_cells[[as.character(k)]]
    margin <- function(...) {
      m <- .joint_mixture(cl, "reported", ...)
      list(x = unname(m$X[, covs, drop = FALSE]), w = m$w)
    }
    row_pts[[k]] <- margin()
    levels <- seq_len(sum(jr$src == k) - 1L)
    row_pts <- c(row_pts, list(margin(table = 1L)),
                 lapply(levels, function(l) margin(table = 2L, level = l)))
    x <- row_pts[[k]]$x
    vary <- apply(x, 2L, function(v) any(v != v[[1L]]))
    group <- layout$slope_of_mu[[layout$mu_agd[[k]]]]
    joint_slopes <- c(joint_slopes, layout$slope_map[group, vary])
  }
  if (!is.null(jr)) {
    mu_agd <- c(mu_agd, layout$mu_agd[jr$src])
    b <- matrix(TRUE, length(mu_agd), 1L)
  }
  at <- which(b, arr.ind = TRUE)
  at <- at[order(at[, 1L], at[, 2L]), , drop = FALSE]
  ar <- at[, 1L]
  ak <- at[, 2L]
  mu_r <- mu_agd[ar]
  zero_agd <- .verdict_rows(
    lapply(ar, function(r) row_pts[[r]]$x),
    lapply(ar, function(r) row_pts[[r]]$w),
    mu_r, set_of_mu[mu_r], ak, paste0("a", ar, ":", ak),
    rep(FALSE, length(ar)), n_sys
  )
  if (!points) {
    # Before integration the zero-slope system reads the declared means.
    zero_agd$pts <- lapply(ar, function(r) declared[r, , drop = FALSE])
    zero_agd$cw <- lapply(ar, function(r) 1)
    zero_agd$x <- declared[ar, , drop = FALSE]
  }
  point_rows <- function(use) {
    idx <- which(use)
    reps <- lapply(idx, function(i) seq_len(nrow(row_pts[[ar[[i]]]]$x)))
    ii <- rep(idx, lengths(reps))
    tt <- unlist(reps)
    .verdict_rows(
      Map(function(i, t) row_pts[[ar[[i]]]]$x[t, , drop = FALSE], ii, tt),
      NULL, mu_r[ii], set_of_mu[mu_r[ii]], ak[ii],
      paste0("a", ar[ii], ":", ak[ii]), rep(FALSE, length(ii)), n_sys
    )
  }
  zero <- .verdict_bind(patients, zero_agd)
  point_all <- .verdict_bind(patients, point_rows(rep(TRUE, length(ar))))
  # The rows whose constraints nothing private absorbs.
  keep <- rep(TRUE, length(ar))
  if (ordered) {
    units <- .ordered_units(data, layout)
    kept <- .ordered_peel(units, set_of_mu, layout$mu_ipd)
    keep <- kept[cbind(units$unit[ar], ak)]
  } else if (!identity && !.agd_rows_read_spread(
    .agd_row_likelihood(data, layout$agd_likelihood)
  )) {
    key <- if (points) .agd_row_keys(data, x_int) else
      .agd_declared_row_keys(data)
    for (a in setdiff(unique(mu_agd), layout$mu_ipd)) {
      in_a <- mu_agd == a
      if (length(unique(key[in_a])) == 1L) keep[in_a[ar]] <- FALSE
    }
  }
  alias_rows <- if (identity) {
    zero
  } else {
    .verdict_bind(patients, point_rows(keep))
  }

  list(cert = .true_certificates(zero, point_all, layout, n_set, scale_sd),
       alias = .exact_alias_test(alias_rows, layout, n_set, scale_sd),
       identity = identity, joint = function(p) p %in% joint_slopes)
}

#' A slope verdict checked against its certificates
#'
#' `TRUE` stays only with a certificate of `.true_certificates()`, except
#' under the identity link of the normal family, whose information is the
#' linear system of the row means at every parameter value, and for a slope
#' that a joint arm informs. `FALSE` from a numerical alias stays only when
#' the alias is confirmed exactly. Otherwise the slope is not established,
#' with the reason.
#' @return A list: `identified` and `reason`.
#' @noRd
.certified_verdict <- function(sys, p, identified, reason, slope) {
  if (isTRUE(identified) && !sys$identity && !sys$joint(p) &&
        is.na(sys$cert(p))) {
    return(list(identified = NA, reason = sprintf(paste(
      "The row means separate %s at zero slopes, but other slopes of the",
      "same rows are not identified, and away from zero they can move with",
      "it: no subset of the rows certifies it at other values (the",
      "patients, its block of rows and parameters at full rank, or a bound",
      "on the rank without it). Check how the slope and the transported",
      "treatment effect change under other priors or a shared slope."
    ), slope)))
  }
  if (isFALSE(identified) && sys$alias(p) != "alias") {
    return(list(identified = NA, reason = .rounding_scale_reason(slope)))
  }
  list(identified = identified, reason = reason)
}

#' An exact null direction of a slope, by elimination and Cramer's rule
#'
#' Eliminates the intercepts and leaves any cut point columns out: a
#' direction whose slope part every row of an intercept shares is an alias
#' with or without the cut points, so leaving them out can miss an alias
#' but never makes one. Each row's slope part is an exact expansion (its points'
#' covariates times their integer weights, summed); subtracting from each
#' row the first row of its intercept, cross-multiplied by the rows' total
#' weights, removes the intercepts exactly. On the resulting slope system,
#' restricted to the slopes structurally joined to slope `p`, floating
#' point proposes `r` independent rows and `r` basis columns; the alias is
#' confirmed when their `r` by `r` minor is exactly nonzero, the null
#' vector built from it by Cramer's rule with a free column `q` (`p`
#' itself, or a basis column with a nonzero coordinate on `p`) has an
#' exactly nonzero coordinate on `p`, and every row is exactly orthogonal to
#' it.
#' @return `TRUE` when confirmed, `FALSE` otherwise (including blocks of
#'   more than six slopes).
#' @noRd
.exact_alias_linear <- function(rows, layout, p) {
  map <- layout$slope_map
  n_par <- layout$n_slope_par
  slope_part <- function(i) {
    cols <- map[layout$slope_of_mu[[rows$mu[[i]]]], ]
    pr <- rows$pts[[i]]
    cw <- rows$cw[[i]]
    out <- replicate(n_par, numeric(0), simplify = FALSE)
    for (j in seq_along(cols)) {
      tm <- .eft_products(as.numeric(pr[, j]), as.numeric(cw))
      if (is.null(tm)) return(NULL)
      out[[cols[[j]]]] <- .exp_compress(tm)
    }
    out
  }
  parts <- lapply(seq_along(rows$mu), slope_part)
  broken <- vapply(parts, function(x) {
    is.null(x) || any(vapply(x, is.null, logical(1)))
  }, logical(1))
  if (any(broken)) return(FALSE)
  weight <- vapply(rows$cw, sum, numeric(1))
  diff <- list()
  for (a in unique(rows$mu)) {
    idx <- which(rows$mu == a)
    ref <- idx[[1L]]
    for (i in idx[-1L]) {
      d <- lapply(seq_len(n_par), function(c) {
        .exp_add(.exp_mul(parts[[i]][[c]], weight[[ref]]),
                 -.exp_mul(parts[[ref]][[c]], weight[[i]]))
      })
      if (any(vapply(d, is.null, logical(1)))) return(FALSE)
      diff[[length(diff) + 1L]] <- d
    }
  }
  if (!length(diff)) return(TRUE)
  nz <- t(vapply(diff, function(d) lengths(d) > 0, logical(n_par)))
  nz <- matrix(nz, ncol = n_par)
  cols <- p
  repeat {
    rr <- which(rowSums(nz[, cols, drop = FALSE]) > 0)
    c2 <- which(colSums(nz[rr, , drop = FALSE]) > 0)
    c2 <- sort(unique(c(cols, c2)))
    if (length(c2) == length(cols)) break
    cols <- c2
  }
  if (length(cols) > 6L) return(FALSE)
  rr <- which(rowSums(nz[, cols, drop = FALSE]) > 0)
  if (!length(rr)) return(TRUE)
  fl <- t(vapply(diff[rr], function(d) vapply(d[cols], sum, numeric(1)),
                 numeric(length(cols))))
  fl <- matrix(fl, ncol = length(cols))
  q <- qr(t(fl))
  r <- q$rank
  basis_rows <- rr[q$pivot[seq_len(r)]]
  qc <- qr(fl[q$pivot[seq_len(r)], , drop = FALSE])
  basis <- cols[qc$pivot[seq_len(r)]]
  free <- setdiff(cols, basis)
  if (!length(free)) return(FALSE)
  pick <- function(idx, cs) {
    m <- matrix(list(), length(idx), length(cs))
    for (a in seq_along(idx)) for (b in seq_along(cs)) {
      m[[a, b]] <- diff[[idx[[a]]]][[cs[[b]]]]
    }
    m
  }
  base <- pick(basis_rows, basis)
  det0 <- .exp_det(base)
  if (is.null(det0) || !length(det0)) return(FALSE)
  for (qcol in (if (p %in% free) p else free)) {
    y <- replicate(n_par, numeric(0), simplify = FALSE)
    y[[qcol]] <- det0
    for (b in seq_along(basis)) {
      m <- base
      m[, b] <- pick(basis_rows, qcol)[, 1L]
      db <- .exp_det(m)
      if (is.null(db)) return(FALSE)
      y[[basis[[b]]]] <- -db
    }
    if (!length(y[[p]])) next
    ok <- TRUE
    for (d in diff) {
      terms <- lapply(cols, function(c) .exp_mul(d[[c]], y[[c]]))
      if (any(vapply(terms, is.null, logical(1))) ||
            !isTRUE(.exact_sum_is_zero(unlist(terms)))) {
        ok <- FALSE
        break
      }
    }
    if (ok) return(TRUE)
  }
  FALSE
}
